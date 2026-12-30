package fr.lilian.quantum

import kotlin.math.abs
import kotlin.math.acos
import kotlin.math.cos
import kotlin.math.sin
import kotlin.math.sqrt

// Préparation d'un récepteur protéique pour AutoDock Vina : lecture PDB, choix des chaînes / alternatives,
// hydrogènes polaires, types AutoDock4, écriture PDBQT. Code pur (testé hors téléphone contre Meeko).

class PdbAtom(
    val name: String, val alt: Char, val res: String, val chain: Char, val resi: Int, val icode: Char,
    var x: Double, var y: Double, var z: Double, val el: String, val het: Boolean, val serial: Int
)

class PdbResidue(val res: String, val chain: Char, val resi: Int, val icode: Char, val het: Boolean) {
    val atoms = ArrayList<PdbAtom>()
    val hNames = HashSet<String>()     // noms des H présents dans le fichier d'origine (sert à choisir le tautomère de His)
    fun at(n: String): PdbAtom? = atoms.firstOrNull { it.name == n }
    val id: String get() = "$res$resi$chain"
}

class PdbModel(val residues: List<PdbResidue>) {
    val chains: List<Char> get() = residues.filter { !it.het && it.res in AA }.map { it.chain }.distinct()
    /** Hétéro-résidus candidats comme « ligand co-cristallisé » (ni eau, ni ion simple). */
    val hetLigands: List<PdbResidue> get() = residues.filter { it.het && it.res !in WATER && it.atoms.size >= 6 }
    val metals: List<PdbResidue> get() = residues.filter { it.het && it.atoms.size == 1 && it.atoms[0].el in METALS_OK }
}

val WATER = setOf("HOH", "WAT", "H2O", "DOD", "TIP", "SOL")
val AA = setOf("ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "CYX", "CYM")
val METALS_OK = setOf("Zn", "Mg", "Mn", "Ca", "Fe")

private fun elementOf(line: String, name: String): String {
    val e = if (line.length >= 78) line.substring(76, 78).trim() else ""
    if (e.isNotEmpty()) return e.lowercase().replaceFirstChar { it.uppercase() }
    val n = name.trim().filter { it.isLetter() }
    return if (n.isEmpty()) "C" else n.substring(0, 1).uppercase()
}

/** Lit un PDB (ATOM/HETATM, premier modèle). Ne garde que la première alternative de chaque atome. */
fun parsePdb(text: String): PdbModel {
    val residues = ArrayList<PdbResidue>()
    val map = HashMap<String, PdbResidue>()
    var firstAlt = HashMap<String, Char>()
    for (l in text.lineSequence()) {
        if (l.startsWith("ENDMDL")) break
        if (!(l.startsWith("ATOM") || l.startsWith("HETATM")) || l.length < 54) continue
        try {
            val name = l.substring(12, 16).trim()
            val alt = l[16]
            val res = l.substring(17, 20).trim()
            val chain = l[21]
            val resi = l.substring(22, 26).trim().toInt()
            val ic = l[26]
            val x = l.substring(30, 38).trim().toDouble(); val y = l.substring(38, 46).trim().toDouble(); val z = l.substring(46, 54).trim().toDouble()
            val el = elementOf(l, name)
            val rk = "$chain|$resi|$ic|$res"
            if (el == "H" || el == "D") { map[rk]?.hNames?.add(name); continue }
            val ak = "$rk|$name"
            if (alt != ' ') { val f = firstAlt.getOrPut(ak) { alt }; if (f != alt) continue }
            val r = map.getOrPut(rk) { PdbResidue(res, chain, resi, ic, l.startsWith("HETATM") && res !in AA).also { residues.add(it) } }
            r.atoms.add(PdbAtom(name, alt, res, chain, resi, ic, x, y, z, el, l.startsWith("HETATM") && res !in AA, r.atoms.size))
        } catch (e: Exception) { /* ligne mal formée : ignorée */ }
    }
    return PdbModel(residues)
}

// ---- petite algèbre vectorielle ----
private typealias D3 = DoubleArray
private fun sub(a: D3, b: D3) = doubleArrayOf(a[0] - b[0], a[1] - b[1], a[2] - b[2])
private fun add(a: D3, b: D3) = doubleArrayOf(a[0] + b[0], a[1] + b[1], a[2] + b[2])
private fun mul(a: D3, k: Double) = doubleArrayOf(a[0] * k, a[1] * k, a[2] * k)
private fun dot(a: D3, b: D3) = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
private fun cross(a: D3, b: D3) = doubleArrayOf(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
private fun norm(a: D3): D3 { val l = sqrt(dot(a, a)); return if (l < 1e-9) doubleArrayOf(1.0, 0.0, 0.0) else mul(a, 1 / l) }
private fun pos(a: PdbAtom) = doubleArrayOf(a.x, a.y, a.z)
private fun dist(a: D3, b: D3) = sqrt(dot(sub(a, b), sub(a, b)))
private fun perp(v: D3): D3 { val t = if (abs(v[0]) < 0.8) doubleArrayOf(1.0, 0.0, 0.0) else doubleArrayOf(0.0, 1.0, 0.0); return norm(cross(v, t)) }
private fun rotAxis(v: D3, ax: D3, ang: Double): D3 {   // Rodrigues
    val c = cos(ang); val s = sin(ang)
    return add(add(mul(v, c), mul(cross(ax, v), s)), mul(ax, dot(ax, v) * (1 - c)))
}

private const val HB = 1.01

/** H unique du centre c entre deux voisins (cycle, NH peptidique) : opposé à la bissectrice. */
private fun hBis(c: D3, n1: D3, n2: D3): D3 = add(c, mul(norm(add(norm(sub(c, n1)), norm(sub(c, n2)))), HB))
/** n H plans à 120° de la liaison c–nbr, dans le plan (c, nbr, ref). */
private fun hPlanar(c: D3, nbr: D3, ref: D3, n: Int): List<D3> {
    val u = norm(sub(nbr, c))
    val nrm = norm(cross(u, sub(ref, nbr)))
    val a = rotAxis(mul(u, -1.0), nrm, Math.toRadians(60.0))     // 120° de u
    val b = rotAxis(mul(u, -1.0), nrm, Math.toRadians(-60.0))
    // l'un est du côté de ref (syn), l'autre à l'opposé (anti)
    val toRef = sub(ref, nbr)
    val (syn, anti) = if (dot(a, toRef) > dot(b, toRef)) a to b else b to a
    return if (n == 1) listOf(add(c, mul(anti, HB))) else listOf(add(c, mul(syn, HB)), add(c, mul(anti, HB)))
}
/** n H tétraédriques décalés autour de la liaison c–nbr (référence ref pour la position décalée). */
private fun hSp3(c: D3, nbr: D3, ref: D3?, n: Int): List<D3> {
    val u = norm(sub(c, nbr))                    // direction nbr → c
    var p = if (ref != null) sub(ref, nbr) else perp(u)
    p = sub(p, mul(u, dot(p, u))); p = norm(p)
    val out = ArrayList<D3>()
    val ang = Math.toRadians(180.0 - 109.5)          // écart angulaire par rapport à u (prolongement)
    for (k in 0 until n) {
        val phi = Math.toRadians(180.0 + 120.0 * k)
        val dirPerp = rotAxis(p, u, phi)
        val d = add(mul(u, cos(ang)), mul(dirPerp, sin(ang)))
        out.add(add(c, mul(norm(d), HB)))
    }
    return out
}

class RecAtom(val name: String, val res: String, val chain: Char, val resi: Int, val x: Double, val y: Double, val z: Double, val type: String)

class ReceptorPdbqt(val pdbqt: String, val atoms: List<RecAtom>, val warnings: List<String>)

class RecOptions(
    val chains: Set<Char>? = null,          // null = toutes
    val keepMetals: Boolean = true,
    val keepWater: Boolean = false,
    val ph: Double = 7.4,
    val removeResidue: String? = null       // ex. « ATP » : résidu hétéro à exclure (le ligand co-cristallisé)
)

private val AROM = mapOf(
    "PHE" to setOf("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TYR" to setOf("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TRP" to setOf("CG", "CD1", "CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "HIS" to setOf("CG", "CD2", "CE1")
)

/** Pont disulfure : un autre soufre de cystéine à moins de 2,5 Å. */
private fun disulfide(a: PdbAtom, rs: List<PdbResidue>): Boolean {
    if (a.name != "SG") return false
    return rs.any { r -> r.res.startsWith("CY") && r.atoms.any { b -> b.name == "SG" && b !== a && dist(pos(a), pos(b)) < 2.5 } }
}

fun prepareReceptor(model: PdbModel, opt: RecOptions = RecOptions()): ReceptorPdbqt {
    val out = ArrayList<String>()
    val atoms = ArrayList<RecAtom>()
    val warn = ArrayList<String>()
    var serial = 0
    fun emit(res: String, chain: Char, resi: Int, name: String, p: D3, type: String) {
        serial++
        val nm = if (name.length < 4 && type.take(1).length == 1) " " + name.padEnd(3) else name.padEnd(4)
        out.add(String.format(java.util.Locale.US, "ATOM  %5d %s %-3s %c%4d    %8.3f%8.3f%8.3f  1.00  0.00    %6.3f %-2s",
            serial % 100000, nm, res.take(3), chain, resi % 10000, p[0], p[1], p[2], 0.0, type))
        atoms.add(RecAtom(name, res, chain, resi, p[0], p[1], p[2], type))
    }
    val prot = model.residues.filter { !it.het && it.res in AA && (opt.chains == null || it.chain in opt.chains) }
    // voisinage peptidique : on suit l'ordre du fichier
    val byChain = prot.groupBy { it.chain }
    for ((_, rs) in byChain) {
        for ((k, r0) in rs.withIndex()) {
            var rn = r0.res
            when (rn) { "HID", "HIE", "HIP" -> {} ; "CYX", "CYM" -> rn = "CYS" }
            val prev = if (k > 0) rs[k - 1] else null
            val n = r0.at("N"); val ca = r0.at("CA"); val c = r0.at("C")
            val prevC = prev?.at("C")
            val linked = prevC != null && n != null && dist(pos(prevC), pos(n)) < 2.0
            val hasOxt = r0.at("OXT") != null
            for (a in r0.atoms) {
                val p = pos(a)
                val nm = a.name
                val type: String = when (a.el) {
                    "C" -> if (AROM[if (rn in setOf("HID", "HIE", "HIP")) "HIS" else rn]?.contains(nm) == true) "A" else "C"
                    "N" -> when {
                        nm == "N" -> "N"
                        r0.res.startsWith("HI") && (nm == "ND1" || nm == "NE2") -> "?"
                        else -> "N"
                    }
                    "O" -> "OA"
                    "S" -> if (disulfide(a, prot)) "S" else "SA"
                    else -> a.el
                }
                var t = type
                var hList = ArrayList<D3>()
                var hName = ArrayList<String>()
                fun h1(nme: String, q: D3) { hName.add(nme); hList.add(q) }
                // hydrogènes polaires
                when {
                    nm == "N" && rn != "PRO" -> {
                        if (linked && ca != null && prevC != null) h1("H", hBis(p, pos(prevC), pos(ca)))
                        else if (ca != null) {
                            val hs = hSp3(p, pos(ca), c?.let { pos(it) }, 3)
                            hs.forEachIndexed { i, q -> h1("H" + (i + 1), q) }
                        }
                    }
                    nm == "N" && rn == "PRO" && !linked -> { /* proline N-terminale : N2H+ ignoré */ }
                    rn == "ARG" && nm == "NE" -> { val cd = r0.at("CD"); val cz = r0.at("CZ"); if (cd != null && cz != null) h1("HE", hBis(p, pos(cd), pos(cz))) }
                    rn == "ARG" && (nm == "NH1" || nm == "NH2") -> { val cz = r0.at("CZ"); val ne = r0.at("NE"); if (cz != null && ne != null) hPlanar(p, pos(cz), pos(ne), 2).forEachIndexed { i, q -> h1("H" + nm.substring(1) + (if (i == 0) "1" else "2"), q) } }
                    rn == "ASN" && nm == "ND2" -> { val cg = r0.at("CG"); val od = r0.at("OD1"); if (cg != null && od != null) hPlanar(p, pos(cg), pos(od), 2).forEachIndexed { i, q -> h1("HD2" + (i + 1), q) } }
                    rn == "GLN" && nm == "NE2" -> { val cd = r0.at("CD"); val oe = r0.at("OE1"); if (cd != null && oe != null) hPlanar(p, pos(cd), pos(oe), 2).forEachIndexed { i, q -> h1("HE2" + (i + 1), q) } }
                    rn == "LYS" && nm == "NZ" -> { val ce = r0.at("CE"); val cd = r0.at("CD"); if (ce != null) hSp3(p, pos(ce), cd?.let { pos(it) }, 3).forEachIndexed { i, q -> h1("HZ" + (i + 1), q) } }
                    rn == "TRP" && nm == "NE1" -> { val cd = r0.at("CD1"); val ce = r0.at("CE2"); if (cd != null && ce != null) h1("HE1", hBis(p, pos(cd), pos(ce))) }
                    rn == "SER" && nm == "OG" -> { val cb = r0.at("CB"); if (cb != null) h1("HG", hSp3(p, pos(cb), ca?.let { pos(it) }, 1)[0]) }
                    rn == "THR" && nm == "OG1" -> { val cb = r0.at("CB"); if (cb != null) h1("HG1", hSp3(p, pos(cb), ca?.let { pos(it) }, 1)[0]) }
                    rn == "TYR" && nm == "OH" -> { val cz = r0.at("CZ"); val ce = r0.at("CE1"); if (cz != null && ce != null) hPlanar(p, pos(cz), pos(ce), 1).forEach { h1("HH", it) } }
                    rn == "CYS" && nm == "SG" && r0.res != "CYX" -> { /* SH laissé implicite : sans effet sur le score */ }
                    r0.res.startsWith("HI") && (nm == "ND1" || nm == "NE2") -> {
                        val hd = r0.hNames.contains("HD1"); val he = r0.hNames.contains("HE2")
                        val form = when {
                            r0.res == "HID" -> "D"; r0.res == "HIP" -> "P"; r0.res == "HIE" -> "E"
                            hd && he -> "P"; hd -> "D"; he -> "E"
                            else -> if (opt.ph < 6.5) "P" else "E"
                        }
                        val hasH = form == "P" || (form == "D" && nm == "ND1") || (form == "E" && nm == "NE2")
                        t = if (hasH) "N" else "NA"
                        if (hasH) {
                            val c1 = r0.at(if (nm == "ND1") "CG" else "CD2"); val c2 = r0.at("CE1")
                            if (c1 != null && c2 != null) h1("H" + nm.substring(1), hBis(p, pos(c1), pos(c2)))
                        }
                    }
                }
                if (t == "?") t = "NA"
                emit(r0.res, a.chain, a.resi, nm, p, t)
                for ((i, q) in hList.withIndex()) emit(r0.res, a.chain, a.resi, hName[i], q, "HD")
            }
            if (!linked && k > 0 && prev != null && prev.at("C") != null && n != null) warn.add("Rupture de chaîne avant ${r0.id}")
            if (hasOxt) { /* C-terminal : carboxylate, pas de H */ }
        }
    }
    if (opt.keepMetals) for (r in model.residues) {
        if (!r.het || r.atoms.size != 1) continue
        if (opt.chains != null && r.chain !in opt.chains) continue
        val a = r.atoms[0]
        if (a.el in METALS_OK) emit(r.res, a.chain, a.resi, a.name, pos(a), a.el)
    }
    if (opt.keepWater) for (r in model.residues) {
        if (!r.het || r.res !in WATER) continue
        val o = r.atoms.firstOrNull { it.el == "O" } ?: continue
        emit(r.res, o.chain, o.resi, "O", pos(o), "OA")
    }
    out.add("END")
    return ReceptorPdbqt(out.joinToString("\n") + "\n", atoms, warn)
}

/** Centre géométrique d'un résidu hétéro (le ligand co-cristallisé). */
fun residueCenter(r: PdbResidue): DoubleArray {
    var x = 0.0; var y = 0.0; var z = 0.0
    for (a in r.atoms) { x += a.x; y += a.y; z += a.z }
    val n = r.atoms.size.coerceAtLeast(1)
    return doubleArrayOf(x / n, y / n, z / n)
}

/** Élément chimique d'un atome du récepteur (déduit du type AutoDock). */
fun recElement(type: String): String = when (type) {
    "A" -> "C"; "HD" -> "H"; "OA" -> "O"; "SA", "S" -> "S"; "NA" -> "N"; else -> type
}

/** Résidus dont un atome est à moins de `cut` Å d'un point de la pose : retourne atomes (coordonnées de l'appli, y inversé) et liaisons. */
/** La poche autour d'une pose : les résidus voisins, et le nom à poser sur chaque carbone alpha.
 *  The pocket around a pose: the nearby residues, and the name to put on each alpha carbon.
 *  Comme dans la version PC (vue QTAIM/MM) : la pastille prend la place du carbone alpha, puisque
 *  c'est de lui que part la chaîne latérale ; posée ailleurs, elle ne se lit pas. Les hydrogènes
 *  des acides aminés ne sont pas repris : la vue doit rester lisible. */
class Pocket(val mol: Mol, val labels: Map<Int, String>)

fun pocketAround(rec: ReceptorPdbqt, pose: List<DoubleArray>, cut: Double = 4.5): Pocket {
    val keep = HashSet<String>()
    val c2 = cut * cut
    fun key(a: RecAtom) = "${a.chain}${a.resi}${a.res}"
    for (a in rec.atoms) {
        if (a.type == "HD") continue
        for (q in pose) { val dx = a.x - q[0]; val dy = a.y - q[1]; val dz = a.z - q[2]; if (dx * dx + dy * dy + dz * dz < c2) { keep.add(key(a)); break } }
    }
    val sel = rec.atoms.filter { key(it) in keep && it.type != "HD" }
    val atoms = sel.map { Atom(recElement(it.type), it.x.toFloat(), (-it.y).toFloat(), it.z.toFloat()) }
    val bonds = ArrayList<Bond>()
    for (i in atoms.indices) for (j in i + 1 until atoms.size) {
        val a = atoms[i]; val b = atoms[j]
        val dx = a.x - b.x; val dy = a.y - b.y; val dz = a.z - b.z
        if (dx * dx + dy * dy + dz * dz < (1.25f * bl(a.el, b.el)) * (1.25f * bl(a.el, b.el))) bonds.add(Bond(i, j, 1))
    }
    val multi = sel.map { it.chain }.distinct().size > 1
    val labels = HashMap<Int, String>()
    for ((_, idx) in sel.indices.groupBy { key(sel[it]) }) {
        val r0 = sel[idx[0]]
        if (r0.res !in AA) continue                       // ni l'eau ni les métaux ne sont des résidus
        val ca = idx.firstOrNull { sel[it].name == "CA" }
            ?: idx.maxByOrNull { i -> bonds.count { it.a == i || it.b == i } } ?: continue
        labels[ca] = r0.res + r0.resi + (if (multi) ":" + r0.chain else "")
    }
    return Pocket(Mol(atoms, bonds), labels)
}
