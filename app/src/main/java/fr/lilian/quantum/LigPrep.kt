package fr.lilian.quantum

import kotlin.math.sqrt

// Préparation d'un ligand pour AutoDock Vina (équivalent allégé de Meeko) : types AD4, H non polaires fusionnés,
// arbre de torsions, écriture PDBQT. Code pur (aucune dépendance Android).

/** Un ligand prêt à docker. `pdbqt` est le texte ; `order` donne, pour chaque atome écrit, l'indice dans la molécule d'origine. */
class LigandPdbqt(val pdbqt: String, val order: List<Int>, val types: List<String>, val torsdof: Int)

private val metalsSet = setOf("Zn", "Mg", "Mn", "Ca", "Fe", "Cu", "Ni", "Co", "Na", "K")

/** Aromaticité simplifiée (Hückel par cycle, cycles de 5 à 7 atomes, tous les atomes plans). */
fun aromaticAtoms(m: Mol): BooleanArray {
    val n = m.atoms.size
    val adj = List(n) { ArrayList<Int>() }
    val ord = HashMap<Long, Int>()
    for (b in m.bonds) { adj[b.a].add(b.b); adj[b.b].add(b.a); ord[key(b.a, b.b)] = b.o }
    val adjA = adj.map { it.toIntArray() }
    val rings = findRings(n, adjA, BooleanArray(n) { m.atoms[it].el != "H" })
    val aro = BooleanArray(n)
    val inAnyRing = BooleanArray(n); for (r in rings) for (a in r) inAnyRing[a] = true
    val inRingBond = HashMap<Long, Boolean>()
    // candidat : tous les atomes du cycle ont un électron π (ou 2 pour N/O/S à paire libre) ; le nombre total doit être 4k+2
    fun pi(a: Int, ring: IntArray): Int {
        val el = m.atoms[a].el
        val nb = adjA[a].filter { m.atoms[it].el != "H" || true }
        val deg = nb.size
        var dbl = 0; var dblIn = 0; var dblOut = 0; var trip = false
        for (v in nb) {
            val o = ord[key(a, v)] ?: 1
            if (o == 2) { dbl++; if (v in ring) dblIn++ else dblOut++ }
            if (o == 3) trip = true
        }
        if (trip) return -1
        return when (el) {
            "C" -> when {
                dblIn == 1 -> 1
                dblOut == 1 -> { // C=O exocyclique : contribue 0 si l'autre atome est plus électronégatif (pyridone), sinon 1
                    val o = nb.first { (ord[key(a, it)] ?: 1) == 2 && it !in ring }
                    if (inAnyRing[o]) 1 else 0
                }
                deg == 3 && dbl == 0 -> -1
                else -> -1
            }
            "N" -> when {
                dblIn == 1 -> 1
                dbl == 0 && deg == 3 -> 2          // pyrrole / N-substitué
                dbl == 0 && deg == 2 -> 2          // N(H) sans H explicite : traité comme pyrrole
                dblOut == 1 -> 1
                else -> -1
            }
            "O", "S" -> if (dbl == 0 && deg == 2) 2 else -1
            "B" -> if (dblIn == 1) 1 else if (dbl == 0 && deg == 3) 0 else -1
            else -> -1
        }
    }
    for (r in rings) {
        if (r.size !in 5..7) continue
        var tot = 0; var ok = true
        for (a in r) { val p = pi(a, r); if (p < 0) { ok = false; break }; tot += p }
        if (!ok) continue
        if ((tot - 2) % 4 == 0 && tot >= 2) for (a in r) aro[a] = true
    }
    // cycles dont tous les atomes sont déjà aromatiques via des cycles voisins (fusion) : on les accepte
    var changed = true
    while (changed) {
        changed = false
        for (r in rings) if (r.size in 5..7 && !r.all { aro[it] } && r.all { aro[it] || pi(it, r) >= 1 } && r.count { aro[it] } >= 2) {
            // anneau fusionné à un système aromatique, tous atomes sp2 : (ex. azulène exclu par comptage)
            var tot = 0; for (a in r) tot += pi(a, r)
            if ((tot - 2) % 4 == 0) { for (a in r) if (!aro[a]) { aro[a] = true; changed = true } }
        }
    }
    return aro
}

private fun key(a: Int, b: Int): Long = if (a < b) a.toLong() * 100000 + b else b.toLong() * 100000 + a

/** Types AutoDock4 de chaque atome (H non polaires : "" = à fusionner). Règles alignées sur Meeko (vérifiées sur un jeu de ~45 molécules). */
fun ad4Types(m: Mol, aro: BooleanArray = aromaticAtoms(m)): List<String> {
    val n = m.atoms.size
    val adj = List(n) { ArrayList<Int>() }
    val ord = HashMap<Long, Int>()
    for (b in m.bonds) { adj[b.a].add(b.b); adj[b.b].add(b.a); ord[key(b.a, b.b)] = b.o }
    fun unsat(a: Int) = aro[a] || adj[a].any { (ord[key(a, it)] ?: 1) >= 2 }
    return List(n) { i ->
        val el = m.atoms[i].el
        val nb = adj[i]
        val hasH = nb.any { m.atoms[it].el == "H" }
        val dbl = nb.count { (ord[key(i, it)] ?: 1) == 2 }
        val trip = nb.any { (ord[key(i, it)] ?: 1) == 3 }
        val valence = nb.sumOf { ord[key(i, it)] ?: 1 }
        when (el) {
            "H" -> if (nb.isNotEmpty() && m.atoms[nb[0]].el in setOf("N", "O", "S")) "HD" else ""
            "C" -> if (aro[i]) "A" else "C"
            "N" -> when {
                valence >= 4 -> "N"                                         // ammonium, nitro, N-oxyde…
                aro[i] -> if (nb.size == 2 && !hasH) "NA" else "N"
                trip -> "NA"
                dbl >= 1 && nb.size == 2 -> "NA"                           // imine, azo, =NH
                nb.any { unsat(it) } -> "N"                                // paire libre délocalisée (amide, aniline…)
                else -> "NA"                                               // amine tertiaire aliphatique
            }
            "O" -> "OA"
            "S" -> if (aro[i]) "S" else if (nb.size <= 2) "SA" else "S"
            "P", "F", "Cl", "Br", "I", "B", "Si" -> el
            else -> el
        }
    }
}

/** Plus petite distance (en nombre de liaisons) nécessaire : retourne les liaisons rotatives (indices dans m.bonds). */
fun rotatableBonds(m: Mol, aro: BooleanArray): List<Int> {
    val n = m.atoms.size
    val adj = List(n) { ArrayList<Int>() }
    val ord = HashMap<Long, Int>()
    for (b in m.bonds) { adj[b.a].add(b.b); adj[b.b].add(b.a); ord[key(b.a, b.b)] = b.o }
    val adjA = adj.map { it.toIntArray() }
    val rings = findRings(n, adjA, BooleanArray(n) { true })
    val ringBond = HashSet<Long>()
    for (r in rings) for (k in r.indices) ringBond.add(key(r[k], r[(k + 1) % r.size]))
    fun heavyDeg(a: Int) = adj[a].count { m.atoms[it].el != "H" || (adj[it].isNotEmpty() && m.atoms[adj[it][0]].el in setOf("N", "O", "S")) }
    fun isCap(a: Int, other: Int): Boolean {   // CX3 trihalogéné ou tert-butyle : rotation sans effet
        if (m.atoms[a].el != "C") return false
        val o = adj[a].filter { it != other && m.atoms[it].el != "H" }
        if (o.size == 3 && o.all { m.atoms[it].el in setOf("F", "Cl", "Br", "I") } && o.map { m.atoms[it].el }.toSet().size == 1) return true
        if (o.size == 3 && o.all { m.atoms[it].el == "C" && adj[it].count { h -> m.atoms[h].el != "H" } == 1 }) return true
        return false
    }
    fun isAmide(a: Int, b: Int): Boolean {
        // C(=O)–N : liaison C–N d'amide (ou thioamide)
        fun amideCN(c: Int, nn: Int): Boolean {
            if (m.atoms[c].el != "C" || m.atoms[nn].el != "N" || aro[c]) return false
            return adj[c].any { it != nn && m.atoms[it].el in setOf("O", "S", "N") && (ord[key(c, it)] ?: 1) == 2 }
        }
        return amideCN(a, b) || amideCN(b, a)
    }
    val res = ArrayList<Int>()
    for ((idx, b) in m.bonds.withIndex()) {
        if (b.o != 1) continue
        if (m.atoms[b.a].el == "H" || m.atoms[b.b].el == "H") continue
        if (key(b.a, b.b) in ringBond) continue
        if (heavyDeg(b.a) < 2 || heavyDeg(b.b) < 2) continue
        if (isAmide(b.a, b.b)) continue
        if (isCap(b.a, b.b) || isCap(b.b, b.a)) continue
        res.add(idx)
    }
    return res
}

/** Prépare un ligand. `m` : coordonnées de l'application (y vers le bas : le PDBQT reçoit −y). Hydrogènes explicites requis. */
fun prepareLigand(m: Mol, name: String = "LIG", flipY: Boolean = true): LigandPdbqt {
    val n = m.atoms.size
    val aro = aromaticAtoms(m)
    val types = ad4Types(m, aro)
    val keep = (0 until n).filter { types[it] != "" }
    val newIdx = HashMap<Int, Int>(); keep.forEachIndexed { k, o -> newIdx[o] = k }
    val adj = List(n) { ArrayList<Int>() }
    for (b in m.bonds) { adj[b.a].add(b.b); adj[b.b].add(b.a) }
    val rot = rotatableBonds(m, aro).map { m.bonds[it] }
    val rotSet = HashSet<Long>(rot.map { key(it.a, it.b) })
    // pièces rigides : composantes connexes des atomes conservés sans franchir les liaisons rotatives
    val piece = IntArray(n) { -1 }
    var np = 0
    for (s in keep) if (piece[s] < 0) {
        val st = ArrayDeque<Int>(); st.add(s); piece[s] = np
        while (st.isNotEmpty()) {
            val u = st.removeLast()
            for (v in adj[u]) if (types[v] != "" && piece[v] < 0 && key(u, v) !in rotSet) { piece[v] = np; st.add(v) }
        }
        np++
    }
    // H non polaires fusionnés : on les rattache à la pièce de leur atome lourd (inutile ici : ils sont écartés)
    // graphe des pièces
    val padj = List(np) { ArrayList<Pair<Int, Pair<Int, Int>>>() }   // pièce -> (pièce voisine, (atome ici, atome là))
    for (b in rot) {
        if (types[b.a] == "" || types[b.b] == "") continue
        padj[piece[b.a]].add(piece[b.b] to (b.a to b.b)); padj[piece[b.b]].add(piece[b.a] to (b.b to b.a))
    }
    // racine : pièce qui minimise la taille de la plus grosse branche
    val sizeP = IntArray(np); for (a in keep) sizeP[piece[a]]++
    fun maxBranch(root: Int): Int {
        var worst = 0
        fun sub(p: Int, par: Int): Int { var s = sizeP[p]; for ((q, _) in padj[p]) if (q != par) s += sub(q, p); return s }
        for ((q, _) in padj[root]) worst = maxOf(worst, sub(q, root))
        return worst
    }
    var root = 0; var rw = Int.MAX_VALUE
    for (p in 0 until np) { val w = maxBranch(p); if (w < rw || (w == rw && sizeP[p] > sizeP[root])) { rw = w; root = p } }
    // sérialisation
    val order = ArrayList<Int>()
    val lines = ArrayList<String>()
    val serial = HashMap<Int, Int>()
    fun coord(a: Int): String {
        val at = m.atoms[a]
        val y = if (flipY) -at.y else at.y
        return String.format(java.util.Locale.US, "%8.3f%8.3f%8.3f", at.x, y, at.z)
    }
    val counts = HashMap<String, Int>()
    fun atomLine(a: Int): String {
        val s = order.size + 1
        serial[a] = s; order.add(a)
        val el = m.atoms[a].el
        val c = (counts[el] ?: 0) + 1; counts[el] = c
        val nm = (el + c).take(4).padEnd(4)
        return String.format(java.util.Locale.US, "ATOM  %5d %s %-3s A%4d    %s  1.00  0.00    %6.3f %-2s", s, nm, "LIG".take(3), 1, coord(a), 0.0, types[a])
    }
    fun emit(p: Int, par: Int, enter: Int) {
        // atomes de la pièce p : on écrit l'atome d'entrée en premier (pour BRANCH), puis les autres
        val atoms = keep.filter { piece[it] == p }
        for (a in atoms.sortedBy { if (it == enter) 0 else 1 }) lines.add(atomLine(a))
        for ((q, ab) in padj[p]) {
            if (q == par) continue
            lines.add("") // réservé pour BRANCH
            val at = lines.size - 1
            val childFirstIndex = lines.size
            emit(q, p, ab.second)
            lines[at] = String.format("BRANCH %3d %3d", serial[ab.first]!!, serial[ab.second]!!)
            lines.add(String.format("ENDBRANCH %3d %3d", serial[ab.first]!!, serial[ab.second]!!))
        }
    }
    lines.add("ROOT")
    // la racine : ses atomes sont écrits avant ENDROOT ; les branches viennent ensuite
    run {
        val atoms = keep.filter { piece[it] == root }
        for (a in atoms) lines.add(atomLine(a))
        lines.add("ENDROOT")
        for ((q, ab) in padj[root]) {
            lines.add("")
            val at = lines.size - 1
            emit(q, root, ab.second)
            lines[at] = String.format("BRANCH %3d %3d", serial[ab.first]!!, serial[ab.second]!!)
            lines.add(String.format("ENDBRANCH %3d %3d", serial[ab.first]!!, serial[ab.second]!!))
        }
    }
    val sb = StringBuilder()
    sb.append("REMARK  ").append(rot.size).append(" active torsions\n")
    sb.append("REMARK  Name = ").append(name).append("\n")
    for (l in lines) sb.append(l).append('\n')
    sb.append("TORSDOF ").append(rot.size).append('\n')
    return LigandPdbqt(sb.toString(), order, order.map { types[it] }, rot.size)
}
