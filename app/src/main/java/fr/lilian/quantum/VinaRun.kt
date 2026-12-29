package fr.lilian.quantum

import android.content.Context
import java.io.File
import java.net.HttpURLConnection
import java.net.URL
import java.util.Locale

// Exécution d'AutoDock Vina (binaire natif libvina.so) et lecture des résultats.

class VinaPose(val score: Double, val lb: Double, val ub: Double, val xyz: List<DoubleArray>)

class VinaParams(
    val exhaustiveness: Int = 8,
    val numModes: Int = 9,
    val energyRange: Double = 3.0,
    val seed: Int = 0,
    val cpu: Int = 0,
    val center: DoubleArray = doubleArrayOf(0.0, 0.0, 0.0),
    val box: Double = 20.0,
    val scoring: String = "vina"
)

class VinaResult(val code: Int, val log: String, val poses: List<VinaPose>, val outText: String)

/** Lit les modèles d'un PDBQT de sortie Vina : `REMARK VINA RESULT:  score  lb  ub` puis les lignes ATOM. */
fun parseVinaOut(text: String): List<VinaPose> {
    val res = ArrayList<VinaPose>()
    var sc = 0.0; var lb = 0.0; var ub = 0.0
    var cur: ArrayList<DoubleArray>? = null
    for (l in text.lineSequence()) {
        when {
            l.startsWith("MODEL") -> cur = ArrayList()
            l.startsWith("REMARK VINA RESULT") -> {
                val t = l.substringAfter(":").trim().split(Regex("\\s+"))
                sc = t.getOrNull(0)?.toDoubleOrNull() ?: 0.0; lb = t.getOrNull(1)?.toDoubleOrNull() ?: 0.0; ub = t.getOrNull(2)?.toDoubleOrNull() ?: 0.0
            }
            (l.startsWith("ATOM") || l.startsWith("HETATM")) && cur != null && l.length >= 54 ->
                cur.add(doubleArrayOf(l.substring(30, 38).trim().toDouble(), l.substring(38, 46).trim().toDouble(), l.substring(46, 54).trim().toDouble()))
            l.startsWith("ENDMDL") -> { cur?.let { res.add(VinaPose(sc, lb, ub, it)) }; cur = null }
        }
    }
    return res
}

/** Les atomes d'un PDBQT de sortie sont écrits dans l'ordre d'entrée : on retrouve la position de chaque atome du ligand. */
fun poseAtomsToMol(lig: Mol, order: List<Int>, p: VinaPose): Mol {
    // seuls les atomes écrits (lourds + H polaires) sont conservés
    val idx = HashMap<Int, Int>(); order.forEachIndexed { k, o -> idx[o] = k }
    val atoms = ArrayList<Atom>(); val map = HashMap<Int, Int>()
    for ((k, o) in order.withIndex()) {
        val a = lig.atoms[o]
        val q = p.xyz.getOrNull(k) ?: continue
        map[o] = atoms.size
        atoms.add(Atom(a.el, q[0].toFloat(), (-q[1]).toFloat(), q[2].toFloat()))
    }
    val bonds = lig.bonds.filter { map.containsKey(it.a) && map.containsKey(it.b) }.map { Bond(map[it.a]!!, map[it.b]!!, it.o) }
    return Mol(atoms, bonds)
}

fun vinaRun(ctx: Context, rec: String, lig: String, p: VinaParams, tick: (File) -> Unit = {}): VinaResult {
    val dir = File(ctx.cacheDir, "vina").apply { mkdirs() }
    dir.listFiles()?.forEach { it.delete() }
    File(dir, "rec.pdbqt").writeText(rec)
    File(dir, "lig.pdbqt").writeText(lig)
    val exe = File(ctx.applicationInfo.nativeLibraryDir, "libvina.so")
    if (!exe.exists()) return VinaResult(-1, "libvina.so absent (voir vina.yml / README)", emptyList(), "")
    val f = { v: Double -> String.format(Locale.US, "%.3f", v) }
    val cmd = arrayListOf(
        exe.absolutePath, "--receptor", "rec.pdbqt", "--ligand", "lig.pdbqt", "--out", "out.pdbqt",
        "--center_x", f(p.center[0]), "--center_y", f(p.center[1]), "--center_z", f(p.center[2]),
        "--size_x", f(p.box), "--size_y", f(p.box), "--size_z", f(p.box),
        "--exhaustiveness", p.exhaustiveness.toString(), "--num_modes", p.numModes.toString(),
        "--energy_range", f(p.energyRange), "--scoring", p.scoring
    )
    if (p.seed != 0) { cmd.add("--seed"); cmd.add(p.seed.toString()) }
    cmd.add("--cpu"); cmd.add(maxOf(1, if (p.cpu > 0) p.cpu else Runtime.getRuntime().availableProcessors()).toString())
    val pb = ProcessBuilder(cmd).directory(dir).redirectErrorStream(true)
    val env = pb.environment()
    env["GLIBC_TUNABLES"] = "glibc.pthread.rseq=0"
    env["HOME"] = dir.absolutePath
    return try {
        val pr = pb.start()
        curProc = pr
        var out = ""
        val th = Thread { out = pr.inputStream.bufferedReader().readText() }
        th.start()
        while (th.isAlive) { tick(dir); Thread.sleep(600) }
        th.join()
        val c = pr.waitFor()
        curProc = null
        val o = File(dir, "out.pdbqt").takeIf { it.exists() }?.readText() ?: ""
        VinaResult(c, out, parseVinaOut(o), o)
    } catch (e: Exception) { VinaResult(-2, "Erreur: " + e.message, emptyList(), "") }
}

/** Télécharge un PDB depuis rcsb.org (seule opération réseau de l'appli) ; copie en cache dans filesDir/pdb. */
fun fetchPdb(ctx: Context, code: String): Pair<String?, String> {
    val id = code.trim().uppercase()
    if (!Regex("[0-9A-Z]{4}").matches(id)) return null to "Code PDB invalide / Invalid PDB code"
    val dir = File(ctx.filesDir, "pdb").apply { mkdirs() }
    val cache = File(dir, "$id.pdb")
    if (cache.exists() && cache.length() > 100) return cache.readText() to ""
    return try {
        val c = URL("https://files.rcsb.org/download/$id.pdb").openConnection() as HttpURLConnection
        c.connectTimeout = 15000; c.readTimeout = 60000
        if (c.responseCode != 200) return null to "HTTP ${c.responseCode}"
        val t = c.inputStream.bufferedReader().readText()
        cache.writeText(t)
        t to ""
    } catch (e: Exception) { null to (e.message ?: "réseau / network") }
}

/** Complexe récepteur + pose au format PDB (pour l'export). */
fun complexPdb(rec: ReceptorPdbqt, lig: Mol): String {
    val sb = StringBuilder()
    var s = 0
    for (a in rec.atoms) {
        s++
        val el = if (a.type == "A") "C" else if (a.type == "HD") "H" else a.type.take(1)
        sb.append(String.format(Locale.US, "ATOM  %5d %-4s %-3s %c%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n",
            s % 100000, if (a.name.length < 4) " " + a.name else a.name, a.res, a.chain, a.resi % 10000, a.x, a.y, a.z, el))
    }
    for ((i, a) in lig.atoms.withIndex()) {
        s++
        sb.append(String.format(Locale.US, "HETATM%5d %-4s %-3s %c%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n",
            s % 100000, (a.el + (i + 1)).take(4), "LIG", 'Z', 1, a.x, -a.y, a.z, a.el))
    }
    sb.append("END\n")
    return sb.toString()
}
