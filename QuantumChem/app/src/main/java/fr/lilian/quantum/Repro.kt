package fr.lilian.quantum

import java.math.BigDecimal
import java.math.RoundingMode
import java.security.MessageDigest

// Codes de reproductibilité « LIL1 » : même encodage que la version PC (lilian/repro/code.py), pour passer d'un appareil à l'autre.
//   LIL1,XTB,GFN2,OPTFREQ,ALPB:water,CHG:0,MULT:auto,TIGHT:1,MAXITER:500,PREOPT:1,XYZ:3fa9c1d0
//   LIL1,VINA,1IEP,DOCK,EXH:8,NP:9,BOX:20,SEED:1234,PH:7.4,SC:vina,ER:3,XYZ:3fa9c1d0

const val LIL_TAG = "LIL1"

/** Empreinte de la géométrie de départ : sha1 (8 premiers hex) de « El:x,y,z;… » à 4 décimales (arrondi pair, comme Python). */
fun xyzHash(els: List<String>, xyz: List<DoubleArray>): String {
    fun f(v: Double): String {
        val s = BigDecimal(v).setScale(4, RoundingMode.HALF_EVEN).toPlainString()
        return if ((v < 0.0 || 1.0 / v < 0.0) && !s.startsWith("-")) "-$s" else s     // Python écrit « -0.0000 »
    }
    val s = els.indices.joinToString(";") { i -> "${els[i]}:${f(xyz[i][0])},${f(xyz[i][1])},${f(xyz[i][2])}" }
    val d = MessageDigest.getInstance("SHA-1").digest(s.toByteArray(Charsets.UTF_8))
    return d.joinToString("") { "%02x".format(it) }.substring(0, 8)
}

/** Hash d'une molécule de l'appli (y inversé : on hache les coordonnées physiques, relues depuis le texte xyz à 6 décimales). */
fun molHash(m: Mol): String {
    val els = m.atoms.map { it.el }
    val xyz = m.atoms.map { a ->
        doubleArrayOf(String.format(java.util.Locale.US, "%.6f", a.x.toDouble()).toDouble(),
            String.format(java.util.Locale.US, "%.6f", (-a.y).toDouble()).toDouble(),
            String.format(java.util.Locale.US, "%.6f", a.z.toDouble()).toDouble())
    }
    return xyzHash(els, xyz)
}

private fun b(v: Boolean) = if (v) "1" else "0"

/** Réglages d'un calcul xtb (ce qui change le résultat). */
class XtbCode(
    val level: String = "GFN2",            // GFN2 | GFN1 | GFNFF
    val task: String = "opt",              // sp opt freq optfreq esp esp_opt fukui fukui_opt props scan
    val solvent: String = "",              // « ALPB:water » ou vide
    val charge: Int = 0,
    val mult: Int = 0,                     // 0 = auto
    val tight: Boolean = false,
    val maxiter: Int = 500,
    val preopt: Boolean = true,
    val cons: List<Triple<Int, Int, Double>> = emptyList(),    // 0-based
    val scanPair: Pair<Int, Int>? = null, val scanD1: Double = 0.0, val scanN: Int = 0, val scanFreq: Boolean = false,
    val args: String = "",
    val xyz: String = ""
)

fun encodeXtb(p: XtbCode): String {
    val parts = ArrayList<String>()
    parts += listOf(LIL_TAG, "XTB", p.level, p.task.uppercase())
    if (p.solvent.isNotEmpty()) parts += p.solvent
    if (p.scanPair != null) {
        parts += "PAIR:${p.scanPair.first + 1}-${p.scanPair.second + 1}"
        parts += "D1:" + String.format(java.util.Locale.US, "%.3f", p.scanD1)
        parts += "N:${p.scanN}"
        parts += "FREQ:" + b(p.scanFreq)
    }
    parts += "CHG:${p.charge}"
    parts += "MULT:" + (if (p.mult != 0) p.mult.toString() else "auto")
    parts += "TIGHT:" + b(p.tight)
    parts += "MAXITER:${p.maxiter}"
    parts += "PREOPT:" + b(p.preopt)
    if (p.cons.isNotEmpty()) parts += "CONS:" + p.cons.joinToString(";") { String.format(java.util.Locale.US, "%d-%d=%.3f", it.first + 1, it.second + 1, it.third) }
    if (p.args.isNotBlank()) parts += "ARGS:" + p.args.trim().replace(" ", "~")
    if (p.xyz.isNotEmpty()) parts += "XYZ:${p.xyz}"
    return parts.joinToString(",")
}

/** Nettoie un code collé depuis une phrase (ponctuation finale/initiale) et le découpe ; null si ce n'est pas un code LIL1. */
fun splitCode(raw: String): List<String>? {
    var c = raw.trim()
    while (c.isNotEmpty() && c.last() in ".,;:)]}>\u00bb\u201d\"'") c = c.dropLast(1).trimEnd()
    while (c.isNotEmpty() && c.first() in "([{<\u00ab\u201c\"'") c = c.drop(1).trimStart()
    val t = c.trim().split(",").map { it.trim() }.filter { it.isNotEmpty() }
    if (t.size < 4 || t[0] != LIL_TAG) return null
    return t
}

/** Lit un code XTB ; null si ce n'est pas un code XTB lisible. */
fun decodeXtb(raw: String): XtbCode? {
    val t = splitCode(raw) ?: return null
    if (t[1].uppercase() != "XTB") return null
    var solvent = ""; var charge = 0; var mult = 0; var tight = false; var maxiter = 500; var preopt = true
    val cons = ArrayList<Triple<Int, Int, Double>>()
    var pair: Pair<Int, Int>? = null; var d1 = 0.0; var n = 0; var sf = false; var args = ""; var xyz = ""
    try {
        for (tok in t.drop(4)) {
            val k = tok.substringBefore(":").uppercase(); val v = tok.substringAfter(":", "")
            when (k) {
                "ALPB", "PCM" -> solvent = tok
                "CHG" -> charge = v.toInt()
                "MULT" -> mult = if (v == "auto") 0 else v.toInt()
                "TIGHT" -> tight = v == "1"
                "MAXITER" -> maxiter = v.toInt()
                "PREOPT" -> preopt = v == "1"
                "PAIR" -> { val a = v.substringBefore("-").toInt() - 1; val bb = v.substringAfter("-").toInt() - 1; pair = a to bb }
                "D1" -> d1 = v.toDouble()
                "N" -> n = v.toInt()
                "FREQ" -> sf = v == "1"
                "CONS" -> for (c in v.split(";")) {
                    if (c.isBlank()) continue
                    val pr = c.substringBefore("="); val d = c.substringAfter("=").toDouble()
                    cons.add(Triple(pr.substringBefore("-").toInt() - 1, pr.substringAfter("-").toInt() - 1, d))
                }
                "ARGS" -> args = v.replace("~", " ")
                "XYZ" -> xyz = v
            }
        }
    } catch (e: Exception) { return null }
    return XtbCode(t[2], t[3].lowercase(), solvent, charge, mult, tight, maxiter, preopt, cons, pair, d1, n, sf, args, xyz)
}

// ---- tâche déduite des mots-clés cochés (même table que qm/catalog.py : resolve_task / MOTS_CLES_PAR_TACHE) ----
fun resolveTask(sel: Set<String>): String {
    val geom = if ("opt" in sel) "opt" else if ("sp" in sel) "sp" else ""
    if ("fukui" in sel) return if (geom == "opt") "fukui_opt" else "fukui"
    if ("esp" in sel) return if (geom == "opt") "esp_opt" else "esp"
    if ("freq" in sel) return if (geom == "opt") "optfreq" else "freq"
    if (geom == "opt") return "opt"
    return if (geom == "sp") "sp" else "props"
}

fun keywordsForTask(task: String): Set<String>? = when (task.lowercase()) {
    "sp" -> setOf("sp"); "opt" -> setOf("opt"); "freq" -> setOf("freq"); "optfreq" -> setOf("opt", "freq")
    "esp" -> setOf("esp"); "esp_opt" -> setOf("esp", "opt"); "fukui" -> setOf("fukui"); "fukui_opt" -> setOf("fukui", "opt")
    "props" -> emptySet(); else -> null
}

/**
 * Codes à produire pour un jeu de cases cochées. La version PC ne connaît qu'UNE tâche par code (Fukui l'emporte sur ESP, qui l'emporte sur
 * freq) : pour ne rien perdre, on écrit un code par grandeur demandée, chacun relançable tel quel sur PC.
 */
fun tasksForChecked(sel: Set<String>): List<String> {
    val out = ArrayList<String>()
    val geom = sel.filter { it == "opt" || it == "sp" }.toSet()
    val base = geom + (if ("freq" in sel) setOf("freq") else emptySet())
    if (base.isNotEmpty()) out.add(resolveTask(base))
    if ("esp" in sel) out.add(resolveTask(geom + "esp"))
    if ("fukui" in sel) out.add(resolveTask(geom + "fukui"))
    if (out.isEmpty()) out.add("props")
    return out.distinct()
}

// ---- docking Vina ----
class DockCode(
    val targets: List<String> = emptyList(),
    val exhaustiveness: Int = 8, val nPoses: Int = 9, val box: Double = 20.0, val seed: Long = 0, val ph: Double = 7.4,
    val scoring: String = "vina", val energyRange: Double = 3.0,
    val center: List<Double>? = null, val keepWater: Boolean = false, val metals: List<String> = emptyList(),
    val chains: List<String> = emptyList(), val ligandResn: String = "", val altloc: String = "A",
    val dropResidues: List<String> = emptyList(), val xyz: String = ""
)

fun encodeDock(p: DockCode): String {
    fun g(v: Double) = if (v == Math.rint(v) && Math.abs(v) < 1e9) v.toLong().toString() else java.math.BigDecimal(v).round(java.math.MathContext(6)).stripTrailingZeros().toPlainString()
    val parts = ArrayList<String>()
    parts += listOf(LIL_TAG, "VINA", p.targets.joinToString(";"), "DOCK", "EXH:${p.exhaustiveness}", "NP:${p.nPoses}", "BOX:${g(p.box)}",
        "SEED:${p.seed}", "PH:${g(p.ph)}", "SC:${p.scoring}", "ER:${Math.round(p.energyRange)}")
    if (p.center != null) parts += "CTR:" + p.center.joinToString(";") { g(it) }
    if (p.keepWater) parts += "WAT:1"
    if (p.metals.isNotEmpty()) parts += "MET:" + p.metals.joinToString(";")
    if (p.chains.isNotEmpty()) parts += "CH:" + p.chains.joinToString(";")
    if (p.ligandResn.isNotEmpty()) parts += "LIG:" + p.ligandResn
    if (p.altloc.isNotEmpty() && p.altloc != "A") parts += "ALT:" + p.altloc
    if (p.dropResidues.isNotEmpty()) parts += "DROP:" + p.dropResidues.joinToString(";")
    if (p.xyz.isNotEmpty()) parts += "XYZ:" + p.xyz
    return parts.joinToString(",")
}

fun decodeDock(raw: String): DockCode? {
    val t = splitCode(raw) ?: return null
    if (t[1].uppercase() != "VINA") return null
    var exh = 8; var np = 9; var box = 20.0; var seed = 0L; var ph = 7.4; var sc = "vina"; var er = 3.0
    var ctr: List<Double>? = null; var wat = false; var met = emptyList<String>(); var ch = emptyList<String>(); var lig = ""; var alt = "A"
    var drop = emptyList<String>(); var xyz = ""
    try {
        for (tok in t.drop(4)) {
            val k = tok.substringBefore(":").uppercase(); val v = tok.substringAfter(":", "")
            when (k) {
                "EXH" -> exh = v.toInt(); "NP" -> np = v.toInt(); "BOX" -> box = v.toDouble(); "SEED" -> seed = v.toLong()
                "PH" -> ph = v.toDouble(); "SC" -> sc = v; "ER" -> er = v.toDouble()
                "CTR" -> ctr = v.split(";").map { it.toDouble() }
                "WAT" -> wat = v == "1"; "MET" -> met = v.split(";"); "CH" -> ch = v.split(";"); "LIG" -> lig = v
                "ALT" -> alt = v; "DROP" -> drop = v.split(";"); "XYZ" -> xyz = v
            }
        }
    } catch (e: Exception) { return null }
    return DockCode(t[2].split(";"), exh, np, box, seed, ph, sc, er, ctr, wat, met, ch, lig, alt, drop, xyz)
}
