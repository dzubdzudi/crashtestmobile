package fr.lilian.quantum

import java.util.concurrent.atomic.AtomicInteger
import java.util.stream.IntStream
import kotlin.math.PI
import kotlin.math.abs
import kotlin.math.cos
import kotlin.math.ceil
import kotlin.math.max
import kotlin.math.min
import kotlin.math.sin
import kotlin.math.sqrt

// Carte du potentiel électrostatique (ESP) à partir d'une fonction d'onde GFN2-xTB (fichier Molden).
// Même méthode que la version PC (qm/xtb_esp.py) :
//   V(r) = Σ_A Zeff_A / |r − R_A|  −  ∫ ρ(r') / |r − r'| d³r'
// Le terme électronique est une convolution avec 1/r calculée par transformée de Fourier (grille doublée).
// Zeff = électrons de VALENCE (la densité xtb n'a pas d'électrons de cœur).

const val BOHR = 0.52917721092
const val HARTREE_KCAL = 627.5094740631
const val AUTO_CUBE = 2.3800774

val VALENCE_E: Map<String, Int> = mapOf(
    "H" to 1, "He" to 2, "Li" to 1, "Be" to 2, "B" to 3, "C" to 4, "N" to 5, "O" to 6, "F" to 7, "Ne" to 8,
    "Na" to 1, "Mg" to 2, "Al" to 3, "Si" to 4, "P" to 5, "S" to 6, "Cl" to 7, "Ar" to 8, "K" to 1, "Ca" to 2,
    "Sc" to 3, "Ti" to 4, "V" to 5, "Cr" to 6, "Mn" to 7, "Fe" to 8, "Co" to 9, "Ni" to 10, "Cu" to 11, "Zn" to 12,
    "Ga" to 3, "Ge" to 4, "As" to 5, "Se" to 6, "Br" to 7, "Kr" to 8, "I" to 7
)

class EspQuality(val nPot: Int, val nRho: Int)
val ESP_QUALITIES = listOf(EspQuality(40, 56), EspQuality(56, 72), EspQuality(64, 96))

/** Résultat : maillage de la surface d'isodensité + potentiel interpolé sur chaque sommet (hartree). */
class EspResult(
    val mesh: Mesh, val vertexV: FloatArray, val vmin: Double, val vmax: Double, val vsurfMin: Double, val vsurfMax: Double,
    val edgeKcal: Double, val log: List<String>
)

// ---- FFT complexe (radix-2 itératif) ----
private fun fft1(re: DoubleArray, im: DoubleArray, inv: Boolean) {
    val n = re.size
    var j = 0
    for (i in 1 until n) {
        var bit = n shr 1
        while ((j and bit) != 0) { j = j xor bit; bit = bit shr 1 }
        j = j xor bit
        if (i < j) { val tr = re[i]; re[i] = re[j]; re[j] = tr; val ti = im[i]; im[i] = im[j]; im[j] = ti }
    }
    var len = 2
    while (len <= n) {
        val ang = 2 * PI / len * (if (inv) 1 else -1)
        val wr = cos(ang); val wi = sin(ang)
        var i = 0
        while (i < n) {
            var cr = 1.0; var ci = 0.0
            for (k in 0 until len / 2) {
                val a = i + k; val b = i + k + len / 2
                val xr = re[b] * cr - im[b] * ci; val xi = re[b] * ci + im[b] * cr
                re[b] = re[a] - xr; im[b] = im[a] - xi
                re[a] += xr; im[a] += xi
                val nr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = nr
            }
            i += len
        }
        len = len shl 1
    }
    if (inv) for (i in 0 until n) { re[i] /= n.toDouble(); im[i] /= n.toDouble() }
}

/** FFT 3D sur un cube N³ rangé [x][y][z] (parallèle sur les lignes). */
fun fft3(re: DoubleArray, im: DoubleArray, N: Int, inv: Boolean) {
    // axe z : lignes contiguës
    IntStream.range(0, N * N).parallel().forEach { l ->
        val r = DoubleArray(N); val i2 = DoubleArray(N)
        System.arraycopy(re, l * N, r, 0, N); System.arraycopy(im, l * N, i2, 0, N)
        fft1(r, i2, inv)
        System.arraycopy(r, 0, re, l * N, N); System.arraycopy(i2, 0, im, l * N, N)
    }
    // axe y
    IntStream.range(0, N).parallel().forEach { x ->
        val r = DoubleArray(N); val i2 = DoubleArray(N)
        for (z in 0 until N) {
            for (y in 0 until N) { r[y] = re[(x * N + y) * N + z]; i2[y] = im[(x * N + y) * N + z] }
            fft1(r, i2, inv)
            for (y in 0 until N) { re[(x * N + y) * N + z] = r[y]; im[(x * N + y) * N + z] = i2[y] }
        }
    }
    // axe x
    IntStream.range(0, N).parallel().forEach { y ->
        val r = DoubleArray(N); val i2 = DoubleArray(N)
        for (z in 0 until N) {
            for (x in 0 until N) { r[x] = re[(x * N + y) * N + z]; i2[x] = im[(x * N + y) * N + z] }
            fft1(r, i2, inv)
            for (x in 0 until N) { re[(x * N + y) * N + z] = r[x]; im[(x * N + y) * N + z] = i2[x] }
        }
    }
}

/** ∫ ρ(r')/|r−r'| d³r' (hartree par électron) ; ρ en e/bohr³, pas en bohr. Grille doublée puis arrondie à une puissance de 2. */
fun electronicPotential(rho: DoubleArray, n: Int, h: Double): DoubleArray {
    var N = 1; while (N < 2 * n) N = N shl 1
    val kr = DoubleArray(N * N * N); val ki = DoubleArray(N * N * N)
    val fold = DoubleArray(N) { min(it, N - it) * h }
    for (x in 0 until N) for (y in 0 until N) for (z in 0 until N) {
        val r = sqrt(fold[x] * fold[x] + fold[y] * fold[y] + fold[z] * fold[z])
        kr[(x * N + y) * N + z] = if (r > 0) 1.0 / r else AUTO_CUBE / h
    }
    val rr = DoubleArray(N * N * N); val ri = DoubleArray(N * N * N)
    for (x in 0 until n) for (y in 0 until n) for (z in 0 until n) rr[(x * N + y) * N + z] = rho[(x * n + y) * n + z]
    fft3(kr, ki, N, false); fft3(rr, ri, N, false)
    for (i in kr.indices) { val a = rr[i] * kr[i] - ri[i] * ki[i]; val b = rr[i] * ki[i] + ri[i] * kr[i]; rr[i] = a; ri[i] = b }
    fft3(rr, ri, N, true)
    val h3 = h * h * h
    val out = DoubleArray(n * n * n)
    for (x in 0 until n) for (y in 0 until n) for (z in 0 until n) out[(x * n + y) * n + z] = rr[(x * N + y) * N + z] * h3
    return out
}

class Grid(val lo: DoubleArray, val h: Double, val n: Int)   // bohr, cubique

fun cubeGrid(atomsAng: List<DoubleArray>, n: Int, marginAng: Double): Grid {
    val lo = DoubleArray(3); val hi = DoubleArray(3)
    for (k in 0 until 3) {
        lo[k] = atomsAng.minOf { it[k] } / BOHR - marginAng / BOHR
        hi[k] = atomsAng.maxOf { it[k] } / BOHR + marginAng / BOHR
    }
    val ext = max(hi[0] - lo[0], max(hi[1] - lo[1], hi[2] - lo[2]))
    // centrer la boîte sur la molécule dans les trois directions
    for (k in 0 until 3) { val c = (lo[k] + hi[k]) / 2; lo[k] = c - ext / 2 }
    return Grid(lo, ext / (n - 1), n)
}

/** Densité électronique (e/bohr³) sur la grille ; parallèle. */
fun densityOnGrid(md: MolDen, g: Grid, cancel: () -> Boolean = { false }, prog: (Float) -> Unit = {}): DoubleArray {
    val n = g.n
    val rho = DoubleArray(n * n * n)
    val occ = md.orbs.filter { it.occ > 1e-6 }
    val nao = md.aos.size
    val done = AtomicInteger(0)
    IntStream.range(0, n).parallel().forEach { ix ->
        if (cancel()) return@forEach
        val ao = DoubleArray(nao)
        for (iy in 0 until n) for (iz in 0 until n) {
            val x = g.lo[0] + ix * g.h; val y = g.lo[1] + iy * g.h; val z = g.lo[2] + iz * g.h
            for (a in 0 until nao) ao[a] = aoVal(md.aos[a], x, y, z)
            var s = 0.0
            for (o in occ) {
                var p = 0.0
                val c = o.c
                for (a in 0 until nao) p += c[a] * ao[a]
                s += o.occ * p * p
            }
            rho[(ix * n + iy) * n + iz] = s
        }
        prog(done.incrementAndGet().toFloat() / n)
    }
    return rho
}

fun nuclearPotential(g: Grid, xyzBohr: List<DoubleArray>, zeff: DoubleArray): DoubleArray {
    val n = g.n
    val v = DoubleArray(n * n * n)
    val floor = g.h / AUTO_CUBE
    IntStream.range(0, n).parallel().forEach { ix ->
        val x = g.lo[0] + ix * g.h
        for (iy in 0 until n) for (iz in 0 until n) {
            val y = g.lo[1] + iy * g.h; val z = g.lo[2] + iz * g.h
            var s = 0.0
            for (a in xyzBohr.indices) {
                if (zeff[a] == 0.0) continue
                val dx = x - xyzBohr[a][0]; val dy = y - xyzBohr[a][1]; val dz = z - xyzBohr[a][2]
                s += zeff[a] / max(sqrt(dx * dx + dy * dy + dz * dz), floor)
            }
            v[(ix * n + iy) * n + iz] = s
        }
    }
    return v
}

private fun trilinear(v: DoubleArray, g: Grid, x: Double, y: Double, z: Double): Double {
    val n = g.n
    var fx = (x - g.lo[0]) / g.h; var fy = (y - g.lo[1]) / g.h; var fz = (z - g.lo[2]) / g.h
    fx = fx.coerceIn(0.0, n - 1.001); fy = fy.coerceIn(0.0, n - 1.001); fz = fz.coerceIn(0.0, n - 1.001)
    val ix = fx.toInt(); val iy = fy.toInt(); val iz = fz.toInt()
    val tx = fx - ix; val ty = fy - iy; val tz = fz - iz
    fun at(a: Int, b: Int, c: Int) = v[((ix + a) * n + iy + b) * n + iz + c]
    val c00 = at(0, 0, 0) * (1 - tx) + at(1, 0, 0) * tx
    val c10 = at(0, 1, 0) * (1 - tx) + at(1, 1, 0) * tx
    val c01 = at(0, 0, 1) * (1 - tx) + at(1, 0, 1) * tx
    val c11 = at(0, 1, 1) * (1 - tx) + at(1, 1, 1) * tx
    return (c00 * (1 - ty) + c10 * ty) * (1 - tz) + (c01 * (1 - ty) + c11 * ty) * tz
}

/** Couleur du potentiel : rouge (négatif) – blanc (0) – bleu (positif), échelle symétrique ±vmax (hartree). */
fun espColor(v: Double, vmax: Double): Int {
    val t = (v / vmax).coerceIn(-1.0, 1.0)
    val r: Int; val g: Int; val b: Int
    if (t < 0) { val u = -t; r = 255; g = (255 * (1 - u)).toInt(); b = (255 * (1 - u)).toInt() }
    else { val u = t; r = (255 * (1 - u)).toInt(); g = (255 * (1 - u)).toInt(); b = 255 }
    return (255 shl 24) or (r shl 16) or (g shl 8) or b
}

fun recolorEsp(e: EspResult, vmax: Double): Mesh {
    val nv = e.vertexV.size
    val vc = IntArray(nv) { espColor(e.vertexV[it].toDouble(), vmax) }
    return Mesh(e.mesh.p, e.mesh.n, e.mesh.col, vc)
}

/**
 * Calcule la carte ESP. `md` : Molden de xtb (GFN2). `els` : éléments des atomes (même ordre que md.atoms).
 * Lève IllegalStateException avec un message clair si les contrôles échouent (comme la version PC).
 */
fun computeEsp(md: MolDen, els: List<String>, q: EspQuality, sh: DoubleArray, iso: Double = 0.002,
               cancel: () -> Boolean = { false }, prog: (String, Float) -> Unit = { _, _ -> }): EspResult {
    val log = ArrayList<String>()
    val zeff = DoubleArray(els.size) { (VALENCE_E[els[it]] ?: 0).toDouble() }
    val unknown = els.filter { VALENCE_E[it] == null }.distinct()
    if (unknown.isNotEmpty()) throw IllegalStateException("ESP impossible / ESP impossible: " + unknown.joinToString(","))
    val nEl = md.orbs.sumOf { it.occ }
    val zVal = zeff.sum()
    val gap = zVal - nEl
    if (abs(gap - Math.round(gap)) > 0.05 || abs(gap) > max(4.0, 0.05 * zVal))
        throw IllegalStateException(String.format(java.util.Locale.US, "ESP: Zeff ne correspond pas au fichier (%.2f vs %.2f e)", zVal, nEl))
    log.add("Zeff = électrons de valence / valence electrons (Σ=%.0f, N_el=%.2f)".format(java.util.Locale.US, zVal, nEl))
    val xyzBohr = md.atoms.map { doubleArrayOf(it[0] / BOHR, it[1] / BOHR, it[2] / BOHR) }
    val margin = 3.5

    // 1) grille grossière : potentiel
    val gc = cubeGrid(md.atoms, q.nPot, margin)
    prog("ρ (grille potentiel / potential grid)", 0f)
    val rhoC = densityOnGrid(md, gc, cancel) { prog("ρ (grille potentiel / potential grid)", it * 0.4f) }
    if (cancel()) throw IllegalStateException("annulé / cancelled")
    val nGrid = rhoC.sum() * gc.h * gc.h * gc.h
    val dev = abs(nGrid - nEl) / max(nEl, 1e-9)
    log.add(String.format(java.util.Locale.US, "∫ρ = %.3f e pour %.3f attendus (écart %.1f %%)", nGrid, nEl, 100 * dev))
    if (nGrid > 1e-9) { val f = nEl / nGrid; if (f > 0.5 && f < 2.0) for (i in rhoC.indices) rhoC[i] *= f }
    prog("V (FFT)", 0.42f)
    val ve = electronicPotential(rhoC, gc.n, gc.h)
    val vn = nuclearPotential(gc, xyzBohr, zeff)
    val pot = DoubleArray(ve.size) { vn[it] - ve[it] }
    // contrôle de neutralité au bord
    var sEdge = 0.0; var cEdge = 0
    val n = gc.n
    for (x in 0 until n) for (y in 0 until n) for (z in 0 until n)
        if (x == 0 || y == 0 || z == 0 || x == n - 1 || y == n - 1 || z == n - 1) { sEdge += pot[(x * n + y) * n + z]; cEdge++ }
    val edge = sEdge / cEdge * HARTREE_KCAL
    log.add(String.format(java.util.Locale.US, "bord de la boîte / box edge: %+.1f kcal/mol (charge nette %+.2f e)", edge, zVal - nEl))
    if (abs(zVal - nEl) < 0.5 && abs(edge) > 25.0)
        log.add(String.format(java.util.Locale.US, "ATTENTION / WARNING: décalage %+.0f kcal/mol : valeurs absolues non fiables / absolute values unreliable", edge))

    // 2) grille fine : surface d'isodensité
    val gf = cubeGrid(md.atoms, q.nRho, margin)
    prog("ρ (surface)", 0.5f)
    val rhoF = densityOnGrid(md, gf, cancel) { prog("ρ (surface)", 0.5f + it * 0.45f) }
    if (cancel()) throw IllegalStateException("annulé / cancelled")
    val rhoFf = FloatArray(rhoF.size) { rhoF[it].toFloat() }
    prog("surface", 0.96f)
    // `surf` travaille en ångströms (comme buildMesh) : origine et pas convertis
    val org = doubleArrayOf(gf.lo[0] * BOHR, gf.lo[1] * BOHR, gf.lo[2] * BOHR)
    val s = surf(rhoFf, gf.n, gf.n, gf.n, org, gf.h * BOHR, iso.toFloat(), 1f, sh)
    if (s.p.isEmpty()) throw IllegalStateException("surface vide / empty surface")
    val nvert = s.p.size / 3
    val vv = FloatArray(nvert)
    var smin = Double.MAX_VALUE; var smax = -Double.MAX_VALUE
    val vals = DoubleArray(nvert)
    for (i in 0 until nvert) {
        // position en bohr (sans le décalage `sh`)
        val x = (s.p[3 * i] - sh[0]) / BOHR; val y = (s.p[3 * i + 1] - sh[1]) / BOHR; val z = (s.p[3 * i + 2] - sh[2]) / BOHR
        val v = trilinear(pot, gc, x, y, z)
        vals[i] = v; vv[i] = v.toFloat()
        if (v < smin) smin = v; if (v > smax) smax = v
    }
    // extrêmes robustes : centiles 1 et 99
    val sorted = vals.sortedArray()
    val p1 = sorted[(0.01 * (nvert - 1)).toInt()]; val p99 = sorted[(0.99 * (nvert - 1)).toInt()]
    log.add(String.format(java.util.Locale.US, "V sur la surface / V on surface (iso %.4f): %+.1f … %+.1f kcal/mol", iso, p1 * HARTREE_KCAL, p99 * HARTREE_KCAL))
    // maillage (convention de l'appli : y inversé)
    val p = s.p.copyOf(); val nn = s.n.copyOf()
    var i = 1
    while (i < p.size) { p[i] = -p[i]; nn[i] = -nn[i]; i += 3 }
    val vmax = max(abs(p1), abs(p99)).coerceAtLeast(1e-4)
    val col = IntArray(p.size / 9) { 0xFFCCCCCC.toInt() }
    val vcol = IntArray(nvert) { espColor(vv[it].toDouble(), vmax) }
    val mesh = Mesh(p, nn, col, vcol)
    prog("fini", 1f)
    return EspResult(mesh, vv, smin, smax, p1, p99, edge, log)
}

/** Annulation demandée par l'utilisateur pendant le calcul ESP. */
@Volatile var espCancel = false
