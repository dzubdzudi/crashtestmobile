package fr.lilian.quantum

import kotlin.math.PI
import kotlin.math.abs
import kotlin.math.exp
import kotlin.math.pow
import kotlin.math.sqrt

// Orbitales (Molden) et surfaces : code pur, partagé par l'affichage des orbitales, de Fukui et de l'ESP.

class Ao(val cx: Double, val cy: Double, val cz: Double, val l: Int, val m: Int, val cart: Boolean, val al: DoubleArray, val co: DoubleArray)
class Orb(val ene: Double, val occ: Double, val c: DoubleArray)
class MolDen(val aos: List<Ao>, val orbs: List<Orb>, val atoms: List<DoubleArray>)
class Mesh(val p: FloatArray, val n: FloatArray, val col: IntArray, val vcol: IntArray? = null) {
    val nt = col.size
    val sx = FloatArray(nt * 3); val sy = FloatArray(nt * 3); val sz = FloatArray(nt * 3); val sh = FloatArray(nt * 3)
    val zc = FloatArray(nt)
    val verts = FloatArray(nt * 6); val colors = IntArray(nt * 3)
    val key = IntArray(nt); val order = IntArray(nt); val cnts = IntArray(1025)
}

class Surf(val p: FloatArray, val n: FloatArray)

val zTable = mapOf("H" to 1, "Li" to 3, "Be" to 4, "B" to 5, "C" to 6, "N" to 7, "O" to 8, "F" to 9, "Na" to 11, "Mg" to 12, "Al" to 13,
    "Si" to 14, "P" to 15, "S" to 16, "Cl" to 17, "K" to 19, "Ca" to 20, "Sc" to 21, "Ti" to 22, "V" to 23, "Cr" to 24, "Mn" to 25,
    "Fe" to 26, "Co" to 27, "Ni" to 28, "Cu" to 29, "Zn" to 30, "Ga" to 31, "Ge" to 32, "As" to 33, "Se" to 34, "Br" to 35, "I" to 53)

fun zOf(el: String): Int = zTable[el] ?: 0

fun gam(l: Int): Double = when (l) { 0 -> 0.886226925; 1 -> 1.329340388; 2 -> 3.323350970; else -> 11.63172840 }

fun n2(l: Int, al: DoubleArray, co: DoubleArray): Double {
    var s = 0.0
    for (a in al.indices) for (b in al.indices) s += co[a] * co[b] * gam(l) / (2 * (al[a] + al[b]).pow(l + 1.5))
    return s
}

fun coB(l: Int, al: DoubleArray, co: DoubleArray) = DoubleArray(al.size) { co[it] * sqrt(2 * (2 * al[it]).pow(l + 1.5) / gam(l)) }

fun parseMolden(t: String): MolDen? = try { parseMolden0(t) } catch (e: Exception) { null }

fun parseMolden0(t: String): MolDen? {
    val L = t.lines()
    fun idx(tag: String) = L.indexOfFirst { it.trim().startsWith(tag, ignoreCase = true) }
    val ia = idx("[Atoms]"); val ig = idx("[GTO]"); val im = idx("[MO]")
    if (ia < 0 || ig < 0 || im < 0) return null
    val au = L[ia].contains("AU", true)
    val bohr = 0.52917721
    val sph = L.any { it.trim().uppercase().startsWith("[5D") }
    val atomsB = ArrayList<DoubleArray>()
    val atomsA = ArrayList<DoubleArray>()
    var k = ia + 1
    while (k < L.size && !L[k].trim().startsWith("[")) {
        val p = L[k].trim().split(Regex("\\s+"))
        if (p.size >= 6) {
            val v = doubleArrayOf(p[3].toDouble(), p[4].toDouble(), p[5].toDouble())
            if (au) { atomsB.add(v); atomsA.add(doubleArrayOf(v[0] * bohr, v[1] * bohr, v[2] * bohr)) }
            else { atomsA.add(v); atomsB.add(doubleArrayOf(v[0] / bohr, v[1] / bohr, v[2] / bohr)) }
        }
        k++
    }
    class Sh(val atom: Int, val l: Int, val al: DoubleArray, val co: DoubleArray)
    val shells = ArrayList<Sh>()
    k = ig + 1
    var cur = -1
    while (k < L.size && !L[k].trim().startsWith("[")) {
        val p = L[k].trim().split(Regex("\\s+"))
        if (p.size >= 2 && p[0].toIntOrNull() != null && p[1] == "0") cur = p[0].toInt() - 1
        else if (p.size >= 2 && p[0].length <= 2 && p[0][0].isLetter() && p[1].toIntOrNull() != null) {
            val np = p[1].toInt()
            val al = DoubleArray(np); val co = DoubleArray(np)
            for (q in 0 until np) {
                k++
                val z = L[k].trim().split(Regex("\\s+"))
                al[q] = z[0].replace('D', 'E').replace('d', 'e').toDouble()
                co[q] = z[1].replace('D', 'E').replace('d', 'e').toDouble()
            }
            val l = when (p[0].lowercase()) { "s" -> 0; "p" -> 1; "d" -> 2; else -> 3 }
            shells.add(Sh(cur, l, al, co))
        }
        k++
    }
    var eA = 0.0; var eB = 0.0
    for (s in shells) if (s.l <= 1) {
        eA += abs(n2(s.l, s.al, s.co) - 1)
        eB += abs(n2(s.l, s.al, coB(s.l, s.al, s.co)) - 1)
    }
    val useB = eB < eA
    val aos = ArrayList<Ao>()
    for (s in shells) {
        val c0 = if (useB) coB(s.l, s.al, s.co) else s.co
        val nn = sqrt(n2(s.l, s.al, c0))
        val kap = when (s.l) { 0 -> sqrt(1 / (4 * PI)); 1 -> sqrt(3 / (4 * PI)); else -> sqrt(5 / (4 * PI)) }
        val c = DoubleArray(c0.size) { c0[it] / nn * kap }
        val ctr = atomsB[s.atom]
        val cnt = when (s.l) { 0 -> 1; 1 -> 3; 2 -> if (sph) 5 else 6; else -> 7 }
        for (m in 0 until cnt) aos.add(Ao(ctr[0], ctr[1], ctr[2], s.l, m, !sph, s.al, c))
    }
    val nao = aos.size
    val orbs = ArrayList<Orb>()
    k = im + 1
    var ene = 0.0; var occ = 0.0; var coef: DoubleArray? = null; var beta = false
    while (k < L.size) {
        val line = L[k].trim()
        if (line.startsWith("Sym", true)) {
            val c = coef
            if (c != null && !beta) orbs.add(Orb(ene, occ, c))
            coef = DoubleArray(nao); beta = false
        } else if (line.startsWith("Ene", true)) ene = line.substringAfter("=").trim().toDouble()
        else if (line.startsWith("Spin", true)) beta = line.substringAfter("=").trim().startsWith("Beta", true)
        else if (line.startsWith("Occup", true)) occ = line.substringAfter("=").trim().toDouble()
        else {
            val p = line.split(Regex("\\s+"))
            val c = coef
            if (p.size >= 2 && c != null) {
                val i = p[0].toIntOrNull(); val v = p[1].replace('D', 'E').toDoubleOrNull()
                if (i != null && v != null && i in 1..nao) c[i - 1] = v
            }
        }
        k++
    }
    val c = coef
    if (c != null && !beta) orbs.add(Orb(ene, occ, c))
    if (orbs.isEmpty() || aos.isEmpty()) return null
    return MolDen(aos, orbs, atomsA)
}

fun aoVal(a: Ao, x: Double, y: Double, z: Double): Double {
    val dx = x - a.cx; val dy = y - a.cy; val dz = z - a.cz
    val r2 = dx * dx + dy * dy + dz * dz
    if (r2 > 150.0) return 0.0
    var rad = 0.0
    for (i in a.al.indices) rad += a.co[i] * exp(-a.al[i] * r2)
    val ang = when (a.l) {
        0 -> 1.0
        1 -> when (a.m) { 0 -> dx; 1 -> dy; else -> dz }
        2 -> if (a.cart) when (a.m) { 0 -> dx * dx; 1 -> dy * dy; 2 -> dz * dz; 3 -> dx * dy; 4 -> dx * dz; else -> dy * dz }
             else when (a.m) { 0 -> (3 * dz * dz - r2) / 2; 1 -> 1.7320508 * dx * dz; 2 -> 1.7320508 * dy * dz; 3 -> 0.8660254 * (dx * dx - dy * dy); else -> 1.7320508 * dx * dy }
        else -> 0.0
    }
    return rad * ang
}

fun surf(v: FloatArray, nx: Int, ny: Int, nz: Int, org: DoubleArray, h: Double, iso: Float, sg: Float, sh: DoubleArray): Surf {
    var pb = FloatArray(1 shl 15)
    var nb = FloatArray(1 shl 15)
    var cnt = 0
    fun add(q: DoubleArray) {
        if (cnt + 3 > pb.size) { pb = pb.copyOf(pb.size * 2); nb = nb.copyOf(nb.size * 2) }
        pb[cnt] = q[0].toFloat(); pb[cnt + 1] = q[1].toFloat(); pb[cnt + 2] = q[2].toFloat()
        nb[cnt] = q[3].toFloat(); nb[cnt + 1] = q[4].toFloat(); nb[cnt + 2] = q[5].toFloat()
        cnt += 3
    }
    fun gr(ix: Int, iy: Int, iz: Int, o: DoubleArray) {
        val x0 = maxOf(ix - 1, 0); val x1 = minOf(ix + 1, nx - 1)
        val y0 = maxOf(iy - 1, 0); val y1 = minOf(iy + 1, ny - 1)
        val z0 = maxOf(iz - 1, 0); val z1 = minOf(iz + 1, nz - 1)
        o[0] = (v[(x1 * ny + iy) * nz + iz] - v[(x0 * ny + iy) * nz + iz]).toDouble() / (x1 - x0)
        o[1] = (v[(ix * ny + y1) * nz + iz] - v[(ix * ny + y0) * nz + iz]).toDouble() / (y1 - y0)
        o[2] = (v[(ix * ny + iy) * nz + z1] - v[(ix * ny + iy) * nz + z0]).toDouble() / (z1 - z0)
    }
    val ox = intArrayOf(0, 1, 1, 0, 0, 1, 1, 0)
    val oy = intArrayOf(0, 0, 1, 1, 0, 0, 1, 1)
    val oz = intArrayOf(0, 0, 0, 0, 1, 1, 1, 1)
    val cix = IntArray(8); val ciy = IntArray(8); val ciz = IntArray(8)
    val tet = arrayOf(intArrayOf(0, 5, 1, 6), intArrayOf(0, 1, 2, 6), intArrayOf(0, 2, 3, 6), intArrayOf(0, 3, 7, 6), intArrayOf(0, 7, 4, 6), intArrayOf(0, 4, 5, 6))
    val f = FloatArray(8)
    val pos = Array(8) { DoubleArray(3) }
    val gi = DoubleArray(3); val gj = DoubleArray(3)
    val sgd = sg.toDouble()
    fun edge(i: Int, j: Int): DoubleArray {
        val t = (f[i] / (f[i] - f[j])).toDouble()
        gr(cix[i], ciy[i], ciz[i], gi); gr(cix[j], ciy[j], ciz[j], gj)
        val a = -sgd * ((1 - t) * gi[0] + t * gj[0])
        val b = -sgd * ((1 - t) * gi[1] + t * gj[1])
        val d = -sgd * ((1 - t) * gi[2] + t * gj[2])
        val l = sqrt(a * a + b * b + d * d) + 1e-12
        return doubleArrayOf(
            pos[i][0] + t * (pos[j][0] - pos[i][0]) + sh[0], pos[i][1] + t * (pos[j][1] - pos[i][1]) + sh[1], pos[i][2] + t * (pos[j][2] - pos[i][2]) + sh[2],
            a / l, b / l, d / l)
    }
    for (ix in 0 until nx - 1) for (iy in 0 until ny - 1) for (iz in 0 until nz - 1) {
        var any = false; var all = true
        for (cc in 0 until 8) {
            f[cc] = sg * v[((ix + ox[cc]) * ny + iy + oy[cc]) * nz + iz + oz[cc]] - iso
            if (f[cc] >= 0f) any = true else all = false
        }
        if (!any || all) continue
        for (cc in 0 until 8) {
            cix[cc] = ix + ox[cc]; ciy[cc] = iy + oy[cc]; ciz[cc] = iz + oz[cc]
            pos[cc][0] = org[0] + cix[cc] * h
            pos[cc][1] = org[1] + ciy[cc] * h
            pos[cc][2] = org[2] + ciz[cc] * h
        }
        for (t4 in tet) {
            val ins = ArrayList<Int>(); val outs = ArrayList<Int>()
            for (q in t4) if (f[q] >= 0f) ins.add(q) else outs.add(q)
            when (ins.size) {
                1 -> for (o in outs) add(edge(ins[0], o))
                3 -> for (i2 in ins) add(edge(outs[0], i2))
                2 -> {
                    val p1 = edge(ins[0], outs[0]); val p2 = edge(ins[0], outs[1])
                    val p3 = edge(ins[1], outs[1]); val p4 = edge(ins[1], outs[0])
                    add(p1); add(p2); add(p3); add(p1); add(p3); add(p4)
                }
            }
        }
    }
    return Surf(pb.copyOf(cnt), nb.copyOf(cnt))
}

