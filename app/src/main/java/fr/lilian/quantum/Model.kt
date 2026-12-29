package fr.lilian.quantum

import kotlin.math.abs
import kotlin.math.cos
import kotlin.math.sin
import kotlin.math.sqrt

// Modèle de molécule et outils purs (aucune dépendance Android : testés hors téléphone).
const val U = 40f
typealias V = Triple<Float, Float, Float>
/** Un atome : coordonnées 3D (x, y, z ; y vers le BAS de l'écran) et coordonnées 2D du dessin (x2, y2 ; NaN = pas encore placé). */
data class Atom(val el: String, val x: Float, val y: Float, val z: Float = 0f, val x2: Float = Float.NaN, val y2: Float = Float.NaN) {
    val has2d: Boolean get() = !x2.isNaN() && !y2.isNaN()
}
data class Bond(val a: Int, val b: Int, val o: Int = 1)
data class Mol(val atoms: List<Atom> = emptyList(), val bonds: List<Bond> = emptyList())
enum class Mode { DRAW, DELETE, VIEW, MEASURE }

val cpk = mapOf(
    "H" to 0xFFFFFFFF, "C" to 0xFF909090, "N" to 0xFF3050F8, "O" to 0xFFFF0D0D,
    "S" to 0xFFFFFF30, "B" to 0xFFFFB5B5, "F" to 0xFF90E050, "Cl" to 0xFF1FF01F,
    "Br" to 0xFFA62929, "I" to 0xFF940094, "P" to 0xFFFF8000, "Si" to 0xFFF0C8A0
)
val rad = mapOf("H" to 0.31f, "C" to 0.76f, "N" to 0.71f, "O" to 0.66f, "S" to 1.05f, "B" to 0.84f,
    "F" to 0.57f, "Cl" to 1.02f, "Br" to 1.2f, "I" to 1.39f, "P" to 1.07f, "Si" to 1.11f)
val tgt = mapOf("C" to 4, "N" to 3, "O" to 2, "S" to 2, "B" to 3, "F" to 1, "Cl" to 1, "Br" to 1, "I" to 1, "P" to 3, "Si" to 4)
val lonePairs = mapOf("N" to 1, "O" to 2, "S" to 2, "P" to 1)
fun bl(a: String, b: String) = (rad[a] ?: 0.8f) + (rad[b] ?: 0.8f)
val fib: List<V> = (0 until 80).map { i ->
    val y = 1f - 2f * (i + 0.5f) / 80f
    val r = sqrt(1f - y * y)
    val th = i * 2.39996f
    Triple(cos(th) * r, y, sin(th) * r)
}

fun removeH(m: Mol): Mol {
    val keep = m.atoms.indices.filter { m.atoms[it].el != "H" }
    val map = keep.withIndex().associate { (n, o) -> o to n }
    return Mol(keep.map { m.atoms[it] },
        m.bonds.filter { map.containsKey(it.a) && map.containsKey(it.b) }.map { Bond(map[it.a]!!, map[it.b]!!, it.o) })
}

fun delAt(m: Mol, h: Int): Mol = Mol(m.atoms.filterIndexed { i, _ -> i != h },
    m.bonds.filter { it.a != h && it.b != h }.map { Bond(if (it.a > h) it.a - 1 else it.a, if (it.b > h) it.b - 1 else it.b, it.o) })

fun addH(m: Mol): Mol {
    val atoms = m.atoms.toMutableList()
    val bonds = m.bonds.toMutableList()
    for (i in m.atoms.indices) {
        val a = m.atoms[i]
        val t = tgt[a.el] ?: continue
        val nb = bonds.filter { it.a == i || it.b == i }
        val miss = t - nb.sumOf { it.o }
        if (miss <= 0) continue
        val fixed = nb.map {
            val b = atoms[if (it.a == i) it.b else it.a]
            val dx = b.x - a.x; val dy = b.y - a.y; val dz = b.z - a.z
            val d = sqrt(dx * dx + dy * dy + dz * dz) + 1e-6f
            floatArrayOf(dx / d, dy / d, dz / d)
        }
        val free = List(miss + (lonePairs[a.el] ?: 0)) { k -> fib[(i * 7 + k * 23 + 5) % 80].let { floatArrayOf(it.first, it.second, it.third) } }
        repeat(120) {
            for (f in free) {
                var fx = 0f; var fy = 0f; var fz = 0f
                for (g in fixed + free) {
                    if (g === f) continue
                    val dx = f[0] - g[0]; val dy = f[1] - g[1]; val dz = f[2] - g[2]
                    val r2 = dx * dx + dy * dy + dz * dz + 1e-3f
                    val k = 1f / (r2 * sqrt(r2))
                    fx += dx * k; fy += dy * k; fz += dz * k
                }
                val x = f[0] + 0.05f * fx; val y = f[1] + 0.05f * fy; val z = f[2] + 0.05f * fz
                val n = sqrt(x * x + y * y + z * z) + 1e-6f
                f[0] = x / n; f[1] = y / n; f[2] = z / n
            }
        }
        val len = bl(a.el, "H")
        for (k in 0 until miss) {
            val c = free[k]
            atoms.add(Atom("H", a.x + c[0] * len, a.y + c[1] * len, a.z + c[2] * len))
            bonds.add(Bond(i, atoms.size - 1))
        }
    }
    return Mol(atoms, bonds)
}

/** Relaxation géométrique 3D simple. `fixed` : atomes dont la position ne bouge pas (les autres s'ajustent autour). */
fun relax(m: Mol, iters: Int = 1, fixed: Set<Int> = emptySet()): Mol {
    val n = m.atoms.size
    if (n < 2) return m
    val p = m.atoms.map { floatArrayOf(it.x, it.y, it.z) }
    val pin = fixed.filter { it in 0 until n }.associateWith { floatArrayOf(m.atoms[it].x, m.atoms[it].y, m.atoms[it].z) }
    if (p.all { abs(it[2]) < 1e-4f }) p.forEachIndexed { i, v -> v[2] += if (i % 2 == 0) 0.03f else -0.03f }
    val cons = HashMap<Int, FloatArray>()
    fun key(i: Int, j: Int) = if (i < j) i * n + j else j * n + i
    fun ln(a: Atom, b: Atom, o: Int) = bl(a.el, b.el) * (if (o == 2) 0.9f else if (o == 3) 0.8f else 1f)
    val nbs = List(n) { ArrayList<Bond>() }
    for (b in m.bonds) {
        nbs[b.a].add(b); nbs[b.b].add(b)
        cons[key(b.a, b.b)] = floatArrayOf(ln(m.atoms[b.a], m.atoms[b.b], b.o), 0.5f)
    }
    val sp2 = ArrayList<IntArray>()
    for (k in 0 until n) {
        val nb = nbs[k]
        if (nb.size < 2) continue
        val el = m.atoms[k].el
        val used = nb.sumOf { it.o }
        val sn = nb.size + maxOf(0, (tgt[el] ?: used) - used) + (lonePairs[el] ?: 0)
        val c = if (sn >= 4) -0.334f else if (sn == 3) -0.5f else -1f
        val others = nb.map { if (it.a == k) it.b else it.a }
        if (nb.size == 3 && sn == 3) sp2.add(intArrayOf(k, others[0], others[1], others[2]))
        for (x in 0 until nb.size) for (y in x + 1 until nb.size) {
            val l1 = ln(m.atoms[k], m.atoms[others[x]], nb[x].o); val l2 = ln(m.atoms[k], m.atoms[others[y]], nb[y].o)
            val kk = key(others[x], others[y])
            if (!cons.containsKey(kk)) cons[kk] = floatArrayOf(sqrt(maxOf(0f, l1 * l1 + l2 * l2 - 2f * l1 * l2 * c)), 0.3f)
        }
    }
    repeat(iters) {
        for (i in 0 until n) for (j in i + 1 until n) {
            val dx = p[j][0] - p[i][0]; val dy = p[j][1] - p[i][1]; val dz = p[j][2] - p[i][2]
            val d = sqrt(dx * dx + dy * dy + dz * dz) + 1e-6f
            val c = cons[key(i, j)]
            val th = if (m.atoms[i].el == "H" || m.atoms[j].el == "H") 1.8f else 2.4f
            val t = c?.get(0) ?: th
            val k = c?.get(1) ?: 0.1f
            if (c != null || d < t) {
                val s = k * (d - t) / d / 2f
                p[i][0] += dx * s; p[i][1] += dy * s; p[i][2] += dz * s
                p[j][0] -= dx * s; p[j][1] -= dy * s; p[j][2] -= dz * s
            }
        }
        for (q in sp2) {
            val k = q[0]; val a = p[q[1]]; val b = p[q[2]]; val c = p[q[3]]
            val ux = b[0] - a[0]; val uy = b[1] - a[1]; val uz = b[2] - a[2]
            val vx = c[0] - a[0]; val vy = c[1] - a[1]; val vz = c[2] - a[2]
            var nx = uy * vz - uz * vy; var ny = uz * vx - ux * vz; var nz = ux * vy - uy * vx
            val nl = sqrt(nx * nx + ny * ny + nz * nz) + 1e-6f
            nx /= nl; ny /= nl; nz /= nl
            val cx = (a[0] + b[0] + c[0]) / 3f; val cy = (a[1] + b[1] + c[1]) / 3f; val cz = (a[2] + b[2] + c[2]) / 3f
            val dd = (p[k][0] - cx) * nx + (p[k][1] - cy) * ny + (p[k][2] - cz) * nz
            p[k][0] -= nx * dd * 0.3f; p[k][1] -= ny * dd * 0.3f; p[k][2] -= nz * dd * 0.3f
            for (o in listOf(a, b, c)) { o[0] += nx * dd * 0.1f; o[1] += ny * dd * 0.1f; o[2] += nz * dd * 0.1f }
        }
        for ((k, q) in pin) { p[k][0] = q[0]; p[k][1] = q[1]; p[k][2] = q[2] }
    }
    var mv = 0f
    m.atoms.forEachIndexed { i, a -> mv = maxOf(mv, abs(p[i][0] - a.x) + abs(p[i][1] - a.y) + abs(p[i][2] - a.z)) }
    if (mv < 5e-4f) return m
    return Mol(m.atoms.mapIndexed { i, a -> a.copy(x = p[i][0], y = p[i][1], z = p[i][2]) }, m.bonds)
}

fun toXyz(m: Mol): String = m.atoms.size.toString() + "\n\n" +
    m.atoms.joinToString("\n") { String.format(java.util.Locale.US, "%s %.6f %.6f %.6f", it.el, it.x, -it.y, it.z) } + "\n"

fun fromXyz(m: Mol, s: String): Mol? {
    val l = s.lines().drop(2).filter { it.isNotBlank() }
    if (l.size != m.atoms.size) return null
    return try {
        m.copy(atoms = m.atoms.mapIndexed { i, a ->
            val q = l[i].trim().split(Regex("\\s+"))
            a.copy(x = q[1].toFloat(), y = -q[2].toFloat(), z = q[3].toFloat())
        })
    } catch (e: Exception) { null }
}
