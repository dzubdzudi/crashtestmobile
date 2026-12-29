package fr.lilian.quantum

import android.content.ContentValues
import android.content.Context
import android.os.Build
import android.provider.MediaStore
import java.io.File
import kotlin.math.PI
import kotlin.math.abs
import kotlin.math.exp
import kotlin.math.pow
import kotlin.math.sqrt

@Volatile var curProc: Process? = null

class XR(val code: Int, val out: String, val dir: File)

fun xtbRun(ctx: Context, args: List<String>, xyz: String, files: Map<String, String> = emptyMap(), cores: Int = 1, tick: (File) -> Unit = {}): XR {
    val dir = File(ctx.cacheDir, "xtb").apply { mkdirs() }
    dir.listFiles()?.forEach { it.delete() }
    File(dir, "mol.xyz").writeText(xyz)
    for ((k, v) in files) File(dir, k).writeText(v)
    val exe = File(ctx.applicationInfo.nativeLibraryDir, "libxtb.so")
    if (!exe.exists()) return XR(-1, "xtb absent", dir)
    val pb = ProcessBuilder(listOf(exe.absolutePath, "mol.xyz") + args).directory(dir).redirectErrorStream(true)
    val env = pb.environment()
    env["GLIBC_TUNABLES"] = "glibc.pthread.rseq=0"
    env["OMP_STACKSIZE"] = "256M"
    env["OMP_NUM_THREADS"] = cores.toString()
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
        XR(c, out, dir)
    } catch (e: Exception) { XR(-2, "Erreur: " + e.message, dir) }
}

fun parseCharges(out: String, dir: File, n: Int): Pair<List<Float>, List<Float>> {
    var mull = File(dir, "charges").takeIf { it.exists() }?.readLines()?.mapNotNull { it.trim().toFloatOrNull() } ?: emptyList()
    var cm5 = emptyList<Float>()
    val lines = out.lines()
    val h = lines.indexOfLast { it.contains("Mulliken/CM5 charges") }
    if (h >= 0 && h + n < lines.size) {
        val rows = (1..n).map { fl.findAll(lines[h + it]).map { m -> m.value.toFloat() }.toList() }
        if (rows.all { it.size >= 2 }) {
            if (mull.size != n) mull = rows.map { it[0] }
            cm5 = rows.map { it[1] }
        }
    }
    return Pair(mull, cm5)
}

fun saveTxt(ctx: Context, name: String, text: String): String {
    return try {
        if (Build.VERSION.SDK_INT >= 29) {
            val v = ContentValues().apply {
                put(MediaStore.Downloads.DISPLAY_NAME, name)
                put(MediaStore.Downloads.MIME_TYPE, "text/plain")
            }
            val uri = ctx.contentResolver.insert(MediaStore.Downloads.EXTERNAL_CONTENT_URI, v)
            if (uri == null) "Échec de l'enregistrement" else {
                ctx.contentResolver.openOutputStream(uri)?.use { it.write(text.toByteArray()) }
                "Enregistré dans Téléchargements : " + name
            }
        } else {
            val f = File(ctx.getExternalFilesDir(null), name)
            f.writeText(text)
            "Enregistré : " + f.absolutePath
        }
    } catch (e: Exception) { "Échec : " + e.message }
}

fun parseXyzAtoms(s: String): List<Atom> = s.lines().mapNotNull { l ->
    val p = l.trim().split(Regex("\\s+"))
    if (p.size >= 4 && p[1].toFloatOrNull() != null) Atom(p[0], p[1].toFloat(), -p[2].toFloat(), p[3].toFloat()) else null
}

fun perceive(atoms: List<Atom>): Mol {
    val bo = ArrayList<Bond>()
    for (i in atoms.indices) for (j in i + 1 until atoms.size) {
        val dx = atoms[i].x - atoms[j].x; val dy = atoms[i].y - atoms[j].y; val dz = atoms[i].z - atoms[j].z
        if (sqrt(dx * dx + dy * dy + dz * dz) < 1.25f * bl(atoms[i].el, atoms[j].el)) bo.add(Bond(i, j, 1))
    }
    val ord = IntArray(atoms.size)
    for (b in bo) { ord[b.a] += 1; ord[b.b] += 1 }
    repeat(3) {
        for (k in bo.indices) {
            val b = bo[k]
            val ta = tgt[atoms[b.a].el]; val tb = tgt[atoms[b.b].el]
            if (ta != null && tb != null && ord[b.a] < ta && ord[b.b] < tb && b.o < 3) {
                bo[k] = b.copy(o = b.o + 1); ord[b.a]++; ord[b.b]++
            }
        }
    }
    return Mol(atoms, bo)
}

fun renderMesh(m: Mesh, c: android.graphics.Canvas, paint: android.graphics.Paint, yaw: Float, pitch: Float, pv: Triple<Float, Float, Float>, ox: Float, oy: Float, k: Float) {
    val cy = kotlin.math.cos(yaw); val sy = kotlin.math.sin(yaw); val cp = kotlin.math.cos(pitch); val sp = kotlin.math.sin(pitch)
    val nv = m.nt * 3
    if (nv == 0) return
    for (v in 0 until nv) {
        val ax = m.p[3 * v] - pv.first; val ay = m.p[3 * v + 1] - pv.second; val az = m.p[3 * v + 2] - pv.third
        val x1 = ax * cy + az * sy; val z1 = -ax * sy + az * cy
        m.sx[v] = x1 * k + ox; m.sy[v] = (ay * cp - z1 * sp) * k + oy; m.sz[v] = ay * sp + z1 * cp
        val bx = m.n[3 * v]; val by = m.n[3 * v + 1]; val bz = m.n[3 * v + 2]
        val nx1 = bx * cy + bz * sy; val nz1 = -bx * sy + bz * cy
        val ny2 = by * cp - nz1 * sp; val nz2 = by * sp + nz1 * cp
        val sgn = if (nz2 < 0f) -1f else 1f
        val d = sgn * (-0.35f * nx1 - 0.45f * ny2 + 0.82f * nz2)
        m.sh[v] = 0.38f + 0.62f * maxOf(0f, d)
    }
    var zmin = Float.MAX_VALUE; var zmax = -Float.MAX_VALUE
    for (t in 0 until m.nt) {
        val z = (m.sz[3 * t] + m.sz[3 * t + 1] + m.sz[3 * t + 2]) / 3f
        m.zc[t] = z
        if (z < zmin) zmin = z
        if (z > zmax) zmax = z
    }
    val span = zmax - zmin + 1e-6f
    java.util.Arrays.fill(m.cnts, 0)
    for (t in 0 until m.nt) { val b = ((m.zc[t] - zmin) / span * 1023f).toInt(); m.key[t] = b; m.cnts[b + 1]++ }
    for (b in 0 until 1024) m.cnts[b + 1] += m.cnts[b]
    for (t in 0 until m.nt) { m.order[m.cnts[m.key[t]]++] = t }
    for (q in 0 until m.nt) {
        val t = m.order[q]
        for (e in 0 until 3) {
            val v = 3 * t + e
            val cc = if (m.vcol != null) m.vcol[v] else m.col[t]
            val r = (cc shr 16) and 255; val g = (cc shr 8) and 255; val bb = cc and 255
            m.verts[6 * q + 2 * e] = m.sx[v]; m.verts[6 * q + 2 * e + 1] = m.sy[v]
            val s2 = m.sh[v]
            m.colors[3 * q + e] = (255 shl 24) or ((r * s2).toInt().coerceAtMost(255) shl 16) or ((g * s2).toInt().coerceAtMost(255) shl 8) or (bb * s2).toInt().coerceAtMost(255)
        }
    }
    c.drawVertices(android.graphics.Canvas.VertexMode.TRIANGLES, nv * 2, m.verts, 0, null, 0, m.colors, 0, null, 0, 0, paint)
}

fun buildMesh(md: MolDen, oi: Int, sh: DoubleArray, density: Boolean = false, c1: Int = 0xFF4A86F5.toInt(), c2: Int = 0xFFF05050.toInt()): Mesh? {
    val orb = md.orbs.getOrNull(oi) ?: return null
    val b = 0.52917721
    val mg = 3.5
    val x0 = md.atoms.minOf { it[0] } - mg; val x1 = md.atoms.maxOf { it[0] } + mg
    val y0 = md.atoms.minOf { it[1] } - mg; val y1 = md.atoms.maxOf { it[1] } + mg
    val z0 = md.atoms.minOf { it[2] } - mg; val z1 = md.atoms.maxOf { it[2] } + mg
    val vol = (x1 - x0) * (y1 - y0) * (z1 - z0)
    val h = maxOf(0.3, Math.cbrt(vol / 60000.0))
    val nx = ((x1 - x0) / h).toInt() + 1
    val ny = ((y1 - y0) / h).toInt() + 1
    val nz = ((z1 - z0) / h).toInt() + 1
    val v = FloatArray(nx * ny * nz)
    val used = md.aos.indices.filter { abs(orb.c[it]) > 1e-4 }
    var mx = 0f
    for (ix in 0 until nx) for (iy in 0 until ny) for (iz in 0 until nz) {
        val x = (x0 + ix * h) / b; val y = (y0 + iy * h) / b; val z = (z0 + iz * h) / b
        var s = 0.0
        for (a in used) s += orb.c[a] * aoVal(md.aos[a], x, y, z)
        var f = s.toFloat()
        if (density) f *= f
        v[(ix * ny + iy) * nz + iz] = f
        if (abs(f) > mx) mx = abs(f)
    }
    if (mx < 1e-9f) return null
    val iso = if (density) 0.12f * mx else minOf(0.03f, 0.4f * mx)
    val org = doubleArrayOf(x0, y0, z0)
    val parts = ArrayList<Pair<Surf, Int>>()
    parts.add(Pair(surf(v, nx, ny, nz, org, h, iso, 1f, sh), c1))
    if (!density) parts.add(Pair(surf(v, nx, ny, nz, org, h, iso, -1f, sh), c2))
    val total = parts.sumOf { it.first.p.size }
    if (total == 0) return null
    val p = FloatArray(total); val n = FloatArray(total); val col = IntArray(total / 9)
    var o = 0; var ct = 0
    for ((s, cc) in parts) {
        s.p.copyInto(p, o); s.n.copyInto(n, o)
        for (q in 0 until s.p.size / 9) col[ct++] = cc
        o += s.p.size
    }
    var i = 1
    while (i < total) { p[i] = -p[i]; n[i] = -n[i]; i += 3 }
    return Mesh(p, n, col)
}


fun dynBonds(a: List<Atom>, ref: List<Bond>): List<Bond> {
    val out = ArrayList<Bond>()
    for (i in a.indices) for (j in i + 1 until a.size) {
        val dx = a[i].x - a[j].x; val dy = a[i].y - a[j].y; val dz = a[i].z - a[j].z
        val d = sqrt(dx * dx + dy * dy + dz * dz)
        if (d < 1.3f * bl(a[i].el, a[j].el)) {
            val o = ref.firstOrNull { (it.a == i && it.b == j) || (it.a == j && it.b == i) }?.o ?: 1
            out.add(Bond(i, j, o))
        }
    }
    return out
}

fun frameDist(f: FloatArray, i: Int, j: Int): Float {
    val dx = f[3 * i] - f[3 * j]; val dy = f[3 * i + 1] - f[3 * j + 1]; val dz = f[3 * i + 2] - f[3 * j + 2]
    return sqrt(dx * dx + dy * dy + dz * dz)
}

fun fmtTime(s: Float): String = if (s < 60f) String.format("%.0f s", s) else String.format("%d min %02d s", (s / 60f).toInt(), (s % 60f).toInt())

fun parseScan(lines: List<String>, n: Int): Pair<List<FloatArray>, List<Double>> {
    val fr = ArrayList<FloatArray>()
    val en = ArrayList<Double>()
    val er = Regex("energy:\\s+(-?\\d+\\.\\d+)")
    var i = 0
    while (i + n + 1 < lines.size) {
        val c = lines[i].trim().toIntOrNull() ?: break
        if (c != n) break
        val e = er.find(lines[i + 1])?.groupValues?.get(1)?.toDoubleOrNull() ?: break
        val a = FloatArray(3 * n)
        var ok = true
        for (k in 0 until n) {
            val row = lines[i + 2 + k].trim().split(Regex("\\s+"))
            if (row.size < 4) { ok = false; break }
            a[3 * k] = row[1].toFloat(); a[3 * k + 1] = -row[2].toFloat(); a[3 * k + 2] = row[3].toFloat()
        }
        if (!ok) break
        fr.add(a); en.add(e)
        i += n + 2
    }
    return Pair(fr, en)
}
