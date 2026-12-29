package fr.lilian.quantum

import kotlin.math.PI
import kotlin.math.abs
import kotlin.math.atan2
import kotlin.math.cos
import kotlin.math.max
import kotlin.math.min
import kotlin.math.sin
import kotlin.math.sqrt

// Édition dans le dessin 2D : atomes, liaisons, cycles modèles, et placement des nouveaux atomes dans l'espace 3D.
// Le dessin 2D ne change jamais quand la 3D change ; les atomes déjà placés en 3D ne bougent pas quand on dessine
// (seuls les nouveaux s'ajustent autour d'eux), comme dans la version PC (chem/sync.py : layout2d + relax3d avec atomes fixes).

/** Atome le plus proche du point (px, py) du dessin 2D, à moins de `rad` unités ; les H cachés (autoH) sont ignorés. */
fun hit2d(m: Mol, px: Float, py: Float, rad: Float, autoH: Boolean): Int? {
    var best: Int? = null; var bd = rad
    for (i in m.atoms.indices) {
        val a = m.atoms[i]
        if (!a.has2d || (autoH && a.el == "H")) continue
        val d = sqrt((a.x2 - px) * (a.x2 - px) + (a.y2 - py) * (a.y2 - py))
        if (d < bd) { bd = d; best = i }
    }
    return best
}

/** Liaison la plus proche (distance point–segment < `rad`) ; liaisons impliquant un H caché ignorées. */
fun bondHit2d(m: Mol, px: Float, py: Float, rad: Float, autoH: Boolean): Int? {
    var best: Int? = null; var bd = rad
    for ((k, b) in m.bonds.withIndex()) {
        val a = m.atoms[b.a]; val c = m.atoms[b.b]
        if (!a.has2d || !c.has2d || (autoH && (a.el == "H" || c.el == "H"))) continue
        val dx = c.x2 - a.x2; val dy = c.y2 - a.y2
        val l2 = dx * dx + dy * dy + 1e-9f
        val t = (((px - a.x2) * dx + (py - a.y2) * dy) / l2).coerceIn(0f, 1f)
        val d = sqrt((px - (a.x2 + t * dx)) * (px - (a.x2 + t * dx)) + (py - (a.y2 + t * dy)) * (py - (a.y2 + t * dy)))
        if (d < bd) { bd = d; best = k }
    }
    return best
}

private fun neighbors(m: Mol, i: Int): List<Int> = m.bonds.filter { it.a == i || it.b == i }.map { if (it.a == i) it.b else it.a }

/** Direction libre (angle) autour de l'atome i dans le dessin : milieu du plus grand écart entre ses liaisons visibles. */
fun freeAngle2d(m: Mol, i: Int, autoH: Boolean): Float {
    val a = m.atoms[i]
    val angs = neighbors(m, i).map { m.atoms[it] }.filter { it.has2d && !(autoH && it.el == "H") }
        .map { atan2(it.y2 - a.y2, it.x2 - a.x2) }.sorted()
    if (angs.isEmpty()) return (-PI / 6).toFloat()
    if (angs.size == 1) return angs[0] + (2 * PI / 3).toFloat()
    var bestGap = -1f; var bestMid = 0f
    for (k in angs.indices) {
        val a0 = angs[k]; val a1 = if (k + 1 < angs.size) angs[k + 1] else angs[0] + (2 * PI).toFloat()
        val gap = a1 - a0
        if (gap > bestGap) { bestGap = gap; bestMid = a0 + gap / 2 }
    }
    return bestMid
}

/** Ajoute un atome (position 2D donnée) éventuellement lié à `bondTo` ; la position 3D sera donnée par place3d. */
fun addAtom2d(m: Mol, el: String, x2: Float, y2: Float, bondTo: Int?, order: Int = 1): Pair<Mol, Int> {
    val n = m.atoms.size
    val atoms = m.atoms + Atom(el, Float.NaN, Float.NaN, Float.NaN, x2, y2)
    val bonds = if (bondTo != null) m.bonds + Bond(bondTo, n, order) else m.bonds
    return Mol(atoms, bonds) to n
}


private fun v3(a: Atom) = floatArrayOf(a.x, a.y, a.z)
private fun unit3(v: FloatArray): FloatArray { val l = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); return if (l < 1e-6f) floatArrayOf(0f, 0f, 0f) else floatArrayOf(v[0] / l, v[1] / l, v[2] / l) }
private fun dot3(a: FloatArray, b: FloatArray) = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
private fun cross3(a: FloatArray, b: FloatArray) = floatArrayOf(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
private fun anyPerp(e: FloatArray): FloatArray {
    for (ax in listOf(floatArrayOf(0f, 0f, 1f), floatArrayOf(0f, 1f, 0f), floatArrayOf(1f, 0f, 0f))) {
        val c = cross3(e, ax); if (sqrt(dot3(c, c)) > 0.3f) return unit3(c)
    }
    return floatArrayOf(0f, 1f, 0f)
}
private fun known3(a: Atom) = !a.x.isNaN()

/** Positions 3D d'un cycle modèle posé sur une liaison / un atome / dans le vide : le cycle reste plan et prolonge la géométrie existante. */
private fun ring3d(m: Mol, atoms: MutableList<Atom>, ringNew: List<Int>, anchorAtom: Int?, anchorBond: Int?, dirAng: Float, side2: FloatArray?, autoH: Boolean) {
    if (anchorBond != null) {
        val b = m.bonds[anchorBond]
        val A = m.atoms[b.a]; val B = m.atoms[b.b]
        if (!known3(A) || !known3(B)) return
        val mid3 = floatArrayOf((A.x + B.x) / 2, (A.y + B.y) / 2, (A.z + B.z) / 2)
        val e1 = unit3(floatArrayOf(B.x - A.x, B.y - A.y, B.z - A.z))
        var u = floatArrayOf(0f, 0f, 0f)
        for (x in listOf(b.a, b.b)) for (w in neighbors(m, x)) if (w != b.a && w != b.b && known3(m.atoms[w])) {
            val q = v3(m.atoms[w]); u = floatArrayOf(u[0] + q[0] - mid3[0], u[1] + q[1] - mid3[1], u[2] + q[2] - mid3[2])
        }
        val up = floatArrayOf(u[0] - dot3(u, e1) * e1[0], u[1] - dot3(u, e1) * e1[1], u[2] - dot3(u, e1) * e1[2])
        val s = if (sqrt(dot3(up, up)) > 0.2f) unit3(floatArrayOf(-up[0], -up[1], -up[2])) else anyPerp(e1)
        val a2 = floatArrayOf(A.x2, A.y2); val b2 = floatArrayOf(B.x2, B.y2)
        val mx = (a2[0] + b2[0]) / 2; val my = (a2[1] + b2[1]) / 2
        val el2 = unit3(floatArrayOf(b2[0] - a2[0], b2[1] - a2[1], 0f))
        val sd = side2 ?: floatArrayOf(-el2[1], el2[0])
        for (i in ringNew) {
            val p = atoms[i]
            val rx = p.x2 - mx; val ry = p.y2 - my
            val along = rx * el2[0] + ry * el2[1]; val perp = rx * sd[0] + ry * sd[1]
            atoms[i] = p.copy(x = mid3[0] + e1[0] * along + s[0] * perp, y = mid3[1] + e1[1] * along + s[1] * perp, z = mid3[2] + e1[2] * along + s[2] * perp)
        }
    } else if (anchorAtom != null) {
        val A = m.atoms[anchorAtom]
        if (!known3(A)) return
        val nbs = neighbors(m, anchorAtom).filter { known3(m.atoms[it]) }.map { unit3(floatArrayOf(m.atoms[it].x - A.x, m.atoms[it].y - A.y, m.atoms[it].z - A.z)) }
        var ex = floatArrayOf(0f, 0f, 0f)
        for (n in nbs) ex = floatArrayOf(ex[0] - n[0], ex[1] - n[1], ex[2] - n[2])
        ex = unit3(ex)
        if (nbs.isEmpty() || sqrt(dot3(ex, ex)) < 0.3f) {      // aucune direction évidente : la plus écartée des liaisons
            var best = fib[0]; var bs = -1e9f
            for (f in fib) { var mn = 3f; for (n in nbs) mn = minOf(mn, kotlin.math.acos((f.first * n[0] + f.second * n[1] + f.third * n[2]).coerceIn(-1f, 1f))); if (mn > bs) { bs = mn; best = f } }
            ex = floatArrayOf(best.first, best.second, best.third)
        }
        var ey = if (nbs.isNotEmpty()) { val n0 = nbs[0]; val d = dot3(n0, ex); unit3(floatArrayOf(n0[0] - d * ex[0], n0[1] - d * ex[1], n0[2] - d * ex[2])) } else floatArrayOf(0f, 0f, 0f)
        if (sqrt(dot3(ey, ey)) < 0.3f) ey = anyPerp(ex)
        val c = cos(dirAng); val sn = sin(dirAng)
        for (i in ringNew) {
            val p = atoms[i]
            val rx = p.x2 - A.x2; val ry = p.y2 - A.y2
            val ux = rx * c + ry * sn; val uy = -rx * sn + ry * c
            atoms[i] = p.copy(x = A.x + ux * ex[0] + uy * ey[0], y = A.y + ux * ex[1] + uy * ey[1], z = A.z + ux * ex[2] + uy * ey[2])
        }
    } else {
        for (i in ringNew) { val p = atoms[i]; atoms[i] = p.copy(x = p.x2, y = p.y2, z = 0f) }
    }
}

/** Cycle modèle à k sommets (carbones). anchorAtom : un sommet est cet atome ; anchorBond : le cycle est fusionné sur cette liaison. */
fun addRing2d(m: Mol, k: Int, aromatic: Boolean, at: Pair<Float, Float>, anchorAtom: Int?, anchorBond: Int?, autoH: Boolean): Pair<Mol, List<Int>> {
    val R = L2 / (2f * sin(PI.toFloat() / k))
    val ap = R * cos(PI.toFloat() / k)
    val n0 = m.atoms.size
    val newAtoms = ArrayList<Atom>(); val newBonds = ArrayList<Bond>()
    val newIdx = ArrayList<Int>()
    val ringIdx = IntArray(k)
    var cx: Float; var cy: Float; var startAng: Float; var dirSign = 1f
    var dirAng = 0f; var side2: FloatArray? = null
    fun mk(x: Float, y: Float): Int { newAtoms.add(Atom("C", Float.NaN, Float.NaN, Float.NaN, x, y)); newIdx.add(n0 + newAtoms.size - 1); return n0 + newAtoms.size - 1 }
    if (anchorBond != null) {
        val b = m.bonds[anchorBond]
        val a = m.atoms[b.a]; val c = m.atoms[b.b]
        val mx = (a.x2 + c.x2) / 2; val my = (a.y2 + c.y2) / 2
        val dx = c.x2 - a.x2; val dy = c.y2 - a.y2; val l = sqrt(dx * dx + dy * dy) + 1e-6f
        var nx = -dy / l; var ny = dx / l
        // côté le moins encombré : opposé au barycentre des voisins des deux atomes
        var sx = 0f; var sy = 0f
        for (u in listOf(b.a, b.b)) for (w in neighbors(m, u)) if (w != b.a && w != b.b && m.atoms[w].has2d && !(autoH && m.atoms[w].el == "H")) { sx += m.atoms[w].x2 - mx; sy += m.atoms[w].y2 - my }
        if (sx * nx + sy * ny > 0f) { nx = -nx; ny = -ny }
        cx = mx + nx * ap; cy = my + ny * ap
        side2 = floatArrayOf(nx, ny)
        // sommets : A et B existants, puis k-2 nouveaux dans le sens A → B → …
        val angA = atan2(a.y2 - cy, a.x2 - cx); val angB = atan2(c.y2 - cy, c.x2 - cx)
        var step = angB - angA
        while (step > PI) step -= (2 * PI).toFloat(); while (step < -PI) step += (2 * PI).toFloat()
        dirSign = if (step > 0) 1f else -1f
        ringIdx[0] = b.a; ringIdx[1] = b.b
        for (q in 2 until k) { val th = angA + dirSign * 2f * PI.toFloat() * q / k; ringIdx[q] = mk(cx + R * cos(th), cy + R * sin(th)) }
    } else if (anchorAtom != null) {
        // le cycle est un substituant : lié à l'atome par une liaison simple, dans la direction libre
        val a = m.atoms[anchorAtom]
        val dir = freeAngle2d(m, anchorAtom, autoH)
        dirAng = dir
        cx = a.x2 + (L2 + R) * cos(dir); cy = a.y2 + (L2 + R) * sin(dir)
        startAng = dir + PI.toFloat()
        for (q in 0 until k) { val th = startAng + 2f * PI.toFloat() * q / k; ringIdx[q] = mk(cx + R * cos(th), cy + R * sin(th)) }
        newBonds.add(Bond(anchorAtom, ringIdx[0], 1))
    } else {
        cx = at.first; cy = at.second
        for (q in 0 until k) { val th = -PI.toFloat() / 2 + 2f * PI.toFloat() * q / k; ringIdx[q] = mk(cx + R * cos(th), cy + R * sin(th)) }
    }
    // liaisons du cycle (celles qui n'existent pas encore) ; benzène : alternance simple/double
    val existing = HashSet<Long>()
    for (b in m.bonds) existing.add(min(b.a, b.b).toLong() * 1000000 + max(b.a, b.b))
    // départ de l'alternance : si une liaison existante est double, la suivante est simple
    val ord = BooleanArray(k) { false }
    if (aromatic && k == 6) {
        // on choisit la phase (0 ou 1) compatible avec les liaisons doubles déjà présentes dans le cycle
        var phase = 0
        for (q in 0 until k) {
            val a = ringIdx[q]; val c = ringIdx[(q + 1) % k]
            val e = m.bonds.firstOrNull { (it.a == a && it.b == c) || (it.a == c && it.b == a) }
            if (e != null && e.o == 2) { phase = q % 2; break }
        }
        for (q in 0 until k) ord[q] = (q % 2) == phase
    }
    for (q in 0 until k) {
        val a = ringIdx[q]; val c = ringIdx[(q + 1) % k]
        val key = min(a, c).toLong() * 1000000 + max(a, c)
        if (key in existing) continue
        // une liaison qui touche un atome existant reste simple (pas de dépassement de valence)
        newBonds.add(Bond(a, c, if (ord[q] && a >= n0 && c >= n0) 2 else 1))
    }
    val all = (m.atoms + newAtoms).toMutableList()
    ring3d(m, all, newIdx, anchorAtom, anchorBond, dirAng, side2, autoH)
    return Mol(all, m.bonds + newBonds) to newIdx
}

/**
 * Donne une position 3D aux atomes `newIdx` (dont la position 3D n'est pas encore connue) : chacun est posé à longueur de
 * liaison de son voisin déjà placé, dans la direction qui l'écarte le plus des autres liaisons de ce voisin
 * (en favorisant la direction du dessin 2D). Les atomes sans voisin placé reprennent leur position 2D (z = 0).
 */
fun place3d(m: Mol, newIdx: List<Int>): Mol {
    val atoms = m.atoms.toMutableList()
    val known = BooleanArray(atoms.size) { it !in newIdx || !atoms[it].x.isNaN() }
    val todo = ArrayList(newIdx.filter { !known[it] })
    var guard = 0
    while (todo.isNotEmpty() && guard++ < 10000) {
        // premier atome à voisin placé ; sinon graine
        val pick = todo.firstOrNull { u -> neighbors(m, u).any { known[it] } }
        if (pick == null) {
            val u = todo.removeAt(0)
            val a = atoms[u]
            // sans voisin : position du dessin (mêmes unités : Å)
            var ox = 0f; var oy = 0f; var oz = 0f
            if (known.any { it }) { // fragment séparé : légèrement en retrait pour limiter les recouvrements
                oz = 0f
            }
            atoms[u] = a.copy(x = a.x2 + ox, y = a.y2 + oy, z = oz)
            known[u] = true
            continue
        }
        todo.remove(pick)
        val v = neighbors(m, pick).first { known[it] }
        val av = atoms[v]; val au = atoms[pick]
        val others = neighbors(m, v).filter { known[it] && it != pick }.map {
            val b = atoms[it]
            val dx = b.x - av.x; val dy = b.y - av.y; val dz = b.z - av.z
            val d = sqrt(dx * dx + dy * dy + dz * dz) + 1e-6f
            floatArrayOf(dx / d, dy / d, dz / d)
        }
        // direction souhaitée dans le plan du dessin
        var wx = au.x2 - av.x2; var wy = au.y2 - av.y2
        val wl = sqrt(wx * wx + wy * wy) + 1e-6f; wx /= wl; wy /= wl
        var best = fib[0]; var bs = -1e9f
        for (f in fib) {
            var minAng = 1e9f
            for (o in others) {
                val c = (f.first * o[0] + f.second * o[1] + f.third * o[2]).coerceIn(-1f, 1f)
                val ang = kotlin.math.acos(c)
                if (ang < minAng) minAng = ang
            }
            if (others.isEmpty()) minAng = 2f
            val s = minAng + 0.35f * (f.first * wx + f.second * wy)
            if (s > bs) { bs = s; best = f }
        }
        val len = bl(av.el, au.el)
        atoms[pick] = au.copy(x = av.x + best.first * len, y = av.y + best.second * len, z = av.z + best.third * len)
        known[pick] = true
    }
    return Mol(atoms, m.bonds)
}

/** Relaxe les nouveaux atomes autour des anciens (qui restent fixes). */
fun relaxNew(m: Mol, newIdx: List<Int>, iters: Int = 300): Mol {
    val fixed = m.atoms.indices.filter { it !in newIdx }.toSet()
    return relax(m, iters, fixed)
}

/** Convertit la molécule 2D saisie : de nouveaux atomes → 3D complète. Si tout est nouveau, aucun atome n'est fixe. */
fun finish2d(m: Mol, newIdx: List<Int>, autoH: Boolean): Mol {
    var r = place3d(m, newIdx)
    r = relaxNew(r, newIdx)
    if (autoH) {
        val before = r.atoms.size
        r = addH(r)
        val hs = (before until r.atoms.size).toList()
        if (hs.isNotEmpty()) r = relax(r, 60, r.atoms.indices.filter { it < before && it !in newIdx }.toSet())
    }
    return ensure2d(r)
}
