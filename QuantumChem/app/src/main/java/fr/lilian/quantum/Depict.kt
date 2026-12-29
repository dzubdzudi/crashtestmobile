package fr.lilian.quantum

import kotlin.math.PI
import kotlin.math.abs
import kotlin.math.atan2
import kotlin.math.ceil
import kotlin.math.cos
import kotlin.math.max
import kotlin.math.min
import kotlin.math.sin
import kotlin.math.sqrt

// Dessin 2D (formule topologique) : mise en page des atomes, sans aucune dépendance Android.
//
// Chaque atome porte deux jeux de coordonnées : x/y/z pour la 3D, x2/y2 pour le dessin. Le dessin ne change
// JAMAIS quand la 3D change (optimisation xtb, déplacement d'un atome) : il décrit la topologie, pas la géométrie.
// Quand un atome n'a pas encore de position 2D (molécule venue d'un xyz, hydrogène ajouté en 3D, atome dessiné en
// 3D), `ensure2d` le place sans toucher aux atomes déjà placés.

/** Longueur d'une liaison dans le dessin (unités arbitraires ; l'écran la multiplie par un zoom). */
const val L2 = 1.5f

private const val TWO_PI = (2.0 * PI).toFloat()
private val DEG120 = (2.0 * PI / 3.0).toFloat()

private fun normAng(a: Float): Float {
    var r = a % TWO_PI
    if (r < 0f) r += TWO_PI
    return r
}

/** Cycles minimaux (SSSR approché) du graphe des atomes lourds. Chaque cycle est donné dans l'ordre du parcours. */
fun findRings(n: Int, adj: List<IntArray>, active: BooleanArray): List<IntArray> {
    val edges = ArrayList<IntArray>()
    for (a in 0 until n) if (active[a]) for (b in adj[a]) if (b > a && active[b]) edges.add(intArrayOf(a, b))
    val nComp = run {
        val seen = BooleanArray(n); var c = 0
        for (s in 0 until n) if (active[s] && !seen[s]) {
            c++; val st = ArrayDeque<Int>(); st.add(s); seen[s] = true
            while (st.isNotEmpty()) { val u = st.removeLast(); for (v in adj[u]) if (active[v] && !seen[v]) { seen[v] = true; st.add(v) } }
        }
        c
    }
    val nAct = (0 until n).count { active[it] }
    val target = edges.size - nAct + nComp
    if (target <= 0) return emptyList()
    val edgeIndex = HashMap<Long, Int>()
    edges.forEachIndexed { i, e -> edgeIndex[e[0].toLong() * n + e[1]] = i }
    fun eid(a: Int, b: Int) = edgeIndex[(min(a, b)).toLong() * n + max(a, b)]!!
    // cycle candidat le plus court passant par chaque arête
    val cands = ArrayList<IntArray>()
    for (e in edges) {
        val src = e[0]; val dst = e[1]
        val prev = IntArray(n) { -1 }
        val dq = ArrayDeque<Int>(); dq.add(src); prev[src] = src
        while (dq.isNotEmpty() && prev[dst] == -1) {
            val u = dq.removeFirst()
            for (v in adj[u]) {
                if (!active[v] || prev[v] != -1) continue
                if (u == src && v == dst) continue
                prev[v] = u; dq.add(v)
            }
        }
        if (prev[dst] == -1) continue
        val path = ArrayList<Int>(); var c = dst
        while (c != src) { path.add(c); c = prev[c] }
        path.add(src)
        cands.add(path.toIntArray())
    }
    cands.sortBy { it.size }
    // sélection d'une base indépendante (GF(2)) de l'espace des cycles
    val words = (edges.size + 63) / 64
    val basis = ArrayList<LongArray>()
    val pivots = ArrayList<Int>()
    val out = ArrayList<IntArray>()
    val seenKeys = HashSet<String>()
    for (c in cands) {
        val key = c.sorted().joinToString(",")
        if (!seenKeys.add(key)) continue
        val v = LongArray(words)
        for (i in c.indices) { val id = eid(c[i], c[(i + 1) % c.size]); v[id shr 6] = v[id shr 6] xor (1L shl (id and 63)) }
        for (k in basis.indices) {
            val p = pivots[k]
            if ((v[p shr 6] ushr (p and 63)) and 1L == 1L) for (w in 0 until words) v[w] = v[w] xor basis[k][w]
        }
        var piv = -1
        for (w in 0 until words) if (v[w] != 0L) { piv = (w shl 6) + java.lang.Long.numberOfTrailingZeros(v[w]); break }
        if (piv < 0) continue
        basis.add(v); pivots.add(piv); out.add(c)
        if (out.size == target) break
    }
    return out
}

/** Mise en page 2D. Les atomes qui ont déjà (x2, y2) ne bougent pas ; les autres sont placés autour. */
fun ensure2d(m: Mol, redo: Boolean = false): Mol {
    val n = m.atoms.size
    if (n == 0) return m
    if (!redo && m.atoms.all { it.has2d }) return m
    val x = FloatArray(n) { if (redo) Float.NaN else m.atoms[it].x2 }
    val y = FloatArray(n) { if (redo) Float.NaN else m.atoms[it].y2 }
    Layout2D(m, x, y).run()
    return Mol(m.atoms.mapIndexed { i, a -> a.copy(x2 = x[i], y2 = y[i]) }, m.bonds)
}

private class Layout2D(val m: Mol, val x: FloatArray, val y: FloatArray) {
    val n = m.atoms.size
    val placed = BooleanArray(n) { !x[it].isNaN() && !y[it].isNaN() }
    val seed = BooleanArray(n) { !x[it].isNaN() && !y[it].isNaN() }   // atomes qui avaient déjà une position : intouchables
    val adj: List<IntArray>
    val order = HashMap<Long, Int>()
    val heavy = BooleanArray(n) { m.atoms[it].el != "H" }
    val sideAt = IntArray(n) { 1 }
    var rings: List<IntArray> = emptyList()
    val ringsOf: List<MutableList<Int>> = List(n) { ArrayList() }
    val sysOf = IntArray(n) { -1 }
    val systems = ArrayList<IntArray>() // indices de cycles par système
    val sysAtoms = ArrayList<IntArray>()
    val sysCache = HashMap<Int, Pair<FloatArray, FloatArray>>()

    init {
        val l = List(n) { ArrayList<Int>() }
        for (b in m.bonds) {
            if (b.a == b.b || b.a !in 0 until n || b.b !in 0 until n) continue
            l[b.a].add(b.b); l[b.b].add(b.a)
            order[min(b.a, b.b).toLong() * n + max(b.a, b.b)] = b.o
        }
        adj = l.map { it.toIntArray() }
    }

    fun bondOrder(a: Int, b: Int) = order[min(a, b).toLong() * n + max(a, b)] ?: 1

    fun run() {
        rings = findRings(n, adj, heavy)
        rings.forEachIndexed { i, r -> for (a in r) ringsOf[a].add(i) }
        // systèmes de cycles : cycles qui partagent au moins un atome
        val sys = IntArray(rings.size) { -1 }
        for (i in rings.indices) if (sys[i] == -1) {
            val id = systems.size; val members = ArrayList<Int>(); val st = ArrayDeque<Int>()
            st.add(i); sys[i] = id
            while (st.isNotEmpty()) {
                val c = st.removeLast(); members.add(c)
                for (a in rings[c]) for (d in ringsOf[a]) if (sys[d] == -1) { sys[d] = id; st.add(d) }
            }
            systems.add(members.toIntArray())
            sysAtoms.add(members.flatMap { rings[it].toList() }.distinct().toIntArray())
        }
        for (s in systems.indices) for (a in sysAtoms[s]) sysOf[a] = s
        // composantes connexes des atomes lourds
        val comp = IntArray(n) { -1 }
        var nc = 0
        for (s in 0 until n) if (heavy[s] && comp[s] == -1) {
            val st = ArrayDeque<Int>(); st.add(s); comp[s] = nc
            while (st.isNotEmpty()) { val u = st.removeLast(); for (v in adj[u]) if (heavy[v] && comp[v] == -1) { comp[v] = nc; st.add(v) } }
            nc++
        }
        var cursorX = 0f
        if (placed.any { it }) cursorX = (0 until n).filter { placed[it] }.maxOf { x[it] } + 2.5f * L2
        for (c in 0 until nc) {
            val atoms = (0 until n).filter { comp[it] == c }
            if (atoms.all { placed[it] }) continue
            if (atoms.none { placed[it] }) startComponent(atoms, cursorX)
            grow(atoms)
            val xs = atoms.filter { placed[it] }.map { x[it] }
            if (atoms.none { false }) cursorX = max(cursorX, (xs.maxOrNull() ?: cursorX) + 2.5f * L2)
        }
        relieveOverlaps()
        // hydrogènes et autres atomes restants
        placeHydrogens()
        // atomes isolés sans voisin (H seul, ion…)
        for (i in 0 until n) if (!placed[i]) { x[i] = cursorX; y[i] = 0f; placed[i] = true; cursorX += 2f * L2 }
    }

    fun startComponent(atoms: List<Int>, ox: Float) {
        val ringAtoms = atoms.filter { sysOf[it] >= 0 }
        if (ringAtoms.isNotEmpty()) {
            val s = ringAtoms.map { sysOf[it] }.distinct().maxByOrNull { sysAtoms[it].size }!!
            val (lx, ly) = ringSystemLocal(s)
            val at = sysAtoms[s]
            var cx = 0f; var cy = 0f
            at.indices.forEach { cx += lx[it]; cy += ly[it] }
            cx /= at.size; cy /= at.size
            // le système est posé avec son centre à (ox + rayon, 0)
            val minX = at.indices.minOf { lx[it] }
            for (k in at.indices) { x[at[k]] = lx[k] - minX + ox; y[at[k]] = ly[k] - cy; placed[at[k]] = true }
        } else {
            // début d'une chaîne : une extrémité du plus long chemin
            val a0 = atoms.firstOrNull { adj[it].count { v -> heavy[v] } <= 1 } ?: atoms[0]
            val far = bfsFarthest(a0)
            val st = if (adj[far].count { heavy[it] } <= 1) far else a0
            x[st] = ox; y[st] = 0f; placed[st] = true
        }
    }

    fun bfsFarthest(s: Int): Int {
        val d = IntArray(n) { -1 }; d[s] = 0
        val q = ArrayDeque<Int>(); q.add(s); var last = s
        while (q.isNotEmpty()) { val u = q.removeFirst(); last = u; for (v in adj[u]) if (heavy[v] && d[v] == -1) { d[v] = d[u] + 1; q.add(v) } }
        return last
    }

    /** Propage la mise en page depuis les atomes déjà placés. */
    fun grow(atoms: List<Int>) {
        val q = ArrayDeque<Int>()
        for (a in atoms) if (placed[a]) q.add(a)
        var guard = 0
        while (q.isNotEmpty() && guard++ < 100000) {
            val a = q.removeFirst()
            val subs = adj[a].filter { heavy[it] && !placed[it] }
            if (subs.isEmpty()) continue
            // groupes : voisins appartenant à un système de cycles entièrement libre → posés d'un bloc
            val singles = ArrayList<Int>(); val blocks = ArrayList<Int>()
            for (u in subs) {
                val s = sysOf[u]
                if (s >= 0 && sysAtoms[s].none { placed[it] }) { if (blocks.none { sysOf[it] == s }) blocks.add(u) else singles.add(u) } else singles.add(u)
            }
            val all = blocks + singles.filter { sysOf[it] < 0 || true }
            val dirs = freeDirections(a, all.size, all)
            for ((k, u) in all.withIndex()) {
                if (placed[u]) continue
                val ang = dirs[k]
                if (u in blocks) {
                    placeBlock(sysOf[u], u, a, ang)
                    for (t in sysAtoms[sysOf[u]]) q.add(t)
                } else {
                    x[u] = x[a] + L2 * cos(ang); y[u] = y[a] + L2 * sin(ang); placed[u] = true
                    val sa = sideUsed[a]
                    sideAt[u] = if (sa != 0) -sa else 1
                    q.add(u)
                }
            }
            // anneaux partiellement placés : complétés dès que possible
            completeRings(a)
        }
        for (a in atoms) if (!placed[a]) {
            // atome lourd inaccessible (graphe incohérent) : posé à côté de son premier voisin placé
            val nb = adj[a].firstOrNull { placed[it] }
            if (nb != null) { x[a] = x[nb] + L2; y[a] = y[nb]; placed[a] = true }
        }
        for (a in atoms) completeRings(a)
        for (a in atoms) if (!placed[a]) { x[a] = 0f; y[a] = 0f; placed[a] = true }
    }

    val sideUsed = IntArray(n)

    fun angleOf(a: Int, b: Int) = atan2(y[b] - y[a], x[b] - x[a])

    fun isLinear(a: Int): Boolean {
        val el = m.atoms[a].el
        val bo = adj[a].map { bondOrder(a, it) }
        val nbHeavy = adj[a].count { heavy[it] }
        if (bo.any { it == 3 }) return true
        if (bo.count { it == 2 } >= 2 && nbHeavy == 2) return true
        if (el == "N" && false) return true
        return false
    }

    /** Directions libres pour `m2` nouveaux voisins de l'atome a. */
    fun freeDirections(a: Int, m2: Int, subs: List<Int>): FloatArray {
        val ex = adj[a].filter { placed[it] && (heavy[it] || true) }.map { normAng(angleOf(a, it)) }.sorted()
        val res = FloatArray(m2)
        if (m2 == 0) return res
        if (ex.isEmpty()) {
            if (m2 == 1) { res[0] = 0f; return res }
            for (k in 0 until m2) res[k] = TWO_PI * k / m2
            return res
        }
        if (ex.size == 1) {
            val e0 = ex[0]
            if (isLinear(a) && m2 == 1) { res[0] = normAng(e0 + PI.toFloat()); return res }
            when (m2) {
                1 -> {
                    var side = if (sideUsed[a] != 0) sideUsed[a] else (if (sideAt[a] != 0) sideAt[a] else 1)
                    // essai des deux côtés ; préférence au zigzag, sauf collision
                    val cands = intArrayOf(side, -side)
                    var best = side; var bestScore = -1f
                    for ((ci, sd) in cands.withIndex()) {
                        val ang = e0 + sd * DEG120
                        val px = x[a] + L2 * cos(ang); val py = y[a] + L2 * sin(ang)
                        var md = 1e9f
                        for (i in 0 until n) if (placed[i] && i != a) { val d = sqrt((x[i] - px) * (x[i] - px) + (y[i] - py) * (y[i] - py)); if (d < md) md = d }
                        val score = md + (if (ci == 0) 0.25f * L2 else 0f)
                        if (score > bestScore) { bestScore = score; best = sd }
                    }
                    sideUsed[a] = best
                    res[0] = normAng(e0 + best * DEG120)
                }
                2 -> { res[0] = normAng(e0 + DEG120); res[1] = normAng(e0 - DEG120) }
                3 -> { res[0] = normAng(e0 + PI.toFloat() / 2); res[1] = normAng(e0 + PI.toFloat()); res[2] = normAng(e0 - PI.toFloat() / 2) }
                else -> for (k in 0 until m2) res[k] = normAng(e0 + TWO_PI * (k + 1) / (m2 + 1))
            }
            return res
        }
        // k >= 2 : plus grand intervalle libre
        var bi = 0; var bg = -1f
        for (i in ex.indices) {
            val nx = if (i + 1 < ex.size) ex[i + 1] else ex[0] + TWO_PI
            val g = nx - ex[i]
            if (g > bg) { bg = g; bi = i }
        }
        for (k in 0 until m2) res[k] = normAng(ex[bi] + bg * (k + 1) / (m2 + 1))
        return res
    }

    /** Pose le système de cycles s de sorte que l'atome u (relié à a) soit à la position voulue, le système vers l'extérieur. */
    fun placeBlock(s: Int, u: Int, a: Int, ang: Float) {
        val (lx, ly) = ringSystemLocal(s)
        val at = sysAtoms[s]
        val iu = at.indexOf(u)
        var cx = 0f; var cy = 0f
        for (k in at.indices) { cx += lx[k]; cy += ly[k] }
        cx /= at.size; cy /= at.size
        val tx = x[a] + L2 * cos(ang); val ty = y[a] + L2 * sin(ang)
        // direction « vers l'intérieur » du système vu depuis u : elle doit suivre la direction a→u
        val vx = cx - lx[iu]; val vy = cy - ly[iu]
        val vlen = sqrt(vx * vx + vy * vy)
        val axx = if (vlen < 1e-4f) 1f else vx / vlen; val axy = if (vlen < 1e-4f) 0f else vy / vlen
        val rot = ang - atan2(axy, axx)
        val cr = cos(rot); val sr = sin(rot)
        fun xf(k: Int, mir: Boolean): FloatArray {
            var dx = lx[k] - lx[iu]; var dy = ly[k] - ly[iu]
            if (mir) { val dot = dx * axx + dy * axy; val px = 2 * dot * axx - dx; val py = 2 * dot * axy - dy; dx = px; dy = py }
            return floatArrayOf(tx + cr * dx - sr * dy, ty + sr * dx + cr * dy)
        }
        // deux orientations possibles (image miroir) ; on garde celle qui dégage le plus
        var bestMir = false; var bestD = -1f
        for (mir in booleanArrayOf(false, true)) {
            var md = 1e9f
            for (k in at.indices) {
                if (k == iu) continue
                val q = xf(k, mir)
                for (i in 0 until n) if (placed[i] && i != a) {
                    val d = sqrt((x[i] - q[0]) * (x[i] - q[0]) + (y[i] - q[1]) * (y[i] - q[1])); if (d < md) md = d
                }
            }
            if (md > bestD + 1e-3f) { bestD = md; bestMir = mir }
        }
        for (k in at.indices) { val q = xf(k, bestMir); x[at[k]] = q[0]; y[at[k]] = q[1]; placed[at[k]] = true }
        sideAt[u] = 1
    }

    /** Position locale (centrée) des atomes d'un système de cycles. */
    fun ringSystemLocal(s: Int): Pair<FloatArray, FloatArray> {
        sysCache[s]?.let { return it }
        val at = sysAtoms[s]
        val idx = HashMap<Int, Int>(); at.forEachIndexed { i, a -> idx[a] = i }
        val lx = FloatArray(at.size) { Float.NaN }; val ly = FloatArray(at.size) { Float.NaN }
        val rs = systems[s].toMutableList()
        // cycle de départ : le plus grand
        rs.sortByDescending { rings[it].size }
        val done = ArrayList<Int>()
        // positions idéales d'un polygone régulier qui prolonge l'arête p→q (p, q déjà placés), côté `side` (+1 = gauche)
        fun polyIdeal(r: IntArray, p: Int, q: Int, side: Float): HashMap<Int, FloatArray> {
            val k = r.size
            val ip = r.indexOf(p)
            val step = if (r[(ip + 1) % k] == q) 1 else -1
            var cxp = lx[idx[p]!!]; var cyp = ly[idx[p]!!]
            var dir = atan2(ly[idx[q]!!] - cyp, lx[idx[q]!!] - cxp)
            var cur = ip
            val res = HashMap<Int, FloatArray>()
            for (t in 0 until k - 1) {
                val nxt = ((cur + step) % k + k) % k
                cxp += L2 * cos(dir); cyp += L2 * sin(dir)
                res[r[nxt]] = floatArrayOf(cxp, cyp)
                dir += side * TWO_PI / k
                cur = nxt
            }
            return res
        }
        fun extendPoly(r: IntArray, p: Int, q: Int) {
            val a1 = polyIdeal(r, p, q, 1f); val a2 = polyIdeal(r, p, q, -1f)
            fun score(m1: HashMap<Int, FloatArray>): Float {
                var err = 0f; var nPl = 0
                var clear = 1e9f
                for ((at0, pos) in m1) {
                    if (at0 == q) continue
                    val i = idx[at0]!!
                    if (!lx[i].isNaN()) { err += sqrt((lx[i] - pos[0]) * (lx[i] - pos[0]) + (ly[i] - pos[1]) * (ly[i] - pos[1])); nPl++ }
                    else for (j in lx.indices) if (!lx[j].isNaN()) {
                        val d = sqrt((lx[j] - pos[0]) * (lx[j] - pos[0]) + (ly[j] - pos[1]) * (ly[j] - pos[1])); if (d < clear) clear = d
                    }
                }
                return if (nPl > 0) err else -clear   // plus petit = meilleur
            }
            val use = if (score(a1) <= score(a2)) a1 else a2
            for ((at0, pos) in use) { val i = idx[at0]!!; if (lx[i].isNaN()) { lx[i] = pos[0]; ly[i] = pos[1] } }
        }
        // premier cycle : polygone régulier
        val r0 = rings[rs[0]]
        run {
            val k = r0.size
            val rad = L2 / (2f * sin(PI.toFloat() / k))
            for (i in 0 until k) {
                val th = TWO_PI * i / k + PI.toFloat() / 2f
                lx[idx[r0[i]]!!] = rad * cos(th); ly[idx[r0[i]]!!] = rad * sin(th)
            }
        }
        done.add(rs[0])
        val todo = rs.drop(1).toMutableList()
        var guard = 0
        while (todo.isNotEmpty() && guard++ < 200) {
            // cycle avec le plus d'atomes déjà placés (au moins 1)
            val cand = todo.map { r -> r to rings[r].count { !lx[idx[it]!!].isNaN() } }.filter { it.second > 0 }.maxByOrNull { it.second }
            if (cand == null) break
            val r = rings[cand.first]; todo.remove(cand.first)
            val shared = r.filter { !lx[idx[it]!!].isNaN() }
            val k = r.size
            if (shared.size == k) continue
            // plus longue suite d'atomes consécutifs déjà placés ; le polygone repart de son extrémité
            var runEnd = -1; var runLen = 0
            run {
                for (i0 in 0 until k) {
                    if (lx[idx[r[(i0 - 1 + k) % k]]!!].isNaN() && !lx[idx[r[i0]]!!].isNaN()) {
                        var l = 0
                        while (l < k && !lx[idx[r[(i0 + l) % k]]!!].isNaN()) l++
                        if (l > runLen) { runLen = l; runEnd = (i0 + l - 1) % k }
                    }
                }
            }
            if (runLen >= 2 && shared.size == runLen) {
                // atomes déjà placés = une seule suite : on prolonge le polygone régulier depuis la fin de la suite
                extendPoly(r, r[(runEnd - 1 + k) % k], r[runEnd])
            } else if (shared.size == 1) {
                // spiro : un seul atome en commun ; le cycle part dans la direction opposée aux voisins déjà placés
                val a = shared[0]; val ia = idx[a]!!
                var ux = 0f; var uy = 0f
                for (b in adj[a]) { val ib = idx[b]; if (ib != null && !lx[ib].isNaN()) { ux += lx[ib] - lx[ia]; uy += ly[ib] - ly[ia] } }
                val dirAng = if (abs(ux) + abs(uy) < 1e-4f) 0f else atan2(-uy, -ux)
                val rad = L2 / (2f * sin(PI.toFloat() / k))
                val cx = lx[ia] + rad * cos(dirAng); val cy = ly[ia] + rad * sin(dirAng)
                val i0 = r.indexOf(a)
                for (t in 0 until k) {
                    val an = r[(i0 + t) % k]
                    val th = atan2(ly[ia] - cy, lx[ia] - cx) + TWO_PI * t / k
                    if (lx[idx[an]!!].isNaN()) { lx[idx[an]!!] = cx + rad * cos(th); ly[idx[an]!!] = cy + rad * sin(th) }
                }
            } else {
                // pont : suites d'atomes non placés entre deux atomes placés, tracées en arc
                bridgeRun(r, idx, lx, ly)
            }
            done.add(cand.first)
        }
        // atomes restants (système mal formé)
        for (t in at.indices) if (lx[t].isNaN()) { lx[t] = (t % 5) * 0.2f; ly[t] = (t / 5) * 0.2f }
        // si un pont a été tracé, léger ajustement des longueurs
        if (bridged(s)) stressLayout(at, idx, lx, ly)
        val res = Pair(lx, ly)
        sysCache[s] = res
        return res
    }

    fun bridged(s: Int): Boolean {
        val rs = systems[s]
        for (i in rs.indices) for (j in i + 1 until rs.size) {
            val c = rings[rs[i]].count { it in rings[rs[j]] }
            if (c > 2) return true
        }
        return false
    }

    fun bridgeRun(r: IntArray, idx: HashMap<Int, Int>, lx: FloatArray, ly: FloatArray) {
        val k = r.size
        var i = 0
        while (i < k) {
            if (lx[idx[r[i]]!!].isNaN()) {
                var j = i
                while (j < k && lx[idx[r[j]]!!].isNaN()) j++
                val p = r[(i - 1 + k) % k]; val q = r[j % k]
                val run = j - i
                val ip = idx[p]!!; val iq = idx[q]!!
                val cx = lx[ip]; val cy = ly[ip]; val dx = lx[iq] - cx; val dy = ly[iq] - cy
                val chord = sqrt(dx * dx + dy * dy) + 1e-6f
                val want = (run + 1) * L2
                val h = if (want > chord) sqrt(3f * chord * (want - chord) / 8f) else 0f
                var mx = 0f; var my = 0f; var cnt = 0
                for (t in lx.indices) if (!lx[t].isNaN()) { mx += lx[t]; my += ly[t]; cnt++ }
                mx /= max(cnt, 1); my /= max(cnt, 1)
                val nx = -dy / chord; val ny = dx / chord
                val sgn = if ((mx - (cx + dx / 2)) * nx + (my - (cy + dy / 2)) * ny > 0f) -1f else 1f
                for (t in 1..run) {
                    val f = t.toFloat() / (run + 1)
                    val bump = h * 4f * f * (1f - f)
                    val id = idx[r[i + t - 1]]!!
                    lx[id] = cx + dx * f + sgn * nx * bump; ly[id] = cy + dy * f + sgn * ny * bump
                }
                i = j
            } else i++
        }
    }

    /** Mise en page par minimisation de contraintes de distance (cages, systèmes pontés), départ depuis la mise en page actuelle. */
    fun stressLayout(at: IntArray, idx: HashMap<Int, Int>, lx: FloatArray, ly: FloatArray) {
        val k = at.size
        val hop = Array(k) { IntArray(k) { -1 } }
        for (s0 in 0 until k) {
            val q = ArrayDeque<Int>(); q.add(s0); hop[s0][s0] = 0
            while (q.isNotEmpty()) {
                val u = q.removeFirst()
                for (b in adj[at[u]]) { val v = idx[b] ?: continue; if (hop[s0][v] == -1) { hop[s0][v] = hop[s0][u] + 1; q.add(v) } }
            }
        }
        val d = Array(k) { i -> FloatArray(k) { j -> if (i == j || hop[i][j] <= 0) 0f else L2 * (1f + 0.75f * (hop[i][j] - 1)) } }
        for (it in 0 until k) if (lx[it].isNaN()) { val th = TWO_PI * it / k; lx[it] = L2 * cos(th); ly[it] = L2 * sin(th) }
        val nx = FloatArray(k); val ny = FloatArray(k)
        repeat(400) {
            for (i in 0 until k) {
                var sx = 0f; var sy = 0f; var sw = 0f
                for (j in 0 until k) {
                    if (i == j || d[i][j] == 0f) continue
                    val w = 1f / (d[i][j] * d[i][j])
                    val dx = lx[i] - lx[j]; val dy = ly[i] - ly[j]
                    val dist = sqrt(dx * dx + dy * dy) + 1e-6f
                    sx += w * (lx[j] + d[i][j] * dx / dist); sy += w * (ly[j] + d[i][j] * dy / dist); sw += w
                }
                nx[i] = if (sw > 0f) sx / sw else lx[i]; ny[i] = if (sw > 0f) sy / sw else ly[i]
            }
            for (i in 0 until k) { lx[i] = nx[i]; ly[i] = ny[i] }
        }
        // longueur moyenne des liaisons ramenée à L2
        var tot = 0f; var cnt = 0
        for (a in at) for (b in adj[a]) if (b > a && idx.containsKey(b)) { val i = idx[a]!!; val j = idx[b]!!; tot += sqrt((lx[i] - lx[j]) * (lx[i] - lx[j]) + (ly[i] - ly[j]) * (ly[i] - ly[j])); cnt++ }
        if (cnt > 0 && tot > 0f) { val f = L2 * cnt / tot; for (i in 0 until k) { lx[i] *= f; ly[i] *= f } }
    }

    fun springRelax(at: IntArray, idx: HashMap<Int, Int>, lx: FloatArray, ly: FloatArray) {
        val bonds = ArrayList<IntArray>()
        for (a in at) for (b in adj[a]) if (b > a && idx.containsKey(b)) bonds.add(intArrayOf(idx[a]!!, idx[b]!!))
        repeat(250) {
            for (bd in bonds) {
                val i = bd[0]; val j = bd[1]
                val dx = lx[j] - lx[i]; val dy = ly[j] - ly[i]
                val d = sqrt(dx * dx + dy * dy) + 1e-6f
                val s = 0.5f * (d - L2) / d * 0.5f
                lx[i] += dx * s; ly[i] += dy * s; lx[j] -= dx * s; ly[j] -= dy * s
            }
            for (i in at.indices) for (j in i + 1 until at.size) {
                val dx = lx[j] - lx[i]; val dy = ly[j] - ly[i]
                val d = sqrt(dx * dx + dy * dy) + 1e-6f
                if (d < 0.9f * L2) { val s = 0.1f * (0.9f * L2 - d) / d; lx[i] -= dx * s; ly[i] -= dy * s; lx[j] += dx * s; ly[j] += dy * s }
            }
        }
    }

    /** Cycles dont une partie seulement est placée (atome ajouté en fermant un cycle, dessin 3D→2D) : complétés ici. */
    fun completeRings(a: Int) {
        for (ri in ringsOf[a]) {
            val r = rings[ri]
            val unp = r.filter { !placed[it] }
            if (unp.isEmpty() || unp.size == r.size) continue
            val k = r.size
            // suites d'atomes non placés entre deux atomes placés, tracées en arc de cercle
            var i = 0
            val centroid = r.filter { placed[it] }.let { l -> Pair(l.map { x[it] }.average().toFloat(), l.map { y[it] }.average().toFloat()) }
            while (i < k) {
                if (!placed[r[i]]) {
                    var j = i
                    while (j < k && !placed[r[j]]) j++
                    val p = r[(i - 1 + k) % k]; val q = r[j % k]
                    val run = j - i
                    val dx = x[q] - x[p]; val dy = y[q] - y[p]
                    val chord = sqrt(dx * dx + dy * dy) + 1e-6f
                    val want = (run + 1) * L2
                    val h = if (want > chord) sqrt(3f * chord * (want - chord) / 8f) else 0f
                    val nx = -dy / chord; val ny = dx / chord
                    val mid = Pair(x[p] + dx / 2, y[p] + dy / 2)
                    // l'arc part du côté où se trouvent les autres atomes du cycle (cycle fermé)
                    val sgn = if ((centroid.first - mid.first) * nx + (centroid.second - mid.second) * ny > 0f) 1f else -1f
                    for (t in 1..run) {
                        val f = t.toFloat() / (run + 1)
                        val bump = h * 4f * f * (1f - f)
                        val id = r[i + t - 1]
                        x[id] = x[p] + dx * f + sgn * nx * bump; y[id] = y[p] + dy * f + sgn * ny * bump; placed[id] = true
                    }
                    i = j
                } else i++
            }
        }
    }

    /** Énergie de recouvrement : somme des (0,85·L − d)² sur les paires d'atomes lourds non liés plus proches que 0,85·L. */
    fun overlapEnergy(): Float {
        var e = 0f
        val lim = 0.85f * L2
        for (i in 0 until n) if (heavy[i] && placed[i]) for (j in i + 1 until n) if (heavy[j] && placed[j]) {
            if (j in adj[i]) continue
            val dx = x[i] - x[j]; val dy = y[i] - y[j]
            val d2 = dx * dx + dy * dy
            if (d2 < lim * lim) { val d = sqrt(d2); e += (lim - d) * (lim - d) }
        }
        return e
    }

    /** Branche (côté de c quand on retire la liaison p–c) si c'est un pont libre, sinon null. */
    fun branchOf(p: Int, c: Int): IntArray? {
        val seen = BooleanArray(n); seen[p] = true; seen[c] = true
        val st = ArrayDeque<Int>(); st.add(c); val out = ArrayList<Int>(); out.add(c)
        while (st.isNotEmpty()) {
            val u = st.removeLast()
            for (v in adj[u]) {
                if (!heavy[v]) continue
                if (v == p) { if (u != c) return null; continue }
                if (!seen[v]) { seen[v] = true; st.add(v); out.add(v) }
            }
        }
        return out.toIntArray()
    }

    /** Retourne ou fait pivoter les branches (acycliques) qui se recouvrent, pour dégager le dessin. */
    fun relieveOverlaps() {
        var e0 = overlapEnergy()
        if (e0 < 1e-3f) return
        val rot = floatArrayOf(PI.toFloat() / 3, -PI.toFloat() / 3, 2 * PI.toFloat() / 3, -2 * PI.toFloat() / 3, PI.toFloat())
        for (pass in 0 until 6) {
            var improved = false
            for (b in m.bonds) {
                if (!heavy[b.a] || !heavy[b.b]) continue
                for (dirn in 0..1) {
                    val p = if (dirn == 0) b.a else b.b; val c = if (dirn == 0) b.b else b.a
                    val br = branchOf(p, c) ?: continue
                    if (br.any { seed[it] } || br.size > n / 2 + 1) continue
                    val sx = FloatArray(br.size) { x[br[it]] }; val sy = FloatArray(br.size) { y[br[it]] }
                    var bestE = e0; var bestT = -1
                    // transformation 0 : retournement autour de la droite p–c ; 1.. : rotations autour de p
                    val ax = x[c] - x[p]; val ay = y[c] - y[p]; val al = sqrt(ax * ax + ay * ay) + 1e-6f
                    val ux = ax / al; val uy = ay / al
                    fun apply(t: Int) {
                        for (k in br.indices) {
                            val dx = sx[k] - x[p]; val dy = sy[k] - y[p]
                            if (t == 0) {
                                val dot = dx * ux + dy * uy
                                x[br[k]] = x[p] + 2 * dot * ux - dx; y[br[k]] = y[p] + 2 * dot * uy - dy
                            } else {
                                val th = rot[t - 1]
                                x[br[k]] = x[p] + dx * cos(th) - dy * sin(th); y[br[k]] = y[p] + dx * sin(th) + dy * cos(th)
                            }
                        }
                    }
                    for (t in 0..rot.size) {
                        apply(t)
                        val e = overlapEnergy()
                        if (e < bestE - 1e-3f) { bestE = e; bestT = t }
                    }
                    if (bestT >= 0) { apply(bestT); e0 = bestE; improved = true }
                    else for (k in br.indices) { x[br[k]] = sx[k]; y[br[k]] = sy[k] }
                    if (e0 < 1e-3f) return
                }
            }
            if (!improved) break
        }
    }

    fun placeHydrogens() {
        for (a in 0 until n) {
            if (!placed[a]) continue
            val hs = adj[a].filter { !placed[it] }
            if (hs.isEmpty()) continue
            val dirs = freeDirections(a, hs.size, hs)
            val hl = L2 * 0.66f
            for ((k, h) in hs.withIndex()) { x[h] = x[a] + hl * cos(dirs[k]); y[h] = y[a] + hl * sin(dirs[k]); placed[h] = true }
        }
    }
}

/** Étiquette d'un atome dans le dessin : null = carbone « sommet » (pas de lettre). `autoH` : les H sont implicites. */
fun atomLabel(m: Mol, i: Int, autoH: Boolean): String? {
    val a = m.atoms[i]
    val nbH = if (autoH) m.bonds.count { (it.a == i && m.atoms[it.b].el == "H") || (it.b == i && m.atoms[it.a].el == "H") } else 0
    val heavyDeg = m.bonds.count { (it.a == i && m.atoms[it.b].el != "H") || (it.b == i && m.atoms[it.a].el != "H") }
    if (a.el == "C") {
        if (heavyDeg == 0 && nbH > 0) return "CH" + (if (nbH > 1) nbH.toString() else "")   // méthane et cie
        return null
    }
    if (a.el == "H") return "H"
    if (nbH == 0) return a.el
    return a.el + "H" + (if (nbH > 1) nbH.toString() else "")
}

/** Indices des atomes visibles dans le dessin (les H sont masqués si `autoH`). */
fun visible2d(m: Mol, autoH: Boolean): List<Int> = m.atoms.indices.filter { !(autoH && m.atoms[it].el == "H") }
