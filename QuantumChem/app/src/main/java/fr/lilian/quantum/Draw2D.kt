package fr.lilian.quantum

import android.graphics.Paint
import androidx.compose.ui.geometry.Offset
import androidx.compose.ui.graphics.Color
import androidx.compose.ui.graphics.StrokeCap
import androidx.compose.ui.graphics.drawscope.DrawScope
import androidx.compose.ui.graphics.drawscope.Stroke
import androidx.compose.ui.graphics.nativeCanvas
import kotlin.math.sqrt

/** Passage des unités du dessin 2D (Å) aux pixels. */
fun scr2(x2: Float, y2: Float, s: Float, w: Int, h: Int, off: Offset) = Offset(x2 * s + w / 2f + off.x, y2 * s + h / 2f + off.y)

/** Dessine la formule développée (squelette) de la molécule : sommets sans lettre pour les C, doubles/triples liaisons, étiquettes OH, NH2… */
fun DrawScope.draw2dView(
    m: Mol, autoH: Boolean, s: Float, w: Int, h: Int, off: Offset,
    picked: List<Int>, dragFrom: Int?, dragPos: Offset, charges: List<Float>
) {
    val vis = visible2d(m, autoH).filter { m.atoms[it].has2d }.toSet()
    val lab = HashMap<Int, String?>()
    for (i in vis) lab[i] = atomLabel(m, i, autoH)
    fun p(i: Int) = scr2(m.atoms[i].x2, m.atoms[i].y2, s, w, h, off)
    val white = Color(0xFFE8EAED)
    val lw = (0.07f * s).coerceIn(2.5f, 9f)
    // voisins visibles
    val nb = HashMap<Int, MutableList<Int>>()
    for (b in m.bonds) if (b.a in vis && b.b in vis) { nb.getOrPut(b.a) { ArrayList() }.add(b.b); nb.getOrPut(b.b) { ArrayList() }.add(b.a) }
    for (b in m.bonds) {
        if (b.a !in vis || b.b !in vis) continue
        var a = p(b.a); var c = p(b.b)
        val dir = c - a; val len = dir.getDistance() + 1e-3f
        val u = Offset(dir.x / len, dir.y / len)
        val nrm = Offset(-u.y, u.x)
        val trimA = if (lab[b.a] != null) 0.34f * s else 0f
        val trimC = if (lab[b.b] != null) 0.34f * s else 0f
        val a2 = a + u * trimA; val c2 = c - u * trimC
        val col = white
        when (b.o) {
            1 -> drawLine(col, a2, c2, lw, StrokeCap.Round)
            2 -> {
                // côté du second trait : vers les voisins (dans un cycle, à l'intérieur) ; sinon deux traits centrés
                var sx = 0f; var sy = 0f
                for (q in listOf(b.a, b.b)) for (r in nb[q] ?: emptyList<Int>()) if (r != b.a && r != b.b) { val pr = p(r); val mid = (a + c) / 2f; sx += pr.x - mid.x; sy += pr.y - mid.y }
                val d = 0.16f * s
                if (sx * nrm.x + sy * nrm.y == 0f) {
                    drawLine(col, a2 + nrm * (d / 2), c2 + nrm * (d / 2), lw, StrokeCap.Round)
                    drawLine(col, a2 - nrm * (d / 2), c2 - nrm * (d / 2), lw, StrokeCap.Round)
                } else {
                    val sg = if (sx * nrm.x + sy * nrm.y > 0f) 1f else -1f
                    drawLine(col, a2, c2, lw, StrokeCap.Round)
                    val sh = 0.14f * s
                    drawLine(col, a2 + nrm * (sg * d) + u * sh * (if (trimA == 0f) 1f else 0f), c2 + nrm * (sg * d) - u * sh * (if (trimC == 0f) 1f else 0f), lw, StrokeCap.Round)
                }
            }
            else -> {
                val d = 0.17f * s
                drawLine(col, a2, c2, lw, StrokeCap.Round)
                drawLine(col, a2 + nrm * d, c2 + nrm * d, lw, StrokeCap.Round)
                drawLine(col, a2 - nrm * d, c2 - nrm * d, lw, StrokeCap.Round)
            }
        }
    }
    val tp = Paint().apply { textSize = (0.42f * s).coerceIn(18f, 64f); textAlign = Paint.Align.CENTER; isFakeBoldText = true; isAntiAlias = true }
    val cp = Paint().apply { textSize = (0.30f * s).coerceIn(16f, 40f); textAlign = Paint.Align.CENTER; isFakeBoldText = true; isAntiAlias = true }
    for (i in vis) {
        val c = p(i)
        val l = lab[i]
        val at = m.atoms[i]
        if (i in picked) drawCircle(Color(0xFF00B0FF), 0.32f * s, c, style = Stroke(5f))
        if (l != null) {
            tp.color = (cpk[at.el] ?: 0xFFFF69B4).toInt().let { if (at.el == "C") android.graphics.Color.WHITE else it }
            drawContext.canvas.nativeCanvas.drawText(l, c.x, c.y + tp.textSize * 0.35f, tp)
        } else if (i == dragFrom) drawCircle(Color(0xFF00B0FF), 0.2f * s, c, style = Stroke(4f))
        if (charges.size == m.atoms.size) {
            cp.color = if (charges[i] < 0) 0xFFFF8A80.toInt() else 0xFF80D8FF.toInt()
            drawContext.canvas.nativeCanvas.drawText(String.format("%+.2f", charges[i]), c.x, c.y - 0.42f * s, cp)
        }
    }
    if (dragFrom != null && dragFrom in vis) drawLine(Color(0xFF00B0FF), p(dragFrom), dragPos, 5f, StrokeCap.Round)
}
