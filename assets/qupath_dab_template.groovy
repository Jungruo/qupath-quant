/*
 * MASH 小鼠肝组织 Col1a1 IHC (DAB) 全片定量 —— QuPath 0.5.x / 0.6.x
 * 本版本不含被膜带（指标 5）计算。
 *
 * 分类规则（与 Create thresholder 里的设置对应）：
 *   Col1         DAB 通道 > DAB_MIN
 *   Vacuole      RGB 平均值 >= WHITE_AVG_MIN（纯白）
 *   Parenchyma   其余
 *
 * 组织边界：粗网格上判玻片、泛洪填洞（被包住的白色区域算组织内部）；
 *           边界那一圈再逐像素剔除接近纯白的像素，所以边界是锐利的。
 *
 * 输出（每张片子一行）：
 *   tissue_um2   组织总面积（含空泡）
 *   pos_um2      Col1a1 阳性面积
 *   clear_um2    空泡/空白面积
 *   paren_um2    肝实质面积
 *   pos_frac     = pos / tissue        ← 主指标
 *   clear_frac   = clear / tissue      ← 次要指标
 *
 * QC 图：
 *   xxx_QC.png          全片分类总览
 *   xxx_A_interior.png  高倍局部对比：左原图 / 右分类，取在组织内部
 *   xxx_B_capsule.png   高倍局部对比：取在组织边缘（用来看组织边界有没有切进组织里）
 *   颜色：红=阳性  蓝=空泡/空白  绿=肝实质  白=片外
 *
 * 用法：
 *   1. 打开一张片子 → 跑（CURRENT_ONLY=true）
 *   2. 看 A/B 两张高倍对比图
 *   3. 改 CURRENT_ONLY=false，跑完全部
 */

import qupath.lib.regions.RegionRequest
import qupath.lib.scripting.QP
import groovy.transform.Field
import java.awt.Color
import java.awt.Font
import java.awt.Graphics2D
import java.awt.image.BufferedImage
import java.awt.image.DataBufferInt
import javax.imageio.ImageIO

// ==================== 参数区 ====================
@Field double WORK_DS   = 2.0      // 主分析降采样：0.221×2 = 0.442 µm/px（与调阈值时一致）
@Field double MASK_DS   = 32.0     // 组织轮廓降采样：约 7 µm/px（边界量化台阶 ≈ 16 像素）
@Field double PREVIEW_DS = 16.0    // 全片 QC 总览图的降采样：约 3.5 µm/px
@Field int    MASK_CLOSE_PX = 0    // 粗网格闭运算半径（像素，1 像素≈14 µm）。0 = 只填洞
@Field int    STRIP_ROWS = 1024    // 每次读取的图像行数。内存吃紧就调小（512）
@Field int    PROBE_STRIPS = 0     // >0 时只跑前 N 条就退出，用来快速测速（不产出数据）

@Field double DAB_MIN       = 0.08 // ← Create thresholder：DAB 通道
@Field double WHITE_AVG_MIN = 245  // ← Create thresholder：平均通道，判"空白"
@Field int    BG_MIN        = 246  // 粗网格判玻片：三通道都 ≥ 此值才算背景
                                   // 比空白阈值严格，这样淡染的包膜下组织不会被当成片外
@Field int    BG_EDGE       = 252  // 边界那一圈逐像素判玻片：只剔除接近纯白的像素

@Field boolean CURRENT_ONLY = true // 先 true 跑单张，验证后改 false

// 高倍局部对比图
@Field boolean QC_CROP  = true
@Field int     QC_PANEL = 700      // 每个面板边长（像素）
@Field double  QC_IMG_DS = 2.0     // 原图面板 0.442 µm/px

// 备用染色向量（通道主序：R/G/B 各一行，列 = H / DAB / Residual）
@Field double[][] M = [
    [ 0.651,  0.269,  0.633] as double[],
    [ 0.701,  0.568, -0.713] as double[],
    [ 0.290,  0.778,  0.302] as double[]
] as double[][]
// ================================================

@Field float[]  OD  = new float[256]
@Field double[] INV = null

// ---------------- 工具函数 ----------------

double[] inv3(double[][] m) {
    double a = m[0][0], b = m[0][1], c = m[0][2]
    double d = m[1][0], e = m[1][1], f = m[1][2]
    double g = m[2][0], h = m[2][1], i = m[2][2]
    double det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    double[] r = new double[9]
    r[0] = (e * i - f * h) / det; r[1] = (c * h - b * i) / det; r[2] = (b * f - c * e) / det
    r[3] = (f * g - d * i) / det; r[4] = (a * i - c * g) / det; r[5] = (c * d - a * f) / det
    r[6] = (d * h - e * g) / det; r[7] = (b * g - a * h) / det; r[8] = (a * e - b * d) / det
    return r
}

int[] toIntArray(BufferedImage img) {
    if (img.getType() == BufferedImage.TYPE_INT_RGB) {
        return ((DataBufferInt) img.getRaster().getDataBuffer()).getData()
    }
    BufferedImage tmp = new BufferedImage(img.getWidth(), img.getHeight(), BufferedImage.TYPE_INT_RGB)
    Graphics2D g2 = tmp.createGraphics()
    g2.drawImage(img, 0, 0, null)
    g2.dispose()
    return ((DataBufferInt) tmp.getRaster().getDataBuffer()).getData()
}

// 从图像四边泛洪，标记"可从外部到达的背景"
@groovy.transform.CompileStatic
void floodFromBorder(byte[] bg, byte[] out, int w, int h) {
    int[] stack = new int[w * h]
    int sp = 0
    for (int x = 0; x < w; x++) {
        int i1 = x
        int i2 = (h - 1) * w + x
        if (bg[i1] == 1 && out[i1] == 0) { out[i1] = 1; stack[sp++] = i1 }
        if (bg[i2] == 1 && out[i2] == 0) { out[i2] = 1; stack[sp++] = i2 }
    }
    for (int y = 0; y < h; y++) {
        int i1 = y * w
        int i2 = y * w + w - 1
        if (bg[i1] == 1 && out[i1] == 0) { out[i1] = 1; stack[sp++] = i1 }
        if (bg[i2] == 1 && out[i2] == 0) { out[i2] = 1; stack[sp++] = i2 }
    }
    while (sp > 0) {
        int idx = stack[--sp]
        int x = idx % w
        int y = (int) (idx / w)
        if (x > 0)        { int n = idx - 1; if (bg[n] == 1 && out[n] == 0) { out[n] = 1; stack[sp++] = n } }
        if (x < w - 1)    { int n = idx + 1; if (bg[n] == 1 && out[n] == 0) { out[n] = 1; stack[sp++] = n } }
        if (y > 0)        { int n = idx - w; if (bg[n] == 1 && out[n] == 0) { out[n] = 1; stack[sp++] = n } }
        if (y < h - 1)    { int n = idx + w; if (bg[n] == 1 && out[n] == 0) { out[n] = 1; stack[sp++] = n } }
    }
}

// 水平方向腐蚀（前缀和判断窗口内是否全为 1）
@groovy.transform.CompileStatic
void erodeH(byte[] src, byte[] dst, int w, int rows, int k) {
    int[] cum = new int[w + 1]
    for (int y = 0; y < rows; y++) {
        int row = y * w
        cum[0] = 0
        for (int x = 0; x < w; x++) cum[x + 1] = cum[x] + (src[row + x] == 0 ? 1 : 0)
        for (int x = 0; x < w; x++) {
            int lo = x - k; if (lo < 0) lo = 0
            int hi = x + k; if (hi > w - 1) hi = w - 1
            dst[row + x] = (byte) ((cum[hi + 1] - cum[lo]) == 0 ? 1 : 0)
        }
    }
}

// 垂直方向腐蚀，只写回 [rStart, rEnd) 这些行
@groovy.transform.CompileStatic
void erodeV(byte[] src, byte[] dst, int w, int rowsTotal, int rStart, int rEnd, int k) {
    int[] cum = new int[rowsTotal + 1]
    for (int x = 0; x < w; x++) {
        cum[0] = 0
        for (int y = 0; y < rowsTotal; y++) cum[y + 1] = cum[y] + (src[y * w + x] == 0 ? 1 : 0)
        for (int y = rStart; y < rEnd; y++) {
            int lo = y - k; if (lo < 0) lo = 0
            int hi = y + k; if (hi > rowsTotal - 1) hi = rowsTotal - 1
            dst[y * w + x] = (byte) ((cum[hi + 1] - cum[lo]) == 0 ? 1 : 0)
        }
    }
}

// 闭运算：先膨胀后腐蚀，桥接组织内部被空泡打断的白色通道（默认半径 0，即不启用）
byte[] closeMask(byte[] m, int w, int h, int r) {
    if (r <= 0) return m
    int n = w * h
    byte[] inv = new byte[n]
    for (int i = 0; i < n; i++) inv[i] = (byte) (m[i] == 1 ? 0 : 1)
    byte[] t1 = new byte[n]
    erodeH(inv, t1, w, h, r)
    byte[] t2 = new byte[n]
    erodeV(t1, t2, w, h, 0, h, r)
    byte[] dil = new byte[n]
    for (int i = 0; i < n; i++) dil[i] = (byte) (t2[i] == 1 ? 0 : 1)
    byte[] t3 = new byte[n]
    erodeH(dil, t3, w, h, r)
    byte[] t4 = new byte[n]
    erodeV(t3, t4, w, h, 0, h, r)
    return t4
}

String safeName(String s) {
    return s.replaceAll('[^A-Za-z0-9._-]', '_')
}

// 粗网格上判玻片：三通道都 ≥ bgMin 才算背景
@groovy.transform.CompileStatic
void buildBgMask(int[] cp, byte[] bg, byte[] solid, int n, int bgMin) {
    for (int i = 0; i < n; i++) {
        int v = cp[i]
        int r = (v >> 16) & 0xff
        int g = (v >> 8) & 0xff
        int b = v & 0xff
        byte isBg = (byte) (r >= bgMin && g >= bgMin && b >= bgMin ? 1 : 0)
        bg[i] = isBg
        solid[i] = (byte) (isBg == 1 ? 0 : 1)
    }
}

@groovy.transform.CompileStatic
void invertMask(byte[] src, byte[] dst, int n) {
    for (int i = 0; i < n; i++) dst[i] = (byte) (src[i] == 1 ? 0 : 1)
}

// 3×3 中值滤波：去掉边界上孤立的碎块和缺口，让边界连续
@groovy.transform.CompileStatic
void medianMask(byte[] src, byte[] dst, int w, int h) {
    for (int y = 0; y < h; y++) {
        for (int x = 0; x < w; x++) {
            int i = y * w + x
            if (x == 0 || y == 0 || x == w - 1 || y == h - 1) { dst[i] = src[i]; continue }
            int c = 0
            if (src[i - w - 1] != 0) c++
            if (src[i - w] != 0) c++
            if (src[i - w + 1] != 0) c++
            if (src[i - 1] != 0) c++
            if (src[i] != 0) c++
            if (src[i + 1] != 0) c++
            if (src[i + w - 1] != 0) c++
            if (src[i + w] != 0) c++
            if (src[i + w + 1] != 0) c++
            dst[i] = (byte) (c >= 5 ? 1 : 0)
        }
    }
}

// 标记边界带：0 = 片外, 1 = 组织内部, 2 = 边界带。返回组织像素数
@groovy.transform.CompileStatic
long markEdge(byte[] src, byte[] dst, int w, int h) {
    long n = 0L
    for (int y = 0; y < h; y++) {
        for (int x = 0; x < w; x++) {
            int i = y * w + x
            if (src[i] == 0) { dst[i] = 0; continue }
            n++
            if (x == 0 || y == 0 || x == w - 1 || y == h - 1) { dst[i] = 1; continue }
            if (src[i - 1] == 0 || src[i + 1] == 0 || src[i - w] == 0 || src[i + w] == 0 ||
                src[i - w - 1] == 0 || src[i - w + 1] == 0 || src[i + w - 1] == 0 || src[i + w + 1] == 0) {
                dst[i] = 2
            } else {
                dst[i] = 1
            }
        }
    }
    return n
}

// 自动读取这张图自带的染色向量；读不到就用备用值
double[] stainInverse(imageData) {
    try {
        def st = imageData.getColorDeconvolutionStains()
        if (st != null) {
            def s1 = st.getStain(1)
            def s2 = st.getStain(2)
            def s3 = st.getStain(3)
            double[][] m = [
                [s1.getRed(), s2.getRed(), s3.getRed()] as double[],
                [s1.getGreen(), s2.getGreen(), s3.getGreen()] as double[],
                [s1.getBlue(), s2.getBlue(), s3.getBlue()] as double[]
            ] as double[][]
            println String.format("  染色向量：H=(%.3f,%.3f,%.3f)  DAB=(%.3f,%.3f,%.3f)",
                    m[0][0], m[1][0], m[2][0], m[0][1], m[1][1], m[2][1])
            return inv3(m)
        }
    } catch (Throwable t) {
        println "  读取染色向量失败，改用内置默认值：${t}"
    }
    return inv3(M)
}

// 判断粗网格上某点周围 (2r+1)² 是否全是组织
boolean solidAt(byte[] m, int w, int h, int x, int y, int r) {
    if (x - r < 0 || y - r < 0 || x + r >= w || y + r >= h) return false
    for (int j = y - r; j <= y + r; j++) {
        for (int i = x - r; i <= x + r; i++) {
            if (m[j * w + i] == 0) return false
        }
    }
    return true
}

// ---------------- 逐像素分类（编译成接近 Java 的字节码） ----------------

// 统计四类面积，同时按 step 抽稀写出全片 QC 总览图
@groovy.transform.CompileStatic
long[] classifyStrip(int[] p, int ww, int hhh, int x0Full, int y0Full, byte[] cmask, int cw, int ch,
                     double workDs, double maskDs, double whiteSum, int bgEdge,
                     double dabMin, float[] od, double[] inv,
                     int[] prev, int pw, int ph, int step) {
    long nTis = 0L, nPos = 0L, nClear = 0L, nParen = 0L
    for (int yy = 0; yy < hhh; yy++) {
        int gy = y0Full + (int) Math.round(yy * workDs)
        int cy = (int) (gy / maskDs)
        if (cy > ch - 1) cy = ch - 1
        int rowC = cy * cw
        int rowP = yy * ww
        boolean prevRow = (gy % step) == 0
        int qy = (int) (gy / step)
        for (int xx = 0; xx < ww; xx++) {
            int gx = x0Full + (int) Math.round(xx * workDs)
            int cx = (int) (gx / maskDs)
            if (cx > cw - 1) cx = cw - 1
            int v = p[rowP + xx]
            int r = (v >> 16) & 0xff
            int g = (v >> 8) & 0xff
            int b = v & 0xff
            int cm = cmask[rowC + cx]
            boolean inTissue
            if (cm == 0) inTissue = false
            else if (cm == 2) inTissue = !(r >= bgEdge && g >= bgEdge && b >= bgEdge)
            else inTissue = true

            int code
            if (!inTissue) {
                code = 0
            } else if (r + g + b >= whiteSum) {
                code = 2
            } else {
                double cD = inv[3] * od[r] + inv[4] * od[g] + inv[5] * od[b]
                code = cD > dabMin ? 1 : 3
            }

            if (code != 0) {
                nTis++
                if (code == 1) nPos++
                else if (code == 2) nClear++
                else nParen++
            }

            if (prevRow && (xx % step) == 0) {
                int qx = (int) (xx / step)
                if (qy < ph && qx < pw) {
                    int col
                    if (code == 0) col = 0xFFFFFF
                    else if (code == 1) col = 0xB03030
                    else if (code == 2) col = 0x3D7EDB
                    else col = 0x9ACD7A
                    prev[qy * pw + qx] = col
                }
            }
        }
    }
    long[] res = new long[4]
    res[0] = nTis
    res[1] = nPos
    res[2] = nClear
    res[3] = nParen
    return res
}

// 同上，但把每个像素的类别写进 cls（0=片外 1=阳性 2=空白 3=实质）
@groovy.transform.CompileStatic
long[] classifyInto(int[] p, int ww, int hhh, int x0Full, int y0Full, byte[] cmask, int cw, int ch,
                    double workDs, double maskDs, double whiteSum, int bgEdge,
                    double dabMin, float[] od, double[] inv, byte[] cls) {
    long nTis = 0L, nPos = 0L, nClear = 0L
    for (int yy = 0; yy < hhh; yy++) {
        int gy = y0Full + (int) Math.round(yy * workDs)
        int cy = (int) (gy / maskDs)
        if (cy > ch - 1) cy = ch - 1
        int rowC = cy * cw
        int rowP = yy * ww
        for (int xx = 0; xx < ww; xx++) {
            int gx = x0Full + (int) Math.round(xx * workDs)
            int cx = (int) (gx / maskDs)
            if (cx > cw - 1) cx = cw - 1
            int v = p[rowP + xx]
            int r = (v >> 16) & 0xff
            int g = (v >> 8) & 0xff
            int b = v & 0xff
            int cm = cmask[rowC + cx]
            boolean inTissue
            if (cm == 0) inTissue = false
            else if (cm == 2) inTissue = !(r >= bgEdge && g >= bgEdge && b >= bgEdge)
            else inTissue = true
            if (!inTissue) { cls[rowP + xx] = 0; continue }
            nTis++
            if (r + g + b >= whiteSum) { cls[rowP + xx] = 2; nClear++; continue }
            double cD = inv[3] * od[r] + inv[4] * od[g] + inv[5] * od[b]
            if (cD > dabMin) { cls[rowP + xx] = 1; nPos++ } else { cls[rowP + xx] = 3 }
        }
    }
    long[] res = new long[3]
    res[0] = nTis
    res[1] = nPos
    res[2] = nClear
    return res
}

// ---------------- 高倍局部对比图 ----------------

void renderCrop(server, File outDir, String name, int cxFull, int cyFull, String label, byte[] cmask, int cw, int ch) {
    int half = (int) Math.round(QC_PANEL * QC_IMG_DS / 2.0)
    int sizeFull = half * 2
    int x0 = cxFull - half
    int y0 = cyFull - half
    if (x0 < 0) x0 = 0
    if (y0 < 0) y0 = 0
    if (x0 + sizeFull > server.getWidth()) x0 = server.getWidth() - sizeFull
    if (y0 + sizeFull > server.getHeight()) y0 = server.getHeight() - sizeFull
    if (x0 < 0 || y0 < 0) return

    BufferedImage orig = server.readRegion(RegionRequest.createInstance(server.getPath(), QC_IMG_DS, x0, y0, sizeFull, sizeFull))
    BufferedImage grid = server.readRegion(RegionRequest.createInstance(server.getPath(), WORK_DS, x0, y0, sizeFull, sizeFull))
    int ow = orig.getWidth()
    int oh = orig.getHeight()
    int gw = grid.getWidth()
    int gh = grid.getHeight()
    int[] gp = toIntArray(grid)

    byte[] cls = new byte[gw * gh]
    classifyInto(gp, gw, gh, x0, y0, cmask, cw, ch,
            WORK_DS, MASK_DS, 3.0 * WHITE_AVG_MIN, BG_EDGE, DAB_MIN, OD, INV, cls)

    int[] ov = new int[ow * oh]
    int sc = (int) Math.round(WORK_DS / QC_IMG_DS)
    if (sc < 1) sc = 1
    for (int Y = 0; Y < oh; Y++) {
        int yy = (int) (Y / sc); if (yy > gh - 1) yy = gh - 1
        for (int X = 0; X < ow; X++) {
            int xx = (int) (X / sc); if (xx > gw - 1) xx = gw - 1
            int cc = cls[yy * gw + xx]
            int col
            if (cc == 0) col = 0xFFFFFF
            else if (cc == 1) col = 0xB03030
            else if (cc == 2) col = 0x3D7EDB
            else col = 0x9ACD7A
            ov[Y * ow + X] = col
        }
    }
    BufferedImage ovImg = new BufferedImage(ow, oh, BufferedImage.TYPE_INT_RGB)
    ovImg.setRGB(0, 0, ow, oh, ov, 0, ow)

    BufferedImage out = new BufferedImage(ow * 2 + 4, oh + 26, BufferedImage.TYPE_INT_RGB)
    Graphics2D gg = out.createGraphics()
    gg.setColor(new Color(255, 255, 255))
    gg.fillRect(0, 0, out.getWidth(), out.getHeight())
    gg.drawImage(orig, 0, 26, null)
    gg.drawImage(ovImg, ow + 4, 26, null)
    gg.setColor(new Color(40, 40, 40))
    gg.setFont(new Font("SansSerif", Font.PLAIN, 13))
    gg.drawString("left = original    right = classified    " + label + "    " + name, 6, 18)
    gg.dispose()
    ImageIO.write(out, "png", new File(outDir, safeName(name) + "_" + label + ".png"))

    double px = server.getPixelCalibration().getAveragedPixelSizeMicrons()
    long nIn = 0
    for (int i = 0; i < gw * gh; i++) if (cls[i] != 0) nIn++
    println String.format("  QC %s：中心 (%.0f, %.0f) µm，组织占画面 %.0f%%",
            label, cxFull * px, cyFull * px, 100.0 * nIn / (gw * gh))
}

// ---------------- 单张片子处理 ----------------

String processOne(imageData, File outDir) {
    def server = imageData.getServer()
    def cal = server.getPixelCalibration()
    double px = cal.getAveragedPixelSizeMicrons()
    int W = server.getWidth()
    int H = server.getHeight()
    String name = server.getMetadata().getName()
    println "==== ${name}  ${W} x ${H}  ${px} µm/px ===="
    if (Double.isNaN(px) || px <= 0) {
        println "  跳过：没有像素尺寸信息"
        return "${name},NO_PIXEL_SIZE,,,,,,"
    }
    INV = stainInverse(imageData)
    long tPhase = System.currentTimeMillis()
    long tRead = 0L

    // ---------- 1. 组织轮廓 ----------
    BufferedImage cimg = server.readRegion(RegionRequest.createInstance(server.getPath(), MASK_DS, 0, 0, W, H))
    int cw = cimg.getWidth()
    int ch = cimg.getHeight()
    int[] cp = toIntArray(cimg)
    int cn = cw * ch
    double whiteSum = 3.0 * WHITE_AVG_MIN
    byte[] bg = new byte[cn]
    byte[] solid = new byte[cn]
    buildBgMask(cp, bg, solid, cn, BG_MIN)
    byte[] closed = closeMask(solid, cw, ch, MASK_CLOSE_PX)

    byte[] notClosed = new byte[cn]
    invertMask(closed, notClosed, cn)
    byte[] outside = new byte[cn]
    floodFromBorder(notClosed, outside, cw, ch)

    // 填洞：outside==0 的像素都算组织（含被包住的空泡）
    byte[] filled = new byte[cn]
    for (int i = 0; i < cn; i++) filled[i] = (byte) (outside[i] == 0 ? 1 : 0)
    // 3×3 中值滤波：清掉边界上孤立的碎块和缺口
    byte[] smooth = new byte[cn]
    medianMask(filled, smooth, cw, ch)
    // cmask: 0 = 片外, 1 = 组织内部, 2 = 边界带（逐像素判定）
    byte[] cmask = new byte[cn]
    long nTisC = markEdge(smooth, cmask, cw, ch)
    println String.format("  组织轮廓：粗网格占 %.1f%%", 100.0 * nTisC / cn)
    long tMask = System.currentTimeMillis() - tPhase; tPhase = System.currentTimeMillis()

    // ---------- 2. 主分析 ----------
    double pxW = px * WORK_DS
    double um2W = pxW * pxW
    int stripRows = STRIP_ROWS
    int step = (int) Math.round(PREVIEW_DS / WORK_DS)
    if (step < 1) step = 1
    int pw = (int) Math.ceil(W / PREVIEW_DS)
    int ph = (int) Math.ceil(H / PREVIEW_DS)
    int[] prev = new int[pw * ph]
    for (int i = 0; i < pw * ph; i++) prev[i] = 0xFFFFFF

    long nTis = 0, nPos = 0, nClear = 0, nParen = 0
    long tLoop = System.currentTimeMillis()
    int stripIdx = 0

    for (int y0 = 0; y0 < H; y0 += stripRows) {
        int hh = Math.min(stripRows, H - y0)
        long tr = System.currentTimeMillis()
        BufferedImage bi = server.readRegion(RegionRequest.createInstance(server.getPath(), WORK_DS, 0, y0, W, hh))
        tRead += System.currentTimeMillis() - tr
        int ww = bi.getWidth()
        int hhh = bi.getHeight()
        int[] p = toIntArray(bi)
        long[] cnt = classifyStrip(p, ww, hhh, 0, y0, cmask, cw, ch,
                WORK_DS, MASK_DS, whiteSum, BG_EDGE, DAB_MIN, OD, INV, prev, pw, ph, step)
        nTis += cnt[0]
        nPos += cnt[1]
        nClear += cnt[2]
        nParen += cnt[3]
        stripIdx++
        long el = System.currentTimeMillis() - tLoop
        double per = el / (double) stripIdx
        int remain = (int) Math.ceil((H - y0 - hh) / (double) stripRows)
        println String.format("  主分析 y=%d 完成  (%.1f s/条，剩 %d 条，预计 %.0f 分钟)",
                y0, per / 1000.0, remain, per * remain / 60000.0)
        if (PROBE_STRIPS > 0 && stripIdx >= PROBE_STRIPS) {
            double estMin = per * Math.ceil(H / (double) stripRows) / 60000.0
            println String.format("  >>> 探测模式：单条 %.1f s，全片主分析预计 %.0f 分钟", per / 1000.0, estMin)
            return name + ",PROBE,,,,,,"
        }
    }

    if (nTis > 0) {
        println String.format("  阳性 %.3f%%   肝实质 %.3f%%   空白 %.3f%%",
                100 * nPos / nTis, 100 * nParen / nTis, 100 * nClear / nTis)
        if (nClear / (double) nTis > 0.60) println "  !! 空白占比 >60%，检查 WHITE_AVG_MIN"
        if (nClear / (double) nTis < 0.01) println "  !! 空白占比 <1%，检查 WHITE_AVG_MIN"
    }
    long tMain = System.currentTimeMillis() - tPhase; tPhase = System.currentTimeMillis()

    // ---------- 3. 全片 QC 总览 ----------
    BufferedImage qc = new BufferedImage(pw, ph, BufferedImage.TYPE_INT_RGB)
    qc.setRGB(0, 0, pw, ph, prev, 0, pw)
    ImageIO.write(qc, "png", new File(outDir, safeName(name) + "_QC.png"))
    long tPrev = System.currentTimeMillis() - tPhase; tPhase = System.currentTimeMillis()

    // ---------- 4. 高倍局部对比图 ----------
    if (QC_CROP) {
        int cxA = -1, cyA = -1
        if (CURRENT_ONLY) {
            try {
                def sel = getSelectedObjects()
                if (sel != null && !sel.isEmpty()) {
                    def r0 = sel[0].getROI()
                    if (r0 != null && r0.isPoint()) {
                        cxA = (int) r0.getCentroidX()
                        cyA = (int) r0.getCentroidY()
                        println "  用你选中的点作为 A 图中心"
                    }
                }
            } catch (Throwable ignore) { }
        }
        int ms = (int) MASK_DS
        int msh = (int) (MASK_DS / 2.0)
        if (cxA < 0) {
            double sx = 0, sy = 0
            long cnt = 0
            for (int y = 0; y < ch; y++) {
                for (int x = 0; x < cw; x++) {
                    if (cmask[y * cw + x] != 0) { sx += x; sy += y; cnt++ }
                }
            }
            if (cnt > 0) {
                int gx0 = (int) Math.round(sx / cnt)
                int gy0 = (int) Math.round(sy / cnt)
                int ax = -1, ay = -1
                for (int rr = 0; rr <= 60 && ax < 0; rr++) {
                    for (int dy = -rr; dy <= rr && ax < 0; dy++) {
                        for (int dx = -rr; dx <= rr && ax < 0; dx++) {
                            int x = gx0 + dx, y = gy0 + dy
                            if (x < 3 || y < 3 || x >= cw - 3 || y >= ch - 3) continue
                            if (cmask[y * cw + x] == 1 && solidAt(cmask, cw, ch, x, y, 3)) { ax = x; ay = y }
                        }
                    }
                }
                if (ax >= 0) { cxA = ax * ms + msh; cyA = ay * ms + msh }
            }
        }
        if (cxA >= 0) {
            renderCrop(server, outDir, name, cxA, cyA, "A_interior", cmask, cw, ch)
        } else {
            println "  !! 找不到合适的组织内部位置，跳过 A 图"
        }

        int topY = -1, topX = -1
        for (int y = 3; y < ch - 3; y++) {
            List xs = []
            for (int x = 3; x < cw - 3; x++) {
                if (cmask[y * cw + x] == 1 && solidAt(cmask, cw, ch, x, y, 3)) xs << x
            }
            if (xs.size() >= 10) { topY = y; topX = (int) xs[(int) (xs.size() / 2)]; break }
        }
        if (topY >= 0) {
            renderCrop(server, outDir, name, topX * ms + msh, topY * ms + (int) (70.0 / px), "B_capsule", cmask, cw, ch)
        } else {
            println "  !! 找不到组织上边界，跳过 B 图"
        }
    }

    // ---------- 5. 输出 ----------
    long tCrop = System.currentTimeMillis() - tPhase
    double aTissue = nTis * um2W
    double aPos = nPos * um2W
    double aClear = nClear * um2W
    double aParen = nParen * um2W

    String f = String.format("%s,%.1f,%.1f,%.1f,%.1f,%.6f,%.6f,%.4f",
            name, aTissue, aPos, aClear, aParen,
            aTissue > 0 ? aPos / aTissue : 0,
            aTissue > 0 ? aClear / aTissue : 0,
            px)
    println "  结果：${f}"

    // 计时信息只用于诊断，任何异常都不允许影响上面的结果
    try {
        long s1 = (long) (tMask / 1000.0)
        long s2 = (long) (tMain / 1000.0)
        long s3 = (long) (tPrev / 1000.0)
        long s4 = (long) (tCrop / 1000.0)
        long s5 = (long) (tRead / 1000.0)
        long heapMb = (long) (Runtime.getRuntime().maxMemory() / 1048576.0)
        println String.format("  耗时：轮廓 %d s | 主分析 %d s | 总览图 %d s | 局部图 %d s | 读图合计 %d s | 内存上限 %d MB",
                s1, s2, s3, s4, s5, heapMb)
    } catch (Throwable ignore) {
        println "  （计时信息打印失败，不影响结果）"
    }

    return f
}

// ---------------- 主流程 ----------------

for (int i = 0; i < 256; i++) OD[i] = (float) (-Math.log10((i + 1) / 256.0))
INV = inv3(M)

def project = getProject()
def baseDir = (project != null && project.getPath() != null)
        ? project.getPath().getParent().toFile()
        : new File(System.getProperty("user.home"))
def outDir = new File(baseDir, "col1a1_quant")
outDir.mkdirs()
println "输出目录：${outDir}"

List lines = []
lines << "image,tissue_um2,pos_um2,clear_um2,paren_um2,pos_frac,clear_frac,px_um"

List items = []
if (CURRENT_ONLY) {
    def cur = getCurrentImageData()
    if (cur == null) {
        println "!! 当前没有打开任何图像。请先双击左侧列表里的片子，再运行脚本。"
        return
    }
    items << cur
} else {
    getProject().getImageList().each { e -> items << e.readImageData() }
}

items.each { id ->
    String nm = "unknown"
    try {
        nm = id.getServer().getMetadata().getName()
        lines << processOne(id, outDir)
    } catch (Throwable t) {
        println "======== 处理 ${nm} 出错 ========"
        t.printStackTrace()
        String msg = (t.toString() ?: "unknown").replaceAll('[,\\r\\n]', ' ')
        lines << "${nm},ERROR: ${msg},,,,,,"
    } finally {
        if (!CURRENT_ONLY) {
            try { id.getServer().close() } catch (Throwable ignore) { }
        }
    }
}

def csv = new File(outDir, "col1a1_mash_results.csv")
csv.setText("\uFEFF" + lines.join("\n") + "\n", "UTF-8")
println "完成，CSV：${csv}"
