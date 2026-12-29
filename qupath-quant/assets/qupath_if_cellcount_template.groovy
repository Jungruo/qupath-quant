/*
 * DAPI 细胞计数 v2：全组织 + 去边缘带，两套精确计数
 * QuPath 0.5.x / 0.6.x
 *
 * 与 v1 (qupath_if_cellcount.groovy) 的区别：
 *   v1 只数整个组织，去边缘带的核数靠面积比例折算
 *   v2 同时对「全组织」和「去掉最外 EDGE_BAND_UM 的内部区域」各数一遍，
 *      给出去边缘带的精确核数，不再依赖折算假设
 *
 * 输出目录：if_cellcount_inner（不影响 v1 的 if_cellcount）
 * 输出文件：cell_count_inner.csv
 *
 * 方法：组织掩膜 → 只算组织内 → DAPI 平滑 → 3x3 局部极大值 → (2R+1)² 非极大抑制
 */

import qupath.lib.regions.RegionRequest
import groovy.transform.Field
import java.awt.Color
import java.awt.Font
import java.awt.Graphics2D
import java.awt.image.BufferedImage
import java.awt.image.DataBufferInt
import javax.imageio.ImageIO

// ==================== 参数区 ====================
@Field double WORK_DS   = 4.0      // 1.10 um/px（与定量脚本一致）
@Field int    STRIP_ROWS = 512
@Field int    THR_DAPI  = 30       // 核阈值（0-255）

@Field int    BOX_R     = 2        // 平滑半径：5x5 均值 ≈ sigma 1.4 px ≈ 1.6 um
@Field int    NMS_R     = 4        // 非极大抑制半径：4 px ≈ 4.4 um（核中心最小间距）

// 组织掩膜（与定量脚本一致）
@Field double MASK_UM      = 8.0
@Field int    MASK_THR     = 10
@Field double CLOSE_UM     = 24.0
@Field double DILATE_UM    = 40.0
@Field double MIN_TISSUE_MM2 = 0.05
@Field int    FILL_TOL     = 4
@Field int    FILL_VAL     = 128
@Field double EDGE_BAND_UM = 100.0  // 边缘带宽度：内部区域 = 组织掩膜向内收缩这么多

@Field boolean CURRENT_ONLY = true
@Field String  RUN_TAG      = "inner"
@Field boolean QC_CROP      = true
@Field int     QC_PANEL     = 700
@Field double  QC_IMG_DS    = 1.0
@Field int     CROP_STRETCH = 80
// ================================================

String safeName(String s) { return s.replaceAll('[^A-Za-z0-9._-]', '_') }

String groupOf(String name) {
    String u = name.toUpperCase().replaceAll('[^A-Z0-9]', '')
    if (u.contains("2C5") && u.contains("FGF21")) return "2C5+FGF21"
    if (u.contains("FC") && u.contains("FGF21"))  return "FC+FGF21"
    if (u.contains("DPBS")) return "DPBS"
    if (u.contains("2C5"))  return "2C5"
    if (u.contains("FC"))   return "FC"
    return "OTHER"
}

int[] toIntArray(BufferedImage im) {
    if (im.getType() == BufferedImage.TYPE_INT_RGB) {
        return ((DataBufferInt) im.getRaster().getDataBuffer()).getData()
    }
    int w = im.getWidth()
    int h = im.getHeight()
    int[] o = new int[w * h]
    im.getRGB(0, 0, w, h, o, 0, w)
    return o
}

@groovy.transform.CompileStatic
void extractCh(int[] p, float[] dst, int shift, int n) {
    for (int i = 0; i < n; i++) dst[i] = (float) ((p[i] >> shift) & 0xff)
}

// 滑动求和均值，O(1)/像素
@groovy.transform.CompileStatic
void boxBlur(float[] src, float[] dst, float[] tmp, int w, int h, int r) {
    int win = 2 * r + 1
    float inv = (float) (1.0d / (double) win)
    for (int y = 0; y < h; y++) {
        int row = y * w
        float s = 0f
        for (int t = -r; t <= r; t++) {
            int xx = t < 0 ? 0 : (t > w - 1 ? w - 1 : t)
            s += src[row + xx]
        }
        for (int x = 0; x < w; x++) {
            tmp[row + x] = s * inv
            int xa = x - r
            int xb = x + r + 1
            if (xa < 0) xa = 0
            if (xb > w - 1) xb = w - 1
            s += src[row + xb] - src[row + xa]
        }
    }
    for (int x = 0; x < w; x++) {
        float s = 0f
        for (int t = -r; t <= r; t++) {
            int yy = t < 0 ? 0 : (t > h - 1 ? h - 1 : t)
            s += tmp[yy * w + x]
        }
        for (int y = 0; y < h; y++) {
            dst[y * w + x] = s * inv
            int ya = y - r
            int yb = y + r + 1
            if (ya < 0) ya = 0
            if (yb > h - 1) yb = h - 1
            s += tmp[yb * w + x] - tmp[ya * w + x]
        }
    }
}

// ---------------- 二值形态学 ----------------

@groovy.transform.CompileStatic
void erodeH(byte[] src, byte[] dst, int w, int h, int r) {
    for (int y = 0; y < h; y++) {
        int row = y * w
        int cnt = 0
        for (int t = -r; t <= r; t++) {
            int xx = t < 0 ? 0 : (t > w - 1 ? w - 1 : t)
            if (src[row + xx] == 0) cnt++
        }
        for (int x = 0; x < w; x++) {
            dst[row + x] = (byte) (cnt == 0 ? 1 : 0)
            int xa = x - r
            int xb = x + r + 1
            if (xa < 0) xa = 0
            if (xb > w - 1) xb = w - 1
            if (src[row + xb] == 0) cnt++
            if (src[row + xa] == 0) cnt--
        }
    }
}

@groovy.transform.CompileStatic
void erodeV(byte[] src, byte[] dst, int w, int h, int r) {
    for (int x = 0; x < w; x++) {
        int cnt = 0
        for (int t = -r; t <= r; t++) {
            int yy = t < 0 ? 0 : (t > h - 1 ? h - 1 : t)
            if (src[yy * w + x] == 0) cnt++
        }
        for (int y = 0; y < h; y++) {
            dst[y * w + x] = (byte) (cnt == 0 ? 1 : 0)
            int ya = y - r
            int yb = y + r + 1
            if (ya < 0) ya = 0
            if (yb > h - 1) yb = h - 1
            if (src[yb * w + x] == 0) cnt++
            if (src[ya * w + x] == 0) cnt--
        }
    }
}

@groovy.transform.CompileStatic
void invert(byte[] src, byte[] dst, int n) {
    for (int i = 0; i < n; i++) dst[i] = (byte) (src[i] == 0 ? 1 : 0)
}

byte[] dilate(byte[] m, int w, int h, int r) {
    if (r <= 0) return m
    int n = w * h
    byte[] inv = new byte[n]
    invert(m, inv, n)
    byte[] t1 = new byte[n]
    byte[] t2 = new byte[n]
    erodeH(inv, t1, w, h, r)
    erodeV(t1, t2, w, h, r)
    byte[] out = new byte[n]
    invert(t2, out, n)
    return out
}

byte[] closeMask(byte[] m, int w, int h, int r) {
    if (r <= 0) return m
    byte[] d = dilate(m, w, h, r)
    int n = w * h
    byte[] inv = new byte[n]
    invert(d, inv, n)
    byte[] t1 = new byte[n]
    byte[] t2 = new byte[n]
    erodeH(inv, t1, w, h, r)
    erodeV(t1, t2, w, h, r)
    byte[] out = new byte[n]
    invert(t2, out, n)
    return out
}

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
        if (x > 0)     { int nb = idx - 1; if (bg[nb] == 1 && out[nb] == 0) { out[nb] = 1; stack[sp++] = nb } }
        if (x < w - 1) { int nb = idx + 1; if (bg[nb] == 1 && out[nb] == 0) { out[nb] = 1; stack[sp++] = nb } }
        if (y > 0)     { int nb = idx - w; if (bg[nb] == 1 && out[nb] == 0) { out[nb] = 1; stack[sp++] = nb } }
        if (y < h - 1) { int nb = idx + w; if (bg[nb] == 1 && out[nb] == 0) { out[nb] = 1; stack[sp++] = nb } }
    }
}

byte[] removeSmall(byte[] m, int w, int h, long minPx) {
    int n = w * h
    int[] lab = new int[n]
    int[] stack = new int[n]
    int[] sizes = new int[1024]
    int nLab = 0
    for (int i = 0; i < n; i++) {
        if (m[i] == 0 || lab[i] != 0) continue
        nLab++
        if (nLab >= sizes.length) {
            int[] t = new int[sizes.length * 2]
            System.arraycopy(sizes, 0, t, 0, sizes.length)
            sizes = t
        }
        int sp = 0
        stack[sp++] = i
        lab[i] = nLab
        int cnt = 0
        while (sp > 0) {
            int idx = stack[--sp]
            cnt++
            int x = idx % w
            int y = (int) (idx / w)
            if (x > 0     && m[idx - 1] != 0 && lab[idx - 1] == 0) { lab[idx - 1] = nLab; stack[sp++] = idx - 1 }
            if (x < w - 1 && m[idx + 1] != 0 && lab[idx + 1] == 0) { lab[idx + 1] = nLab; stack[sp++] = idx + 1 }
            if (y > 0     && m[idx - w] != 0 && lab[idx - w] == 0) { lab[idx - w] = nLab; stack[sp++] = idx - w }
            if (y < h - 1 && m[idx + w] != 0 && lab[idx + w] == 0) { lab[idx + w] = nLab; stack[sp++] = idx + w }
        }
        sizes[nLab] = cnt
    }
    byte[] out = new byte[n]
    for (int i = 0; i < n; i++) {
        int L = lab[i]
        if (L != 0 && sizes[L] >= minPx) out[i] = 1
    }
    return out
}

// ---------------- 组织掩膜 ----------------

Map buildTissueMask(server, int W, int H, double px) {
    double maskDs = MASK_UM / px
    BufferedImage mi = server.readRegion(RegionRequest.createInstance(server.getPath(), maskDs, 0, 0, W, H))
    int mw = mi.getWidth()
    int mh = mi.getHeight()
    int[] mp = toIntArray(mi)
    int mn = mw * mh

    float[] dapi = new float[mn]
    extractCh(mp, dapi, 0, mn)

    byte[] fillC = new byte[mn]
    long nFillC = 0
    for (int i = 0; i < mn; i++) {
        int v = mp[i]
        int cB = v & 0xff
        int cG = (v >> 8) & 0xff
        int cR = (v >> 16) & 0xff
        if (Math.abs(cB - FILL_VAL) <= FILL_TOL && Math.abs(cG - FILL_VAL) <= FILL_TOL && Math.abs(cR - FILL_VAL) <= FILL_TOL) {
            fillC[i] = 1
            nFillC++
        }
    }
    byte[] fillD = dilate(fillC, mw, mh, 2)

    byte[] raw = new byte[mn]
    for (int i = 0; i < mn; i++) {
        if (fillD[i] == 0 && dapi[i] > MASK_THR) raw[i] = 1
    }

    byte[] closed = closeMask(raw, mw, mh, (int) Math.round(CLOSE_UM / MASK_UM))

    byte[] notM = new byte[mn]
    invert(closed, notM, mn)
    for (int i = 0; i < mn; i++) if (fillD[i] != 0) notM[i] = 1
    byte[] outside = new byte[mn]
    floodFromBorder(notM, outside, mw, mh)
    byte[] filled = new byte[mn]
    for (int i = 0; i < mn; i++) filled[i] = (byte) (outside[i] == 0 ? 1 : 0)

    double pxMask = maskDs * px
    long minPx = (long) Math.max(1.0, MIN_TISSUE_MM2 * 1e6 / (pxMask * pxMask))
    byte[] kept = removeSmall(filled, mw, mh, minPx)
    byte[] mask = dilate(kept, mw, mh, (int) Math.round(DILATE_UM / MASK_UM))

    long nTis = 0
    for (int i = 0; i < mn; i++) {
        if (fillD[i] != 0) mask[i] = 0
        if (mask[i] != 0) nTis++
    }

    // 内部掩膜 = 组织掩膜向内收缩 EDGE_BAND_UM（直接在掩膜上腐蚀）
    int rBand = (int) Math.round(EDGE_BAND_UM / MASK_UM)
    byte[] innerMask
    long nInner = 0
    if (rBand > 0) {
        byte[] t1 = new byte[mn]
        innerMask = new byte[mn]
        erodeH(mask, t1, mw, mh, rBand)
        erodeV(t1, innerMask, mw, mh, rBand)
        for (int i = 0; i < mn; i++) if (innerMask[i] != 0) nInner++
    } else {
        innerMask = mask
        nInner = nTis
    }

    double mm2 = nTis * pxMask * pxMask / 1e6
    double mm2In = nInner * pxMask * pxMask / 1e6
    println String.format("  组织 %.2f mm2 | 去最外 %.0f um 后 %.2f mm2（%.1f%%）",
            mm2, EDGE_BAND_UM, mm2In, nTis > 0 ? 100.0 * nInner / nTis : 0)

    Map o = [:]
    o.mask = mask
    o.innerMask = innerMask
    o.mw = mw
    o.mh = mh
    o.maskDs = maskDs
    o.tissueMm2 = mm2
    o.tissueInMm2 = mm2In
    return o
}

// ---------------- 计数 ----------------

@groovy.transform.CompileStatic
long[] countStrip(float[] sD, byte[] mask, byte[] innerMask, int mw, int mh, double maskDs,
                  int w, int hStart, int hEnd, long gy0, double workDs,
                  int thr, int nmsR) {
    long nNuc = 0L, nDapi = 0L, nTis = 0L
    long nNucIn = 0L, nDapiIn = 0L, nTisIn = 0L
    for (int y = hStart; y < hEnd; y++) {
        long gyFull = gy0 + (long) Math.round((y - hStart) * workDs)
        int my = (int) (gyFull / maskDs)
        if (my > mh - 1) my = mh - 1
        int mRow = my * mw
        for (int x = 0; x < w; x++) {
            int mx = (int) (((long) Math.round(x * workDs)) / maskDs)
            if (mx > mw - 1) mx = mw - 1
            if (mask[mRow + mx] == 0) continue
            nTis++
            boolean isInner = innerMask[mRow + mx] != 0
            if (isInner) nTisIn++
            int i = y * w + x
            float v = sD[i]
            if (v <= thr) continue
            nDapi++
            if (isInner) nDapiIn++
            if (x < nmsR || x > w - 1 - nmsR) continue
            boolean isMax = true
            for (int dy = -1; dy <= 1 && isMax; dy++) {
                int row2 = (y + dy) * w
                for (int dx = -1; dx <= 1; dx++) {
                    if (dx == 0 && dy == 0) continue
                    if (sD[row2 + x + dx] >= v) { isMax = false; break }
                }
            }
            if (!isMax) continue
            boolean ok = true
            for (int dy = -nmsR; dy <= nmsR && ok; dy++) {
                int row2 = (y + dy) * w
                for (int dx = -nmsR; dx <= nmsR; dx++) {
                    if (dx == 0 && dy == 0) continue
                    if (sD[row2 + x + dx] > v) { ok = false; break }
                }
            }
            if (ok) {
                nNuc++
                if (isInner) nNucIn++
            }
        }
    }
    long[] o = new long[6]
    o[0] = nNuc; o[1] = nDapi; o[2] = nTis
    o[3] = nNucIn; o[4] = nDapiIn; o[5] = nTisIn
    return o
}

// ---------------- 检测效果 QC 图 ----------------

void renderDetect(imageData, File outDir, String name, Map tissue, int cx, int cy) {
    def server = imageData.getServer()
    int half = (int) Math.round(QC_PANEL * QC_IMG_DS / 2.0)
    int sizeFull = half * 2
    int x0 = cx - half
    int y0 = cy - half
    if (x0 < 0) x0 = 0
    if (y0 < 0) y0 = 0
    if (x0 + sizeFull > server.getWidth()) x0 = server.getWidth() - sizeFull
    if (y0 + sizeFull > server.getHeight()) y0 = server.getHeight() - sizeFull
    if (x0 < 0 || y0 < 0) return

    BufferedImage orig = server.readRegion(RegionRequest.createInstance(server.getPath(), QC_IMG_DS, x0, y0, sizeFull, sizeFull))
    int ow = orig.getWidth()
    int oh = orig.getHeight()
    int[] op = toIntArray(orig)
    int[] disp = new int[ow * oh]
    for (int i = 0; i < ow * oh; i++) {
        int v = op[i]
        int rr = (int) (((v >> 16) & 0xff) * 255.0 / CROP_STRETCH)
        int gg = (int) (((v >> 8) & 0xff) * 255.0 / CROP_STRETCH)
        int bb = (int) ((v & 0xff) * 255.0 / CROP_STRETCH)
        if (rr > 255) rr = 255
        if (gg > 255) gg = 255
        if (bb > 255) bb = 255
        disp[i] = (rr << 16) | (gg << 8) | bb
    }

    BufferedImage grid = server.readRegion(RegionRequest.createInstance(server.getPath(), WORK_DS, x0, y0, sizeFull, sizeFull))
    int gw = grid.getWidth()
    int gh = grid.getHeight()
    int[] gp = toIntArray(grid)
    int n = gw * gh
    float[] raw = new float[n]
    float[] sD = new float[n]
    float[] tmp = new float[n]
    extractCh(gp, raw, 0, n)
    boxBlur(raw, sD, tmp, gw, gh, BOX_R)

    int sc = (int) Math.round(WORK_DS / QC_IMG_DS)
    if (sc < 1) sc = 1
    int halfSc = sc.intdiv(2)
    Graphics2D g = null
    BufferedImage out = new BufferedImage(ow, oh, BufferedImage.TYPE_INT_RGB)
    out.setRGB(0, 0, ow, oh, disp, 0, ow)
    g = out.createGraphics()
    g.setColor(new Color(255, 60, 60))
    g.setStroke(new java.awt.BasicStroke(1.2f))
    int cnt = 0
    for (int y = NMS_R; y < gh - NMS_R; y++) {
        for (int x = NMS_R; x < gw - NMS_R; x++) {
            int i = y * gw + x
            float v = sD[i]
            if (v <= THR_DAPI) continue
            boolean isMax = true
            for (int dy = -1; dy <= 1 && isMax; dy++) {
                int row2 = (y + dy) * gw
                for (int dx = -1; dx <= 1; dx++) {
                    if (dx == 0 && dy == 0) continue
                    if (sD[row2 + x + dx] >= v) { isMax = false; break }
                }
            }
            if (!isMax) continue
            boolean ok = true
            for (int dy = -NMS_R; dy <= NMS_R && ok; dy++) {
                int row2 = (y + dy) * gw
                for (int dx = -NMS_R; dx <= NMS_R; dx++) {
                    if (dx == 0 && dy == 0) continue
                    if (sD[row2 + x + dx] > v) { ok = false; break }
                }
            }
            if (ok) {
                int X = x * sc + halfSc
                int Y = y * sc + halfSc
                g.drawOval(X - 4, Y - 4, 8, 8)
                cnt++
            }
        }
    }
    g.setColor(new Color(30, 30, 30))
    g.setFont(new Font("SansSerif", Font.PLAIN, 14))
    g.drawString("检出 " + cnt + " 个核   " + name, 8, 20)
    g.dispose()
    ImageIO.write(out, "png", new File(outDir, safeName(name) + "_DETECT.png"))
}

// ---------------- 主流程 ----------------

def project = getProject()
def baseDir = (project != null && project.getPath() != null) ? project.getPath().getParent().toFile() : new File(System.getProperty("user.home"))
def outDir = new File(baseDir, (RUN_TAG == null || RUN_TAG.isEmpty()) ? "if_cellcount" : ("if_cellcount_" + RUN_TAG))
outDir.mkdirs()
println "输出目录：${outDir}"

List items = []
if (CURRENT_ONLY) {
    def cur = getCurrentImageData()
    if (cur == null) { println "!! 没有打开图像"; return }
    items << cur
} else {
    getProject().getImageList().each { e -> items << e.readImageData() }
}

List lines = []
List rows = []
lines << "image,group,tissue_mm2,tissue_in_mm2,n_nuclei,n_nuclei_in,nuclei_per_mm2,nuclei_per_mm2_in,dapi_area_mm2,dapi_area_in_mm2,mean_nuclear_area_um2,mean_nuclear_area_in_um2,px_um"

int padRows = NMS_R + BOX_R + 1
int padFull = (int) Math.round(padRows * WORK_DS)
int stripFull = (int) Math.round(STRIP_ROWS * WORK_DS)

items.each { id ->
    String nm = "unknown"
    try {
        def server = id.getServer()
        nm = server.getMetadata().getName()
        double px = server.getPixelCalibration().getAveragedPixelSizeMicrons()
        int W = server.getWidth()
        int H = server.getHeight()
        println ""
        println "==== ${nm} ===="

        Map tissue = buildTissueMask(server, W, H, px)
        byte[] mask = (byte[]) tissue.mask
        byte[] innerMask = (byte[]) tissue.innerMask
        int mw = (int) tissue.mw
        int mh = (int) tissue.mh
        double maskDs = (double) tissue.maskDs

        long nNuc = 0, nDapi = 0, nTis = 0
        long nNucIn = 0, nDapiIn = 0, nTisIn = 0
        long t0 = System.currentTimeMillis()
        for (int y0 = 0; y0 < H; y0 += stripFull) {
            int hh = Math.min(stripFull, H - y0)
            int ry0 = Math.max(0, y0 - padFull)
            int ry1 = Math.min(H, y0 + hh + padFull)
            BufferedImage bi = server.readRegion(RegionRequest.createInstance(server.getPath(), WORK_DS, 0, ry0, W, ry1 - ry0))
            int w = bi.getWidth()
            int hgt = bi.getHeight()
            int[] p = toIntArray(bi)
            int n = w * hgt
            float[] raw = new float[n]
            float[] sD = new float[n]
            float[] tmp = new float[n]
            extractCh(p, raw, 0, n)
            boxBlur(raw, sD, tmp, w, hgt, BOX_R)

            int rowOff = (int) Math.round((y0 - ry0) / WORK_DS)
            int rowsDo = (int) Math.round(hh / WORK_DS)
            if (rowOff + rowsDo > hgt) rowsDo = hgt - rowOff

            long[] c = countStrip(sD, mask, innerMask, mw, mh, maskDs, w, rowOff, rowOff + rowsDo, (long) y0, WORK_DS, THR_DAPI, NMS_R)
            nNuc += c[0]; nDapi += c[1]; nTis += c[2]
            nNucIn += c[3]; nDapiIn += c[4]; nTisIn += c[5]
        }

        double pxW = px * WORK_DS
        double um2W = pxW * pxW
        double tisMm2 = nTis * um2W / 1e6
        double dapiMm2 = nDapi * um2W / 1e6
        double dens = tisMm2 > 0 ? nNuc / tisMm2 : 0
        double meanNucArea = nNuc > 0 ? (dapiMm2 * 1e6 / nNuc) : 0

        double tisInMm2 = nTisIn * um2W / 1e6
        double dapiInMm2 = nDapiIn * um2W / 1e6
        double densIn = tisInMm2 > 0 ? nNucIn / tisInMm2 : 0
        double nucAreaIn = nNucIn > 0 ? (dapiInMm2 * 1e6 / nNucIn) : 0

        println String.format("  全组织：%.2f mm2 | 核 %d | %.0f /mm2 | 核面积 %.1f um2", tisMm2, nNuc, dens, meanNucArea)
        println String.format("  去边缘：%.2f mm2 | 核 %d | %.0f /mm2 | 核面积 %.1f um2 | %.0f s",
                tisInMm2, nNucIn, densIn, nucAreaIn, (System.currentTimeMillis() - t0) / 1000.0)

        Map m = [:]
        m.name = nm
        m.grp = groupOf(nm)
        m.tisMm2 = tisMm2
        m.tisInMm2 = tisInMm2
        m.nNuc = nNuc
        m.nNucIn = nNucIn
        m.dens = dens
        m.densIn = densIn
        m.nucArea = meanNucArea
        m.nucAreaIn = nucAreaIn
        m.dapiPct = tisMm2 > 0 ? 100.0 * dapiMm2 / tisMm2 : 0
        rows << m

        if (QC_CROP) {
            // 在组织中心附近取一块
            int cx = W / 2
            int cy = H / 2
            long sx = 0, sy = 0, cnt = 0
            for (int y = 0; y < mh; y += 2) {
                for (int x = 0; x < mw; x += 2) {
                    if (mask[y * mw + x] != 0) { sx += x; sy += y; cnt++ }
                }
            }
            if (cnt > 0) {
                cx = (int) ((sx / (double) cnt) * maskDs)
                cy = (int) ((sy / (double) cnt) * maskDs)
            }
            renderDetect(id, outDir, nm, tissue, cx, cy)
        }

        lines << String.format("%s,%s,%.2f,%.2f,%d,%d,%.1f,%.1f,%.2f,%.2f,%.1f,%.1f,%.4f",
                nm, groupOf(nm), tisMm2, tisInMm2, nNuc, nNucIn, dens, densIn,
                dapiMm2, dapiInMm2, meanNucArea, nucAreaIn, px)

    } catch (Throwable t) {
        println "======== 处理 ${nm} 出错 ========"
        t.printStackTrace()
        String msg = (t.toString() ?: "unknown").replaceAll('[,\\r\\n]', ' ')
        lines << ([nm, "ERROR", msg] + ([""] * 10)).join(",")
    } finally {
        if (!CURRENT_ONLY) {
            try { id.getServer().close() } catch (Throwable ignore) { }
        }
    }
}

def csv = new File(outDir, "cell_count_inner.csv")
csv.setText("\uFEFF" + lines.join("\n") + "\n", "UTF-8")
println ""
println "完成，CSV：${csv}"

// ---------------- 分组汇总 ----------------

if (!CURRENT_ONLY && rows.size() > 0) {
    Map byG = new TreeMap()
    rows.each { r ->
        String g = (String) r.grp
        if (!byG.containsKey(g)) byG.put(g, [])
        byG.get(g) << r
    }
    List order = ["DPBS", "2C5", "2C5+FGF21", "FC", "FC+FGF21", "OTHER"]

    StringBuilder rep = new StringBuilder()
    rep.append("DAPI 核计数：阈值 " + THR_DAPI + " | " + WORK_DS + "x = 1.10 um/px | 平滑 " + BOX_R
            + " | NMS " + NMS_R + " | 边缘带 " + EDGE_BAND_UM + " um\n\n")

    rep.append("表 A：细胞密度（个 / mm2）\n")
    rep.append(String.format("%-11s %3s  %-20s %-20s%n", "组", "n", "全组织", "去边缘带"))
    order.each { g ->
        def list = byG.get(g)
        if (list == null || list.isEmpty()) return
        rep.append(String.format("%-11s %3d  %-20s %-20s%n", g, list.size(),
                msd(list, "dens"), msd(list, "densIn")))
    }

    rep.append("\n表 B：平均核面积（um2）\n")
    rep.append(String.format("%-11s %3s  %-20s %-20s%n", "组", "n", "全组织", "去边缘带"))
    order.each { g ->
        def list = byG.get(g)
        if (list == null || list.isEmpty()) return
        rep.append(String.format("%-11s %3d  %-20s %-20s%n", g, list.size(),
                msd(list, "nucArea"), msd(list, "nucAreaIn")))
    }

    rep.append("\n表 C：组织面积（mm2）\n")
    rep.append(String.format("%-11s %3s  %-20s %-20s%n", "组", "n", "全组织", "去边缘带"))
    order.each { g ->
        def list = byG.get(g)
        if (list == null || list.isEmpty()) return
        rep.append(String.format("%-11s %3d  %-20s %-20s%n", g, list.size(),
                msd(list, "tisMm2"), msd(list, "tisInMm2")))
    }

    rep.append("\n逐张明细：\n")
    rep.append(String.format("%-50s %-10s %8s %8s %10s %10s%n", "image", "组", "密度全", "密度去边", "核数全", "核数去边"))
    rows.each { r ->
        rep.append(String.format("%-50s %-10s %8.1f %8.1f %10d %10d%n",
                ((String) r.name).length() > 50 ? ((String) r.name).substring(0, 50) : r.name,
                r.grp, ((Number) r.dens).doubleValue(), ((Number) r.densIn).doubleValue(),
                ((Number) r.nNuc).longValue(), ((Number) r.nNucIn).longValue()))
    }
    println ""
    println rep.toString()
    def f = new File(outDir, "summary.txt")
    f.setText(rep.toString(), "UTF-8")
    println "汇总：${f}"
}

String msd(List list, String key) {
    List v = []
    list.each { m -> v << ((Number) m[key]).doubleValue() }
    if (v.isEmpty()) return "-"
    double mean = 0
    v.each { mean += it }
    mean /= v.size()
    if (v.size() < 2) return String.format("%.1f (n=1)", mean)
    double s = 0
    v.each { s += (it - mean) * (it - mean) }
    s = Math.sqrt(s / (v.size() - 1))
    return String.format("%.1f ± %.1f", mean, s)
}
