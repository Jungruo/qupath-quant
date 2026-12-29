/*
 * 免疫荧光全片定量 v3 —— QuPath 0.5.x / 0.6.x
 *
 * v2 → v3 修复：
 *   1. 填色(128,128,128) 之前会漏进组织掩膜（p90=128 就是证据），导致掩膜
 *      把填色块和组织之间的大片空白一起填成"组织"。现在在粗网格上先识别
 *      填色、膨胀后从掩膜中剔除，闭运算/填洞都在剔除之后做。
 *   2. 总览图之前是"最后一个像素覆盖"，16x16 只留 1 个，显示偏空。
 *      现在按位标记 OR 累积，阳性优先。
 *   3. 高倍图之前只取最密区域（不具代表性）。现在给两张：
 *        _CROP.png       代表区（接近全片中位密度）
 *        _EDGE.png       组织边缘（看边界有没有切进组织）
 *   4. 新增阈值敏感度扫描：每个通道在 0.5T / T / 1.5T / 2T 下的阳性面积占比
 *   5. 新增阈值合理性检查：阈值 < 2x背景 会报警
 *
 * 通道对应（已确认）：
 *   R = SpOrange 570 nm（desmin）  G = SpGreen 520 nm（α-SMA）  B = DAPI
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
@Field double WORK_DS    = 4.0     // 0.274 x 4 = 1.10 um/px（与调参一致）
@Field double SIGMA      = 0.5
@Field double PREVIEW_DS = 16.0
@Field int    STRIP_ROWS = 512

@Field int THR_DAPI  = 30
@Field int THR_RED   = 30
@Field int THR_GREEN = 25   // 本次按你的要求改回 25（上一版 15 的结果在 if_quant 文件夹里，未动）

@Field double MASK_UM      = 8.0
@Field int    MASK_THR     = 10
@Field double CLOSE_UM     = 24.0
@Field double DILATE_UM    = 40.0
@Field double MIN_TISSUE_MM2 = 0.05
@Field int    FILL_TOL    = 4      // 粗网格判填色的容差（128±4）
@Field double EDGE_BAND_UM = 100.0 // 组织边缘带宽度（诊断用：区分边缘非特异 vs 内部真信号）
@Field String RUN_TAG      = "green25" // 输出子目录后缀；空字符串 "" = 直接写到 if_quant（会覆盖！）

@Field int FILL_VAL = 128

@Field boolean CURRENT_ONLY = true      // false = 遍历 project 里全部图像
@Field boolean QC_CROP      = true
@Field int     QC_PANEL     = 700
@Field double  QC_IMG_DS    = 1.0
@Field int     CROP_STRETCH = 80
// ================================================

// 总览图位标记
final int F_FILL   = 1
final int F_OUT    = 2
final int F_DAPI   = 4
final int F_RED    = 8
final int F_GREEN  = 16

// ---------------- 基础工具 ----------------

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

@groovy.transform.CompileStatic
void gaussBlur(float[] src, float[] dst, float[] tmp, int w, int h, float[] k, int r) {
    for (int y = 0; y < h; y++) {
        int row = y * w
        for (int x = 0; x < w; x++) {
            float s = 0f
            for (int t = -r; t <= r; t++) {
                int xx = x + t
                if (xx < 0) xx = 0
                if (xx > w - 1) xx = w - 1
                s += k[t + r] * src[row + xx]
            }
            tmp[row + x] = s
        }
    }
    for (int y = 0; y < h; y++) {
        int row = y * w
        for (int x = 0; x < w; x++) {
            float s = 0f
            for (int t = -r; t <= r; t++) {
                int yy = y + t
                if (yy < 0) yy = 0
                if (yy > h - 1) yy = h - 1
                s += k[t + r] * tmp[yy * w + x]
            }
            dst[row + x] = s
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

    // 粗网格上的填色识别：三通道都接近 128
    byte[] fillC = new byte[mn]
    long nFillC = 0
    for (int i = 0; i < mn; i++) {
        int v = mp[i]
        int cB = v & 0xff
        int cG = (v >> 8) & 0xff
        int cR = (v >> 16) & 0xff
        if (Math.abs(cB - FILL_VAL) <= FILL_TOL &&
            Math.abs(cG - FILL_VAL) <= FILL_TOL &&
            Math.abs(cR - FILL_VAL) <= FILL_TOL) {
            fillC[i] = 1
            nFillC++
        }
    }
    // 膨胀两格，吃掉边界上的混合像素
    byte[] fillD = dilate(fillC, mw, mh, 2)

    int[] hh = new int[256]
    for (int i = 0; i < mn; i++) {
        int v = (int) dapi[i]
        if (v < 0) v = 0
        if (v > 255) v = 255
        hh[v]++
    }
    int p50 = 0, p90 = 0, p99 = 0
    long acc = 0
    for (int v = 0; v < 256; v++) {
        acc += hh[v]
        if (acc >= (long) (0.5 * mn) && p50 == 0) p50 = v
        if (acc >= (long) (0.9 * mn) && p90 == 0) p90 = v
        if (acc >= (long) (0.99 * mn)) { p99 = v; break }
    }
    println String.format("  粗网格 DAPI：%d x %d（%.1f um/px）  p50=%d  p90=%d  p99=%d  掩膜阈值=%d",
            mw, mh, MASK_UM, p50, p90, p99, MASK_THR)
    println String.format("  粗网格填色：%.1f%%（已从掩膜剔除）", 100.0 * nFillC / mn)

    // 有核 = DAPI 高于阈值 且 不是填色
    byte[] raw = new byte[mn]
    long nHit = 0
    for (int i = 0; i < mn; i++) {
        if (fillD[i] == 0 && dapi[i] > MASK_THR) { raw[i] = 1; nHit++ }
    }

    int rClose = (int) Math.round(CLOSE_UM / MASK_UM)
    byte[] closed = closeMask(raw, mw, mh, rClose)

    // 填洞：但填色区域不能当成"组织内部的洞"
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

    int rDil = (int) Math.round(DILATE_UM / MASK_UM)
    byte[] mask = dilate(kept, mw, mh, rDil)

    // 最后再剔一次填色
    long nTis = 0
    for (int i = 0; i < mn; i++) {
        if (fillD[i] != 0) mask[i] = 0
        if (mask[i] != 0) nTis++
    }

    // 内部掩膜 = 组织掩膜向内收缩 EDGE_BAND_UM（直接在掩膜上腐蚀，不能反相）
    int rBand = (int) Math.round(EDGE_BAND_UM / MASK_UM)
    byte[] innerMask
    long nInner = 0
    if (rBand > 0) {
        int n2 = mw * mh
        byte[] t1 = new byte[n2]
        innerMask = new byte[n2]
        erodeH(mask, t1, mw, mh, rBand)
        erodeV(t1, innerMask, mw, mh, rBand)
        for (int i = 0; i < n2; i++) if (innerMask[i] != 0) nInner++
    } else {
        innerMask = mask
        nInner = nTis
    }

    long nValid = mn - nFillC
    double mm2 = nTis * pxMask * pxMask / 1e6
    println String.format("  组织掩膜：DAPI 命中 %.1f%% → 闭运算+填洞+去小岛+外扩 %.0f um → 组织 %.2f mm2（占有效面积 %.1f%%）",
            100.0 * nHit / mn, DILATE_UM, mm2, nValid > 0 ? 100.0 * nTis / nValid : 0)
    double mm2In = nInner * pxMask * pxMask / 1e6
    println String.format("  去掉最外 %.0f um 后的内部区域：%.2f mm2（占组织 %.1f%%）",
            EDGE_BAND_UM, mm2In, nTis > 0 ? 100.0 * nInner / nTis : 0)

    Map o = [:]
    o.mask = mask
    o.innerMask = innerMask
    o.mw = mw
    o.mh = mh
    o.maskDs = maskDs
    o.tissueMm2 = mm2
    return o
}

// ---------------- 单张片子分析 ----------------

Map processOne(imageData, Map tissue) {
    def server = imageData.getServer()
    double px = server.getPixelCalibration().getAveragedPixelSizeMicrons()
    int W = server.getWidth()
    int H = server.getHeight()
    String name = server.getMetadata().getName()

    double pxW = px * WORK_DS
    double um2W = pxW * pxW

    byte[] mask = (byte[]) tissue.mask
    byte[] innerMask = (byte[]) tissue.innerMask
    int mw = (int) tissue.mw
    int mh = (int) tissue.mh
    double maskDs = (double) tissue.maskDs

    int pw = (int) Math.ceil(W / PREVIEW_DS)
    int ph = (int) Math.ceil(H / PREVIEW_DS)
    byte[] flags = new byte[pw * ph]

    long[] histR = new long[256]
    long[] histG = new long[256]

    // 阈值敏感度扫描点
    int[] scanR = [(int) (THR_RED * 0.5), THR_RED, (int) (THR_RED * 1.5), (int) (THR_RED * 2.0)]
    int[] scanG = [(int) (THR_GREEN * 0.5), THR_GREEN, (int) (THR_GREEN * 1.5), (int) (THR_GREEN * 2.0)]
    int[] scanD = [(int) (THR_DAPI * 0.7), THR_DAPI, (int) (THR_DAPI * 1.3)]
    long[] cntR = new long[scanR.length]
    long[] cntG = new long[scanG.length]
    long[] cntD = new long[scanD.length]

    long nTis = 0, nDen = 0, nR = 0, nG = 0, nFill = 0, nTot = 0
    long nREdge = 0, nGEdge = 0, nRIn = 0, nGIn = 0
    long nTisIn = 0, nDenIn = 0
    double sumR = 0, sumG = 0

    int r = Math.max(1, (int) Math.ceil(2.0 * SIGMA))
    float[] k = new float[2 * r + 1]
    double ssum = 0
    for (int t = -r; t <= r; t++) {
        double v = Math.exp(-(t * t) / (2.0 * SIGMA * SIGMA))
        k[t + r] = (float) v
        ssum += v
    }
    for (int t = 0; t < k.length; t++) k[t] = (float) (k[t] / ssum)

    int padFull = (int) Math.round((r + 1) * WORK_DS)
    int stripFull = (int) Math.round(STRIP_ROWS * WORK_DS)
    long t0 = System.currentTimeMillis()
    int stripNo = 0

    for (int y0 = 0; y0 < H; y0 += stripFull) {
        int hh = Math.min(stripFull, H - y0)
        int ry0 = Math.max(0, y0 - padFull)
        int ry1 = Math.min(H, y0 + hh + padFull)
        BufferedImage bi = server.readRegion(
                RegionRequest.createInstance(server.getPath(), WORK_DS, 0, ry0, W, ry1 - ry0))
        int w = bi.getWidth()
        int hgt = bi.getHeight()
        int[] raw = toIntArray(bi)
        int n = w * hgt

        float[] sR = new float[n]
        float[] sG = new float[n]
        float[] sD = new float[n]
        float[] sa = new float[n]
        float[] sb = new float[n]
        extractCh(raw, sa, 16, n); gaussBlur(sa, sR, sb, w, hgt, k, r)
        extractCh(raw, sa, 8, n);  gaussBlur(sa, sG, sb, w, hgt, k, r)
        extractCh(raw, sa, 0, n);  gaussBlur(sa, sD, sb, w, hgt, k, r)

        int rowOff = (int) Math.round((y0 - ry0) / WORK_DS)
        int rowsDo = (int) Math.round(hh / WORK_DS)
        if (rowOff + rowsDo > hgt) rowsDo = hgt - rowOff

        long[] c = classifyStrip(sD, sR, sG, raw, w, rowOff, rowOff + rowsDo, FILL_VAL,
                THR_DAPI, THR_RED, THR_GREEN, scanR, scanG, scanD, cntR, cntG, cntD,
                flags, pw, ph, (long) y0, WORK_DS, PREVIEW_DS,
                mask, innerMask, mw, mh, maskDs, histR, histG)

        nTis += c[0]; nDen += c[1]; nR += c[2]; nG += c[3]
        nFill += c[4]; nTot += c[5]
        sumR += c[6]; sumG += c[7]
        nREdge += c[8]; nGEdge += c[9]; nRIn += c[10]; nGIn += c[11]
        nTisIn += c[12]; nDenIn += c[13]

        stripNo++
        if (stripNo % 10 == 0) {
            println String.format("    y=%d / %d  (%.0f s)", y0, H, (System.currentTimeMillis() - t0) / 1000.0)
        }
    }

    long nBg = nTis - nDen
    Map m = [:]
    m.name = name
    m.aTis = nTis * um2W
    m.tisMm2 = nTis * um2W / 1e6
    m.aDen = nDen * um2W
    m.aR = nR * um2W
    m.aG = nG * um2W
    m.fracR = nDen > 0 ? (nR / (double) nDen) : 0
    m.fracG = nDen > 0 ? (nG / (double) nDen) : 0
    m.meanR = nR > 0 ? sumR / nR : 0
    m.meanG = nG > 0 ? sumG / nG : 0
    m.bgR = medianFromHist(histR, nBg)
    m.bgG = medianFromHist(histG, nBg)
    m.fillPct = nTot > 0 ? 100.0 * nFill / nTot : 0
    m.dapiFrac = nTis > 0 ? 100.0 * nDen / nTis : 0
    m.flags = flags
    m.pw = pw
    m.ph = ph
    m.secs = (System.currentTimeMillis() - t0) / 1000.0
    m.scanR = scanR
    m.scanG = scanG
    m.scanD = scanD
    m.cntR = cntR
    m.cntG = cntG
    m.cntD = cntD
    m.nDen = nDen
    m.nREdge = nREdge
    m.nGEdge = nGEdge
    m.nRIn = nRIn
    m.nGIn = nGIn
    m.nTis = nTis
    m.aREdge = nREdge * um2W / 1e6
    m.aRIn = nRIn * um2W / 1e6
    m.aGEdge = nGEdge * um2W / 1e6
    m.aGIn = nGIn * um2W / 1e6
    m.pctREdge = nR > 0 ? 100.0 * nREdge / nR : 0
    m.pctGEdge = nG > 0 ? 100.0 * nGEdge / nG : 0
    m.aDenIn = nDenIn * um2W / 1e6
    m.aTisIn = nTisIn * um2W / 1e6
    m.fracRIn = nDenIn > 0 ? (nRIn / (double) nDenIn) : 0
    m.fracGIn = nDenIn > 0 ? (nGIn / (double) nDenIn) : 0
    m.fracRTis = nTis > 0 ? (nR / (double) nTis) : 0
    m.fracGTis = nTis > 0 ? (nG / (double) nTis) : 0
    m.fracRTisIn = nTisIn > 0 ? (nRIn / (double) nTisIn) : 0
    m.fracGTisIn = nTisIn > 0 ? (nGIn / (double) nTisIn) : 0
    return m
}

@groovy.transform.CompileStatic
long[] classifyStrip(float[] sD, float[] sR, float[] sG, int[] raw,
                     int w, int hStart, int hEnd, int fillVal,
                     int thrD, int thrR, int thrG,
                     int[] scanR, int[] scanG, int[] scanD,
                     long[] cntR, long[] cntG, long[] cntD,
                     byte[] flags, int pw, int ph,
                     long gy0, double workDs, double prevDs,
                     byte[] mask, byte[] innerMask, int mw, int mh, double maskDs,
                     long[] histR, long[] histG) {
    long nTis = 0L, nDen = 0L, nR = 0L, nG = 0L, nFill = 0L, nTot = 0L
    long nREdge = 0L, nGEdge = 0L, nRIn = 0L, nGIn = 0L
    long nTisIn = 0L, nDenIn = 0L
    double sumR = 0, sumG = 0
    int nSR = scanR.length
    int nSG = scanG.length
    int nSD = scanD.length
    for (int y = hStart; y < hEnd; y++) {
        int row = y * w
        long gyFull = gy0 + (long) Math.round((y - hStart) * workDs)
        int my = (int) (gyFull / maskDs)
        if (my > mh - 1) my = mh - 1
        int qy = (int) (gyFull / prevDs)
        boolean wantPrev = qy >= 0 && qy < ph
        int mRow = my * mw
        int pRow = qy * pw
        for (int x = 0; x < w; x++) {
            int i = row + x
            nTot++
            int v = raw[i]
            int cB = v & 0xff
            int cG = (v >> 8) & 0xff
            int cR = (v >> 16) & 0xff
            boolean isFill = (cB == fillVal && cG == fillVal && cR == fillVal)

            long gxFull = (long) Math.round(x * workDs)
            int mx = (int) (gxFull / maskDs)
            if (mx > mw - 1) mx = mw - 1
            int qi = -1
            if (wantPrev) {
                int qx = (int) (gxFull / prevDs)
                if (qx >= 0 && qx < pw) qi = pRow + qx
            }

            if (isFill) {
                nFill++
                if (qi >= 0) flags[qi] = (byte) (flags[qi] | 1)
                continue
            }

            boolean inTis = mask[mRow + mx] != 0
            if (!inTis) {
                if (qi >= 0) flags[qi] = (byte) (flags[qi] | 2)
                continue
            }

            nTis++
            boolean isInner = innerMask[mRow + mx] != 0
            if (isInner) nTisIn++
            boolean dPos = sD[i] > thrD
            boolean rPos = sR[i] > thrR
            boolean gPos = sG[i] > thrG

            for (int j = 0; j < nSR; j++) if (sR[i] > scanR[j]) cntR[j]++
            for (int j = 0; j < nSG; j++) if (sG[i] > scanG[j]) cntG[j]++
            for (int j = 0; j < nSD; j++) if (sD[i] > scanD[j]) cntD[j]++

            if (dPos) {
                nDen++
                if (isInner) nDenIn++
            } else {
                int ir = (int) sR[i]
                int ig = (int) sG[i]
                if (ir < 0) ir = 0
                if (ir > 255) ir = 255
                if (ig < 0) ig = 0
                if (ig > 255) ig = 255
                histR[ir]++
                histG[ig]++
            }
            if (rPos) {
                nR++
                sumR += sR[i]
                if (isInner) nRIn++ else nREdge++
            }
            if (gPos) {
                nG++
                sumG += sG[i]
                if (isInner) nGIn++ else nGEdge++
            }

            if (qi >= 0) {
                int f = flags[qi]
                if (dPos) f = f | 4
                if (rPos) f = f | 8
                if (gPos) f = f | 16
                flags[qi] = (byte) f
            }
        }
    }
    long[] o = new long[14]
    o[0] = nTis; o[1] = nDen; o[2] = nR; o[3] = nG
    o[4] = nFill; o[5] = nTot
    o[6] = (long) sumR; o[7] = (long) sumG
    o[8] = nREdge; o[9] = nGEdge; o[10] = nRIn; o[11] = nGIn
    o[12] = nTisIn; o[13] = nDenIn
    return o
}

double medianFromHist(long[] hist, long n) {
    if (n <= 0) return 0
    long acc = 0
    long need = (long) (0.5 * n)
    for (int v = 0; v < 256; v++) {
        acc += hist[v]
        if (acc >= need) return (double) v
    }
    return 255
}

BufferedImage toImage(int[] px, int w, int h) {
    BufferedImage im = new BufferedImage(w, h, BufferedImage.TYPE_INT_RGB)
    im.setRGB(0, 0, w, h, px, 0, w)
    return im
}

// ---------------- QC 图 ----------------

void writeOverview(Map m, File outDir) {
    int pw = (int) m.pw
    int ph = (int) m.ph
    byte[] f = (byte[]) m.flags
    int[] out = new int[pw * ph]
    for (int i = 0; i < pw * ph; i++) {
        int b = f[i]
        int col
        if ((b & 8) != 0) col = 0xC03030
        else if ((b & 16) != 0) col = 0x2FA84F
        else if ((b & 4) != 0) col = 0x4A7FB5
        else if ((b & 2) != 0) col = 0xE0E0E0
        else if ((b & 1) != 0) col = 0xFFFFFF
        else col = 0xFAFAFA
        out[i] = col
    }
    BufferedImage qc = new BufferedImage(pw, ph, BufferedImage.TYPE_INT_RGB)
    qc.setRGB(0, 0, pw, ph, out, 0, pw)
    ImageIO.write(qc, "png", new File(outDir, safeName(m.name) + "_QC.png"))
}

void renderCrop(imageData, File outDir, String name, Map tissue, int cx, int cy, String tag) {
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

    BufferedImage orig = server.readRegion(
            RegionRequest.createInstance(server.getPath(), QC_IMG_DS, x0, y0, sizeFull, sizeFull))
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

    BufferedImage grid = server.readRegion(
            RegionRequest.createInstance(server.getPath(), WORK_DS, x0, y0, sizeFull, sizeFull))
    int gw = grid.getWidth()
    int gh = grid.getHeight()
    int[] gp = toIntArray(grid)
    int n = gw * gh
    float[] sR = new float[n]
    float[] sG = new float[n]
    float[] sD = new float[n]
    float[] sa = new float[n]
    float[] sb = new float[n]
    int r = Math.max(1, (int) Math.ceil(2.0 * SIGMA))
    float[] k = new float[2 * r + 1]
    double ssum = 0
    for (int t = -r; t <= r; t++) {
        double v = Math.exp(-(t * t) / (2.0 * SIGMA * SIGMA))
        k[t + r] = (float) v
        ssum += v
    }
    for (int t = 0; t < k.length; t++) k[t] = (float) (k[t] / ssum)
    extractCh(gp, sa, 16, n); gaussBlur(sa, sR, sb, gw, gh, k, r)
    extractCh(gp, sa, 8, n);  gaussBlur(sa, sG, sb, gw, gh, k, r)
    extractCh(gp, sa, 0, n);  gaussBlur(sa, sD, sb, gw, gh, k, r)

    byte[] mask = (byte[]) tissue.mask
    int mw = (int) tissue.mw
    int mh = (int) tissue.mh
    double maskDs = (double) tissue.maskDs

    int sc = (int) Math.round(WORK_DS / QC_IMG_DS)
    if (sc < 1) sc = 1
    int[] ov = new int[ow * oh]
    for (int Y = 0; Y < oh; Y++) {
        int yy = Y.intdiv(sc)
        if (yy > gh - 1) yy = gh - 1
        long gyFull = y0 + (long) Math.round(yy * WORK_DS)
        int my = (int) (gyFull / maskDs)
        if (my > mh - 1) my = mh - 1
        for (int X = 0; X < ow; X++) {
            int xx = X.intdiv(sc)
            if (xx > gw - 1) xx = gw - 1
            int i = yy * gw + xx
            int v = gp[i]
            int cB = v & 0xff
            int cG = (v >> 8) & 0xff
            int cR = (v >> 16) & 0xff
            long gxFull = x0 + (long) Math.round(xx * WORK_DS)
            int mx = (int) (gxFull / maskDs)
            if (mx > mw - 1) mx = mw - 1
            int col
            if (cB == FILL_VAL && cG == FILL_VAL && cR == FILL_VAL) col = 0xFFFFFF
            else if (mask[my * mw + mx] == 0) col = 0xF2F2F2
            else {
                boolean d = sD[i] > THR_DAPI
                boolean rp = sR[i] > THR_RED
                boolean gp2 = sG[i] > THR_GREEN
                if (rp && gp2) col = 0xD8C000
                else if (rp) col = 0xC03030
                else if (gp2) col = 0x2FA84F
                else if (d) col = 0x4A7FB5
                else col = 0xE8E8E8
            }
            ov[Y * ow + X] = col
        }
    }
    BufferedImage ovImg = new BufferedImage(ow, oh, BufferedImage.TYPE_INT_RGB)
    ovImg.setRGB(0, 0, ow, oh, ov, 0, ow)

    BufferedImage out = new BufferedImage(ow * 2 + 4, oh + 28, BufferedImage.TYPE_INT_RGB)
    Graphics2D gg = out.createGraphics()
    gg.setColor(Color.WHITE)
    gg.fillRect(0, 0, out.getWidth(), out.getHeight())
    gg.drawImage(toImage(disp, ow, oh), 0, 28, null)
    gg.drawImage(ovImg, ow + 4, 28, null)
    gg.setColor(new Color(30, 30, 30))
    gg.setFont(new Font("SansSerif", Font.PLAIN, 13))
    gg.drawString("左=原始(拉伸0-" + CROP_STRETCH + ")  右=分类  浅灰=组织外  " + tag + "  " + name, 6, 19)
    gg.dispose()
    ImageIO.write(out, "png", new File(outDir, safeName(name) + "_" + tag + ".png"))
}

// 块统计：每块返回 [组织内像素数, 阳性像素数, 组织外像素数]
@groovy.transform.CompileStatic
int[] blockScan(byte[] f, int pw, int ph, int bs) {
    int bw = (pw + bs - 1).intdiv(bs)
    int bh = (ph + bs - 1).intdiv(bs)
    int[] res = new int[bw * bh * 3]
    for (int by = 0; by < bh; by++) {
        int y0 = by * bs
        int y1 = Math.min(ph, y0 + bs)
        for (int bx = 0; bx < bw; bx++) {
            int x0 = bx * bs
            int x1 = Math.min(pw, x0 + bs)
            int inT = 0, pos = 0, outT = 0
            for (int y = y0; y < y1; y++) {
                int row = y * pw
                for (int x = x0; x < x1; x++) {
                    int b = f[row + x]
                    if ((b & 1) == 0) {
                        if ((b & 2) != 0) outT++
                        else inT++
                    }
                    if ((b & 24) != 0) pos++
                }
            }
            int k = (by * bw + bx) * 3
            res[k] = inT
            res[k + 1] = pos
            res[k + 2] = outT
        }
    }
    return res
}

// ---------------- 主流程 ----------------

def project = getProject()
def baseDir = (project != null && project.getPath() != null)
        ? project.getPath().getParent().toFile()
        : new File(System.getProperty("user.home"))
def outDir = new File(baseDir, (RUN_TAG == null || RUN_TAG.isEmpty()) ? "if_quant" : ("if_quant_" + RUN_TAG))
outDir.mkdirs()
println "输出目录：${outDir}"

List items = []
if (CURRENT_ONLY) {
    def cur = getCurrentImageData()
    if (cur == null) {
        println "!! 当前没有打开图像。请先双击左侧列表里的片子，再运行脚本。"
        return
    }
    items << cur
} else {
    getProject().getImageList().each { e -> items << e.readImageData() }
}

List lines = []
List rows = []
lines << "image,group,tissue_um2,tissue_in_um2,denom_um2,denom_in_um2,red_um2,red_in_um2,green_um2,green_in_um2,red_frac,red_frac_in,green_frac,green_frac_in,red_tis,red_tis_in,green_tis,green_tis_in,red_mean,green_mean,red_bg,green_bg,dapi_frac,px_um"

items.each { id ->
    String nm = "unknown"
    try {
        def server = id.getServer()
        nm = server.getMetadata().getName()
        double px = server.getPixelCalibration().getAveragedPixelSizeMicrons()
        int W = server.getWidth()
        int H = server.getHeight()
        println ""
        println "==== ${nm}  ${W} x ${H}  ${px} um/px ===="

        Map tissue = buildTissueMask(server, W, H, px)
        Map m = processOne(id, tissue)
        m.grp = groupOf(nm)
        rows << m

        println String.format("  组织 %.2f mm2（去边 %.2f mm2）| DAPI %.2f%% | 填充 %.2f%% | 耗时 %.0f s",
                m.aTis / 1e6, m.aTisIn, m.dapiFrac, m.fillPct, m.secs)
        println String.format("  红 %.3f mm2（去边 %.3f）  占比 全 %.4f / 去边 %.4f  | /组织 全 %.5f / 去边 %.5f",
                m.aR / 1e6, m.aRIn, m.fracR, m.fracRIn, m.fracRTis, m.fracRTisIn)
        println String.format("  绿 %.3f mm2（去边 %.3f）  占比 全 %.4f / 去边 %.4f  | /组织 全 %.5f / 去边 %.5f",
                m.aG / 1e6, m.aGIn, m.fracG, m.fracGIn, m.fracGTis, m.fracGTisIn)
        if (CURRENT_ONLY) {
            println String.format("  边缘带（最外 %.0f um）：红 %.0f%%  绿 %.0f%%", EDGE_BAND_UM, m.pctREdge, m.pctGEdge)
        }

        // 阈值敏感度（只在单张模式打印）
        if (CURRENT_ONLY) {
            println "  阈值敏感度（阳性面积 / DAPI 面积）："
            StringBuilder sbR = new StringBuilder("    红 ")
            int[] sR2 = (int[]) m.scanR
            long[] cR2 = (long[]) m.cntR
            for (int j = 0; j < sR2.length; j++) {
                sbR.append(String.format("  T=%-3d %6.2f%%", sR2[j], m.nDen > 0 ? 100.0 * cR2[j] / m.nDen : 0))
            }
            println sbR.toString()
            StringBuilder sbG = new StringBuilder("    绿 ")
            int[] sG2 = (int[]) m.scanG
            long[] cG2 = (long[]) m.cntG
            for (int j = 0; j < sG2.length; j++) {
                sbG.append(String.format("  T=%-3d %6.2f%%", sG2[j], m.nDen > 0 ? 100.0 * cG2[j] / m.nDen : 0))
            }
            println sbG.toString()
            StringBuilder sbD = new StringBuilder("    DAPI（占组织）")
            int[] sD2 = (int[]) m.scanD
            long[] cD2 = (long[]) m.cntD
            for (int j = 0; j < sD2.length; j++) {
                sbD.append(String.format("  T=%-3d %5.2f%%", sD2[j], m.nTis > 0 ? 100.0 * cD2[j] / m.nTis : 0))
            }
            println sbD.toString()
        }

        // 阈值合理性检查
        if (m.bgR > 0 && THR_RED < 2.0 * m.bgR)
            println String.format("  !! 红阈值 %d 只有背景(%.0f)的 %.1f 倍，偏低，建议提到 %d 以上",
                    THR_RED, m.bgR, THR_RED / m.bgR, (int) (2.5 * m.bgR))
        if (m.bgG > 0 && THR_GREEN < 2.0 * m.bgG)
            println String.format("  !! 绿阈值 %d 只有背景(%.0f)的 %.1f 倍，偏低，建议提到 %d 以上",
                    THR_GREEN, m.bgG, THR_GREEN / m.bgG, (int) (2.5 * m.bgG))
        if (m.fracG * 100 < 0.5)
            println String.format("  !! 绿阳性只占 DAPI 面积的 %.2f%%，可能阈值过高", m.fracG * 100)
        if (m.fracR * 100 > 40)
            println String.format("  !! 红阳性占 DAPI 面积的 %.1f%%，可能阈值过低", m.fracR * 100)

        writeOverview(m, outDir)

        if (QC_CROP) {
            int pw = (int) m.pw
            int ph = (int) m.ph
            byte[] f = (byte[]) m.flags
            int bs = 8
            int[] blk = blockScan(f, pw, ph, bs)
            int bw = (pw + bs - 1) / bs
            int bh = (ph + bs - 1) / bs

            // 代表区：组织覆盖率高、阳性密度接近中位
            List dens = []
            for (int by = 0; by < bh; by++) {
                for (int bx = 0; bx < bw; bx++) {
                    int k = (by * bw + bx) * 3
                    if (blk[k] >= bs * bs * 0.8) dens << [bx, by, blk[k + 1]]
                }
            }
            if (!dens.isEmpty()) {
                dens.sort { it[2] }
                def pick = dens[(int) (dens.size() * 0.5)]
                int cxA = (int) (((int) pick[0] + 0.5) * bs * PREVIEW_DS)
                int cyA = (int) (((int) pick[1] + 0.5) * bs * PREVIEW_DS)
                renderCrop(id, outDir, nm, tissue, cxA, cyA, "CROP")
            }

            // 边缘区：组织内/外各占一半
            long bestBal = -1
            int ebx = -1, eby = -1
            for (int by = 0; by < bh; by++) {
                for (int bx = 0; bx < bw; bx++) {
                    int k = (by * bw + bx) * 3
                    long bal = Math.min(blk[k], blk[k + 2])
                    if (bal > bestBal) { bestBal = bal; ebx = bx; eby = by }
                }
            }
            if (ebx >= 0 && bestBal > bs * bs / 4) {
                int cxE = (int) ((ebx + 0.5) * bs * PREVIEW_DS)
                int cyE = (int) ((eby + 0.5) * bs * PREVIEW_DS)
                renderCrop(id, outDir, nm, tissue, cxE, cyE, "EDGE")
            }
        }

        lines << String.format("%s,%s,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.2f,%.2f,%.0f,%.0f,%.2f,%.4f",
                nm, groupOf(nm),
                m.aTis, m.aTisIn * 1e6, m.aDen, m.aDenIn * 1e6,
                m.aR, m.aRIn * 1e6, m.aG, m.aGIn * 1e6,
                m.fracR, m.fracRIn, m.fracG, m.fracGIn,
                m.fracRTis, m.fracRTisIn, m.fracGTis, m.fracGTisIn,
                m.meanR, m.meanG, m.bgR, m.bgG, m.dapiFrac, px)

    } catch (Throwable t) {
        println "======== 处理 ${nm} 出错 ========"
        t.printStackTrace()
        String msg = (t.toString() ?: "unknown").replaceAll('[,\\r\\n]', ' ')
        lines << ([nm, "ERROR", msg] + ([""] * 21)).join(",")
    } finally {
        if (!CURRENT_ONLY) {
            try { id.getServer().close() } catch (Throwable ignore) { }
        }
    }
}

def csv = new File(outDir, "if_results.csv")
csv.setText("\uFEFF" + lines.join("\n") + "\n", "UTF-8")
println ""
println "完成，CSV：${csv}"
println "图片目录：${outDir}"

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
    rep.append("参数：DAPI " + THR_DAPI + " / 红 " + THR_RED + " / 绿 " + THR_GREEN
            + "  |  " + WORK_DS + "x = " + String.format("%.2f", 0.2740836 * WORK_DS) + " um/px"
            + "  |  Gaussian sigma " + SIGMA
            + "  |  边缘带 " + EDGE_BAND_UM + " um\n\n")

    rep.append("============ 分组汇总 A：分母 = 组织面积（不受 DAPI 阈值影响）============\n")
    rep.append(String.format("%-11s %3s  %-16s %-16s %-16s %-16s%n", "组", "n", "红 全组织", "红 去边缘带", "绿 全组织", "绿 去边缘带"))
    order.each { g ->
        def list = byG.get(g)
        if (list == null || list.isEmpty()) return
        rep.append(String.format("%-11s %3d  %-16s %-16s %-16s %-16s%n", g, list.size(),
                msd(list, "fracRTis"), msd(list, "fracRTisIn"),
                msd(list, "fracGTis"), msd(list, "fracGTisIn")))
    }

    rep.append("\n============ 分组汇总 B：分母 = DAPI 阳性面积 ============\n")
    rep.append(String.format("%-11s %3s  %-16s %-16s %-16s %-16s%n", "组", "n", "红 全组织", "红 去边缘带", "绿 全组织", "绿 去边缘带"))
    order.each { g ->
        def list = byG.get(g)
        if (list == null || list.isEmpty()) return
        rep.append(String.format("%-11s %3d  %-16s %-16s %-16s %-16s%n", g, list.size(),
                msd(list, "fracR"), msd(list, "fracRIn"),
                msd(list, "fracG"), msd(list, "fracGIn")))
    }

    rep.append("\n============ 辅助：组织面积与 DAPI 占比（看片子质量）============\n")
    rep.append(String.format("%-11s %3s  %-18s %-14s %-14s%n", "组", "n", "组织面积 mm2", "DAPI 占组织", "填充占比"))
    order.each { g ->
        def list = byG.get(g)
        if (list == null || list.isEmpty()) return
        rep.append(String.format("%-11s %3d  %-18s %-14s %-14s%n", g, list.size(),
                msd(list, "tisMm2"), msd(list, "dapiFrac"), msd(list, "fillPct")))
    }

    rep.append("\n============ 逐张明细（红/绿 占组织面积 %）============\n")
    rows.each { r ->
        rep.append(String.format("%-52s %-10s 红 %7.3f   绿 %7.3f%n",
                ((String) r.name).length() > 52 ? ((String) r.name).substring(0, 52) : r.name,
                r.grp, ((Number) r.fracRTis).doubleValue() * 100, ((Number) r.fracGTis).doubleValue() * 100))
    }

    rep.append("\n（A 表建议作为主指标；B 表用作交叉验证）\n")

    println ""
    println rep.toString()
    def repFile = new File(outDir, "summary.txt")
    repFile.setText(rep.toString(), "UTF-8")
    println "汇总表已保存：${repFile}"
}

String msd(List list, String key) {
    List v = []
    list.each { m -> v << ((Number) m[key]).doubleValue() }
    if (v.isEmpty()) return "-"
    double mean = 0
    v.each { mean += it }
    mean /= v.size()
    if (v.size() < 2) return String.format("%.5f (n=1)", mean)
    double s = 0
    v.each { s += (it - mean) * (it - mean) }
    s = Math.sqrt(s / (v.size() - 1))
    return String.format("%.5f ± %.5f", mean, s)
}
