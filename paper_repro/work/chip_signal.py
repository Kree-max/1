"""ChIP-seq 信号矩阵：以峰中心为锚点，取 ±flank 区间的 bigWig 信号"""
import numpy as np, pandas as pd, pyBigWig

def matrix_at_peaks(bw_path, peaks, flank=3000, bins=120, scale=1.0):
    """返回 (n_peaks × bins) 的信号矩阵；bw 自带归一化时 scale=1"""
    bw = pyBigWig.open(bw_path)
    chroms = set(bw.chroms())
    out = np.zeros((len(peaks), bins), dtype=np.float32)
    ok = 0
    for i, (c, s, e) in enumerate(zip(peaks.chr.values, peaks.start.values, peaks.end.values)):
        if c not in chroms:
            continue
        ctr = int((s + e) // 2)
        a, b = ctr - flank, ctr + flank
        if a < 0 or b >= bw.chroms()[c]:
            continue
        v = bw.stats(c, a, b, nBins=bins, type="mean")
        if v is None:
            continue
        out[i] = np.nan_to_num(np.array(v, dtype=np.float32)) * scale
        ok += 1
    bw.close()
    return out

def average_profile(mat, flank=3000, bins=120):
    x = np.linspace(-flank, flank, bins, endpoint=False)
    return x, np.nanmean(mat, axis=0), np.nanpercentile(mat, 25, axis=0), np.nanpercentile(mat, 75, axis=0)
