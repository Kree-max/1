"""Fig. 7a-b 复现：TP63 与 STAT1 在染色质上的相互拮抗
   7a 以 TP63 峰中心为锚点的 ChIP-seq 信号密度曲线/热图
   7b TP63/STAT1 独有与共占区域的基因组分布
"""
import os, sys, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import pyBigWig
sys.path.insert(0, os.path.dirname(__file__))
from annotate_peaks import load_gtf, classify
from chip_signal import matrix_at_peaks, average_profile
from liftover import lift_peaks

HERE = os.path.dirname(os.path.abspath(__file__))
RAW, FIG = f"{HERE}/../raw", f"{HERE}/../notebook/figs"
os.makedirs(FIG, exist_ok=True)
FLANK, BINS = 3000, 120

# ---------- 峰集 ----------
def load_summits():
    rows = []
    for f in sorted(glob.glob(f"{RAW}/peaks/*summits.bed.gz")):
        d = pd.read_csv(f, sep="\t", header=None, names=["chr","start","end","name","score"])
        d["sample"] = os.path.basename(f).replace("_summits.bed.gz","")
        rows.append(d)
    return pd.concat(rows, ignore_index=True)

def merge_peaks(pk, gap=500):
    """同一染色体内相隔 < gap 的峰合并为一个区域"""
    out = []
    for c, d in pk.sort_values(["chr","start"]).groupby("chr"):
        s = d.start.values; e = d.end.values
        cs, ce = s[0], e[0]
        for i in range(1, len(s)):
            if s[i] - ce <= gap:
                ce = max(ce, e[i])
            else:
                out.append((c, cs, ce)); cs, ce = s[i], e[i]
        out.append((c, cs, ce))
    return pd.DataFrame(out, columns=["chr","start","end"])

tp63 = load_summits()
print("TP63 summits:", len(tp63), "cell lines:", tp63['sample'].nunique())
# GSE46837 的 summits 是 hg18 坐标（chr3 最大值 199.3 Mb > hg19 的 198.0 Mb），
# 而 bigWig 与 GTF 都是 hg19，必须先做 hg18 → hg19 转换，否则信号完全对不上。
tp63 = lift_peaks(tp63, f"{RAW}/hg18ToHg19.over.chain.gz")
print("after liftover (hg18→hg19):", len(tp63))
tp63_peak = merge_peaks(tp63)
print("merged TP63 regions:", len(tp63_peak))

# ---------- 7a：TP63 峰中心 ±3 kb 的信号 ----------
BW = {"TE5 TP63 ChIP": f"{RAW}/GSM4486150_TE5_Scramble_TP63_ChIP.bw",
      "TE5 TP63-KD":   f"{RAW}/GSM4486152_TE5_TP63_KD_TP63_ChIP.bw"}
BW = {k: v for k, v in BW.items() if os.path.exists(v)}
mats = {}
for name, path in BW.items():
    m = matrix_at_peaks(path, tp63_peak, flank=FLANK, bins=BINS)
    mats[name] = m
    x, mu = average_profile(m, FLANK, BINS)[:2]
    print(f"{name}: mean signal at center = {mu[BINS//2]:.2f}, "
          f"flank = {mu[:5].mean():.2f}")

if mats:
    n = len(mats)
    fig = plt.figure(figsize=(3.2*n + 1.6, 3.2))
    for i, (name, m) in enumerate(mats.items()):
        ax = fig.add_subplot(1, n, i+1)
        x, mu, lo, hi = average_profile(m, FLANK, BINS)
        ax.fill_between(x, lo, hi, color="#9ecae1", alpha=0.5, lw=0)
        ax.plot(x, mu, color="#08519c", lw=1.5)
        ax.set_title(name, fontsize=9)
        ax.set_xlabel("Distance to TP63 peak center (bp)")
        ax.set_ylabel("Mean ChIP-seq signal")
        ax.set_xlim(-FLANK, FLANK)
        ax.axvline(0, ls=":", c="grey")
    fig.tight_layout(); fig.savefig(f"{FIG}/fig7a_tp63_density.png", bbox_inches="tight")
    plt.close(fig)

    # 热图（按中心 ±500bp 信号排序）
    name, m = list(mats.items())[0]
    ctr = slice(BINS//2-10, BINS//2+10)
    order = np.argsort(-m[:, ctr].mean(axis=1))
    fig, ax = plt.subplots(figsize=(4.2, 4.2))
    im = ax.imshow(m[order], aspect="auto", cmap="Reds", interpolation="nearest",
                   extent=[-FLANK, FLANK, 0, len(m)])
    ax.set_xlabel("Distance to TP63 peak center (bp)"); ax.set_ylabel("TP63 peaks")
    ax.set_title(name, fontsize=9)
    plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    fig.tight_layout(); fig.savefig(f"{FIG}/fig7a_tp63_heatmap.png", bbox_inches="tight"); plt.close(fig)

# ---------- 7b：TP63 / STAT1 共占与分布 ----------
stat1 = pd.read_csv(f"{RAW}/../work/stat1_peaks_GSE78212.bed", sep="\t", header=None,
                    names=["chr","start","end","name"]) if os.path.exists(f"{HERE}/stat1_peaks_GSE78212.bed") \
        else pd.read_csv(f"{HERE}/../work/stat1_peaks_GSE78212.bed", sep="\t", header=None,
                         names=["chr","start","end","name"])

def overlaps(a, b):
    """返回 a 中与 b 有交叠的行索引（按染色体分组二分查找）"""
    hit = np.zeros(len(a), bool)
    for c, ga in a.groupby("chr"):
        gb = b[b.chr == c]
        if gb.empty: continue
        s = gb.start.values; e = gb.end.values
        for i, (ps, pe) in zip(ga.index, zip(ga.start.values, ga.end.values)):
            j = np.searchsorted(s, pe, side="left") - 1
            if j >= 0 and e[j] > ps:
                hit[a.index.get_loc(i)] = True
    return hit

tp63_in_stat1 = overlaps(tp63_peak, stat1)
stat1_in_tp63 = overlaps(stat1, tp63_peak)
n_tp, n_st = len(tp63_peak), len(stat1)
print(f"TP63 peaks overlapping STAT1: {tp63_in_stat1.sum()}/{n_tp}")
print(f"STAT1 peaks overlapping TP63: {stat1_in_tp63.sum()}/{n_st}")

gtf = load_gtf(f"{RAW}/genes.gtf.gz")
cat = pd.concat([
    pd.DataFrame({"set": "TP63 unique",  "cls": classify(tp63_peak[~tp63_in_stat1], gtf)}),
    pd.DataFrame({"set": "STAT1 unique", "cls": classify(stat1[~stat1_in_tp63], gtf)}),
    pd.DataFrame({"set": "Shared",       "cls": classify(tp63_peak[tp63_in_stat1], gtf)})])
tab = pd.crosstab(cat.cls, cat.set, normalize="columns") * 100
tab.to_csv(f"{HERE}/fig7b_region_distribution.csv")
print(tab.round(1))

fig, ax = plt.subplots(figsize=(4.6, 3.4))
tab.T.plot(kind="bar", stacked=True, ax=ax,
           color=["#4d4d4d", "#fdae61", "#3288bd"])
ax.set_ylabel("% of regions"); ax.set_xlabel("")
ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1, 1))
fig.tight_layout(); fig.savefig(f"{FIG}/fig7b_region_distribution.png", bbox_inches="tight"); plt.close(fig)
print("DONE")
