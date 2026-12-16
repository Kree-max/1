"""Fig. 3 复现（GSE160269）：TP63 与 CD8+ T 细胞浸润负相关
   3a CD45- 细胞 t-SNE（细胞类型 / TP63 表达）
   3b 每肿瘤 TP63 均值 vs T 细胞比例
   3c 9 高 vs 9 低 TP63 肿瘤的 T 细胞亚群 t-SNE
   3d T 细胞亚群比例对比
"""
import os, sys, numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
from load_space import read_space_matrix
from plot_style import tsne_panel
import numba_compat; numba_compat.apply()   # 修复 numba>=0.66 的 C 连续检查

HERE = os.path.dirname(os.path.abspath(__file__))
RAW, OUT, FIG = f"{HERE}/../raw", HERE, f"{HERE}/../notebook/figs"
os.makedirs(FIG, exist_ok=True)
sc.settings.verbosity = 2
sc.settings.n_jobs = 16

CELL_COLORS = {"Epithelial":"#1f77b4", "Fibroblast":"#ff7f0e", "Endothelial":"#2ca02c",
               "Myeloid":"#d62728", "Tcell":"#9467bd", "Bcell":"#8c564b",
               "Pericytes":"#e377c2", "FRC":"#7f7f7f", "Smooth muscle":"#bcbd22"}

def qc(a, min_genes=200, max_mt=10):
    a.var["mt"] = a.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None)
    return a[(a.obs.n_genes_by_counts >= min_genes) & (a.obs.pct_counts_mt < max_mt)].copy()

def embed(a, n_hvg=2000, n_pcs=20, res=0.5, tsne=True):
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=n_hvg)
    sc.pp.pca(a, n_comps=30, use_highly_variable=True)
    sc.pp.neighbors(a, n_pcs=n_pcs)
    sc.tl.leiden(a, resolution=res, key_added="leiden")
    if tsne: sc.tl.tsne(a, n_pcs=n_pcs)
    return a

# ---------------- 3a: CD45- ----------------
NEG_CACHE = f"{OUT}/cd45neg_raw.h5ad"
if os.path.exists(NEG_CACHE):
    neg = sc.read_h5ad(NEG_CACHE)
else:
    neg = read_space_matrix(f"{RAW}/GSE160269_CD45neg_UMIs.txt.gz")
    neg.write(NEG_CACHE)
meta_neg = pd.read_csv(f"{RAW}/GSE160269_CD45neg_cells.txt.gz", sep=r"\s+", index_col=0)
neg = neg[neg.obs_names.isin(meta_neg.index)].copy()
neg.obs = neg.obs.join(meta_neg)
# GSE160269 已由原作者做过细胞质控，这里沿用全部细胞（97,631 个，与原文一致）
neg.var["mt"] = neg.var_names.str.upper().str.startswith("MT-")
sc.pp.calculate_qc_metrics(neg, qc_vars=["mt"], inplace=True, percent_top=None)
print("CD45- cells:", neg.n_obs, "genes:", neg.n_vars)
neg = embed(neg, res=0.5)
neg.obs["TP63_expr"] = np.asarray(neg[:, "TP63"].X.todense()).ravel()
np.save(f"{OUT}/neg_tsne.npy", neg.obsm["X_tsne"])
neg.obs[["sample","annotated_type","TP63_expr","X_tsne-1" if False else "leiden"]].to_csv(f"{OUT}/neg_obs.csv")
neg.obs.to_csv(f"{OUT}/neg_obs_full.csv", index=False)
neg.write(f"{OUT}/cd45neg.h5ad")

tp63_mean = neg.obs.groupby("sample", observed=True)["TP63_expr"].mean().rename("TP63_mean")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
xy = neg.obsm["X_tsne"]
tsne_panel(axes[0], xy, neg.obs.annotated_type.astype(str).values, CELL_COLORS,
           title="CD45− cells (n = %d)" % neg.n_obs)
o = np.argsort(neg.obs.TP63_expr.values)
s = axes[1].scatter(xy[o,0], xy[o,1], c=neg.obs.TP63_expr.values[o], s=0.6,
                    cmap="Reds", linewidths=0, rasterized=True)
axes[1].set_xticks([]); axes[1].set_yticks([]); axes[1].set_title("TP63 expression")
for sp in axes[1].spines.values(): sp.set_visible(False)
plt.colorbar(s, ax=axes[1], fraction=0.03, pad=0.01)
fig.tight_layout(); fig.savefig(f"{FIG}/fig3a_cd45neg_tsne.png", bbox_inches="tight"); plt.close(fig)

# ---------------- 3b: TP63 vs T 细胞比例 ----------------
meta_pos = pd.read_csv(f"{RAW}/GSE160269_CD45pos_cells.txt.gz", sep=r"\s+")
frac = (meta_pos.assign(isT=meta_pos.annotated_type.eq("Tcell"))
        .groupby("sample", observed=True)["isT"].mean().rename("Tcell_frac"))
df = pd.concat([tp63_mean, frac], axis=1).dropna()
df = df[df.index.str.endswith("T")]                      # 只要 60 个肿瘤样本
r, p = stats.pearsonr(df.TP63_mean, df.Tcell_frac)
df.to_csv(f"{OUT}/fig3b_data.csv")
print(f"3b: n={len(df)} r={r:.3f} p={p:.3g}")

fig, ax = plt.subplots(figsize=(4.2, 3.8))
ax.scatter(df.TP63_mean, df.Tcell_frac, s=18, c="black", alpha=0.8)
xs = np.linspace(df.TP63_mean.min(), df.TP63_mean.max(), 100)
b, a = np.polyfit(df.TP63_mean, df.Tcell_frac, 1)
ax.plot(xs, a + b*xs, c="#1f77b4", lw=1.4)
n = len(df); tcrit = stats.t.ppf(0.975, n-2); resid = df.Tcell_frac - (a + b*df.TP63_mean)
s_err = np.sqrt(np.sum(resid**2)/(n-2))
band = tcrit * s_err * np.sqrt(1/n + (xs - df.TP63_mean.mean())**2 /
                                np.sum((df.TP63_mean - df.TP63_mean.mean())**2))
ax.fill_between(xs, a+b*xs+band, a+b*xs-band, color="#1f77b4", alpha=0.18, lw=0)
ax.set_xlabel("TP63 expression in CD45− cells"); ax.set_ylabel("T cell fraction")
ax.set_title(f"R = {r:.2f}, P = {p:.2g}, n = {n}", fontsize=9)
fig.tight_layout(); fig.savefig(f"{FIG}/fig3b_tp63_vs_tcell.png", bbox_inches="tight"); plt.close(fig)

# ---------------- 3c/3d: T 细胞亚群 ----------------
t = read_space_matrix(f"{RAW}/GSE160269_UMI_matrix_Tcell.txt.gz")
t.obs["sample"] = [c.split("-")[0] for c in t.obs_names]
t.var["mt"] = t.var_names.str.upper().str.startswith("MT-")
sc.pp.calculate_qc_metrics(t, qc_vars=["mt"], inplace=True, percent_top=None)
tumors = tp63_mean.dropna()
tumors = tumors[tumors.index.str.endswith("T")].sort_values()
k = 9
high, low = tumors.index[-k:], tumors.index[:k]
t.obs["TP63_group"] = np.where(t.obs["sample"].isin(high), "TP63-high",
                        np.where(t.obs["sample"].isin(low), "TP63-low", "other"))
t = t[t.obs.TP63_group != "other"].copy()
print("T cells high/low:", (t.obs.TP63_group=="TP63-high").sum(), (t.obs.TP63_group=="TP63-low").sum())
t = embed(t, res=0.6)
t.write(f"{OUT}/tcell_sub.h5ad")

from fig3_annotate import run as annotate_tcells
annotate_tcells(t)          # 亚群注释 + Fig. 3C/D
print("DONE")
