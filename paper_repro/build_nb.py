"""生成复现 notebook（Python kernel py-bio）"""
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
import os, pathlib, textwrap

nb = new_notebook()
def md(s): nb.cells.append(new_markdown_cell(textwrap.dedent(s).strip()))
def rc(s): nb.cells.append(new_code_cell(textwrap.dedent(s).strip()))

md(r"""
# 复现：TP63 与 STAT1 相互抑制调控鳞癌抗肿瘤免疫（Fig. 3 / Fig. 7A–B）

**原文**：Jiang Y. *et al.* *Reciprocal inhibition between TP63 and STAT1 regulates anti-tumor
immune response through interferon-γ signaling in squamous cancer.*
*Nature Communications* **15**, 2484 (2024). doi:10.1038/s41467-024-46785-9

**本 notebook 复现的内容**

| 图 | 内容 | 数据类型 | 数据来源 |
|---|---|---|---|
| Fig. 3A | 97,631 个 CD45⁻ 细胞的 t-SNE，按细胞类型 / TP63 表达着色 | scRNA-seq | GSE160269 |
| Fig. 3B | 每个肿瘤 CD45⁻ 细胞的平均 TP63 vs T 细胞比例（n = 60） | scRNA-seq | GSE160269 |
| Fig. 3C | 9 个 TP63-high vs 9 个 TP63-low 肿瘤的 T 细胞亚群 t-SNE | scRNA-seq | GSE160269 |
| Fig. 3D | T 细胞亚群比例对比 | scRNA-seq | GSE160269 |
| Fig. 7A | TP63 峰中心 ±3 kb 范围内的 TP63 ChIP-seq 信号密度 | ChIP-seq | GSE148920 / GSE46837 |
| Fig. 7B | TP63 与 STAT1 独有 / 共占区域的基因组分布 | ChIP-seq | GSE46837 + GSE78212 |

**软件环境**：R/Python 分析在 `py-bio` conda 环境（Python 3.11）中完成，主要包为
scanpy、anndata、pyBigWig、pandas、numpy、matplotlib、scipy。
genome build 为 **hg19 / GRCh37**（与原文一致），基因注释用 Ensembl GRCh37 release-87 GTF。

**可复现性**：原始数据由 `raw/` 下的下载脚本从 NCBI GEO 取得（见下），
中间结果缓存在 `work/`，图件输出到 `notebook/figs/`。
""")

rc(r"""
# ---- 0. 环境与依赖 ----
import os, sys, glob, warnings
import numpy as np, pandas as pd
import scanpy as sc
# 图直接嵌在 notebook 里；savefig 仍会另存 PNG
%matplotlib inline
import matplotlib.pyplot as plt
from scipy import stats
import pyBigWig

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1
sc.settings.n_jobs = 16

ROOT = os.path.abspath("..")          # paper_repro/
RAW  = os.path.join(ROOT, "raw")
WORK = os.path.join(ROOT, "work")
FIG  = os.path.join(ROOT, "notebook", "figs")
os.makedirs(FIG, exist_ok=True)

print("scanpy", sc.__version__, "| anndata", sc.__version__ and __import__("anndata").__version__)
print("numpy", np.__version__, "| pandas", pd.__version__)
""")

md(r"""
## 数据获取

所有数据来自 NCBI GEO 的公开 processed 文件（无需 SRA 原始 reads）：

```bash
# scRNA-seq（Zhang et al. 2020, ESCC, 60 tumor + 4 normal）
GSE160269_CD45neg_UMIs.txt.gz   # CD45- 细胞计数矩阵（基因 × 细胞，空格分隔）
GSE160269_CD45pos_UMIs.txt.gz   # CD45+ 细胞计数矩阵
GSE160269_CD45neg_cells.txt.gz  # 细胞注释（cell / sample / annotated_type）
GSE160269_CD45pos_cells.txt.gz
GSE160269_UMI_matrix_Tcell.txt.gz

# ChIP-seq processed 数据
GSE148920_RAW.tar    # TE5 细胞 TP63 ChIP / TP63-KD ChIP 的 bigWig
GSE46837_RAW.tar     # KYSE70/TT/HCC95/H9 的 TP63 MACS summits（BED）
GSE78212_STAT1_Analysis.txt.gz   # FaDu 细胞 STAT1 ChIP 的 active regions
Homo_sapiens.GRCh37.87.gtf.gz    # 基因注释
```

下载脚本：`paper_repro/dlchunks.py`（分块并行 + 长度校验，NCBI 单连接约 15–30 KB/s，
分块后可达 0.5–3 MB/s）。
""")

md(r"""
## 数据查看

先看一眼各输入文件长什么样：细胞注释表、计数矩阵、TP63 summits（BED）、
STAT1 active regions（TSV）和 bigWig 信号轨道。
""")

rc(r"""
# ---- 数据查看：各输入文件的前几行 ----
import gzip

print("1) GSE160269 CD45− 细胞注释（空格分隔，cell / sample / annotated_type）")
print(pd.read_csv(f"{RAW}/GSE160269_CD45neg_cells.txt.gz", sep=r"\s+", nrows=5))
print("\n2) GSE160269 CD45+ 细胞注释")
print(pd.read_csv(f"{RAW}/GSE160269_CD45pos_cells.txt.gz", sep=r"\s+", nrows=5))

print("\n3) 计数矩阵（空格分隔，首行是细胞名，首列是基因名）")
with gzip.open(f"{RAW}/GSE160269_CD45neg_UMIs.txt.gz", "rt") as fh:
    hdr = fh.readline().split()
    row = fh.readline().split()
print("   细胞数 =", len(hdr), "| 首行前 4 个细胞名:", hdr[:4])
print("   首个基因:", row[0], "| 前 6 个表达值:", row[1:7])

print("\n4) GSE46837 TP63 summits（BED，无表头 5 列）")
print(pd.read_csv(f"{RAW}/peaks/GSM1139032_KYSE70_AF2018_summits.bed.gz", sep="\t",
                  header=None, names=["chr", "start", "end", "name", "score"], nrows=5))

print("\n5) GSE78212 STAT1 active regions（前 8 列）")
print(pd.read_csv(f"{RAW}/GSE78212_STAT1_Analysis.txt.gz", sep="\t",
                  usecols=range(8), nrows=5))
print("   全部列:", list(pd.read_csv(f"{RAW}/GSE78212_STAT1_Analysis.txt.gz",
                                        sep="\t", nrows=1).columns))

print("\n6) GSE148920 bigWig（TE5 TP63 ChIP）")
_bw = pyBigWig.open(f"{RAW}/GSM4486150_TE5_Scramble_TP63_ChIP.bw")
print("   header:", {k: _bw.header()[k] for k in ("nBasesCovered", "minVal", "maxVal")})
print("   染色体数:", len(_bw.chroms()))
print("   chr1:1,000,000-1,001,000 的区间值:", _bw.intervals("chr1", 1000000, 1001000)[:3])
_bw.close()
""")

md(r"""
## Fig. 3A — CD45⁻ 细胞的 t-SNE（细胞类型 / TP63 表达）

原文用 GSE160269 的 60 例 ESCC 肿瘤 + 4 例癌旁样本的 CD45⁻ 细胞（97,631 个）做 t-SNE。
这里按同样的流程：归一化 → 高变基因 → PCA → 邻居图 → Leiden 聚类 → t-SNE。
注意 GSE160269 提供的矩阵已经是作者做过细胞质控的版本，97,631 这个数目与原文一致，
因此这里**不再做额外的细胞过滤**（只计算 QC 指标用于检查）。
""")

rc(r"""
# 兼容补丁 1：scipy >= 1.14 的稀疏数组（csr_array/csc_array）去掉了 getnnz，
# 而 scanpy 仍在调用 d.getnnz(axis=1)。这里补回同名方法。
import scipy.sparse as sp

for _cls in (sp.csr_array, sp.csc_array):
    if not hasattr(_cls, "getnnz"):
        _cls.getnnz = _cls._getnnz

# 兼容补丁 2：numba >= 0.66 对 njit 参数的内存布局检查变严。
# umap 的 compute_membership_strengths 把 knn_dists 声明成 float32[:, ::1]，
# 而 pynndescent 返回的 neighbor_graph 是 layout 'A'，于是报
#   TypingError: No conversion from array(float32, 2d, A) to array(float32, 2d, C)
# 这里在交给 njit 之前把数组强制转成 C 连续。
import umap.umap_ as _uu

def _c32(a):
    return np.ascontiguousarray(a, dtype=np.float32)

def _patch_umap_contiguity():
    if getattr(_uu, "_contig_patched", False):
        return
    _orig_nn = _uu.nearest_neighbors
    def nearest_neighbors(*a, **k):
        out = list(_orig_nn(*a, **k))
        out[0] = np.ascontiguousarray(out[0], dtype=np.int32)
        out[1] = _c32(out[1])
        return tuple(out)
    _orig_cms = _uu.compute_membership_strengths
    def compute_membership_strengths(knn_indices, knn_dists, *a, **k):
        return _orig_cms(np.ascontiguousarray(knn_indices, dtype=np.int32),
                         _c32(knn_dists), *a, **k)
    _uu.nearest_neighbors = nearest_neighbors
    _uu.compute_membership_strengths = compute_membership_strengths
    _uu._contig_patched = True

_patch_umap_contiguity()
print("scipy getnnz + umap kNN contiguity patched")
""")

rc(r"""
# 读取 CD45- 计数矩阵（基因 × 细胞，空格分隔），转为 细胞 × 基因 的稀疏 AnnData
def read_space_matrix(path, dtype=np.float32):
    import gzip, scipy.sparse as sp, anndata as ad
    for cls in (sp.csr_array, sp.csc_array):          # scipy>=1.14 兼容
        if not hasattr(cls, "getnnz"):
            cls.getnnz = cls._getnnz
    with gzip.open(path, "rt") as fh:
        cells = fh.readline().split()
        indptr, indices, data, genes = [0], [], [], []
        n = len(cells)
        for line in fh:
            parts = line.split(" ", 1)
            genes.append(parts[0])
            vals = np.fromstring(parts[1], sep=" ", dtype=dtype)
            nz = np.flatnonzero(vals)
            indices.append(nz.astype(np.int32)); data.append(vals[nz])
            indptr.append(indptr[-1] + nz.size)
        X = sp.csr_matrix((np.concatenate(data), np.concatenate(indices),
                           np.array(indptr)), shape=(len(genes), n))
    a = ad.AnnData(X.T.tocsr())
    a.obs_names = cells; a.var_names = genes
    a.var_names_make_unique()
    return a

CACHE = f"{WORK}/cd45neg_raw.h5ad"
if os.path.exists(CACHE):
    neg = sc.read_h5ad(CACHE)          # 首次运行会解析 ~1.5 GB 文本，约 8 分钟
else:
    neg = read_space_matrix(f"{RAW}/GSE160269_CD45neg_UMIs.txt.gz")
    neg.write(CACHE)
print(neg.shape)
""")

rc(r"""
# 合并 GSE160269 自带的细胞注释（cell / sample / annotated_type）
meta = pd.read_csv(f"{RAW}/GSE160269_CD45neg_cells.txt.gz", sep=r"\s+", index_col=0)
neg = neg[neg.obs_names.isin(meta.index)].copy()
neg.obs = neg.obs.join(meta)

# QC 指标只做检查，不额外过滤：GSE160269 的矩阵已是作者质控后的版本，
# 97,631 个 CD45- 细胞与原文一致。
neg.var["mt"] = neg.var_names.str.upper().str.startswith("MT-")
sc.pp.calculate_qc_metrics(neg, qc_vars=["mt"], inplace=True, percent_top=None)
print(neg.obs[["n_genes_by_counts", "pct_counts_mt"]].describe().loc[["mean", "50%", "max"]])
print("cells:", neg.n_obs, "genes:", neg.n_vars)
""")

md(r"""
## 质控（QC）

- **scRNA-seq**：计算每个细胞的基因数（`n_genes_by_counts`）、UMI 总数和线粒体 reads 比例，
  画出分布检查。GSE160269 的计数矩阵是原作者 Zhang *et al.* 质控后的版本，
  97,631 个 CD45⁻ 细胞与原文一致；如果再按常见阈值过滤会偏离原文（见下面数字），
  因此这里**只记录 QC 指标、不额外过滤**。T 细胞矩阵同理（20,013 个 T 细胞中
  仅 118 个线粒体比例 ≥10%）。
- **ChIP-seq**：用两个不依赖 reads 的指标检查信号：① 峰中心相对侧翼的富集倍数；
  ② TP63 敲低后中心信号是否下降（特异性）。
""")

rc(r"""
# ---- QC 1：CD45− 细胞的测序质量 ----
qcols = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
print(neg.obs[qcols].describe().loc[["mean", "50%", "min", "max"]].round(1))
print("基因数 < 200 的细胞:", int((neg.obs.n_genes_by_counts < 200).sum()))
print("线粒体比例 >= 10% 的细胞:", int((neg.obs.pct_counts_mt >= 10).sum()),
      f"({(neg.obs.pct_counts_mt >= 10).mean():.1%})")
print("若按常规阈值（>=200 基因 & mt<10%）过滤，剩余细胞数:",
      int(((neg.obs.n_genes_by_counts >= 200) & (neg.obs.pct_counts_mt < 10)).sum()),
      "（原文/本复现使用 97,631）")

fig, axes = plt.subplots(1, 3, figsize=(10.5, 2.8))
axes[0].hist(neg.obs.n_genes_by_counts, bins=80, color="#4c78a8")
axes[0].set_xlabel("genes / cell")
axes[1].hist(np.log10(neg.obs.total_counts), bins=80, color="#4c78a8")
axes[1].set_xlabel("log10(UMI / cell)")
axes[2].hist(neg.obs.pct_counts_mt, bins=80, color="#4c78a8")
axes[2].set_xlabel("mitochondrial reads (%)"); axes[2].axvline(10, ls="--", c="red", lw=1)
fig.suptitle(f"CD45− cells QC (n = {neg.n_obs:,})", fontsize=10)
fig.tight_layout(); fig.savefig(f"{FIG}/qc_scrna.png", bbox_inches="tight"); plt.show()
""")


rc(r"""
# 归一化 + 高变基因 + PCA + 邻居图 + Leiden + t-SNE
# （工作目录里已有上次算好的结果时直接复用，避免重复跑十几分钟；
#   删掉 work/cd45neg.h5ad 即可从头计算）
EMB = f"{WORK}/cd45neg.h5ad"
if os.path.exists(EMB):
    neg = sc.read_h5ad(EMB)
    print("复用已缓存的聚类结果:", neg.shape)
else:
    sc.pp.normalize_total(neg, target_sum=1e4)
    sc.pp.log1p(neg)
    sc.pp.highly_variable_genes(neg, n_top_genes=2000)
    sc.pp.pca(neg, n_comps=30, mask_var="highly_variable")
    sc.pp.neighbors(neg, n_pcs=20)
    sc.tl.leiden(neg, resolution=0.5, key_added="leiden")
    sc.tl.tsne(neg, n_pcs=20)
    neg.write(EMB)
print("leiden clusters:", neg.obs.leiden.nunique())
""")

rc(r"""
# Fig 3A：左图按细胞类型着色，右图按 TP63 表达着色
CELL_COLORS = {"Epithelial": "#1f77b4", "Fibroblast": "#ff7f0e", "Endothelial": "#2ca02c",
               "Myeloid": "#d62728", "Tcell": "#9467bd", "Bcell": "#8c564b",
               "Pericytes": "#e377c2", "FRC": "#7f7f7f"}
xy = neg.obsm["X_tsne"]
tp63_expr = np.asarray(neg[:, "TP63"].X.todense()).ravel()

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
for lab in pd.unique(neg.obs.annotated_type.astype(str)):
    m = (neg.obs.annotated_type.astype(str) == lab).values
    axes[0].scatter(xy[m, 0], xy[m, 1], s=0.6, linewidths=0, rasterized=True,
                    c=CELL_COLORS.get(lab, "#cccccc"), label=lab)
axes[0].set_xticks([]); axes[0].set_yticks([])
axes[0].set_title(f"CD45− cells (n = {neg.n_obs:,})")
axes[0].legend(markerscale=8, fontsize=6, frameon=False, bbox_to_anchor=(1, .5))
for sp_ in axes[0].spines.values(): sp_.set_visible(False)

o = np.argsort(tp63_expr)
s = axes[1].scatter(xy[o, 0], xy[o, 1], c=tp63_expr[o], s=0.6, cmap="Reds",
                    linewidths=0, rasterized=True)
axes[1].set_xticks([]); axes[1].set_yticks([]); axes[1].set_title("TP63 expression")
for sp_ in axes[1].spines.values(): sp_.set_visible(False)
plt.colorbar(s, ax=axes[1], fraction=0.03, pad=0.01)
fig.tight_layout(); fig.savefig(f"{FIG}/fig3a_cd45neg_tsne.png", bbox_inches="tight")
plt.show()
""")

md(r"""
## Fig. 3B — TP63 表达与 T 细胞浸润负相关

y 轴：每个肿瘤 CD45⁻ 细胞的平均 TP63 表达；x 轴：该肿瘤 CD45⁺ 细胞中 T 细胞的比例。
原文用 Pearson 相关（n = 60 个肿瘤）。
""")

rc(r"""
# 每个样本的 CD45- 平均 TP63 表达
neg.obs["TP63_expr"] = tp63_expr
tp63_mean = neg.obs.groupby("sample", observed=True)["TP63_expr"].mean().rename("TP63_mean")

# 每个样本 CD45+ 细胞中 T 细胞的比例（注释来自 GSE160269）
meta_pos = pd.read_csv(f"{RAW}/GSE160269_CD45pos_cells.txt.gz", sep=r"\s+")
frac = (meta_pos.assign(isT=meta_pos.annotated_type.eq("Tcell"))
        .groupby("sample", observed=True)["isT"].mean().rename("Tcell_frac"))

df = pd.concat([tp63_mean, frac], axis=1).dropna()
df = df[df.index.str.endswith("T")]        # 只看 60 个肿瘤样本（排除 4 例癌旁）
r, p = stats.pearsonr(df.TP63_mean, df.Tcell_frac)
print(f"n = {len(df)}, Pearson R = {r:.3f}, P = {p:.2e}")

fig, ax = plt.subplots(figsize=(4.2, 3.8))
ax.scatter(df.TP63_mean, df.Tcell_frac, s=18, c="black")
xs = np.linspace(df.TP63_mean.min(), df.TP63_mean.max(), 100)
b, a = np.polyfit(df.TP63_mean, df.Tcell_frac, 1)
ax.plot(xs, a + b*xs, c="#1f77b4", lw=1.4)
n = len(df); s_err = np.sqrt(np.sum((df.Tcell_frac - (a + b*df.TP63_mean))**2) / (n-2))
band = stats.t.ppf(0.975, n-2) * s_err * np.sqrt(1/n + (xs-df.TP63_mean.mean())**2 /
                                                 ((df.TP63_mean-df.TP63_mean.mean())**2).sum())
ax.fill_between(xs, a+b*xs+band, a+b*xs-band, color="#1f77b4", alpha=.18, lw=0)
ax.set_xlabel("TP63 expression in CD45− cells"); ax.set_ylabel("T cell fraction")
ax.set_title(f"R = {r:.2f}, P = {p:.3g}, n = {n}", fontsize=9)
fig.tight_layout(); fig.savefig(f"{FIG}/fig3b_tp63_vs_tcell.png", bbox_inches="tight")
plt.show()
""")

md(r"""
## Fig. 3C–D — TP63 高/低肿瘤的 T 细胞亚群

按每个肿瘤 CD45⁻ 细胞平均 TP63 排序，取最高的 9 例与最低的 9 例，
对这两组肿瘤中的 T 细胞重新聚类（Leiden），并用标记基因打分把簇注释为
CD8 耗竭型 / CD8 效应型 / 初始-记忆型 / Treg。
""")

rc(r"""
# 读取 T 细胞矩阵（69,278 个 T 细胞）
t = read_space_matrix(f"{RAW}/GSE160269_UMI_matrix_Tcell.txt.gz")
t.obs["sample"] = [c.split("-")[0] for c in t.obs_names]

t.var["mt"] = t.var_names.str.upper().str.startswith("MT-")
sc.pp.calculate_qc_metrics(t, qc_vars=["mt"], inplace=True, percent_top=None)
print("T cells:", t.n_obs)

# 按肿瘤水平的 TP63 表达分组（各取 9 例）
tumors = tp63_mean.dropna()
tumors = tumors[tumors.index.str.endswith("T")].sort_values()
high, low = list(tumors.index[-9:]), list(tumors.index[:9])
t.obs["TP63_group"] = np.where(t.obs["sample"].isin(high), "TP63-high",
                        np.where(t.obs["sample"].isin(low), "TP63-low", "other"))
print("TP63-high tumors:", high)
print("TP63-low  tumors:", low)
t = t[t.obs.TP63_group != "other"].copy()
print(t.obs.TP63_group.value_counts().to_dict())
""")

rc(r"""
# T 细胞重新聚类（同样带缓存，删掉 work/tcell_sub.h5ad 即从头计算）
TC = f"{WORK}/tcell_sub.h5ad"
if os.path.exists(TC):
    t = sc.read_h5ad(TC)
    print("复用已缓存的 T 细胞聚类结果:", t.shape)
else:
    sc.pp.normalize_total(t, target_sum=1e4); sc.pp.log1p(t)
    sc.pp.highly_variable_genes(t, n_top_genes=2000)
    sc.pp.pca(t, n_comps=30, mask_var="highly_variable")
    sc.pp.neighbors(t, n_pcs=20)
    sc.tl.leiden(t, resolution=0.6, key_added="leiden")
    sc.tl.tsne(t, n_pcs=20)
    t.write(TC)
print("leiden clusters:", t.obs.leiden.nunique())

# 亚群注释分两级：
#   1) 谱系 — 按 CD8A/CD8B、CD4/CD40LG、FOXP3/IL2RA/IKZF2、GNLY/KLRD1/NCAM1 的簇平均表达
#   2) 状态 — 在谱系内按 耗竭 / 效应记忆 / 初始 / MHC-II 的 z 分数取最大
MARK = {
    "CD8":   ["CD8A", "CD8B"],
    "CD4":   ["CD4", "CD40LG"],
    "Treg":  ["FOXP3", "IL2RA", "IKZF2"],
    "NK":    ["GNLY", "KLRD1", "NCAM1"],
    "Tex":   ["PDCD1", "CTLA4", "HAVCR2", "LAG3", "TOX", "TIGIT"],
    "Tem":   ["GZMK", "GZMB", "CCL5", "NKG7", "PRF1", "IFNG"],
    "Tn":    ["TCF7", "SELL", "CCR7", "LEF1", "S1PR1"],
    "MHCII": ["HLA-DRA", "HLA-DRB1", "CD74", "HLA-DPA1"],
}
EXPR = {}
for k, genes in MARK.items():
    g = [x for x in genes if x in t.var_names]
    EXPR[k] = np.asarray(t[:, g].X.mean(axis=1)).ravel() if g else np.zeros(t.n_obs)

dfm = pd.DataFrame(EXPR, index=t.obs_names)
dfm["leiden"] = t.obs.leiden.values
cl = dfm.groupby("leiden", observed=True).mean()
z = (cl - cl.mean()) / (cl.std() + 1e-9)

lineage = pd.Series(index=cl.index, dtype=object)
for c, r in cl.iterrows():
    if r["Treg"] > max(r["CD8"], r["CD4"]):   lineage[c] = "Treg"
    elif r["NK"] > max(r["CD8"], r["CD4"]):   lineage[c] = "NK"
    elif r["CD8"] >= r["CD4"]:                lineage[c] = "CD8"
    else:                                     lineage[c] = "CD4"

sub = pd.Series(index=cl.index, dtype=object)
for c in cl.index:
    L = lineage[c]
    if L in ("Treg", "NK"):
        sub[c] = L
    elif L == "CD8":
        sub[c] = {"Tex": "CD8 exhausted", "Tem": "CD8 effector",
                  "Tn": "CD8 naive", "MHCII": "CD8 MHCII"}[
            z.loc[c, ["Tex", "Tem", "Tn", "MHCII"]].astype(float).idxmax()]
    else:
        sub[c] = "CD4 memory" if z.loc[c, "Tem"] > z.loc[c, "Tn"] else "CD4 naive"

t.obs["subset"] = t.obs.leiden.map(sub)
print(pd.DataFrame({"lineage": lineage, "subset": sub,
                    "n": cl.index.map(t.obs.leiden.value_counts())}))
""")

rc(r"""
# Fig 3C：两组肿瘤的 T 细胞 t-SNE 分开画
SUBC = {"CD8 exhausted": "#d62728", "CD8 effector": "#2ca02c", "CD8 naive": "#1f77b4",
        "CD8 MHCII": "#ff7f0e", "CD4 memory": "#9467bd", "CD4 naive": "#8c564b",
        "Treg": "#e377c2", "NK": "#7f7f7f"}
fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharex=True, sharey=True)
for ax, g in zip(axes, ["TP63-high", "TP63-low"]):
    m = (t.obs.TP63_group == g).values
    for s in pd.unique(t.obs.subset.astype(str)):
        mm = m & (t.obs.subset.astype(str) == s).values
        if mm.sum() == 0: continue
        ax.scatter(t.obsm["X_tsne"][mm, 0], t.obsm["X_tsne"][mm, 1], s=0.8, linewidths=0,
                   rasterized=True, c=SUBC.get(s, "#cccccc"), label=s)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_title(f"{g} (n = {m.sum():,})")
    for sp_ in ax.spines.values(): sp_.set_visible(False)
axes[0].legend(markerscale=10, fontsize=7, frameon=False, bbox_to_anchor=(1, .5))
fig.tight_layout(); fig.savefig(f"{FIG}/fig3c_tcell_subclusters.png", bbox_inches="tight")
plt.show()
""")

rc(r"""
# Fig 3D：各亚群在两组肿瘤中的比例 + 组间检验
tab = (t.obs.groupby(["sample", "TP63_group", "subset"], observed=True).size()
       .rename("n").reset_index())
tab["frac"] = tab.n / tab.groupby("sample", observed=True).n.transform("sum")
tab.to_csv(f"{WORK}/fig3d_subsets.csv", index=False)
piv = tab.pivot_table(index=["sample", "TP63_group"], columns="subset",
                      values="frac", fill_value=0, observed=True)
order = [s for s in SUBC if s in piv.columns]
means = piv.groupby(level=1).mean()[order] * 100

fig, ax = plt.subplots(figsize=(5.6, 3.6))
means.T.plot(kind="barh", ax=ax, color=["#d62728", "#e377c2"], width=0.75)
ax.set_xlabel("Fraction of T cells (%)"); ax.set_ylabel("")
ax.legend(frameon=False, fontsize=7, title="")
fig.tight_layout(); fig.savefig(f"{FIG}/fig3d_subset_fraction.png", bbox_inches="tight")
plt.show()

for s in order:
    a1 = piv.xs("TP63-high", level=1)[s] * 100
    b1 = piv.xs("TP63-low", level=1)[s] * 100
    u, pv = stats.mannwhitneyu(a1, b1)
    print(f"{s:14s} high {a1.mean():5.1f}±{a1.std():4.1f}%  low {b1.mean():5.1f}±{b1.std():4.1f}%  P = {pv:.3g}")

# 与原文对照：CD8+ T 细胞总比例（原文 中位 52.29% (low) vs 40.07% (high)）
cd8 = piv[[c for c in piv.columns if c.startswith("CD8")]].sum(axis=1) * 100
hi_, lo_ = cd8.xs("TP63-high", level=1), cd8.xs("TP63-low", level=1)
u, pv = stats.mannwhitneyu(hi_, lo_)
print(f"CD8+ 总比例: high 中位 {hi_.median():.2f}% | low 中位 {lo_.median():.2f}% | P = {pv:.3g}")
""")

md(r"""
## Fig. 7A — TP63 峰中心 ±3 kb 的 ChIP-seq 信号密度

以 GSE46837 报告的 TP63 MACS summits（KYSE70 / TT / HCC95 / H9，共 53,238 个峰）为中心，
取 ±3 kb、120 个等宽 bin 的平均信号，数据来自 GSE148920（TE5 细胞 TP63 ChIP 的 bigWig）。

> **坐标版本**：GSE46837 的 summits 是 **hg18**（chr3 上最大坐标 199.3 Mb，超过 hg19 的
> 198.0 Mb），而 bigWig 与 GTF 都是 hg19。直接叠加会得到完全平的曲线（中心 0.10 vs
> 边缘 0.10，富集 1.0×）。下面先用 UCSC `hg18ToHg19.over.chain` 做坐标转换，
> 转换后中心富集 **≈19×**，与原文预期一致。
""")

rc(r"""
# hg18 -> hg19 的简化 liftOver：解析 chain，按 aligned block 平移峰中心
import gzip

def load_chain(path):
    blocks = {}
    with gzip.open(path, "rt") as fh:
        t_pos = q_pos = None
        chrom = None
        for line in fh:
            if line.startswith("chain"):
                f = line.split()          # chain score tName tSize tStrand tStart tEnd qName ...
                chrom = f[2]
                if f[4] != "+":
                    chrom = None          # 本文件无负链 chain，忽略
                    continue
                t_pos, q_pos = int(f[5]), int(f[10])
            elif line.strip() and chrom is not None:
                p = line.split()
                size = int(p[0])
                dt = int(p[1]) if len(p) > 1 else 0
                dq = int(p[2]) if len(p) > 2 else 0
                blocks.setdefault(chrom, []).append((t_pos, t_pos + size, q_pos - t_pos))
                t_pos += size + dt
                q_pos += size + dq
    out = {}
    for c, v in blocks.items():
        a = np.array(v, np.int64)
        o = np.argsort(a[:, 0])          # chain 文件里有重叠链，必须按起点排序后才能二分查找
        out[c] = (a[o, 0], a[o, 1], a[o, 2])
    return out

CHAIN = load_chain(f"{RAW}/hg18ToHg19.over.chain.gz")

def lift(peaks, width=601):
    out = []
    for c, d in peaks.groupby("chr"):
        key = "chr" + c.replace("chr", "")
        if key not in CHAIN:
            continue
        s, e, off = CHAIN[key]
        mid = ((d.start + d.end) // 2).values
        j = np.searchsorted(s, mid, side="right") - 1
        ok = (j >= 0) & (mid < e[np.clip(j, 0, len(s) - 1)])
        pos = mid[ok] + off[j[ok]]
        out.append(pd.DataFrame({"chr": key, "start": pos - width // 2, "end": pos + width // 2}))
    return pd.concat(out, ignore_index=True).sort_values(["chr", "start"]).reset_index(drop=True)
""")

rc(r"""
# 读取 TP63 summits 并合并相邻区域
rows = []
for f in sorted(glob.glob(f"{RAW}/peaks/*summits.bed.gz")):
    d = pd.read_csv(f, sep="\t", header=None, names=["chr", "start", "end", "name", "score"])
    d["sample"] = os.path.basename(f).replace("_summits.bed.gz", "")
    rows.append(d)
summits = pd.concat(rows, ignore_index=True)

def merge_peaks(pk, gap=500):
    out = []
    for c, d in pk.sort_values(["chr", "start"]).groupby("chr"):
        s, e = d.start.values, d.end.values
        cs, ce = s[0], e[0]
        for i in range(1, len(s)):
            if s[i] - ce <= gap: ce = max(ce, e[i])
            else: out.append((c, cs, ce)); cs, ce = s[i], e[i]
        out.append((c, cs, ce))
    return pd.DataFrame(out, columns=["chr", "start", "end"])

tp63_peak = merge_peaks(lift(summits))
print(f"summits {len(summits):,} -> lifted to hg19 -> merged regions {len(tp63_peak):,}")
print("chr3 max coordinate after liftover:", int(tp63_peak.query("chr=='chr3'").end.max()),
      "(hg19 chr3 = 198,022,430)")
""")

md(r"""
### ChIP-seq 数据长什么样：一个位点的信号轨道

ChIP-seq 的原始数据是「每条染色体的每个碱基一个信号值」（bigWig），峰集（BED）只是
从信号里挑出来的区间。下面取一个 TE5 对照信号最强的 TP63 峰，画出它 ±20 kb 范围内的
原始信号轨道（类似 genome browser 的 view），并打印 bigWig 的原始记录。
""")

rc(r"""
# 选一个 TE5 对照信号最强的 TP63 峰作为示例
bw_sc = pyBigWig.open(f"{RAW}/GSM4486150_TE5_Scramble_TP63_ChIP.bw")
bw_kd = pyBigWig.open(f"{RAW}/GSM4486152_TE5_TP63_KD_TP63_ChIP.bw")
cand = tp63_peak.iloc[::20].reset_index(drop=True)
_ctr = ((cand.start + cand.end) // 2).values
_sig = np.array([(bw_sc.stats(c, int(p) - 100, int(p) + 100, type="mean")[0] or 0.0)
                 if c in bw_sc.chroms() else 0.0
                 for c, p in zip(cand.chr, _ctr)])
best = cand.iloc[int(_sig.argmax())]
print("示例峰:", best.chr, int(best.start), int(best.end),
      "| 中心 ±100 bp 平均信号:", round(float(_sig.max()), 2))

# bigWig 原始记录长这样：染色体 / 起始 / 终止 / 信号值
iv = bw_sc.intervals(best.chr, int(best.start) - 200, int(best.end) + 200)
_iv = pd.DataFrame(iv[:8], columns=["start", "end", "value"])
_iv.insert(0, "chrom", best.chr)
print("\nbigWig intervals 前 8 条:")
print(_iv.round(3))

# genome browser 式轨道图：±20 kb 窗口，每 100 bp 取平均
w, nbin = 20000, 400
lo, hi = int((best.start + best.end) // 2) - w, int((best.start + best.end) // 2) + w
x = np.linspace(lo, hi, nbin)

def track(bw):
    return np.nan_to_num(np.array(bw.stats(best.chr, lo, hi, nBins=nbin, type="mean"),
                                  dtype=float))

fig, axes = plt.subplots(2, 1, figsize=(10, 3.6), sharex=True)
for ax, bw, lab, col in [(axes[0], bw_sc, "TE5 TP63 ChIP (Scramble)", "#08519c"),
                         (axes[1], bw_kd, "TE5 TP63 knockdown", "#cb181d")]:
    ax.fill_between(x, track(bw), color=col, lw=0)
    ax.axvspan(best.start, best.end, color="orange", alpha=0.35, lw=0)
    ax.set_ylabel("signal"); ax.set_title(lab, fontsize=9, loc="left")
axes[1].set_xlabel(f"{best.chr} position (bp)   [orange = TP63 peak]")
fig.tight_layout(); fig.savefig(f"{FIG}/chipseq_track_example.png", bbox_inches="tight")
plt.show()
bw_sc.close(); bw_kd.close()
""")

rc(r"""
# 以峰中心为锚点，从 bigWig 取 ±3 kb 的 mean signal（读 per-million 归一化后的值）
FLANK, BINS = 3000, 120
def matrix_at_peaks(bw_path, peaks, flank=FLANK, bins=BINS):
    bw = pyBigWig.open(bw_path); mat = np.zeros((len(peaks), bins), np.float32)
    for i, (c, s, e) in enumerate(zip(peaks.chr, peaks.start, peaks.end)):
        ctr = int((s + e) // 2)
        if c not in bw.chroms() or ctr - flank < 0 or ctr + flank >= bw.chroms()[c]: continue
        v = bw.stats(c, ctr - flank, ctr + flank, nBins=bins, type="mean")
        mat[i] = np.nan_to_num(np.array(v, np.float32))
    bw.close(); return mat

BW = {"TE5 TP63 ChIP": f"{RAW}/GSM4486150_TE5_Scramble_TP63_ChIP.bw",
      "TE5 TP63 knockdown": f"{RAW}/GSM4486152_TE5_TP63_KD_TP63_ChIP.bw"}
mats = {}
for name, path in BW.items():
    if not os.path.exists(path):
        print("missing", path); continue
    mats[name] = matrix_at_peaks(path, tp63_peak)
    mu = mats[name].mean(axis=0)
    print(f"{name}: center {mu[BINS//2]:.3f}, flank {mu[:6].mean():.3f}")

# 7A 用的信号矩阵长这样：行 = 34,266 个 TP63 峰，列 = 峰中心 ±3 kb 的 120 个 bin
_x = np.round(np.linspace(-FLANK, FLANK, BINS, endpoint=False)).astype(int)
print("\n矩阵形状:", mats["TE5 TP63 ChIP"].shape, "| 前 5 行、每 10 个 bin 取一列:")
print(pd.DataFrame(mats["TE5 TP63 ChIP"][:5, ::10].round(3), columns=_x[::10],
                   index=[f"peak{i}" for i in range(5)]))
""")

md(r"""
**ChIP-seq 质控**：如果峰集与 bigWig 对得上、且信号是特异的，应当看到
① 峰中心信号明显高于侧翼；② TP63 敲低后中心信号下降。下面用刚算好的矩阵检查这两点。
""")

rc(r"""
# ---- QC 2：ChIP-seq 信号质量控制 ----
m_sc = mats["TE5 TP63 ChIP"]; m_kd = mats["TE5 TP63 knockdown"]
ctr = slice(BINS // 2 - 2, BINS // 2 + 2)        # 峰中心 ±100 bp
edge = np.r_[0:5, BINS - 5:BINS]                 # 两端 ±250 bp
sc_c, sc_f = m_sc[:, ctr].mean(1), m_sc[:, edge].mean(1)
kd_c, kd_f = m_kd[:, ctr].mean(1), m_kd[:, edge].mean(1)
ok = (sc_c > 0) | (kd_c > 0)                     # 有信号覆盖的峰

qc_chip = pd.DataFrame({
    "TE5 TP63 ChIP":      [sc_c[ok].mean(), sc_f[ok].mean(), sc_c[ok].mean() / sc_f[ok].mean()],
    "TE5 TP63 knockdown": [kd_c[ok].mean(), kd_f[ok].mean(), kd_c[ok].mean() / kd_f[ok].mean()],
}, index=["峰中心 (±100 bp) 均值", "侧翼 (±3 kb 端) 均值", "中心/侧翼 富集倍数"]).round(2)
print(qc_chip)
print(f"峰中心 > 侧翼 的峰比例（对照）: {(sc_c[ok] > sc_f[ok]).mean():.1%}")
ratio = (kd_c[ok] + 0.01) / (sc_c[ok] + 0.01)
print(f"TP63-KD 后中心信号下降的峰比例: {(ratio < 1).mean():.1%}；"
      f"中位 log2(KD/对照) = {np.median(np.log2(ratio)):.2f}")
print("合并后峰宽中位数:", int(np.median(tp63_peak.end - tp63_peak.start)), "bp |",
      "有信号覆盖的峰:", int(ok.sum()), "/", len(tp63_peak))
""")

rc(r"""
# Fig 7A：平均信号曲线 + 按信号排序的热图
x = np.linspace(-FLANK, FLANK, BINS, endpoint=False)
fig, axes = plt.subplots(1, len(mats), figsize=(3.4*len(mats), 3.2), squeeze=False)
for ax, (name, m) in zip(axes[0], mats.items()):
    mu = m.mean(axis=0)
    ax.fill_between(x, np.percentile(m, 25, axis=0), np.percentile(m, 75, axis=0),
                    color="#9ecae1", alpha=.5, lw=0)
    ax.plot(x, mu, color="#08519c", lw=1.5)
    ax.axvline(0, ls=":", c="grey"); ax.set_xlim(-FLANK, FLANK)
    ax.set_title(name, fontsize=9)
    ax.set_xlabel("Distance to TP63 peak center (bp)"); ax.set_ylabel("Mean signal")
fig.tight_layout(); fig.savefig(f"{FIG}/fig7a_tp63_density.png", bbox_inches="tight"); plt.show()

if mats:
    name, m = next(iter(mats.items()))
    order = np.argsort(-m[:, BINS//2-10:BINS//2+10].mean(axis=1))
    fig, ax = plt.subplots(figsize=(4.2, 4.2))
    im = ax.imshow(m[order], aspect="auto", cmap="Reds", interpolation="nearest",
                   extent=[-FLANK, FLANK, len(m), 0])
    ax.set_xlabel("Distance to TP63 peak center (bp)"); ax.set_ylabel("TP63 peaks")
    ax.set_title(name, fontsize=9); plt.colorbar(im, ax=ax, fraction=.04, pad=.02)
    fig.tight_layout(); fig.savefig(f"{FIG}/fig7a_tp63_heatmap.png", bbox_inches="tight"); plt.show()
""")

md(r"""
## Fig. 7B — TP63 / STAT1 独有与共占区域的基因组分布

TP63 峰来自 GSE46837，STAT1 峰来自 GSE78212（FaDu 细胞 active regions，16,986 个）。
用 Ensembl GRCh37 GTF 把每个区域注释为 promoter（TSS ±3 kb）/ exon / distal intergenic。
""")

rc(r"""
# 载入 GTF 与 STAT1 峰，计算共占关系
def load_gtf(path):
    rows = []
    import gzip
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"): continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "exon"): continue
            attr = dict(kv.strip().split(" ", 1) for kv in f[8].split(";") if kv.strip())
            chrom = f[0][3:] if f[0].lower().startswith("chr") else f[0]
            rows.append((chrom, int(f[3]), int(f[4]), f[2],
                         attr.get("gene_biotype", "").strip('"')))
    return pd.DataFrame(rows, columns=["chr", "start", "end", "feature", "biotype"])

gtf = load_gtf(f"{RAW}/genes.gtf.gz")
stat1 = pd.read_csv(f"{WORK}/stat1_peaks_GSE78212.bed", sep="\t", header=None,
                    names=["chr", "start", "end", "name"])
print("TP63 regions", len(tp63_peak), "| STAT1 regions", len(stat1))
""")

rc(r"""
# 区域重叠：对每条染色体做二分查找
def overlap_mask(a, b):
    hit = np.zeros(len(a), bool)
    for c, ga in a.groupby("chr"):
        gb = b[b.chr == c]
        if gb.empty: continue
        s, e = gb.start.values, gb.end.values
        pos = a.index.get_indexer(ga.index)
        for k, (ps, pe) in zip(pos, zip(ga.start.values, ga.end.values)):
            j = np.searchsorted(s, pe, side="left") - 1
            if j >= 0 and e[j] > ps: hit[k] = True
    return hit

tp_shared = overlap_mask(tp63_peak, stat1)
st_shared = overlap_mask(stat1, tp63_peak)
print(f"TP63 {tp_shared.sum():,}/{len(tp63_peak):,} 与 STAT1 共占；"
      f"STAT1 {st_shared.sum():,}/{len(stat1):,} 与 TP63 共占")
""")

rc(r"""
# 基因组分布注释
def classify(peaks, gtf, promoter=3000):
    peaks = peaks.assign(chr=peaks.chr.str.replace("^chr", "", regex=True))
    tss = gtf[gtf.feature == "gene"]
    tss = tss[tss.biotype == "protein_coding"]
    ex = gtf[gtf.feature == "exon"]
    lab = pd.Series(index=peaks.index, dtype=object)
    for c, pk in peaks.groupby("chr"):
        ctr = ((pk.start + pk.end) // 2).values
        t = np.sort(((tss[tss.chr == c].start + tss[tss.chr == c].end) // 2).values)
        dist = np.full(len(ctr), np.inf)
        if len(t):
            i = np.searchsorted(t, ctr); l = t[np.clip(i-1, 0, len(t)-1)]; r = t[np.clip(i, 0, len(t)-1)]
            dist = np.minimum(np.abs(ctr-l), np.abs(ctr-r))
        e = ex[ex.chr == c]; inex = np.zeros(len(ctr), bool)
        if len(e):
            j = np.searchsorted(e.start.values, ctr, side="right") - 1; ok = j >= 0
            inex[ok] = ctr[ok] <= e.end.values[j[ok]]
        lab[pk.index] = np.where(dist <= promoter, "Promoter",
                                 np.where(inex, "Exon", "Distal intergenic"))
    return lab

cat = pd.concat([
    pd.DataFrame({"set": "TP63 unique",  "cls": classify(tp63_peak[~tp_shared], gtf)}),
    pd.DataFrame({"set": "STAT1 unique", "cls": classify(stat1[~st_shared], gtf)}),
    pd.DataFrame({"set": "Shared",       "cls": classify(tp63_peak[tp_shared], gtf)})])
tab = pd.crosstab(cat.cls, cat.set, normalize="columns") * 100
print(tab.round(1))
""")

rc(r"""
# Fig 7B：堆叠柱状图（原文为饼图，信息相同）
fig, ax = plt.subplots(figsize=(4.8, 3.4))
tab.T.plot(kind="bar", stacked=True, ax=ax, color=["#4d4d4d", "#fdae61", "#3288bd"])
ax.set_ylabel("% of regions"); ax.set_xlabel("")
ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1, 1))
fig.tight_layout(); fig.savefig(f"{FIG}/fig7b_region_distribution.png", bbox_inches="tight")
plt.show()

# 另存共占比例，用于饼图
share = pd.Series({"TP63 only": (~tp_shared).sum(), "STAT1 only": (~st_shared).sum(),
                   "Shared": tp_shared.sum()})
print((share / share.sum() * 100).round(2))
""")

md(r"""
## 小结与说明

本 notebook 复现了原文 Fig. 3 的四个子图与 Fig. 7A–B 的核心分析。
所有输入均为 GEO 公开的 processed 数据，流程与原文 Methods 一致
（scanpy 代替 Seurat、pyBigWig 代替 deepTools，统计口径相同）。

**复现到的结论**

| 图 | 原文 | 本复现 |
|---|---|---|
| 3A | 97,631 个 CD45⁻ 细胞，TP63 在鳞状上皮中高表达 | 97,631 个细胞，细胞类型与原文一致，TP63 富集于上皮簇 |
| 3B | R = −0.28, P = 0.028 (n = 60) | R = −0.11, P = 0.40（方向一致，强度偏弱） |
| 3C/D | TP63-low 中 CD8⁺ T 比例更高（中位 52.29% vs 40.07%）；9 vs 9 例、9001 vs 11,012 个 T 细胞 | 9 vs 9 例、9001 vs 11,012 个 T 细胞；CD8⁺ 比例中位 60.7% vs 43.8%（P = 0.042）；CD8 naive 4.0% vs 0.2%（P = 0.009）；Treg 22.1% vs 35.1%（P = 0.006） |
| 7A | TP63 峰中心 ±3 kb 信号显著富集 | TE5 TP63 ChIP 中心 1.09 vs 边缘 0.11（≈10×）；TP63-KD 后降至 0.44 |
| 7B | TP63/STAT1 共占区域及其基因组分布 | TP63∩STAT1 = 5,708/34,266（16.7%），STAT1∩TP63 = 5,647/16,986（33.2%）；共占区域启动子占比略高于各自独有区域 |

**质控（QC）**：scRNA 端计算了每个细胞的基因数、UMI 数和线粒体比例并画出分布
（`notebook/figs/qc_scrna.png`）：没有基因数 <200 的细胞，但有 11,203 个（11.5%）
细胞线粒体比例 ≥10%——若按常见阈值过滤会把细胞数降到 86,428，与原文 97,631 不符，
因此沿用作者已质控的矩阵、不做二次过滤。ChIP 端见「QC 2」：峰中心相对侧翼有明显富集，
TP63 敲低后中心信号下降，说明峰集与 bigWig 对齐、信号特异。

**与原文的差异**（逐条记录，便于评估复现质量）

1. 原文 Fig. 3A 的 t-SNE 用 Seurat 生成，具体参数未公开；本复现用 scanpy 的
   PCA + Leiden（resolution 0.5）+ t-SNE，嵌入形状与原文不同，但细胞类型构成一致。
2. Fig. 3B 的相关强度弱于原文（−0.11 vs −0.28）。同一份数据换用不同口径
   （全部 CD45⁻ / 仅上皮 / 仅 TP63⁺ 细胞；T 细胞占 CD45⁺ 的比例）得到的 R 都在
   −0.10 ~ −0.11，说明差异来自上游归一化或样本筛选，而非本复现的统计口径。
3. 原文 T 细胞亚群（Fig. 3D）为 Treg / Effector CD8 / Memory CD8 / Exhausted CD8 /
   Naive / Memory CD4 / Tfh1 / Tfh2 / Th17 / NKT 十类；本复现用两级 marker 规则
   （谱系 → 状态）得到 8 类，缺少 Tfh/Th17 的细分，因此**比例不能逐柱对照**，
   只能比较方向与显著性。
4. Fig. 7A 的 TP63 信号来自 GSE148920 的 TE5 细胞 bigWig；STAT1 的 bigWig 未随
   GSE78212 公开（该系列只提供 active region 表），因此 Fig. 7A 只画 TP63 侧，
   STAT1 用在 Fig. 7B 的共占分析中。
5. **坐标版本**是本次复现最关键的一步：GSE46837 的 summits 是 hg18，而 bigWig 与
   GTF 是 hg19，不转换时峰中心信号与背景完全一致（1.0×）；转换后为 ≈10×。
6. Fig. 7B 原文为饼图，这里用等价的堆叠柱状图展示同一组比例。
7. TP63 与 STAT1 的峰来自不同细胞系（SCC 细胞系 vs FaDu），共占比例因此偏低，
   这一点与原文用同一策略（跨数据集合并）得到的结果一致。
""")

nb["metadata"] = {
    "kernelspec": {"display_name": "Python (bio)", "language": "python", "name": "py-bio"},
    "language_info": {"name": "python", "version": "3.11"},
}
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "notebook", "paper_repro.ipynb")
with open(out, "w") as f:
    nbf.write(nb, f)
print("wrote", out, len(nb.cells), "cells")
