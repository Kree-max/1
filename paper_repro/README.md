# TP63 / STAT1 论文复现（Fig. 3, Fig. 7A–B）

复现 Jiang Y. *et al.*, *Reciprocal inhibition between TP63 and STAT1 regulates
anti-tumor immune response through interferon-γ signaling in squamous cancer*,
**Nature Communications 15, 2484 (2024)**, doi:10.1038/s41467-024-46785-9 中的
scRNA-seq（Fig. 3A–D）与 ChIP-seq（Fig. 7A–B）分析。

## 目录结构

```
paper_repro/
├── build_nb.py            # 由脚本生成 notebook/paper_repro.ipynb
├── dlchunks.py            # NCBI 分块并行下载器（带长度校验与重试）
├── notebook/
│   ├── paper_repro.ipynb  # 主体：完整分析流程 + 输出 + 简洁注释（已执行）
│   └── figs/              # 导出的图件 PNG
└── work/                  # 可复用的分析脚本与中间结果（h5ad/大文件不入库）
    ├── load_space.py      # GEO 矩阵（空格分隔、基因×细胞）→ AnnData
    ├── numba_compat.py    # numba ≥0.66 与 umap 的内存布局兼容补丁
    ├── annotate_peaks.py  # GTF 载入 + 峰基因组分布注释
    ├── chip_signal.py     # bigWig 峰中心信号矩阵 / 平均曲线
    ├── fig3_scRNA.py      # Fig. 3 全流程
    └── fig7_chip.py       # Fig. 7 全流程
```

## 数据（GEO 公开 processed 数据，不入库）

| 文件 | 内容 | 大小 |
|---|---|---|
| `GSE160269_CD45neg_UMIs.txt.gz` | CD45⁻ 计数矩阵（基因 × 细胞，空格分隔） | 270 MB |
| `GSE160269_CD45pos_cells.txt.gz` | CD45⁺ 细胞注释 | 3 MB |
| `GSE160269_UMI_matrix_Tcell.txt.gz` | T 细胞计数矩阵（69,278 细胞） | 128 MB |
| `GSE148920_RAW.tar` | TE5 细胞 TP63 ChIP / TP63-KD 的 bigWig | 259 MB |
| `GSE46837` peaks | 7 个样本的 TP63 MACS summits | 4 MB |
| `GSE78212_STAT1_Analysis.txt.gz` | FaDu STAT1 active regions（16,986） | 0.6 MB |
| `Homo_sapiens.GRCh37.87.gtf.gz` | Ensembl GRCh37 release-87 注释 | 40 MB |

下载脚本 `dlchunks.py` 用法：

```bash
python dlchunks.py <url> <out> [connections] [chunk_mb]
```

## 环境

conda 环境 `py-bio`（Python 3.11）：scanpy 1.11、anndata、pyBigWig、pandas、
numpy、scipy、matplotlib、numba/umap。

> `numba ≥ 0.66` 对 njit 参数的内存布局检查变严，`sc.pp.neighbors` 会报
> `TypingError: No conversion from array(float32, 2d, A) to array(float32, 2d, C)`。
> `work/numba_compat.py` 在调用 `umap.compute_membership_strengths` 前把 `knn_dists`
> 转成 C 连续数组，notebook 第 1 个代码单元里也有同一补丁。

## 复现结果要点

见 notebook 末尾「小结与说明」一节，其中逐条记录了与原文的差异。
