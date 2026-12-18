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
├── environment.yml        # conda 环境定义（py-bio，Python 3.11，固定版本）
├── requirements.txt       # 等价的 pip 依赖清单
├── setup_env.sh           # 一键创建环境并注册 Jupyter kernel
├── nb2pdf.py              # HTML → A4 PDF（weasyprint）导出脚本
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

conda 环境 `py-bio`（Python 3.11）。所有依赖版本固定在 `environment.yml`
（conda 版）/ `requirements.txt`（pip 版）中，与执行 notebook 时的环境一致：

| 类别 | 主要包（版本） |
|---|---|
| 单细胞 | scanpy 1.11.5, anndata 0.12.19, umap-learn 0.6.0, pynndescent 0.7.0, scikit-learn 1.9.1, igraph 1.0.0, leidenalg 0.12.0 |
| 数值/绘图 | numpy 2.1.0, pandas 2.3.3, scipy 1.17.1, matplotlib 3.11.2, h5py 3.14.0, numba 0.68.1 |
| ChIP-seq | pyBigWig 0.3.30（liftOver、合并峰、基因组注释均为纯 Python 实现） |
| notebook/导出 | jupyter 1.1.1, notebook 7.6.5, ipykernel 7.4.0, nbconvert 7.17.2, nbformat 5.11.1, weasyprint 70.0 |

### 安装

```bash
# 方式一：conda（推荐）
bash setup_env.sh            # = conda env create -f environment.yml + 注册 kernel "py-bio"
# 方式二：已有 Python 3.11 环境
pip install -r requirements.txt
python -m ipykernel install --user --name py-bio --display-name "Python (bio)"
```

### 运行

```bash
# 1) 在 notebook 首个单元设置 ROOT，指向解压后的数据目录（默认 paper_repro 上一级的 raw/）
# 2) 执行 notebook（首次约 30–60 分钟，UMAP/leiden 较慢）
python -m jupyter nbconvert --to notebook --execute --inplace notebook/paper_repro.ipynb \
    --ExecutePreprocessor.kernel_name=py-bio --ExecutePreprocessor.timeout=7200
# 3) 导出 HTML 与 PDF
python -m jupyter nbconvert --to html notebook/paper_repro.ipynb --output paper_repro.html
python nb2pdf.py paper_repro.html paper_repro.pdf
```

> `numba ≥ 0.66` 对 njit 参数的内存布局检查变严，`sc.pp.neighbors` 会报
> `TypingError: No conversion from array(float32, 2d, A) to array(float32, 2d, C)`。
> `work/numba_compat.py` 在调用 `umap.compute_membership_strengths` 前把 `knn_dists`
> 转成 C 连续数组，notebook 第 1 个代码单元里也有同一补丁。
>
> 另：部分 scipy 版本下 `csr_array` 没有 `getnnz`，notebook 第 1 个代码单元同样用
> `getnnz = _getnnz` 做了兼容。原始测序 reads 的处理（samtools/bowtie2/macs2 等）
> 未出现在复现流程中——这里全部基于 GEO 发布的 processed 数据。

## 复现结果要点

见 notebook 末尾「小结与说明」一节，其中逐条记录了与原文的差异。
