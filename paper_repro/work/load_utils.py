"""GSE160269 矩阵读取工具：基因 × 细胞的制表符文本 → AnnData(稀疏)"""
import gzip, numpy as np, scipy.sparse as sp, anndata as ad, pandas as pd

def matrix_shape(path):
    with gzip.open(path, "rt") as fh:
        ncol = len(fh.readline().rstrip("\n").split("\t"))
    nrow = 0
    with gzip.open(path, "rt") as fh:
        for _ in fh:
            nrow += 1
    return nrow - 1, ncol - 1   # 去掉表头行/索引列

def read_umis(path, chunk_rows=2000):
    """流式读取基因×细胞计数矩阵，返回 AnnData(细胞 × 基因)"""
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    cells = header[1:]
    genes, blocks = [], []
    with gzip.open(path, "rt") as fh:
        next(fh)
        rows, buf = [], []
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            genes.append(parts[0])
            rows.append(parts[1:])
            if len(rows) >= chunk_rows:
                blocks.append(_to_csr(rows)); buf += rows; rows = []
        if rows:
            blocks.append(_to_csr(rows))
    X = sp.vstack(blocks).tocsr()          # 基因 × 细胞
    adata = ad.AnnData(X.T.tocsr())
    adata.obs_names = cells
    adata.var_names = genes
    return adata

def _to_csr(rows):
    import io
    arr = np.array([r for r in rows], dtype=np.float32)   # 稠密块，分块控制内存
    return sp.csr_matrix(arr)
