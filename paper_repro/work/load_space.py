"""GSE160269 矩阵读取：空格分隔的 基因×细胞 文本 → AnnData(细胞×基因, 稀疏)"""
import gzip, numpy as np, scipy.sparse as sp, anndata as ad

# scipy>=1.14 的 csr_array 缺少 getnnz，旧版 scanpy 仍会调用
for _cls in (sp.csr_array, sp.csc_array):
    if not hasattr(_cls, "getnnz"):
        _cls.getnnz = _cls._getnnz

def read_space_matrix(path, dtype=np.float32):
    with gzip.open(path, "rt") as fh:
        cells = fh.readline().split()
        indptr, indices, data, genes = [0], [], [], []
        n = len(cells)
        for line in fh:
            parts = line.split(" ", 1)
            genes.append(parts[0])
            vals = np.fromstring(parts[1], sep=" ", dtype=dtype)
            if vals.size != n:                     # 容错：整行为 0 时字段缺失
                vals = np.zeros(n, dtype=dtype) if vals.size == 0 else vals
            nz = np.flatnonzero(vals)
            indices.append(nz.astype(np.int32))
            data.append(vals[nz])
            indptr.append(indptr[-1] + nz.size)
        X = sp.csr_matrix(
            (np.concatenate(data), np.concatenate(indices), np.array(indptr)),
            shape=(len(genes), n))
    a = ad.AnnData(X.T.tocsr())
    a.obs_names = cells
    a.var_names = genes
    a.var_names_make_unique()
    return a
