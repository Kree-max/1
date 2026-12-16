"""兼容补丁：numba >= 0.66 对 njit 参数的内存布局检查变严。

现象：scanpy 调 sc.pp.neighbors 时，umap 的 compute_membership_strengths
在 @numba.njit(locals={"knn_dists": numba.types.float32[:, ::1]}) 中把 knn_dists
声明为 C 连续，而 pynndescent 返回的 neighbor_graph 是 layout 'A'（非 C 连续），于是报
  TypingError: No conversion from array(float32, 2d, A) to array(float32, 2d, C)

修复：包一层 Python 函数，在把数组交给 njit 之前强制转成 C 连续。
"""
import numpy as np
import umap.umap_ as _uu


def _c32(a):
    return np.ascontiguousarray(a, dtype=np.float32)


def apply():
    if getattr(_uu, "_contig_patched", False):
        return

    # 1) kNN 计算的结果（pynndescent.NNDescent.neighbor_graph 是视图）
    _orig_nn = _uu.nearest_neighbors

    def nearest_neighbors(*args, **kwargs):
        out = list(_orig_nn(*args, **kwargs))
        out[0] = np.ascontiguousarray(out[0], dtype=np.int32)
        out[1] = _c32(out[1])
        return tuple(out)

    # 2) 真正报错的位置：fuzzy_simplicial_set -> compute_membership_strengths
    _orig_cms = _uu.compute_membership_strengths

    def compute_membership_strengths(knn_indices, knn_dists, *args, **kwargs):
        return _orig_cms(np.ascontiguousarray(knn_indices, dtype=np.int32),
                         _c32(knn_dists), *args, **kwargs)

    _uu.nearest_neighbors = nearest_neighbors
    _uu.compute_membership_strengths = compute_membership_strengths
    _uu._contig_patched = True
