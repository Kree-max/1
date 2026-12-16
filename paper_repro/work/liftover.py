"""极简 liftOver：按 UCSC chain 文件把区间从一个基因组版本映射到另一个版本。

只做「点映射」——把每个区间的中心点按 chain 的 aligned block 平移，
再按原宽度还原区间；不处理跨 block 的不连续区间（对 601 bp 的窄峰足够）。
"""
import gzip
import numpy as np
import pandas as pd


def load_chain(path):
    """解析 chain，返回 {chrom: (starts, ends, offsets)}（按 start 排序）"""
    blocks = {}
    with gzip.open(path, "rt") as fh:
        t_pos = q_pos = 0
        cur = None
        for line in fh:
            if line.startswith("chain"):
                f = line.split()
                # chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
                cur = {"t": f[2], "tstrand": f[4], "tpos": int(f[5]),
                       "qstrand": f[9], "qpos": int(f[10])}
                t_pos, q_pos = cur["tpos"], cur["qpos"]
            elif line.strip():
                if line.startswith("#"):
                    continue
                parts = line.split()
                if not parts:
                    continue
                size = int(parts[0])
                dt = int(parts[1]) if len(parts) > 1 else 0
                dq = int(parts[2]) if len(parts) > 2 else 0
                if cur["tstrand"] == "-":
                    raise ValueError("负链 chain 未支持")
                blocks.setdefault(cur["t"], []).append(
                    (t_pos, t_pos + size, q_pos - t_pos))
                t_pos += size + dt
                q_pos += size + dq
    out = {}
    for c, v in blocks.items():
        a = np.array(v, dtype=np.int64)
        o = np.argsort(a[:, 0])
        out[c] = (a[o, 0], a[o, 1], a[o, 2])
    return out


def lift_points(chain, chrom, pos):
    """把一串坐标点映射到目标版本；未映射的返回 -1"""
    pos = np.asarray(pos, dtype=np.int64)
    if chrom not in chain:
        return np.full(pos.shape, -1, dtype=np.int64)
    s, e, off = chain[chrom]
    j = np.searchsorted(s, pos, side="right") - 1
    ok = (j >= 0) & (pos < e[np.clip(j, 0, len(s) - 1)])
    res = np.full(pos.shape, -1, dtype=np.int64)
    res[ok] = pos[ok] + off[j[ok]]
    return res


def lift_peaks(peaks, chain_path, width=None):
    """peaks: DataFrame(chr, start, end) → 转换后的 DataFrame（丢弃未映射的）"""
    chain = load_chain(chain_path)
    rows = []
    for c, d in peaks.groupby("chr"):
        cw = c[3:] if c.lower().startswith("chr") else c
        key = "chr" + cw
        mid = ((d.start + d.end) // 2).values
        new_mid = lift_points(chain, key, mid)
        w = (d.end - d.start).values if width is None else np.full(len(d), width)
        keep = new_mid >= 0
        rows.append(pd.DataFrame({"chr": key, "start": new_mid[keep] - w[keep] // 2,
                                  "end": new_mid[keep] + w[keep] // 2}))
    out = pd.concat(rows, ignore_index=True)
    return out.sort_values(["chr", "start"]).reset_index(drop=True)
