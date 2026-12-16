"""ChIP-seq 峰的基因组分布注释（promoter/exon/intron/intergenic）"""
import gzip, numpy as np, pandas as pd

def norm_chrom(c):
    """统一染色体命名：去掉 chr 前缀（Ensembl 用 1/2/..，GEO 峰多用 chr1）"""
    c = str(c)
    return c[3:] if c.lower().startswith("chr") else c


def load_gtf(path):
    rows = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"): continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9: continue
            feat = f[2]
            if feat not in ("gene", "exon", "transcript"): continue
            attr = dict(kv.strip().split(" ", 1) for kv in f[8].split(";") if kv.strip())
            attr = {k: v.strip('"') for k, v in attr.items()}
            rows.append((norm_chrom(f[0]), int(f[3]), int(f[4]), feat, attr.get("gene_biotype","")))
    return pd.DataFrame(rows, columns=["chr","start","end","feature","biotype"])

def tss_table(gtf, protein_only=True):
    g = gtf[gtf.feature == "gene"]
    if protein_only:
        g = g[g.biotype == "protein_coding"]
    tss = pd.DataFrame({"chr": g.chr.values,
                        "tss": ((g.start + g.end) // 2).values})
    return tss.sort_values(["chr","tss"]).reset_index(drop=True)

def classify(peaks, gtf, promoter=3000):
    """峰中心到最近 TSS 的距离；≤promoter 记为 promoter，否则 exon/intron/intergenic"""
    peaks = peaks.assign(chr=peaks.chr.map(norm_chrom))
    ex = gtf[gtf.feature == "exon"][["chr","start","end"]]
    out = []
    tss = tss_table(gtf)
    for chrom, pk in peaks.groupby("chr"):
        c = pk[["start","end"]].mean(axis=1).values.astype(np.int64)
        t = tss.loc[tss.chr == chrom, "tss"].values
        if len(t):
            idx = np.searchsorted(t, c)
            left = t[np.clip(idx-1, 0, len(t)-1)]
            right = t[np.clip(idx, 0, len(t)-1)]
            dist = np.minimum(np.abs(c-left), np.abs(c-right))
        else:
            dist = np.full(len(c), np.inf)
        e = ex[ex.chr == chrom]
        in_exon = np.zeros(len(c), bool)
        if len(e):
            s, en = e.start.values, e.end.values
            j = np.searchsorted(s, c, side="right") - 1
            ok = j >= 0
            in_exon[ok] = c[ok] <= en[j[ok]]
        lab = np.where(dist <= promoter, "Promoter",
              np.where(in_exon, "Exon", "Distal intergenic"))
        out.append(pd.Series(lab, index=pk.index))
    return pd.concat(out).reindex(peaks.index)
