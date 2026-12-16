"""Fig. 3C–D：T 细胞亚群注释与比例对比（读取 tcell_sub.h5ad 缓存，不重跑聚类）

注释策略（两级）：
  1) 谱系：按 CD8A/CD8B、CD4/CD40LG、FOXP3/IL2RA、GNLY/KLRD1 的簇平均表达判定
  2) 状态：在谱系内按 耗竭 / 效应记忆 / 初始 / MHC-II 的 z 分数取最大
"""
import os, sys, numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, FIG = HERE, f"{HERE}/../notebook/figs"
def run(t=None):
    """对 T 细胞对象做亚群注释并输出 Fig. 3C/D；t=None 时读取缓存"""
    if t is None:
        t = sc.read_h5ad(f"{OUT}/tcell_sub.h5ad")
    print("T cells:", t.n_obs, t.obs.TP63_group.value_counts().to_dict())

    print("T cells:", t.n_obs, t.obs.TP63_group.value_counts().to_dict())

    MARK = {
        "CD8":        ["CD8A", "CD8B"],
        "CD4":        ["CD4", "CD40LG"],
        "Treg":       ["FOXP3", "IL2RA", "IKZF2"],
        "NK":         ["GNLY", "KLRD1", "NCAM1"],
        "Tex":        ["PDCD1", "CTLA4", "HAVCR2", "LAG3", "TOX", "TIGIT"],
        "Tem":        ["GZMK", "GZMB", "CCL5", "NKG7", "PRF1", "IFNG"],
        "Tn":         ["TCF7", "SELL", "CCR7", "LEF1", "S1PR1"],
        "MHCII":      ["HLA-DRA", "HLA-DRB1", "CD74", "HLA-DPA1"],
    }
    EXPR = {}
    for k, genes in MARK.items():
        g = [x for x in genes if x in t.var_names]
        EXPR[k] = np.asarray(t[:, g].X.mean(axis=1)).ravel() if g else np.zeros(t.n_obs)

    df = pd.DataFrame(EXPR, index=t.obs_names)
    df["leiden"] = t.obs.leiden.values
    cl = df.groupby("leiden", observed=True).mean()

    # 谱系判定
    lineage = pd.Series(index=cl.index, dtype=object)
    for c, r in cl.iterrows():
        if r["Treg"] > max(r["CD8"], r["CD4"]) : lineage[c] = "Treg"
        elif r["NK"] > max(r["CD8"], r["CD4"]):   lineage[c] = "NK"
        elif r["CD8"] >= r["CD4"]:                lineage[c] = "CD8"
        else:                                     lineage[c] = "CD4"

    # 状态判定（谱系内 z 分数）
    sub = pd.Series(index=cl.index, dtype=object)
    z = (cl - cl.mean()) / (cl.std() + 1e-9)
    for c in cl.index:
        L = lineage[c]
        if L == "Treg":  sub[c] = "Treg"
        elif L == "NK":  sub[c] = "NK"
        elif L == "CD8":
            sub[c] = {"Tex": "CD8 exhausted", "Tem": "CD8 effector",
                      "Tn": "CD8 naive", "MHCII": "CD8 MHCII"}[
                z.loc[c, ["Tex", "Tem", "Tn", "MHCII"]].astype(float).idxmax()]
        else:
            sub[c] = "CD4 memory" if z.loc[c, "Tem"] > z.loc[c, "Tn"] else "CD4 naive"

    t.obs["subset"] = t.obs.leiden.map(sub)
    print(pd.DataFrame({"lineage": lineage, "subset": sub,
                        "n": cl.index.map(t.obs.leiden.value_counts())}))

    # ---------- 3c：两组 t-SNE ----------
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
        for sp in ax.spines.values(): sp.set_visible(False)
    axes[0].legend(markerscale=10, fontsize=7, frameon=False, bbox_to_anchor=(1, .5))
    fig.tight_layout(); fig.savefig(f"{FIG}/fig3c_tcell_subclusters.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- 3d：亚群比例 ----------
    tab = (t.obs.groupby(["sample", "TP63_group", "subset"], observed=True).size()
           .rename("n").reset_index())
    tab["frac"] = tab.n / tab.groupby("sample", observed=True).n.transform("sum")
    tab.to_csv(f"{OUT}/fig3d_subsets.csv", index=False)
    piv = tab.pivot_table(index=["sample", "TP63_group"], columns="subset",
                          values="frac", fill_value=0)
    order = [s for s in SUBC if s in piv.columns]
    means = piv.groupby(level=1).mean()[order] * 100

    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    means.T.plot(kind="barh", ax=ax, color=["#d62728", "#e377c2"], width=0.75)
    ax.set_xlabel("Fraction of T cells (%)"); ax.set_ylabel("")
    ax.legend(frameon=False, fontsize=7, title="");
    fig.tight_layout(); fig.savefig(f"{FIG}/fig3d_subset_fraction.png", bbox_inches="tight")
    plt.close(fig)

    print("\n亚群比例（均值 ± SD, %）与 Mann–Whitney U 检验")
    for s in order:
        a = piv.xs("TP63-high", level=1)[s] * 100
        b = piv.xs("TP63-low", level=1)[s] * 100
        u, p = stats.mannwhitneyu(a, b)
        print(f"  {s:14s} high {a.mean():5.1f}±{a.std():4.1f}  low {b.mean():5.1f}±{b.std():4.1f}  P = {p:.3g}")

    # CD8+ 总比例（原文：TP63-low 中位 52.29% vs TP63-high 40.07%）
    cd8 = piv[[c for c in piv.columns if c.startswith("CD8")]].sum(axis=1) * 100
    hi = cd8.xs("TP63-high", level=1); lo = cd8.xs("TP63-low", level=1)
    u, p = stats.mannwhitneyu(hi, lo)
    print(f"\nCD8+ T 细胞比例: high 中位 {hi.median():.2f}% (n={len(hi)}) | "
          f"low 中位 {lo.median():.2f}% (n={len(lo)}) | P = {p:.3g}")
    print("DONE")


if __name__ == "__main__":
    run()
