"""统一绘图风格（与论文版式接近）"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "figure.dpi": 120, "savefig.dpi": 300, "font.size": 9,
    "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

def tsne_panel(ax, xy, labels, colors, title="", s=0.8, legend=True, **kw):
    import numpy as np
    labs = list(dict.fromkeys(labels))
    for lab in labs:
        m = np.asarray(labels) == lab
        ax.scatter(xy[m, 0], xy[m, 1], s=s, c=colors.get(lab, "#cccccc"),
                   linewidths=0, rasterized=True, label=lab, **kw)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, fontsize=10)
    for sp in ax.spines.values(): sp.set_visible(False)
    if legend:
        ax.legend(markerscale=6, fontsize=6, frameon=False, loc="center left",
                  bbox_to_anchor=(1, 0.5), ncol=1, handletextpad=0.2)
