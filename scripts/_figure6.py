"""The six panels of Figure 6, drawn from the deposited predictions."""
import csv, gzip
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score
from _data import DATA, load, out

BLUE, SKY, SAND, SLATE, RUST = "#198EB6", "#58D2EB", "#FBB058", "#283238", "#D9531E"
GRID = "#DDE8F2"
CORE6 = ["Bos_taurus", "Sus_scrofa", "Gallus_gallus", "Canis_sp",
         "Equus_caballus", "Homo_sapiens"]
pretty = lambda h: h.replace("_", " ").replace(" sp", " sp.")


def _clean(ax, title=None):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(SLATE); ax.spines[s].set_linewidth(0.9)
    ax.tick_params(labelsize=7.5, colors=SLATE)
    if title:
        ax.set_title(title, fontsize=8.5, color=SLATE, pad=7)


def panel_a(ax, ind, mh):
    d = sorted(((h, ind[h], mh[h]) for h in CORE6), key=lambda r: r[2] - r[1])
    y = np.arange(len(d))
    for i, (h, a, b) in enumerate(d):
        ax.plot([a, b], [i, i], color="0.78", lw=1.4, zorder=1)
        ax.scatter(a, i, s=36, facecolor="white", edgecolor=SKY, lw=1.6, zorder=3)
        ax.scatter(b, i, s=36, color=BLUE, zorder=3)
        ax.text(b + 0.004, i, f"+{b - a:.3f}", va="center", fontsize=7, color=SLATE)
    ax.set_yticks(y); ax.set_yticklabels([pretty(h) for h, _, _ in d],
                                         fontsize=7.5, style="italic")
    ax.set_xlabel("Out-of-fold AUROC", fontsize=8)
    ax.set_xlim(0.74, 1.005)
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.scatter([], [], s=36, facecolor="white", edgecolor=SKY, lw=1.6,
               label="Species-specific")
    ax.scatter([], [], s=36, color=BLUE, label="Integrated")
    ax.legend(fontsize=7, frameon=False, loc="lower center", ncol=2,
              bbox_to_anchor=(0.5, -0.02), columnspacing=1.6, handletextpad=0.4)
    ax.set_ylim(-1.45, len(d) - 0.35)
    _clean(ax, "Integrated vs species-specific model")


def panel_b(ax, heads):
    d = sorted(heads, key=lambda r: r["AUROC"])
    y = np.arange(len(d))
    for i, r in enumerate(d):
        col = BLUE if r["tipo"] == "core" else SAND
        ax.scatter(r["AUROC"], i, s=18 + 26 * np.log10(r["n"]), color=col, zorder=3)
        ax.text(1.012, i, f"{r['n']:,}", fontsize=6.5, color="0.45", va="center")
    ax.set_yticks(y); ax.set_yticklabels([pretty(r["especie"]) for r in d],
                                         fontsize=7, style="italic")
    ax.set_xlabel("Out-of-fold AUROC", fontsize=8)
    ax.set_xlim(0.76, 1.0)
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.scatter([], [], s=45, color=BLUE, label="Core hosts")
    ax.scatter([], [], s=45, color=SAND, label="Auxiliary heads")
    ax.legend(fontsize=7, frameon=False, loc="upper left")
    _clean(ax, "All 15 host heads (point area ∝ log n)")


def panel_c(ax, y, s, core):
    for mask, col, lab in ((core, BLUE, "Core hosts"), (~core, SAND, "Auxiliary hosts")):
        fpr, tpr, _ = roc_curve(y[mask], s[mask])
        ax.plot(fpr, tpr, color=col, lw=1.6,
                label=f"{lab} ({roc_auc_score(y[mask], s[mask]):.3f})")
    ax.plot([0, 1], [0, 1], ls=":", color="0.6", lw=0.9)
    ax.set_xlabel("False positive rate", fontsize=8)
    ax.set_ylabel("True positive rate", fontsize=8)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    _clean(ax, "Pooled out-of-fold ROC")


def panel_d(ax, mcc):
    meth = ["HERD (integrated)", "HERD (individual)", "IApred", "Vaxign-ML"]
    col = dict(zip(meth, (BLUE, SKY, SAND, SLATE)))
    hosts = ["Bos_taurus", "Sus_scrofa", "Gallus_gallus", "Canis_sp", "Equus_caballus"]
    x = np.arange(len(hosts)); w = 0.2
    for i, m in enumerate(meth):
        ax.bar(x + (i - 1.5) * w, [mcc[(h, m)] for h in hosts], w,
               label=m, color=col[m], zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels([pretty(h).replace(" ", "\n") for h in hosts],
                       fontsize=6.8, style="italic")
    ax.set_ylabel("MCC", fontsize=8)
    ax.set_ylim(0, 0.7)
    ax.tick_params(axis="x", length=0)
    ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    ax.legend(ncol=2, fontsize=6.8, frameon=False, loc="upper left",
              handlelength=1.3, columnspacing=1.4, handletextpad=0.5)
    _clean(ax, "External tools, veterinary hosts")


def panel_e(ax, pts):
    XL, YL = (0.25, 1.05), (0.60, 0.90)
    for f1 in (0.6, 0.7, 0.8):
        r = np.linspace(XL[0], XL[1], 400)
        with np.errstate(divide="ignore", invalid="ignore"):
            p = f1 * r / (2 * r - f1)
        ok = (p >= YL[0]) & (p <= YL[1]) & np.isfinite(p)
        if not ok.any():
            continue
        ax.plot(r[ok], p[ok], color=GRID, lw=0.9, zorder=1)
        i = max(0, int(0.06 * ok.sum()))
        ax.text(r[ok][i] + 0.008, p[ok][i], f"F1={f1}", fontsize=6,
                color="0.6", ha="left", va="top", rotation=-62,
                rotation_mode="anchor")
    for name, (rc, pr) in pts.items():
        if name == "HERD (integrated)":
            ax.scatter(rc, pr, s=46, color=BLUE, zorder=4)
            ax.annotate(name, (rc, pr), (6, 3), textcoords="offset points",
                        fontsize=7, fontweight="bold", color=SLATE)
        elif name == "HERD (individual)":
            ax.scatter(rc, pr, s=46, color=SKY, zorder=4)
            ax.annotate(name, (rc, pr), (-8, -11), textcoords="offset points",
                        fontsize=7, color=SLATE, ha="right")
        elif name == "PLGDL":
            ax.scatter(rc, pr, s=42, marker="D", color=RUST, zorder=4)
            ax.annotate(name, (rc, pr), (7, -2), textcoords="offset points",
                        fontsize=7, color=SLATE)
        else:
            dx, dy = {"IApred": (7, -9), "VaxiJen3": (-7, -1),
                      "Vaxign-DL": (8, -1), "Vaxign-ML": (9, 1),
                      "VaxiJen": (-7, -1), "Vaxi-DL": (7, -2),
                      "Vaxign": (8, -1)}.get(name, (6, -3))
            ha = "right" if dx < 0 else "left"
            ax.scatter(rc, pr, s=26, color="0.62", zorder=3)
            ax.annotate(name, (rc, pr), (dx, dy), textcoords="offset points",
                        fontsize=6.5, color="0.42", ha=ha)
    ax.set_xlabel("Recall", fontsize=8); ax.set_ylabel("Precision", fontsize=8)
    ax.set_xlim(0.25, 1.05); ax.set_ylim(0.60, 0.90)
    _clean(ax, "iBPA benchmark (independent, human)")


def panel_f(ax, y, s):
    o = np.argsort(-s); yy = y[o]
    cum = np.cumsum(yy) / np.arange(1, len(yy) + 1)
    pct = 100 * np.arange(1, len(yy) + 1) / len(yy)
    ax.plot(pct, cum, color=BLUE, lw=1.5, zorder=3)
    prev = y.mean()
    ax.axhline(prev, ls="--", color=BLUE, lw=0.9, alpha=0.55)
    ax.set_ylim(prev - 0.035, 1.02)
    ax.text(99, prev - 0.022, f"prevalence {prev:.3f}", fontsize=6.5,
            color="0.45", ha="right")
    for q in (20, 50):
        i = int(round(q / 100 * len(yy))) - 1
        ax.scatter(pct[i], cum[i], s=22, color=BLUE, zorder=4)
        ax.text(pct[i] + 1.5, cum[i] + 0.012, f"top {q}%: {cum[i]:.3f}",
                fontsize=6.5, color=SLATE)
    ax.set_xlabel("Top % of the ranked set", fontsize=8)
    ax.set_ylabel("Cumulative precision", fontsize=8)
    ax.set_xlim(0, 100)
    ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    _clean(ax, "Ranking quality on iBPA")


def figure(mcc):
    """Draw all six panels. `mcc` maps (host, method) to the Table 3 MCC."""
    heads = [{"especie": r["especie"], "tipo": r["tipo"], "n": int(r["n"]),
              "AUROC": float(r["AUROC"])}
             for r in csv.DictReader(
                 open(DATA / "integrated" / "metricas_por_especie_MULTIHEAD.csv"))]
    mh = {r["especie"]: r["AUROC"] for r in heads}
    ind = {r["host"]: float(r["auc_roc"])
           for r in csv.DictReader(open(DATA / "individual" / "all_hosts_summary.csv"))
           if r["scheme"] == "homology"}

    with gzip.open(DATA / "integrated" / "oof_MULTIHEAD_todas_las_heads.csv.gz", "rt") as f:
        oof = list(csv.DictReader(f))
    y = np.array([float(r["y_true"]) for r in oof])
    s = np.array([float(r["y_score_correct_head"]) for r in oof])
    core = np.array([r["is_core"] in ("True", "true", "1") for r in oof])

    ext = load("external_methods_ibpa.csv")

    def pr_at(fname, thr=0.5):
        """Recall and precision of one of our own runs on the iBPA set."""
        rows = list(csv.DictReader(open(DATA / "benchmark" / fname)))
        y = np.array([float(r["y_true"]) for r in rows])
        sc = np.array([float(r["score"]) for r in rows])
        tp = int(((y == 1) & (sc >= thr)).sum())
        fp = int(((y == 0) & (sc >= thr)).sum())
        fn = int(((y == 1) & (sc < thr)).sum())
        return (tp / (tp + fn) if tp + fn else 0.0,
                tp / (tp + fp) if tp + fp else 0.0)

    NAMES = {"herd_integrated": "HERD (integrated)", "herd_individual": "HERD (individual)",
             "plgdl": "PLGDL", "vaxign-ml": "Vaxign-ML", "vaxign-dl": "Vaxign-DL",
             "vaxi-dl": "Vaxi-DL", "iapred": "IApred", "vaxijen3": "VaxiJen3",
             "vaxijen": "VaxiJen", "vaxign": "Vaxign"}
    pts = {v: (float(ext.loc[ext.method == k, "recall"].iloc[0]),
               float(ext.loc[ext.method == k, "precision"].iloc[0]))
           for k, v in NAMES.items() if k in set(ext.method)}
    pts["HERD (integrated)"] = pr_at("benchmark_iBPA_deleaked_predicciones.csv")
    pts["HERD (individual)"] = pr_at("iBPA_individual_Homo_predicciones.csv")

    ib = list(csv.DictReader(
        open(DATA / "benchmark" / "benchmark_iBPA_deleaked_predicciones.csv")))
    yb = np.array([float(r["y_true"]) for r in ib])
    sb = np.array([float(r["score"]) for r in ib])

    fig, axes = plt.subplots(2, 3, figsize=(9.68, 6.16), dpi=300)
    panel_a(axes[0][0], ind, mh)
    panel_b(axes[0][1], heads)
    panel_c(axes[0][2], y, s, core)
    panel_d(axes[1][0], mcc)
    panel_e(axes[1][1], pts)
    panel_f(axes[1][2], yb, sb)
    fig.tight_layout(w_pad=2.6, h_pad=1.8, rect=[0.01, 0.01, 0.99, 0.97])
    for ax, lab in zip(axes.ravel(), "abcdef"):
        b = ax.get_position()
        fig.text(b.x0 - 0.044, b.y1 + 0.038, lab, fontsize=11,
                 fontweight="bold", va="top", ha="left", color="black")
    fig.savefig(out("Figure_6.png"), dpi=300, facecolor="white")
    fig.savefig(out("Figure_6.pdf"), facecolor="white")
    plt.close(fig)
    return out("Figure_6.png")
