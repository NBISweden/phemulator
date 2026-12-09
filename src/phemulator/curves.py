"""AUC, ROC and power curves for ``phemulator score``.

All statistics are -log10 P (larger = more significant). Positives are the introduced causal
variants (variant level) or the causal region (region level); everything else is a negative.

* **AUC** is the probability that a positive is ranked above a negative (ties count half), computed
  per phenotype and averaged. It does not depend on any threshold.
* **ROC** pools all phenotypes of one method and sweeps the threshold: false-positive rate is the
  share of negatives above it, true-positive rate the share of positives above it.
* **Power against threshold** is the share of positives above each -log10 P.
* **Power against family-wise error rate** (needs null phenotypes) is the power at the threshold
  that makes the null's largest statistic exceed it with probability ``alpha``; it compares methods
  at the same error rate whatever their unit or correction.
"""
import numpy as np
import pandas as pd

CURVE_NAMES = ("roc_variant", "roc_region", "power_threshold", "power_fwer", "roc_pair", "power_pair_fwer")


def stat_from_p(p):
    return -np.log10(np.clip(np.asarray(p, dtype=float), 1e-300, 1.0))


def auc(stat, label):
    """Mann-Whitney AUC of ``stat`` for boolean ``label``; NaN without both classes."""
    stat, label = np.asarray(stat, dtype=float), np.asarray(label, dtype=bool)
    ok = np.isfinite(stat)
    stat, label = stat[ok], label[ok]
    n_pos, n_neg = int(label.sum()), int((~label).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = pd.Series(stat).rank(method="average").to_numpy()
    return float((ranks[label].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def roc(stats, labels, max_points=500):
    """Pooled ROC over several phenotypes: DataFrame(threshold_log10p, fpr, tpr)."""
    s = np.concatenate([np.asarray(x, dtype=float) for x in stats])
    y = np.concatenate([np.asarray(x, dtype=bool) for x in labels])
    ok = np.isfinite(s)
    s, y = s[ok], y[ok]
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        return pd.DataFrame({"threshold_log10p": [np.inf], "fpr": [0.0], "tpr": [0.0]})
    order = np.argsort(-s, kind="stable")
    s, y = s[order], y[order]
    last = np.r_[np.flatnonzero(np.diff(s) != 0), len(s) - 1]          # end of every tie group
    tpr = np.cumsum(y)[last] / n_pos
    fpr = np.cumsum(~y)[last] / n_neg
    out = pd.DataFrame({"threshold_log10p": s[last], "fpr": fpr, "tpr": tpr})
    out = pd.concat([pd.DataFrame({"threshold_log10p": [np.inf], "fpr": [0.0], "tpr": [0.0]}), out],
                    ignore_index=True)
    if len(out) > max_points:                                           # thin out, keep the ends
        keep = np.unique(np.r_[0, np.linspace(0, len(out) - 1, max_points).astype(int), len(out) - 1])
        out = out.iloc[keep].reset_index(drop=True)
    return out


def power_vs_threshold(positive_stats, grid=None):
    """Share of positives above each threshold."""
    pos = np.asarray(positive_stats, dtype=float)
    pos = pos[np.isfinite(pos)]
    if grid is None:
        top = max(float(pos.max()) if len(pos) else 1.0, 1.0)
        grid = np.linspace(0, top, 200)
    return pd.DataFrame({"threshold_log10p": grid,
                         "power": [float((pos > g).mean()) if len(pos) else np.nan for g in grid]})


def power_vs_fwer(positive_stats, null_max, alphas=None):
    """Power at the permutation-calibrated threshold for each family-wise error rate."""
    if alphas is None:
        alphas = np.unique(np.r_[np.logspace(-3, np.log10(0.5), 25), 0.01, 0.05, 0.1])
    pos = np.asarray(positive_stats, dtype=float)
    null_max = np.asarray(null_max, dtype=float)
    rows = []
    for a in alphas:
        thr = float(np.quantile(null_max, 1 - a, method="higher"))
        rows.append((float(a), thr, float((pos > thr).mean())))
    return pd.DataFrame(rows, columns=["alpha", "threshold_log10p", "power"])


def write_curves(curves, prefix):
    paths = []
    for name, table in curves.items():
        path = f"{prefix}.{name}.tsv"
        table.to_csv(path, sep="\t", index=False, float_format="%.6g")
        paths.append(path)
    return paths


def read_curves(prefix):
    import os
    return {n: pd.read_csv(f"{prefix}.{n}.tsv", sep="\t") for n in CURVE_NAMES
            if os.path.exists(f"{prefix}.{n}.tsv")}


def plot_curves(methods, path, title=None):
    """Overlay the curves of several methods (dict name -> curves dict) in one PNG/PDF.

    Panels: region-level ROC, power against family-wise error rate (log scale), power against
    threshold. Needs matplotlib (``pip install phemulator[plot]``).
    """
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError("plotting needs matplotlib: pip install 'phemulator[plot]'") from exc
    colours = ["#44546A", "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    for i, (name, c) in enumerate(methods.items()):
        col = colours[i % len(colours)]
        if "roc_region" in c:
            ax[0].plot(c["roc_region"]["fpr"], c["roc_region"]["tpr"], color=col, label=name)
        if "roc_variant" in c:
            ax[0].plot(c["roc_variant"]["fpr"], c["roc_variant"]["tpr"], color=col, ls="--", lw=1)
        if "power_fwer" in c:
            ax[1].plot(c["power_fwer"]["alpha"], c["power_fwer"]["power"], color=col, label=name)
        if "power_threshold" in c:
            ax[2].plot(c["power_threshold"]["threshold_log10p"], c["power_threshold"]["power"],
                       color=col, label=name)
    ax[0].plot([0, 1], [0, 1], color="#BBBBBB", lw=1)
    ax[0].set(xlabel="false-positive rate", ylabel="true-positive rate",
              title="ROC (solid: region, dashed: variant)", xlim=(0, 1), ylim=(0, 1.02))
    ax[1].set(xscale="log", xlabel="family-wise error rate (calibrated on null phenotypes)",
              ylabel="power", title="Power at the same error rate", ylim=(0, 1.02))
    ax[2].set(xlabel="threshold, -log10 P", ylabel="power", title="Power against threshold",
              ylim=(0, 1.02))
    for a in ax:
        a.grid(alpha=0.25)
        a.spines[["top", "right"]].set_visible(False)
    ax[0].legend(frameon=False, loc="lower right")
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
