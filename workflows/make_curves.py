#!/usr/bin/env python
"""ROC, AUC and power curves for the PLINK 2 / rvtests comparison, from the saved window P values.

``compare_tools.py`` saves, per scenario, the P value of every window for every real and null
phenotype and every method (``window_pvalues_<method>_<scenario>.tsv.gz``) and the causal window of
every phenotype (``causal_windows_<scenario>.tsv``). Here every method gets, at the same unit (the
window) and with the same family-wise error rate calibrated on the null phenotypes:

* the AUC of ranking the causal window above the other windows (mean over phenotypes),
* the ROC pooled over phenotypes, power against threshold, and power against error rate,

written to ``curves_<scenario>_<method>.<curve>.tsv`` plus an overlay figure per scenario and
``auc_summary.tsv``. The same curves come out of ``phemulator score --curves`` for any tool.

    python workflows/make_curves.py workflows/results/tool_comparison
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from phemulator import curves as cv  # noqa: E402

LABELS = {"single": "PLINK 2 single variant (min P)", "burden": "rvtests burden", "skat": "rvtests SKAT"}


def method_curves(path, causal):
    """Curves and AUC of one method from its window x phenotype P-value table."""
    t = pd.read_csv(path, sep="\t", index_col="window")
    real = t[[c for c in t.columns if c.startswith("real_")]]
    null = t[[c for c in t.columns if c.startswith("null_")]]
    stat_real = cv.stat_from_p(real.fillna(1.0).to_numpy())
    stat_null = cv.stat_from_p(null.fillna(1.0).to_numpy())
    windows = list(t.index)
    pos = np.array([stat_real[windows.index(w), k] for k, w in enumerate(causal)])
    labels = [np.array([w == c for w in windows]) for c in causal]
    cols = [stat_real[:, k] for k in range(stat_real.shape[1])]
    c = {"roc_region": cv.roc(cols, labels), "power_threshold": cv.power_vs_threshold(pos),
         "power_fwer": cv.power_vs_fwer(pos, stat_null.max(axis=0))}
    auc = float(np.mean([cv.auc(cols[k], labels[k]) for k in range(len(cols))]))
    return c, auc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("results", help="folder with window_pvalues_*.tsv.gz and causal_windows_*.tsv")
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args(argv)
    rows = []
    for cfile in sorted(glob.glob(os.path.join(a.results, "causal_windows_*.tsv"))):
        scen = os.path.basename(cfile)[len("causal_windows_"):-len(".tsv")]
        causal = pd.read_csv(cfile, sep="\t")["window"].tolist()
        methods = {}
        for key, label in LABELS.items():
            path = os.path.join(a.results, f"window_pvalues_{key}_{scen}.tsv.gz")
            if not os.path.exists(path):
                continue
            curves, auc = method_curves(path, causal)
            cv.write_curves(curves, os.path.join(a.results, f"curves_{scen}_{key}"))
            methods[label] = curves
            p05 = curves["power_fwer"].loc[np.isclose(curves["power_fwer"]["alpha"], 0.05), "power"].iloc[0]
            rows.append({"scenario": scen, "method": key, "n_phenotypes": len(causal),
                         "auc_region": round(auc, 4), "power_fwer_0.05": round(float(p05), 4)})
        if methods and not a.no_plot:
            cv.plot_curves(methods, os.path.join(a.results, f"curves_{scen}.png"), title=scen)
    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(a.results, "auc_summary.tsv"), sep="\t", index=False)
    print(table.to_string(index=False))
    return table


if __name__ == "__main__":
    main()
