#!/usr/bin/env python
"""Whole-genome run with a chunked scan: simulate on every autosome, analyse without holding the genotypes.

The genotypes are streamed from the file in chunks (``--chunk`` variants at a time), every chunk is
tested against all phenotypes (real and null) and then dropped, so memory depends on the chunk and on
the number of phenotypes and not on the number of variants. Only what the report needs is kept: the
P values of the causal variants, the smallest P value in the causal window, the count of null P values
below 0.05 and a histogram of the null P values (for the genomic-inflation factor).

Reported: number of variants, time, peak memory of the whole process (interpreter, simulation and scan; for
comparison, what holding all genotypes as int8 would take), the
rejection rate and genomic inflation on the null phenotypes, family-wise error rate at Bonferroni over
all variants, and power for the causal variant and the causal window.

    python workflows/validate_wholegenome.py --bgen data/Rum_recoded_repos.bgen \\
        --outdir workflows/results/wholegenome_deer
"""
import argparse
import contextlib
import io
import json
import os
import resource
import sqlite3
import sys
import time
from statistics import NormalDist

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from validate_simulator import marginal_scan  # noqa: E402

from phemulator import cli  # noqa: E402
from phemulator.genotypes import open_genotypes  # noqa: E402
from phemulator.settings import Settings  # noqa: E402
from phemulator.simulate import fix_gt, variant_position  # noqa: E402

BINS = 20000


def autosome_positions(bgen_path, n_chr):
    """(chrom, pos) of every autosomal variant from the index (no genotypes are read)."""
    con = sqlite3.connect(f"file:{bgen_path}.bgi?mode=ro", uri=True)
    rows = con.execute("SELECT chromosome, position, rsid FROM Variant").fetchall()
    con.close()
    out = []
    for c, p, name in rows:
        if c.isdigit() and 1 <= int(c) <= n_chr:
            tail = name.split("_")[-1]
            out.append((c, p if p else (int(tail) if tail.isdigit() else None)))
    return [x for x in out if x[1] is not None]


def write_windows(variants, width, path):
    by = {}
    for c, p in variants:
        by.setdefault(c, []).append(p)
    rows = []
    for c in sorted(by, key=int):
        p = np.array(by[c])
        for start in range(int(p.min()) // width * width, int(p.max()) + 1, width):
            if ((p >= start) & (p < start + width)).sum() >= 3:
                rows.append((c, start, start + width, f"{c}_{start}"))
    with open(path, "w") as fh:
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    return len(rows)


def chunks(bgen_path, n_chr, size):
    """Yield (names, chroms, pos, G) with G of shape (<= size, samples) as int8, autosomes only."""
    names, chroms, pos, rows = [], [], [], []
    with open_genotypes(bgen_path) as bgen:
        for c in range(1, n_chr + 1):
            for info, gt in bgen.iter_variants_in_region(str(c), 0, 10 ** 10):
                names.append(info.name)
                chroms.append(str(info.chrom))
                pos.append(variant_position(info))
                rows.append(fix_gt(gt).astype(np.int8))
                if len(rows) == size:
                    yield names, np.array(chroms), np.array(pos, dtype=float), np.array(rows)
                    names, chroms, pos, rows = [], [], [], []
    if rows:
        yield names, np.array(chroms), np.array(pos, dtype=float), np.array(rows)


def rss_mb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e6 if sys.platform == "darwin" else r / 1e3            # bytes on macOS, kB on Linux


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bgen", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-chr", type=int, default=34, help="autosomes 1..N")
    ap.add_argument("--window-mb", type=float, default=1.0)
    ap.add_argument("--n-sim", type=int, default=100)
    ap.add_argument("--h2", type=float, default=0.02)
    ap.add_argument("--chunk", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)

    variants = autosome_positions(a.bgen, a.n_chr)
    bed = os.path.join(a.outdir, "windows.bed")
    n_win = write_windows(variants, int(a.window_mb * 1e6), bed)
    S = Settings(bgen_file_path=a.bgen, bed_regions_path=bed, my_chr="all", h2=a.h2, num_rare=2,
                 num_common=0, num_sim=a.n_sim, n_null=a.n_sim, seed=a.seed,
                 out=os.path.join(a.outdir, "raw"), name="wholegenome")
    t0 = time.time()
    err = io.StringIO()
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
        json_path, csv_path = cli.run(S)
    t_sim = time.time() - t0
    truth = json.load(open(json_path))
    sims = truth["simulations"]
    real = pd.read_csv(csv_path)
    null = pd.read_csv(csv_path.replace(".csv", ".null.csv"))
    Y = np.column_stack([real.drop(columns="IID").to_numpy(), null.drop(columns="IID").to_numpy()])
    n_real = len(sims)
    n_samples = Y.shape[0]

    causal = {v["variant_name"]: k for k, s in enumerate(sims) for v in s["variants"]}
    p_causal = {}                                          # (sim, variant) -> p
    win_min = np.ones(n_real)                              # smallest p inside the causal window
    hist = np.zeros(BINS, dtype=np.int64)
    null_lt05 = 0
    null_min = np.ones(n_real)                             # smallest null p per null phenotype
    n_var = 0
    t1 = time.time()
    for names, chroms, pos, G in chunks(a.bgen, a.n_chr, a.chunk):
        _, p = marginal_scan(G, Y)
        n_var += len(names)
        for k, s in enumerate(sims):
            reg = s["region"]
            inside = (chroms == str(reg["chromosome"])) & (pos >= reg["start"]) & (pos <= reg["stop"])
            if inside.any():
                win_min[k] = min(win_min[k], p[inside, k].min())
        for i, nme in enumerate(names):
            if nme in causal:
                p_causal[(causal[nme])] = p_causal.get(causal[nme], []) + [p[i, causal[nme]]]
        pn = p[:, n_real:]
        null_lt05 += int((pn < 0.05).sum())
        hist += np.histogram(pn, bins=BINS, range=(0, 1))[0]
        null_min = np.minimum(null_min, pn.min(axis=0))
    t_scan = time.time() - t1

    alpha = 0.05 / n_var
    cum = np.cumsum(hist)
    median_p = (np.searchsorted(cum, cum[-1] / 2) + 0.5) / BINS
    chi_med = NormalDist().inv_cdf(1 - median_p / 2) ** 2
    hits = [q < alpha for ps in p_causal.values() for q in ps]
    row = {"n_variants": n_var, "n_windows": n_win, "n_samples": n_samples, "n_phenotypes": n_real,
           "h2": a.h2, "chunk": a.chunk, "seconds_simulate": round(t_sim, 1),
           "seconds_scan": round(t_scan, 1), "peak_process_memory_MB": round(rss_mb()),
           "all_genotypes_MB_int8": round(n_var * n_samples / 1e6),
           "null_p<0.05": null_lt05 / (n_var * n_real), "null_lambda_GC": chi_med / 0.45493642311957283,
           "fwer_bonferroni": float(np.mean(null_min < alpha)),
           "power_variant": float(np.mean(hits)) if hits else float("nan"),
           "power_window": float(np.mean(win_min < alpha)),
           "bonferroni_threshold": alpha}
    table = pd.DataFrame([row])
    table.to_csv(os.path.join(a.outdir, "wholegenome_validation.tsv"), sep="\t", index=False,
                 float_format="%.4g")
    print(table.T.to_string(header=False))
    n_err = err.getvalue().count("\n")
    if n_err:
        print(f"({n_err} variants on non-autosomal sequences were skipped by the simulator's scan)")
    return table


if __name__ == "__main__":
    main()
