#!/usr/bin/env python
"""Independent check of the kinship validation with rvtests.

``validate_kinship.py`` analyses the phenotypes with a mixed model written for this repository. Here
the null phenotypes it simulated (background and noise only) are analysed on chromosome 1 with
rvtests (``--single famScore``, an EMMAX-type mixed model) using a kinship matrix that rvtests
estimates itself from the genotypes (``vcf2kinship --bn``). It checks that

* the inflation of the marginal analysis and the calibration of a mixed model are not artefacts of
  our implementation, and
* calibration does not depend on using the matrix that generated the background: rvtests estimates
  its own matrix, from autosomes 1-22 only (it treats other labels as sex chromosomes).

Run ``validate_kinship.py`` first (it writes the phenotypes and the VCF-ready data), then

    python workflows/check_kinship_rvtests.py --outdir workflows/results/kinship_deer
"""
import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from compare_tools import run, tool, write_vcf  # noqa: E402
from validate_kinship import MixedModel, grm, lambda_gc  # noqa: E402
from validate_simulator import load_genotypes, marginal_scan  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bgen", default="data/Rum_recoded_repos.bgen")
    ap.add_argument("--outdir", default="workflows/results/kinship_deer")
    ap.add_argument("--chr", default="1")
    ap.add_argument("--n", type=int, default=50, help="null phenotypes per scenario")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--scenarios", default="background_none_0,background_matrix_0.5,background_variants_0.5")
    a = ap.parse_args(argv)
    raw = os.path.join(a.outdir, "raw")
    rv = os.path.join(raw, "rv")
    os.makedirs(rv, exist_ok=True)

    parts = [q for q in (load_genotypes(a.bgen, str(c)) for c in range(1, 35)) if len(q[1])]
    G = np.vstack([q[0] for q in parts])
    names = sum((q[1] for q in parts), [])
    chroms = np.concatenate([q[2] for q in parts])
    pos = np.concatenate([q[3] for q in parts])
    samples = parts[0][4]
    vcf = os.path.join(rv, "deer.vcf.gz")
    if not os.path.exists(vcf):
        write_vcf(vcf, G, names, chroms, pos, samples)
    kin = os.path.join(rv, "deer.kinship")
    if not os.path.exists(kin):
        run([tool("rvtests", "vcf2kinship"), "--inVcf", vcf, "--bn", "--out", os.path.join(rv, "deer")])
    in_chr = chroms == a.chr
    mm = MixedModel(grm(G.astype(np.float32)), G[in_chr])
    Gf = G[in_chr].astype(np.float64)
    ids = [str(s) for s in samples]
    rows = []
    for scen in a.scenarios.split(","):
        N = pd.read_csv(os.path.join(raw, scen, f"phenotypes_{scen}.null.csv")).drop(columns="IID")
        N = N.iloc[:, :a.n]
        ped = os.path.join(rv, f"{scen}.ped")
        d = pd.DataFrame({"fid": ids, "iid": ids, "fatid": 0, "matid": 0, "sex": 0})
        pd.concat([d, N], axis=1).to_csv(ped, sep=" ", index=False)

        def job(col, scen=scen, ped=ped):
            out = os.path.join(rv, f"{scen}_{col}")
            run([tool("rvtests", "rvtest"), "--inVcf", vcf, "--pheno", ped, "--pheno-name", col,
                 "--single", "famScore", "--kinship", kin, "--rangeList", f"{a.chr}:1-300000000",
                 "--noweb", "--out", out])
            t = pd.read_csv(out + ".FamScore.assoc", sep="\t")
            for ext in (".FamScore.assoc", ".log"):
                os.remove(out + ext)
            return t["Pvalue"].astype(float).to_numpy()

        with ThreadPoolExecutor(a.jobs) as ex:
            P_rv = np.array(list(ex.map(job, N.columns))).T
        P_naive = marginal_scan(Gf, N.to_numpy())[1]
        P_ours, _ = mm.scan(N.to_numpy())
        for label, P in (("marginal", P_naive), ("mixed model (this repository, GRM)", P_ours),
                         ("rvtests famScore (own BN kinship)", P_rv)):
            rows.append({"scenario": scen, "analysis": label, "n_null": N.shape[1],
                         "n_variants": P.shape[0], "lambda_gc": float(np.median(
                             [lambda_gc(P[:, k]) for k in range(P.shape[1])])),
                         "type_I_p005": float((P < 0.05).mean())})
            print(rows[-1], flush=True)
        if P_rv.shape == P_ours.shape:
            r = np.corrcoef(-np.log10(np.clip(P_rv, 1e-300, 1)).ravel(),
                            -np.log10(np.clip(P_ours, 1e-300, 1)).ravel())[0, 1]
            print(f"{scen}: correlation of -log10 P, rvtests vs this repository: {r:.3f}")
    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(a.outdir, "kinship_rvtests_check.tsv"), sep="\t", index=False,
                 float_format="%.4g")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
