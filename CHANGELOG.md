# Changelog

## 2.3.0 - 2026-12-10

- Confounding by population structure: `--h2_confound` adds a trait component that follows the top
  `--confound_pcs` principal components of random variants (`--confound_variants`, `--confound_chr`);
  null phenotypes carry it; the PCs are written to `<name>.pcs.txt` for `plink2 --covar`.
- `workflows/validate_confounding.py` and `workflows/results/confounding_1000g/` (1000 Genomes, PLINK 2):
  unadjusted lambda_GC 3.2 / 6.5 at h2_confound 0.1 / 0.3; adjustment with phemulator's own PCs restores
  1.00; PCs from `plink2 --pca` on LD-pruned variants leave lambda_GC 1.09 / 1.21.
- `--confound_ld_prune R2` prunes the variants before the PCA; `workflows/confounding_pc_sweep.py` shows why
  independent PCs fall short: PCs 3-5 of the unpruned 4 Mb segment mostly reflect local LD (PCs from all
  MAF >= 0.01 variants: lambda_GC 1.02 with 10 PCs; LD-pruned PCs 1.21 even with 10, 1.11 with 50). With
  pruning the confounder's PCs are more ancestry-like but a 4 Mb segment (1,493 pruned variants) does not
  reproduce PCs 3+ well either (lambda_GC 1.16 with 5 independent PCs, 1.06 with 50).
- `phemulator score` reads PLINK 2 results with the fast tab-delimited parser.

## 2.2.0 - 2026-12-09

Added
- PLINK 2 `.pgen` input (read variant by variant with the optional `pgenlib`, `phemulator[pgen]`).
- `phemulator score --pairs`: scores a pairwise interaction scan against the introduced epistatic pairs
  (power, false-discovery proportion, AUC, calibrated power and type I error; PLINK 1.9 or generic TSV
  results), and `power_variant_pair_members` in the variant-level scoring.
- `workflows/pair_scan.py` (within-region interaction scan), `workflows/validate_wholegenome.py` (chunked
  whole-genome scan on the deer data) and an epistasis-detection block in `validate_options.py`.

## 2.1.0 - 2026-12-09

Added
- General genotype coding (`--rare_coding`, `--common_coding`, `coding=` in classes): any three values for
  genotypes 0/1/2, e.g. `0:1:0` for overdominance.
- `--epistasis`: pairwise interactions between causal variants (product of the coded genotypes), with the
  pairs in the truth JSON. A `variance_partition` (additive, dominance, epistatic shares) is written when
  either option is used.
- Variant classes: `--annotation_file` (a table with a `class` label per variant) and repeatable `--class`
  (name, number, annotation label, MAF range, effect distribution, protective fraction, coding) replace the
  fixed rare/common pair; the truth JSON records each variant's class and label.
- Shiny explorer: custom variant classes panel (same `--class` syntax).
- `workflows/validate_options.py`: validation of the Mendelian, ascertainment, coding and class options on the deer data.
- `phemulator score`: AUC of ranking the causal variant or region (`auc_variant`, `auc_region`); `--curves PREFIX` writes
  pooled ROC, power-against-threshold and power-against-error-rate tables (`--plot` draws them);
  `phemulator plot` overlays several tools. Plotting needs the optional `matplotlib` (`phemulator[plot]`).

## 2.0.0 - 2026-12-09

Added
- `phemulator score`: score PLINK 2, rvtests or generic association results against the truth JSON (power,
  false-discovery proportion, permutation-calibrated power at the same unit and family-wise error rate,
  type I error). `--n_null` writes null phenotypes for it.
- Effects of mixed sign: `--rare_protective_fraction`, `--common_protective_fraction` (also in the explorer).
- Spike-in: `--phenotype_file`, `--pheno_column` introduce the genetic value into a real phenotype.
- Relatedness: `--h2_background` with `--kinship_file` or `--background_variants`; null phenotypes follow
  the background model.
- Binary traits: `--penetrance`/`--phenocopy` (Mendelian), `--n_cases`/`--n_controls` (ascertainment),
  realised penetrance and carrier odds ratio in the JSON for every binary trait.
- `--rare_coding`, `--common_coding` (additive, dominant, recessive); `--alpha` (frequency-dependent effects).
- The Shiny explorer mirrors mixed-sign effects, genotype coding, Mendelian penetrance, ascertainment, and exports `--n_null` and `--mask_causal`.
- `--mask_causal`: write an exclude list of the causal variants.
- VCF input; `phemulator index` builds a BGEN `.bgi` index (replaces `workflows/bgen_index.py`).
- `schema_version` in the JSON (2).
- Validation workflows (synthetic cohort, red deer, 1000 Genomes, penetrance, PLINK 2 and rvtests comparison,
  kinship) and a Snakemake benchmark pipeline (`workflows/pipeline/`).

Changed
- Python 3.10 or later is required.
- `phemulator simulate` is an explicit name for the default command.
