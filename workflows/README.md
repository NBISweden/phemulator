# Validation workflow

`validate_simulator.py` checks that phemulator plants what it claims to plant, with a fixed
seed (re-running reproduces the table exactly):

```bash
python workflows/validate_simulator.py                         # synthetic LD cohort, 200 phenotypes per scenario
python workflows/validate_simulator.py --bgen X.bgen --bed X.bed --chr all   # real genotypes
```

For each scenario (causal-variant mix x target h2) it simulates phenotypes, scans every
variant by marginal linear regression, and reports (`results/validation_summary.tsv`):

* **realised R2**: variance of the phenotype explained by the planted genetic value vs the target h2;
* **effect ratio**: joint-model estimate of the causal effects / planted `eff_scaled` (1 = unbiased);
* **power (variant)**: causal variant's own p-value passes Bonferroni (0.05 / number of variants);
* **power (locus)**: the best hit in the region is the causal variant or in LD with it (|r| >= 0.5);
* **null**: rejection rates and genomic inflation (lambda_GC) after permuting the phenotype.

## Result on the synthetic cohort (2000 samples, 600 variants in 60 LD blocks)

| scenario | h2 | class | causal | power (variant) | power (locus) | effect ratio | realised R2 | null p<0.05 | null lambda_GC |
|---|---|---|---|---|---|---|---|---|---|
| mixed | 0.02 | common | 400 | 0.358 | 0.94 | 0.98 | 0.021 | 0.05 | 0.998 |
| mixed | 0.02 | rare | 200 | 0.84 | 0.94 | 0.997 | 0.021 | 0.05 | 0.998 |
| mixed | 0.05 | common | 400 | 0.928 | 1.0 | 0.981 | 0.05 | 0.05 | 1.0 |
| mixed | 0.05 | rare | 200 | 0.995 | 1.0 | 1.011 | 0.05 | 0.05 | 1.0 |
| mixed | 0.1 | common | 400 | 0.995 | 1.0 | 1.002 | 0.102 | 0.05 | 0.99 |
| mixed | 0.1 | rare | 200 | 1.0 | 1.0 | 1.009 | 0.102 | 0.05 | 0.99 |
| rare_only | 0.02 | rare | 400 | 0.715 | 0.965 | 0.999 | 0.02 | 0.05 | 1.004 |
| rare_only | 0.05 | rare | 400 | 0.965 | 1.0 | 1.004 | 0.051 | 0.049 | 0.989 |
| rare_only | 0.1 | rare | 400 | 0.992 | 1.0 | 0.988 | 0.099 | 0.05 | 0.994 |
| common_only | 0.02 | common | 600 | 0.735 | 0.965 | 1.008 | 0.02 | 0.05 | 0.998 |
| common_only | 0.05 | common | 600 | 0.993 | 1.0 | 0.995 | 0.05 | 0.05 | 1.002 |
| common_only | 0.1 | common | 600 | 1.0 | 1.0 | 0.99 | 0.099 | 0.051 | 1.006 |

The planted h2 is realised, causal effects are recovered without bias, and the permutation
null is calibrated (rejection rate at nominal level, lambda_GC ~ 1). Power rises with h2 as
expected. In the mixed scenario at h2 = 0.02 the rare variants are detected more often than
the common ones, because the unscaled rare effects are larger and so take most of the variance.

## Result on real genotypes (red deer, chromosome 1: 3045 individuals, 1127 variants)

Run with `python workflows/validate_simulator.py --bgen data/Rum_recoded_repos.bgen --chr 1 --outdir workflows/results/deer_chr1`
(1 Mb windows are generated as regions; `results/deer_chr1/validation_summary.tsv`). The genotype
data are not distributed with the repository (see `data/README.md`).

| scenario | h2 | class | causal | power (variant) | power (locus) | effect ratio | realised R2 | null p<0.05 | null lambda_GC |
|---|---|---|---|---|---|---|---|---|---|
| mixed | 0.02 | common | 400 | 0.305 | 0.995 | 1.039 | 0.02 | 0.052 | 1.02 |
| mixed | 0.02 | rare | 200 | 0.97 | 0.995 | 0.983 | 0.02 | 0.052 | 1.02 |
| mixed | 0.05 | common | 400 | 0.532 | 0.995 | 0.984 | 0.05 | 0.05 | 0.999 |
| mixed | 0.05 | rare | 200 | 0.995 | 0.995 | 0.999 | 0.05 | 0.05 | 0.999 |
| mixed | 0.1 | common | 400 | 0.752 | 1.0 | 1.005 | 0.099 | 0.048 | 0.981 |
| mixed | 0.1 | rare | 200 | 1.0 | 1.0 | 0.989 | 0.099 | 0.048 | 0.981 |
| rare_only | 0.02 | rare | 400 | 0.82 | 0.98 | 0.977 | 0.02 | 0.048 | 0.984 |
| rare_only | 0.05 | rare | 400 | 0.982 | 0.995 | 0.99 | 0.049 | 0.049 | 0.991 |
| rare_only | 0.1 | rare | 400 | 1.0 | 1.0 | 1.001 | 0.101 | 0.051 | 1.015 |
| common_only | 0.02 | common | 600 | 0.63 | 0.93 | 0.999 | 0.02 | 0.048 | 0.985 |
| common_only | 0.05 | common | 600 | 0.85 | 0.93 | 1.009 | 0.051 | 0.049 | 0.987 |
| common_only | 0.1 | common | 600 | 0.923 | 0.97 | 1.002 | 0.101 | 0.048 | 0.984 |

The same conclusions hold on real genotypes. The null here is a permutation null, so it
shows that the scan and the simulated phenotypes are calibrated, not that an association
tool copes with relatedness or population structure in this wild population; that is what the
comparison with PLINK 2 / rvtests (and mixed models) is for.

Next: the comparison with PLINK 2 / rvtests on these genotypes.
