# Validation workflow

`validate_simulator.py` checks that phemulator introduces what it claims to introduce, with a fixed
seed (re-running reproduces the table exactly):

```bash
python workflows/validate_simulator.py                         # synthetic LD cohort, 200 phenotypes per scenario
python workflows/validate_simulator.py --bgen X.bgen --bed X.bed --chr all   # real genotypes
```

For each scenario (causal-variant mix x target h2) it simulates phenotypes, scans every
variant by marginal linear regression, and reports (`results/validation_summary.tsv`):

* **realised R2**: variance of the phenotype explained by the introduced genetic value vs the target h2;
* **effect ratio**: joint-model estimate of the causal effects / introduced `eff_scaled` (1 = unbiased);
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

The introduced h2 is realised, causal effects are recovered without bias, and the permutation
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

## Comparison with PLINK 2 and rvtests

`compare_tools.py` simulates phenotypes on the deer genotypes and analyses them with
standard tools: PLINK 2 `--glm` (single variant) and rvtests (burden = Zeggini allele-count sum,
and SKAT, on 1 Mb windows; only variants with MAF <= 0.05, phemulator's rare threshold, enter
the region tests). The tools are looked up in `workflows/.env/<tool>/bin` or on the PATH.
They were installed from bioconda (rvtests exists only for osx-64/linux-64, so it runs under
Rosetta on Apple silicon):

```bash
conda create -p workflows/.env/plink2   -c bioconda -c conda-forge --override-channels plink2
CONDA_SUBDIR=osx-64 conda create -p workflows/.env/rvtests -c bioconda -c conda-forge --override-channels rvtests
conda create -p workflows/.env/htslib   -c bioconda -c conda-forge --override-channels htslib   # bgzip, tabix
python workflows/compare_tools.py --bgen data/Rum_recoded_repos.bgen --chr 1 --n-sim 300
```

Both tools read a VCF written from the genotypes exactly as phemulator sees them (true
positions; some deer variants have position 0 in the BGEN, which rvtests cannot use).


### Results (red deer chromosome 1, 300 phenotypes per scenario, 77 windows of 1 Mb)

Two ways of scoring power are reported. **Bonferroni** columns: PLINK 2 "variant" is the causal
variant's own p-value against 0.05 / number of variants; "locus" is the smallest p-value in the causal
window against the same threshold; rvtests tests one statistic per window against 0.05 / number of
windows. These correct over different numbers of tests (variants vs windows) and are therefore not
directly comparable. **Calibrated** columns compare the methods at the same unit (the window) and
the same family-wise error rate: the statistic is -log10 p of the window (PLINK 2: smallest p among
the variants of the window), the threshold is the 95th percentile over permuted phenotypes of the
largest statistic across all windows, and a replicate is a hit when the causal window exceeds it.
The window-by-phenotype p-values are saved (`window_pvalues_*.tsv.gz`). The threshold is estimated
from as many permuted phenotypes as real ones, so it is coarse at 100.

| scenario | phenotypes | windows | Bonferroni: PLINK 2 variant | PLINK 2 locus | rvtests burden | rvtests SKAT | calibrated: PLINK 2 (min P in window) | burden | SKAT | type I PLINK 2 / burden / SKAT |
|---|---|---|---|---|---|---|---|---|---|---|
| rare_only_h2_0.01 | 300 | 77 | 0.49 | 0.76 | 0.94 | 0.95 | 0.76 | 0.96 | 0.97 | 0.050 / 0.051 / 0.049 |
| rare_only_h2_0.02 | 300 | 77 | 0.85 | 1.00 | 0.99 | 1.00 | 1.00 | 0.99 | 1.00 | 0.049 / 0.053 / 0.053 |
| mixed_h2_0.05 | 300 | 77 | 0.71 | 1.00 | 0.99 | 1.00 | 1.00 | 0.99 | 1.00 | 0.049 / 0.050 / 0.049 |

PLINK 2 and the built-in scan give the same p-values (max difference in -log10 p below 0.05 for
p > 1e-8), so the introduced signal does not depend on the tool, and all three methods are calibrated
on permuted phenotypes (type I 4.8-5.3%). At h2 = 0.01 the region tests detect the introduced
rare-variant signals more often than the single-variant test: 0.94-0.95 against 0.49 (variant) or
0.76 (locus) with Bonferroni, and 0.96-0.97 against 0.76 at equal window-level calibration, so the
gap is real but about half the size the Bonferroni columns suggest. At h2 >= 0.02 the methods are
indistinguishable under calibration. Association with non-causal windows (`assoc_noncausal_*` in the
tsv, 9-15%) reflects long-range LD in this wild population, not miscalibration.

## Scenario pack and Snakemake pipeline

`pipeline/Snakefile` runs the whole loop for a pack of scenarios: `phemulator` (with null phenotypes) ->
PLINK 2 single-variant scan on the real and the null phenotypes -> `phemulator score` -> one table,
`report.tsv`. The scenarios, the inputs and the number of phenotypes are in `pipeline/config.yaml`: every
key of a scenario is a phemulator option, so a new scenario is one line.

```bash
# from the repository root; needs snakemake, plink2 and phemulator on PATH
snakemake -s workflows/pipeline/Snakefile -c 4 --config n_sim=50 n_null=50
```

The default pack (red deer chromosome 1, 1 Mb windows) has four quantitative scenarios: two rare variants,
three rare variants of mixed sign, one rare and two common variants, and frequency-dependent effects. The
PLINK 2 input (`plink_input`) must have the same variant ids and positions as the BGEN; the VCF written by
`compare_tools.py` does. The report has one row per scenario with the columns of `phemulator score`. The
pipeline covers PLINK 2 and quantitative traits only; rvtests and binary traits are handled by
`compare_tools.py` and `phemulator score` on files you produce yourself. A run with 20 phenotypes per
scenario takes under a minute.

## Untyped causal variants (`--mask_causal`)

Red deer chromosome 1, 100 phenotypes, two rare causal variants, h2 = 0.02, windows of 1 Mb. The same
phenotypes were scanned with PLINK 2 on all variants and without the causal variants (`--exclude` the file
`--mask_causal` writes), and scored with `phemulator score` (one seed, one run):

```bash
phemulator ... --num_rare 2 --num_common 0 --h2 0.02 --num_sim 100 --n_null 100 --mask_causal --name m --out out/
plink2 --vcf cohort.vcf.gz --exclude out/m.causal_variants.txt --pheno out/m.pheno --glm allow-no-covars --out masked
phemulator score --truth out/m.json --results "masked.{phenotype}.glm.linear" --null "maskedn.n_{index}.glm.linear"
```


| Scan | causal variants tested | window power, calibrated | window power, Bonferroni | false-discovery proportion |
|---|---|---|---|---|
| all variants | yes | 1.00 | 1.00 | 0.32 |
| causal variants excluded | no (200 of 200 masked) | 0.13 | 0.14 | 0.87 |

With the causal variants removed the signal can only be found through LD, and for rare variants on an SNP
array that is rarely possible: the window is found in 13% of the phenotypes against 100% with the causal
variants present, and most significant variants are elsewhere. This is the kind of question `--mask_causal`
is for (does the array tag the rare variants a sequencing study would find?).

## Binary-trait, coding and class options (`validate_options.py`)

Run on the red deer genotypes (chromosome 1, 200 phenotypes per block); results in
`results/options_deer/options_validation.tsv`.

| Block | Check | Result |
|---|---|---|
| Mendelian (penetrance 0.6, phenocopy 0.05) | realised case rate of carriers / non-carriers | 0.6005 (z 0.6) / 0.0501 (z 0.2) |
| Ascertainment (300 cases, 600 controls) | counts per phenotype, rest NA | exact in all 200 |
| Coding | mean difference between genotype classes, in effect units | additive 1 and 1, dominant 1 and 0, recessive 0 and 1 (all within 1e-4) |
| Overdominant coding `0:1:0` | realised additive share of the genetic variance vs Hardy-Weinberg theory | 0.151 vs 0.149 |
| Pure epistasis (two common variants) | realised epistatic share vs theory for independent loci | 0.243 vs 0.293; with the partner permuted (LD broken) 0.291; mean r² of the real pairs 0.14, which explains the gap |
| Classes (synthetic annotation) | label, MAF range, number per class, distinct variants | 800 of 800, 800 of 800, 200 of 200, 200 of 200 |

### Pairwise interaction scan (`epistasis_detection` block)

A pure interaction (two common causal variants, no main effects, product of the additive genotypes) was
introduced into 200 phenotypes on chromosome 1 and analysed with `pair_scan.py` (all 7,396 pairs of
variants with MAF above 0.05 that share a 1 Mb window; interaction term of a linear model) and scored with
`phemulator score --pairs`. The marginal scan of the same phenotypes (all 1,127 variants) shows how much
of the signal the interacting variants carry one by one.

| h2 | Pair power (Bonferroni over pairs) | Pair power (null-calibrated) | AUC of the introduced pair | Type I error, P < 0.05 | Marginal power of the interacting variants |
|---|---|---|---|---|---|
| 0.02 | 0.57 | 0.60 | 0.988 | 0.0498 | 0.52 |
| 0.05 | 0.93 | 0.94 | 0.999 | 0.0498 | 0.80 |

The interaction test is calibrated and detects the pair. More than half of the interacting variants are also
seen by a standard single-variant scan, as expected, because the product of two additive genotypes has a
large additive component (about 0.76 of its variance for loci like these); the interaction is therefore
not "invisible" to a marginal scan, and the pair test is what shows that the signal is an interaction.

## Whole-genome run with a chunked scan (`validate_wholegenome.py`)

The genotypes are streamed in chunks of 2,000 variants and every chunk is tested against all phenotypes and
dropped, so memory depends on the chunk and not on the number of variants. On all 34 deer autosomes
(35,204 variants, 3,045 individuals, 100 phenotypes with two rare causal variants at h2 = 0.02, and 100 null
phenotypes), simulation took 6 s and the scan 4 s. Peak memory of the whole process (interpreter, simulation
and scan) was 316 MB, against 107 MB for the genotype matrix alone, so this data set does not show the
saving; the point is that nothing in the scan grows with the number of variants. Null rejection rate at
P < 0.05 was 0.0512, genomic inflation 1.01, family-wise error rate at Bonferroni (35,204 variants)
0.05, and power for the causal variants 0.72 (single variant) and 0.99 (the smallest P in the causal window
below the Bonferroni threshold). Results: `results/wholegenome_deer/wholegenome_validation.tsv`.

## ROC, AUC and power curves

`make_curves.py` turns the saved window P values of the comparison into AUC (probability that the causal
window ranks above the other windows, mean over phenotypes), pooled ROC curves and power curves at the
same error rate, per scenario and method (`results/*/auc_summary.tsv`, `curves_<scenario>.png`; the same
curves come from `phemulator score --curves` for any tool). AUC against the calibrated power at 5%:

| Data | Scenario | Single variant | burden | SKAT |
|---|---|---|---|---|
| deer | rare, h2 0.01 | 0.994 (0.76) | 0.999 (0.96) | 0.999 (0.97) |
| deer | mixed signs, h2 0.02 | 1.000 (0.99) | 0.954 (0.58) | 1.000 (1.00) |
| 1000 Genomes | rare, h2 0.01 | 0.919 (0.36) | 0.566 (0.02) | 0.760 (0.11) |
| 1000 Genomes | rare, h2 0.02 | 0.997 (0.96) | 0.617 (0.07) | 0.837 (0.39) |
| 1000 Genomes | mixed, h2 0.05 | 0.999 (1.00) | 0.690 (0.24) | 0.932 (0.63) |

AUC separates the methods where calibrated power cannot: in the 1000 Genomes data the burden test ranks the
causal window only slightly above chance (0.57 to 0.69), SKAT is in between and the single-variant test is
near-perfect, while in the deer data every method ranks the causal window first (0.99 or more) and the
differences are in power at a fixed error rate. All scenarios are in `auc_summary.tsv`.

## Effects of mixed sign (`--rare_protective_fraction`)

Red deer chromosome 1, 300 phenotypes, three rare causal variants per window, h2 = 0.02, each effect
protective with probability 0.5 (`compare_tools.py --scenarios rare_only_signs_h2_0.02`, results in
`results/signs_deer/`). Calibrated window-level power (same unit, same family-wise error rate):
single-variant PLINK 2 **0.99**, rvtests SKAT **1.00**, rvtests burden **0.58**. Burden tests lose
power through cancellation when effects have both signs, and SKAT does not, which the all-positive
default effects cannot show.

## Relatedness (`--kinship_file`, `--h2_background`)

`validate_kinship.py` uses the red deer cohort (3,045 individuals, 35,204 autosomal variants) and a
genomic relationship matrix computed from its genotypes. It simulates phenotypes with causal variants
(h2 = 0.02) and a kinship-correlated polygenic background, plus null phenotypes drawn from background
and noise only (`--n_null`), and analyses every phenotype on all variants with (a) marginal linear
regression, which is what PLINK 2 `--glm` without covariates does, and (b) a mixed model with the same
matrix (REML variance ratio, then generalised least squares per variant). 100 phenotypes per setting.

```bash
python workflows/validate_kinship.py --bgen data/Rum_recoded_repos.bgen \
    --bed workflows/results/tool_comparison/windows.bed --outdir workflows/results/kinship_deer
```

| background (source, h2) | analysis | lambda_GC | FWER (Bonferroni, null) | power | FDP |
|---|---|---|---|---|---|
| none | marginal | 1.01 | 0.05 | 0.71 | 0.18 |
| none | mixed, all chromosomes | 0.99 | 0.03 | 0.67 | 0.10 |
| matrix, 0.2 | marginal | 2.04 | 1.00 | 0.70 | 0.93 |
| matrix, 0.2 | mixed, all chromosomes | 1.00 | 0.02 | 0.59 | 0.12 |
| matrix, 0.2 | mixed, leave-one-chromosome-out | 1.19 | 0.28 | 0.61 | 0.24 |
| matrix, 0.5 | marginal | 3.59 | 1.00 | 0.70 | 0.995 |
| matrix, 0.5 | mixed, all chromosomes | 1.00 | 0.04 | 0.59 | 0.10 |
| matrix, 0.5 | mixed, leave-one-chromosome-out | 1.48 | 0.94 | 0.69 | 0.70 |
| variants, 0.2 | marginal | 2.06 | 1.00 | 0.73 | |
| variants, 0.2 | mixed, all chromosomes | 1.00 | 0.04 | 0.54 | |
| variants, 0.2 | mixed, leave-one-chromosome-out | 1.18 | 0.32 | 0.58 | |
| variants, 0.5 | marginal | 3.52 | 1.00 | 0.71 | |
| variants, 0.5 | mixed, all chromosomes | 1.00 | 0.05 | 0.52 | |
| variants, 0.5 | mixed, leave-one-chromosome-out | 1.46 | 0.96 | 0.62 | |

(Full table with FDP and variance-ratio estimates: `results/kinship_deer/kinship_validation.tsv`.)
"matrix" is `--kinship_file` (background drawn from N(0, K)); "variants" is `--background_variants 20000`
(sum of random variant effects on the real genotypes, no matrix).

- Without relatedness every analysis is calibrated.
- With a background shared among relatives the marginal analysis is badly inflated (lambda_GC 2.0-3.6,
  every null phenotype has a false genome-wide hit). A mixed model with the relationship matrix is
  calibrated (lambda_GC 1.00) for both ways of generating the background, and its estimated variance
  ratio recovers the simulated one. Calibration costs power (0.52-0.59 against 0.70-0.73 for the
  marginal analysis, which is bought with false positives).
- The matrix does not need to be the generating one in the second source: the background there comes
  from variants, and the matrix is estimated from the genotypes.
- **Leave-one-chromosome-out (LOCO) is inflated here** (lambda_GC 1.2-1.5), for both sources. This is not an
  implementation error: the background effects also sit on the tested chromosome, and in this cohort
  (3,045 individuals, long LD) variants are in LD with many of them, so they carry genuine polygenic
  signal that a matrix without their chromosome does not model. The expected mean chi-square,
  1 + N h2 l / M (N individuals, l the LD score within the chromosome, M variants), is 1.6-1.9 for
  chromosomes 1, 5, 9, 20 and 30 against 1.45-1.6 observed; the prediction uses sample LD scores, which
  are biased upwards, so the agreement is approximate. Using all chromosomes absorbs the signal but
  costs power for real effects on the same chromosome (proximal contamination). Which choice is right
  depends on what counts as a discovery, and phemulator's truth file lets the user score either.
- The mixed model is my own implementation (REML variance ratio, then generalised least squares). An
  independent check with rvtests, which estimates its own kinship matrix, is in
  `check_kinship_rvtests.py` (`results/kinship_deer/kinship_rvtests_check.tsv`). rvtests was calibrated
  with its own kinship matrix (lambda_GC 1.01-1.03 where the marginal analysis gives 3.4-3.5), and its P
  values match ours once the variants are matched by position: the correlation of -log10 P is 1.000
  without a background (the same model) and 0.95 with one (a different matrix: rvtests uses its own
  Balding-Nichols estimate from autosomes 1-22, we use the genomic relationship matrix of all
  autosomes). An earlier version of the check compared the lists in the wrong order (rvtests sorts by
  position, our scan keeps the BGEN order) and reported 0.55-0.59.
- Permuted null phenotypes would not have shown any of this, which is why `--n_null` draws null
  phenotypes from the background model when a background is given.

## Binary traits: penetrance

`validate_penetrance.py` checks the liability-threshold mode (`--h2` with `--prevalence`). With one
causal variant, the genetic value is a function of the genotype, so the penetrance of each
genotype class has a closed form, `1 - Phi((T - v_g) / sqrt(1 - h2))` with `T = Phi^-1(1 - K)` and
`v_g = sign(beta) sqrt(h2) (g - mean(g)) / sd(g)`. The script simulates 300 binary phenotypes per
setting (one common causal variant, 5000 individuals), and compares the penetrance and carrier odds
ratio that phemulator writes to the JSON with the closed form, pooled over replicates:

    python workflows/validate_penetrance.py

Result (`results/penetrance_validation.tsv`): across the nine genotype-class penetrances (three
settings), observed and expected differ by at most 0.005 (absolute); the median carrier odds ratio
is 2.48 vs 2.40, 8.02 vs 7.57 and 5.07 vs 5.00. The odds-ratio differences reflect sampling noise
(median over replicates against the median of the closed form for each replicate's variant).

## Second real data set: 1000 Genomes (sequence data), chromosome 22

To check that conclusions do not rest on one SNP-array data set, the workflows were also run on
1000 Genomes phase 3 sequence data (2504 individuals): chromosome 22, 20-24 Mb, biallelic SNPs
with at least 5 minor-allele copies (41,886 variants; 30,198 with MAF <= 0.05). The data are
public and are not stored in the repository (`data/1000g/` is ignored). They were prepared with
tabix and PLINK 2 (installed as above):

```bash
URL=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
mkdir -p data/1000g && cd data/1000g
tabix -h $URL 22:20000000-24000000 | bgzip > chr22_20-24Mb.vcf.gz
# erase phase: pybgen reads only unphased BGEN; give every variant an ID (the VCF has "." for many)
plink2 --vcf chr22_20-24Mb.vcf.gz --snps-only just-acgt --max-alleles 2 --mac 5 \
       --set-all-var-ids '@:#:$r:$a' --make-pgen erase-phase --out chr22_unphased
plink2 --pfile chr22_unphased --maj-ref force --export bgen-1.2 bits=8 --out chr22
cd ../.. && phemulator index data/1000g/chr22.bgen      # writes chr22.bgen.bgi (no bgenix needed)
python workflows/validate_simulator.py --bgen data/1000g/chr22.bgen --chr 22 --window-mb 0.1 \
       --outdir workflows/results/1000g_chr22
python workflows/compare_tools.py --bgen data/1000g/chr22.bgen --chr 22 --n-sim 100 --window-mb 0.1 \
       --outdir workflows/results/1000g_chr22/tool_comparison
```

Regions are 40 windows of 100 kb. Simulator validation (200 phenotypes per scenario;
`results/1000g_chr22/validation_summary.tsv`):

| scenario | h2 | class | causal | power (variant) | power (locus) | effect ratio | realised R2 | null p<0.05 | null lambda_GC |
|---|---|---|---|---|---|---|---|---|---|
| mixed | 0.02 | common | 400 | 0.255 | 0.755 | 0.977 | 0.020 | 0.050 | 1.011 |
| mixed | 0.02 | rare | 200 | 0.365 | 0.755 | 0.969 | 0.020 | 0.050 | 1.011 |
| mixed | 0.05 | common | 400 | 0.665 | 0.965 | 0.995 | 0.050 | 0.050 | 0.972 |
| mixed | 0.05 | rare | 200 | 0.745 | 0.965 | 0.989 | 0.050 | 0.050 | 0.972 |
| mixed | 0.1 | common | 400 | 0.845 | 0.980 | 0.991 | 0.100 | 0.051 | 0.978 |
| mixed | 0.1 | rare | 200 | 0.885 | 0.980 | 1.000 | 0.100 | 0.051 | 0.978 |
| rare_only | 0.02 | rare | 400 | 0.520 | 0.910 | 0.993 | 0.020 | 0.050 | 1.010 |
| rare_only | 0.05 | rare | 400 | 0.795 | 1.000 | 0.978 | 0.049 | 0.051 | 1.015 |
| rare_only | 0.1 | rare | 400 | 0.938 | 1.000 | 1.000 | 0.100 | 0.051 | 0.977 |
| common_only | 0.02 | common | 600 | 0.378 | 0.785 | 1.000 | 0.020 | 0.051 | 1.028 |
| common_only | 0.05 | common | 600 | 0.765 | 0.950 | 0.998 | 0.050 | 0.050 | 1.004 |
| common_only | 0.1 | common | 600 | 0.878 | 0.940 | 1.007 | 0.101 | 0.051 | 0.984 |

The introduced h2 is realised, effects are recovered without bias, and the permutation null is
calibrated, as in the other data sets. Power per variant is lower than in the deer at the same h2
because the Bonferroni threshold covers 41,886 variants instead of 1,127.

### Comparison with PLINK 2 and rvtests (1000 Genomes chr 22, 100 phenotypes, 40 windows of 100 kb)

| scenario | phenotypes | windows | Bonferroni: PLINK 2 variant | PLINK 2 locus | rvtests burden | rvtests SKAT | calibrated: PLINK 2 (min P in window) | burden | SKAT | type I PLINK 2 / burden / SKAT |
|---|---|---|---|---|---|---|---|---|---|---|
| rare_only_h2_0.01 | 100 | 40 | 0.17 | 0.36 | 0.02 | 0.11 | 0.36 | 0.02 | 0.11 | 0.050 / 0.039 / 0.047 |
| rare_only_h2_0.02 | 100 | 40 | 0.54 | 0.94 | 0.09 | 0.34 | 0.96 | 0.07 | 0.39 | 0.051 / 0.070 / 0.056 |
| mixed_h2_0.05 | 100 | 40 | 0.69 | 1.00 | 0.24 | 0.66 | 1.00 | 0.24 | 0.63 | 0.050 / 0.054 / 0.051 |

PLINK 2 agrees with the built-in scan (max difference in -log10 p below 0.05 for p > 1e-8) and the
permutation null is calibrated for PLINK 2 (4.99-5.11%); burden and SKAT rejection rates were
3.9-7.0% (the highest, 0.070 for burden in the second scenario, comes from 100 permutations and was
not repeated). **The ranking of single-variant and region tests is the reverse of that in the deer
data**, with and without calibration: the single-variant test is the more powerful and burden is the
weakest (calibrated, at h2 = 0.01: 0.36 against 0.02 for burden and 0.11 for SKAT). A possible reason
is dilution: a 100 kb window of sequence data holds on average 755 variants with MAF <= 0.05, of
which two are causal, so the burden statistic is dominated by non-causal variants (in the deer, a
window holds about one rare variant on average).

### Does smaller windows fix it? (10 kb windows, rare-only scenarios, 100 phenotypes)

```bash
python workflows/compare_tools.py --bgen data/1000g/chr22.bgen --chr 22 --n-sim 100 --window-mb 0.01 \
       --scenarios rare_only_h2_0.01,rare_only_h2_0.02 --outdir workflows/results/1000g_chr22/dilution_10kb
```

389 windows of 10 kb hold 77 variants with MAF <= 0.05 on average.

| scenario | phenotypes | windows | Bonferroni: PLINK 2 variant | PLINK 2 locus | rvtests burden | rvtests SKAT | calibrated: PLINK 2 (min P in window) | burden | SKAT | type I PLINK 2 / burden / SKAT |
|---|---|---|---|---|---|---|---|---|---|---|
| rare_only_h2_0.01 | 100 | 389 | 0.13 | 0.25 | 0.07 | 0.15 | 0.31 | 0.07 | 0.16 | 0.050 / 0.043 / 0.049 |
| rare_only_h2_0.02 | 100 | 389 | 0.49 | 0.89 | 0.14 | 0.43 | 0.92 | 0.13 | 0.43 | 0.051 / 0.061 / 0.052 |

Smaller windows help the region tests only a little (calibrated burden 0.02 -> 0.07 and 0.07 -> 0.13;
SKAT 0.11 -> 0.16 and 0.39 -> 0.43) and the single-variant test stays the most powerful. Dilution is
therefore at most a partial explanation. Calibration on permuted phenotypes is unaffected (type I
4.3-6.1%). An earlier run of this test with 50 phenotypes suggested a larger benefit for burden
(0.14 at h2 = 0.01); with 100 phenotypes it was 0.07, so single values of this size are noise
(standard error up to 0.05).
