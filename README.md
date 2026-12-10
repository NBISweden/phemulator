[![ci](https://github.com/NBISweden/phemulator/actions/workflows/ci.yml/badge.svg)](https://github.com/NBISweden/phemulator/actions/workflows/ci.yml)
[![docker](https://github.com/NBISweden/phemulator/actions/workflows/main.yml/badge.svg)](https://github.com/NBISweden/phemulator/actions/workflows/main.yml)

# phemulator

## Background
Phemulator is a tool for simulating phenotypes on top of real-world genotyping or sequencing data.
Through a number of parameters, user controls the genotype-phenotype relationship, i.e. the tool allows for simulating desired
genetic architectures (currently limited to additive effects only) using real population data. 
The Phemulator tool has been developed by Marcin Kierczak, National Bioinformatics Infrastructure, Sweden (NBIS) in a 
partner project with research group led by prof. Åsa Johansson, IGP, Uppsala University, Sweden.

## Motivation
We wanted a tool that will enable us to simulate phenotypes based on existing genomic data and evaluate different tools that are widely
used for genome-wide association studies (GWAS), including classical tools that evaluate effects of single common variants as well as so-called
burden tests or kernel association tests used for discovering rare variants associated to phenotypes. This need has emerged in our previous 
work, e.g.:

* Kierczak, M., Rafati, N., Höglund, J. et al. Contribution of rare whole-genome sequencing variants to plasma protein levels and the missing heritability. Nat Commun 13, 2532 (2022). [https://doi.org/10.1038/s41467-022-30208-8](https://doi.org/10.1038/s41467-022-30208-8)

New to the topic? Start with the [gentle introduction](docs/tutorial.md): a little theory and runnable examples.

## What Phemulator can do for me?
* you need your genotypes for a number of individuals in bgen-1.2 8-bit format.
* you need a number of regions, e.g. CDS defined in a bed file.
* you next can run our containerized Shiny app that will help you select simulation parameters,
* you decide how many common and how many rare alleles in a region (e.g. CDS) contribute to phenotype and how much (effect size),
* based on this, the tool scans your genomes region by region and if there are enough common/rare variants, it simulates phenotype
* if you run a number of simulations, all parameters and outputs will be saved as json/csv
* you can use your simulated phenotypes to evaluate different association models using, e.g. an excellent [rvtests](http://zhanxw.github.io/rvtests/#input-files) tool


## Parameter explorer (Shiny app)

The app in `shiny/` previews the additive model for a chosen set of parameters: how many rare and common causal variants, their effect-size distributions, noise or a target heritability (`h2`), effects of mixed sign, frequency dependence, genotype coding (additive, dominant, recessive), and an optional binary trait (liability threshold or Mendelian penetrance, with optional case-control ascertainment). It plots the simulated phenotypes, effects, noise and the variance explained across repeated simulations. Its model mirrors the command-line tool (`shiny/R/model.R`), and it exports the parameters as a config file for it.

![Phemulator parameter explorer](assets/phemulator.png?raw=true)

(The screenshot predates the newer controls.)

Workflow:

1. Tune the parameters in the app.
2. Press **Download phemulator_config.json** (the page also shows the config and the matching command line).
3. Run `phemulator --config phemulator_config.json --bgen_file_path <genotypes.bgen> --bed_regions_path <regions.bed> --my_chr <chr> --out results/`.

The preview draws genotypes at one typical MAF per variant class; the command-line tool uses the real variants of your regions, so the exact numbers will differ. The random seed in the app only fixes the preview and is not exported. The relatedness background, spike-in on a real phenotype and VCF input need the real cohort and are only in the command-line tool; the app can still export the number of null phenotypes and the causal-variant list.

Run it with Docker (build locally; the `v1.0.0` image on Docker Hub predates this app):

```bash
docker build -t phemulator-explorer .
docker run --rm -p 8787:8787 phemulator-explorer
```

then open `http://localhost:8787`. Or run it directly from R (needs `shiny`, `bslib`, `ggplot2`, `kableExtra`, `jsonlite`):

```r
shiny::runApp("shiny")
```

## Phemulator command-line tool

Phemulator simulates phenotypes on top of real genotypes. You choose how many rare and common causal variants to draw from a genomic region (e.g. a CDS), their effect-size distributions, and the noise; the tool writes the simulated phenotypes together with the ground truth (which variants, which effects). The additive model is

`y = sum_k(beta_k * g_k) + e`

where `g_k` is the 0/1/2 genotype of causal variant `k`. With `--h2` the genetic value is standardised and scaled so the causal variants explain exactly that fraction of the variance. With `--prevalence` the trait becomes binary (liability threshold model).

## Table of Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [Usage](#usage)
- [Command-Line Arguments](#command-line-arguments)
- [Python API](#python-api)
- [Output](#output)
- [Development and tests](#development-and-tests)

## Installation <a name="installation"></a>

Requires Python 3.10 or newer.

```bash
git clone https://github.com/NBISweden/phemulator.git
cd phemulator
pip install .
phemulator --help
```

This installs NumPy, pandas and [PyBGEN](https://github.com/lemieuxl/pybgen). The input genotypes are BGEN 1.2 with 8-bit probabilities, a VCF, or a PLINK 2 `.pgen` (`pip install ".[pgen]"` adds `pgenlib` for the last; `.pvar` and `.psam` must sit next to it); `data/convert.sh` shows how to convert PLINK files with `plink2`. Optional extras: `[plot]` (matplotlib for `phemulator plot`) and `[pgen]`.

## Quick start <a name="quick-start"></a>

The repository ships a tiny synthetic dataset (50 individuals, 38 variants, three regions) so you can try the tool immediately:

```bash
phemulator --bgen_file_path examples/toy.bgen --bed_regions_path examples/toy.bed \
           --my_chr all --h2 0.3 --seed 1 --out out/
```

`REG_A` and `REG_C` have enough rare and common variants to be eligible; `REG_B` has only common variants and is skipped. `examples/toy_data.py` regenerates the files. `python -m phemulator ...` works as well as the `phemulator` command.

## Usage <a name="usage"></a>

```bash
phemulator --bgen_file_path my_data.bgen --bed_regions_path my_regions.bed \
           --my_chr 1 --num_rare 2 --num_common 1 --num_sim 10 --seed 42 --out results/
```

The BED file has four tab-separated columns: chromosome, start, stop, region name. Only regions with at least `--num_rare` rare and `--num_common` common variants are eligible. Each simulation draws one eligible region at random (with replacement).

Examples:

```bash
# Quantitative trait where the causal variants explain 30% of the variance
phemulator --bgen_file_path my_data.bgen --my_chr all --h2 0.3 --seed 1

# Binary trait with 10% prevalence
phemulator --bgen_file_path my_data.bgen --my_chr all --h2 0.3 --prevalence 0.1 --seed 1
```

## Command-Line Arguments <a name="command-line-arguments"></a>

| Argument | Default | Description |
|---|---|---|
| `--bgen_file_path` | required | Genotypes: BGEN 1.2 (8-bit, unphased, with a `.bgi` index; `phemulator index FILE.bgen` builds one without bgenix) or a VCF (`.vcf`, `.vcf.gz`; biallelic diploid genotypes, read into memory, so suited to up to a few million genotypes per chromosome slice). a PLINK 2 `.pgen` (hard calls, with its `.pvar` and `.psam`; read variant by variant, so nothing is held in memory; needs `pip install "phemulator[pgen]"`). The option keeps its name for all three formats. |
| `--bed_regions_path` | `data/cds_test.bed` | BED file with candidate regions. |
| `--my_chr` | `1` | Chromosome of interest, or `all`. |
| `--name` | autogenerated | Name of the simulation, used for output file names. |
| `--threshold` | `0.05` | MAF at or below which a variant is rare, above which it is common. Monomorphic variants are never used. |
| `--num_rare` / `--num_common` | `2` / `1` | Number of causal rare / common variants per simulation. |
| `--rare_eff_mean` / `--rare_eff_std_dev` | `2` / `0.3` | Effect-size distribution of rare variants (normal). |
| `--common_eff_mean` / `--common_eff_std_dev` | `0.3` / `0.01` | Effect-size distribution of common variants (normal). |
| `--err_mean` / `--err_sd` | `0.05` / `0.01` | Per-individual noise distribution. Ignored with `--h2`. |
| `--alpha` | off | Frequency-dependent effects: each drawn effect is multiplied by `(2p(1-p))^(alpha/2)` (`p` = allele frequency). `-1` gives every variant about the same variance, so rarer variants get larger effects. |
| `--rare_protective_fraction`, `--common_protective_fraction` | 0 | Probability (0-1) that a drawn effect has its sign reversed (protective instead of risk), per class. With 0.5, effects have mixed signs, which burden-type tests handle badly and SKAT-type tests do not. The JSON then has a `protective` flag per causal variant. |
| `--h2` | off | Target variance explained (0-1). Rescales effects (reported as `eff_scaled`); noise variance becomes `1 - h2`. |
| `--prevalence` | off | Make the trait binary: the top fraction of individuals by liability are cases. The JSON then lists, per causal variant, the realised penetrance (`penetrance_g0/g1/g2`, with counts `n_g0/g1/g2`) and the carrier odds ratio (`odds_ratio_carrier`); penetrance is implied by the liability model, not set. |
| `--num_sim` | `1` | Number of simulated phenotypes. |
| `--n_null` | `0` | Also write this many null phenotypes (permutations of the simulated ones) to `phenotypes_<name>.null.csv` and `<name>.null.pheno`. They are the calibration input for `phemulator score`. |
| `--phenotype_file`, `--pheno_column`, `--pheno_iid_column` | none, none, `IID` | Spike-in mode: add the introduced genetic value to a **real phenotype** (CSV/TSV) instead of to simulated noise, so the real covariate effects, relatedness and population structure are kept. With `--h2` the result is `sqrt(1-h2) z(real) + sqrt(h2) z(genetic)` (the introduced part explains `h2` of the variance; `eff_scaled` is in standard deviations of the result); without it the raw effects are added in the units of the phenotype. Individuals without a value get `NA`. Not combined with `--prevalence`. Analyse the output with the same covariates and model as the real phenotype. |
| `--kinship_file`, `--h2_background` | none, 0 | Relatedness. `--kinship_file` is a kinship / genomic relationship matrix (PLINK 2 `--make-rel` output with its `.rel.id`, or a square CSV/TSV with the individual ids as header and first column; ids must match the BGEN samples). `--h2_background` is the share of the variance explained by a polygenic background `u ~ N(0, K)`, shared among relatives as K says. Needs `--h2`; the variance splits into `h2` (causal), `h2_background` and `1 - h2 - h2_background` (noise). With `--n_null` the null phenotypes are then drawn from background and noise only, because permuting would destroy the relatedness. Not combined with `--phenotype_file` (a real phenotype already carries its relatedness). The dense matrix limits this to a few thousand individuals. |
| `--background_variants`, `--background_chr` | 0, `all` | Alternative to `--kinship_file`: build the background (share `--h2_background`) from this many random variants (MAF >= 0.01) of the listed chromosomes, with normal effects on standardised genotypes. Relatives share it through their genotypes, so no matrix is needed. Chromosomes that cannot be read as diploid are skipped. |
| `--h2_confound`, `--confound_pcs`, `--confound_variants`, `--confound_chr`, `--confound_ld_prune` | 0, 0, `10000`, `all`, `0` | Confounding by population structure: a share `--h2_confound` of the variance follows the top `--confound_pcs` principal components of `--confound_variants` random variants (needs `--h2`; with `--n_null` the nulls carry it). Writes `<name>.pcs.txt` for `plink2 --covar`. On a short region the top PCs mix ancestry with local LD; `--confound_ld_prune R2` prunes the variants first so the PCs reflect ancestry, as in a standard PCA. |
| `--mask_causal` | off | Also write `<name>.causal_variants.txt` (one variant id per line, ready for `plink2 --exclude`). Analyse without the causal variants and they must be found through LD; `phemulator score` then reports `n_causal_not_tested` and scores the causal region instead of the variant. |
| `--penetrance`, `--phenocopy` | off, 0 | Mendelian binary trait: an individual with at least one copy of any causal allele is a case with probability `--penetrance`, any other with probability `--phenocopy`. No liability or noise model, so not combined with `--h2`, `--prevalence`, a background or `--phenotype_file`. The prevalence follows from the carrier frequency. The JSON reports realised penetrance per causal variant as for liability traits. |
| `--n_cases`, `--n_controls` | 0, 0 | Case-control ascertainment of a binary trait: sample this many cases and controls per phenotype; everyone else gets `NA` (coded `NA` in the `.pheno`). Realised penetrance in the JSON describes the whole cohort. |
| `--rare_coding`, `--common_coding` | `additive` | How genotypes enter the genetic value: `additive` (0/1/2), `dominant` (at least one effect allele), `recessive` (two copies), or any three values for genotypes 0, 1 and 2 written `a:b:c`, e.g. `0:1:0` (overdominant: only heterozygotes are affected) or `0:0.5:1`. Recessive coding of rare variants leaves almost no carriers; the run stops if the genetic value has no variance. Also available per class (`coding=` in `--class`). |
| `--epistasis` | – | Interaction between pairs of causal variants, repeatable: `num=1,eff_mean=0.5,eff_std_dev=0.1,among=common`. The coded genotypes of the two variants multiply and the term is added to the genetic value; pairs are drawn among the causal variants of the classes in `among` (`|`-separated type names, default all), so there must be at least two. Excluded with `--penetrance`. `--alpha` scales the main effects only. |
| `--annotation_file` | – | CSV/TSV with one row per annotated variant: a `class` column (any label, e.g. `lof`, `missense`, `enhancer`) and either `variant_id` (matching the genotype file) or `chrom` and `pos`. |
| `--class` | – | A variant class, repeatable; replaces the rare/common pair (`--num_rare`, `--rare_eff_mean`, ... are then ignored). `SPEC` is `key=value,...` with `name`, `num`, `label` (annotation labels, `|`-separated; `unannotated` selects variants not in the table), `maf_min`, `maf_max`, `eff_mean`, `eff_std_dev`, `protective_fraction`, `coding`. Also available as a `classes` list in a `--config` file. |
| `--seed` | none | Random seed; the same seed and inputs give identical output. |
| `--out` | `./out` | Output directory (created if missing). |
| `--version` | | Print the version. |
| `--config` | none | JSON file with any of the settings above (same names). Command-line options override it. The Shiny explorer exports such a file, and the `settings` block of any phemulator output `.json` works too, so a run can be reproduced with `phemulator --config out/<name>.json`. |

## Scoring association results against the truth <a name="scoring"></a>

`phemulator score` closes the benchmarking loop: analyse the simulated phenotypes with any tool, then
score the results against the truth in the JSON.

```bash
phemulator --bgen_file_path my.bgen --bed_regions_path regions.bed --my_chr all \
           --h2 0.02 --num_sim 100 --n_null 100 --seed 1 --out sim/
# ... run PLINK 2 (--glm) or rvtests on sim/<name>.pheno and sim/<name>.null.pheno ...
phemulator score --truth sim/<name>.json \
           --results "res/real.{phenotype}.glm.linear" \
           --null    "res/null.n_{index}.glm.linear" --format plink2 --out score.tsv
```

`{phenotype}` stands for `y_1`, `y_2`, ... and `{index}` for `1`, `2`, ... in the file names. Formats: `plink2`
(`.glm.linear` / `.glm.logistic`), `rvtests` (set-based `.assoc`, with the set name equal to the BED region
name) and a generic `tsv` (`--id-col`, `--p-col`, optionally `--chrom-col`, `--pos-col`). The regions are
those of the simulation (the BED path stored in the JSON, or `--regions`). The summary contains:

- `power_variant`: the causal variant's own P value passes Bonferroni (variant-level formats);
- `power_region_variant_bonferroni`: the smallest P in the causal region passes the same threshold;
- `power_region_bonferroni`: the causal region's statistic passes Bonferroni over the regions (a set-level
  method such as rvtests burden or SKAT uses its own P value, a variant-level method its smallest P);
- `false_discovery_proportion`: share of significant variants outside the causal region;
- with `--null`: `power_calibrated`, the power at the same unit (the region) and the same family-wise error
  rate for every method (threshold: 95th percentile over null phenotypes of the largest -log10 P across
  regions), plus `type_I_p005` and `fwer_bonferroni`.

- `auc_variant`, `auc_region`: the probability that a causal variant (or the causal region) is ranked above
  a non-causal one by -log10 P, averaged over phenotypes. It needs no threshold, so it compares methods
  whatever their correction. 0.5 is chance.

With `--curves PREFIX` the run also writes the pooled **ROC** (`PREFIX.roc_variant.tsv`,
`PREFIX.roc_region.tsv`), **power against threshold** (`PREFIX.power_threshold.tsv`) and, with `--null`,
**power against the family-wise error rate** calibrated on the null phenotypes
(`PREFIX.power_fwer.tsv`), and with `--plot` a figure `PREFIX.png`. To overlay several tools:

```bash
phemulator score ... --curves out/plink --null ...        # once per tool
phemulator plot --curves plink2=out/plink rvtests=out/rvtests --out compare.png
```

Plotting needs matplotlib (`pip install "phemulator[plot]"`); the tables do not. The error-rate curve can
only be as fine as the number of null phenotypes (1/100 with 100).

**Epistasis.** For runs with `--epistasis`, `--pairs` scores a pairwise interaction scan against the introduced
pairs: `--pairs "res/{phenotype}.tsv" --pair-format tsv --id1-col id1 --id2-col id2 --p-col p` (or
`--pair-format plink1` for the output of PLINK 1.9 `--epistasis` / `--fast-epistasis`, columns `SNP1 SNP2 P`),
and `--pair-null "res/null.n_{index}.tsv"` for the null phenotypes. The threshold is Bonferroni over the pairs
a file tests. Added columns: `power_pair`, `fdp_pair` (significant pairs that are not an introduced pair),
`auc_pair`, `n_pairs_tested`, `n_pairs_not_tested`, and with null phenotypes `power_pair_calibrated`,
`type_I_pair_p005`, `fwer_pair_bonferroni`; curves `roc_pair` and `power_pair_fwer` with `--curves`. The
ordinary variant-level scoring also reports `power_variant_pair_members`, the power to see the interacting
variants one by one, which shows how much of the interaction a standard scan picks up through marginal
effects. `workflows/pair_scan.py` is a simple within-region interaction scan that writes the expected format.

Run on the PLINK 2 results of our red deer comparison it reproduces the published numbers
(`workflows/README.md`).

### Spike-in on a real phenotype

```bash
phemulator --bgen_file_path my.bgen --bed_regions_path genes.bed --my_chr all \
           --phenotype_file proteins.csv --pheno_column IL6 --h2 0.02 --num_sim 50 --seed 1 --out spike/
```

Each simulated phenotype is the real one with an introduced signal, together with the same truth JSON as for
simulated phenotypes (`introduced_fraction` reports the realised share of the variance). This keeps whatever
makes the real phenotype hard (covariates, relatedness, population structure, non-Gaussian residuals),
which a purely simulated phenotype cannot. The real signal in the same phenotype is not removed, so the
introduced region may also carry real association.

## Python API <a name="python-api"></a>

```python
from phemulator.settings import Settings
from phemulator.cli import run

run(Settings(bgen_file_path="my_data.bgen", my_chr="all", h2=0.3, seed=1))
```

## Output <a name="output"></a>

Three files are written to `--out`:

- `<name>.json`: valid JSON with `schema_version` (2), the tool version, all settings (including the seed), and for each simulation the region, the causal variants (position, type, MAF, effect and, with `--h2`, scaled effect) and the phenotype mean and standard deviation.
- `phenotypes_<name>.csv`: `IID` plus one column `y_<i>` per simulation. Binary traits are coded 0/1.
- `<name>.pheno`: the same phenotypes as a tab-separated PLINK2 phenotype file (`#IID` header). Binary traits are coded 1 = control, 2 = case.

Have a look at the example in `data/` and its `README` to better understand the output.

## Related tools

How Phemulator differs from GCTA, PLINK `--simulate-qt`, PhenotypeSimulator, simtrait, tstrait and simGWAS
is summarised in [docs/related_tools.md](docs/related_tools.md). The validation against PLINK 2 and
rvtests is in [workflows/README.md](workflows/README.md).

## Development and tests <a name="development-and-tests"></a>

```bash
pip install -e ".[test]"
pytest          # ~40 tests, a few seconds; uses a synthetic BGEN written on the fly
pip install ruff && ruff check .
Rscript shiny/tests/test_model.R   # Shiny explorer: model, config export and (if installed) the app
```

The tests cover MAF/genotype handling, region validation, variant selection, reproducibility with `--seed`, the `--h2` and `--prevalence` modes, the output files, and regressions for the 1.x bugs (allele flip, scalar noise). `tests/data/shiny_default_config.json` is the contract between the two halves: the R tests check that the explorer still exports exactly this file, and the Python tests run it through `phemulator --config`. CI (`.github/workflows/ci.yml`) runs the Python tests on 3.10, 3.12 and 3.13, the R model tests, ruff, and builds the Docker image on every push and pull request.

Note: since version 2.0 the noise term is drawn per individual (earlier versions added one value to everyone), the allele flip is fixed, and the `.json` file is real JSON, so results are not comparable with earlier versions.

### Variant classes from an annotation table

```bash
phemulator --bgen_file_path cohort.bgen --bed_regions_path genes.bed --h2 0.05 --num_sim 100 \
  --annotation_file annotation.tsv \
  --class name=lof,num=1,label=lof,maf_max=0.01,eff_mean=2.0,eff_std_dev=0.3 \
  --class name=missense,num=3,label=missense,maf_max=0.05,eff_mean=0.8,protective_fraction=0.3 \
  --class name=common,num=1,maf_min=0.05,eff_mean=0.2,eff_std_dev=0.02
```

A variant joins a class when its annotation label is one of the class labels (if the class has any) and
its MAF lies in `(maf_min, maf_max]`. Each class draws `num` distinct variants from its eligible ones in
the region, a region is only used when every class can be filled, and the JSON records each variant's
class (`type`) and label (`annotation`). The Shiny explorer has a *Custom variant classes* panel with the same `--class` syntax (MAF-defined
classes are previewed at the middle of their MAF range; labels need the real annotation, so they are only
exported). Tools such as VEP or SnpEff can produce the table with a
one-line script (variant id, consequence mapped to a label).

### Non-additive effects and epistasis

With `--h2` the genetic value is rescaled to the requested variance whatever its form, so `h2` is the
share of variance explained by the causal variants in the **broad** sense: additive, dominance and
interaction together. Whenever a non-additive coding or an interaction is used, every simulation in the
JSON gets a `variance_partition` with the **realised** additive, dominance and epistatic shares of the
genetic variance (the genetic value regressed on the 0/1/2 genotypes, then also on heterozygote
indicators; what remains is interaction), each variant records its `coding`, and `epistatic_pairs` lists
the pairs with their effects (`eff`, and `eff_scaled` with `--h2`). A test of the additive kind
(the default in `--glm`) sees only the additive share, so effects such as `0:1:0` call for genotypic or
dominance models in the analysis. With a binary trait the partition refers to the liability scale. Pairs of
rare variants carry almost no signal because almost nobody has both rare genotypes, and the default
design (2 rare + 1 common) has no common-common pair: use `among=rare|common` or define classes.
