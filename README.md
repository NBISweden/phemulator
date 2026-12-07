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

## What Phemulator can do for me?
* you need your genotypes for a number of individuals in bgen-1.2 8-bit format.
* you need a number of regions, e.g. CDS defined in a bed file.
* you next can run our containerized Shiny app that will help you select simulation parameters,
* you decide how many common and how many rare alleles in a region (e.g. CDS) contribute to phenotype and how much (effect size),
* based on this, the tool scans your genomes region by region and if there are enough common/rare variants, it simulates phenotype
* if you run a number of simulations, all parameters and outputs will be saved as json/csv
* you can use your simulated phenotypes to evaluate different association models using, e.g. an excellent [rvtests](http://zhanxw.github.io/rvtests/#input-files) tool


## Containerized Shiny app

You need to have [Docker](https://docker.com) installed on your machine. Next, in Terminal you execute: 
```
docker run --rm -p 8787:8787 nbisweden/phemulator:v1.0.0
```

then go to your browser and type `http://0.0.0.0:8787` 
Now, you can play with parameters and select your simulation parameters.

![](assets/phemulator.png?raw=true)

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

Requires Python 3.9 or newer.

```bash
git clone https://github.com/NBISweden/phemulator.git
cd phemulator
pip install .
phemulator --help
```

This installs NumPy, pandas and [PyBGEN](https://github.com/lemieuxl/pybgen). The input genotypes must be BGEN 1.2 with 8-bit probabilities; `data/convert.sh` shows how to convert PLINK files with `plink2`.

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
| `--bgen_file_path` | required | BGEN file (version 1.2, 8-bit). |
| `--bed_regions_path` | `data/cds_test.bed` | BED file with candidate regions. |
| `--my_chr` | `1` | Chromosome of interest, or `all`. |
| `--name` | autogenerated | Name of the simulation, used for output file names. |
| `--threshold` | `0.05` | MAF at or below which a variant is rare, above which it is common. Monomorphic variants are never used. |
| `--num_rare` / `--num_common` | `2` / `1` | Number of causal rare / common variants per simulation. |
| `--rare_eff_mean` / `--rare_eff_std_dev` | `2` / `0.3` | Effect-size distribution of rare variants (normal). |
| `--common_eff_mean` / `--common_eff_std_dev` | `0.3` / `0.01` | Effect-size distribution of common variants (normal). |
| `--err_mean` / `--err_sd` | `0.05` / `0.01` | Per-individual noise distribution. Ignored with `--h2`. |
| `--h2` | off | Target variance explained (0-1). Rescales effects (reported as `eff_scaled`); noise variance becomes `1 - h2`. |
| `--prevalence` | off | Make the trait binary: the top fraction of individuals by liability are cases. |
| `--num_sim` | `1` | Number of simulated phenotypes. |
| `--seed` | none | Random seed; the same seed and inputs give identical output. |
| `--out` | `./out` | Output directory (created if missing). |
| `--version` | | Print the version. |

## Python API <a name="python-api"></a>

```python
from phemulator.settings import Settings
from phemulator.cli import run

run(Settings(bgen_file_path="my_data.bgen", my_chr="all", h2=0.3, seed=1))
```

## Output <a name="output"></a>

Three files are written to `--out`:

- `<name>.json`: valid JSON with the tool version, all settings (including the seed), and for each simulation the region, the causal variants (position, type, MAF, effect and, with `--h2`, scaled effect) and the phenotype mean and standard deviation.
- `phenotypes_<name>.csv`: `IID` plus one column `y_<i>` per simulation. Binary traits are coded 0/1.
- `<name>.pheno`: the same phenotypes as a tab-separated PLINK2 phenotype file (`#IID` header). Binary traits are coded 1 = control, 2 = case.

Have a look at the example in `data/` and its `README` to better understand the output.

## Development and tests <a name="development-and-tests"></a>

```bash
pip install -e ".[test]"
pytest          # ~40 tests, a few seconds; uses a synthetic BGEN written on the fly
pip install ruff && ruff check .
```

The tests cover MAF/genotype handling, region validation, variant selection, reproducibility with `--seed`, the `--h2` and `--prevalence` modes, the output files, and regressions for the 1.x bugs (allele flip, scalar noise). CI (`.github/workflows/ci.yml`) runs them on Python 3.9, 3.11 and 3.13, lints with ruff and builds the Docker image on every push and pull request.

Note: since version 2.0 the noise term is drawn per individual (earlier versions added one value to everyone), the allele flip is fixed, and the `.json` file is real JSON, so results are not comparable with earlier versions.
