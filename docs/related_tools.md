# Related tools

How phemulator compares with other tools that simulate phenotypes or association statistics.
Only features stated in the cited sources are listed; "n/s" means *not stated in the sources
checked* (not necessarily absent). Checked 2026-12-08; verify against the current manuals
before citing in a manuscript (the GCTA row rests on third-party logs and tutorials, not the
official manual).

| | phemulator | GCTA `--simu-qt` | PLINK 1.9 `--simulate-qt` | PhenotypeSimulator | simtrait | tstrait | simGWAS |
|---|---|---|---|---|---|---|---|
| Language / form | Python CLI + R Shiny explorer | C++ CLI | C CLI | R package | R package | Python library | R package |
| Genotypes | **Real**, BGEN 1.2 (+ index) | Real, PLINK files | **Generated** (a fake dataset from a parameter file) | Real or simulated (PLINK, HAPGEN2/IMPUTE2, genome, BIMBAM, text) | Genotype matrix; real data need a kinship estimate | Tree sequences / ARGs (no genotype files) | Reference haplotypes; no individual genotypes |
| Output | Individual phenotypes | Individual phenotypes | Individual phenotypes | Individual phenotypes | Individual phenotypes | Individual phenotypes | Case-control **summary statistics** |
| Causal variant choice | Random within **BED regions**, a given number of rare and of common variants | From a user-supplied list | Specified in the parameter file | Random or user-specified | Random (number given) | Random (number given) or user-specified | User-specified causal model |
| Effect-size model | Normal, separate mean/SD for **rare** (MAF <= threshold) and **common** variants | n/s (heritability-driven) | Per-SNP in the parameter file | Several effect/noise components (variant, infinitesimal, covariates, noise) | Random coefficients, fixed effects or infinitesimal | Five univariate distributions, optional MAF-dependent scaling (2p(1-p))^(alpha/2); multivariate normal for pleiotropy | Odds ratios of the causal model |
| Heritability target | `--h2` (genetic value scaled to variance h2) | `--simu-hsq` | n/s | Proportions of variance per component | Target h2 | Noise added to the genetic value (h2 via noise variance) | n/a |
| Binary traits | Liability threshold (`--prevalence`) | n/s | Binary by default; scalar phenotype option | n/s | n/s | n/s | Case-control |
| Replicates / seed | `--num_sim`, `--seed` | `--simu-rep` | n/s | n/s | n/s | n/s | n/s |
| Records the truth | JSON with variants, MAF class, effects, region, settings | n/s | n/s | n/s | Returns causal loci and coefficients | Effect-size table | n/s |
| Scores association results against the truth | `phemulator score` (PLINK 2, rvtests, generic table): power, FDR, permutation-calibrated power, type I error | n/s | n/s | n/s | Benchmarking functions for GWAS methods (stated in the CRAN description) | n/s | n/s |
| Introduced signal on a **real phenotype** (spike-in) | Yes (`--phenotype_file`) | n/s | n/s | n/s | n/s | n/s | n/s |
| Effects of mixed sign per class | Yes (`--rare/common_protective_fraction`) | n/s | n/s | n/s | n/s | Effect-size distributions (sign not stated) | n/s |
| Mendelian penetrance, case-control ascertainment | Yes (`--penetrance/--phenocopy`, `--n_cases/--n_controls`) | n/s | n/s | n/s | n/s | n/s | n/s |
| Effect classes defined by variant annotation | Yes (`--annotation_file`, `--class`: label, MAF range, effect distribution, sign, coding per class) | n/s | n/s | n/s | n/s | n/s | n/s |
| Multiple traits / pleiotropy | No | n/s | n/s | **Yes** | n/s | **Yes** (multivariate normal) | No |
| Infinitesimal / kinship component | No | n/s | n/s | **Yes** (kinship matrix) | **Yes** | n/s | No |
| Dominance / epistasis | Yes: any genotype coding (`0:1:0`, dominant, recessive ...) and pairwise product epistasis (`--epistasis`); the realised additive/dominance/epistatic variance shares are written to the JSON | n/s | n/s | n/s | n/s | Not yet (additive; planned) | n/s |

## Where phemulator fits

Real genotypes are used as they are, so LD, MAF spectrum and missingness are realistic. Causal
variants are drawn from user-defined regions (for example coding sequence) with separate
effect-size distributions for rare and common variants, which is what rare-variant and
region-based tests (burden, SKAT) need to be benchmarked on. The truth is written out
with every run, together with the settings and seed, so a simulation can be reproduced and a
tool's output checked against it. It is deliberately simple: one trait, a sparse set of causal
variants with additive, dominance or pairwise-product effects, and an optional kinship-shaped
polygenic background; where several traits or a full infinitesimal model are needed, PhenotypeSimulator, simtrait or tstrait cover
them (tstrait additionally has a continuous MAF-dependent effect-size model, where
phemulator uses a rare/common threshold).

## Sources

- GCTA: [simulation options in a workshop log](https://ibg.colorado.edu/cdrom2019/evansL/simulation/simulation_2/pheno.common.rep1.txt.log), [Biostars thread](https://biostars.org/p/428374), [GSR entry](https://surveillance.cancer.gov/genetic-simulation-resources/packages/gcta)
- PLINK 1.9: [man page](https://dyn.manpages.debian.org/trixie/plink1.9/plink1.9.1.en.html), [simulation page](https://zzz.bwh.harvard.edu/plink/simulate.shtml)
- PhenotypeSimulator: [Meyer & Birney 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6129313), [CRAN](https://stat.ethz.ch/CRAN/web/packages/PhenotypeSimulator/index.html)
- simtrait: [CRAN](https://search.r-project.org/CRAN/packages/simtrait/index.html), [README](https://search.r-project.org/CRAN/packages/simtrait/readme/README.html)
- tstrait: [Bioinformatics paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11784591)
- simGWAS: [Fortune & Wallace 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6546134), [GitHub](https://www.github.com/chr1swallace/simGWAS)
