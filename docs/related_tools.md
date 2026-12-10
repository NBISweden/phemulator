# Related tools

How phemulator compares with other tools that simulate phenotypes or association statistics.
Only features stated in the cited sources are listed; "n/s" means *not stated in the sources
checked* (not necessarily absent). Checked 2026-12-10 against the primary documentation where it could be reached (official GCTA
and PLINK 1.9 pages, tstrait docs, simGWAS repository and vignette, rdrr.io copies of the CRAN
manuals of PhenotypeSimulator and simtrait); statements about PLINK 1.9 and simGWAS partly rest on
summarised fetches and should be re-read verbatim before the paper is submitted.

| | phemulator | GCTA `--simu-qt` | PLINK 1.9 `--simulate-qt` | PhenotypeSimulator | simtrait | tstrait | simGWAS |
|---|---|---|---|---|---|---|---|
| Language / form | Python CLI + R Shiny explorer | C++ CLI | C CLI | R package | R package | Python library | R package |
| Genotypes | **Real**: BGEN 1.2 (+ index), VCF, PLINK 2 `.pgen` | Real (`--bfile`) | **Generated** (a new dataset; no input genotypes) | Real (`plink`, `oxgen`, `genome`, `bimbam`, delimited) or simulated | Genotype matrix (also a BEDMatrix); the README says real data need a good kinship estimate | Tree sequences (no genotype files) | Reference haplotypes; no individual genotypes |
| Output | Individual phenotypes | Individual phenotypes | Individual phenotypes | Individual phenotypes | Individual phenotypes | Individual phenotypes | Case-control **summary statistics** |
| Causal variant choice | Random within **BED regions**, a given number of rare and of common variants, or of each of any number of classes defined by annotation label and MAF range | From a user-supplied list (`--simu-causal-loci`) | Sets of SNPs with frequency bounds in the parameter file | Random (`cNrSNP`) | Random (`m_causal`; minimum MAF `maf_cut`) | Random (`num_causal`) or a list of sites (`causal_sites`) | User-specified causal SNPs |
| Effect-size model | Normal, separate mean/SD for **rare** (MAF <= threshold) and **common** variants, or per user-defined class; optional per-class protective fraction and genotype coding; optional `--alpha` frequency scaling | Effects from the list file, or standard normal if not given; genotypes standardised | Per set: additive variance and a dominance deviation (`--simulate-qt`); odds ratios (`--simulate`) | Normal or uniform (`mBeta`, `sdBeta`) for variant effects; further components (infinitesimal, covariates, noise) | Standard normal, or inversely proportional to the square root of p(1-p) with random signs (`fes`); rescaled to the target h2 | Five univariate distributions, optional MAF-dependent scaling (2p(1-p))^(alpha/2); multivariate normal for pleiotropy | Odds ratios of the causal model |
| Heritability target | `--h2` (genetic value scaled to variance h2) | `--simu-hsq` | n/s | Variance proportions (`genVar`, `noiseVar`, `h2s`, `h2bg`) | `herit` | `h2` (noise added to the genetic value) | n/a |
| Binary traits | Liability threshold (`--prevalence`); Mendelian penetrance (`--penetrance`); case-control ascertainment | Liability threshold (`--simu-cc`, prevalence `--simu-k`) | Case-control with odds ratios (`--simulate`) | n/s (binary appears only for covariates) | n/s | n/s (documented as a quantitative-trait simulator) | Case-control summary statistics |
| Replicates / seed | `--num_sim`, `--seed` | `--simu-rep` (seed n/s) | `--seed` | `seed` | Replicates in one call | `random_seed` | `nrep` |
| Records the truth | JSON with variants, class and annotation label, MAF, effects, coding, interaction pairs, realised variance partition, confounder weights, region, settings | Yes (`.par` file: loci, alleles, frequencies, effects) | n/s | Causal effect sizes (`cov_effect`) | Returns causal loci and coefficients | Yes (trait table with effects; genetic value and noise) | Inputs are the causal model; output is Z scores |
| Scores association results against the truth | `phemulator score` (PLINK 2, rvtests, generic table; PLINK 1.9 or generic pair results for epistasis): power, FDR, permutation-calibrated power, type I error, AUC, ROC and power curves | n/s | n/s | n/s | **Yes**: `pval_srmsd`, `pval_aucpr`, `pval_infl`, `pval_type_1_err`, `pval_power_calib` | n/s | n/s |
| Introduced signal on a **real phenotype** (spike-in) | Yes (`--phenotype_file`) | n/s | n/s | n/s | n/s | n/s | n/s |
| Mixed-sign effects | Yes, per class (`protective_fraction`, `--rare/common_protective_fraction`) | Signs free in the list file | n/s | Mean-0 normal implies both signs (not per class) | Random signs under `fes` (not per class) | `random_sign` for some distributions (not per class) | n/s |
| Mendelian penetrance, case-control ascertainment | Yes (`--penetrance/--phenocopy`, `--n_cases/--n_controls`) | n/s | n/s | n/s | n/s | n/s | n/s |
| Effect classes defined by variant annotation | Yes (`--annotation_file`, `--class`: label, MAF range, effect distribution, sign, coding per class) | n/s | n/s | n/s | n/s | n/s | n/s |
| Multiple traits / pleiotropy | No | n/s | n/s | **Yes** | n/s | **Yes** (multivariate normal) | No |
| Infinitesimal / kinship component | Yes (`--h2_background` with `--kinship_file` or random variants) | n/s | n/s | **Yes** (kinship matrix) | **Yes** | n/s | No |
| Confounding by population structure | Yes (`--h2_confound` on the top `--confound_pcs` genotype principal components; PCs written for use as covariates) | n/s | n/s | Non-genetic covariate effects (`NrConfounders`); structure through the kinship component | Admixed genotypes with a kinship-based trait model (vignette) | n/s | n/s |
| Dominance / epistasis | Yes: any genotype coding (`0:1:0`, dominant, recessive ...) and pairwise product epistasis (`--epistasis`); the realised additive/dominance/epistatic variance shares are written to the JSON | n/s | Dominance deviation (`--simulate-qt`); epistasis n/s | n/s | n/s | Additive only (non-additive not stated as planned) | Additive (stated in the paper) |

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

## Other tools that overlap partly

Found by a literature and web search on 2026-12-10; only the pages named were read. HAP-SAMPLE2 and RAREsim2 were read in full from the published papers.

| Tool | What it does | Overlap with phemulator |
|---|---|---|
| HAP-SAMPLE2 ([Sun et al. 2025](https://doi.org/10.1093/bioinformatics/btaf333)) | Resamples real 1000 Genomes haplotypes (with artificial recombination and admixture) into case-control or quantitative data, for common or rare variants; user sets prevalence, effects, intercepts; fixed and Madsen-Browning burden tests | Real genotypes (resampled, not scored in place), population structure by admixture. Common variants: per-locus effects; rare variants: one mean effect and MAF threshold for the burden, no per-locus truth. No genomic regions, no separate rare/common effect distributions in one run, no truth file or scoring of external tools stated in the paper |
| RAREsim2 ([Murphy et al. 2026](https://doi.org/10.1093/bioinformatics/btag241)) | Simulates rare-variant haplotypes matching target allele-frequency spectra (HAPGEN2 plus pruning); case-control groups differing in functional-variant counts, optional protective variants, batch effects | Simulates the genotypes themselves (no phenotype model or user genotype file); groups are built by pruning, so no effect sizes or heritability; Burden, SKAT and SKAT-O are applied by the user, with no scoring module in the paper |
| haptools `simphenotype` ([docs](https://haptools.readthedocs.io/en/stable/commands/simphenotype.html)) | Real genotypes (VCF, PGEN); causal set from a `.hap` file or `--id`; target heritability; binary traits by prevalence threshold | Real input and user-defined causal set; no rare/common classes, no truth or scoring stated |
| simplePHENOTYPES ([CRAN manual](https://cran.r-project.org/web/packages/simplePHENOTYPES/refman/simplePHENOTYPES.html)) | Real marker data (numeric, HapMap, VCF, GDS, PLINK); counts of additive, dominance and epistatic QTNs; MAF constraints; QTN information file | Non-additive effects and a causal record; no regions, no rare/common classes, no scoring stated |
| Ravages, SimRare, SeqSIMLA2, GWASimulator | Simulate rare-variant genotypes and phenotypes (haplotype or coalescent based) and in part test power | Genotypes are simulated or resampled, not supplied as files |

## Sources (primary documentation read 2026-12-10)

- GCTA: [GWAS simulation section](https://yanglab.westlake.edu.cn/software/gcta/)
- PLINK 1.9: [`--simulate`, `--simulate-qt`](https://www.cog-genomics.org/plink/1.9/input), [`--seed`](https://www.cog-genomics.org/plink/1.9/other)
- PhenotypeSimulator: [runSimulation](https://rdrr.io/cran/PhenotypeSimulator/man/runSimulation.html), [geneticFixedEffects](https://rdrr.io/cran/PhenotypeSimulator/man/geneticFixedEffects.html), [README](https://github.com/HannahVMeyer/PhenotypeSimulator), [Meyer & Birney 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6129313); the CRAN page lists the package as archived on 2025-12-25
- simtrait: [sim_trait](https://rdrr.io/cran/simtrait/man/sim_trait.html), [vignette](https://cran.r-project.org/web/packages/simtrait/vignettes/simtrait.html), [README](https://cran.r-project.org/web/packages/simtrait/readme/README.html)
- tstrait: [documentation](https://tskit.dev/tstrait/docs/latest/) (version 0.2.1.dev4); the paper was not re-read
- HAP-SAMPLE2 and RAREsim2: the two Application Notes cited above
- simGWAS: [GitHub](https://github.com/chr1swallace/simGWAS), [vignette](https://chr1swallace.github.io/simGWAS/articles/intro.html), [Fortune & Wallace 2019](https://academic.oup.com/bioinformatics/article/35/11/1901/5146346)
