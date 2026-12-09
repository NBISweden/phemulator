# A gentle introduction to phemulator

*For someone who has just started in computational genetics: a little theory, then examples you can run in a few minutes.*

---

## 1. The problem phemulator solves

Imagine you have developed (or you are about to trust) a method that finds genes affecting a trait: a single-variant GWAS scan, a burden test, SKAT, a mixed model. How do you know it works?

With real data you never know the truth. If a test reports a hit, you cannot tell whether it is real. If it reports nothing, you cannot tell whether it missed something. To measure how good a method is, you need data where **you** decided which variants matter and how much, and then you check whether the method finds them.

That is simulation. The catch is that simulated genotypes are often too clean: real genomes have linkage disequilibrium (neighbouring variants travel together), relatedness, rare variants with odd frequency spectra and missing data. Phemulator keeps the part that is hard to fake, **the real genotypes**, and simulates only the part that has no ground truth, **the phenotype**.

```
real genotypes (yours)  ──►  pick causal variants  ──►  phenotype = effects + noise
                                      │                           │
                                      └──── written to a "truth" file ◄──┘
```

You then analyse the phenotypes with any tool, and compare its output with the truth file. That closes the loop: *simulate → analyse → score*.

---

## 2. A little theory

You can skip this section and come back when a term in the examples puzzles you.

### 2.1 Genotypes and allele frequency

At a biallelic site, an individual carries 0, 1 or 2 copies of the **alternative allele**; that count is the **genotype** `g`. The **minor allele frequency** (MAF) is the frequency of the less common allele in your sample, so it is at most 0.5.

Phemulator calls a variant **rare** if its MAF is at most a threshold (default 0.05) and **common** above it. The split matters because the two kinds behave differently:

* A common variant is carried by many people, so even a small effect is detectable with enough individuals.
* A rare variant is carried by few. It needs a large effect to be noticed on its own, and that is why rare variants are often tested **in groups** (see 2.6).

### 2.2 The additive model

The simplest genetic model, and the one phemulator uses, says each copy of an effect allele shifts the trait by a fixed amount `β` (the **effect size**):

```
y_i = Σ_k  β_k · g_ik  +  e_i
```

* `i` is the individual, `k` the causal variant,
* `g_ik` is the number of alternative alleles (0, 1, 2),
* `e_i` is everything else: environment, other genes, measurement error. It is modelled as random **noise**.

Everyone with the same genotypes has the same genetic value `Σ β_k g_ik`; the noise makes their phenotypes differ.

### 2.3 Heritability, in the sense used here

It is awkward to choose a noise level by hand. A more natural question is *how much of the variation in the trait do these causal variants explain?* That fraction is the **heritability** `h²` of the causal set:

```
h² = Var(genetic value) / Var(phenotype)
```

When you give phemulator `--h2 0.1`, it rescales the genetic value to have variance 0.1 and adds noise of variance 0.9, so the phenotype has variance 1 and the causal variants explain 10 % of it. The effects you drew are then reported in **standard deviations of the phenotype** (`eff_scaled` in the output).

Be careful with the word: this `h²` covers **only the causal variants you introduced**. It is not the trait's total heritability, which includes thousands of variants you did not simulate. (There is an option for adding that polygenic background; see section 6.)

### 2.4 Binary traits: the liability threshold

Many traits of interest are yes/no: disease or no disease. A standard way to get them from the model above is the **liability threshold model**. Every individual has a continuous, unobserved *liability* (the `y` above); the top fraction `K` of the population, the **prevalence**, are cases, and the rest are controls.

Two consequences are worth knowing:

* The same genetic variant has a larger effect on **risk** in some people than in others, because risk is a non-linear function of liability.
* **Penetrance**, the probability of being a case given the genotype, comes out of the model. Phemulator reports it for each genotype class (`penetrance_g0`, `penetrance_g1`, ...) and the carrier odds ratio, so you can check the simulated architecture is plausible.

For a rare, highly penetrant, Mendelian-style disease there is a simpler alternative: carriers of any causal allele are cases with probability `penetrance` and everyone else with probability `phenocopy` (`--penetrance`, `--phenocopy`).

### 2.5 Power, false positives and calibration

A test summarises its evidence as a P value. Three quantities describe how well it performs:

* **Type I error**: how often it reports a hit when there is nothing. A *calibrated* test has a false-positive rate equal to the level you set.
* **Power**: how often it reports a hit when there is something.
* **Multiple testing**: with 100,000 variants you test 100,000 hypotheses, so the threshold has to be stricter (e.g. Bonferroni, `0.05 / number of tests`).

Power is meaningless unless the type I error is under control, which is why phemulator also writes **null phenotypes** (`--n_null`): phenotypes with no introduced effect, analysed in exactly the same way. They tell you how large the largest P value you get *by chance* is, and that sets a fair threshold for every method.

### 2.6 Rare variants and burden/SKAT tests

A single rare variant seldom reaches significance. **Gene-based** tests combine the variants of a region:

* A **burden test** collapses the variants into one score per individual and tests that. It is powerful when the variants all push the trait **the same way**.
* **SKAT** tests the *variance* of the effects. It is more robust when some variants increase and others decrease the trait (mixed signs).

Phemulator lets you test this directly: `--rare_protective_fraction 0.5` reverses the sign of half the rare effects, which should hurt the burden test but not SKAT.

### 2.7 Why real genotypes matter

Neighbouring variants are correlated (linkage disequilibrium, LD). If the causal variant is in LD with others, the scan will report several variants in the region, and whether that counts as finding the signal depends on your rules. Phemulator's truth file records the exact causal variants and the region they came from, so you can decide and be consistent.

---

## 3. Getting started

### Install

```bash
pip install .            # from a clone of the repository
phemulator --help
```

### What you need

1. **Genotypes** in BGEN 1.2 format, 8-bit, **unphased**, with an index (`.bgi`). VCF and PLINK 2 `.pgen` (with `.pvar` and `.psam`; needs `pip install ".[pgen]"`) also work. `phemulator index file.bgen` builds a missing index.
2. **Regions**: a tab-separated BED file with four columns (chromosome, start, stop, name). A region is where causal variants will be drawn from: a gene, a CDS, a window.

The repository ships a tiny synthetic dataset to practise on:

```
examples/toy.bgen    50 individuals, three regions
examples/toy.bed     REG_A (chr 1), REG_B (chr 1), REG_C (chr 2)
```

(Only 50 individuals, so the numbers below are noisy. Treat them as an illustration of the *output*, not of statistics.)

---

## 4. Examples

All examples use these shortcuts:

```bash
BGEN=examples/toy.bgen
BED=examples/toy.bed
```

### Example 1: the smallest possible run

```bash
phemulator --bgen_file_path $BGEN --bed_regions_path $BED --my_chr all \
           --num_sim 3 --seed 1 --out ex1 --name ex1
```

```
Read 3 region(s) from examples/toy.bed.
Validated regions in 0.00s; 2 match the criteria.
Simulation 1 of 3: region REG_A
Simulation 2 of 3: region REG_C
Simulation 3 of 3: region REG_C
```

What happened:

* Phemulator scanned the genotypes and kept the regions with at least 2 rare and 1 common variant (the defaults). `REG_B` has only common variants, so it was dropped.
* For each of the 3 simulations it picked a valid region at random, drew 2 rare and 1 common causal variants in it, drew their effects (rare: mean 2.0, SD 0.3; common: mean 0.3, SD 0.01), and computed `y = Σ β g + noise`.
* `--seed 1` makes the run repeatable.

Files in `ex1/`:

| File | What it contains |
|---|---|
| `phenotypes_ex1.csv` | One row per individual, one column per simulated phenotype (`y_1`, `y_2`, ...) |
| `ex1.pheno` | The same, in the format PLINK 2 reads (`#IID`) |
| `ex1.json` | **The truth**: settings, the region and the causal variants of every simulation |

### Example 2: choose the heritability instead of the noise

```bash
phemulator --bgen_file_path $BGEN --bed_regions_path $BED --my_chr all \
           --num_sim 2 --seed 1 --h2 0.1 --out ex2 --name ex2
```

In `ex2/ex2.json` each causal variant now has two effect sizes:

```
v_1_1450  rare    eff 1.609   maf 0.02   eff_scaled 1.074
v_1_1300  rare    eff 2.272   maf 0.01   eff_scaled 1.516
v_1_1075  common  eff 0.304   maf 0.27   eff_scaled 0.203
```

`eff` is what was drawn; `eff_scaled` is the same effect in standard deviations of the final phenotype. Because the genetic value was rescaled to explain 10 % of the variance, a variant with `eff_scaled = 1.5` is a *very* strong one in this tiny cohort. This is also your first lesson: **realistic effects are far smaller than the defaults**; with `--h2` the total variance explained is fixed, and the effect sizes follow from it.

### Example 3: a case-control trait

```bash
phemulator --bgen_file_path $BGEN --bed_regions_path $BED --my_chr all \
           --num_sim 2 --seed 1 --h2 0.2 --prevalence 0.2 --out ex3 --name ex3
```

`phenotypes_ex3.csv` now holds 0/1 (control/case), and the `.pheno` file uses PLINK's coding 1/2. The JSON also records what the model implies:

```
v_1_1075  common  penetrance_g0 0.125  penetrance_g1 0.28  penetrance_g2 0.0   odds_ratio_carrier 2.579
```

Reading it: people with no copy of the allele are cases 12.5 % of the time, heterozygotes 28 %, and the carrier odds ratio is about 2.6. (`penetrance_g2` is 0 here only because the toy cohort has almost nobody with two copies. A missing value means the genotype class does not occur.)

Do not be surprised that the observed prevalence differs a little from 0.2 in 50 individuals; it will match closely in a real cohort.

### Example 4: effects of mixed sign (burden versus SKAT)

```bash
phemulator --bgen_file_path $BGEN --bed_regions_path $BED --my_chr all \
           --num_sim 2 --seed 1 --h2 0.1 --rare_protective_fraction 0.5 \
           --n_null 5 --mask_causal --out ex4 --name ex4
```

Three new things:

* `--rare_protective_fraction 0.5`: each rare effect has its sign reversed with probability 0.5. In the JSON each variant has `protective: true/false`, and the negative ones have `eff < 0`:

  ```
  v_1_1450  rare    eff -1.609  protective true
  v_1_1300  rare    eff  2.134  protective false
  ```
* `--n_null 5`: writes 5 extra phenotypes (`ex4.null.pheno`) with no introduced effect, for calibration.
* `--mask_causal`: writes `ex4.causal_variants.txt`, the list of causal variant IDs, so you can analyse the data **without** them (`plink2 --exclude ex4.causal_variants.txt`). This asks the harder question: can the method find the signal through LD alone, when the causal variant itself was not genotyped?

### Example 5: define your own variant classes

Sometimes "rare and common" is too coarse. You can define classes by MAF range, by an annotation label (loss-of-function, missense, ...), or both:

```bash
phemulator --bgen_file_path $BGEN --bed_regions_path $BED --my_chr all --h2 0.1 --num_sim 5 \
           --class name=rarest,num=1,maf_max=0.015,eff_mean=2.0 \
           --class name=intermediate,num=1,maf_min=0.015,maf_max=0.1,eff_mean=0.8,coding=dominant \
           --class name=common,num=1,maf_min=0.1,eff_mean=0.2,eff_std_dev=0.02,protective_fraction=0.3 \
           --out ex5 --name ex5
```

With an annotation table (columns `variant_id` and `class`) you can use labels:

```
variant_id    class
v_1_1300      lof
v_1_1450      missense
...
```

```bash
phemulator ... --annotation_file annotation.tsv \
           --class name=lof,num=1,label=lof,maf_max=0.05,eff_mean=2.0 \
           --class name=missense,num=2,label=missense,eff_mean=0.8,protective_fraction=0.3
```

Each class draws its own `num` distinct variants from the region, and the JSON records the class (`type`) and the label (`annotation`) of every causal variant.

### Example 6: spike a signal into a real phenotype

If you already have a real phenotype (a blood measure, say) you may want to ask: *if a variant with this effect existed in my data, would my pipeline see it?* That is **spike-in**:

```bash
phemulator --bgen_file_path cohort.bgen --bed_regions_path genes.bed --my_chr all \
           --phenotype_file pheno.tsv --pheno_column ldl --h2 0.02 --num_sim 100 --out spike
```

The output phenotype is `sqrt(1 − h²) · z(real) + sqrt(h²) · z(genetic value)`: the real phenotype keeps its noise, covariate effects and relatedness, and the introduced variants explain `h²` of the final variance. Individuals missing the phenotype stay `NA`.

### Example 7: non-additive effects and epistasis

So far every copy of the allele adds the same amount. Biology is not always that polite.

**Dominance.** Give each genotype its own value with a three-number coding for genotypes 0, 1, 2:

```bash
phemulator ... --h2 0.1 --common_coding 0:1:0      # overdominant: only heterozygotes shift the trait
phemulator ... --h2 0.1 --rare_coding dominant     # (0, 1, 1)
```

`additive` is `0:1:2`, `dominant` is `0:1:1`, `recessive` is `0:0:1`. A coding can also be set per class (`coding=0:1:0` in `--class`).

**Epistasis.** An interaction between two variants adds `β · c(g_a) · c(g_b)` to the genetic value, where `c` is each variant's coding:

```bash
phemulator ... --h2 0.1 --num_common 2 --epistasis num=1,eff_mean=1.0,eff_std_dev=0,among=common
```

The pair is drawn among the causal variants of the named classes (here the common ones, so you need at least two). The pairs and their effects are written to `epistatic_pairs` in the JSON.

**How much of the signal is which?** With either option each simulation gets a `variance_partition`:

```
"variance_partition": {"additive": 0.0375, "dominance": 0.9625, "epistasis": 0.0}
```

(From `--num_rare 0 --num_common 1 --common_coding 0:1:0` on the toy data: one overdominant variant with MAF 0.4 is almost purely dominance variance. With the default two additive rare variants as well, the additive share is about 0.97 instead, because their effects dominate.)

These are the realised shares of the genetic variance: what a linear model on the 0/1/2 genotypes could explain, what a heterozygote term adds, and what is left over, which is interaction. This is the thing to look at before judging a method: a standard additive scan only sees the first share, so a strongly overdominant or epistatic architecture will look "low powered" for reasons that have nothing to do with the method. (For example, two common causal variants with a product term gave 0.90 additive and 0.10 epistatic on the toy data. Even a pure interaction usually has an additive part, because `g_a · g_b` correlates with each genotype alone unless both allele frequencies are 0.5.) Rare variants are poor candidates: almost nobody carries two copies, or two rare variants at once.

Note what `--h2` means now: the variance explained by the causal variants in the **broad** sense (additive + dominance + interaction), not the narrow-sense heritability a GWAS estimates.

---

## 5. Closing the loop: analyse and score

Simulating is the easy half. The point is to check a method. A typical workflow, with PLINK 2 as the analysis tool:

```bash
# 1. simulate real and null phenotypes, and keep the truth
phemulator --bgen_file_path cohort.bgen --bed_regions_path genes.bed --my_chr 1 \
           --num_sim 100 --n_null 100 --h2 0.02 --out sim --name run

# 2. analyse each phenotype with the tool under test (here PLINK 2; one run per phenotype)
plink2 --bgen cohort.bgen ref-first --pheno sim/run.pheno --glm allow-no-covars --out res/run
plink2 --bgen cohort.bgen ref-first --pheno sim/run.null.pheno --glm allow-no-covars --out res/null

# 3. score against the truth
phemulator score --truth sim/run.json --format plink2 \
                 --results "res/run.{phenotype}.glm.linear" \
                 --null    "res/null.n_{index}.glm.linear" \
                 --curves out/plink --plot
```

(File names depend on your `--out` prefix; adjust the patterns accordingly. `{phenotype}` stands for `y_1`, `y_2`, ... and `{index}` for the number, and the null phenotypes are called `n_1`, `n_2`, .... Formats for PLINK 2, rvtests and a generic TSV are supported.)

`phemulator score` reports, for example:

| Column | Meaning |
|---|---|
| `power_variant` | share of causal variants whose P value passes Bonferroni |
| `power_region_bonferroni` | share of simulations in which the causal region has a hit |
| `power_calibrated` | the same, but the threshold comes from the **null phenotypes**, so methods are compared at the same false-positive rate |
| `false_discovery_proportion` | share of significant variants outside the causal region |
| `type_I_p005`, `fwer_bonferroni` | null behaviour: are you calibrated? |
| `auc_variant`, `auc_region` | how often a causal variant (or region) is ranked above a non-causal one (0.5 = chance, 1 = perfect). Needs no threshold. |

For runs with `--epistasis` add `--pairs` (and `--pair-null`) to score a pairwise interaction scan against the introduced pairs; the README describes the columns. `--curves` also writes ROC and power curves; `phemulator plot` overlays several tools in one figure.

**Rule of thumb:** look at type I error first, power second, AUC for the ranking. A powerful but miscalibrated method is not a good method.

---

## 6. More realistic data: relatedness and structure

Real cohorts contain related individuals and a polygenic background: thousands of variants each of tiny effect. A method that ignores this can report many false positives. Phemulator can add such a background so you can test it:

```bash
phemulator ... --h2 0.02 --h2_background 0.4 --kinship_file cohort.rel   # relationship matrix
phemulator ... --h2 0.02 --h2_background 0.4 --background_variants 2000  # or random variants
```

Now the variance has three parts: `h2` (causal variants you introduced), `h2_background` (polygenic, correlated between relatives) and the rest (noise). On a red deer cohort, a plain linear scan of null phenotypes had a genomic inflation factor λ<sub>GC</sub> of about 3.5 (it should be 1), a mixed model with the same relationship matrix brought it back to 1.00, and rvtests with its own kinship estimate gave 1.01 to 1.03. That is the kind of question phemulator is built to answer.

---

## 7. Mistakes to avoid

* **Reading `h2` as the heritability of the trait.** It is the fraction explained by the causal variants you chose.
* **Trusting power without null phenotypes.** Always simulate `--n_null` and check calibration.
* **Phased BGEN.** The reader accepts unphased files only; the error message tells you how to erase the phase with PLINK 2, or use VCF.
* **Too-demanding regions.** If no region has enough rare and common variants, the run stops with a message. Lower `--num_rare`/`--num_common`, or widen the regions.
* **Very rare variants with recessive coding.** Almost nobody carries two copies; the genetic value may have no variance and the run will stop.
* **One seed, one conclusion.** Vary `--seed` and use many simulations (100 or more) before believing a power number; a power of 0.8 estimated from 10 simulations has a standard error of about 0.13.

---

## 8. Glossary

| Term | Meaning |
|---|---|
| Allele, genotype | A variant form of a site; the number of copies (0/1/2) an individual carries |
| MAF | Minor allele frequency, at most 0.5 |
| Effect size (β) | Change in the trait per copy of the allele |
| Additive model | Effects add up across copies and across variants |
| h² | Share of phenotype variance explained by the causal variants |
| Liability threshold | Binary trait obtained by thresholding a continuous liability |
| Dominance | Heterozygotes do not sit midway between the homozygotes |
| Epistasis | The effect of one variant depends on the genotype at another |
| Penetrance | P(case \| genotype) |
| LD | Correlation between neighbouring variants |
| Burden test | Collapses rare variants into one score; best when effects share a sign |
| SKAT | Variance-component test; robust to mixed signs |
| Null phenotype | A phenotype with no introduced effect, used to calibrate |
| λ<sub>GC</sub> | Genomic inflation: median χ² of the null divided by its expected value (1 = calibrated) |
| Power | Probability of detecting a real effect |
| AUC | Probability that a true signal is ranked above a non-signal |

---

## 9. Where to go next

* `README.md` lists every option.
* `shiny/` contains an interactive **parameter explorer**: move sliders and see how effects, noise and variance explained change before running anything.
* `workflows/README.md` describes the validation of the tool and comparisons with PLINK 2 and rvtests on red deer and 1000 Genomes data.
* The motivating study: Kierczak *et al.*, *Contribution of rare whole-genome sequencing variants to plasma protein levels and the missing heritability*, Nat Commun 13, 2532 (2022).
