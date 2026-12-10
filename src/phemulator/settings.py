"""Simulation settings (single source of defaults for the CLI and the API)."""
from dataclasses import asdict, dataclass
from typing import Optional


@dataclass
class Settings:
    """User-defined simulation parameters.

    Attributes:
        name: Simulation name; derived from the input files and date if empty.
        bed_regions_path: BED file (4 tab-separated columns) with candidate regions.
        bgen_file_path: BGEN 1.2 (8-bit) genotype file.
        threshold: Variants with MAF <= threshold are rare, otherwise common.
        my_chr: Chromosome of interest, or "all".
        num_common / num_rare: Causal variants drawn per simulation.
        rare_eff_mean / rare_eff_std_dev: Effect size distribution, rare variants.
        common_eff_mean / common_eff_std_dev: Effect size distribution, common variants.
        rare_protective_fraction / common_protective_fraction: Probability that a drawn effect has its
            sign reversed (protective instead of risk), per class. 0 (default) leaves effects as
            drawn; 0.5 gives effects of mixed sign, which matters for burden versus SKAT-type tests.
        err_mean / err_sd: Per-individual noise distribution.
        num_sim: Number of simulated phenotypes.
        n_null: Number of null phenotypes to write in separate files (``*.null.csv`` / ``*.null.pheno``):
            null phenotype ``n_i`` is a random permutation of simulated phenotype ``y_j`` with
            ``j = (i - 1) % num_sim + 1``. They give the calibration inputs for ``phemulator score``.
        phenotype_file / pheno_column / pheno_iid_column: Spike-in mode. A table (CSV/TSV) with a real
            phenotype: the introduced genetic value is added to it instead of to simulated noise, so
            its covariate effects, relatedness and population structure are kept. With ``h2`` the
            result is ``sqrt(1 - h2) * z(real) + sqrt(h2) * z(genetic)`` (``z`` = standardised), i.e.
            the introduced part explains ``h2`` of the variance; without ``h2`` the raw effects are
            added to the real phenotype in its own units. Individuals without a real phenotype get
            NA. Not combined with ``prevalence``.
        kinship_file / h2_background: Relatedness. ``kinship_file`` is a kinship or genomic
            relationship matrix (PLINK 2 ``--make-rel`` output, or a square CSV/TSV with ids as header
            and first column); ``h2_background`` is the share of the variance explained by a polygenic
            background ``u ~ N(0, K)`` shared among relatives. Needs ``h2``; the variance splits into
            ``h2`` (causal variants), ``h2_background`` and ``1 - h2 - h2_background`` (noise). With
            ``n_null`` the null phenotypes are then drawn from the background and noise only
            (permuting would destroy the relatedness). Not combined with ``phenotype_file``.
        background_variants / background_chr: Alternative to ``kinship_file``: build the background
            from this many random variants (MAF >= 0.01) of the chromosomes in ``background_chr``
            (comma-separated, default ``all`` = every chromosome that can be read as diploid), with
            normal effects on the standardised genotypes. Relatives share it through their genotypes;
            no matrix is needed. Also needs ``h2_background``.
        penetrance / phenocopy: Mendelian binary trait. An individual carrying at least one copy of
            any causal allele is a case with probability ``penetrance``, any other with probability
            ``phenocopy`` (default 0); there is no liability and no noise model, so ``h2``,
            ``prevalence`` and backgrounds are not used. The prevalence follows from the carrier
            frequency.
        n_cases / n_controls: Case-control ascertainment of a binary trait (``prevalence`` or
            ``penetrance``): per phenotype this many cases and controls are sampled at random from
            the cohort; everyone else gets NA. The realised penetrance in the JSON describes the
            whole cohort (the population), not the ascertained sample.
        rare_coding / common_coding: How genotypes enter the genetic value: ``additive`` (0/1/2),
            any three genotype values such as ``0:1:0`` (overdominant),
            ``dominant`` (carrier of at least one effect allele = 1) or ``recessive`` (two copies = 1).
        mask_causal: Also write ``<name>.causal_variants.txt`` (one variant id per line, ready for
            ``plink2 --exclude``) so that downstream analyses can run without the causal variants and
            must find them through LD.
        out: Output directory.
        seed: Random seed (None = nondeterministic).
        h2: Target variance explained by the causal variants (0 < h2 < 1). If set, the
            genetic value is standardised and scaled to h2, noise has variance 1 - h2,
            and err_mean/err_sd are ignored. Effects are then reported as ``eff_scaled``.
        prevalence: If set (0 < p < 1), the trait is binary (liability threshold model):
            the top ``p`` fraction of liability become cases.
        annotation_file / classes: Variant classes (see :mod:`phemulator.classes`): a table with a
            ``class`` label per variant and a list of class definitions (name, num, label, maf_min,
            maf_max, eff_mean, eff_std_dev, protective_fraction, coding) that replaces the
            rare/common pair (num_rare, rare_eff_mean, ... are then ignored).
        epistasis: Interaction definitions (num, eff_mean, eff_std_dev, among): pairs of causal variants
            whose coded genotypes multiply, added to the genetic value (see :mod:`phemulator.classes`).
        h2_confound / confound_pcs / confound_variants / confound_chr / confound_ld_prune: Confounding by
            population structure: a share ``h2_confound`` of the variance follows ``confound_pcs``
            principal components computed from ``confound_variants`` random variants (LD-pruned at r^2
            ``confound_ld_prune`` if > 0; see :mod:`phemulator.confound`).
        alpha: If set, every drawn effect is multiplied by ``(2 p (1 - p)) ** (alpha / 2)``
            (``p`` = the variant's allele frequency), a continuous frequency dependence on top
            of the rare/common distributions. ``alpha = -1`` makes every variant explain about
            the same variance (rarer variants get larger effects); 0 or unset leaves them as drawn.
    """
    name: str = ""
    bed_regions_path: str = "data/cds_test.bed"
    bgen_file_path: str = ""
    threshold: float = 0.05
    my_chr: str = "1"
    num_common: int = 1
    num_rare: int = 2
    rare_eff_mean: float = 2.0
    rare_eff_std_dev: float = 0.3
    common_eff_mean: float = 0.3
    common_eff_std_dev: float = 0.01
    rare_protective_fraction: float = 0.0
    common_protective_fraction: float = 0.0
    err_mean: float = 0.05
    err_sd: float = 0.01
    num_sim: int = 1
    n_null: int = 0
    phenotype_file: str = ""
    pheno_column: str = ""
    pheno_iid_column: str = "IID"
    mask_causal: bool = False
    penetrance: Optional[float] = None
    phenocopy: float = 0.0
    n_cases: int = 0
    n_controls: int = 0
    rare_coding: str = "additive"
    common_coding: str = "additive"
    out: str = "./out"
    seed: Optional[int] = None
    h2: Optional[float] = None
    prevalence: Optional[float] = None
    alpha: Optional[float] = None
    kinship_file: str = ""
    h2_background: float = 0.0
    background_variants: int = 0
    background_chr: str = "all"
    h2_confound: float = 0.0
    confound_pcs: int = 0
    confound_variants: int = 10000
    confound_chr: str = "all"
    confound_ld_prune: float = 0.0
    annotation_file: str = ""
    classes: Optional[list] = None
    epistasis: Optional[list] = None

    @property
    def binary(self):
        return self.prevalence is not None or self.penetrance is not None

    def to_dict(self):
        return asdict(self)
