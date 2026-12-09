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
            phenotype: the planted genetic value is added to it instead of to simulated noise, so
            its covariate effects, relatedness and population structure are kept. With ``h2`` the
            result is ``sqrt(1 - h2) * z(real) + sqrt(h2) * z(genetic)`` (``z`` = standardised), i.e.
            the planted part explains ``h2`` of the variance; without ``h2`` the raw effects are
            added to the real phenotype in its own units. Individuals without a real phenotype get
            NA. Not combined with ``prevalence``.
        out: Output directory.
        seed: Random seed (None = nondeterministic).
        h2: Target variance explained by the causal variants (0 < h2 < 1). If set, the
            genetic value is standardised and scaled to h2, noise has variance 1 - h2,
            and err_mean/err_sd are ignored. Effects are then reported as ``eff_scaled``.
        prevalence: If set (0 < p < 1), the trait is binary (liability threshold model):
            the top ``p`` fraction of liability become cases.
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
    out: str = "./out"
    seed: Optional[int] = None
    h2: Optional[float] = None
    prevalence: Optional[float] = None
    alpha: Optional[float] = None

    def to_dict(self):
        return asdict(self)
