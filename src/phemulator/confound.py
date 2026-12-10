"""Confounding by population structure: a phenotype component that follows the principal components.

Ancestry confounding makes every variant that differs in frequency between ancestry groups look
associated with a phenotype that differs between the groups. ``PCConfounder`` computes the top
principal components of the genotypes (of a random set of variants, like the variant background of
:mod:`phemulator.kinship`) and, for each phenotype, draws random weights on them. The confounder is
``c = z(sum_k w_k PC_k)`` (``z`` = standardised over individuals) and enters as ``sqrt(h2_confound) * c``
in the variance split ``h2 + h2_background + h2_confound + noise = 1``. An analysis that adjusts for
enough of the same PCs removes it; one that does not is inflated.
"""
import numpy as np


def ld_prune(geno, r2_max, window=50):
    """Indices of variants kept by greedy LD pruning: a variant is dropped if r^2 with any kept variant among
    the previous ``window`` rows exceeds ``r2_max``. Rows are assumed to be in genomic order."""
    geno = np.asarray(geno, dtype=np.float64)
    p = geno.mean(axis=1) / 2.0
    sd = np.sqrt(2 * p * (1 - p))
    z = np.where(sd[:, None] > 0, (geno - 2 * p[:, None]) / np.where(sd > 0, sd, 1)[:, None], 0.0)
    kept = []
    for i in range(len(z)):
        near = [j for j in kept if i - j <= window]
        if near and np.max((z[near] @ z[i] / z.shape[1]) ** 2) > r2_max:
            continue
        kept.append(i)
    return np.array(kept, dtype=int)


class PCConfounder:
    """Top ``k`` principal components of a variants x individuals genotype matrix (0/1/2)."""

    def __init__(self, geno, k, ld_prune_r2=0.0):
        geno = np.asarray(geno, dtype=np.float64)
        if ld_prune_r2 > 0:
            geno = geno[ld_prune(geno, ld_prune_r2)]
        if k < 1:
            raise ValueError("--confound_pcs must be at least 1")
        p = geno.mean(axis=1) / 2.0
        sd = np.sqrt(2 * p * (1 - p))
        ok = sd > 0
        if ok.sum() == 0:
            raise ValueError("no polymorphic variants available for the principal components")
        z = (geno[ok] - 2 * p[ok, None]) / sd[ok, None]
        self.n, self.n_variants = geno.shape[1], int(ok.sum())
        if k >= min(self.n, self.n_variants):
            raise ValueError(f"--confound_pcs {k} must be below both the number of individuals "
                             f"({self.n}) and of variants ({self.n_variants})")
        gram = z.T @ z / self.n_variants                       # individuals x individuals
        vals, vecs = np.linalg.eigh(gram)
        order = np.argsort(vals)[::-1][:k]
        pcs = vecs[:, order]
        for j in range(k):          # eigenvector signs are arbitrary (and platform dependent):
            pcs[:, j] *= np.sign(pcs[np.argmax(np.abs(pcs[:, j])), j]) or 1.0   # largest entry positive
        pcs = (pcs - pcs.mean(axis=0)) / pcs.std(axis=0)
        self.k = k
        self.pcs = pcs                                         # unit variance columns
        self.explained = (vals[order] / vals.sum()).tolist()   # share of the genotype variance per PC

    def draw(self, rng):
        """One confounder ``c`` (mean 0, variance 1) and the weights that made it."""
        w = rng.standard_normal(self.k)
        c = self.pcs @ w
        c = (c - c.mean()) / c.std()
        # weights are reported for the standardised confounder, so they sum (in squares) to 1
        w_unit = w / np.sqrt(np.sum(w ** 2))
        return c, w_unit
