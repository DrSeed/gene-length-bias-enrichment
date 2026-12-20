"""Gene length bias: why your enriched GO terms are full of long genes.

A long gene collects more reads, so its fold change is measured more precisely,
so it is likelier to pass a significance threshold — at the same true effect.
Any gene set that happens to contain long genes is then over-represented among
your hits, and a hypergeometric test will tell you so with great confidence.
"""
import numpy as np
from scipy import stats


def simulate_experiment(rng, n_genes=8000, n_samples=6, de_fraction=0.2,
                        log2_fc=0.8, dispersion=0.02, depth=5e5):
    """Negative-binomial RNA-seq counts for two groups.

    Expression level and gene length are independent; counts scale with both.
    Which genes are truly differential is chosen at random, with no reference
    to length at all.
    """
    length = rng.lognormal(np.log(2000), 0.6, size=n_genes)
    expression = rng.lognormal(0.0, 1.3, size=n_genes)
    base = expression * length
    base = base / base.sum() * depth

    is_de = rng.random(n_genes) < de_fraction
    direction = rng.choice([-1.0, 1.0], size=n_genes)
    fc = np.where(is_de, 2.0 ** (direction * log2_fc), 1.0)

    def counts(mu_vector):
        mu = np.repeat(mu_vector[:, None], n_samples, axis=1)
        # NB as a gamma-Poisson mixture: variance = mu + dispersion * mu^2
        shape = 1.0 / dispersion
        rate = shape / mu
        return rng.poisson(rng.gamma(shape, 1.0 / rate))

    group_a = counts(base)
    group_b = counts(base * fc)
    return dict(counts_a=group_a, counts_b=group_b, length=length,
                is_de=is_de, true_log2fc=np.log2(fc))


def differential_expression(exp):
    """A plain t-test on log2 CPM. Crude, and it shows the effect that matters
    here: more counts means a tighter estimate means more power."""
    a, b = exp["counts_a"], exp["counts_b"]
    cpm_a = np.log2(a / a.sum(axis=0, keepdims=True) * 1e6 + 1)
    cpm_b = np.log2(b / b.sum(axis=0, keepdims=True) * 1e6 + 1)
    t, p = stats.ttest_ind(cpm_a, cpm_b, axis=1)
    return dict(pvalue=np.nan_to_num(p, nan=1.0),
                log2fc=cpm_b.mean(axis=1) - cpm_a.mean(axis=1))


def benjamini_hochberg(p, alpha=0.05):
    """Standard BH: returns a boolean mask of rejected hypotheses."""
    n = len(p)
    order = np.argsort(p)
    thresh = alpha * (np.arange(1, n + 1)) / n
    passed = p[order] <= thresh
    k = np.flatnonzero(passed)
    mask = np.zeros(n, dtype=bool)
    if len(k):
        mask[order[: k[-1] + 1]] = True
    return mask


def make_gene_sets(rng, length, n_sets=60, set_size=120, n_long_sets=6,
                   n_short_sets=6):
    """Random gene sets, plus a few deliberately built from long or short
    genes. None of them is enriched for truly differential genes."""
    n_genes = len(length)
    order = np.argsort(length)
    sets, labels = [], []
    for i in range(n_long_sets):
        pool = order[-set_size * 4:]
        sets.append(rng.choice(pool, size=set_size, replace=False))
        labels.append("long-gene set")
    for i in range(n_short_sets):
        pool = order[: set_size * 4]
        sets.append(rng.choice(pool, size=set_size, replace=False))
        labels.append("short-gene set")
    for i in range(n_sets - n_long_sets - n_short_sets):
        sets.append(rng.choice(n_genes, size=set_size, replace=False))
        labels.append("random set")
    return sets, labels


def hypergeometric_enrichment(gene_set, is_hit, n_genes):
    """The standard test: are there more hits in this set than chance?"""
    k = int(is_hit[gene_set].sum())
    K = int(is_hit.sum())
    n = len(gene_set)
    return float(stats.hypergeom.sf(k - 1, n_genes, K, n)), k


def length_matched_enrichment(rng, gene_set, is_hit, length, n_draws=4000,
                              n_bins=10):
    """GOseq's idea, done by resampling: build the null from gene sets with the
    same length profile as this one, instead of from all genes equally.

    Within a length bin, drawing k genes and counting the hits is exactly a
    hypergeometric draw, so the whole null comes from `n_bins` vectorised
    calls rather than a loop over draws.
    """
    bins = np.quantile(length, np.linspace(0, 1, n_bins + 1))
    bins[-1] += 1
    gene_bin = np.digitize(length, bins[1:-1])
    wanted = np.bincount(gene_bin[gene_set], minlength=n_bins)

    null = np.zeros(n_draws, dtype=int)
    for b in range(n_bins):
        if not wanted[b]:
            continue
        in_bin = gene_bin == b
        good = int(is_hit[in_bin].sum())
        bad = int(in_bin.sum()) - good
        null += rng.hypergeometric(good, bad, int(wanted[b]), size=n_draws)

    observed = int(is_hit[gene_set].sum())
    pvalue = (np.sum(null >= observed) + 1) / (n_draws + 1)
    return float(pvalue), observed, float(null.mean())
