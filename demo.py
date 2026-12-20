"""Show that gene length drives detection power, and that standard enrichment
testing turns that into enriched categories. Writes figures/demo.png and
results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from length_bias import (simulate_experiment, differential_expression,
                         benjamini_hochberg, make_gene_sets,
                         hypergeometric_enrichment, length_matched_enrichment)

SEED = 73
N_GENES = 8000
N_REPS = 8
N_BINS = 10


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    power_rows, enrich_rows = [], []
    first = None
    for rep in range(N_REPS):
        exp = simulate_experiment(rng, N_GENES)
        de = differential_expression(exp)
        hits = benjamini_hochberg(de["pvalue"])
        length = exp["length"]
        edges = np.quantile(length, np.linspace(0, 1, N_BINS + 1))
        edges[-1] += 1
        decile = np.digitize(length, edges[1:-1])

        for d in range(N_BINS):
            in_bin = decile == d
            truly_de = in_bin & exp["is_de"]
            power_rows.append(dict(table="power", rep=rep, decile=d,
                                   median_length=float(np.median(length[in_bin])),
                                   power=float(hits[truly_de].mean()),
                                   hit_rate=float(hits[in_bin].mean())))

        sets, labels = make_gene_sets(rng, length)
        for gene_set, label in zip(sets, labels):
            p_hyper, k = hypergeometric_enrichment(gene_set, hits, N_GENES)
            p_matched, _, expected = length_matched_enrichment(
                rng, gene_set, hits, length)
            truly_de_in_set = float(exp["is_de"][gene_set].mean())
            enrich_rows.append(dict(
                table="enrichment", rep=rep, set_type=label,
                mean_length=float(length[gene_set].mean()),
                hits_in_set=k, expected_length_matched=expected,
                p_hypergeometric=p_hyper, p_length_matched=p_matched,
                true_de_fraction=truly_de_in_set))
        if rep == 0:
            first = (exp, de, hits, length, decile)

    power = pd.DataFrame(power_rows)
    enrich = pd.DataFrame(enrich_rows)

    power_summary = (power.groupby("decile", as_index=False)
                          .agg(median_length=("median_length", "mean"),
                               power=("power", "mean"),
                               hit_rate=("hit_rate", "mean")))
    enrich_summary = (enrich.groupby("set_type", as_index=False)
                            .agg(mean_length=("mean_length", "mean"),
                                 mean_true_de_fraction=("true_de_fraction", "mean"),
                                 sig_hypergeometric=("p_hypergeometric",
                                                     lambda v: float((v < 0.05).mean())),
                                 sig_length_matched=("p_length_matched",
                                                     lambda v: float((v < 0.05).mean()))))
    pd.concat([power_summary.assign(table="power"),
               enrich_summary.assign(table="enrichment")],
              ignore_index=True).to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    ax = axes[0]
    ax.plot(power_summary.median_length, power_summary.power * 100, "o-")
    ax.set_xscale("log")
    ax.set_xlabel("Median gene length in the decile (bp)")
    ax.set_ylabel("Truly differential genes detected (%)")
    ax.set_title("Same fold change everywhere.\nOnly the power differs.")
    ax.grid(alpha=0.3, which="both")

    ax = axes[1]
    order = ["short-gene set", "random set", "long-gene set"]
    data_h = [-np.log10(enrich.loc[enrich.set_type == s, "p_hypergeometric"])
              for s in order]
    data_m = [-np.log10(enrich.loc[enrich.set_type == s, "p_length_matched"])
              for s in order]
    pos = np.arange(len(order))
    b1 = ax.boxplot(data_h, positions=pos - 0.18, widths=0.3, patch_artist=True)
    b2 = ax.boxplot(data_m, positions=pos + 0.18, widths=0.3, patch_artist=True)
    for box in b1["boxes"]:
        box.set_facecolor("#C44E52")
    for box in b2["boxes"]:
        box.set_facecolor("#4C72B0")
    ax.axhline(-np.log10(0.05), color="k", ls="--", lw=1)
    ax.set_xticks(pos, [s.replace(" ", "\n") for s in order], fontsize=8)
    ax.set_ylabel(r"$-\log_{10}$ enrichment p")
    ax.set_title("Red = hypergeometric, blue = length-matched\n(no set is truly enriched)")
    ax.grid(alpha=0.3, axis="y")

    ax = axes[2]
    x = np.arange(len(order))
    sub = enrich_summary.set_index("set_type").reindex(order)
    ax.bar(x - 0.18, sub.sig_hypergeometric * 100, 0.34, color="#C44E52",
           label="hypergeometric")
    ax.bar(x + 0.18, sub.sig_length_matched * 100, 0.34, color="#4C72B0",
           label="length-matched")
    ax.axhline(5, color="k", ls="--", lw=1)
    ax.set_xticks(x, [s.replace(" ", "\n") for s in order], fontsize=8)
    ax.set_ylabel("Categories called enriched (%)")
    ax.set_title("False positive rate by category type")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")

    fig.suptitle("Gene length bias: long genes are easier to detect, and that becomes biology",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(power_summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print()
    print(enrich_summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()
