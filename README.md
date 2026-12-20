# Gene Length Bias in Enrichment Analysis

> Every gene in the simulation has the same fold change and the same chance of being differential. The long ones are detected 78% of the time, the short ones 32%, and "long gene" categories come out enriched 40% of the time.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated RNA-seq by `demo.py`: detection power against gene length, enrichment p-values for three kinds of gene set under two tests, and how often each test calls a category enriched when nothing is.

## Why This Exists

A longer transcript collects more reads at the same expression level. More reads means less shot noise, which means a tighter estimate of the fold change, which means more power at the same true effect. Nothing about this is wrong — it is how counting works. It becomes wrong at the next step, when the list of significant genes is fed to a hypergeometric test that assumes every gene had an equal chance of getting there.

## How It Works

| Function | What it does |
|----------|--------------|
| `simulate_experiment` | Negative-binomial counts; expression and length are independent, and which genes are differential is chosen without reference to either |
| `differential_expression` | A plain t-test on log2 CPM |
| `benjamini_hochberg` | FDR control at 5% |
| `make_gene_sets` | Random sets plus sets built deliberately from long or short genes — none enriched for truly differential genes |
| `hypergeometric_enrichment` | The standard test: more hits in this set than chance? |
| `length_matched_enrichment` | GOseq's idea by resampling: the null is sets with the *same length profile*. Within a bin that is a hypergeometric draw, so the whole null is ten vectorised calls |

## Results

8,000 genes, 6 vs 6 samples, 20% of genes truly differential at the same fold change, 8 replicate experiments.

| Length decile | Median length | Truly differential genes detected |
|---------------|---------------|-----------------------------------|
| 1  | 753 bp   | 32.4% |
| 3  | 1,346 bp | 46.2% |
| 5  | 2,174 bp | 55.8% |
| 7  | 3,010 bp | 63.2% |
| 10 | 5,431 bp | **77.7%** |

A gene seven times longer is twice as likely to be found, at an identical true effect.

Now the enrichment step. None of these categories is enriched for truly differential genes — all sit at the 20% background rate:

| Category type | Mean gene length | True DE fraction | Called enriched by hypergeometric | by length-matched test |
|---------------|------------------|------------------|-----------------------------------|------------------------|
| short-gene set | 629 bp   | 0.200 | 0.0%  | 2.1% |
| random set     | 2,401 bp | 0.200 | 3.1%  | 3.4% |
| long-gene set  | 6,783 bp | 0.192 | **39.6%** | **0.0%** |

Four out of ten long-gene categories are declared significantly enriched at p < 0.05, with no enrichment of any kind in the underlying biology. The length-matched test, given the same hit list, calls none of them. Both tests behave correctly on random categories (3.1% and 3.4%).

Note the other end too: short-gene categories are never called enriched by the hypergeometric test. The bias does not just add false positives for long categories — it buries real signal in short ones.

## When NOT to Use This

- **When the DE method already models counts properly.** DESeq2 and edgeR still have more power for high-count genes; the bias is in the counting, not the test. It is smaller than with a log-CPM t-test, not absent.
- **With gene sets that are genuinely length-biased *and* genuinely enriched.** Ribosomal and mitochondrial genes are short; neuronal and ECM genes are long. Correcting removes the artefact and some real signal with it — report both results.
- **For GSEA-style rank-based analyses.** They have a different, related problem: the ranking metric is also length-dependent. Length-matched permutation applies there too, but this hypergeometric correction does not.
- **For single-cell data.** Full-length protocols have this bias; 3'-tagged UMI protocols largely do not, since each transcript contributes one count regardless of length.

## The Uncomfortable Truth

The hypergeometric test asks "are there more hits here than you would expect by chance?" and answers it using a null in which every gene is equally likely to be a hit. That assumption is false in every RNA-seq experiment ever run, and it fails in a direction that correlates with gene function — which is exactly what makes the resulting categories look biologically meaningful. The correction has existed since 2010, takes ten lines, and the uncorrected test is still the default in most enrichment tools.

## Further Reading

- Benjamini Y. & Hochberg Y. "Controlling the false discovery rate: a practical and powerful approach to multiple testing." Journal of the Royal Statistical Society B (1995).
- Oshlack A. & Wakefield M. J. "Transcript length bias in RNA-seq data confounds systems biology." Biology Direct (2009).
- Young M. D., Wakefield M. J., Smyth G. K. & Oshlack A. "Gene ontology analysis for RNA-seq: accounting for selection bias." Genome Biology (2010).
- Gao L., Fang Z., Zhang K., Zhi D. & Cui X. "Length bias correction for RNA-seq data in gene set analyses." Bioinformatics (2011).
- Mi G., Di Y., Emerson S., Cumbie J. S. & Chang J. H. "Length bias correction in gene ontology enrichment analysis using logistic regression." PLoS ONE (2012).
