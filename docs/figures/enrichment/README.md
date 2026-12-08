# Figure legends and source data

Both figures use the processed differential expression results for study GSE42872, which compared three paired A375 melanoma cultures after 24 h of vemurafenib or vehicle. The gene set collection is WikiPathways release 2026-12-01-806461a1b52c. The contrast is treatment versus vehicle.

## Figure 1. Pathway over-representation

The eight pathways with the smallest Benjamini–Hochberg-adjusted P values are shown. The one-sided hypergeometric test used the downregulated list (adjusted P ≤ 0.05 and log2 fold change ≤ −1) and tested-gene background. There were 262 annotated selected genes and 7,983 annotated genes in the background. The x axis shows the ratio of the pathway fractions in the two groups. The dashed line marks a ratio of one. The diamond denotes DNA replication (WP466), with 23 of 262 annotated selected genes and 41 of 7,983 annotated background genes (17.1-fold). The source table is `ora-source.csv`.

## Figure 2. DNA replication in the ranked expression profile

Genes were ordered by the signed t statistic. The plotted GSEA input contains 18,037 ranked genes, including 41 WP466 members marked by ticks. The circle marks the minimum running score (−0.853 at rank 16,389) and the triangle marks CDK2 (rank 17,919). The normalized enrichment score was −2.74 and the Benjamini–Hochberg-adjusted P value was 1.12 × 10⁻⁸ (fgsea 1.38.0, weight exponent 1, seed 42). The plotting coordinates and ranked membership table are provided in `gsea-curve.csv` and `gsea-ranks.csv`.

## Reproduce the figures

The initial R plotting draft was generated with Claude Painter and revised against the frozen source tables. From the repository root, run

```sh
Rscript docs/figures/enrichment/figure-code.R docs/figures/enrichment output
```

The figures are 183 mm wide and 105 mm tall. The PDF and SVG retain text and vector marks. PNG and TIFF exports are 600 dpi.


## Custom GO figures

The workflow schematic and the Lingula coverage plot were drafted with Claude Painter and checked against the guide and its source tables. The SVG of the schematic is editable. The coverage plot counts proteins with at least one exactly matched direct GO term per ontology in the Lingula v3.0 reference. Ontology memberships overlap. [Proteome and eggNOG assignments](https://doi.org/10.5281/zenodo.16916709)

```sh
Rscript docs/figures/enrichment/plot-lingula-coverage.R docs/figures/enrichment/lingula-go-coverage.csv output
```


## Lingula ORA results

The source table contains the six smallest Benjamini–Hochberg adjusted P values from the BP ORA. Point position shows fold enrichment. The dashed reference marks fold enrichment of 1. The right columns report the hit count and adjusted P value. The diamond highlights DNA replication, the term explored in the GSEA example. Claude Painter drafted the layout, which was rendered in R from the published source table. [Lingula workflow and inputs](https://reedliu.github.io/geneset/enrichment.html#custom-go)

```sh
Rscript docs/figures/enrichment/plot-lingula-ora.R docs/figures/enrichment/lingula-ora-top6.csv output
```
