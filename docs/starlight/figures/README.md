# Figure legends and source data

Both figures use the processed differential expression results for study GSE42872, which compared three paired A375 melanoma cultures after 24 h of vemurafenib or vehicle. The gene set collection is WikiPathways release 2026-12-01-806461a1b52c. The contrast is treatment versus vehicle.

## Figure 1. Pathway over-representation

The eight pathways with the smallest Benjamini–Hochberg-adjusted P values are shown. The one-sided hypergeometric test used the downregulated list (adjusted P ≤ 0.05 and log2 fold change ≤ −1) and tested-gene background. There were 262 annotated selected genes and 7,983 annotated genes in the background. The x axis shows the ratio of the pathway fractions in the two groups. The dashed line marks a ratio of one. The diamond denotes DNA replication (WP466), which contains 23 selected genes. The source table is `ora-source.csv`.

## Figure 2. DNA replication in the ranked expression profile

Genes were ordered by the signed t statistic. The plotted GSEA input contains 18,037 ranked genes, including 41 WP466 members marked by ticks. The dot marks the minimum running score and the triangle marks CDK2. The normalized enrichment score was −2.74 and the Benjamini–Hochberg-adjusted P value was 1.12 × 10⁻⁸ (fgsea 1.38.0, weight exponent 1, seed 42). The plotting coordinates and ranked membership table are provided in `gsea-curve.csv` and `gsea-ranks.csv`.

Figures are 183 mm wide. The PDF and SVG retain text and vector marks. TIFF exports are 600 dpi.
