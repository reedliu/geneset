# geneset

<img src="docs/geneset-hex.png" width="120" align="right" alt="geneset hex logo" />

[![CRAN version](https://www.r-pkg.org/badges/version/geneset)](https://cran.r-project.org/package=geneset)
[![R package checks](https://github.com/reedliu/geneset/actions/workflows/check.yaml/badge.svg?branch=master)](https://github.com/reedliu/geneset/actions/workflows/check.yaml)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/geneset)](https://cran.r-project.org/package=geneset)

Find gene sets for your organism in R, reuse a specific annotation release, and pass the sets to genekitr for enrichment analysis.

[User guide](https://reedliu.github.io/geneset/) · [Database coverage](https://reedliu.github.io/geneset/libraries.html#library-coverage) · [Species search](https://reedliu.github.io/geneset/species.html)

## Install and try

### CRAN release

```r
install.packages("geneset")
```

### Current version from GitHub

The examples below use the GitHub version, which supports release selection.

```r
install.packages("remotes")
remotes::install_github("reedliu/geneset")
```

### Look up a pathway

Find the genes in the human DNA replication pathway using a fixed WikiPathways release.

```r
sets <- geneset::getWiki("human", version = "2026-12-01-806461a1b52c")
pathway <- subset(sets$geneset_name, id == "WP466")
members <- head(subset(sets$geneset, id == "WP466"), 3)

print(pathway, row.names = FALSE)
print(members, row.names = FALSE)
```

```text
    id            name
 WP466 DNA replication

    id  gene
 WP466  1017
 WP466 10714
 WP466 10926
```

`geneset_name` holds the pathway label. `geneset` holds its member IDs, here NCBI Gene IDs. [Quick start](https://reedliu.github.io/geneset/look-up.html)

## Basic

| Task | What you get |
| --- | --- |
| Find gene sets by database and organism | GO, KEGG, Reactome, WikiPathways, MSigDB, Enrichr, and protein, expression, and disease collections. [Gene-set catalog](https://reedliu.github.io/geneset/libraries.html) |
| Search for a species | Use `annotationCatalog("human")` to check databases and gene ID types, or `supportedSpecies("getGO", compact = TRUE)` to list one row per species. [Species search](https://reedliu.github.io/geneset/species.html) |
| Check gene IDs before analysis | See how many selected genes match the collection and how many tested genes contribute to the ORA background. [ID and background example](https://reedliu.github.io/geneset/enrichment.html#run-ora-on-the-downregulated-genes) |
| Save an annotation release | Find a release ID with `annotationVersions()`. For KEGG, filter by category and organism. [Annotation versions](https://reedliu.github.io/geneset/enrichment.html#annotationversions) |

## Workflows

| Task | What you get |
| --- | --- |
| Run ORA and GSEA with genekitr | Follow the same DNA replication pathway through a real drug-response dataset. [Worked analysis](https://reedliu.github.io/geneset/enrichment.html) |
| Compare two releases | Use `compareGeneSets()` to see which members were retained, added, or removed. [Compare gene sets](https://reedliu.github.io/geneset/enrichment.html#comparegenesets) |
| Use GO for your own species | Turn your annotation file into GO sets with `makeGO()`, then run ORA or GSEA and plot the results. [Custom GO walkthrough](https://reedliu.github.io/geneset/enrichment.html#custom-go) |
| Import your own gene sets | Read GMT, Excel or text files with `makeGeneSet()`. [Custom gene-set example](https://reedliu.github.io/geneset/enrichment.html#makegeneset) |

## Support and citation

For a bug report, include a short example and the output of `sessionInfo()`. [Report an issue](https://github.com/reedliu/geneset/issues) · [Changelog](NEWS.md) · [License](LICENSE.md)

Liu, Y. *geneset: Get Gene Sets for Gene Enrichment Analysis*. [CRAN package record](https://cran.r-project.org/package=geneset)
