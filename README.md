# geneset

<img src="https://reedliu.github.io/geneset/geneset-hex.png" width="120" align="right" alt="geneset hex logo" />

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

The examples require geneset 1.0.0 or later. Use GitHub if your CRAN mirror still offers an older version.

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

## Functions

| Task | Functions |
| --- | --- |
| Find species, Enrichr libraries and releases | `findSets()` · [Search guide](https://reedliu.github.io/geneset/species.html#search-in-r) |
| Get pathways and biological functions | `getGO()`, `getKEGG()`, `getReactome()`, `getWiki()` · [Pathways and functions](https://reedliu.github.io/geneset/libraries.html#getgo) |
| Get gene sets from MSigDB, Enrichr and MeSH | `getMsigdb()`, `getEnrichrdb()`, `getMesh()` · [Curated collections](https://reedliu.github.io/geneset/libraries.html#getmesh) |
| Get protein, network and expression sets | `getComplexPortal()`, `getInterPro()`, `getRhea()`, `getSTRING()`, `getBgee()`, `getHPA()` · [Proteins and expression](https://reedliu.github.io/geneset/libraries.html#getinterpro) |
| Get disease and phenotype sets | `getDO()`, `getDisGeNET()`, `getNCG()`, `getCOVID19()`, `getHPO()`, `getOrphadata()` · [Disease and phenotype](https://reedliu.github.io/geneset/libraries.html#getdo) |
| Import existing gene sets | `readSets()` imports GMT, Excel, text files or R tables of set members. [Import example](https://reedliu.github.io/geneset/enrichment.html#makegeneset) |
| Build GO sets for your species | `buildGOSets()` groups genes by GO term from a gene-to-GO table, eggNOG-mapper or InterProScan. [Custom GO walkthrough](https://reedliu.github.io/geneset/enrichment.html#custom-go) |
| Compare gene-set members | `compareGeneSets()` shows retained, added and removed genes. [Compare two releases](https://reedliu.github.io/geneset/enrichment.html#comparegenesets) |

Use [the enrichment walkthrough](https://reedliu.github.io/geneset/enrichment.html) to check gene IDs and run ORA or GSEA with genekitr.

## Support and citation

For a bug report, include a short example and the output of `sessionInfo()`. [Report an issue](https://github.com/reedliu/geneset/issues) · [Changelog](NEWS.md) · [License](https://github.com/reedliu/geneset/blob/master/LICENSE.md)

Liu, Y. *geneset: Get Gene Sets for Gene Enrichment Analysis*. [CRAN package record](https://cran.r-project.org/package=geneset)
