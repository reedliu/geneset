# geneset

[![CRAN version](https://www.r-pkg.org/badges/version/geneset)](https://cran.r-project.org/package=geneset)
[![R package checks](https://github.com/reedliu/geneset/actions/workflows/check.yaml/badge.svg?branch=master)](https://github.com/reedliu/geneset/actions/workflows/check.yaml)

Retrieve published gene sets for enrichment analysis in R. Choose a database and organism, then save the annotation release ID to reproduce your analysis.

**[geneset User Guide](https://reedliu.github.io/geneset/)**

## Install

```r
install.packages("geneset")
```

The guide covers version 1.0.0, currently available from GitHub.

```r
install.packages("remotes")
remotes::install_github("reedliu/geneset")
```

## First query

```r
sets <- geneset::getWiki("human")
head(sets$geneset)
```

The first column identifies the pathway. The second contains the member gene ID. Human WikiPathways uses NCBI Gene IDs.

## KEGG snapshot terms

KEGG gene set snapshots are derived from the Kyoto Encyclopedia of Genes and Genomes (© Kanehisa Laboratories) and are redistributed in .fst format solely for non-commercial academic research with written permission from Pathway Solutions Inc.

Commercial use of KEGG data or derived snapshots is strictly prohibited without obtaining a separate commercial license from Pathway Solutions Inc. (https://www.pathway.jp/).

- Kanehisa, M. and Goto, S. KEGG: Kyoto Encyclopedia of Genes and Genomes. *Nucleic Acids Res.* **28**, 27–30 (2000). [DOI](https://doi.org/10.1093/nar/28.1.27)
- Kanehisa, M., Furumichi, M., Sato, Y., Kawashima, M. and Ishiguro-Watanabe, M. KEGG for taxonomy-based analysis of pathways and genomes. *Nucleic Acids Res.* **51**, D587–D592 (2023). [DOI](https://doi.org/10.1093/nar/gkac963)
