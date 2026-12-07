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
