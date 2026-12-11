# geneset

<img src="https://reedliu.github.io/geneset/geneset-hex.png" width="120" align="right" alt="geneset hex logo" />

[![CRAN version](https://www.r-pkg.org/badges/version/geneset)](https://cran.r-project.org/package=geneset)
[![R package checks](https://github.com/reedliu/geneset/actions/workflows/check.yaml/badge.svg?branch=master)](https://github.com/reedliu/geneset/actions/workflows/check.yaml?query=branch%3Amaster+event%3Apush)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/geneset)](https://cran.r-project.org/package=geneset)

Find gene sets for your species, inspect their members, and reuse the same annotation release in your next analysis. Use published collections or bring your own gene sets to R.

[User guide](https://reedliu.github.io/geneset/) · [Browse databases](https://reedliu.github.io/geneset/libraries.html#library-coverage) · [Search species](https://reedliu.github.io/geneset/species.html)

## What happened to DNA replication after treatment?

After 24 hours of vemurafenib treatment, DNA replication genes in human melanoma cells clustered toward the downregulated end of the expression ranking (GSEA NES −2.75). With geneset you can open the exact WikiPathways set used in that analysis and see which genes belong to it. [GSE42872](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42872)

<p>
  <a href="https://reedliu.github.io/geneset/enrichment.html#inspect-the-dna-replication-enrichment-curve">
    <img src="https://reedliu.github.io/geneset/figures/gsea-dna-replication.png" width="520" alt="DNA replication genes cluster near the downregulated end of the ranked gene list in GSE42872." />
  </a>
</p>

Install from CRAN. The examples require geneset 1.0.0 or later. If your CRAN mirror still offers an older version, install from GitHub.

```r
install.packages("geneset")
```

<details>
<summary>Install from GitHub</summary>

```r
install.packages("remotes")
remotes::install_github("reedliu/geneset")
```

</details>

```r
sets <- geneset::getWiki("human", version = "2026-12-01-806461a1b52c")
members <- head(subset(sets$geneset, id == "WP466"), 3)
print(members, row.names = FALSE)
```

```text
    id  gene
 WP466  1017
 WP466 10714
 WP466 10926
```

`WP466` is DNA replication. The `gene` column gives NCBI Gene IDs, and `sets$geneset_name` contains the pathway labels. The walkthrough shows how to check gene ID overlap and run ORA and GSEA with genekitr. [Reproduce the analysis](https://reedliu.github.io/geneset/enrichment.html)

## Find the right function

| What do you want to know? | Start here |
| --- | --- |
| Which collections cover my species? | [`findSets()`](https://reedliu.github.io/geneset/species.html#search-in-r) searches by species, database and category. |
| Which pathways or functions include my genes? | [`getGO()`](https://reedliu.github.io/geneset/libraries.html#getgo), [`getKEGG()`](https://reedliu.github.io/geneset/libraries.html#getkegg), [`getReactome()`](https://reedliu.github.io/geneset/libraries.html#getreactome), [`getWiki()`](https://reedliu.github.io/geneset/libraries.html#getwiki) |
| Where can I get Hallmark sets, published signatures or MeSH terms? | [`getMsigdb()`](https://reedliu.github.io/geneset/libraries.html#getmsigdb), [`getEnrichrdb()`](https://reedliu.github.io/geneset/libraries.html#getenrichrdb), [`getMesh()`](https://reedliu.github.io/geneset/libraries.html#getmesh) |
| Which protein complexes, interactions, domains or reactions involve my genes? | [`getComplexPortal()`](https://reedliu.github.io/geneset/libraries.html#getcomplexportal), [`getInterPro()`](https://reedliu.github.io/geneset/libraries.html#getinterpro), [`getRhea()`](https://reedliu.github.io/geneset/libraries.html#getrhea), [`getSTRING()`](https://reedliu.github.io/geneset/libraries.html#getstring) |
| Which genes are expressed in a tissue? | [`getBgee()`](https://reedliu.github.io/geneset/libraries.html#getbgee), [`getHPA()`](https://reedliu.github.io/geneset/libraries.html#gethpa) |
| Which genes are associated with a disease or phenotype? | [`getDO()`](https://reedliu.github.io/geneset/libraries.html#getdo), [`getDisGeNET()`](https://reedliu.github.io/geneset/libraries.html#getdisgenet), [`getNCG()`](https://reedliu.github.io/geneset/libraries.html#getncg), [`getCOVID19()`](https://reedliu.github.io/geneset/libraries.html#getcovid19), [`getHPO()`](https://reedliu.github.io/geneset/libraries.html#gethpo), [`getOrphadata()`](https://reedliu.github.io/geneset/libraries.html#getorphadata) |

### Use your own sets or revisit a result

- **Start with a file from your lab.** Import GMT, Excel, text or an R table with [`readSets()`](https://reedliu.github.io/geneset/enrichment.html#makegeneset).
- **Build GO sets for a species you work on.** Use a gene-to-GO table or output from eggNOG-mapper or InterProScan. Follow the published *Lingula anatina* example through to enrichment with [`buildGOSets()`](https://reedliu.github.io/geneset/enrichment.html#custom-go).
- **See what changed between annotation releases.** Find a release ID with [`findSets()`](https://reedliu.github.io/geneset/enrichment.html#annotationversions) and compare which genes were retained, added or removed with [`compareGeneSets()`](https://reedliu.github.io/geneset/enrichment.html#comparegenesets).

## Support and citation

For a bug report, include a short example and the output of `sessionInfo()`. [Report an issue](https://github.com/reedliu/geneset/issues) · [Changelog](NEWS.md) · [License](https://github.com/reedliu/geneset/blob/master/LICENSE.md)

Liu, Y. *geneset: Get Gene Sets for Gene Enrichment Analysis*. [CRAN package record](https://cran.r-project.org/package=geneset)
