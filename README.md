# geneset

[![CRAN version](https://www.r-pkg.org/badges/version/geneset)](https://cran.r-project.org/package=geneset)
[![R package checks](https://github.com/reedliu/geneset/actions/workflows/check.yaml/badge.svg?branch=master)](https://github.com/reedliu/geneset/actions/workflows/check.yaml)

**Gene sets for enrichment analysis in R.** Retrieve gene sets from GO, KEGG, Reactome, MSigDB and other public resources, and pin annotation releases for reproducible analysis. Use the results with genekitr for ORA or GSEA, or with GSVA for gene set scoring.

**[Quick Start with worked examples](https://reedliu.github.io/geneset/quick-start.html)** · [Documentation and function reference](https://reedliu.github.io/geneset/)

[Install](#install) · [Quick start](#quick-start) · [Choose a database](#choose-a-database) · [Pin a version](#pin-a-version)

## Install

Install the released package from CRAN.

```r
install.packages("geneset")
```

The examples below use the development version on GitHub.

```r
install.packages("remotes")
remotes::install_github("reedliu/geneset")
```

## Quick start

Start with human GO molecular function sets.

```r
go <- geneset::getGO("human", ont = "mf")
head(go$geneset)       # Term-to-gene membership
head(go$geneset_name)  # Term IDs and descriptions, when supplied
```

Getters also return `organism` and `type`. Column names vary by source, with term IDs first and gene IDs second in `geneset`. Before running enrichment, check that your input and background use the same organism and gene identifiers as the gene sets.

<details>
<summary>Run ORA or GSEA with genekitr</summary>

```r
install.packages("genekitr")  # Run once
data("geneList", package = "genekitr")
ranks <- sort(geneList, decreasing = TRUE)
pathways <- geneset::getWiki("human")  # NCBI Gene IDs

ora <- genekitr::genORA(
  id = head(names(ranks), 100),
  geneset = pathways,
  universe = names(ranks),
  p_cutoff = 1,
  q_cutoff = 1
)

gsea <- genekitr::genGSEA(
  genelist = ranks, geneset = pathways, p_cutoff = 1, q_cutoff = 1
)
```

The cutoffs in this example return results for inspection. For your experiment, choose significance thresholds and supply your selected genes and all genes that were eligible for selection to ORA. For GSEA, use a named numeric vector of ranked gene-level statistics such as signed test statistics or log fold changes.

</details>

<details>
<summary>Score samples with GSVA or ssGSEA</summary>

The scoring example uses the parameter-object interface in GSVA 1.50.0 and later.

```r
install.packages("BiocManager")  # Run once
BiocManager::install("GSVA")
```

```r
gs_df <- geneset::getWiki("human")$geneset
gs_list <- lapply(split(gs_df[[2]], gs_df[[1]]), unique)

# Synthetic expression data for demonstrating the interface only
set.seed(42)
gene_ids <- unique(as.character(gs_df[[2]]))
express_data <- matrix(
  rnorm(length(gene_ids) * 6),
  nrow = length(gene_ids),
  dimnames = list(gene_ids, paste0("sample", seq_len(6)))
)

ssgsea_param <- GSVA::ssgseaParam(exprData = express_data, geneSets = gs_list)
ssgsea_mat <- GSVA::gsva(ssgsea_param, verbose = FALSE)

# For GSVA scoring, use GSVA::gsvaParam() instead of GSVA::ssgseaParam()
```

For your analysis, replace `express_data` with a numeric matrix of appropriately normalized expression values, with genes in rows and samples in columns. Row names must be unique gene IDs matching the identifiers in the gene sets, such as gene symbols or Entrez IDs. [GSVA documentation](https://bioconductor.org/packages/GSVA/)

</details>

## Choose a database

The table lists functions available in version 1.0.0.

<!-- BEGIN FUNCTION GROUPS -->
| Group | Functions |
| --- | --- |
| [Pathways and ontologies](https://reedliu.github.io/geneset/reference.html#retrieve) | `getGO()`, `getKEGG()`, `getReactome()`, `getWiki()`, `getMesh()` |
| [Gene-set libraries](https://reedliu.github.io/geneset/reference.html#libraries) | `getMsigdb()`, `getEnrichrdb()` |
| [Protein families, networks and reactions](https://reedliu.github.io/geneset/reference.html#protein) | `getInterPro()`, `getSTRING()`, `getRhea()` |
| [Expression, localization and cell markers](https://reedliu.github.io/geneset/reference.html#expression) | `getBgee()`, `getHPA()` |
| [Disease and phenotype](https://reedliu.github.io/geneset/reference.html#disease) | `getDO()`, `getDisGeNET()`, `getNCG()`, `getCOVID19()`, `getHPO()`, `getOrphadata()` |
| [Coverage, versions and library search](https://reedliu.github.io/geneset/reference.html#discover) | `annotationVersions()`, `compareGeneSets()`, `enrichrLibraries()` |
<!-- END FUNCTION GROUPS -->

<!-- Edit docs/function-groups.json and run python3 docs/update-function-groups.py. -->

Use `enrichrLibraries("human", search = "CellMarker|Azimuth|LINCS|ChEA")` to find matching libraries in the available Enrichr catalog.

WikiPathways and Reactome accept scientific names for newly published species. For legacy organism lists, see `geneset::wiki_org`, `geneset::reactome_org` and `geneset::mesh_org`.

<details>
<summary>Find an Enrichr library</summary>

```r
libraries <- geneset::enrichrLibraries("human")
head(libraries)
sets <- geneset::getEnrichrdb("human", library = libraries$library[[1]])
```

For offline library discovery, use `enrichrLibraries("human", refresh = FALSE)`.

</details>

## Pin a version

The package uses v2 OSS snapshots automatically when available. Versioned legacy collections retain their original file dates. Use `annotationVersions("kegg")` for KEGG archive releases or `annotationVersions("msigdb_archive")` for archived MSigDB collections, including KEGG Legacy and BioCarta.

GO, WikiPathways, Reactome, HPO and Orphadata use snapshots checked monthly. The getter selects the latest available snapshot by default and prints the version it used. The annotation metadata records the snapshot date, content version and upstream release details when available.

```r
sets <- geneset::getWiki("human")
attr(sets, "annotation")

versions <- geneset::annotationVersions("wikipathway")
version_used <- with(attr(sets, "annotation"), paste(date, version, sep = "-"))
same_sets <- geneset::getWiki("human", version = version_used)
```

Record the database, organism, selection arguments and release ID when reporting an analysis. To share the exact object or reuse it offline, save it with `saveRDS(sets, "pathways.rds")`.

<details>
<summary>How snapshots and local caches work</summary>

- **Managed snapshots.** A verified local snapshot can be reused when the server is unavailable. Use `data_dir` to choose a cache location. The default is `tools::R_user_dir("geneset", which = "data")`.
- **MSigDB.** Human and mouse Hallmark collections are mirrored and checked monthly. Other collections use the official versioned archive. `annotationVersions("msigdb")` lists official release IDs such as `"2026.2.Hs"`. Use `getMsigdb("mouse", "MH")` for native mouse Hallmark.
- **Enrichr.** Queries read published OSS collections and their verified local copies. `annotationVersions("enrichrdb", library = "GO_Biological_Process_2023")` lists available versions. To reuse one on another machine, copy the cache or save the returned object.
- **Legacy sources.** KEGG uses the versioned archive when available. MeSH uses a versioned `gene2pubmed` snapshot for eligible organisms when one is available. Legacy results report when a date and version are unavailable.
- **Session preferences.** Set `options(geneset.annotation_versions = c(wikipathway = version_used))` to reuse a release across calls. Pass `version = "latest"` to request the latest release explicitly. Set `options(geneset.annotation_message = FALSE)` to quiet version messages.

</details>


## Help and attribution

- Follow a real GEO dataset through pathway selection, background coverage, ORA, GSEA and version pinning. To include this tutorial when installing from GitHub, pass `build_vignettes = TRUE` and open it with `vignette("pathway-enrichment", package = "geneset")`. [Online tutorial](https://reedliu.github.io/geneset/pathway-enrichment.html) · [R Markdown source](vignettes/pathway-enrichment.Rmd)

- See the R help pages for function arguments and more examples, such as `?geneset::getMsigdb` and `?geneset::annotationVersions`. [genekitr gene sets guide](https://www.genekitr.fun/get-gene-sets-1.html)
- When reporting a problem, include the function call, organism and the version shown by the getter. [Report an issue](https://github.com/reedliu/geneset/issues)
- geneset is maintained by Yunze Liu and released under GPL-3. [Author](https://www.jieandze1314.com/) · [License](LICENSE.md)

<details>
<summary>Data citations and licenses</summary>

- GO tables are adapted from the Gene Ontology Resource under CC BY 4.0. [GO citation policy](https://geneontology.org/docs/go-citation-policy/)
- HPO sets map human phenotype IDs to NCBI Gene IDs. This product uses the Human Phenotype Ontology. Please cite Köhler et al., *The Human Phenotype Ontology project*. The official tag is recorded in the annotation metadata. [HPO paper](https://doi.org/10.1093/nar/gkt1026)
- Orphadata tables map ORPHA IDs to NCBI Gene IDs and are adapted from Orphanet/Orphadata under CC BY 4.0. [Orphadata](https://sciences.orphadata.com/genes/) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- MSigDB Hallmark copyright (c) 2004–2026 Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California. [MSigDB license](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)

</details>
