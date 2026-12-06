# geneset

[![CRAN version](https://www.r-pkg.org/badges/version/geneset)](https://cran.r-project.org/package=geneset)
[![R package checks](https://github.com/reedliu/geneset/actions/workflows/check.yaml/badge.svg?branch=master)](https://github.com/reedliu/geneset/actions/workflows/check.yaml)

**Gene sets for enrichment analysis in R.** Retrieve gene sets from GO, KEGG, Reactome, MSigDB and other public resources, or build GO gene sets for your own species. Use the results with genekitr for ORA or GSEA, or with GSVA for gene set scoring.

[Install](#install) · [Quick start](#quick-start) · [Choose a database](#choose-a-database) · [Pin a version](#pin-a-version) · [Build GO sets for your species](#build-go-sets-for-your-species)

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

The table includes functions from the [development preview](https://github.com/reedliu/geneset/tree/annotation-catalog-and-collections).

<!-- BEGIN FUNCTION GROUPS -->
| Group | Functions |
| --- | --- |
| [Pathways and ontologies](https://reedliu.github.io/geneset/reference.html#retrieve) | `getGO()`, `getKEGG()`, `getReactome()`, `getWiki()`, `getMesh()` |
| [Gene-set libraries](https://reedliu.github.io/geneset/reference.html#libraries) | `getMsigdb()`, `getEnrichrdb()` |
| [Protein families, networks and reactions](https://reedliu.github.io/geneset/reference.html#protein) | `getInterPro()`, `getComplexPortal()`, `getSTRING()`, `getRhea()` |
| [Expression, localization and cell markers](https://reedliu.github.io/geneset/reference.html#expression) | `getBgee()`, `getHPA()`, `getPanglaoDB()` |
| [Regulatory signatures](https://reedliu.github.io/geneset/reference.html#regulation) | `getCollecTRI()`, `getPROGENy()` |
| [Perturbation signatures](https://reedliu.github.io/geneset/reference.html#perturbation) | `getPerturbSeqr()`, `perturbSet()`, `perturbDE()` |
| [Disease and phenotype](https://reedliu.github.io/geneset/reference.html#disease) | `getDO()`, `getDisGeNET()`, `getNCG()`, `getCOVID19()`, `getHPO()`, `getOrphadata()` |
| [Coverage, versions and library search](https://reedliu.github.io/geneset/reference.html#discover) | `annotationCatalog()`, `annotationCoverage()`, `annotationVersions()`, `compareGeneSets()`, `enrichrLibraries()` |
| [Interpret pathway results](https://reedliu.github.io/geneset/reference.html#trace) | `traceGeneSet()`, `rankPathways()`, `plotPathwayRank()` |
| [Build your own sets](https://reedliu.github.io/geneset/reference.html#build) | `makeGeneSet()`, `buildGO()`, `buildComplexPortal()` |
<!-- END FUNCTION GROUPS -->

Use `traceGeneSet()` to look up pathway members or compare their effects across conditions. Use `rankPathways()` and `plotPathwayRank()` to shortlist and plot pathways by the typical size of their member effects. [Quick Start example](https://reedliu.github.io/geneset/quick-start.html#inspect-a-pathway)
<!-- Edit docs/function-groups.json and run python3 docs/update-function-groups.py. -->

Use `annotationCatalog("mouse")` to check data sources, available collections and gene identifiers for a species. WikiPathways and Reactome accept scientific names for newly published species. For legacy organism lists, see `geneset::wiki_org`, `geneset::reactome_org` and `geneset::mesh_org`.

<details>
<summary>Find an Enrichr library, query KEGG directly or import protein complexes</summary>

```r
libraries <- geneset::enrichrLibraries("human")
head(libraries)
sets <- geneset::getEnrichrdb("human", library = libraries$library[[1]])

# Direct KEGG API access for academic users
kegg <- geneset::getKEGG("eco", "pathway", source = "kegg")

# Import a Complex Portal file downloaded for your species
complexes <- geneset::buildComplexPortal("9606.tsv", org = "human")
```

For offline library discovery, use `enrichrLibraries("human", refresh = FALSE)`. Use UniProt accessions as input and background for enrichment with Complex Portal.

[KEGG API terms](https://www.kegg.jp/kegg/rest/) · [Complex Portal downloads](https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/)

</details>

<details>
<summary>Use a signed network or a brain marker collection</summary>

```r
regulons <- geneset::getCollecTRI()
footprints <- geneset::getPROGENy(org = "mouse")
markers <- geneset::getPanglaoDB("human")
```

Use the `network` table to retain CollecTRI regulation signs or PROGENy weights. PROGENy snapshots for human and mouse are checked monthly. Use `annotationVersions("progeny")` to find a release to pin. CollecTRI and PanglaoDB use a local cache that the project Mac refreshes monthly. PanglaoDB labels markers at the brain tissue level. Mouse marker identifiers are mapped with babelgene.

[CollecTRI](https://omnipathdb.org/) · [PROGENy](https://github.com/saezlab/progeny) · [PanglaoDB](https://panglaodb.se/markers.html)

</details>

Search the Enrichr catalog by library name with `enrichrLibraries("human", search = "CellMarker|LINCS|ChEA")`.

## Pin a version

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

- **Managed snapshots.** A verified local snapshot can be reused when the server is unavailable. Use `annotationVersions("go", offline = TRUE)` to list local versions. Use `data_dir` to choose a cache location. The default is `tools::R_user_dir("geneset", which = "data")`.
- **MSigDB.** The client reads versioned OSS files and local caches. Check available releases with `annotationVersions("msigdb")`. Use `getMsigdb("mouse", "MH")` for native mouse Hallmark.
- **Enrichr.** Browse the published OSS catalog with `enrichrLibraries()` and pin snapshots with `annotationVersions("enrichrdb", library = "GO_Biological_Process_2026")`. The client also identifies older archive files when they are used.
- The project Mac refreshes a local research cache for MSigDB KEGG Legacy, human and mouse BioCarta, and Enrichr libraries outside the public mirror.
- **Disease gene sets.** HPO, Orphadata, Disease Ontology and human COVID-19 clinical expression are checked monthly for versioned OSS publication. NCG and DisGeNET have versioned historical snapshots. `annotationVersions()` lists the known upstream, project download and OSS publication dates. Both COVID-19 options select the clinical expression collection.
- **KEGG.** On the project Mac, `getKEGG("human", "pathway", source = "kegg")` reads the official data maintained by the nightly task. Its annotation metadata includes the official data date and the local download date.
- **Legacy sources.** KEGG uses the legacy archive by default. MeSH uses a versioned `gene2pubmed` snapshot for eligible organisms when one is available. Legacy results report when a date and version are unavailable.
- **Session preferences.** Set `options(geneset.annotation_versions = c(wikipathway = version_used))` to reuse a release across calls. Pass `version = "latest"` to request the latest release explicitly. Set `options(geneset.annotation_message = FALSE)` to quiet version messages.

</details>


### Find similar or opposite perturbations with PerturbContrast

`getPerturbSeqr()` loads versioned reference signatures from the project's mirror or local cache. PerturbContrast provides two search functions.

- `perturbSet()` takes one set of gene symbols and finds perturbations that shift it up or down.
- `perturbDE()` takes a full differential expression table and finds similar or opposite responses.

[Offline examples](https://reedliu.github.io/geneset/quick-start.html#compare-your-expression-signature-with-perturbations)

## Make your own gene sets

Use a CSV, TSV, tab-delimited TXT or Excel file with `id` and `gene` columns, or import a `.gmt` or `.gmt.gz` file. Use one row per gene in a set. Add `name` for a display label.

```r
my_sets <- geneset::makeGeneSet("my_sets.gmt")
my_sets <- geneset::makeGeneSet("my_gmt_folder/")
```

Pass `my_sets` to genekitr as `geneset`. You can also pass selected file paths with `c("lab.gmt", "published.gmt")`. Use the same gene IDs in your files and enrichment inputs. [Worked ORA and GSEA example](https://reedliu.github.io/geneset/quick-start.html#make-your-own-gene-sets)

## Build GO sets for your species

`buildGO()` accepts a gene-to-GO table, an InterProScan TSV with GO terms or an eggNOG-mapper `.emapper.annotations` file. It groups the result into BP, CC and MF. You can pass each group directly to genekitr or save checksummed FST tables and reload them later.

```r
install.packages("BiocManager")  # Run once
BiocManager::install(c("GO.db", "AnnotationDbi"))

sets <- geneset::buildGO(
  annotation = "species.interproscan.tsv",
  org = "My species",
  id_type = "locus_tag",
  output_dir = "my_species_go"
)

bp <- geneset::getGO(ont = "bp", annotation_dir = "my_species_go")
```

Supply the same identifiers in your annotation file, enrichment input and background. Use `attr(sets, "coverage")` to inspect annotation coverage, and `annotationCoverage(bp, genes = hit_ids, background = tested_ids)` to check which experiment identifiers are represented. A custom table can use `gene_id` and `go_id` columns, or you can name them with `gene_col` and `go_col`.

[InterProScan TSV documentation](https://interproscan-docs.readthedocs.io/en/v5/OutputFormats.html#tab-separated-values-format-tsv) · [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper)

<details>
<summary>Validation on a non-model species</summary>

We tested `buildGO()` on the v3.0 reference proteome of the brachiopod
*Lingula anatina* (29,458 proteins). The published InterProScan file has an
empty GO column, so we mapped its InterPro accessions to GO terms using
InterPro2GO and imported the resulting two-column table. The published
eggNOG-mapper output was imported directly. Both runs used `GO.db` 3.23.1
and `propagate = FALSE`. [Reference proteome and annotations](https://doi.org/10.5281/zenodo.16916709) · [InterPro2GO mapping](https://current.geneontology.org/ontology/external2go/interpro2go)

| Annotation route | Proteins with GO annotations | Distinct GO terms |
| --- | ---: | ---: |
| InterProScan + InterPro2GO | 16,514 (56.1%) | 2,665 |
| eggNOG-mapper | 15,663 (53.2%) | 19,427 |

The two routes shared 11,975 annotated proteins. Both produced BP, CC and MF
FST tables that matched the in-memory results after reloading with `getGO()`.
Both also ran in `genekitr::genORA()` using the same 60 proteins selected
from a shared GO term and the reference proteome as the background.

</details>

## Help and attribution

- See the R help pages for function arguments and more examples, such as `?geneset::getMsigdb` and `?geneset::buildGO`. [genekitr gene sets guide](https://www.genekitr.fun/get-gene-sets-1.html)
- When reporting a problem, include the function call, organism and the version shown by the getter. [Report an issue](https://github.com/reedliu/geneset/issues)
- geneset is maintained by Yunze Liu and released under GPL-3. [Author](https://www.jieandze1314.com/) · [License](LICENSE.md)

<details>
<summary>Data citations and licenses</summary>

- GO tables are adapted from the Gene Ontology Resource under CC BY 4.0. [GO citation policy](https://geneontology.org/docs/go-citation-policy/)
- HPO sets map human phenotype IDs to NCBI Gene IDs. This product uses the Human Phenotype Ontology. Please cite Köhler et al., *The Human Phenotype Ontology project*. The official tag is recorded in the annotation metadata. [HPO paper](https://doi.org/10.1093/nar/gkt1026)
- Orphadata tables map ORPHA IDs to NCBI Gene IDs and are adapted from Orphanet/Orphadata under CC BY 4.0. [Orphadata](https://www.orphadata.com/genes/) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- MSigDB Hallmark copyright (c) 2004–2026 Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California. [MSigDB license](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)

</details>
