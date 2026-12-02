# geneset

[![CRAN version](https://www.r-pkg.org/badges/version/geneset)](https://cran.r-project.org/package=geneset) [![Development version](https://img.shields.io/badge/devel%20version-0.2.8.9000-green.svg)](https://github.com/reedliu/geneset) [![Total downloads](https://cranlogs.r-pkg.org/badges/grand-total/geneset?color=orange)](https://cran.r-project.org/package=geneset) [![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html)

**geneset** is an R package for retrieving gene sets from public databases for enrichment analysis. It provides a consistent interface across multiple databases and supports both model and non-model organisms.

Use the retrieved gene sets for over-representation analysis (ORA), gene set enrichment analysis (GSEA), or gene set scoring with tools such as GSVA and ssGSEA. Data are downloaded on demand and cached locally.

## Installation

Install the released version from CRAN:

```r
install.packages("geneset")
```

Install the development version from GitHub:

```r
install.packages("remotes") # Run once if remotes is not installed
remotes::install_github("reedliu/geneset")
```

A Gitee mirror is also available for users in mainland China:

```r
remotes::install_git("https://gitee.com/genekitr/pacakge_geneset")
```

## Quick start

Retrieve human Gene Ontology molecular function gene sets:

```r
library(geneset)

x <- getGO(org = "human", ont = "mf")

head(x$geneset)      # Term-to-gene mappings
head(x$geneset_name) # Term IDs and descriptions
x$organism
x$type
```

Retrieval requires an internet connection, including when checking cached files. The number of genes and terms may change as the backend data are updated.

### Returned object

Retrieval functions return a list with four components:

| Component | Contents |
| --- | --- |
| `geneset` | A two-column data frame: term/pathway ID in the first column and gene ID in the second. |
| `geneset_name` | A two-column data frame of term IDs and descriptions, when available; otherwise `NA`. |
| `organism` | An organism identifier, such as `"hsapiens"`; may be `NA` if no corresponding identifier is found. |
| `type` | The ontology, database, or disease source associated with the result. |

Column names vary between databases. For example, the GO molecular function example uses `mf` and `gene` in `x$geneset`. Use column positions when writing code that should work across databases.

`geneset_name` is `NA` for MSigDB, Enrichr, and the NCG and COVID-19 sources of `getHgDisease()`.

## Databases and organisms

The package provides eight retrieval functions:

| Database | Function | Main selection arguments | Organisms listed in version 0.2.8 |
| --- | --- | --- | --- |
| [Gene Ontology](https://geneontology.org/) | `getGO()` | `org`; `ont`: `"bp"`, `"cc"`, `"mf"` | 143 |
| [KEGG](https://www.kegg.jp/) | `getKEGG()` | `org`; `category`: `"pathway"`, `"module"`, `"enzyme"`, `"disease"`, `"drug"`, `"network"` | 8,213 |
| [MeSH](https://www.ncbi.nlm.nih.gov/mesh/) | `getMesh()` | `org`, `method`, `category`; see `mesh_metadata` | 71 |
| [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/) | `getMsigdb()` | `org`; `category`, e.g. `"H"` or `"C5-GO-BP"` | 20 |
| [WikiPathways](https://www.wikipathways.org/) | `getWiki()` | `org` | 16 |
| [Reactome](https://reactome.org/) | `getReactome()` | `org` | 11 |
| [Enrichr](https://maayanlab.cloud/Enrichr/) | `getEnrichrdb()` | `org`, `library`; see `enrichr_metadata` | 5 |
| Human disease gene sets | `getHgDisease()` | `source`: `"do"`, `"disgenet"`, `"ncg_v6"`, `"ncg_v7"`, `"covid19"` | Human only |

These counts come from the organism tables bundled with package version 0.2.8, rather than a live inventory of the server. Coverage varies by database and collection. KEGG disease, drug, and network gene sets are available for human only.

Human disease sources include [Disease Ontology](https://disease-ontology.org/), [DisGeNET](https://www.disgenet.org/), [Network of Cancer Genes](https://ncg.kcl.ac.uk/) versions 6 and 7, and [COVID-19 gene sets](https://maayanlab.cloud/covid19/). `getHgDisease()` uses `source` and does not take an `org` argument.

Inspect the bundled tables to choose an organism or collection:

```r
head(geneset::go_org)       # GO common names and scientific names
head(geneset::kegg_org)     # KEGG codes, scientific names, and common names
head(geneset::mesh_metadata)

human_libraries <- subset(geneset::enrichr_metadata, organism == "human")
head(human_libraries$library)
```

Other organism tables are `wiki_org`, `msigdb_org`, `reactome_org`, and `mesh_org`. Accepted organism names depend on the function; for example, use `org = "human"` for GO and `org = "hsa"` for KEGG. See individual help pages, such as `?getMsigdb`, for the full argument choices.

## Analysis examples

### Count terms or pathways

Retrieve human KEGG pathways and count the distinct pathway IDs:

```r
gs <- geneset::getKEGG(org = "hsa", category = "pathway")
gs_df <- gs$geneset

length(unique(gs_df[[1]]))
```

### GSVA and ssGSEA

Install GSVA from Bioconductor if needed:

```r
install.packages("BiocManager")
BiocManager::install("GSVA")
```

The following example continues from the KEGG example above and uses the parameter-object interface available in GSVA 1.50.0 and later:

```r
# Convert the term-to-gene table to a named list of gene vectors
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

For your analysis, replace `express_data` with a numeric matrix of appropriately normalized expression values, with genes in rows and samples in columns. Row names must be unique gene IDs matching the identifiers in the gene sets, such as gene symbols or Entrez IDs. Consult the [GSVA documentation](https://bioconductor.org/packages/GSVA/) for preprocessing requirements and method choices.

### ORA and GSEA with genekitr

Install the optional analysis package if needed:

```r
install.packages("genekitr")
```

This example uses the ranked human gene list bundled with genekitr:

```r
data("geneList", package = "genekitr")
geneList <- sort(geneList, decreasing = TRUE)
hg_gs <- geneset::getGO(org = "human", ont = "mf")

# ORA: use the top 100 ranked genes as an illustrative selection
input_id <- head(names(geneList), 100)
go_ent <- genekitr::genORA(
  id = input_id,
  geneset = hg_gs,
  universe = names(geneList)
)

# GSEA: use the full ranked gene list
gse <- genekitr::genGSEA(genelist = geneList, geneset = hg_gs)
```

For ORA, replace `input_id` with your selected genes and `universe` with all genes eligible for selection in your experiment. The top 100 genes above are for demonstration only. For GSEA, supply a named numeric vector of gene-level statistics, sorted in decreasing order; names identify genes and values can be signed test statistics or log fold changes. Use compatible gene identifiers and the same organism throughout the analysis.

## Data storage and reproducibility

By default, downloaded files are stored under `tools::R_user_dir("geneset", which = "data")`, with subdirectories for each database. All retrieval functions accept `data_dir` to choose a different cache location:

```r
x <- geneset::getGO(
  org = "human",
  ont = "mf",
  data_dir = file.path("data", "geneset_cache")
)
```

Calls check the server and may refresh cached files when the remote file size changes. A cache directory therefore does not freeze a database version. To reuse the exact gene sets from an analysis, save the returned object separately and record the retrieval date and package version:

```r
saveRDS(
  list(
    geneset = x,
    retrieved_at = Sys.Date(),
    package_version = as.character(utils::packageVersion("geneset"))
  ),
  file = "human_go_mf_snapshot.rds"
)

# Reuse the saved object without contacting the data server
x <- readRDS("human_go_mf_snapshot.rds")$geneset
```

For reports and publications, also record the database, organism, and selection arguments, and cite the original data sources. The retrieval date is not an upstream database release identifier.

## Documentation and support

- [genekitr book: gene sets](https://www.genekitr.fun/get-gene-sets-1.html)
- [Organism documentation](https://genekitr.online/docs/species.html)
- [Report an issue](https://github.com/reedliu/geneset/issues)

## Author and license

[Yunze Liu](https://www.jieandze1314.com/)

geneset is licensed under [GPL-3](LICENSE.md).

[![WeChat](https://img.shields.io/badge/follow%20me%20on-WeChat-orange.svg)](https://genekitr.online/img/bioinfoplanet.png)

![Repository activity](https://repobeats.axiom.co/api/embed/1398fe8b05f49210229b9c8bca9b50a59337a7f7.svg "Repobeats analytics image")

## Build GO gene sets for a custom species

Use `buildGO()` with a gene-to-GO table, an InterProScan TSV with GO terms,
or the `.emapper.annotations` output from eggNOG-mapper. Install the GO
vocabulary and its R interface once with
`BiocManager::install(c("GO.db", "AnnotationDbi"))`.

InterProScan assigns GO terms using protein families, domains and sites.
Run InterProScan 5 or 6 on your protein FASTA with `--goterms`, then pass
the resulting TSV directly to `buildGO()`. Use protein IDs in your input
FASTA that match the IDs in your analysis table.
[InterProScan documentation](https://interproscan-docs.readthedocs.io/en/v5/OutputFormats.html#tab-separated-values-format-tsv)

```r
sets <- geneset::buildGO(
  annotation = "species.interproscan.tsv",
  org = "My species",
  id_type = "locus_tag",
  output_dir = "my_species_go"
)

ora <- genekitr::genORA(
  id = significant_gene_ids,
  geneset = sets$bp,
  universe = tested_gene_ids
)

# Reopen the saved files in a later R session.
bp <- geneset::getGO(ont = "bp", annotation_dir = "my_species_go")
```

A custom table can use columns named `gene_id` and `go_id`, or name its
columns through `gene_col` and `go_col`. Use the same gene identifiers in the
annotation, enrichment input and background. The output includes separate
`geneset.fst` and `geneset_name.fst` files for each GO aspect present in the
input. The manifest records the input source label, GO vocabulary version
and file checksums. See [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper)
for producing functional annotations from sequence data.

### Non-model species example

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

## Discover Enrichr libraries and import protein complexes

Use `enrichrLibraries("human")` to fetch the currently available Enrichr
library names and coverage figures. Use `refresh = FALSE` for offline
discovery. The `catalog` attribute identifies the source and retrieval date.

```r
catalog <- geneset::enrichrLibraries("human")
sets <- geneset::getEnrichrdb("human", library = catalog$library[[1]])
```

Use `buildComplexPortal()` with a local single-organism ComplexTab export.
It reads expanded protein members and keeps the source file checksum and
evidence for each complex. Use UniProt accessions in your enrichment input.
[Complex Portal downloads](https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/)

## Annotation versions

GO, WikiPathways, Reactome, HPO and Orphadata use versioned annotation
snapshots. The latest index is checked monthly against the upstream sources.
The GO release covers 143 organisms. The current WikiPathways and Reactome
snapshots cover 18 and 16 organisms, respectively. Additional organisms can be
queried by scientific name as soon as the corresponding files are published.
A getter prints the date and version it actually used. The "annotation"
attribute records version, upstream release information when available, and the most recent successful check for the latest index.

    sets <- geneset::getWiki("human")
    attr(sets, "annotation")
    versions <- geneset::annotationVersions("wikipathway")
    geneset::getWiki("human", version = versions$id[[1]])

The date records when the snapshot was built. The version is determined by the
file contents. Specify a release ID from "annotationVersions()" to reproduce an
analysis. Use "latest" to select the latest release even if a session-wide pin
is set through "geneset.annotation_versions". The package rechecks the latest
index after five minutes. If the network is unavailable, it can use a verified
local release. For versioned datasets, a cache miss raises an error. The package
reports when a dataset is available only from the legacy archive.
Set "geneset.annotation_message" to FALSE to suppress version messages and
"geneset.annotation_url" to select a different endpoint.

    phenotype_sets <- geneset::getHgDisease("hpo")

The HPO gene sets are grouped by human phenotype ID and contain NCBI Gene IDs.
This product uses the Human Phenotype Ontology. The version is displayed
when the data are loaded. Please cite Köhler et al.,
*The Human Phenotype Ontology project*, doi:10.1093/nar/gkt1026.
The official release tag is recorded in the annotation attribute.

MSigDB human and mouse Hallmark are mirrored monthly under the
[MSigDB license](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp).
MSigDB Hallmark copyright (c) 2004–2026 Broad Institute, Inc., Massachusetts
Institute of Technology, and Regents of the University of California.
The other MSigDB collections use the official versioned archive. Human
collections support the 20 organisms in \`msigdb_org\` through ortholog mapping
and the annotation metadata records the mapping package version. Native mouse
collections use Mouse MSigDB. A pinned query can reuse the exact cached release.

    geneset::annotationVersions("msigdb")
    geneset::getMsigdb("zebra fish", "H", version = "2026.2.Hs")
    geneset::getMsigdb("mouse", "MH")

The KEGG archive is the default. Academic users can request current data
directly under the [KEGG API terms](https://www.kegg.jp/kegg/rest/).

    geneset::getKEGG("eco", "pathway", source = "kegg")

Enrichr queries the official library endpoint. Its version identifies the
content captured in a local snapshot. Share the cache if another machine
needs a particular Enrichr snapshot.

    geneset::getEnrichrdb(library = "GO_Biological_Process_2023")
    geneset::annotationVersions("enrichrdb", library = "GO_Biological_Process_2023")

Orphadata associates rare disorders (ORPHA IDs) with NCBI Gene IDs.
These tables are adapted from [Orphanet/Orphadata](https://www.orphadata.com/genes/)
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

    geneset::getHgDisease("orphadata")

GO tables are adapted from the [Gene Ontology Resource](https://geneontology.org/docs/go-citation-policy/)
under CC BY 4.0.

## Find and validate annotations before enrichment

```r
geneset::annotationCatalog(org = "mouse")
geneset::annotationVersions("go", offline = TRUE)
geneset::annotationCoverage(my_go_sets, genes = hit_ids, background = tested_ids)
attr(my_go_sets, "coverage")
```

Use `annotationCatalog()` to find coverage and identifier types. The
`coverage` attribute of a local GO bundle reports how many input genes
have mapped GO terms. `annotationCoverage()` also identifies the genes and
background IDs missing from the selected gene sets.

Use `getComplexPortal("human")` for versioned protein complexes with UniProt
accessions and an evidence table. Use `getRegulatorySet("collectri")` for
signed human regulons or `getRegulatorySet("progeny", org = "mouse")` for
weighted pathway footprints. Read the returned `network` table for signed
or weighted activity analysis. CollecTRI reads signed evidence from OmniPath. PROGENy uses the authors'
versioned model files. Both functions keep validated local releases.
[CollecTRI](https://omnipathdb.org/) · [PROGENy](https://github.com/saezlab/progeny)

`getBrainMarkers("human")` and `getBrainMarkers("mouse")` use the
2020-03-27 PanglaoDB marker table for brain cell types. Mouse symbols are
mapped with babelgene. This source describes brain-wide cell types,
with anatomical subregions and developmental stages unavailable.
[Marker table](https://panglaodb.se/markers.html)
