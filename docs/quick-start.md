geneset Quick Start
================

- [Install and get your first gene
  sets](#install-and-get-your-first-gene-sets)
- [Inspect a pathway](#inspect-a-pathway)
- [Find collections for another
  organism](#find-collections-for-another-organism)
- [Check ID coverage before
  enrichment](#check-id-coverage-before-enrichment)
- [Run ORA and GSEA](#run-ora-and-gsea)
- [Reuse an annotation release](#reuse-an-annotation-release)
- [Build GO gene sets for your
  species](#build-go-gene-sets-for-your-species)
- [Example versions](#example-versions)

[geneset home](https://reedliu.github.io/geneset/) · [Function
reference](https://reedliu.github.io/geneset/reference.html)

An introduction to `geneset` for R users. Start with a human
WikiPathways collection, use it for enrichment, then build GO gene sets
for a species of your own.

## Install and get your first gene sets

Install the preview revision used in this guide. It includes the
collection catalog and the concise ID coverage check.

``` r
install.packages("remotes")
remotes::install_github("reedliu/geneset", ref = "296baeb56f91373585524709b373f90e900a5602")
```

Load `geneset` and retrieve human WikiPathways. The getter prints the
date and version it used.

``` r
library(geneset)

sets <- getWiki("human")
#> geneset wikipathway annotation 2026-12-01-806461a1b52c
head(sets$geneset, 3)
#>      id   gene
#> 1 WP100 221357
#> 2 WP100   2539
#> 3 WP100   2678
head(sets$geneset_name, 3)
#>      id                             name
#> 1 WP100           Glutathione metabolism
#> 2 WP106 Alanine and aspartate metabolism
#> 3 WP107              Translation factors
```

In `sets$geneset`, each row connects a pathway ID to a gene ID. In
`sets$geneset_name`, each row gives the pathway name. WikiPathways uses
NCBI Gene (Entrez) IDs in this collection.

## Inspect a pathway

Find the genes in the glutathione metabolism pathway (`WP100`) using the
two tables above.

``` r
subset(sets$geneset_name, id == "WP100")
#>      id                   name
#> 1 WP100 Glutathione metabolism
members <- subset(sets$geneset, id == "WP100")$gene
head(members)
#> [1] "221357" "2539"   "2678"   "2687"   "26873"  "2729"
```

For tools that take a named list of gene vectors, such as GSVA, group
the same table by pathway ID.

``` r
pathways <- split(sets$geneset$gene, sets$geneset$id)
length(pathways)
#> [1] 991
```

## Find collections for another organism

Look up mouse WikiPathways and Reactome. The ID column tells you what to
use in your analysis. This lookup uses cached and bundled information.

``` r
catalog <- annotationCatalog(
  "mouse", source = c("wikipathway", "reactome"), offline = TRUE
)
catalog[c("source", "organism", "id_type")]
#>        source     organism   id_type
#> 1 wikipathway Mus musculus NCBI Gene
#> 2    reactome Mus musculus NCBI Gene
```

Pass the desired organism to the getter. Use `enrichrLibraries()` when
you need the name of a specific Enrichr library.

``` r
mouse_paths <- getWiki("mouse")
mouse_hallmark <- getMsigdb("mouse", category = "MH")
```

``` r
libraries <- enrichrLibraries("human", refresh = FALSE)
head(libraries["library"], 3)
#>                            library
#> 1 Genes_Associated_with_NIH_Grants
#> 2    Cancer_Cell_Line_Encyclopedia
#> 3        Achilles_fitness_decrease
```

The README lists all supported getters, including those for protein
complexes, regulons and brain-cell markers. [Find a
function](https://github.com/reedliu/geneset#what-can-i-do-with-geneset)

## Check ID coverage before enrichment

Install genekitr for the analysis examples. The package includes a human
differential expression table called `deg`. [Genekitr
installation](https://github.com/reedliu/genekitr#installation)

Use the downregulated genes as the ORA foreground and all tested genes
as the experimental background.

``` r
data("deg", package = "genekitr")

down <- subset(deg, adj.P.Val <= 0.05 & logFC <= -1)
annotationCoverage(sets, down$entrezid, background = deg$entrezid)
#>        input   id_type total matched  fraction n_outside_background
#> 1      genes NCBI Gene   451     262 0.5809313                    0
#> 2 background NCBI Gene 18039    7983 0.4425412                   NA
```

The foreground and background have separate match counts. A gene can be
in the experimental background and absent from the pathway collection.
Add `details = TRUE` to retrieve the individual IDs.

Try the same foreground with the `symbol` column to see what an ID
mismatch looks like.

``` r
annotationCoverage(sets, down$symbol)
#>     id_type total matched fraction
#> 1 NCBI Gene   451       0        0
```

Here, switching from symbols to `entrezid` puts the input in the same ID
system as WikiPathways. The genekitr v2 development build can also check
term sizes, background membership and ranked inputs. [Genekitr input
checks](https://github.com/reedliu/genekitr/blob/develop/v2/docs/v2/INPUT_DIAGNOSTICS.md)

## Run ORA and GSEA

### ORA with a foreground and background

Pass the same gene sets and IDs to genekitr. Use all genes eligible for
selection in your own experiment as the background.

``` r
ora <- genekitr::genORA(id = down$entrezid, geneset = sets, universe = deg$entrezid)
head(ora[c("ID", "Description", "p.adjust")], 3)
#>            ID                   Description     p.adjust
#> WP2446 WP2446 Retinoblastoma gene in cancer 1.904423e-23
#> WP466   WP466               DNA replication 7.779785e-22
#> WP45     WP45    G1 to S cell cycle control 8.567642e-21
```

`p.adjust` is the adjusted P value for a pathway.

### GSEA with the full ranking

Rank all eligible tested genes by their signed test statistic. Here, the
names are Entrez IDs and the values are the `t` statistics.

``` r
ranks <- sort(setNames(deg$t, deg$entrezid), decreasing = TRUE)
gsea <- genekitr::genGSEA(genelist = ranks, geneset = sets, set_seed = TRUE)
head(gsea$gsea_df[c("ID", "NES", "p.adjust")], 3)
#>            ID       NES     p.adjust
#> WP2446 WP2446 -3.036293 1.010516e-08
#> WP466   WP466 -2.739733 1.010516e-08
#> WP179   WP179 -2.734663 1.010516e-08
```

`NES` is the normalized enrichment score. Its sign gives the direction
relative to the ranking.

## Reuse an annotation release

List the releases and read the date and version from the collection you
already loaded.

``` r
head(annotationVersions("wikipathway"), 3)
#>                        id       date      version latest
#> 1 2026-12-01-806461a1b52c 2026-12-01 806461a1b52c   TRUE

info <- attr(sets, "annotation")
release_id <- paste(info$date, info$version, sep = "-")
same_release <- getWiki("human", version = release_id)
#> geneset wikipathway annotation 2026-12-01-806461a1b52c
```

Keep `release_id` in your analysis script or report to reproduce the
run. Set `offline = TRUE` in `annotationVersions()` to list cached
releases.

## Build GO gene sets for your species

### Get a gene-to-GO file

For a species with a published annotation, use a table with `gene_id`
and `go_id` columns. For example, the *Lingula anatina* v3.0 proteome
has a published eggNOG-mapper file named
`lan_v3.0.eggnog.emapper.annotations`. [Lingula reference
files](https://doi.org/10.5281/zenodo.16916709)

If you start with a protein FASTA, use InterProScan with `--goterms` or
eggNOG-mapper to generate the annotation file. Keep the FASTA IDs
consistent with the IDs in your analysis. [InterProScan TSV
format](https://interproscan-docs.readthedocs.io/en/v5/OutputFormats.html#tab-separated-values-format-tsv)
· [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper)

### Build, inspect and save

Install the GO vocabulary once.

``` r
install.packages("BiocManager")
BiocManager::install(c("GO.db", "AnnotationDbi"))
```

Try the workflow with two genes. `buildGO()` creates `bp`, `cc` and `mf`
sets for the GO aspects present in the input.

``` r
mapping <- data.frame(
  gene_id = c("gene_001", "gene_002"),
  go_id = c("GO:0006468", "GO:0004672")
)
bundle <- tempfile("example-go-")
my_go <- buildGO(mapping, org = "Example species", output_dir = bundle)

names(my_go)
#> [1] "bp" "mf"
head(my_go$bp$geneset, 3)
#>           id     gene
#> 1 GO:0006468 gene_001
#> 2 GO:0006793 gene_001
#> 3 GO:0006796 gene_001
```

Reopen a saved aspect with `getGO()`. It has the same format as the
pathway sets used above.

``` r
bp <- getGO(ont = "bp", annotation_dir = bundle)
#> geneset custom GO annotation 2026-12-02-6845e781944c for Example species
identical(bp$geneset, my_go$bp$geneset)
#> [1] TRUE
```

To use the published *Lingula anatina* example, run this in the
directory containing the downloaded annotation.

``` r
lingula <- buildGO(
  "lan_v3.0.eggnog.emapper.annotations",
  org = "Lingula anatina",
  output_dir = "lingula_go"
)
head(lingula$bp$geneset, 3)
```

## Example versions

    #>       R    geneset genekitr  GO.db
    #> 1 4.6.1 0.2.8.9000    1.2.8 3.23.1
