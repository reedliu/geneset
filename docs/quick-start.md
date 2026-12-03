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
- [Make your own gene sets](#make-your-own-gene-sets)
- [Build GO gene sets for your
  species](#build-go-gene-sets-for-your-species)
- [Example versions](#example-versions)

[geneset home](https://reedliu.github.io/geneset/) · [Function
reference](https://reedliu.github.io/geneset/reference.html)

Start with a human WikiPathways collection and run enrichment. Then use
your own gene list to make custom sets or build GO sets for another
species.

## Install and get your first gene sets

Install the preview revision used in this guide. It includes the
collection catalog, ID coverage checks and makeGeneSet().

``` r
install.packages("remotes")
remotes::install_github("reedliu/geneset", ref = "1fed38c45c9da7b0b48987d6729b3c40ce4a7050")
```

Load `geneset` and retrieve human WikiPathways. The getter prints the
date and version it used.

``` r
library(geneset)

sets <- getWiki("human")
#> geneset wikipathway annotation 2026-12-01-806461a1b52c
#> Official data 2026-11-10 | Local download unknown | OSS publication unknown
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
#> WP2446 WP2446 -3.068713 1.147143e-08
#> WP179   WP179 -2.741646 1.147143e-08
#> WP466   WP466 -2.722814 1.147143e-08
```

`NES` is the normalized enrichment score. Its sign gives the direction
relative to the ranking.

## Reuse an annotation release

List the releases and read the date and version from the collection you
already loaded.

``` r
head(annotationVersions("wikipathway"), 3)
#>                        id       date      version latest official_date
#> 1 2026-12-01-806461a1b52c 2026-12-01 806461a1b52c   TRUE    2026-11-10
#> 2 2026-12-01-90b0a146baaf 2026-12-01 90b0a146baaf  FALSE          <NA>
#>   downloaded_date published_date
#> 1            <NA>           <NA>
#> 2            <NA>           <NA>

info <- attr(sets, "annotation")
release_id <- paste(info$date, info$version, sep = "-")
same_release <- getWiki("human", version = release_id)
#> geneset wikipathway annotation 2026-12-01-806461a1b52c
#> Official data 2026-11-10 | Local download unknown | OSS publication unknown
```

Keep `release_id` in your analysis script or report to reproduce the
run. Set `offline = TRUE` in `annotationVersions()` to list cached
releases.

## Make your own gene sets

### Prepare a membership table

CSV, TSV, tab-delimited TXT, Excel (`.xls` or `.xlsx`), and R data
frames use the same headers. Use one row for each gene in a set. Repeat
`id` for genes in the same set. The `name` column is optional.

| id         | gene  | name                |
|------------|-------|---------------------|
| interferon | ISG15 | Interferon response |
| interferon | MX1   | Interferon response |
| cell_cycle | CDK1  | Cell cycle          |

GMT uses one tab-delimited line per set with no header. Put the set ID
first, the description second, and the gene IDs after it. Use `na` for a
missing description.

``` text
interferon  Interferon response ISG15   MX1
cell_cycle  na  CDK1    CCNB1
```

### Build and inspect the collection

Give `makeGeneSet()` a file path, a folder, or the paths of the files
you selected. A folder imports its top-level CSV, TSV, TXT, Excel and
GMT files as one collection. Shared set IDs get a filename prefix such
as `lab::IFN`.

``` r
makeGeneSet("my_sets.gmt")
makeGeneSet("my_gmt_folder/")
makeGeneSet(c("lab.gmt", "published.gmt"))

makeGeneSet("my_sets.txt")
makeGeneSet("my_sets.xlsx", sheet = "Sets")
```

Excel import uses `readxl` and reads the first sheet by default. Keep
IDs with leading zeros as text. The worked example below uses an R data
frame.

``` r
members <- data.frame(
  id = rep(c("interferon", "cell_cycle", "lipid"), each = 6),
  gene = c("ISG15", "MX1", "IFIT1", "OAS1", "STAT1", "IFIT3",
           "CDK1", "CCNB1", "MKI67", "CCNA2", "CDC20", "AURKB",
           "FASN", "ACACA", "ACLY", "SCD", "HMGCR", "LDLR"),
  name = rep(c("Interferon response", "Cell cycle", "Lipid metabolism"), each = 6)
)
my_sets <- makeGeneSet(members, org = "human", id_type = "SYMBOL")
my_sets$geneset_name
#>           id                name
#> 1 interferon Interferon response
#> 2 cell_cycle          Cell cycle
#> 3      lipid    Lipid metabolism
```

### Run enrichment in genekitr

Use the same IDs in the custom sets and in your analysis. Here, both use
gene symbols from the `deg` example above. The small example sets need a
lower `min_gset_size`. Set the cutoffs to 1 to display the example
results.

``` r
my_ora <- genekitr::genORA(
  id = down$symbol, geneset = my_sets, universe = deg$symbol,
  min_gset_size = 3, p_cutoff = 1, q_cutoff = 1
)
my_ora[c("ID", "Description", "Count", "p.adjust")]
#>                    ID      Description Count    p.adjust
#> cell_cycle cell_cycle       Cell cycle     5 0.007864684
#> lipid           lipid Lipid metabolism     1 0.950226244
```

For GSEA, use a ranked numeric vector named with the same gene symbols.

``` r
symbol_ranks <- sort(setNames(deg$t, deg$symbol), decreasing = TRUE)
my_gsea <- genekitr::genGSEA(
  genelist = symbol_ranks, geneset = my_sets, min_gset_size = 3,
  p_cutoff = 1, q_cutoff = 1, set_seed = TRUE
)
my_gsea$gsea_df[c("ID", "NES", "p.adjust")]
#>                    ID       NES     p.adjust
#> cell_cycle cell_cycle -1.900822 9.251066e-05
#> lipid           lipid -1.588175 5.173143e-02
#> interferon interferon  1.274406 2.164179e-01
```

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
#> geneset custom GO annotation 2026-12-03-6845e781944c for Example species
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
