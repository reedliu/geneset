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
- [Compare your expression signature with
  perturbations](#compare-your-expression-signature-with-perturbations)
- [Reuse an annotation release](#reuse-an-annotation-release)
  - [Compare two releases](#compare-two-releases)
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

Install the development preview for the collection catalog, ID coverage
checks, and custom and perturbation gene sets.

``` r
install.packages("remotes")
remotes::install_github("reedliu/geneset", ref = "annotation-catalog-and-collections")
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

Use `traceGeneSet()` to compare the same pathway members across conditions.
For two pathways, the row labeled `IFN + stress` shows their shared members.
The other rows show the members unique to each pathway in this comparison.


``` r
small_sets <- geneset::makeGeneSet(data.frame(
  id = c("IFN", "IFN", "stress", "stress"),
  gene = c("MX1", "ISG15", "ISG15", "HSPB1")
))
effects <- data.frame(
  gene = rep(c("MX1", "ISG15", "HSPB1"), 2),
  effect = c(1.4, 0.8, -0.3, 0.2, 0.5, 1.1),
  condition = rep(c("6 hours", "24 hours"), each = 3)
)
traced <- geneset::traceGeneSet(small_sets, c("IFN", "stress"), effects)
traced$summary
#>   condition      pathway members measured median_effect
#> 1   6 hours          IFN       1        1           1.4
#> 2   6 hours IFN + stress       1        1           0.8
#> 3   6 hours       stress       1        1          -0.3
#> 4  24 hours          IFN       1        1           0.2
#> 5  24 hours IFN + stress       1        1           0.5
#> 6  24 hours       stress       1        1           1.1
```

Use `traced$genes` for individual effects. The summary shows how many pathway
members were measured and their median effect in each condition. Supply a gene
list and its measured background to see counts of selected members. Supply a
single pathway and omit the data to retrieve its members.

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

Call databases directly with functions such as `getInterPro()`,
`getPROGENy()` and `getPanglaoDB()`. [Browse functions by database
type](https://reedliu.github.io/geneset/reference.html)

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
#> WP2446 WP2446 -3.047781 1.113699e-08
#> WP466   WP466 -2.764728 1.113699e-08
#> WP179   WP179 -2.703723 1.113699e-08
```

`NES` is the normalized enrichment score. Its sign gives the direction
relative to the ranking.

**Prioritize and plot pathways by effect size**

Use `rankPathways()` when many pathways pass your enrichment cutoff. The median absolute log fold change describes the typical size of the measured member changes. Direction, measured coverage and the representative pathway are shown separately.

```r
effects <- setNames(deg$logFC, deg$entrezid)
candidates <- subset(ora, p.adjust < 0.05)$ID

ranked <- rankPathways(effects, sets, pathways = candidates)
head(ranked)
plotPathwayRank(ranked, top = 10,
                effect_label = "Median absolute log2 fold change")
```

Supply the full differential expression table, with one fold change per tested gene. If no pathways pass your cutoff, use your chosen pathway IDs or omit `pathways` to explore the full collection. The plot shows representative pathways and marks the typical change across all tested genes with a dashed line. Use `traceGeneSet(sets, ranked$id[1], effects)` to inspect the genes in the top pathway.

## Compare your expression signature with perturbations

PerturbContrast compares the up- and down-regulated sides of reference
signatures. Run `getPerturbSeqr()` once to fill the local cache from the
project’s OSS mirror. You can then load the data and run either search
offline.

``` r
drug_sets <- getPerturbSeqr(offline = TRUE)
#> geneset Perturb-Seqr annotation 2026-12-03-45e41a359431 (Ginkgo reFRAME deseq2-v1)
```

### Find perturbations that shift one gene set

`perturbSet()` compares how often members of your gene set appear in
each reference direction. This example looks for drug responses in which
interferon-response genes prefer the upregulated side. Use
`direction = "down"` to look for the opposite. Supply all tested gene
symbols through `universe` when those are available.

``` r
ifn <- c("ISG15", "MX1", "IFIT1", "IFIT2", "OAS1", "STAT1", "IRF7")
perturbSet(ifn, direction = "up", sets = drug_sets, n = 3)
#>                           signature        library    score   up_score
#> 1     Bupropion::THP-1::::24H::10uM Ginkgo reFRAME 22.82224 0.09043765
#> 2 Etelcalcetide::THP-1::::24H::10uM Ginkgo reFRAME 22.49013 0.10667141
#> 3      Edoxaban::THP-1::::24H::10uM Ginkgo reFRAME 22.45746 0.09756777
#>    down_score
#> 1 0.000471444
#> 2 0.000471444
#> 3 0.000471444
```

### Compare a full differential expression table

`perturbDE()` uses the full signed ranking. The table needs gene symbols
and a signed statistic. The default column is `logFC`. This example uses
genekitr’s `t` column to look for opposite responses.

``` r
de <- genekitr::deg
perturbDE(de, stat_col = "t", direction = "reverse", sets = drug_sets, n = 3)
#>                          signature        library     score   up_score
#> 1 Pevonedistat::THP-1::::24H::10uM Ginkgo reFRAME -14.03167 -0.2853898
#> 2   Enviroxime::THP-1::::24H::10uM Ginkgo reFRAME -12.55889 -0.3474614
#> 3    Lucitanib::THP-1::::24H::10uM Ginkgo reFRAME -11.18681 -0.2744164
#>   down_score
#> 1 -0.3672318
#> 2 -0.5624513
#> 3 -0.5897229
```

More negative scores indicate a stronger opposite response. `up_score`
and `down_score` show the contribution from each side of the reference.
Set `require_both = TRUE` to require both sides to support the requested
direction. Use `direction = "mimic"` to find similar responses.

`perturbContrast()` also accepts a named numeric vector through `ranks`
and runs an overlap test for two lists supplied as `up` and `down`.

The example uses a verified local Ginkgo reFRAME snapshot. The first
public snapshot is scheduled for the monthly OSS update. You can also
load a local `.gmt.gz` with `makeGeneSet()` and pass the result as
`sets` if paired IDs end in `up` and `down`. [Perturb-Seqr
downloads](https://perturbseqr.k8s.maayanlab.cloud/download)

To test the individual signatures, pass the same collection to genekitr.

``` r
perturb_up <- subset(de, adj.P.Val < 0.05 & logFC > 1)$symbol
drug_ora <- genekitr::genORA(perturb_up, geneset = drug_sets, universe = de$symbol)
head(drug_ora[c("ID", "Count", "p.adjust")], 3)
```

Each ORA row tests one up or down set. Use
`getPerturbSeqr("Dexamethasone")$signatures` to see the dose, time and
cell line for that compound. Use `annotationVersions("perturbseqr")` to
find a snapshot ID to pin for reruns.

## Reuse an annotation release

The package uses v2 OSS snapshots automatically when available. Versioned legacy collections retain their original file dates. Use `annotationVersions("kegg")` for KEGG archive releases or `annotationVersions("msigdb_archive")` for archived MSigDB collections, including KEGG Legacy and BioCarta.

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

### Compare two releases

Load two releases of the same collection. Pass them to `compareGeneSets()` in chronological order. The example below uses two small versions of a custom set that you can run offline.

``` r
old <- data.frame(id = "ifn", gene = c("ISG15", "OAS1"))
new <- data.frame(id = "ifn", gene = c("ISG15", "MX1"))
changes <- compareGeneSets(old, new, genes = "MX1")
changes$summary
changes$members
#>    id gene  change   hit
#> 1 ifn  MX1   added  TRUE
#> 2 ifn OAS1 removed FALSE
```

The summary gives counts per set. The members table lists each added or removed gene and marks matches to your optional `genes` list. Pass `background` to count only genes measured in your experiment.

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
you selected. A folder imports its top-level CSV, TSV, TXT, Excel, GMT
and compressed GMT files as one collection. Shared set IDs get a
filename prefix such as `lab::IFN`.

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
#> cell_cycle cell_cycle -1.884916 6.094493e-05
#> lipid           lipid -1.574885 4.616283e-02
#> interferon interferon  1.297723 1.871456e-01
```

## Build GO gene sets for your species

### Get a gene-to-GO file

If you already have GO annotations, pass a two-column `gene_id` and
`go_id` table, an eggNOG-mapper `.emapper.annotations` file, or an
InterProScan TSV containing GO terms to `buildGO()`. To try the R steps
with the published *Lingula anatina* v3.0 annotation, download
`lan_v3.0.eggnog.emapper.annotations` and go to [Build, inspect and
save](#build-inspect-and-save). [Lingula reference
files](https://doi.org/10.5281/zenodo.16916709)

If you start with a protein FASTA, generate GO annotations with
eggNOG-mapper or InterProScan with `--goterms`. Use the same identifiers
in your FASTA and your analysis. [InterProScan TSV
format](https://interproscan-docs.readthedocs.io/en/v5/OutputFormats.html#tab-separated-values-format-tsv)

<details id="lingula-from-fasta">

<summary>

From protein FASTA to GO gene sets with eggNOG-mapper
</summary>

**1. Download the reference proteins.** Search for your species and use
the proteome for the same assembly as your experiment. For *Lingula
anatina* v3.0, download `lan_v3.0_pep.fasta` into your working folder.
In Terminal, change to that folder and count the FASTA headers. The
example has 29,458 protein sequences with IDs such as `g1.t1`. [Lingula
reference files](https://doi.org/10.5281/zenodo.16916709)

``` bash
grep -c '^>' lan_v3.0_pep.fasta
```

**2. Set up eggNOG-mapper on Linux.** Install eggNOG-mapper 2.1.12 and
prepare its 5.0.2 database once. Allow about 65 GB of disk space if you
keep both the archives and the extracted database. If your server
already has this database, use that directory in the next step. If the
download script cannot reach its host, get `eggnog.db.gz`,
`eggnog_proteins.dmnd.gz` and `eggnog.taxa.tar.gz` from the EMBL
directory and extract them into `eggnog-db`. [eggNOG-mapper
2.1.12](https://github.com/eggnogdb/eggnog-mapper/tree/2.1.12) · [EMBL
database files](https://eggnog5.embl.de/download/emapperdb-5.0.2/)

``` bash
conda create -n geneset-eggnog -c conda-forge -c bioconda eggnog-mapper=2.1.12
conda activate geneset-eggnog
mkdir -p eggnog-db
download_eggnog_data.py -y --data_dir eggnog-db
```

**3. Annotate the proteome.** Run the command from the FASTA folder. For
your own species, change the FASTA name after `-i` and the output prefix
after `-o`. The run produces `lingula-server.emapper.annotations`. Its
`#query` and `GOs` columns contain the protein IDs and GO terms.

``` bash
emapper.py -m diamond --itype proteins -i lan_v3.0_pep.fasta \
  --data_dir eggnog-db --cpu 8 -o lingula-server
grep -m 1 '^#query' lingula-server.emapper.annotations
```

**4. Save and reopen the GO sets in R.** Copy the annotation file to
your RStudio project folder. Install the R dependencies in the next
section, then run the code below. `propagate = FALSE` keeps the GO
assignments supplied by eggNOG-mapper. The result contains BP, CC and
MF, and you can reopen any of them from `lingula_go`.

``` r
lingula <- geneset::buildGO(
  "lingula-server.emapper.annotations",
  org = "Lingula anatina",
  id_type = "protein_id",
  output_dir = "lingula_go",
  propagate = FALSE
)
names(lingula)
bp <- geneset::getGO(ont = "bp", annotation_dir = "lingula_go")
head(bp$geneset, 3)
```

**5. Use the sets in genekitr.** Put one protein ID per line in each of
the two text files. The first file contains the proteins selected in
your analysis. The second contains all tested proteins. Use the same
FASTA IDs in both files.

``` r
foreground <- scan("significant_proteins.txt", what = "", quiet = TRUE)
background <- scan("tested_proteins.txt", what = "", quiet = TRUE)
ora <- genekitr::genORA(id = foreground, geneset = bp, universe = background)
head(ora)
```

Our run annotated the full reference FASTA in about 1 hour 50 minutes on
8 threads after the database was ready. Rebuilding with GO.db 3.23.1
yielded GO gene sets covering 15,586 of the 29,458 proteins. The
installed GO vocabulary determines which GO IDs can be retained.

</details>

<details id="lingula-kinase-case">

<summary>

Worked case using the GO sets to analyze Lingula protein kinases
</summary>

**Question.** Can the GO sets we built from the *Lingula anatina* v3.0
FASTA recover phosphorylation terms for proteins selected by an
independent domain annotation?

**Inputs.** Use `lan_v3.0_pep.fasta` and the `lingula_go` bundle from
the workflow above. Download `lan_v3.0_interproscan.tsv` from the same
genome release. We used InterPro entry `IPR000719` (protein kinase
domain) to select 573 proteins and supplied all 29,458 reference
proteins as the background. [Reference
files](https://doi.org/10.5281/zenodo.16916709) · [InterPro
entry](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR000719/)

``` r
domains <- read.delim("lan_v3.0_interproscan.tsv", header = FALSE,
                      quote = "", colClasses = "character")
kinases <- unique(domains[[1L]][domains[[12L]] %in% "IPR000719"])

headers <- readLines("lan_v3.0_pep.fasta")
background <- sub("[[:space:]].*$", "", substring(headers[startsWith(headers, ">")], 2))
bp <- geneset::getGO(ont = "bp", annotation_dir = "lingula_go")
geneset::annotationCoverage(bp, kinases, background)

ora <- genekitr::genORA(id = kinases, geneset = bp, universe = background)
head(ora[c("Description", "Count", "p.adjust")], 3)
```

**Results.** Of the 573 selected proteins, 481 matched the BP
collection. The analysis used the 14,876 background proteins with BP
annotations. The three top terms were related to phosphorylation.

| GO term | Matched foreground proteins | Adjusted P |
|----|---:|---:|
| <GO:0046777> · protein autophosphorylation | 210 of 481 | 7.80 × 10⁻²⁶⁶ |
| <GO:0018105> · peptidyl-serine phosphorylation | 158 of 481 | 4.43 × 10⁻¹⁹⁴ |
| <GO:0018209> · peptidyl-serine modification | 158 of 481 | 2.81 × 10⁻¹⁸³ |

Protein autophosphorylation was annotated for 43.7% of the matched
foreground and 1.9% of the annotated background. This domain-based
example shows how the custom GO collection recovers the expected
function of a selected protein family and how annotation coverage
affects the denominators used in enrichment.

</details>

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
