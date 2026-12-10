# geneset 1.0.0

- Add `makeGO()` to read a local GO annotation file and optionally save an
  RDS for enrichment with genekitr.
- Import GMT, text and Excel files with `makeGeneSet()`.
- Report identifier types for KEGG and common GO organisms. Check known
  organism and identifier conflicts before comparing collections.

- Read published snapshots and select reproducible releases with
  `annotationVersions()`. Results retain annotation dates and versions when
  available. Verified local copies can be reused.
- List applicable KEGG releases by category and organism.
- Search published collections by species with `annotationCatalog()`.
- List species by getter with `supportedSpecies()` and suggest close names when
  an organism query fails.
- Add direct getters for published reference and disease collections, and
  add Enrichr library discovery and a gene-set comparison helper.
- Read prebuilt GO bundles with `getGO(annotation_dir = ...)`. KEGG and
  precomputed MSigDB ortholog collections use the published archives.
- Update the Quick Start and include an ORA and GSEA vignette.
