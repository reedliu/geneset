# geneset 1.0.0

- Add `getComplexPortal()` for curated protein complexes and their evidence codes.
- Add `buildGOSets()` to read a local GO annotation file and optionally save an
  RDS for enrichment with genekitr.
- Import GMT, text and Excel files with `readSets()`.
- Report gene ID types in published annotations and the species catalog.
  Check known organism and identifier conflicts before comparing collections.

- Read published snapshots and select reproducible releases with
  `findSets(show = "versions")`. Results retain annotation dates and versions when
  available. Verified local copies can be reused.
- List applicable KEGG releases by category and organism.
- Accept scientific names with spaces or underscores and use the same
  aliases across getters. Suggest the intended species for common KEGG typos.
- Match exact organism codes first. The MSigDB catalog reports categories
  and versions accepted by `getMsigdb()`.
- Identify fallback to local files in annotation messages and metadata.
- Use the current gene2pubmed mapping by default for human, mouse and rat MeSH.
- Use `findSets()` to search by species, browse Enrichr libraries and
  find releases. The collection view combines categories with `compact = TRUE`.
  R and the online species search use the same aliases.
- Add direct getters for published reference and disease collections, and
  add Enrichr library discovery and a gene-set comparison helper.
- Read prebuilt GO bundles with `getGO(annotation_dir = ...)`. KEGG and
  precomputed MSigDB ortholog collections use the published archives.
- Update the Quick Start and include an ORA and GSEA vignette.
