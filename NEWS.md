# geneset 1.0.0

- Read published snapshots and select reproducible releases with
  `annotationVersions()`. Results retain annotation dates and versions when
  available. Verified local copies can be reused.
- Add direct getters for published reference and disease collections, and
  add Enrichr library discovery and a gene-set comparison helper.
- Read prebuilt GO bundles with `getGO(annotation_dir = ...)`. KEGG and
  precomputed MSigDB ortholog collections use the published archives.
- Update the Quick Start and include an ORA and GSEA vignette.
