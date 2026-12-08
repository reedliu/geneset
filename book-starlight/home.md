---
title: geneset User Guide
description: A practical guide to gene sets and enrichment analysis in R.
tableOfContents: false
---

Download published gene sets in R, check the version and gene identifiers, and use the same sets in a reproducible analysis.

<div class="home-methods">
  <a href="./start/"><span>1</span><div><strong>Look up a pathway</strong><p>Read term names and gene memberships. Save the release ID.</p></div></a>
  <a href="./libraries/"><span>2</span><div><strong>Choose a gene-set collection</strong><p>Compare databases, species and identifier types.</p></div></a>
  <a href="./enrichment/"><span>3</span><div><strong>Analyze a real dataset</strong><p>Follow DNA replication genes through ORA and GSEA.</p></div></a>
</div>

<section class="home-coverage" aria-label="Database coverage">
  <a href="./libraries/#library-coverage">Published data coverage →</a>

<!-- coverage-totals -->

</section>

## First query

```r
sets <- geneset::getWiki("human")
head(sets$geneset)
```

Each row links a pathway ID to an NCBI Gene ID. [Install geneset and follow the example](./start/#get-started)
