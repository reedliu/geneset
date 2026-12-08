<script setup>
import { withBase } from 'vitepress'
</script>

<template>
  <figure class="cover-figure">
    <figcaption>
      <span class="figure-caption-title">DNA replication</span>
      <span class="figure-caption-source">GSE42872 · WikiPathways WP466</span>
    </figcaption>
    <div class="figure-image">
      <img
        :src="withBase('/figures/gsea-dna-replication.png')"
        alt="GSEA running score for DNA replication, with gene hits concentrated toward lower expression ranks"
      >
    </div>
    <dl>
      <div><dt>ORA hits</dt><dd>23</dd></div>
      <div><dt>GSEA NES</dt><dd>−2.74</dd></div>
    </dl>
  </figure>
</template>
