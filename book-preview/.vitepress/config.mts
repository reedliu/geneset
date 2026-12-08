import { defineConfig } from 'vitepress'

export default defineConfig({
  title: 'geneset',
  description: 'A practical guide to gene sets and enrichment analysis in R.',
  base: '/geneset/vitepress/',
  srcDir: '.pages',
  cleanUrls: false,
  themeConfig: {
    siteTitle: 'geneset',
    search: { provider: 'local' },
    nav: [
      { text: 'Guide', link: '/start' },
      { text: 'Catalog', link: '/libraries' },
      { text: 'Analysis', link: '/enrichment' }
    ],
    sidebar: [
      { text: 'Look up a pathway', link: '/start' },
      { text: 'Gene-set catalog', link: '/libraries' },
      { text: 'Analyze a real dataset', link: '/enrichment' }
    ],
    outline: [2, 3],
    socialLinks: [{ icon: 'github', link: 'https://github.com/reedliu/geneset' }],
    footer: { copyright: 'geneset User Guide · Yunze Liu' }
  }
})
