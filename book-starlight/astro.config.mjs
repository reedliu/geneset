import { defineConfig } from 'astro/config'
import starlight from '@astrojs/starlight'

export default defineConfig({
  site: 'https://reedliu.github.io',
  base: '/geneset/starlight/',
  integrations: [starlight({
    title: 'geneset',
    description: 'A practical guide to gene sets and enrichment analysis in R.',
    social: [{ icon: 'github', label: 'GitHub', href: 'https://github.com/reedliu/geneset' }],
    sidebar: [
      { label: 'User guide', link: '/' },
      { label: '1 · Look up a pathway', slug: 'start' },
      { label: '2 · Gene-set catalog', slug: 'libraries' },
      { label: '3 · Analyze a dataset', slug: 'enrichment' }
    ],
    tableOfContents: { minHeadingLevel: 2, maxHeadingLevel: 2 },
    customCss: ['@fontsource-variable/inter', './src/guide.css']
  })],
  markdown: {
    remarkPlugins: [function preserveHeadingAnchors() {
      return (tree) => {
        for (const node of tree.children) {
          if (node.type !== 'heading') continue
          const last = node.children.at(-1)
          const match = last?.type === 'text' && last.value.match(/ \{#([\w-]+)\}$/)
          if (!match) continue
          last.value = last.value.slice(0, match.index)
          node.data ??= {}
          node.data.hProperties = { id: match[1] }
        }
      }
    }]
  }
})
