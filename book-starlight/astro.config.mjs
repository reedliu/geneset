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
    tableOfContents: { minHeadingLevel: 2, maxHeadingLevel: 3 },
    customCss: ['@fontsource-variable/inter', './src/guide.css']
  })],
  markdown: {
    remarkPlugins: [function numberChapterHeadings() {
      return (tree, file) => {
        const chapters = { start: 1, libraries: 2, enrichment: 3 }
        const chapter = chapters[file.stem]
        let section = 0
        let subsection = 0
        for (const node of tree.children) {
          if (node.type !== 'heading') continue
          const last = node.children.at(-1)
          const match = last?.type === 'text' && last.value.match(/ \{#([\w-]+)\}$/)
          if (match) {
            last.value = last.value.slice(0, match.index)
            node.data ??= {}
            node.data.hProperties = { id: match[1] }
          }
          if (!chapter || ![2, 3].includes(node.depth)) continue
          if (node.depth === 2) {
            section += 1
            subsection = 0
          }
          const number = node.depth === 2 ? `${chapter}.${section}` : `${chapter}.${section}.${++subsection}`
          node.children.unshift({ type: 'text', value: `${number}  ` })
        }
      }
    }]
  }
})
