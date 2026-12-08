import { mkdir, readFile, copyFile, writeFile } from 'node:fs/promises'
import { join } from 'node:path'
import { fileURLToPath } from 'node:url'

const preview = fileURLToPath(new URL('.', import.meta.url))
const book = join(preview, '..', 'book')
const pages = join(preview, '.pages')
const chapters = new Map([
  ['start', 'index.Rmd'],
  ['libraries', '03-libraries.Rmd'],
  ['enrichment', '07-enrichment.Rmd']
])

const sources = new Map()
const anchors = new Map()
for (const [route, name] of chapters) {
  const source = (await readFile(join(book, name), 'utf8')).replace(/^---\n[\s\S]*?\n---\n+/, '')
  sources.set(route, source)
  for (const match of source.matchAll(/^#{1,6} (.+?)(?: \{#([\w-]+)\})?$/gm)) {
    const id = match[2] ?? match[1].toLowerCase().replace(/[^a-z0-9 -]/g, '').replace(/ +/g, '-')
    anchors.set(id, route)
  }
  for (const [, id] of source.matchAll(/<(?:span|details) id="([\w-]+)"/g)) {
    anchors.set(id, route)
  }
}

await mkdir(join(pages, 'public', 'figures'), { recursive: true })
for (const name of ['ora-dotplot.png', 'gsea-dna-replication.png']) {
  await copyFile(join(book, 'figures', name), join(pages, 'public', 'figures', name))
}

const coverage = sources.get('libraries').match(/<!-- coverage-releases:[\s\S]+?<!-- coverage-end -->/)[0]
await writeFile(join(pages, 'coverage.html'), coverage, 'utf8')

for (const [route, source] of sources) {
  const markdown = source
    .replace(/^```\{r setup,[^\n]+\}\n[\s\S]*?^```\n+/m, '')
    .replace(/^```\{r[^\n]*\}$/gm, '```r')
    .replace(/^```\{=html\}\n[\s\S]*?^```$/m, '<CatalogCoverage />')
    .replace(/^::: \{\.analysis-nav[^\n]+\}$/m, '::: info In this chapter')
    .replace(/<details(?: id="([\w-]+)")?>\n<summary>(.*?)<\/summary>/g,
      (_, id, title) => (id ? `<span id="${id}"></span>\n\n` : '') + `::: details ${title}`)
    .replace(/<\/details>/g, ':::')
    .replace(/\)\{\.btn \.btn-primary\}/g, ')')
    .replace(/\]\(figures\/([^\n)]+)\)\{[^\n]+\}/g, '](/figures/$1)')
    .replace(/\]\(downloads\/([^\n)]+)\)/g, '](https://reedliu.github.io/geneset/downloads/$1)')
    .replace(/\]\(#([\w-]+)\)/g, (link, id) => {
      const target = anchors.get(id)
      if (!target) throw new Error(`Unknown section ${id} in ${route}`)
      return target === route ? link : `](./${target}.md#${id})`
    })
  await writeFile(join(pages, `${route}.md`), markdown, 'utf8')
}

const home = await readFile(join(preview, 'home.md'), 'utf8')
const totals = coverage.match(/<dl class="coverage-totals">[\s\S]+?<\/dl>/)[0]
await writeFile(join(pages, 'index.md'), home.replace('<!-- coverage-totals -->', totals), 'utf8')
