import { mkdir, readFile, copyFile, writeFile } from 'node:fs/promises'
import { join } from 'node:path'
import { fileURLToPath } from 'node:url'

const site = fileURLToPath(new URL('.', import.meta.url))
const book = join(site, '..', 'book')
const docs = join(site, 'src/content/docs')
const base = '/geneset/starlight/'
const chapters = [
  ['start', 'index.Rmd', 'Look up a pathway'],
  ['libraries', '03-libraries.Rmd', 'Gene-set catalog'],
  ['enrichment', '07-enrichment.Rmd', 'Analyze a real dataset']
]

const sources = new Map()
const anchors = new Map()
for (const [route, filename] of chapters) {
  const source = (await readFile(join(book, filename), 'utf8')).replace(/^---\n[\s\S]*?\n---\n+/, '')
  sources.set(route, source)
  for (const match of source.matchAll(/\{#([\w-]+)\}|<(?:span|details) id="([\w-]+)"/g)) {
    anchors.set(match[1] ?? match[2], route)
  }
}

const coverage = sources.get('libraries').match(/<!-- coverage-releases:[\s\S]+?<!-- coverage-end -->/)[0]
const totals = coverage.match(/<dl class="coverage-totals">[\s\S]+?<\/dl>/)[0]
const home = await readFile(join(site, 'home.md'), 'utf8')

function figure(name, alt, legend, dataLinks) {
  const path = base + 'figures/' + name
  const links = ['PDF', 'SVG', 'TIFF'].map(format => `[${format}](${path}.${format.toLowerCase()})`)
  return `<figure class="analysis-figure">

![${alt}](${path}.svg)

<figcaption>${legend}</figcaption>
</figure>

${[...links, ...dataLinks, `[R source](${base}figures/figure-code.R)`].join(' · ')}
`
}

await mkdir(docs, { recursive: true })
await writeFile(join(docs, 'index.md'), home.replace('<!-- coverage-totals -->', totals))
await copyFile(join(site, 'figures.R'), join(site, 'public/figures/figure-code.R'))

for (const [chapter, [route, , title]] of chapters.entries()) {
  const source = sources.get(route)
  let markdown = source
    .replace(/^# [^\n]+\n+/, '')
    .replace(/^```\{r setup,[^\n]+\}\n[\s\S]*?^```\n+/m, '')
    .replace(/^```\{r[^\n]*\}$/gm, '```r')
    .replace(/^```\{=html\}\n([\s\S]*?)^```$/m, '$1')
    .replace(/^::: \{\.analysis-nav[^\n]+\}$/m, ':::note[Analysis steps]')
    .replace(/\)\{\.btn \.btn-primary\}/g, ')')
    .replace(/\]\(downloads\/([^\n)]+)\)/g, '](https://reedliu.github.io/geneset/downloads/$1)')
    .replace(/\]\(#([\w-]+)\)/g, (link, id) => {
      const target = anchors.get(id)
      if (!target) throw new Error(`Unknown section ${id} in ${route}`)
      return target === route ? link : `](${base}${target}/#${id})`
    })

  if (route === 'enrichment') {
    markdown = markdown
      .replace(/!\[ORA dot plot[^\n]+[\s\S]+?(?=^## Run GSEA)/m, () => figure(
        'ora-pathways',
        'Fold enrichment for eight WikiPathways terms, with DNA replication highlighted.',
        'Figure 1. The eight pathways with the smallest adjusted P values in the ORA. Fold enrichment compares the fraction of annotated selected genes in a pathway with the corresponding background fraction. The diamond marks DNA replication. The hits column gives the number of selected genes in each pathway.',
        [`[Source data](${base}figures/ora-source.csv)`]
      ) + '\n')
      .replace(/!\[DNA replication GSEA[^\n]+[\s\S]+?(?=^## Interpret and save)/m, () => figure(
        'gsea-dna-replication',
        'Running enrichment score for DNA replication, with pathway-member ranks and CDK2 marked.',
        'Figure 2. DNA replication members concentrate toward the negative end of the ranked list. The dot marks the minimum running enrichment score. Ticks mark the 41 pathway members in the ranking. The triangle marks CDK2. The normalized enrichment score is −2.74.',
        [`[Ranked genes](${base}figures/gsea-ranks.csv)`, `[Curve data](${base}figures/gsea-curve.csv)`]
      ) + '\n')
  }

  await writeFile(join(docs, `${route}.md`), `---\ntitle: "${chapter + 1} · ${title}"\n---\n\n${markdown}`)
}
