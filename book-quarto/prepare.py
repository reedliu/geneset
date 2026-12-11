"""Prepare shared guide chapters and local assets for Quarto."""

from hashlib import sha256
from pathlib import Path
import re
from shutil import copyfile, copytree


project = Path(__file__).resolve().parent
repo = project.parent
book = repo / "book"
figure_assets = repo / "docs" / "figures" / "enrichment"
sources = {
    "look-up": "index.Rmd",
    "libraries": "03-libraries.Rmd",
    "enrichment": "07-enrichment.Rmd",
}
catalog_groups = {
    "getgo": "Pathways and functions",
    "getmesh": "Literature and curated collections",
    "getinterpro": "Proteins and tissue expression",
    "getdo": "Disease and phenotype",
}
headings = re.compile(r"^(#+) (.+) \{#([\w-]+)\}$", re.MULTILINE)
details = re.compile(r"^<details(?: id=\"[\w-]+\")?>\n<summary>[^\n]+</summary>\n\n[\s\S]+?^</details>", re.MULTILINE)

chapters = {}
anchors = {}
for page, filename in sources.items():
    body = (book / filename).read_text(encoding="utf-8")
    body = re.sub(r"\A---\n[\s\S]*?\n---\n+", "", body)
    for _, _, anchor in headings.findall(body):
        anchors[anchor] = page
    for anchor in re.findall(r'^<details id="([\w-]+)">', body, re.MULTILINE):
        anchors[anchor] = page
    chapters[page] = body


def link_sections(body, page):
    def link(match):
        anchor = match[1]
        target = anchors[anchor]
        return f"](#{anchor})" if target == page else f"]({target}.qmd#{anchor})"

    return re.sub(r"\]\(#([\w-]+)\)", link, body)


def catalog_heading(match):
    level, title, anchor = match.groups()
    if not anchor.startswith("get") or level != "##":
        return match[0]
    group = catalog_groups.get(anchor)
    prefix = f"## {group}\n\n" if group else ""
    return f"{prefix}### `{title}` {{#{anchor}}}"


def kegg_tabs(body):
    start = body.index('```r\nsets <- getKEGG(')
    end = body.index('`hsa00010` is glycolysis', start)
    example = body[start:end]
    options = (
        "#### Official API {.unnumbered .unlisted}\n\n"
        '```r\nsets <- getKEGG("hsa", "pathway", source = "rest")\n'
        "head(sets$geneset, 3)\n```\n\n"
        "Results are cached for 24 hours. "
        "Add `refresh = TRUE` to request the current data immediately. "
        "The version identifies the returned tables. Save `sets` with `saveRDS()` "
        "to use the same tables later. Use a published release for BRITE.\n\n"
    )
    tabs = (
        "::: {.panel-tabset}\n\n"
        "#### Published release {.unnumbered .unlisted}\n\n"
        + example + options + ":::\n\n"
    )
    body = body[:start] + tabs + body[end:]
    return re.sub(r"^To query the official API directly, .+\n\n", "", body, flags=re.MULTILINE)


def analysis_figures(body):
    figures = [
        (
            "ORA dot plot",
            "ora-pathways",
            "Fold enrichment for eight WikiPathways terms. The diamond marks DNA replication.",
            "The eight pathways with the smallest adjusted P values. Fold enrichment "
            "compares the fraction of selected genes in a pathway with the corresponding "
            "background fraction. The dashed line marks a ratio of 1. DNA replication "
            "contains 23 of 262 annotated selected genes and 41 of 7,983 annotated background genes.",
            {"Source data": "ora-source.csv"},
        ),
        (
            "DNA replication GSEA",
            "gsea-dna-replication",
            "Running enrichment score for DNA replication. The minimum and CDK2 are marked.",
            "Ticks mark the 41 DNA replication genes in the ranking. The dot marks the minimum "
            "running score and the triangle marks CDK2. The normalized enrichment score is −2.75.",
            {"Ranked genes": "gsea-ranks.csv", "Curve data": "gsea-curve.csv",
             "GSEA result": "gsea-summary.csv"},
        ),
    ]
    for number, (old_alt, name, alt, caption, data_files) in enumerate(figures, 1):
        path = "figures/enrichment/"
        files = {label: f"{name}.{label.lower()}" for label in ("PDF", "SVG", "TIFF")}
        files.update(data_files)
        files["R script"] = "figure-code.R"
        links = " · ".join(f"[{label}]({path}{file})" for label, file in files.items())
        svg = files["SVG"]
        revision = sha256((figure_assets / svg).read_bytes()).hexdigest()[:8]
        figure = (
            f'<figure class="analysis-figure">\n'
            f'<img src="{path}{svg}?v={revision}" alt="{alt}">\n'
            f"<figcaption>Figure {number}. {caption}</figcaption>\n</figure>\n\n"
            '::: {.figure-files}\n' + links + '\n:::\n\n'
        )
        image = re.compile(r"^!\[" + old_alt + r"[^\n]+\n[\s\S]+?(?=^</details>)</details>\n\n", re.MULTILINE)
        body, replaced = image.subn(lambda _: figure, body, count=1)
        if not replaced:
            raise ValueError(f"Missing figure in analysis chapter: {old_alt}")
    return body.replace("### Read the ORA dot plot", "### Read the ORA results")


generated = project / "_chapters"
generated.mkdir(exist_ok=True)
readme = (repo / "README.md").read_text(encoding="utf-8")
functions = readme.split("\n## Find the right function\n\n", 1)[1].split("\n\n", 1)[0]
functions = re.sub(r"https://reedliu\.github\.io/geneset/([\w-]+)\.html", r"\1.qmd", functions)
(generated / "functions.md").write_text(functions + "\n", encoding="utf-8")

for page, body in chapters.items():
    body = headings.sub(
        lambda match: f'<span id="{match[3]}"></span>' if match[1] == "#" else match[0],
        body,
        count=1,
    )
    body = re.sub(r"^```\{r setup,[^\n]+\}\n[\s\S]*?^```\n+", "", body, flags=re.MULTILINE)
    body = re.sub(r"^```\{r[^\n]*\}$", "```r", body, flags=re.MULTILINE)
    body = link_sections(body, page)
    if page == "libraries":
        body = kegg_tabs(headings.sub(catalog_heading, body))
    if page == "enrichment":
        body = analysis_figures(body)
        body = re.sub(
            r"\]\(figures/enrichment/([^/?#]+\.R)\)",
            lambda match: f"](figures/enrichment/{match[1]}"
            f"?v={sha256((figure_assets / match[1]).read_bytes()).hexdigest()[:8]})",
            body,
        )
    body = details.sub(lambda match: re.sub(r"(</?details[^>]*>|<summary>.+?</summary>)", r"\n\1\n", match[0]), body)
    (generated / f"{page}.md").write_text(body, encoding="utf-8")

copyfile(book / "library-coverage.css", project / "quarto-coverage.css")
copyfile(repo / "docs" / "geneset-hex.svg", project / "geneset-hex.svg")
copytree(repo / "docs" / "downloads", project / "downloads", dirs_exist_ok=True)
copytree(figure_assets, project / "figures" / "enrichment", dirs_exist_ok=True)
