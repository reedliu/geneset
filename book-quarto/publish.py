"""Copy a successful Quarto build to the GitHub Pages directory."""

import json
from pathlib import Path
from shutil import copyfile, copytree


project = Path(__file__).resolve().parent
build = project / "_book"
docs = project.parent / "docs"
search = json.loads((build / "search.json").read_text(encoding="utf-8"))
# The monthly catalog updater looks for the coverage section by its fragment ID.
for entry in search:
    entry["id"] = entry["href"].partition("#")[2]

for name in ("index.html", "look-up.html", "libraries.html", "enrichment.html"):
    html = (build / name).read_text(encoding="utf-8")
    (docs / name).write_text("\n".join(line.rstrip() for line in html.splitlines()) + "\n",
                             encoding="utf-8")

for name in ("quarto-coverage.css", "quarto-guide.css", "robots.txt", "sitemap.xml"):
    copyfile(build / name, docs / name)
for name in ("site_libs", "figures/enrichment"):
    copytree(build / name, docs / name, dirs_exist_ok=True)
(docs / "search.json").write_text(
    json.dumps(search, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
)
