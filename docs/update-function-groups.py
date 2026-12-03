"""Sync README and website groups from docs/function-groups.json.

Run python3 docs/update-function-groups.py after changing the list.
Existing website examples travel with their function cards. A new entry
gets a card linked to its R help. Publish both branches from the same list.
"""

import json
import re
from html import escape
from pathlib import Path


def replace_block(text, label, content):
    start = f"<!-- BEGIN {label} -->"
    end = f"<!-- END {label} -->"
    before, _, rest = text.partition(start)
    _, found, after = rest.partition(end)
    if not found:
        raise ValueError(f"Missing generated block for {label}")
    return f"{before}{start}\n{content}\n{end}{after}"


def readme_table(groups):
    website = "https://reedliu.github.io/geneset/reference.html"
    lines = ["| Group | Functions |", "| --- | --- |"]
    for group in groups:
        functions = ", ".join(f"`{name}()`" for name in group["functions"])
        lines.append(f"| [{group['title']}]({website}#{group['id']}) | {functions} |")
    return "\n".join(lines)


def update_reference(text, groups):
    cards = {
        name: markup
        for markup, name in re.findall(
            r'(<article class="function-card" id="([A-Za-z0-9]+)"[\s\S]*?</article>)', text
        )
    }
    navigation = []
    sections = []
    help_url = "https://github.com/reedliu/geneset/blob/annotation-catalog-and-collections/man"
    for group in groups:
        key = group["id"]
        title = escape(group["title"])
        navigation.append(f'      <a href="#{key}">{title}</a>')
        entries = []
        for name in group["functions"]:
            if name in cards:
                card = re.sub(r'data-category="[^"]+"', f'data-category="{key}"',
                              cards[name], count=1)
            else:
                card = (
                    f'<article class="function-card" id="{name}" data-category="{key}">\n'
                    f'<div class="card-top"><a class="function-name" href="#{name}">{name}()</a>'
                    '<a class="preview-tag" href="#preview-install">Preview</a></div>\n'
                    f'<a class="reference-link" href="{help_url}/{name}.Rd">R help</a>\n'
                    '</article>'
                )
            entries.append(card)
        sections.append(
            f'<section class="function-group" id="{key}">\n'
            f'<div class="group-heading"><h3>{title}</h3></div><div class="card-grid">\n'
            + "\n".join(entries) + "\n</div></section>"
        )
    text = replace_block(text, "FUNCTION NAVIGATION", "\n".join(navigation))
    text = replace_block(text, "FUNCTION GROUPS", "\n".join(sections))
    count = sum(len(group["functions"]) for group in groups)
    return re.sub(r'(id="search-status" role="status">)\d+ functions',
                  rf"\g<1>{count} functions", text, count=1)


def main():
    docs = Path(__file__).resolve().parent
    groups = json.loads((docs / "function-groups.json").read_text(encoding="utf-8"))
    readme = docs.parent / "README.md"
    reference = docs / "reference.html"
    updates = {readme: replace_block(readme.read_text(encoding="utf-8"),
                                    "FUNCTION GROUPS", readme_table(groups))}
    if reference.exists():
        updates[reference] = update_reference(reference.read_text(encoding="utf-8"), groups)
    for path, content in updates.items():
        if path.read_text(encoding="utf-8") != content:
            path.write_text(content, encoding="utf-8")


if __name__ == "__main__":
    main()
