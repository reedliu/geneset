"""Sync README and website groups from docs/function-groups.json.

Run python3 docs/update-function-groups.py after changing the list.
Edit reference-examples.json to add a call. Run the example capture script
to refresh its output before generating the website.
"""

import json
import re
from hashlib import sha256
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


def function_entry(name, example, result):
    help_url = (
        "https://github.com/reedliu/geneset/blob/annotation-catalog-and-collections"
        f"/man/{name}.Rd"
    )
    help_link = f'<a class="reference-link" href="{help_url}">Arguments and options</a>'
    description = escape(example.get("description", ""))
    lines = [
        f'<details class="function-card" id="{name}">',
        '<summary class="function-summary">',
        f'<code class="function-name">{name}()</code>',
        f'<span class="function-description">{description}</span>',
        *(f'<span id="{escape(alias)}"></span>' for alias in example.get("aliases", [])),
        '</summary>',
        '<div class="function-example">',
    ]
    if example:
        code = "\n".join(example["code"])
        returns = escape(example["returns"])
        lines.extend([
            '<div class="example-columns">',
            '<div class="code-shell">',
            '<div class="code-head"><span>R call</span>'
            f'<button class="copy-code" type="button" hidden aria-label="Copy {name} example">'
            'Copy</button></div>',
            f'<pre><code>{escape(code)}</code></pre>',
            '</div>',
            '<div class="example-result">',
        ])
        if result.get("sha256") == sha256(code.encode()).hexdigest():
            output = escape("\n".join(result["output"]))
            lines.append(f'<div class="output"><span class="output-label">R output</span>'
                         f'<pre><code>{output}</code></pre></div>')
        elif example.get("pending"):
            lines.append('<p class="availability">Available after the first public snapshot.</p>')
        lines.extend([
            f'<p class="result">{returns}</p>',
            '</div></div>',
        ])
    lines.extend([help_link, '</div></details>'])
    return "\n".join(lines)


def update_reference(text, groups, examples, results):
    navigation = []
    sections = []
    for group in groups:
        key = group["id"]
        title = escape(group["title"])
        navigation.append(f'      <a href="#{key}">{title}</a>')
        entries = [function_entry(name, examples.get(name, {}), results.get(name, {}))
                   for name in group["functions"]]
        sections.append(
            f'<section class="function-group" id="{key}">\n'
            f'<h2>{title}</h2><div class="function-list">\n'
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
        examples = json.loads((docs / "reference-examples.json").read_text(encoding="utf-8"))
        results = json.loads((docs / "reference-results.json").read_text(encoding="utf-8"))
        updates[reference] = update_reference(reference.read_text(encoding="utf-8"),
                                              groups, examples, results)
    for path, content in updates.items():
        if path.read_text(encoding="utf-8") != content:
            path.write_text(content, encoding="utf-8")


if __name__ == "__main__":
    main()
