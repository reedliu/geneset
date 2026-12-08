# Build the user guide

Install Quarto and Python 3. From the repository root, run

```sh
python3 book-quarto/prepare.py
quarto render book-quarto
python3 book-quarto/publish.py
```

GitHub Pages serves the rendered files from `docs/`. To preview the book after preparing the files, run `quarto preview book-quarto`.

Edit the shared chapter text in [book](../book) and the preface in [index.qmd](index.qmd). The build uses the published catalog block, which the monthly data update refreshes in the chapter source and on the site. The worked analysis uses the archived WikiPathways release and the figure source linked from the chapter.
