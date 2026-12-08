# Starlight guide

The guide builds from the R Markdown chapters in [book](../book). The catalog reads the coverage snapshot at build time.

```sh
npm --prefix book-starlight ci --ignore-scripts
ASTRO_TELEMETRY_DISABLED=1 npm --prefix book-starlight run build
npm --prefix book-starlight run preview
```

The built site is written to `book-starlight/dist` and served from `docs/starlight` on GitHub Pages.

The analysis chapter ends by saving an RDS that contains the results and the pathway snapshot. From the repository root, rebuild the figures with R, ggplot2, fgsea, svglite, and ragg.

```sh
Rscript book-starlight/figures.R gse42872-wikipathways.rds book-starlight/public/figures
```
