# VitePress preview

The preview builds from the three R Markdown chapters in [book](../book). The catalog uses the coverage snapshot in the chapter source at build time.

Run these commands from the project root.

```sh
npm --prefix book-preview ci
npm --prefix book-preview run build
npm --prefix book-preview run preview
```

Open `http://localhost:4173/geneset/vitepress/`. The static build is in `book-preview/.vitepress/dist`. It is served from `docs/vitepress` on GitHub Pages.
