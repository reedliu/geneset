import { h } from 'vue'
import DefaultTheme from 'vitepress/theme'
import '@fontsource/instrument-serif/latin-400.css'
import CatalogCoverage from './CatalogCoverage.vue'
import CoverFigure from './CoverFigure.vue'
import './style.css'

export default {
  extends: DefaultTheme,
  Layout: () => h(DefaultTheme.Layout, null, {
    'home-hero-image': () => h(CoverFigure)
  }),
  enhanceApp({ app }) {
    app.component('CatalogCoverage', CatalogCoverage)
  }
}
