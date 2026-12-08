import DefaultTheme from 'vitepress/theme'
import CatalogCoverage from './CatalogCoverage.vue'
import './style.css'

export default {
  extends: DefaultTheme,
  enhanceApp({ app }) {
    app.component('CatalogCoverage', CatalogCoverage)
  }
}
