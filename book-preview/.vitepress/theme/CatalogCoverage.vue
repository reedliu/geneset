<script setup>
import coverage from '../../.pages/coverage.html?raw'

function toggleSubset(event) {
  const button = event.target.closest('.coverage-toggle')
  if (!button) return

  const expanded = button.getAttribute('aria-expanded') === 'false'
  button.setAttribute('aria-expanded', String(expanded))
  for (const id of button.getAttribute('aria-controls').split(' ')) {
    document.getElementById(id).hidden = !expanded
  }
}
</script>

<template>
  <div class="catalog-coverage" @click="toggleSubset" v-html="coverage"></div>
</template>
