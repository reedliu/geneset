const filter = document.querySelector("#function-search");
const cards = [...document.querySelectorAll(".function-card")];
const groups = [...document.querySelectorAll(".function-group")];
const filters = [...document.querySelectorAll("[data-filter]")];
const searchStatus = document.querySelector("#search-status");
let category = "all";

function updateResults() {
  const terms = filter.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
  let shown = 0;
  for (const card of cards) {
    const matchesCategory = category === "all" || card.dataset.category === category;
    const searchable = card.textContent.toLowerCase();
    const matchesText = terms.every(term => searchable.includes(term));
    card.hidden = !(matchesCategory && matchesText);
    if (!card.hidden) shown += 1;
  }
  for (const group of groups) {
    group.hidden = !group.querySelector(".function-card:not([hidden])");
  }
  searchStatus.textContent = shown ? `${shown} function${shown === 1 ? "" : "s"}` : "No matching functions. Try a database name or a shorter search.";
}

if (filter) {
  document.querySelector(".search-controls").hidden = false;
  filter.addEventListener("input", updateResults);
  for (const button of filters) {
    button.addEventListener("click", () => {
      category = button.dataset.filter;
      for (const item of filters) item.setAttribute("aria-pressed", String(item === button));
      updateResults();
    });
  }
  window.addEventListener("hashchange", () => {
    const target = document.getElementById(location.hash.slice(1));
    const relevant = target?.matches(".function-card, .function-group");
    if (relevant && target.closest("[hidden]")) {
      category = "all";
      filter.value = "";
      for (const item of filters) {
        item.setAttribute("aria-pressed", String(item.dataset.filter === "all"));
      }
      updateResults();
      target.scrollIntoView();
    }
  });
}

for (const button of document.querySelectorAll(".copy-code")) {
  button.hidden = false;
  button.addEventListener("click", async () => {
    const code = button.parentElement.nextElementSibling.querySelector("code");
    try {
      await navigator.clipboard.writeText(code.textContent);
      button.textContent = "Copied";
    } catch {
      const range = document.createRange();
      range.selectNodeContents(code);
      window.getSelection()?.removeAllRanges();
      window.getSelection()?.addRange(range);
      button.textContent = "Selected";
    }
    window.setTimeout(() => { button.textContent = "Copy"; }, 1500);
  });
}

const chartDialog = document.querySelector("#chart-dialog");
if (chartDialog) {
  const largeImage = chartDialog.querySelector("img");
  document.querySelectorAll("[data-chart]").forEach(link => {
    link.addEventListener("click", event => {
      if (typeof chartDialog.showModal !== "function"
          || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
      event.preventDefault();
      largeImage.src = link.href;
      largeImage.alt = link.querySelector("img")?.alt || "ORA dot plot";
      chartDialog.querySelector(".chart-original").href = link.href;
      chartDialog.showModal();
    });
  });
}
