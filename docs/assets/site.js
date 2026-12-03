const search = document.querySelector("#function-search");
const cards = [...document.querySelectorAll(".function-card")];
const groups = [...document.querySelectorAll(".function-group")];

if (search) {
  document.querySelector(".search-controls").hidden = false;

  search.addEventListener("input", () => {
    const words = search.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
    let count = 0;
    for (const card of cards) {
      const text = card.textContent.toLowerCase();
      card.hidden = !words.every(word => text.includes(word));
      if (!card.hidden) count++;
    }
    for (const group of groups) {
      group.hidden = !group.querySelector(".function-card:not([hidden])");
    }
    document.querySelector("#search-status").textContent =
      count ? `${count} functions` : "No matching functions.";
  });
}

function followSection() {
  const name = location.hash.slice(1);
  const target = document.getElementById(name);

  if (!target && name && document.querySelector(".quick-start")) {
    location.replace("reference.html" + location.hash);
  }

  const detail = target?.closest("details");
  if (detail) detail.open = true;
  if (search && target?.closest("[hidden]")) {
    search.value = "";
    search.dispatchEvent(new Event("input"));
    target.scrollIntoView();
  }
}

followSection();
window.addEventListener("hashchange", followSection);

for (const button of document.querySelectorAll(".copy-code")) {
  if (!navigator.clipboard) continue;
  button.hidden = false;
  button.addEventListener("click", async () => {
    const code = button.parentElement.nextElementSibling.textContent;
    try {
      await navigator.clipboard.writeText(code);
      button.textContent = "Copied";
    } catch {
      button.textContent = "Select code to copy";
    }
    window.setTimeout(() => { button.textContent = "Copy"; }, 1500);
  });
}
