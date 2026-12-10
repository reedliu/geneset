const query = document.getElementById("species-query");
const databaseFilter = document.getElementById("species-database");
const status = document.getElementById("species-status");
const results = document.getElementById("species-results");
const pageLabel = document.getElementById("species-page");
const previous = document.getElementById("species-previous");
const next = document.getElementById("species-next");
const pageSize = 20;

let catalog;
let matches = [];
let page = 0;

function render() {
  const start = page * pageSize;
  const displayed = matches.slice(start, start + pageSize);
  const rows = displayed.map(({name, code, database, guide, category, idType, version}) => {
    const row = document.createElement("tr");
    row.insertCell().textContent = name;
    row.insertCell().appendChild(document.createElement("code")).textContent = code;
    const link = row.insertCell().appendChild(document.createElement("a"));
    link.href = "libraries.html" + guide;
    link.textContent = database;
    row.insertCell().textContent = category;
    row.insertCell().textContent = idType;
    row.insertCell().appendChild(document.createElement("code")).textContent = version;
    return row;
  });
  results.replaceChildren(...rows);
  status.textContent = matches.length ?
    `${matches.length.toLocaleString()} collections · Updated ${catalog.date}` :
    "No collections found.";
  pageLabel.textContent = displayed.length ? `${start + 1}–${start + displayed.length}` : "";
  previous.disabled = page === 0;
  next.disabled = start + pageSize >= matches.length;
}

function filter() {
  const key = query.value.trim().toLowerCase();
  const words = key.replace(/[_\s]+/g, " ").trim();
  const alias = Object.hasOwn(catalog.aliases, words) ? catalog.aliases[words] : null;
  const terms = (alias ? [alias] : [key, words]).filter(Boolean);
  matches = [];
  for (const [source, database] of Object.entries(catalog.databases)) {
    if (databaseFilter.value && databaseFilter.value !== source) continue;
    const organisms = Object.entries(database.organisms);
    const exact = organisms.filter(([code]) => code.toLowerCase() === key);
    const selected = exact.length ? exact : organisms.filter(([code, name]) =>
      !terms.length || terms.some(term =>
        code.toLowerCase().includes(term) || name.toLowerCase().includes(term)));
    const codes = new Set(selected.map(([code]) => code));
    for (const collection of database.collections) {
      for (const code of collection.codes) {
        if (codes.has(code)) {
          matches.push({name: database.organisms[code], code, database: database.label,
                        guide: database.guide, category: collection.category,
                        idType: collection.id_type || "Unknown", version: collection.version});
        }
      }
    }
  }
  matches.sort((a, b) => a.name.localeCompare(b.name) || a.database.localeCompare(b.database));
  page = 0;
  render();
}

fetch("species.json", {cache: "no-cache"})
  .then(response => {
    if (!response.ok) throw new Error(response.status);
    return response.json();
  })
  .then(data => {
    catalog = data;
    for (const [source, database] of Object.entries(catalog.databases)) {
      databaseFilter.add(new Option(database.label, source));
    }
    const url = new URLSearchParams(location.search);
    query.value = url.get("species") || "";
    databaseFilter.value = Object.hasOwn(catalog.databases, url.get("source")) ? url.get("source") : "";
    query.addEventListener("input", filter);
    databaseFilter.addEventListener("change", filter);
    previous.addEventListener("click", () => { page--; render(); });
    next.addEventListener("click", () => { page++; render(); });
    filter();
  })
  .catch(() => { status.textContent = "The catalog could not load. Refresh the page to try again."; });
