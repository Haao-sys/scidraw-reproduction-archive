"use strict";
const selectors = ["query", "category", "language", "source"];
const controls = Object.fromEntries(selectors.map(id => [id, document.getElementById(id)]));
const entries = [...document.querySelectorAll(".entry")];
const count = document.getElementById("visible-count");
const empty = document.getElementById("empty");
const initial = new URL(location.href);

for (const id of selectors) {
  if (initial.searchParams.has(id)) {
    controls[id].value = initial.searchParams.get(id);
  }
}

function filter(updateAddress) {
  const query = controls.query.value.trim().toLocaleLowerCase();
  const terms = query.split(/\s+/).filter(Boolean);
  const number = /^\d{1,3}$/.test(query) ? query.padStart(3, "0") : null;
  let found = 0;
  for (const item of entries) {
    const textMatch = number ? item.dataset.key === number : terms.every(term => item.dataset.query.includes(term));
    const categoryMatch = !controls.category.value || item.dataset.category === controls.category.value;
    const languageMatch = !controls.language.value || item.dataset.language.split(" ").includes(controls.language.value);
    const wanted = controls.source.value;
    const sourceMatch = !wanted || (wanted === "archive" ? item.dataset.source !== "no-archive" : wanted === item.dataset.source);
    item.hidden = !(textMatch && categoryMatch && languageMatch && sourceMatch);
    if (!item.hidden) found += 1;
  }
  count.textContent = found + " 个案例";
  empty.hidden = found !== 0;
  if (updateAddress && location.protocol !== "file:") {
    const url = new URL(location.href);
    url.searchParams.delete("level");
    for (const id of selectors) {
      if (controls[id].value) url.searchParams.set(id, controls[id].value);
      else url.searchParams.delete(id);
    }
    history.replaceState(null, "", url);
  }
}
for (const id of selectors) {
  controls[id].addEventListener(id === "query" ? "input" : "change", () => filter(true));
}
document.querySelector(".filters").addEventListener("submit", event => event.preventDefault());
document.getElementById("reset").addEventListener("click", () => {
  for (const id of selectors) controls[id].value = "";
  filter(true);
  controls.query.focus();
});
filter(false);
