"use strict";
const selectors = ["query", "category", "level", "source"];
const controls = Object.fromEntries(selectors.map(id => [id, document.getElementById(id)]));
const entries = [...document.querySelectorAll(".entry")];
const count = document.getElementById("visible-count");
const empty = document.getElementById("empty");
const queryString = new URL(location.href);

for (const id of selectors) {
  if (queryString.searchParams.has(id)) {
    controls[id].value = queryString.searchParams.get(id);
  }
}

function filter(updateAddress) {
  const query = controls.query.value.trim().toLocaleLowerCase();
  const terms = query.split(/\s+/).filter(Boolean);
  const number = /^\d{1,3}$/.test(query) ? query.padStart(3, "0") : null;
  let found = 0;
  for (const item of entries) {
    const textMatch = number ? item.dataset.key === number : terms.every(term => item.dataset.query.includes(term));
    const selectorsMatch = ["category", "level", "source"].every(id =>
      !controls[id].value || controls[id].value === item.dataset[id]
    );
    item.hidden = !(textMatch && selectorsMatch);
    if (!item.hidden) found += 1;
  }
  count.textContent = found + " 个案例";
  empty.hidden = found !== 0;
  if (updateAddress && location.protocol !== "file:") {
    const url = new URL(location.href);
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
