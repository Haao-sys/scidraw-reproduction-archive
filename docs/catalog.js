"use strict";
(() => {
  const el = id => document.getElementById(id);
  const selectors = ["query","category","language","source","project"].filter(el);
  const entries = [...document.querySelectorAll(".entry")];
  const initial = new URL(location.href);
  const other = new URL(el("other-library").href);
  let savedOnly = initial.searchParams.get("saved")==="1";
  for (const id of selectors) {
    if (initial.searchParams.has(id)) el(id).value = initial.searchParams.get(id);
  }
  function filter(updateAddress=false) {
    const query = el("query").value.trim().toLocaleLowerCase();
    const terms = query.split(/\s+/).filter(Boolean);
    const number = !el("project") && /^\d{1,3}$/.test(query) ? query.padStart(3,"0") : null;
    el("saved-only").setAttribute("aria-pressed", String(savedOnly));
    let found = 0;
    for (const item of entries) {
      const d = item.dataset;
      const textMatch = number ? d.key===number : terms.every(term=>d.query.includes(term));
      const wanted = el("source").value;
      const show = textMatch && (!el("category").value || el("category").value===d.category)
        && (!el("language")?.value || d.language.split(" ").includes(el("language").value))
        && (!el("project")?.value || d.project===el("project").value)
        && (!wanted || (wanted==="archive" ? d.source!=="no-archive" : d.source===wanted))
        && (!savedOnly || !!item.querySelector('[data-save][aria-pressed="true"]'));
      item.hidden = !show;
      if (show) found++;
    }
    el("visible-count").textContent = found + (el("project") ? " 个分图" : " 个案例");
    el("empty").hidden = found!==0;
    other.search = "";
    if (query) other.searchParams.set("query",el("query").value.trim());
    if (savedOnly) other.searchParams.set("saved","1");
    el("other-library").href = other.href;
    if (updateAddress && location.protocol!=="file:") {
      const url = new URL(location.href);
      url.search = "";
      for (const id of selectors) if (el(id).value) url.searchParams.set(id,el(id).value);
      if (savedOnly) url.searchParams.set("saved","1");
      history.replaceState(null,"",url);
    }
  }
  for (const id of selectors) el(id).addEventListener(id==="query"?"input":"change",()=>filter(true));
  document.querySelector(".filters").addEventListener("submit",event=>event.preventDefault());
  el("saved-only").addEventListener("click",()=>{savedOnly=!savedOnly;filter(true);});
  document.addEventListener("saved-change",()=>filter());
  el("reset").addEventListener("click",()=>{
    for (const id of selectors) el(id).value="";
    savedOnly=false;
    filter(true);
    el("query").focus();
  });
  filter();
})();
