"use strict";
(() => {
  const buttons = [...document.querySelectorAll("button[data-save]")];
  if (!buttons.length) return;
  const key = "haao.plot.saved.v1";
  const read = () => {
    try {
      const keys = JSON.parse(localStorage.getItem(key) || "[]");
      return new Set(Array.isArray(keys) ? keys : []);
    } catch { return new Set(); }
  };
  let saved = read();
  function reflect() {
    buttons.forEach(button => {
      const chosen = saved.has(button.dataset.save);
      button.setAttribute("aria-pressed", String(chosen));
      button.textContent = chosen ? "★ 已收藏" : "☆ 收藏";
    });
    document.dispatchEvent(new Event("saved-change"));
  }
  for (const button of buttons) button.addEventListener("click", () => {
    const name = button.dataset.save;
    if (location.protocol !== "file:") saved = read();
    if (!saved.delete(name)) saved.add(name);
    try { localStorage.setItem(key,JSON.stringify([...saved])); }
    catch { button.title = "浏览器限制存储，收藏仅在当前页有效"; }
    reflect();
  });
  window.addEventListener("pageshow", () => { saved = read(); reflect(); });
  window.addEventListener("storage", e => {
    if (!e.key || e.key === key) { saved = read(); reflect(); }
  });
  reflect();
})();
