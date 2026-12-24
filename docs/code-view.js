"use strict";
const section = document.getElementById("source-code");
const choice = document.getElementById("code-choice");
const code = document.getElementById("code-text");
const status = document.getElementById("code-status");
const copy = document.getElementById("code-copy");
const file = document.getElementById("code-file");
let pending = null;
const cache = new Map();

async function show() {
  const url = choice.value;
  file.href = choice.selectedOptions[0].dataset.file;
  if (pending) pending.abort();
  pending = new AbortController();
  const { signal } = pending;
  code.textContent = "";
  copy.disabled = true;
  status.textContent = "正在读取固定版本的归档代码…";
  try {
    if (!cache.has(url)) {
      const response = await fetch(url, {signal});
      if (!response.ok) throw new Error("Archive unavailable");
      cache.set(url, await response.text());
    }
    if (signal.aborted) return;
    code.textContent = cache.get(url);
    copy.disabled = false;
    status.textContent = "";
  } catch {
    if (!signal.aborted) status.textContent = "暂时无法加载。可以在 GitHub 打开原文件。";
  }
}
section.addEventListener("toggle", () => {
  if (section.open && !code.textContent) show();
});
choice.addEventListener("change", show);
copy.addEventListener("click", async () => {
  try {
    await navigator.clipboard.writeText(code.textContent);
    status.textContent = "已复制";
  } catch {
    status.textContent = "请选中下方代码后复制。";
  }
});
