"use strict";
const choice = document.getElementById("code-choice");
const output = document.getElementById("code-text");
const status = document.getElementById("code-status");
const copy = document.getElementById("code-copy");
const download = document.getElementById("code-download");
const file = document.getElementById("code-file");
let pending;
let active;
const cache = new Map();
const local = document.getElementById("local-code-files");
const localFiles = local ? JSON.parse(local.textContent) : null;

const wrapCode = document.getElementById("wrap-code");
if (wrapCode) {
  output.classList.add("wrap");
  wrapCode.addEventListener("click", () => {
    wrapCode.setAttribute("aria-pressed", String(output.classList.toggle("wrap")));
  });
}

// Color only text nodes. Never inject archived code as HTML or transform the copied bytes.
function renderSource(text, name) {
  if (!name.endsWith(".py") || !localFiles) {
    output.textContent = text;
    return;
  }
  const fragments = document.createDocumentFragment();
  const tokens = /("""[\s\S]*?"""|'''[\s\S]*?'''|"(?:\\.|[^"\\\n])*"|'(?:\\.|[^'\\\n])*')|(#[^\n]*)|(\b(?:as|and|break|class|continue|def|elif|else|except|False|for|from|if|import|in|is|lambda|None|not|or|pass|raise|return|True|try|while|with|yield)\b)|(\b[A-Za-z_]\w*(?=\())/g;
  let pos = 0;
  for (const hit of text.matchAll(tokens)) {
    fragments.append(text.slice(pos,hit.index));
    const part = document.createElement("span");
    part.className = hit[1] ? "str" : hit[2] ? "comment" : hit[3] ? "kw" : "fn";
    part.textContent = hit[0];
    fragments.appendChild(part);
    pos = hit.index + hit[0].length;
  }
  fragments.append(text.slice(pos));
  output.replaceChildren(fragments);
}

async function showCode() {
  const option = choice.selectedOptions[0];
  const {value: url} = option;
  file.href = option.dataset.file;
  if (pending) pending.abort();
  pending = new AbortController();
  const {signal} = pending;
  active = null;
  output.textContent = "";
  copy.disabled = true;
  download.disabled = true;
  status.textContent = "正在读取归档源文件…";
  output.setAttribute("aria-busy", "true");
  try {
    let bytes = cache.get(url);
    if (!bytes) {
      if (location.protocol === "file:" && localFiles && Object.hasOwn(localFiles, option.dataset.name)) {
        bytes = Uint8Array.from(atob(localFiles[option.dataset.name]), char => char.charCodeAt(0)).buffer;
      } else {
        const response = await fetch(url, {signal});
        if (!response.ok) throw new Error("Source file unavailable");
        bytes = await response.arrayBuffer();
      }
      cache.set(url, bytes);
    }
    if (signal.aborted) return;
    let text = new TextDecoder(option.dataset.encoding || "utf-8").decode(bytes);
    let name = option.dataset.name;
    if (option.dataset.start) {
      text = text.split(/\r?\n/).slice(Number(option.dataset.start)-1, Number(option.dataset.end)).join("\n")+"\n";
      bytes = new TextEncoder().encode(text).buffer;
      name = option.dataset.function + ".py";
    }
    renderSource(text, name);
    output.scrollTo(0, 0);
    active = {bytes, name, text};
    copy.disabled = false;
    download.disabled = false;
    status.textContent = "";
  } catch {
    if (!signal.aborted) status.textContent = "源文件暂时无法加载，可点击旁边的文件链接。";
  } finally {
    if (!signal.aborted) output.removeAttribute("aria-busy");
  }
}

choice.addEventListener("change", showCode);
copy.addEventListener("click", async () => {
  if (!active) return;
  try {
    await navigator.clipboard.writeText(active.text);
    status.textContent = "已复制源代码";
  } catch {
    const selection = window.getSelection();
    const range = document.createRange();
    range.selectNodeContents(output);
    selection.removeAllRanges();
    selection.addRange(range);
    output.focus();
    status.textContent = "已选中代码，可按 Ctrl+C 复制。";
  }
});
download.addEventListener("click", () => {
  if (!active) return;
  const url = URL.createObjectURL(new Blob([active.bytes], {type: "application/octet-stream"}));
  const link = document.createElement("a");
  link.href = url;
  link.download = active.name;
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 10000);
});
showCode();
