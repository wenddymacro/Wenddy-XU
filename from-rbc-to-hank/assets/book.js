// 版面上的交互：明暗、切换语言、目录、搜索、悬停预览。
(function () {
"use strict";
const root = document.documentElement, zh = root.lang.startsWith("zh"), T = (a, b) => (zh ? a : b), $ = (s, x = document) => x.querySelector(s), $$ = (s, x = document) => [...x.querySelectorAll(s)];
const store = { get(k) { try { return localStorage.getItem(k); } catch { return null; } }, set(k, v) { try { localStorage.setItem(k, v); } catch { /* 隐私模式 */ } } };
const loaded = {}, script = (file) => (loaded[file] = loaded[file] || new Promise((ok, bad) => { const s = document.createElement("script"); s.src = "../assets/" + file; s.onload = ok; s.onerror = bad; document.head.append(s); }));

// ---- 明暗 ----
const dark = () => (root.dataset.theme ? root.dataset.theme === "dark" : matchMedia("(prefers-color-scheme: dark)").matches);
const themeButton = $("[data-act=theme]");
const labelTheme = () => { const s = dark() ? T("浅色", "Light") : T("深色", "Dark"); themeButton.setAttribute("aria-label", T(`换成${s}`, `Switch to ${s.toLowerCase()}`)); themeButton.title = s; };
themeButton?.addEventListener("click", () => { root.dataset.theme = dark() ? "light" : "dark"; store.set("book-theme", root.dataset.theme); labelTheme(); });
if (themeButton) labelTheme();

// ---- 略宽的公式缩小到刚好放下；宽得多的留着横向滚动 ----
const fit = () => $$("main .eq").forEach((x) => { x.style.fontSize = ""; const r = x.clientWidth / x.scrollWidth; if (r < 1 && r > 0.8) x.style.fontSize = `${Math.floor(r * 1000 - 4) / 10}%`; });
let width = innerWidth;
fit(); document.fonts?.ready.then(fit); addEventListener("resize", () => { if (innerWidth !== width) { width = innerWidth; fit(); } });

// ---- 切换语言：停在同一处 ----
const marks = $$("main [id]").filter((x) => /^(s\d|s[a-h]-|eq|fig|tab|ex\d|exa|exercises|further|code-|refs)/.test(x.id));
const bar = 64;
const here = () => { let best = null; for (const m of marks) { const r = m.getBoundingClientRect(); if (!r.height && !r.width) continue; if (r.top <= bar + 40) best = m; else break; } return best; };
$$("[data-act=lang]").forEach((a) => a.addEventListener("click", (e) => {
  if (e.metaKey || e.ctrlKey || e.shiftKey) return;
  store.set("book-lang", a.hreflang);
  const mark = document.body.classList.contains("lab") ? null : scrollY > 200 ? here() : null, hash = document.body.classList.contains("lab") ? location.hash : mark ? "#" + mark.id : "";
  if (mark) store.set("book-offset", JSON.stringify([mark.id, Math.round(mark.getBoundingClientRect().top)]));
  e.preventDefault(); location.href = a.getAttribute("href").split("#")[0] + hash;
}));
{ const saved = store.get("book-offset");
  if (saved) { store.set("book-offset", ""); try { const [id, top] = JSON.parse(saved), m = document.getElementById(id); if (m && location.hash === "#" + id) { const go = () => scrollBy({ top: m.getBoundingClientRect().top - top, behavior: "instant" }); requestAnimationFrame(go); addEventListener("load", go, { once: true }); } } catch { /* 忽略 */ } } }

// ---- 目录 ----
$("[data-act=menu]")?.addEventListener("click", () => { const on = document.body.classList.toggle("menu-open"); $("[data-act=menu]").setAttribute("aria-expanded", on); });
document.addEventListener("click", (e) => { if (document.body.classList.contains("menu-open") && (e.target.closest(".side a") || !e.target.closest(".side, .bar"))) document.body.classList.remove("menu-open"); });
const links = $$(".side .sections a"), heads = links.map((a) => document.getElementById(decodeURIComponent(a.hash.slice(1)))).map((h, i) => [h, links[i]]).filter(([h]) => h);
if (heads.length) {
  let wait = false;
  const mark = () => { wait = false; let now = null; for (const [h, a] of heads) { if (h.getBoundingClientRect().top <= bar + 60) now = a; else break; } links.forEach((a) => a.classList.toggle("now", a === now)); };
  addEventListener("scroll", () => { if (!wait) { wait = true; requestAnimationFrame(mark); } }, { passive: true }); mark();
}
{ const side = $(".side"), now = $(".side [aria-current]"); if (side && now) side.scrollTop = now.getBoundingClientRect().top - side.getBoundingClientRect().top + side.scrollTop - side.clientHeight / 2; }

// ---- 悬停预览：公式、图表、章节、文献 ----
const pop = document.createElement("div"); pop.className = "peek"; pop.hidden = true; document.body.append(pop);
let timer, owner;
const inside = (id) => {
  const x = document.getElementById(id);
  if (!x) return "";
  if (/^H[23]$/.test(x.tagName)) { let p = x.nextElementSibling; while (p && p.tagName !== "P") p = p.nextElementSibling; return `<p class="peekhead">${x.innerHTML}</p>${p ? p.outerHTML : ""}`; }
  if (x.tagName === "I") return x.parentElement.outerHTML;
  return x.tagName === "LI" ? `<div class="entry">${x.innerHTML}</div>` : x.outerHTML;
};
async function preview(a) {
  const [file, id] = a.getAttribute("href").split("#");
  let html = "";
  if (!file) html = inside(id);
  else { try { await script(zh ? "peek-zh.js" : "peek-en.js"); html = (window.BOOK_PEEK || {})[`${file.replace(".html", "")}#${id || ""}`] || ""; } catch { return; } }
  if (!html || owner !== a) return;
  pop.innerHTML = html; $$("[id]", pop).forEach((x) => x.removeAttribute("id")); $$(".here", pop).forEach((x) => x.remove());
  pop.hidden = false;
  const r = a.getBoundingClientRect(), w = pop.offsetWidth, h = pop.offsetHeight, up = r.top - h - 10 > bar || r.bottom + h + 10 > innerHeight && r.top > innerHeight / 2;
  pop.style.left = `${Math.max(10, Math.min(innerWidth - w - 10, r.left + r.width / 2 - w / 2))}px`;
  pop.style.top = `${up ? Math.max(8, r.top - h - 8) : r.bottom + 8}px`;
}
const closePeek = () => { clearTimeout(timer); owner = null; pop.hidden = true; };
if (matchMedia("(hover: hover)").matches) {
  document.addEventListener("mouseover", (e) => { const a = e.target.closest("main a.ref, main a.cite"); if (e.target.closest(".peek")) { clearTimeout(timer); return; } if (!a) { if (owner) { clearTimeout(timer); timer = setTimeout(closePeek, 180); } return; } if (a === owner) { clearTimeout(timer); return; } clearTimeout(timer); pop.hidden = true; owner = a; timer = setTimeout(() => preview(a), 160); });
  addEventListener("scroll", closePeek, { passive: true });
}

// ---- 搜索 ----
const box = $("dialog.search");
if (box) {
  const input = $("input", box), list = $("ol", box), info = $(".found", box);
  let rows = null, pick = -1;
  const open = async () => { box.showModal(); input.select(); if (!rows) { info.textContent = T("正在载入…", "Loading…"); try { await script(zh ? "search-zh.js" : "search-en.js"); rows = window.BOOK_SEARCH.map((r) => ({ page: r[0], id: r[1], where: r[2], title: r[3], text: r[4], low: (r[3] + "\n" + r[4]).toLowerCase() })); info.textContent = ""; find(); } catch { info.textContent = T("没有载入搜索数据", "The search data could not be loaded"); } } };
  const esc = (s) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;");
  const find = () => {
    const words = input.value.trim().toLowerCase().split(/\s+/).filter(Boolean); pick = -1;
    if (!rows || !words.length) { list.replaceChildren(); info.textContent = ""; return; }
    const hits = rows.map((r) => { if (!words.every((w) => r.low.includes(w))) return null; const t = r.title.toLowerCase(); let score = 0; for (const w of words) score += (t.includes(w) ? 20 : 0) + Math.min(6, r.low.split(w).length - 1); return { r, score }; }).filter(Boolean).sort((a, b) => b.score - a.score);
    info.textContent = hits.length ? T(`${hits.length} 处`, `${hits.length} section${hits.length > 1 ? "s" : ""}`) : T("没有找到。可以换个词，或只输入一部分。", "Nothing found. Try another word, or only part of it.");
    const light = (s) => { let h = esc(s); for (const w of words) h = h.replace(new RegExp(w.replace(/[.*+?^${}()|[\]\\]/g, "\\$&").replace(/&/g, "&amp;").replace(/</g, "&lt;"), "gi"), (x) => `\x01${x}\x02`); return h.replace(/\x01/g, "<mark>").replace(/\x02/g, "</mark>"); };
    list.innerHTML = hits.slice(0, 40).map(({ r }) => { const at = Math.max(0, r.text.toLowerCase().indexOf(words[0]) - 28), cut = r.text.slice(at, at + (zh ? 90 : 170)); return `<li><a href="${r.page}.html${r.id ? "#" + r.id : ""}"><span>${esc(r.where)}</span><b>${light(r.title)}</b><p>${at ? "…" : ""}${light(cut)}${at + cut.length < r.text.length ? "…" : ""}</p></a></li>`; }).join("");
  };
  input.addEventListener("input", find);
  box.addEventListener("keydown", (e) => { const a = $$("a", list); if (!a.length) return; if (e.key === "ArrowDown" || e.key === "ArrowUp") { e.preventDefault(); pick = (pick + (e.key === "ArrowDown" ? 1 : -1) + a.length) % a.length; a.forEach((x, i) => x.classList.toggle("pick", i === pick)); a[pick].scrollIntoView({ block: "nearest" }); } else if (e.key === "Enter" && e.target === input) { e.preventDefault(); a[Math.max(0, pick)].click(); } });
  box.addEventListener("click", (e) => { if (e.target === box || e.target.closest("a, .close")) box.close(); });
  $$("[data-act=search]").forEach((b) => b.addEventListener("click", open));
  addEventListener("keydown", (e) => { if ((e.key === "/" || ((e.metaKey || e.ctrlKey) && e.key === "k")) && !/^(INPUT|TEXTAREA|SELECT)$/.test(document.activeElement?.tagName)) { e.preventDefault(); if (!box.open) open(); } });
}
})();
