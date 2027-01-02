// Menu, colours, language and search of the documentation pages.
const $ = (id) => document.getElementById(id), root = document.documentElement;
const save = (k, v) => { try { localStorage.setItem(k, v); } catch {} };
save("infsum-lang", root.lang.startsWith("zh") ? "zh" : "en");

$("menu").onclick = () => $("menu").setAttribute("aria-expanded", $("side").classList.toggle("open"));
$("side").onclick = (e) => { if (e.target.closest("a")) { $("side").classList.remove("open"); $("menu").setAttribute("aria-expanded", false); } };
$("side").querySelector("[aria-current]")?.scrollIntoView({ block: "nearest" });
$("theme").onclick = () => {
  const dark = root.dataset.theme ? root.dataset.theme === "dark" : matchMedia("(prefers-color-scheme: dark)").matches;
  root.dataset.theme = dark ? "light" : "dark";
  save("infsum-theme", root.dataset.theme);
};
$("other").onclick = (e) => { e.currentTarget.href = e.currentTarget.href.split("#")[0] + location.hash; };      // both editions use the same anchors

const q = $("q"), hits = $("hits");
let at = -1;
function look() {
  const s = q.value.trim().toLowerCase();
  at = -1;
  hits.hidden = !s;
  if (!s) return;
  const rank = ([code, name]) => { const c = code.toLowerCase(), n = name.toLowerCase(); return c === s ? 0 : c.startsWith(s) ? 1 : n.startsWith(s) ? 2 : n.includes(s) ? 3 : c.includes(s) ? 4 : 9; };
  const got = window.FIND.map((x) => [rank(x), x]).filter((x) => x[0] < 9).sort((a, b) => a[0] - b[0]).slice(0, 30);
  hits.replaceChildren(...(got.length ? got : [[0, null]]).map(([, x]) => {
    const li = document.createElement("li"), a = document.createElement(x ? "a" : "span");
    if (x) { a.href = x[2]; const c = document.createElement("code"); c.textContent = x[0]; a.append(c, "  " + x[1]); } else a.textContent = q.dataset.none;
    li.append(a);
    return li;
  }));
}
q.oninput = look;
q.onfocus = look;
q.onkeydown = (e) => {
  const all = [...hits.querySelectorAll("a")];
  if (e.key === "Escape") { q.value = ""; look(); }
  if (e.key === "ArrowDown" || e.key === "ArrowUp") { e.preventDefault(); all[at]?.classList.remove("on"); at = Math.max(0, Math.min(all.length - 1, at + (e.key === "ArrowDown" ? 1 : -1))); all[at]?.classList.add("on"); all[at]?.scrollIntoView({ block: "nearest" }); }
};
q.form.onsubmit = (e) => { e.preventDefault(); const a = hits.querySelectorAll("a")[Math.max(0, at)]; if (a) { location.href = a.href; hits.hidden = true; } };
document.addEventListener("click", (e) => { if (!q.form.contains(e.target) || e.target.closest("#hits a")) hits.hidden = true; });
