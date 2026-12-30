// 网页代码：语法颜色、复制、下载、修改与运行。求解器在 engine.js（由 dynare.js、matlab.js、hank.js 合成），用到时才载入。
(function () {
"use strict";
const KEYWORDS = new Set(("var varexo parameters predetermined_variables model end steady_state_model steady check shocks stderr periods values initval endval stoch_simul "
  + "perfect_foresight_setup perfect_foresight_solver heterogeneity_dimension heterogeneity heterogeneity_load_steady_state heterogeneity_solve heterogeneity_simulate "
  + "verbatim model_replace function for if else elseif while break return").split(" "));
const safe = (s) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
// 每行一个 <span class="l">，行号由样式表给出，复制时不会带上
function paint(text) {
  return text.replace(/\n+$/, "").split("\n").map((line) => {
    const m = line.match(/^((?:[^'%/]|'[^']*'|\/(?!\/))*?)((?:\/\/|%).*)$/), code = m ? m[1] : line, note = m ? m[2] : "";
    const body = code.split(/('[^']*'|@#\w+|@\{[^}]*\}|\b[A-Za-z_]\w*\b)/).map((p) => /^'.+'$/.test(p) && p.length > 2 ? `<i class="s">${safe(p)}</i>` : p[0] === "@" ? `<i class="m">${safe(p)}</i>` : KEYWORDS.has(p) ? `<i class="k">${p}</i>` : safe(p)).join("");
    return `<span class="l">${body}${note ? `<i class="c">${safe(note)}</i>` : ""}\n</span>`;
  }).join("");
}
if (typeof document === "undefined") { module.exports = { paint }; return; }

const zh = document.documentElement.lang.startsWith("zh"), T = (a, b) => (zh ? a : b), BASE = document.documentElement.dataset.base || "../assets/";
const el = (html) => { const t = document.createElement("template"); t.innerHTML = html.trim(); return t.content.firstElementChild; };
const loaded = {};
const script = (file) => (loaded[file] = loaded[file] || new Promise((ok, bad) => { const s = document.createElement("script"); s.src = BASE + file; s.onload = ok; s.onerror = () => { delete loaded[file]; bad(new Error(T(`没有载入 ${file}`, `Could not load ${file}`))); }; document.head.append(s); }));
const codes = async () => { await script(zh ? "code-zh.js" : "code-en.js"); return window.BOOK_CODE; };
const edits = {};                    // 在本页改过的文件

// ---------------- 运行 ----------------
const engine = {
  async start() {
    await script("engine.js");
    if (this.worker || this.plain) return;
    try {
      const source = `(${window.DynEngine.toString()})(self);
        onmessage = ({ data: d }) => { Dyn.lang = d.lang; try { postMessage({ id: d.id, result: Dyn.run(d.files, d.name, d.defines, (note) => postMessage({ id: d.id, note }), d.override) }); } catch (e) { postMessage({ id: d.id, error: e.message, known: e instanceof Dyn.ModError }); } };`;
      const url = URL.createObjectURL(new Blob([source], { type: "text/javascript" })), w = new Worker(url);
      await new Promise((ok, bad) => { const t = setTimeout(() => bad(new Error("timeout")), 4000); w.onerror = (e) => { clearTimeout(t); bad(e); }; w.onmessage = () => { clearTimeout(t); ok(); }; w.postMessage({ id: 0, lang: "en", files: {}, name: "", defines: {}, override: {} }); });
      this.worker = w;
    } catch { this.plain = {}; window.DynEngine(this.plain); this.plain.Dyn = this.plain.Dyn || window.Dyn; }   // 不能用后台线程时在页面里直接计算
  },
  async run(job, note) {
    await this.start();
    if (this.plain) { note("page"); await new Promise((ok) => setTimeout(ok, 40)); const D = this.plain.Dyn; D.lang = job.lang; return D.run(job.files, job.name, job.defines, () => {}, job.override); }
    const id = (this.count = (this.count || 0) + 1), w = this.worker;
    return new Promise((ok, bad) => {
      this.reject = bad;
      w.onmessage = ({ data: d }) => { if (d.id !== id) return; if (d.note) note(d.note); else if (d.error) bad(Object.assign(new Error(d.error), { known: d.known })); else ok(d.result); };
      w.onerror = (e) => bad(new Error(e.message));
      w.postMessage({ ...job, id });
    });
  },
  stop() { this.worker?.terminate(); this.worker = null; this.reject?.(Object.assign(new Error(T("已停止", "Stopped")), { known: true, stopped: true })); },
};
const NOTES = { steady: T("正在求稳态…", "Solving the steady state…"), linear: T("正在求线性解…", "Solving the linear model…"), path: T("正在求完全预期路径…", "Solving the perfect-foresight path…"), household: T("正在求家庭部门的雅可比矩阵…", "Computing the household Jacobian…"), page: T("正在计算，页面会暂时没有反应…", "Computing; the page will not respond for a moment…") };

// ---------------- 名称 ----------------
const NAMES = {
  y: ["产出", "Output"], c: ["消费", "Consumption"], x: ["投资", "Investment"], n: ["劳动", "Hours"], k: ["资本", "Capital"], w: ["实际工资", "Real wage"], rk: ["资本租金率", "Rental rate"], rr: ["实际利率", "Real rate"], rn: ["名义利率", "Policy rate"], infl: ["通胀", "Inflation"], piw: ["工资通胀", "Wage inflation"],
  q: ["资本价格", "Price of capital"], mc: ["边际成本", "Marginal cost"], u: ["利用率", "Utilisation"], a: ["生产率", "Productivity"], g: ["政府购买", "Government purchases"], z: ["偏好", "Preference"], zeta: ["投资效率", "Investment efficiency"], lam: ["边际效用", "Marginal utility"], dp: ["价格离散度", "Price dispersion"], dw: ["工资离散度", "Wage dispersion"], nd: ["有效劳动", "Effective labour"],
  pstar: ["重定价格", "Reset price"], wstar: ["重定工资", "Reset wage"], b: ["政府债务", "Public debt"], t: ["税收", "Taxes"], tr: ["转移支付", "Transfers"], trh: ["对月光族的转移支付", "Transfers to the hand-to-mouth"], tc: ["增值税率", "Consumption tax"], tl: ["劳动税率", "Labour tax"], tk: ["资本税率", "Capital tax"], rev: ["税收总额", "Tax revenue"], d: ["企业净派息", "Net payouts"],
  nw: ["银行净值", "Bank net worth"], lev: ["银行杠杆", "Bank leverage"], spread: ["信贷利差", "Credit spread"], cb: ["央行放贷", "Central-bank credit"], rkr: ["资本回报", "Return on capital"], rd: ["存款利率", "Deposit rate"], levy: ["审慎费率", "Prudential levy"], em: ["排放", "Emissions"], m: ["大气碳存量", "Atmospheric carbon"], dam: ["气候损害", "Climate damages"], ab: ["减排比例", "Abatement share"], abc: ["减排成本", "Abatement cost"], pc: ["碳价", "Carbon price"], crev: ["碳收入", "Carbon revenue"],
  gdp: ["GDP", "GDP"], rer: ["实际汇率", "Real exchange rate"], tb: ["贸易差额", "Trade balance"], im: ["进口", "Imports"], pm: ["进口价格", "Import price"], ph: ["本国商品价格", "Price of home goods"], tar: ["关税", "Tariff"], dom: ["本国商品需求", "Demand for home goods"], bf: ["对外资产", "Foreign assets"], s: ["汇率", "Exchange rate"],
  cs: ["储蓄者消费", "Savers' consumption"], ch: ["月光族消费", "Hand-to-mouth consumption"], inc: ["非资产收入", "Non-asset income"], ra: ["资产回报", "Return on assets"], rb: ["流动资产回报", "Return on liquid assets"], v: ["股权价值", "Equity value"], atot: ["家庭资产", "Household assets"], liq: ["流动资产", "Liquid assets"], cost: ["调整成本", "Adjustment cost"], yf: ["灵活价格产出", "Flexible-price output"], gap: ["产出缺口", "Output gap"], mi: ["中间投入", "Intermediate inputs"], yg: ["总产出", "Gross output"], rm: ["实际货币", "Real balances"], hr: ["收入风险", "Income risk"],
  pi: ["通胀", "Inflation"], r: ["利率", "Interest rate"], debt: ["政府债务", "Public debt"], ky: ["资本产出比", "Capital–output ratio"],
};
const SHOCKS = { ea: ["生产率", "Productivity"], eg: ["政府购买", "Government purchases"], ei: ["投资效率", "Investment efficiency"], ez: ["偏好", "Preference"], er: ["货币政策", "Monetary policy"], etc: ["增值税", "Consumption tax"], etl: ["劳动税", "Labour tax"], etk: ["资本税", "Capital tax"], et: ["关税", "Tariff"], exi: ["资本质量", "Capital quality"], enw: ["银行净值", "Bank net worth"], ekc: ["碳价", "Carbon price"], epc: ["碳价", "Carbon price"], etr: ["转移支付", "Transfers"], etrh: ["对月光族的转移支付", "Transfers to the hand-to-mouth"], ev: ["收入风险", "Income risk"] };
const PLACES = { H: ["本国", "home"], F: ["外国", "foreign"], US: ["美国", "US"], EA: ["欧元区", "euro area"], CN: ["中国", "China"], RW: ["其余地区", "rest of world"], ROW: ["其余地区", "rest of world"] };
function nameOf(v, table = NAMES) {
  const m = v.match(/^(\w+?)_(H|F|US|EA|CN|RW|ROW)$/), base = table[m ? m[1] : v];
  if (!base) return "";
  return m ? T(`${PLACES[m[2]][0]}${base[0]}`, `${base[1]}, ${PLACES[m[2]][1]}`) : T(...base);
}

// ---------------- 小图 ----------------
const tidy = (v) => (v === 0 ? "0" : Math.abs(v) >= 1e5 || Math.abs(v) < 1e-4 ? v.toExponential(2) : String(+v.toPrecision(4)));
function ticks(lo, hi, n = 3) {
  const raw = (hi - lo) / n, p = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 2.5, 5, 10].map((m) => m * p).find((s) => s >= raw * 0.999), out = [];
  for (let k = Math.ceil(lo / step - 1e-9); k * step <= hi + step * 1e-9; k++) out.push(Math.abs(k * step) < step * 1e-9 ? 0 : k * step);
  return out;
}
function chart({ title, code, unit, series, start = 0 }) {      // series：[{ y, kind }]，kind 为 now 或 base
  const W = 260, H = 138, L = 40, R = 6, t = 8, B = 20, all = series.flatMap((s) => s.y).filter(Number.isFinite);
  let lo = Math.min(0, ...all), hi = Math.max(0, ...all);
  if (series.zero === false) { lo = Math.min(...all); hi = Math.max(...all); }
  if (hi - lo < 1e-12) { const m = Math.max(Math.abs(hi), 1e-3) * 0.01; lo -= m; hi += m; } else { const m = (hi - lo) * 0.06; lo -= m; hi += m; }
  const n = Math.max(...series.map((s) => s.y.length)), X = (i) => L + ((W - L - R) * i) / Math.max(1, n - 1), Y = (v) => t + ((H - t - B) * (hi - v)) / (hi - lo), marks = all.every((v) => Math.abs(v) < 1e-12) ? [0] : ticks(lo, hi), every = Math.max(2, Math.round(n / 7));
  const path = (y) => { let d = "", pen = false; y.forEach((v, i) => { if (!Number.isFinite(v)) { pen = false; return; } d += `${pen ? "L" : "M"}${X(i).toFixed(1)} ${Y(v).toFixed(1)}`; pen = true; }); return d; };
  const far = Math.max(...marks.map(Math.abs)), digits = far >= 1000 || far < 0.001 ? null : Math.max(0, Math.min(5, 1 - Math.floor(Math.log10((marks[1] ?? far) - (marks[0] ?? 0) || far || 1))));
  const label = (v) => (v === 0 ? "0" : digits === null ? v.toExponential(0).replace("e", "e") : String(+v.toFixed(digits)));
  const fig = el(`<figure class="mini"><figcaption>${title ? `<b>${title}</b> ` : ""}<code>${code}</code>${unit ? `<span>${unit}</span>` : ""}</figcaption>
    <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${title || code}">
      ${marks.map((v) => `<line class="${v === 0 ? "zero" : "grid"}" x1="${L}" x2="${W - R}" y1="${Y(v).toFixed(1)}" y2="${Y(v).toFixed(1)}"/><text class="y" x="${L - 5}" y="${(Y(v) + 3.5).toFixed(1)}">${label(v)}</text>`).join("")}
      ${ticks(0, n - 1, 4).filter((v) => Number.isInteger(v)).map((v) => `<text class="x" x="${X(v).toFixed(1)}" y="${H - 5}">${v + start}</text>`).join("")}
      ${[...series].reverse().map((s) => `<path class="${s.kind}" d="${path(s.y)}"/>`).join("")}
      ${series.filter((s) => s.kind === "base").map((s) => s.y.map((v, i) => (i % every === 1 && i < n - 1 && Number.isFinite(v) ? `<circle class="mark" cx="${X(i).toFixed(1)}" cy="${Y(v).toFixed(1)}" r="2.6"/>` : "")).join("")).join("")}
      <g class="cross" hidden><line y1="${t}" y2="${H - B}"/>${series.map((s) => `<circle class="${s.kind}" r="3"/>`).join("")}</g>
    </svg></figure>`);
  const svg = fig.querySelector("svg"), cross = fig.querySelector(".cross"), dots = [...cross.querySelectorAll("circle")];
  const move = (e) => {
    const r = svg.getBoundingClientRect(), i = Math.max(0, Math.min(n - 1, Math.round((((e.clientX - r.left) / r.width) * W - L) / ((W - L - R) / Math.max(1, n - 1)))));
    cross.removeAttribute("hidden"); cross.firstElementChild.setAttribute("x1", X(i)); cross.firstElementChild.setAttribute("x2", X(i));
    series.forEach((s, k) => { const v = s.y[i], on = Number.isFinite(v); dots[k].style.display = on ? "" : "none"; if (on) { dots[k].setAttribute("cx", X(i)); dots[k].setAttribute("cy", Y(v)); } });
    tip.show(e, `<b>${T(`第 ${i + start} 期`, `Period ${i + start}`)}</b>${series.map((s) => `<span class="${s.kind}">${Number.isFinite(s.y[i]) ? tidy(s.y[i]) : "—"}${series.length > 1 ? ` <em>${s.kind === "now" ? T("本次", "this run") : T("随书设定", "as in the book")}</em>` : ""}</span>`).join("")}`);
  };
  svg.addEventListener("pointermove", move); svg.addEventListener("pointerdown", move);
  svg.addEventListener("pointerleave", () => { cross.setAttribute("hidden", ""); tip.hide(); });
  return fig;
}
const tip = {
  show(e, html) { this.box = this.box || document.body.appendChild(el('<div class="charttip" role="status"></div>')); this.box.innerHTML = html; this.box.hidden = false; const w = this.box.offsetWidth; this.box.style.left = `${Math.max(6, Math.min(innerWidth - w - 6, e.clientX + 14))}px`; this.box.style.top = `${Math.max(6, e.clientY - this.box.offsetHeight - 10)}px`; },
  hide() { if (this.box) this.box.hidden = true; },
};

// ---------------- 复制与下载 ----------------
async function copy(text, button) {
  let ok = false;
  try { await navigator.clipboard.writeText(text); ok = true; } catch { const t = el("<textarea></textarea>"); t.value = text; t.style.cssText = "position:fixed;opacity:0"; document.body.append(t); t.select(); try { ok = document.execCommand("copy"); } catch { ok = false; } t.remove(); }
  const old = button.dataset.label || button.textContent; button.dataset.label = old; button.textContent = ok ? T("已复制", "Copied") : T("复制失败", "Copy failed"); setTimeout(() => { button.textContent = old; }, 1600);
}
function save(name, text, type = "text/plain") { const a = el(`<a download="${name}"></a>`); a.href = URL.createObjectURL(new Blob([type === "text/csv" ? "\ufeff" + text : text], { type: `${type};charset=utf-8` })); document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); }

// ---------------- 代码面板 ----------------
function mount(box) {
  if (box.dataset.ready) return;
  box.dataset.ready = "1";
  const file = box.dataset.file, stem = file.replace(/\.\w+$/, ""), inLab = document.body.classList.contains("lab"), variants = JSON.parse(box.dataset.variants || "[]"), config = box.dataset.config;
  const pre = box.querySelector("pre"), code = pre.querySelector("code"), original = box.original ?? code.textContent.replace(/\n+$/, "") + "\n";
  const state = { override: {}, base: {}, last: null, shock: null, view: "", raw: false, all: false };
  const head = box.querySelector("header");
  head.append(el(`<div class="tools">
    ${variants.length ? `<button type="button" class="run" data-do="run">${T("运行", "Run")}</button><button type="button" data-do="edit" aria-pressed="false">${T("修改代码", "Edit")}</button>` : ""}
    <button type="button" data-do="copy">${T("复制", "Copy")}</button><button type="button" data-do="save">${T("下载", "Download")}</button></div>`));
  if (variants.length) {
    pre.after(el(`<div class="settings">
      ${variants.length > 1 ? `<label>${T("方案", "Variant")} <select>${variants.map((v, i) => `<option value="${i}">${safe(v.title)}${v.options ? `　${v.options}` : ""}</option>`).join("")}</select></label>` : ""}
      <button type="button" data-do="params" aria-expanded="false">${T("改参数", "Change parameters")}</button>
      <button type="button" data-do="reset" hidden>${T("恢复原样", "Restore the original")}</button>
      ${config ? `<button type="button" data-do="config">${T("MacroForge 配置", "MacroForge configuration")}</button>` : ""}
      <span class="note"></span></div>`));
    box.append(el('<div class="params" hidden></div>'), el('<p class="status" role="status" hidden></p>'), el('<div class="result" hidden></div>'));
    box.querySelector(".settings").after(box.querySelector(".params"));
  }
  const $ = (s) => box.querySelector(s), variant = () => variants[+($(".settings select")?.value || 0)], text = () => edits[file] ?? original;
  if (pre.scrollHeight > pre.clientHeight + 40) { const more = el(`<button type="button" class="more">${T("展开全部代码", "Show all the code")}</button>`); more.onclick = () => { const on = box.classList.toggle("open"); more.textContent = on ? T("收起代码", "Collapse the code") : T("展开全部代码", "Show all the code"); if (!on) head.scrollIntoView({ block: "nearest" }); }; pre.after(more); }

  const changed = () => {
    const files = Object.keys(edits), own = Object.keys(state.override).length;
    const reset = $('[data-do="reset"]'); if (reset) reset.hidden = !(files.length || own);
    const note = $(".settings .note"); if (note) note.textContent = [files.length ? T(`已改动 ${files.join("、")}`, `Edited: ${files.join(", ")}`) : "", own ? T(`改了 ${own} 个参数`, `${own} parameter${own > 1 ? "s" : ""} changed`) : ""].filter(Boolean).join(T("，", "; "));
    return files.length > 0 || own > 0;
  };
  const edit = () => {
    const open = box.querySelector("textarea"), button = $('[data-do="edit"]');
    if (open) { open.closest(".editor").replaceWith(pre); code.innerHTML = paint(text()); button.setAttribute("aria-pressed", "false"); button.textContent = T("修改代码", "Edit"); return; }
    const wrap = el('<div class="editor"><textarea spellcheck="false" autocapitalize="off" autocomplete="off" wrap="off"></textarea></div>'), area = wrap.firstElementChild, top = pre.scrollTop;
    area.setAttribute("aria-label", T(`编辑 ${file}`, `Edit ${file}`)); area.value = text();
    pre.replaceWith(wrap); wrap.prepend(pre); area.scrollTop = top; area.focus({ preventScroll: true }); area.setSelectionRange(0, 0);
    const sync = () => { pre.scrollTop = area.scrollTop; pre.scrollLeft = area.scrollLeft; };
    area.addEventListener("scroll", sync);
    area.addEventListener("input", () => { if (area.value.trimEnd() === original.trimEnd()) delete edits[file]; else edits[file] = area.value; code.innerHTML = paint(area.value + (area.value.endsWith("\n") ? " " : "")); sync(); changed(); });
    area.addEventListener("keydown", (e) => { if (e.key === "Tab" && !e.shiftKey) { e.preventDefault(); area.setRangeText("  ", area.selectionStart, area.selectionEnd, "end"); area.dispatchEvent(new Event("input")); } if (e.key === "Enter" && (e.metaKey || e.ctrlKey)) { e.preventDefault(); run(); } if (e.key === "Escape") area.blur(); });
    code.innerHTML = paint(text()); sync();
    button.setAttribute("aria-pressed", "true"); button.textContent = T("完成修改", "Done editing");
  };
  const status = (message, kind = "") => { const s = $(".status"); s.hidden = !message; s.className = `status ${kind}`; s.textContent = message || ""; };
  const job = async (pristine) => { const data = await codes(); return { files: pristine ? data.files : { ...data.files, ...edits }, name: file, defines: Object.fromEntries((variant().options || "").split(/\s+/).filter(Boolean).map((o) => { const m = o.match(/^-D(\w+)(?:=(.*))?$/); return [m[1], m[2] === undefined ? 1 : Number(m[2])]; })), override: pristine ? {} : { ...state.override }, lang: zh ? "zh" : "en" }; };
  let busy = false;
  const run = async () => {
    const button = $('[data-do="run"]');
    if (busy) { engine.stop(); return; }
    busy = true; button.textContent = T("停止", "Stop"); button.classList.add("busy"); box.setAttribute("aria-busy", "true");
    const t0 = performance.now(), slow = /^ch1[12]/.test(stem);
    status(slow ? T("第一次运行要先求家庭部门，约需几秒到半分钟…", "The first run solves the household block and takes from a few seconds to half a minute…") : T("正在计算…", "Computing…"), "wait");
    const note = (n) => { if (NOTES[n]) status(NOTES[n], "wait"); };
    try {
      const key = variant().name, dirty = changed(), result = await engine.run(await job(false), note);
      if (!dirty) state.base[key] = result;
      else if (!state.base[key]) { note("linear"); state.base[key] = await engine.run(await job(true), () => {}); }
      const first = !state.last;
      state.last = { key, result, dirty };
      const s = (performance.now() - t0) / 1000;
      status(`${T(`计算完成，用时 ${s < 10 ? s.toFixed(2) : s.toFixed(0)} 秒。`, `Done in ${s < 10 ? s.toFixed(2) : s.toFixed(0)} s.`)}${dirty ? T("灰色虚线为随书设定。", " The grey dashed line is the book's setting.") : variant().gap ? T(`这个方案的结果已与 Dynare 7.1 核对，最大相对差 ${variant().gap}。`, ` Results for this variant have been checked against Dynare 7.1; the largest relative difference is ${variant().gap}.`) : ""}`, "ok");
      show();
      if (first || $(".status").getBoundingClientRect().top > innerHeight * 0.7) $(".settings").scrollIntoView({ block: "start", behavior: matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth" });
    } catch (e) { status(e.message, e.stopped ? "" : "bad"); }
    busy = false; button.textContent = T("运行", "Run"); button.classList.remove("busy"); box.removeAttribute("aria-busy");
  };
  const params = async () => {
    const area = $(".params"), button = $('[data-do="params"]');
    if (!area.hidden) { area.hidden = true; button.setAttribute("aria-expanded", "false"); return; }
    button.disabled = true;
    const key = variant().name;
    if (!state.base[key]) { await run(); }
    button.disabled = false;
    const free = state.base[key]?.free;
    if (!free) return;
    area.innerHTML = `<p>${T("改动后按“运行”，新旧结果画在同一张图里。由稳态反推的参数不在此列。", "Change a value and press Run; old and new results are drawn together. Parameters that the steady state determines are not listed.")}</p><div class="fields">${Object.entries(free).map(([k, v]) => `<label><code>${k}</code><input type="number" step="any" value="${+v.toPrecision(12)}" data-name="${k}"></label>`).join("")}</div>`;
    area.querySelectorAll("input").forEach((i) => { if (i.dataset.name in state.override) i.value = state.override[i.dataset.name]; const mark = () => i.classList.toggle("changed", i.dataset.name in state.override); mark(); i.addEventListener("input", () => { const v = i.valueAsNumber; if (Number.isFinite(v) && v !== +free[i.dataset.name].toPrecision(12)) state.override[i.dataset.name] = v; else delete state.override[i.dataset.name]; mark(); changed(); }); i.addEventListener("keydown", (e) => { if (e.key === "Enter") run(); }); });
    area.hidden = false; button.setAttribute("aria-expanded", "true");
  };

  // ---- 结果 ----
  const show = () => {
    const { result: r, dirty, key } = state.last, old = dirty ? state.base[key] : null, area = $(".result"), arrays = Object.entries(r.keep || {}).filter(([, v]) => Array.isArray(v) && v.length > 1), numbers = Object.entries(r.keep || {}).filter(([, v]) => typeof v === "number");
    const views = [];
    if (arrays.length || numbers.length) views.push(["keep", T("案例结果", "Case results")]);
    if (Object.keys(r.irfs).length) views.push(["chart", T("脉冲响应", "Impulse responses")]);
    if (r.path) views.push(["path", T("全部变量的路径", "Paths of all variables")]);
    if (r.households) views.push(["people", T("家庭分布", "Households")]);
    views.push(["steady", T("稳态", "Steady state")]);
    if (r.moments) views.push(["moments", T("二阶矩", "Moments")]);
    views.push(["params", T("参数", "Parameters")]);
    if (r.log?.length) views.push(["log", T("输出信息", "Printed output")]);
    if (!views.some(([v]) => v === state.view)) state.view = views[0][0];
    area.innerHTML = `<div class="views" role="tablist">${views.map(([v, name]) => `<button type="button" role="tab" data-view="${v}" aria-selected="${v === state.view}">${name}</button>`).join("")}</div><div class="body"></div>`;
    area.hidden = false;
    area.querySelectorAll("[data-view]").forEach((b) => { b.onclick = () => { state.view = b.dataset.view; show(); }; });
    const body = area.querySelector(".body"), grid = el('<div class="grid"></div>');
    const bar = (...items) => { const b = el('<div class="bar2"></div>'); items.filter(Boolean).forEach((x) => b.append(x)); body.append(b); return b; };
    const button = (label, act, on) => { const b = el(`<button type="button"${on === undefined ? "" : ` aria-pressed="${on}"`}>${label}</button>`); b.onclick = () => act(b); return b; };
    const csv = (name, table) => [button(T("复制数据", "Copy data"), (b) => copy(table().map((x) => x.join("\t")).join("\n"), b)), button(T("下载 CSV", "Download CSV"), () => save(`${key}_${name}.csv`, table().map((x) => x.join(",")).join("\n"), "text/csv"))];
    const many = (list, draw) => { const n = state.all ? list.length : 12; list.slice(0, n).forEach((v) => grid.append(draw(v))); body.append(grid); if (list.length > 12) body.append(button(state.all ? T("只看前 12 个", "Show the first 12") : T(`显示全部 ${list.length} 个变量`, `Show all ${list.length} variables`), () => { state.all = !state.all; show(); })); };
    const tableOf = (rows, head) => body.append(el(`<div class="scroll"><table><thead><tr>${head.map((h, i) => `<th${i ? ' class="r"' : ""}>${h}</th>`).join("")}</tr></thead><tbody>${rows.map((x) => `<tr>${x.map((c, i) => `<td${i ? ' class="r"' : ""}>${c}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`));
    const cell = (v) => `<code>${v}</code> ${nameOf(v)}`, pct = (v) => (!state.raw && Math.abs(r.steady[v]) > 1e-9 ? 100 / r.steady[v] : state.raw ? 1 : 100), unit = (v) => (state.raw ? "" : Math.abs(r.steady[v]) > 1e-9 ? "%" : "×100");
    if (state.view === "chart") {
      if (!r.shocks.includes(state.shock)) state.shock = r.shocks[0];
      const e = state.shock, scale = (res, v) => (res.irfs[`${v}_${e}`] || []).map((x) => (Math.abs(x) < 1e-14 ? 0 : x) * (state.raw || !(Math.abs(res.steady[v]) > 1e-9) ? (state.raw ? 1 : 100) : 100 / res.steady[v]));
      const pick = el(`<label>${T("冲击", "Shock")} <select>${r.shocks.map((s) => `<option value="${s}"${s === e ? " selected" : ""}>${s}${nameOf(s, SHOCKS) ? T(`　${nameOf(s, SHOCKS)}`, `  ${nameOf(s, SHOCKS)}`) : ""}</option>`).join("")}</select></label>`);
      pick.lastElementChild.onchange = (ev) => { state.shock = ev.target.value; show(); };
      bar(pick, button(T("相对稳态的百分比", "Per cent of steady state"), () => { state.raw = !state.raw; show(); }, !state.raw), ...csv(e, () => [[T("期", "period"), ...r.listed], ...Array.from({ length: r.horizon }, (_, t) => [t, ...r.listed.map((v) => scale(r, v)[t])])]));
      many(r.listed, (v) => chart({ title: nameOf(v), code: v, unit: unit(v), series: [{ y: scale(r, v), kind: "now" }, ...(old?.irfs[`${v}_${e}`] ? [{ y: scale(old, v), kind: "base" }] : [])] }));
    } else if (state.view === "keep") {
      if (arrays.length) bar(...csv("case", () => [[T("期", "period"), ...arrays.map(([k]) => k)], ...Array.from({ length: Math.max(...arrays.map(([, v]) => v.length)) }, (_, t) => [t, ...arrays.map(([, v]) => v[t] ?? "")])]));
      many(arrays, ([k, y]) => chart({ title: nameOf(k), code: k, unit: "", series: [{ y, kind: "now" }, ...(Array.isArray(old?.keep?.[k]) ? [{ y: old.keep[k], kind: "base" }] : [])] }));
      if (numbers.length) tableOf(numbers.map(([k, v]) => [`<code>${k}</code>`, tidy(v), ...(old ? [tidy(old.keep?.[k] ?? NaN)] : [])]), [T("数值", "Value of"), old ? T("本次", "this run") : "", ...(old ? [T("随书设定", "as in the book")] : [])]);
    } else if (state.view === "path") {
      const line = (res, v) => { const y = res.path[v], first = y[0]; return y.slice(1, Math.min(res.periods, 60) + 1).map((x) => (state.raw || !(Math.abs(first) > 1e-9) ? x : 100 * (x / first - 1))); };
      bar(button(T("相对初始稳态的百分比", "Per cent of the initial steady state"), () => { state.raw = !state.raw; show(); }, !state.raw), ...csv("path", () => [[T("期", "period"), ...r.names], ...line(r, r.names[0]).map((_, t) => [t + 1, ...r.names.map((v) => line(r, v)[t])])]));
      many(r.names.filter((v) => !v.startsWith("AUX")), (v) => { const s = [{ y: line(r, v), kind: "now" }, ...(old ? [{ y: line(old, v), kind: "base" }] : [])]; if (state.raw) s.zero = false; return chart({ title: nameOf(v), code: v, unit: state.raw || !(Math.abs(r.path[v][0]) > 1e-9) ? "" : "%", series: s, start: 1 }); });
    } else if (state.view === "people") {
      const h = r.households, cum = []; h.mass.reduce((a, x, i) => (cum[i] = a + x), 0);
      const at = [0, 0.25, 0.5, 1, 2, 4, 8, 12, 20, 40, 80].filter((x) => x <= h.grid[h.grid.length - 1]);
      const rows = at.map((x, k) => { const lo = k ? at[k - 1] : -1; let m = 0, s = 0; h.grid.forEach((g, i) => { if (g <= x + 1e-9 && g > lo + 1e-9) { m += h.mass[i]; s += h.mass[i] * (h.mpc[i] ?? 0); } }); return [k ? `${lo} – ${x}` : "0", `${(100 * m).toFixed(1)}%`, m > 1e-9 ? (s / m).toFixed(3) : "—"]; });
      body.append(el(`<p class="hint">${T("按期末净资产（两资产模型为非流动资产）分组，单位是季度产出的倍数。", "Households grouped by assets (illiquid assets in the two-asset model), in multiples of quarterly output.")}</p>`));
      tableOf(rows, [T("资产 ÷ 季度产出", "Assets ÷ quarterly output"), T("家庭比重", "Share of households"), T("平均边际消费倾向", "Average MPC")]);
    } else if (state.view === "steady") {
      bar(...csv("steady", () => [[T("变量", "variable"), T("稳态", "steady state")], ...r.names.map((v) => [v, r.steady[v]])]));
      tableOf(r.names.map((v) => [cell(v), tidy(r.steady[v]), ...(old ? [tidy(old.steady[v])] : [])]), [T("变量", "Variable"), old ? T("本次", "this run") : T("稳态值", "value"), ...(old ? [T("随书设定", "as in the book")] : [])]);
    } else if (state.view === "moments") {
      const m = r.moments, n = m.names.length, iy = m.names.findIndex((v) => /^y(_|$)/.test(v)), hp = m.hp;
      bar(...csv("moments", () => [[T("变量", "variable"), "sd", "autocorr"], ...m.names.map((v, i) => [v, m.sd[i], m.lag[i * n + i]])]));
      body.append(el(`<p class="hint">${hp ? T(`理论矩，已作 HP 滤波（λ=${hp}）。`, `Theoretical moments, HP-filtered (λ=${hp}).`) : T("理论矩，未滤波。标准差是水平值的标准差。", "Theoretical moments, unfiltered. Standard deviations are of levels.")}</p>`));
      tableOf(m.names.map((v, i) => [cell(v), tidy(m.sd[i]), Math.abs(r.steady[v]) > 1e-9 ? ((100 * m.sd[i]) / Math.abs(r.steady[v])).toFixed(2) : "—", iy >= 0 && m.sd[i] > 1e-12 && m.sd[iy] > 1e-12 ? (m.cov[i * n + iy] / m.sd[i] / m.sd[iy]).toFixed(2) : "—", m.sd[i] > 1e-12 ? m.lag[i * n + i].toFixed(2) : "—"]), [T("变量", "Variable"), T("标准差", "Std. dev."), T("占稳态 %", "% of steady state"), T("与产出相关", "Corr. with output"), T("一阶自相关", "Autocorrelation")]);
    } else if (state.view === "params") {
      tableOf(r.pnames.map((v) => [`<code>${v}</code>`, tidy(r.params[v]), ...(old ? [tidy(old.params[v])] : [])]), [T("参数", "Parameter"), old ? T("本次", "this run") : T("数值", "value"), ...(old ? [T("随书设定", "as in the book")] : [])]);
    } else if (state.view === "log") body.append(el(`<pre class="log">${safe(r.log.join("\n"))}</pre>`));
  };

  box.addEventListener("click", async (e) => {
    const b = e.target.closest("[data-do]"); if (!b) return;
    const act = b.dataset.do;
    if (act === "copy") copy(text(), b); else if (act === "save") save(file, text());
    else if (act === "edit") edit(); else if (act === "run") run(); else if (act === "params") params();
    else if (act === "reset") { for (const k of Object.keys(edits)) delete edits[k]; state.override = {}; const open = box.querySelector("textarea"); if (open) open.value = original; code.innerHTML = paint(original); $(".params").hidden = true; changed(); if (state.last) run(); }
    else if (act === "config") { try { const data = await codes(); const name = variant().config || config; save(`${name}.json`, data.configs[name], "application/json"); } catch (x) { status(x.message, "bad"); } }
  });
  $(".settings select")?.addEventListener("change", () => { $(".params").hidden = true; $('[data-do="params"]').setAttribute("aria-expanded", "false"); state.override = {}; changed(); if (state.last) run(); });
  changed();
}

// ---------------- 代码实验室 ----------------
async function laboratory() {
  const area = document.getElementById("bench");
  let data;
  try { data = await codes(); } catch (e) { area.textContent = e.message; return; }
  const open = () => {
    const stem = decodeURIComponent(location.hash.slice(1)) || "ch03_nk", file = Object.keys(data.files).find((f) => f.replace(/\.\w+$/, "") === stem) || "ch03_nk.mod", v = data.variants.filter((x) => `${x.file}.mod` === file);
    const uses = [...data.files[file].matchAll(/@#include\s+"([^"]+)"/g)].map((m) => m[1]), info = data.about[file] || {};
    const box = el(`<section class="code open part${info.part ?? 0}" data-file="${file}"><header><b class="name">${file}</b></header><pre tabindex="0"><code></code></pre></section>`);
    box.original = data.files[file]; box.dataset.variants = JSON.stringify(v); if (v[0]?.config) box.dataset.config = v[0].config;
    box.querySelector("code").innerHTML = paint(edits[file] ?? data.files[file]);
    const link = (f) => `<a href="#${f.replace(/\.\w+$/, "")}"><code>${f}</code></a>`;
    area.replaceChildren(el(`<div class="lead"><h2>${safe(info.title || file)}</h2><p>${[info.page ? `<a href="${info.page}.html${info.anchor || ""}">${safe(info.where)}</a>` : "", uses.length ? `${T("引用", "Includes")} ${uses.map(link).join(T("、", ", "))}` : "", v.length ? "" : T("本文件由其他文件调用，不单独运行", "Called by other files; it does not run on its own")].filter(Boolean).join(" · ")}</p></div>`), box);
    mount(box);
    document.querySelectorAll(".side a[data-file]").forEach((a) => { const on = a.dataset.file === file; a.toggleAttribute("aria-current", on); if (on) a.scrollIntoView({ block: "nearest" }); });
    document.body.classList.remove("menu-open");
  };
  addEventListener("hashchange", open); open();
}
const start = () => { document.querySelectorAll("section.code").forEach(mount); if (document.getElementById("bench")) laboratory();
  document.querySelectorAll(".snippet").forEach((s) => { const b = el(`<button type="button">${T("复制", "Copy")}</button>`); b.onclick = () => copy(s.querySelector("code").textContent, b); s.append(b); }); };
if (document.readyState === "loading") addEventListener("DOMContentLoaded", start); else start();
})();
