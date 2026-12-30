// 网页求解器
window.DynEngine = function (self) {
// 在网页中运行书里的 .mod 文件。只实现书中用到的 Dynare 语句，解法与 Dynare 相同：
// 一阶近似（循环约化）、理论矩、完全预期路径（牛顿法）。verbatim 中的 MATLAB 语句由文件后半的小解释器执行。
// 异质性家庭模型在 hank.js 中。浏览器、Web Worker 与 Node 都能使用。
(function (root) {
"use strict";

class ModError extends Error {}
const fail = (zh, en) => { throw new ModError(Dyn.lang === "zh" ? zh : en); };
const Dyn = { lang: "zh", ModError, extra: {} };

// ---------------- 线性代数：按行存放的 Float64Array ----------------
const LA = {
  eye(n) { const a = new Float64Array(n * n); for (let i = 0; i < n; i++) a[i * n + i] = 1; return a; },
  mul(a, b, n, m, p) {            // (n×m)(m×p)
    const c = new Float64Array(n * p);
    for (let i = 0; i < n; i++) for (let k = 0; k < m; k++) {
      const x = a[i * m + k];
      if (x === 0) continue;
      const kp = k * p, ip = i * p;
      for (let j = 0; j < p; j++) c[ip + j] += x * b[kp + j];
    }
    return c;
  },
  transpose(a, n, m) { const c = new Float64Array(n * m); for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) c[j * n + i] = a[i * m + j]; return c; },
  lu(a, n) {                      // 就地分解，返回行交换；奇异时返回 null
    const p = new Int32Array(n);
    for (let k = 0; k < n; k++) {
      let best = k, top = Math.abs(a[k * n + k]);
      for (let i = k + 1; i < n; i++) { const x = Math.abs(a[i * n + k]); if (x > top) { top = x; best = i; } }
      p[k] = best;
      if (!(top > 1e-300) || !isFinite(top)) return null;
      if (best !== k) for (let j = 0; j < n; j++) { const t = a[k * n + j]; a[k * n + j] = a[best * n + j]; a[best * n + j] = t; }
      const d = 1 / a[k * n + k];
      for (let i = k + 1; i < n; i++) {
        const f = a[i * n + k] * d;
        a[i * n + k] = f;
        if (f !== 0) for (let j = k + 1; j < n; j++) a[i * n + j] -= f * a[k * n + j];
      }
    }
    return p;
  },
  back(lu, p, b, n, m) {          // 解 A X = B，B 为 n×m，就地改写
    for (let k = 0; k < n; k++) if (p[k] !== k) for (let j = 0; j < m; j++) { const t = b[k * m + j]; b[k * m + j] = b[p[k] * m + j]; b[p[k] * m + j] = t; }
    for (let i = 1; i < n; i++) for (let k = 0; k < i; k++) { const f = lu[i * n + k]; if (f !== 0) for (let j = 0; j < m; j++) b[i * m + j] -= f * b[k * m + j]; }
    for (let i = n - 1; i >= 0; i--) {
      for (let k = i + 1; k < n; k++) { const f = lu[i * n + k]; if (f !== 0) for (let j = 0; j < m; j++) b[i * m + j] -= f * b[k * m + j]; }
      const d = 1 / lu[i * n + i];
      for (let j = 0; j < m; j++) b[i * m + j] *= d;
    }
    return b;
  },
  solve(a, b, n, m) { const c = a.slice(), p = LA.lu(c, n); return p && LA.back(c, p, b.slice(), n, m); },
  norm(a) { let m = 0; for (let i = 0; i < a.length; i++) { const x = Math.abs(a[i]); if (!(x <= m)) m = x; } return m; },
  eig(source, n) {                // 实矩阵的特征根：化为 Hessenberg 形，再用双重位移 QR
    const a = Array.from({ length: n }, (_, i) => Array.from(source.subarray(i * n, i * n + n)));
    for (let m = 1; m < n - 1; m++) {
      let x = 0, i = m;
      for (let j = m; j < n; j++) if (Math.abs(a[j][m - 1]) > Math.abs(x)) { x = a[j][m - 1]; i = j; }
      if (i !== m) { [a[i], a[m]] = [a[m], a[i]]; for (let j = 0; j < n; j++) { const t = a[j][i]; a[j][i] = a[j][m]; a[j][m] = t; } }
      if (x) for (i = m + 1; i < n; i++) {
        let y = a[i][m - 1];
        if (y) { y /= x; a[i][m - 1] = 0; for (let j = m; j < n; j++) a[i][j] -= y * a[m][j]; for (let j = 0; j < n; j++) a[j][m] += y * a[j][i]; }
      }
    }
    const re = new Float64Array(n), im = new Float64Array(n);
    let nn = n - 1, t = 0, size = 0;
    for (let i = 0; i < n; i++) for (let j = Math.max(i - 1, 0); j < n; j++) size += Math.abs(a[i][j]);
    let p = 0, q = 0, r = 0;
    while (nn >= 0) {
      let its = 0, l;
      do {
        for (l = nn; l >= 1; l--) {
          let s = Math.abs(a[l - 1][l - 1]) + Math.abs(a[l][l]);
          if (s === 0) s = size;
          if (Math.abs(a[l][l - 1]) <= 1e-16 * s) { a[l][l - 1] = 0; break; }
        }
        if (l < 0) l = 0;
        let x = a[nn][nn];
        if (l === nn) { re[nn] = x + t; im[nn--] = 0; }
        else {
          let y = a[nn - 1][nn - 1], w = a[nn][nn - 1] * a[nn - 1][nn];
          if (l === nn - 1) {
            p = 0.5 * (y - x); q = p * p + w;
            let z = Math.sqrt(Math.abs(q));
            x += t;
            if (q >= 0) { z = p + (p >= 0 ? z : -z); re[nn - 1] = re[nn] = x + z; if (z) re[nn] = x - w / z; im[nn - 1] = im[nn] = 0; }
            else { re[nn - 1] = re[nn] = x + p; im[nn - 1] = z; im[nn] = -z; }
            nn -= 2;
          } else {
            if (its === 60) fail("特征根计算没有收敛", "Eigenvalue iteration did not converge");
            if (its === 10 || its === 20 || its === 40) {
              t += x;
              for (let i = 0; i <= nn; i++) a[i][i] -= x;
              const s = Math.abs(a[nn][nn - 1]) + Math.abs(a[nn - 1][nn - 2]);
              y = x = 0.75 * s; w = -0.4375 * s * s;
            }
            ++its;
            let m;
            for (m = nn - 2; m >= l; m--) {
              const z = a[m][m], rr = x - z, ss = y - z;
              p = (rr * ss - w) / a[m + 1][m] + a[m][m + 1]; q = a[m + 1][m + 1] - z - rr - ss; r = a[m + 2][m + 1];
              const s = Math.abs(p) + Math.abs(q) + Math.abs(r);
              p /= s; q /= s; r /= s;
              if (m === l) break;
              const u = Math.abs(a[m][m - 1]) * (Math.abs(q) + Math.abs(r));
              const v = Math.abs(p) * (Math.abs(a[m - 1][m - 1]) + Math.abs(z) + Math.abs(a[m + 1][m + 1]));
              if (u <= 1e-16 * v) break;
            }
            for (let i = m + 2; i <= nn; i++) { a[i][i - 2] = 0; if (i !== m + 2) a[i][i - 3] = 0; }
            for (let k = m; k <= nn - 1; k++) {
              if (k !== m) {
                p = a[k][k - 1]; q = a[k + 1][k - 1]; r = k !== nn - 1 ? a[k + 2][k - 1] : 0;
                if ((x = Math.abs(p) + Math.abs(q) + Math.abs(r)) !== 0) { p /= x; q /= x; r /= x; }
              }
              const root = Math.sqrt(p * p + q * q + r * r), s = p >= 0 ? root : -root;
              if (s !== 0) {
                if (k === m) { if (l !== m) a[k][k - 1] = -a[k][k - 1]; } else a[k][k - 1] = -s * x;
                p += s; x = p / s; y = q / s; const z = r / s; q /= p; r /= p;
                for (let j = k; j <= nn; j++) {
                  p = a[k][j] + q * a[k + 1][j];
                  if (k !== nn - 1) { p += r * a[k + 2][j]; a[k + 2][j] -= p * z; }
                  a[k + 1][j] -= p * y; a[k][j] -= p * x;
                }
                const stop = nn < k + 3 ? nn : k + 3;
                for (let i = l; i <= stop; i++) {
                  p = x * a[i][k] + y * a[i][k + 1];
                  if (k !== nn - 1) { p += z * a[i][k + 2]; a[i][k + 2] -= p * r; }
                  a[i][k + 1] -= p * q; a[i][k] -= p;
                }
              }
            }
          }
        }
      } while (nn >= 0 && l < nn - 1);
    }
    return Array.from(re, (x, i) => Math.hypot(x, im[i])).sort((x, y) => y - x);
  },
};

// ---------------- 宏处理 ----------------
function stripComments(text) {     // 去掉 //、% 与 /* */ 注释，保留换行以便报告行号
  let out = "", i = 0, quote = false;
  while (i < text.length) {
    const c = text[i];
    if (quote) { out += c; if (c === "'" || c === "\n") quote = false; i++; continue; }
    if (text.startsWith("/*", i)) { const j = text.indexOf("*/", i + 2), end = j < 0 ? text.length : j + 2; out += text.slice(i, end).replace(/[^\n]/g, ""); i = end; continue; }
    if (text.startsWith("//", i) || c === "%") { while (i < text.length && text[i] !== "\n") i++; continue; }
    if (c === "'" && !/[\w)\]}'.]/.test(out.slice(-1))) quote = true;
    out += c; i++;
  }
  return out;
}

function macroValue(source, env, where) {     // 宏表达式：数、字符串、数组、比较与算术
  const tokens = source.match(/"[^"]*"|\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+|[A-Za-z_]\w*|==|!=|<=|>=|&&|\|\||[-+*/^()[\],<>!]/g) || [];
  let k = 0;
  const bad = () => fail(`${where}：宏表达式有误：${source}`, `${where}: invalid macro expression: ${source}`);
  const levels = [["||"], ["&&"], ["==", "!=", "<", ">", "<=", ">="], ["+", "-"], ["*", "/"]];
  const act = {
    "||": (a, b) => a || b, "&&": (a, b) => a && b, "==": (a, b) => a === b, "!=": (a, b) => a !== b, "<": (a, b) => a < b, ">": (a, b) => a > b,
    "<=": (a, b) => a <= b, ">=": (a, b) => a >= b, "+": (a, b) => (Array.isArray(a) ? a.concat(b) : a + b), "-": (a, b) => a - b, "*": (a, b) => a * b, "/": (a, b) => a / b,
  };
  const level = (n) => {
    if (n === levels.length) return unary();
    let a = level(n + 1);
    while (levels[n].includes(tokens[k])) { const op = tokens[k++]; a = act[op](a, level(n + 1)); }
    return a;
  };
  const unary = () => { if (tokens[k] === "-") { k++; return -unary(); } if (tokens[k] === "!") { k++; return !unary(); } let a = atom(); while (tokens[k] === "[") { k++; a = a[level(0) - 1]; if (tokens[k++] !== "]" || a === undefined) bad(); } return a; };
  const atom = () => {
    const t = tokens[k++];
    if (t === undefined) bad();
    if (t[0] === '"') return t.slice(1, -1);
    if (/^[\d.]/.test(t)) return Number(t);
    if (t === "(") { const a = level(0); if (tokens[k++] !== ")") bad(); return a; }
    if (t === "[") { const a = []; while (tokens[k] !== "]") { if (k >= tokens.length) bad(); a.push(level(0)); if (tokens[k] === ",") k++; } k++; return a; }
    if (tokens[k] === "(" && (t === "length" || t === "defined")) { k++; const name = tokens[k]; const a = t === "defined" ? (k++, name in env) : level(0).length; if (tokens[k++] !== ")") bad(); return a; }
    if (t === "true" || t === "false") return t === "true";
    if (!(t in env)) fail(`${where}：没有定义宏变量 ${t}`, `${where}: undefined macro variable ${t}`);
    return env[t];
  };
  const value = level(0);
  if (k !== tokens.length) bad();
  return value;
}

function expandMacros(files, name, defines) {
  const env = { ...defines }, out = [];
  const show = (v) => (typeof v === "number" ? String(v) : v === true ? "1" : v === false ? "0" : v);
  function run(file, depth) {
    if (!(file in files)) fail(`缺少文件 ${file}`, `File not found: ${file}`);
    if (depth > 20) fail("文件互相包含", "Circular @#include");
    const lines = stripComments(files[file]).split("\n");
    const matching = (i, open, close) => { let d = 0; for (let j = i; j < lines.length; j++) { if (open.test(lines[j])) d++; else if (close.test(lines[j]) && --d === 0) return j; } fail(`${file} 第 ${i + 1} 行的宏命令没有结束`, `${file}, line ${i + 1}: unterminated macro block`); };
    const block = (a, b) => {
      for (let i = a; i < b; i++) {
        const line = lines[i], where = Dyn.lang === "zh" ? `${file} 第 ${i + 1} 行` : `${file}, line ${i + 1}`;
        const found = line.match(/^\s*@#\s*(\w+)\s*(.*?)\s*$/);
        if (!found) { out.push({ text: line.replace(/@\{([^}]*)\}/g, (_, e) => show(macroValue(e, env, where))), file, line: i + 1 }); continue; }
        const [, word, rest] = found;
        if (word === "include") run(rest.replace(/^"|"$/g, ""), depth + 1);
        else if (word === "define") { const d = rest.match(/^(\w+)\s*(?:=\s*(.*))?$/); if (!d) fail(`${where}：宏定义有误`, `${where}: invalid @#define`); env[d[1]] = d[2] === undefined ? 1 : macroValue(d[2], env, where); }
        else if (word === "if" || word === "ifdef" || word === "ifndef") {
          const end = matching(i, /^\s*@#\s*(if|ifdef|ifndef)\b/, /^\s*@#\s*endif\b/), cuts = [[i, word, rest]];
          for (let j = i + 1, d = 0; j < end; j++) {
            if (/^\s*@#\s*(if|ifdef|ifndef)\b/.test(lines[j])) d++;
            else if (/^\s*@#\s*endif\b/.test(lines[j])) d--;
            else { const m = !d && lines[j].match(/^\s*@#\s*(elseif|else)\b\s*(.*?)\s*$/); if (m) cuts.push([j, m[1], m[2]]); }
          }
          for (let c = 0; c < cuts.length; c++) {
            const [at, kind, test] = cuts[c];
            const yes = kind === "else" || (kind === "ifdef" ? test in env : kind === "ifndef" ? !(test in env) : !!macroValue(test, env, where));
            if (yes) { block(at + 1, c + 1 < cuts.length ? cuts[c + 1][0] : end); break; }
          }
          i = end;
        } else if (word === "for") {
          const m = rest.match(/^(\w+)\s+in\s+(.*)$/), end = matching(i, /^\s*@#\s*for\b/, /^\s*@#\s*endfor\b/);
          if (!m) fail(`${where}：循环有误`, `${where}: invalid @#for`);
          for (const v of macroValue(m[2], env, where)) { env[m[1]] = v; block(i + 1, end); }
          i = end;
        } else fail(`${where}：不支持宏命令 @#${word}`, `${where}: unsupported macro directive @#${word}`);
      }
    };
    block(0, lines.length);
  }
  run(name, 0);
  return out;
}

// ---------------- 模型表达式 ----------------
const FUNCTIONS = {
  exp: [Math.exp, (x, y) => y], log: [Math.log, (x) => 1 / x], ln: [Math.log, (x) => 1 / x], sqrt: [Math.sqrt, (x, y) => 0.5 / y],
  abs: [Math.abs, (x) => Math.sign(x)], log10: [Math.log10, (x) => 1 / (x * Math.LN10)], sin: [Math.sin, Math.cos], cos: [Math.cos, (x) => -Math.sin(x)],
  tanh: [Math.tanh, (x, y) => 1 - y * y],
};

function parseExpression(source, where) {     // 语法树：["num",v] ["sym",名,期] ["call",函数,x] ["+",a,b] …
  const tokens = [], rule = /\s*(?:((?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)|(?!_\|_)([A-Za-z_]\w*)|(_\|_|>=|<=|[-+*/^()=,<>]))/y;
  const bad = (what) => fail(`${where}：看不懂“${what}”，表达式为 ${source.trim()}`, `${where}: cannot read "${what}" in ${source.trim()}`);
  while (rule.lastIndex < source.trimEnd().length) {
    const at = rule.lastIndex, m = rule.exec(source);
    if (!m) bad(source.slice(at).trim().slice(0, 12));
    tokens.push(m[1] !== undefined ? ["num", Number(m[1])] : m[2] !== undefined ? ["id", m[2]] : [m[3]]);
  }
  let k = 0;
  const is = (t) => k < tokens.length && tokens[k][0] === t;
  const need = (t) => { if (!is(t)) bad(k < tokens.length ? tokens[k][1] ?? tokens[k][0] : t); k++; };
  const sum = () => { let a = term(); while (is("+") || is("-")) { const op = tokens[k++][0]; a = [op, a, term()]; } return a; };
  const term = () => { let a = sign(); while (is("*") || is("/")) { const op = tokens[k++][0]; a = [op, a, sign()]; } return a; };
  const sign = () => { if (is("-")) { k++; return ["neg", sign()]; } if (is("+")) { k++; return sign(); } return power(); };
  const power = () => { let a = atom(); while (is("^")) { k++; let s = false; while (is("-") || is("+")) { if (tokens[k++][0] === "-") s = !s; } const b = atom(); a = ["^", a, s ? ["neg", b] : b]; } return a; };
  const atom = () => {
    if (k >= tokens.length) bad("…");
    const [kind, value] = tokens[k++];
    if (kind === "num") return ["num", value];
    if (kind === "(") { const a = sum(); need(")"); return a; }
    if (kind !== "id") bad(kind);
    if (!is("(")) return ["sym", value, 0];
    k++;
    if (value in FUNCTIONS || value === "SUM" || /^steady_state$/i.test(value)) { const a = sum(); need(")"); return ["call", value, a]; }
    if (value === "max" || value === "min") { const a = sum(); need(","); const b = sum(); need(")"); return [value, a, b]; }
    let s = 1;
    if (is("-") || is("+")) s = tokens[k++][0] === "-" ? -1 : 1;
    if (!is("num")) bad(value + "(");
    const lead = s * tokens[k++][1];
    need(")");
    return ["sym", value, lead];
  };
  const left = sum();
  let result = { left };
  if (is("=")) { k++; result.right = sum(); }
  if (is("_|_")) { k++; const name = tokens[k++], op = tokens[k++], bound = sum(); if (name?.[0] !== "id" || op?.[0] !== ">=") bad("_|_"); result.bound = [name[1], bound]; }
  if (k !== tokens.length) bad(tokens[k][1] ?? tokens[k][0]);
  return result;
}

// x^p 对 x 的导数。x 为零而 p 是非负整数时单独处理，与 Dynare 的 getPowerDeriv 相同
const powerSlope = (x, p) => (Math.abs(x) < 1e-12 && p >= 0 && p < 1 && Number.isInteger(p) ? 0 : p * Math.pow(x, p - 1));

// 一个方程的计算带：先向前求值，再反向求对各自变量的导数
class Tape {
  constructor(tree, slot) {
    this.op = []; this.a = []; this.b = []; this.leaf = []; this.fn = [];
    this.root = this.add(tree, slot);
    this.value = new Float64Array(this.op.length);
    this.slope = new Float64Array(this.op.length);
    const active = this.op.map((o, i) => o === 1 && this.leaf[i] < slot.active);
    for (let i = 0; i < active.length; i++) if (this.op[i] > 1) active[i] = active[this.a[i]] || (this.b[i] >= 0 && active[this.b[i]]);
    this.active = active;
  }
  push(op, a = -1, b = -1, leaf = 0, fn = null) { this.op.push(op); this.a.push(a); this.b.push(b); this.leaf.push(leaf); this.fn.push(fn); return this.op.length - 1; }
  add(t, slot) {
    if (t[0] === "num") return this.push(0, -1, -1, t[1]);
    if (t[0] === "sym") return this.push(1, -1, -1, slot(t[1], t[2]));
    if (t[0] === "neg") return this.push(7, this.add(t[1], slot));
    if (t[0] === "call") {
      if (/^steady_state$/i.test(t[1])) { if (t[2][0] !== "sym") fail("steady_state() 中只能写一个变量", "steady_state() takes a single variable"); return this.push(1, -1, -1, slot(t[2][1], "ss")); }
      if (t[1] === "SUM") { if (t[2][0] !== "sym") fail("SUM() 中只能写一个变量", "SUM() takes a single variable"); return this.push(1, -1, -1, slot(t[2][1], "sum")); }
      return this.push(8, this.add(t[2], slot), -1, 0, FUNCTIONS[t[1]]);
    }
    const code = { "+": 2, "-": 3, "*": 4, "/": 5, "^": 6, max: 9, min: 10 }[t[0]];
    const a = this.add(t[1], slot), b = this.add(t[2], slot);
    return this.push(code, a, b);
  }
  run(z) {
    const { op, a, b, leaf, value: v, fn } = this;
    for (let i = 0; i < op.length; i++) {
      switch (op[i]) {
        case 0: v[i] = leaf[i]; break;
        case 1: v[i] = z[leaf[i]]; break;
        case 2: v[i] = v[a[i]] + v[b[i]]; break;
        case 3: v[i] = v[a[i]] - v[b[i]]; break;
        case 4: v[i] = v[a[i]] * v[b[i]]; break;
        case 5: v[i] = v[a[i]] / v[b[i]]; break;
        case 6: v[i] = Math.pow(v[a[i]], v[b[i]]); break;
        case 7: v[i] = -v[a[i]]; break;
        case 8: v[i] = fn[i][0](v[a[i]]); break;
        case 9: v[i] = Math.max(v[a[i]], v[b[i]]); break;
        case 10: v[i] = Math.min(v[a[i]], v[b[i]]); break;
      }
    }
    return v[this.root];
  }
  grad(each) {                    // run 之后调用；each(自变量位置, 导数)
    const { op, a, b, leaf, value: v, slope: s, active, fn } = this;
    s.fill(0); s[this.root] = 1;
    for (let i = op.length - 1; i >= 0; i--) {
      if (!active[i] || s[i] === 0) continue;
      const g = s[i], x = a[i], y = b[i];
      switch (op[i]) {
        case 1: each(leaf[i], g); break;
        case 2: s[x] += g; s[y] += g; break;
        case 3: s[x] += g; s[y] -= g; break;
        case 4: s[x] += g * v[y]; s[y] += g * v[x]; break;
        case 5: s[x] += g / v[y]; s[y] -= g * v[i] / v[y]; break;
        case 6: if (active[x]) s[x] += g * powerSlope(v[x], v[y]); if (active[y]) s[y] += g * v[i] * Math.log(v[x]); break;
        case 7: s[x] -= g; break;
        case 8: s[x] += g * fn[i][1](v[x], v[i]); break;
        case 9: if (v[x] >= v[y]) s[x] += g; else s[y] += g; break;
        case 10: if (v[x] <= v[y]) s[x] += g; else s[y] += g; break;
      }
    }
  }
}

// ---------------- 读入 .mod：先收集声明与方程，再按次序执行语句 ----------------
function cutTop(text, mark) {      // 在括号与引号之外切开
  const out = []; let depth = 0, start = 0, quote = false;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (quote) { if (c === "'") quote = false; continue; }
    if (c === "'" && !/[\w)\]}'.]/.test(text[i - 1] || " ")) quote = true;
    else if ("([{".includes(c)) depth++;
    else if (")]}".includes(c)) depth--;
    else if (!depth && c === mark) { out.push(text.slice(start, i)); start = i + 1; }
  }
  out.push(text.slice(start));
  return out;
}

function optionsOf(text) {
  const out = {};
  for (const part of cutTop(text || "", ",")) { const m = part.match(/^\s*(\w+)\s*(?:=\s*([\s\S]*?))?\s*$/); if (m) out[m[1]] = m[2] === undefined ? true : m[2]; }
  return out;
}

class Model {
  constructor(files, name, defines) {
    const lines = expandMacros(files, name, defines);
    this.text = lines.map((l) => l.text).join("\n");
    this.lines = lines;
    this.endo = []; this.exo = []; this.params = []; this.hetEndo = []; this.hetExo = [];
    this.equations = []; this.hetEquations = []; this.locals = {}; this.steps = []; this.steadyLines = [];
    this.read();
  }
  where(at) { const l = this.lines[this.text.slice(0, at).split("\n").length - 1]; return Dyn.lang === "zh" ? `${l.file} 第 ${l.line} 行` : `${l.file}, line ${l.line}`; }
  read() {
    const text = this.text;
    let i = 0;
    const skip = () => { while (i < text.length && /[\s;]/.test(text[i])) i++; };
    const upto = () => {           // 到语句末尾的分号
      let depth = 0, quote = false, j = i;
      for (; j < text.length; j++) {
        const c = text[j];
        if (quote) { if (c === "'" || c === "\n") quote = false; continue; }
        if (c === "'" && !/[\w)\]}'.]/.test(text[j - 1] || " ")) quote = true;
        else if ("([{".includes(c)) depth++;
        else if (")]}".includes(c)) depth--;
        else if (c === ";" && depth <= 0) break;
      }
      const piece = text.slice(i, j), at = i;
      if (j >= text.length && piece.trim()) fail(`${this.where(at)}：语句没有以分号结束`, `${this.where(at)}: statement is not terminated by a semicolon`);
      i = j + 1;
      return [piece, at];
    };
    const body = (at) => {         // 到 end;
      const m = /(^|[\s;])end\s*;/g;
      m.lastIndex = i - 1;
      let found;
      while ((found = m.exec(text))) { if (!/^\s*verbatim/.test(text.slice(at)) || balanced(text.slice(i, found.index))) break; }
      if (!found) fail(`${this.where(at)}：这一段没有 end;`, `${this.where(at)}: missing end;`);
      const start = i;
      i = found.index + found[0].length;
      return [text.slice(start, found.index + found[1].length), start];
    };
    const balanced = (s) => {
      const t = s.replace(/'[^'\n]*'/g, "''").replace(/\([^()]*\)/g, "()").replace(/\([^()]*\)/g, "()");
      return (t.match(/(^|[\s;,])(for|if|while|switch|function)\b/g) || []).length === (t.match(/(^|[\s;,])end\b/g) || []).length;
    };
    const names = (s) => s.replace(/\$[^$]*\$/g, " ").replace(/\([^)]*\)/g, " ").split(/[\s,]+/).filter(Boolean);
    while (skip(), i < text.length) {
      const at = i, word = (text.slice(i).match(/^[A-Za-z_]\w*/) || [""])[0];
      const head = () => { const [s] = upto(); const m = s.match(/^\w+\s*(?:\(([\s\S]*)\))?\s*([\s\S]*)$/); return [optionsOf(m?.[1]), m?.[2] || "", m?.[1] || ""]; };
      if (["var", "varexo", "parameters", "varexo_det"].includes(word)) {
        let [s] = upto();
        s = s.slice(word.length);
        const het = s.match(/^\s*\(\s*heterogeneity\s*=\s*\w+\s*\)/);
        if (het) s = s.slice(het[0].length);
        const list = het ? (word === "var" ? this.hetEndo : this.hetExo) : word === "var" ? this.endo : word === "parameters" ? this.params : this.exo;
        for (const n of names(s)) {
          if (!/^[A-Za-z_]\w*$/.test(n)) fail(`${this.where(at)}：变量名 ${n} 有误`, `${this.where(at)}: invalid name ${n}`);
          if ([...this.endo, ...this.exo, ...this.params, ...this.hetEndo, ...this.hetExo].includes(n)) fail(`${this.where(at)}：${n} 声明了两次`, `${this.where(at)}: ${n} is declared twice`);
          list.push(n);
        }
      } else if (word === "model") {
        const [o] = head(), [s, from] = body(at);
        this.addEquations(s, from, o.heterogeneity ? this.hetEquations : this.equations);
      } else if (word === "model_replace") {
        const [, , raw] = head(), [s, from] = body(at);
        const drop = cutTop(raw, ",").map((x) => x.trim().replace(/^'|'$/g, ""));
        for (const d of drop) { const k = this.equations.findIndex((e) => e.name === d); if (k < 0) fail(`${this.where(at)}：没有名为“${d}”的方程`, `${this.where(at)}: no equation named "${d}"`); this.equations.splice(k, 1); }
        this.addEquations(s, from, this.equations);
      } else if (word === "steady_state_model") {
        head();
        const [s, from] = body(at);
        let pos = from;
        for (const line of cutTop(s, ";")) {
          if (line.trim()) {
            const m = line.match(/^\s*([A-Za-z_]\w*)\s*=\s*([\s\S]*)$/), w = this.where(pos + line.search(/\S/));
            if (!m) fail(`${w}：稳态语句应写成 变量 = 表达式`, `${w}: expected name = expression`);
            this.steadyLines.push({ name: m[1], tree: parseExpression(m[2], w).left, where: w });
          }
          pos += line.length + 1;
        }
      } else if (["shocks", "initval", "endval", "verbatim"].includes(word)) {
        const [o] = head(), [s, from] = body(at);
        this.steps.push({ kind: word, options: o, text: s, at: from });
      } else if (["steady", "check", "stoch_simul", "perfect_foresight_setup", "perfect_foresight_solver", "heterogeneity_load_steady_state",
        "heterogeneity_solve", "heterogeneity_simulate", "resid", "model_info", "model_diagnostics"].includes(word)) {
        const [o, list] = head();
        this.steps.push({ kind: word, options: o, list: names(list), at });
      } else if (word === "heterogeneity_dimension") upto();
      else if (["estimation", "varobs", "estimated_params", "ramsey_model", "discretionary_policy", "osr", "simul", "bvar_density", "histval", "extended_path"].includes(word))
        fail(`${this.where(at)}：网页版不支持 ${word}，请用 Dynare 运行`, `${this.where(at)}: ${word} is not available in the web version; please use Dynare`);
      else { const [s] = upto(); this.steps.push({ kind: "verbatim", text: s + ";", at, sets: true }); }
    }
    if (this.equations.length !== this.endo.length)
      fail(`内生变量 ${this.endo.length} 个，方程 ${this.equations.length} 个，两者应当相等`, `There are ${this.endo.length} endogenous variables and ${this.equations.length} equations; the numbers must agree`);
  }
  addEquations(s, from, list) {
    let pos = from;
    for (const piece of cutTop(s, ";")) {
      if (piece.trim()) {
        const w = this.where(pos + piece.search(/\S/));
        const tag = piece.match(/^\s*\[([^\]]*)\]/), name = tag?.[1].match(/name\s*=\s*'([^']*)'/)?.[1];
        const code = tag ? piece.slice(tag[0].length) : piece, local = code.match(/^\s*#\s*(\w+)\s*=([\s\S]*)$/);
        if (local) this.locals[local[1]] = parseExpression(local[2], w).left;
        else {
          const e = parseExpression(code, w);
          list.push({ name: name || `${list.length + 1}`, where: w, tree: e.right ? ["-", e.left, e.right] : e.left, bound: e.bound, code: code.trim().replace(/\s+/g, " ") });
        }
      }
      pos += piece.length + 1;
    }
  }
  unfold(t) {                      // 代入以 # 定义的局部变量
    if (t[0] === "sym") { const d = this.locals[t[1]]; return d ? this.unfold(t[2] ? shift(d, t[2]) : d) : t; }
    return t.map((x) => (Array.isArray(x) ? this.unfold(x) : x));
  }
}
const shift = (t, k) => (t[0] === "sym" ? ["sym", t[1], t[2] + k] : t.map((x) => (Array.isArray(x) ? shift(x, k) : x)));

// ---------------- 运行 ----------------
// 只有少数列非零，所以先缩小矩阵再求特征根的模；其余特征根为零
function modulus(a, n) {
  const at = [];
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) if (a[i * n + j] !== 0) { at.push(j); break; }
  const k = at.length, b = new Float64Array(k * k);
  at.forEach((i, r) => at.forEach((j, c) => { b[r * k + c] = a[i * n + j]; }));
  return k ? LA.eig(b, k) : [0];
}

class Session {
  constructor(files, name, defines = {}, note = () => {}) {
    this.model = new Model(files, name, defines);
    this.note = note;
    const m = this.model, n = m.endo.length, q = m.exo.length;
    this.n = n; this.q = q;
    this.param = new Float64Array(m.params.length).fill(NaN);
    this.steady = new Float64Array(n);
    this.exoSteady = new Float64Array(q);
    this.variance = new Float64Array(q);
    this.paths = [];                // 完全预期中的外生变量路径
    this.override = {}; this.free = {};    // 网页上改过的参数；文件中直接赋值的参数
    this.irfs = {}; this.result = { irfs: this.irfs, steady: {}, params: {}, log: [], kind: null };
    this.sums = [];                 // SUM(…) 中的个体变量
    // 自变量的排列：滞后、当期、超前的内生变量；滞后、当期、超前的外生变量；个体变量之和；参数；稳态值
    const endo = new Map(m.endo.map((v, i) => [v, i])), exo = new Map(m.exo.map((v, i) => [v, i])), par = new Map(m.params.map((v, i) => [v, i]));
    for (const e of m.equations) JSON.stringify(m.unfold(e.tree), (_, t) => { if (Array.isArray(t) && t[0] === "call" && t[1] === "SUM" && !this.sums.includes(t[2][1])) this.sums.push(t[2][1]); return t; });
    const k = this.sums.length;
    this.at = { exo: 3 * n, sum: 3 * n + 3 * q, par: 3 * n + 3 * q + k, ss: 3 * n + 3 * q + k + par.size, size: 4 * n + 3 * q + k + par.size };
    this.tapes = m.equations.map((e) => {
      const slot = (v, lead) => {
        if (lead === "sum") return this.at.sum + this.sums.indexOf(v);
        if (lead === "ss") { if (!endo.has(v)) fail(`${e.where}：steady_state(${v}) 不是内生变量`, `${e.where}: ${v} is not endogenous`); return this.at.ss + endo.get(v); }
        if (Math.abs(lead) > 1) fail(`${e.where}：网页版只支持一期的超前与滞后，${v}(${lead}) 请用辅助变量改写`, `${e.where}: only one lead or lag is supported; rewrite ${v}(${lead}) with an auxiliary variable`);
        if (endo.has(v)) return (lead + 1) * n + endo.get(v);
        if (exo.has(v)) return this.at.exo + (lead + 1) * q + exo.get(v);
        if (par.has(v)) return this.at.par + par.get(v);
        fail(`${e.where}：没有声明 ${v}`, `${e.where}: ${v} is not declared`);
      };
      slot.active = this.at.par;
      return new Tape(m.unfold(e.tree), slot);
    });
    this.index = { endo, exo, par };
    this.matlab = new Dyn.Matlab(this);
  }
  fill(z) { z.set(this.param, this.at.par); z.set(this.steady, this.at.ss); return z; }

  run() {
    const { model: m, note } = this;
    for (const step of m.steps) {
      const where = m.where(step.at + Math.max(0, m.text.slice(step.at).search(/\S/)));
      if (step.kind === "verbatim") { this.matlab.sets = step.sets; this.matlab.run(step.text, where); }
      else if (step.kind === "shocks") this.shocks(step, where);
      else if (step.kind === "initval" || step.kind === "endval") this.values(step);
      else if (step.kind === "steady") { this.solveSteady(); }
      else if (step.kind === "check") { this.decision(); }
      else if (step.kind === "stoch_simul") { if (!this.solved()) this.solveSteady(); note("linear"); this.stochastic(step, where); }
      else if (step.kind === "perfect_foresight_setup") this.periods = Number(step.options.periods);
      else if (step.kind === "perfect_foresight_solver") { note("path"); this.foresight(); }
      else if (step.kind.startsWith("heterogeneity")) { if (!Dyn.heterogeneity) fail("没有载入 hank.js", "hank.js is not loaded"); Dyn.heterogeneity(this, step, where); }
    }
    return this.collect();
  }
  collect() {
    const { model: m, result: r } = this;
    m.endo.forEach((v, i) => { r.steady[v] = this.steady[i]; });
    m.params.forEach((v, i) => { r.params[v] = this.param[i]; });
    r.names = m.endo; r.exo = m.exo; r.pnames = m.params;
    const fixed = new Set(m.steadyLines.map((l) => l.name));
    r.free = Object.fromEntries(Object.entries(this.free).filter(([v]) => !fixed.has(v)));    // 可以在网页上直接改的参数
    const keep = this.matlab.space.get("keep");
    if (keep) r.keep = Dyn.plainStruct(keep);
    return r;
  }
  solved() { return this.done === true; }

  // ---- 稳态 ----
  values(step) {
    if (step.kind === "endval") { if (!this.done) this.solveSteady(); this.first = { endo: this.steady.slice(), exo: this.exoSteady.slice() }; }
    for (const line of cutTop(step.text, ";")) {
      const m = line.match(/^\s*(\w+)\s*=\s*([\s\S]*)$/);
      if (!m) { if (line.trim()) fail(`看不懂 ${line.trim()}`, `Cannot read ${line.trim()}`); continue; }
      const v = Number(this.matlab.value(m[2]));
      if (this.index.exo.has(m[1])) this.exoSteady[this.index.exo.get(m[1])] = v;
      else if (this.index.endo.has(m[1])) this.steady[this.index.endo.get(m[1])] = v;
      else fail(`没有声明 ${m[1]}`, `${m[1]} is not declared`);
    }
    this.done = false;
  }
  solveSteady() {
    const { model: m, n, q } = this, { endo, exo, par } = this.index;
    this.note("steady");
    if (m.steadyLines.length) {
      const local = new Map(), get = (v, w) => {
        if (local.has(v)) return local.get(v);
        if (endo.has(v)) return this.steady[endo.get(v)];
        if (par.has(v)) return this.param[par.get(v)];
        if (exo.has(v)) return this.exoSteady[exo.get(v)];
        fail(`${w}：没有定义 ${v}`, `${w}: ${v} is not defined`);
      };
      const value = (t, w) => {
        if (t[0] === "num") return t[1];
        if (t[0] === "sym") return get(t[1], w);
        if (t[0] === "neg") return -value(t[1], w);
        if (t[0] === "call") return FUNCTIONS[t[1]][0](value(t[2], w));
        const a = value(t[1], w), b = value(t[2], w);
        return t[0] === "+" ? a + b : t[0] === "-" ? a - b : t[0] === "*" ? a * b : t[0] === "/" ? a / b : t[0] === "^" ? Math.pow(a, b) : Math[t[0]](a, b);
      };
      for (const { name, tree, where } of m.steadyLines) {
        const x = value(tree, where);
        if (!Number.isFinite(x)) fail(`${where}：稳态中 ${name} 不是有限的数，请检查参数`, `${where}: ${name} is not a finite number in steady state; check the parameters`);
        if (endo.has(name)) this.steady[endo.get(name)] = x;
        else if (par.has(name)) { this.param[par.get(name)] = x; }
        else local.set(name, x);
      }
    }
    const missing = m.params.filter((_, i) => !Number.isFinite(this.param[i]));
    if (missing.length) fail(`参数没有赋值：${missing.join("、")}`, `Parameters without a value: ${missing.join(", ")}`);
    const z = new Float64Array(this.at.size);
    const load = (x) => { this.fill(z); for (let l = 0; l < 3; l++) { z.set(x, l * n); z.set(this.exoSteady, this.at.exo + l * q); z.set(x, this.at.ss); } };
    const residual = (x) => { load(x); return Float64Array.from(this.tapes, (t) => t.run(z)); };
    let x = this.steady.slice(), r = residual(x);
    if (!(LA.norm(r) < 1e-9)) {
      const worst = Array.from(r, (v, i) => [Math.abs(v), i]).filter((v) => !(v[0] < 1e-6)).sort((a, b) => b[0] - a[0]).slice(0, 4);
      if (m.steadyLines.length && worst.length) {
        const list = worst.map(([v, i]) => `${m.equations[i].name}（${v.toExponential(1)}）`).join("、");
        fail(`steady_state_model 给出的稳态不满足这些方程：${list}`, `The steady state from steady_state_model violates: ${worst.map(([v, i]) => `${m.equations[i].name} (${v.toExponential(1)})`).join(", ")}`);
      }
      for (let it = 0; it < 60 && !(LA.norm(r) < 1e-12); it++) {
        const j = new Float64Array(n * n);
        load(x);
        this.tapes.forEach((t, i) => { t.run(z); t.grad((s, g) => { if (s < 3 * n) j[i * n + (s % n)] += g; }); });
        const step = LA.solve(j, r, n, 1);
        if (!step) break;
        let size = 1, next, better;
        do { next = x.map((v, i) => v - size * step[i]); better = residual(next); size /= 2; } while (!(LA.norm(better) < LA.norm(r)) && size > 1e-8);
        if (size <= 1e-8) break;
        x = next; r = better;
      }
      if (!(LA.norm(r) < 1e-7)) fail("没有找到稳态，请在 initval 中给出更好的初值", "No steady state found; provide better starting values in initval");
    }
    this.steady = x;
    this.done = true;
  }

  // ---- 一阶近似 ----
  jacobian() {
    const { n, q } = this, k = this.sums.length, z = this.fill(new Float64Array(this.at.size));
    for (let l = 0; l < 3; l++) { z.set(this.steady, l * n); z.set(this.exoSteady, this.at.exo + l * q); }
    if (this.sumSteady) z.set(this.sumSteady, this.at.sum);
    const J = { lag: new Float64Array(n * n), now: new Float64Array(n * n), lead: new Float64Array(n * n), exo: new Float64Array(n * q), sum: new Float64Array(n * k) };
    this.tapes.forEach((t, i) => {
      t.run(z);
      t.grad((s, g) => {
        if (s < n) J.lag[i * n + s] += g; else if (s < 2 * n) J.now[i * n + s - n] += g; else if (s < 3 * n) J.lead[i * n + s - 2 * n] += g;
        else if (s >= this.at.sum) J.sum[i * k + s - this.at.sum] += g;
        else { const e = s - this.at.exo; if (e < q || e >= 2 * q) fail(`${this.model.equations[i].where}：随机模拟中外生变量不能带超前或滞后`, `${this.model.equations[i].where}: exogenous variables cannot have leads or lags in stoch_simul`); J.exo[i * q + e - q] += g; }
      });
    });
    return J;
  }
  decision(J = this.jacobian(), n = this.n) {    // x_t = G x_{t-1} + H e_t；M = lead·G + now 的分解供后面使用
    const { q } = this;
    let a0 = J.lag, a1 = J.now, a2 = J.lead, hat = J.now, ok = false;
    for (let it = 0; it < 100; it++) {
      const lu = a1.slice(), p = LA.lu(lu, n);
      if (!p) break;
      const u = LA.back(lu, p, a0.slice(), n, n), v = LA.back(lu, p, a2.slice(), n, n);
      const down = LA.mul(a2, u, n, n, n), up = LA.mul(a0, v, n, n, n);
      hat = hat.map((x, i) => x - down[i]);
      a1 = a1.map((x, i) => x - down[i] - up[i]);
      a0 = LA.mul(a0, u, n, n, n).map((x) => -x);
      a2 = LA.mul(a2, v, n, n, n).map((x) => -x);
      const size = Math.max(LA.norm(a0), LA.norm(a2));
      if (!Number.isFinite(size)) break;
      if (Math.min(LA.norm(a0), LA.norm(a2)) < 1e-14 || LA.norm(down) + LA.norm(up) < 1e-14) { ok = true; break; }
    }
    const no = () => fail("Blanchard–Kahn 条件不满足：不能确定唯一的稳定解。请检查政策参数与变量的时序", "Blanchard-Kahn conditions are not satisfied: there is no unique stable solution. Check the policy parameters and the timing of variables");
    const G = ok && LA.solve(hat, J.lag, n, n)?.map((x) => -x);
    if (!G) no();
    const M = LA.mul(J.lead, G, n, n, n).map((x, i) => x + J.now[i]), p = LA.lu(M, n);
    if (!p) no();
    const F = LA.back(M, p, J.lead.slice(), n, n).map((x) => -x), H = LA.back(M, p, J.exo.slice(), n, q).map((x) => -x);
    const roots = modulus(G, n), other = modulus(F, n);
    if (roots[0] > 1 + 1e-6) fail(`Blanchard–Kahn 条件不满足：不稳定的特征根太多（最大的状态根为 ${roots[0].toFixed(4)}），没有稳定解`, `Blanchard-Kahn conditions are not satisfied: too many unstable roots (largest state root ${roots[0].toFixed(4)}), so there is no stable solution`);
    if (other[0] > 1 + 1e-9) fail(`Blanchard–Kahn 条件不满足：不稳定的特征根太少（应大于 1 的根只有 ${(1 / other[0]).toFixed(4)}），均衡不唯一。常见原因是利率对通胀反应不足`, `Blanchard-Kahn conditions are not satisfied: too few unstable roots (one that should exceed 1 is ${(1 / other[0]).toFixed(4)}), so the equilibrium is not unique. A common cause is a weak response of the policy rate to inflation`);
    this.result.roots = { stable: roots.filter((x) => x > 1e-9), unstable: other.filter((x) => x > 1e-9).map((x) => 1 / x).sort((x, y) => x - y) };
    return { G, H, M, p, F };
  }
  stochastic(step, where) {
    const { n, q, model: m } = this, o = step.options;
    if (Number(o.order ?? 2) !== 1) fail(`${where}：网页版只做一阶近似，请写 order=1；高阶近似请用 Dynare`, `${where}: the web version solves to first order only; write order=1, or use Dynare for higher orders`);
    const list = step.list.length ? step.list : m.endo;
    const pick = list.map((v) => { if (!this.index.endo.has(v)) fail(`${where}：${v} 不是内生变量`, `${where}: ${v} is not endogenous`); return this.index.endo.get(v); });
    const { G, H } = this.decision(), T = Number(o.irf ?? 40);
    const only = o.irf_shocks ? o.irf_shocks.replace(/[()]/g, " ").split(/[\s,]+/).filter(Boolean) : null;
    m.exo.forEach((e, j) => {
      if (!(this.variance[j] > 0) || (only && !only.includes(e))) return;
      const size = Math.sqrt(this.variance[j]);
      let x = Float64Array.from({ length: n }, (_, i) => H[i * q + j] * size);
      const rows = pick.map(() => new Float64Array(T));
      for (let t = 0; t < T; t++) { pick.forEach((i, r) => { rows[r][t] = x[i]; }); x = LA.mul(G, x, n, n, 1); }
      list.forEach((v, r) => { this.irfs[`${v}_${e}`] = Array.from(rows[r]); });
    });
    Object.assign(this.result, { kind: "irf", listed: list, horizon: T, shocks: m.exo.filter((e, j) => this.variance[j] > 0 && (!only || only.includes(e))) });
    this.moments(G, H, pick, list, Number(o.hp_filter || 0));
  }
  moments(G, H, pick, list, smooth) {
    const { n, q } = this, k = pick.length, states = [];
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) if (G[i * n + j] !== 0) { states.push(j); break; }
    const s = states.length, all = [...states, ...pick];
    const A = new Float64Array(all.length * s), B = new Float64Array(all.length * q);
    all.forEach((i, r) => { states.forEach((j, c) => { A[r * s + c] = G[i * n + j]; }); for (let j = 0; j < q; j++) B[r * q + j] = H[i * q + j] * Math.sqrt(this.variance[j]); });
    const cov = new Float64Array(k * k), lag = new Float64Array(k * k);
    if (smooth) {                  // HP 滤波后的矩：对谱密度在 512 个频率上求和，与 Dynare 相同
      const grid = 512;
      for (let f = 1; f <= grid / 2; f++) {
        const w = (2 * Math.PI * f) / grid, c = Math.cos(w), d = Math.sin(w), h = 4 * smooth * (1 - c) ** 2, gain = (h / (1 + h)) ** 2, weight = (f === grid / 2 ? 1 : 2) * gain / grid;
        const m = 2 * s, K = new Float64Array(m * m), R = new Float64Array(m * q);    // (I − A e^{-iw}) x = B，拆成实部与虚部
        for (let i = 0; i < s; i++) {
          for (let j = 0; j < s; j++) { const a = A[i * s + j]; K[i * m + j] = (i === j) - a * c; K[i * m + s + j] = -a * d; K[(s + i) * m + j] = a * d; K[(s + i) * m + s + j] = (i === j) - a * c; }
          for (let j = 0; j < q; j++) R[i * q + j] = B[i * q + j];
        }
        const x = LA.solve(K, R, m, q), re = new Float64Array(k * q), im = new Float64Array(k * q);
        for (let r = 0; r < k; r++) for (let j = 0; j < q; j++) {
          let a = B[(s + r) * q + j], b = 0;
          for (let i = 0; i < s; i++) { const g = A[(s + r) * s + i], u = x[i * q + j], v = x[(s + i) * q + j]; a += g * (u * c + v * d); b += g * (v * c - u * d); }
          re[r * q + j] = a; im[r * q + j] = b;
        }
        for (let r = 0; r < k; r++) for (let t = 0; t < k; t++) for (let j = 0; j < q; j++) {
          const a = re[r * q + j] * re[t * q + j] + im[r * q + j] * im[t * q + j], b = im[r * q + j] * re[t * q + j] - re[r * q + j] * im[t * q + j];
          cov[r * k + t] += weight * a; lag[r * k + t] += weight * (a * c - b * d);
        }
      }
    } else {
      let P = A.slice(0, s * s), V = LA.mul(B.slice(0, s * q), LA.transpose(B.slice(0, s * q), s, q), s, q, s);
      for (let it = 0; it < 60; it++) { const D = LA.mul(LA.mul(P, V, s, s, s), LA.transpose(P, s, s), s, s, s); V = V.map((x, i) => x + D[i]); P = LA.mul(P, P, s, s, s); if (LA.norm(D) <= 1e-17 * LA.norm(V)) break; }
      const a = A.slice(s * s), b = B.slice(s * q), c = LA.mul(LA.mul(a, V, k, s, s), LA.transpose(a, k, s), k, s, k), d = LA.mul(b, LA.transpose(b, k, q), k, q, k);
      for (let i = 0; i < k * k; i++) cov[i] = c[i] + d[i];
      // 与上一期状态的协方差：cov(x_t, s_{t-1}) = A V，再乘以 y_{t-1} 对 s_{t-1}、当期冲击的关系
      const sy = LA.mul(LA.mul(A.slice(0, s * s), V, s, s, s), LA.transpose(a, k, s), s, s, k), se = LA.mul(B.slice(0, s * q), LA.transpose(b, k, q), s, q, k);
      const cross = LA.mul(a, sy.map((x, i) => x + se[i]), k, s, k);
      lag.set(cross);
    }
    const sd = Array.from({ length: k }, (_, i) => Math.sqrt(cov[i * k + i]));
    this.result.moments = { names: list, cov: Array.from(cov), sd, lag: Array.from(lag, (x, i) => { const v = sd[(i / k) | 0] * sd[i % k]; return v > 0 ? x / v : 0; }), hp: smooth };
  }

  // ---- 冲击与完全预期 ----
  shocks(step, where) {
    if (step.options.overwrite) { this.variance.fill(0); this.paths = []; }
    let name = null, periods = null;
    for (const raw of cutTop(step.text, ";")) {
      const line = raw.trim();
      if (!line) continue;
      const m = line.match(/^(\w+)\s*([\s\S]*)$/), rest = m[2].trim(), j = this.index.exo.get(name);
      if (m[1] === "var") {
        const v = rest.match(/^(\w+)\s*(?:=\s*([\s\S]+))?$/);
        if (!v || !this.index.exo.has(v[1])) fail(`${where}：${rest} 不是外生变量`, `${where}: ${rest} is not an exogenous variable`);
        name = v[1];
        if (v[2]) this.variance[this.index.exo.get(name)] = Number(this.matlab.value(v[2]));
      } else if (m[1] === "stderr") this.variance[j] = Number(this.matlab.value(rest)) ** 2;
      else if (m[1] === "periods") periods = rest.split(/[\s,]+/).map((p) => p.split(":").map(Number));
      else if (m[1] === "values") {
        const values = [];
        for (let i = 0; i < rest.length;) {
          if (/[\s,]/.test(rest[i])) { i++; continue; }
          let k = i, d = 0;
          while (k < rest.length && (d || !/[\s,]/.test(rest[k]))) { d += (rest[k] === "(") - (rest[k] === ")"); k++; }
          values.push(Dyn.listOf(this.matlab.value(rest.slice(i, k))));
          i = k;
        }
        if (values.length !== periods.length) fail(`${where}：${name} 的 periods 与 values 个数不同`, `${where}: periods and values of ${name} have different lengths`);
        periods.forEach(([a, b = a], r) => {
          const v = values[r];
          if (v.length !== 1 && v.length !== b - a + 1) fail(`${where}：${name} 的数值个数与期数不符`, `${where}: wrong number of values for ${name}`);
          for (let t = a; t <= b; t++) this.paths.push([j, t, v[v.length === 1 ? 0 : t - a]]);
        });
      } else fail(`${where}：shocks 中看不懂 ${line}`, `${where}: cannot read ${line} in shocks`);
    }
  }
  foresight() {
    const { n, q } = this, T = this.periods;
    if (!(T > 0 && T <= 2000)) fail("perfect_foresight_setup 的期数应在 1 与 2000 之间", "The number of periods must lie between 1 and 2000");
    if (!this.done) this.solveSteady();
    const start = this.first?.endo || this.steady, exo = new Float64Array((T + 2) * q);
    for (let t = 0; t <= T + 1; t++) exo.set(t === 0 && this.first ? this.first.exo : this.exoSteady, t * q);
    const base = exo.slice();
    for (const [j, t, v] of this.paths) if (t <= T) exo[t * q + j] = v;
    const y = new Float64Array((T + 2) * n);
    for (let t = 0; t <= T + 1; t++) y.set(t ? this.steady : start, t * n);
    let path = newton(this, y, exo, T);
    if (!path) {                   // 直接求解失败时逐步加大冲击
      let guess = y, done = 0, size = 0.25;
      while (done < 1) {
        const to = Math.min(1, done + size), now = base.map((b, i) => b + to * (exo[i] - b)), next = newton(this, guess, now, T);
        if (next) { guess = next; done = to; size = Math.min(size * 1.5, 0.5); } else if ((size /= 2) < 1e-3) fail("完全预期路径没有收敛，请减小冲击", "The perfect-foresight solver did not converge; try a smaller shock");
      }
      path = guess;
    }
    this.path = { data: path, columns: T + 2, exo };
    Object.assign(this.result, { kind: "path", periods: T, path: Object.fromEntries(this.model.endo.map((v, i) => [v, Array.from({ length: T + 2 }, (_, t) => path[t * n + i])])),
      exoPath: Object.fromEntries(this.model.exo.map((v, i) => [v, Array.from({ length: T + 2 }, (_, t) => exo[t * q + i])])) });
  }
}

function newton(s, guess, exo, T) { // 块三对角方程组：逐期消元，再回代
  const { n, q, at } = s, y = guess.slice(), z = s.fill(new Float64Array(at.size)), r = new Float64Array(T * n);
  const residual = (y) => {
    let worst = 0;
    for (let t = 1; t <= T; t++) {
      z.set(y.subarray((t - 1) * n, (t + 2) * n), 0); z.set(exo.subarray((t - 1) * q, (t + 2) * q), at.exo);
      for (let i = 0; i < n; i++) { const v = s.tapes[i].run(z); r[(t - 1) * n + i] = v; if (!(Math.abs(v) <= worst)) worst = Math.abs(v); }
    }
    return worst;
  };
  let size = residual(y);
  for (let it = 0; it < 50; it++) {
    if (size < 1e-11) return y;
    if (!Number.isFinite(size)) return null;
    const C = new Array(T), d = new Array(T);
    for (let t = 1; t <= T; t++) {
      z.set(y.subarray((t - 1) * n, (t + 2) * n), 0); z.set(exo.subarray((t - 1) * q, (t + 2) * q), at.exo);
      const L = new Float64Array(n * n), D = new Float64Array(n * n), U = new Float64Array(n * n), b = new Float64Array(n);
      for (let i = 0; i < n; i++) {
        b[i] = -s.tapes[i].run(z);
        s.tapes[i].grad((k, g) => { if (k < n) L[i * n + k] += g; else if (k < 2 * n) D[i * n + k - n] += g; else if (k < 3 * n) U[i * n + k - 2 * n] += g; });
      }
      if (t > 1) {
        const c = C[t - 2], e = d[t - 2];
        for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) { const f = L[i * n + k]; if (f !== 0) { b[i] -= f * e[k]; for (let j = 0; j < n; j++) D[i * n + j] -= f * c[k * n + j]; } }
      }
      const p = LA.lu(D, n);
      if (!p) return null;
      C[t - 1] = LA.back(D, p, U, n, n); d[t - 1] = LA.back(D, p, b, n, 1);
    }
    for (let t = T - 1; t >= 1; t--) { const c = C[t - 1], x = d[t - 1], next = d[t]; for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) x[i] -= c[i * n + k] * next[k]; }
    let step = 1, trial, value;
    do {
      trial = y.slice();
      for (let t = 1; t <= T; t++) for (let i = 0; i < n; i++) trial[t * n + i] += step * d[t - 1][i];
      value = residual(trial); step /= 2;
    } while (!(value < size) && step > 1e-4 && size > 1e-9);
    if (!(value < size)) return size < 1e-8 ? y : null;
    y.set(trial); size = value;
  }
  return size < 1e-8 ? y : null;
}

Object.assign(Dyn, { LA, Model, Session, Tape, parseExpression, expandMacros, fail, cutTop });
// override：在网页上改过的参数，代替文件中的赋值
Dyn.run = (files, name, defines, note, override) => { const s = new Session(files, name, defines, note); s.override = override || {}; return s.run(); };
Dyn.defines = (options) => Object.fromEntries((options || "").split(/\s+/).filter(Boolean).map((o) => { const m = o.match(/^-D(\w+)(?:=(.*))?$/); if (!m) fail(`看不懂选项 ${o}`, `Cannot read option ${o}`); return [m[1], m[2] === undefined ? 1 : Number(m[2])]; }));
root.Dyn = Dyn;
if (typeof module !== "undefined") module.exports = Dyn;
})(typeof self !== "undefined" ? self : globalThis);

// 一个很小的 MATLAB 解释器，用来执行 .mod 文件中的参数赋值与 verbatim 语句。
// 支持矩阵、字符串、元胞、结构、匿名函数、for/if/while，以及书中用到的函数。
(function (Dyn) {
"use strict";
const { fail, LA } = Dyn;

class Mat {                       // 按列存放；bool 标记逻辑数组
  constructor(r, c, d, bool = false) { this.r = r; this.c = c; this.d = d || new Array(r * c).fill(0); this.bool = bool; }
}
class Cell { constructor(r, c, d) { this.r = r; this.c = c; this.d = d || new Array(r * c).fill(null); } }
class Struct { constructor(o = {}) { this.o = o; } get(k) { return this.o[k]; } }
class Fun { constructor(call) { this.call = call; } }

const isNum = (x) => typeof x === "number" || typeof x === "boolean";
const mat = (x) => (x instanceof Mat ? x : isNum(x) ? new Mat(1, 1, [Number(x)], typeof x === "boolean") : typeof x === "string" ? new Mat(1, x.length, Array.from(x, (c) => c.charCodeAt(0))) : fail("这里需要数值", "A number is expected here"));
const slim = (m) => (m.r === 1 && m.c === 1 ? (m.bool ? !!m.d[0] : m.d[0]) : m);
const row = (list) => slim(new Mat(1, list.length, Array.from(list)));
const column = (list) => slim(new Mat(list.length, 1, Array.from(list)));
const list = (x) => (x instanceof Cell ? x.d : x instanceof Mat ? Array.from(x.d) : [x]);
const truth = (x) => { const d = mat(x).d; return d.length > 0 && d.every((v) => v !== 0); };
const map = (x, f) => { const m = mat(x); return slim(new Mat(m.r, m.c, Array.from(m.d, (v) => f(Number(v))))); };

function each(a, b, f, bool = false) {
  if (isNum(a) && isNum(b)) { const v = f(Number(a), Number(b)); return bool ? !!v : v; }
  const x = mat(a), y = mat(b), r = x.r === 1 ? y.r : x.r, c = x.c === 1 ? y.c : x.c;
  if ((x.r !== 1 && x.r !== r) || (y.r !== 1 && y.r !== r) || (x.c !== 1 && x.c !== c) || (y.c !== 1 && y.c !== c)) fail(`维数不合：${x.r}×${x.c} 与 ${y.r}×${y.c}`, `Sizes do not match: ${x.r}×${x.c} and ${y.r}×${y.c}`);
  const out = new Mat(r, c, new Array(r * c), bool);
  for (let j = 0; j < c; j++) for (let i = 0; i < r; i++) out.d[j * r + i] = Number(f(x.d[(x.c === 1 ? 0 : j) * x.r + (x.r === 1 ? 0 : i)], y.d[(y.c === 1 ? 0 : j) * y.r + (y.r === 1 ? 0 : i)]));
  return slim(out);
}
const transpose = (x) => { if (isNum(x) || typeof x === "string") return x; const out = x instanceof Cell ? new Cell(x.c, x.r) : new Mat(x.c, x.r, null, x.bool); for (let j = 0; j < x.c; j++) for (let i = 0; i < x.r; i++) out.d[i * x.c + j] = x.d[j * x.r + i]; return out; };
function times(a, b) {
  const x = mat(a), y = mat(b);
  if (x.r * x.c === 1 || y.r * y.c === 1) return each(a, b, (p, q) => p * q);
  if (x.c !== y.r) fail(`矩阵相乘的维数不合：${x.r}×${x.c} 与 ${y.r}×${y.c}`, `Inner dimensions must agree: ${x.r}×${x.c} and ${y.r}×${y.c}`);
  const out = new Mat(x.r, y.c);
  for (let j = 0; j < y.c; j++) for (let k = 0; k < x.c; k++) { const v = y.d[j * y.r + k]; for (let i = 0; i < x.r; i++) out.d[j * x.r + i] += x.d[k * x.r + i] * v; }
  return slim(out);
}
function leftDivide(a, b) {
  const x = mat(a), y = mat(b);
  if (x.r * x.c === 1) return each(b, a, (p, q) => p / q);
  if (x.r !== x.c || x.r !== y.r) fail("左除需要方阵", "Left division needs a square matrix");
  const s = LA.solve(Float64Array.from(transpose(x).d), Float64Array.from(mat(transpose(y)).d), x.r, y.c);
  if (!s) fail("矩阵奇异", "The matrix is singular");
  return transpose(new Mat(y.c, x.r, Array.from(s)));
}

const OPS = {
  "+": (a, b) => each(a, b, (p, q) => p + q), "-": (a, b) => each(a, b, (p, q) => p - q), ".*": (a, b) => each(a, b, (p, q) => p * q), "./": (a, b) => each(a, b, (p, q) => p / q),
  ".^": (a, b) => each(a, b, Math.pow), "*": times, "\\": leftDivide,
  "/": (a, b) => (isNum(b) || mat(b).d.length === 1 ? each(a, b, (p, q) => p / q) : transpose(leftDivide(transpose(mat(b)), transpose(mat(a))))),
  "^": (a, b) => (isNum(a) && isNum(b) ? Math.pow(Number(a), Number(b)) : fail("矩阵的幂请用 .^", "Use .^ for elementwise powers")),
  "==": (a, b) => each(a, b, (p, q) => p === q, true), "~=": (a, b) => each(a, b, (p, q) => p !== q, true), "<": (a, b) => each(a, b, (p, q) => p < q, true), ">": (a, b) => each(a, b, (p, q) => p > q, true),
  "<=": (a, b) => each(a, b, (p, q) => p <= q, true), ">=": (a, b) => each(a, b, (p, q) => p >= q, true), "&": (a, b) => each(a, b, (p, q) => !!p && !!q, true), "|": (a, b) => each(a, b, (p, q) => !!p || !!q, true),
};

const along = (f) => (x, dim) => {     // 按列（行向量则按行）归并
  const m = mat(x), byRow = dim === 2 || (dim === undefined && m.r === 1);
  return byRow ? column(Array.from({ length: m.r }, (_, i) => f(Array.from({ length: m.c }, (_, j) => m.d[j * m.r + i])))) : row(Array.from({ length: m.c }, (_, j) => f(m.d.slice(j * m.r, (j + 1) * m.r))));
};
const total = (v) => v.reduce((a, b) => a + Number(b), 0);
const extreme = (pick) => (a, b, dim) => (b === undefined || (b instanceof Mat && !b.d.length) ? along((v) => v.reduce((p, q) => pick(p, q)))(a, dim) : each(a, b, pick));
const shape = (args) => { const v = args.length === 1 && !isNum(args[0]) ? list(args[0]) : args.map(Number); return v.length === 1 ? [v[0], v[0]] : v; };
const text = (x) => (typeof x === "string" ? x : isNum(x) ? String(+Number(x).toPrecision(5)) : x instanceof Mat ? `[${Array.from(x.d.slice(0, 12), (v) => +Number(v).toPrecision(5)).join(" ")}${x.d.length > 12 ? " …" : ""}]` : "…");
function format(pattern, ...args) {
  const values = args.flatMap((a) => (typeof a === "string" ? [a] : list(a)));
  let out = "", k = 0;
  do {
    out += pattern.replace(/\\n/g, "\n").replace(/\\t/g, "\t").replace(/%(%|[-+0 #]*(\d*)(?:\.(\d+))?([dfgeis]))/g, (all, kind, width, digits, type) => {
      if (kind === "%") return "%";
      const v = values[k++];
      if (v === undefined) return "";
      const s = type === "s" ? String(v) : type === "d" || type === "i" ? String(v) : type === "e" ? Number(v).toExponential(digits ? +digits : 6) : type === "f" ? Number(v).toFixed(digits ? +digits : 6) : String(+Number(v).toPrecision(digits ? +digits : 5));
      return s.padStart(+width || 0);
    });
  } while (k > 0 && k < values.length);
  return out;
}
const BUILTIN = {
  exp: (x) => map(x, Math.exp), log: (x) => map(x, Math.log), log10: (x) => map(x, Math.log10), sqrt: (x) => map(x, Math.sqrt), abs: (x) => map(x, Math.abs), floor: (x) => map(x, Math.floor), ceil: (x) => map(x, Math.ceil),
  round: (x) => map(x, (v) => Math.sign(v) * Math.round(Math.abs(v))), sign: (x) => map(x, Math.sign), sin: (x) => map(x, Math.sin), cos: (x) => map(x, Math.cos), tanh: (x) => map(x, Math.tanh),
  mod: (a, b) => each(a, b, (p, q) => p - Math.floor(p / q) * q), sum: along(total), prod: along((v) => v.reduce((a, b) => a * b, 1)), mean: along((v) => total(v) / v.length),
  std: along((v) => { const m = total(v) / v.length; return Math.sqrt(total(v.map((x) => (x - m) ** 2)) / (v.length - 1)); }), any: along((v) => v.some((x) => x !== 0)), all: along((v) => v.every((x) => x !== 0)),
  max: extreme(Math.max), min: extreme(Math.min),
  cumsum: (x) => { const m = mat(x), out = new Mat(m.r, m.c, m.d.map(Number)); if (m.r === 1) for (let j = 1; j < m.c; j++) out.d[j] += out.d[j - 1]; else for (let j = 0; j < m.c; j++) for (let i = 1; i < m.r; i++) out.d[j * m.r + i] += out.d[j * m.r + i - 1]; return slim(out); },
  numel: (x) => (x instanceof Cell || x instanceof Mat ? x.d.length : typeof x === "string" ? x.length : 1), length: (x) => (x instanceof Cell || x instanceof Mat ? (x.d.length ? Math.max(x.r, x.c) : 0) : typeof x === "string" ? x.length : 1),
  size: (x, k) => { const s = x instanceof Cell || x instanceof Mat ? [x.r, x.c] : typeof x === "string" ? [1, x.length] : [1, 1]; return k ? s[k - 1] ?? 1 : row(s); },
  isempty: (x) => (x instanceof Cell || x instanceof Mat ? x.d.length === 0 : x === ""), zeros: (...a) => { const [r, c] = a.length ? shape(a) : [1, 1]; return slim(new Mat(r, c)); }, ones: (...a) => { const [r, c] = a.length ? shape(a) : [1, 1]; return slim(new Mat(r, c, new Array(r * c).fill(1))); },
  eye: (n) => { const m = new Mat(n, n); for (let i = 0; i < n; i++) m.d[i * n + i] = 1; return slim(m); }, linspace: (a, b, n = 100) => row(Array.from({ length: n }, (_, i) => a + ((b - a) * i) / (n - 1))),
  repmat: (x, r, c = r) => { const m = mat(x), out = new Mat(m.r * r, m.c * c); for (let j = 0; j < out.c; j++) for (let i = 0; i < out.r; i++) out.d[j * out.r + i] = m.d[(j % m.c) * m.r + (i % m.r)]; return slim(out); },
  reshape: (x, r, c) => { const m = mat(x), k = m.d.length; const empty = (v) => v instanceof Mat && !v.d.length; if (empty(r)) r = k / c; if (empty(c)) c = k / r; if (r * c !== k) fail("reshape 的元素个数不符", "reshape: the number of elements must not change"); return slim(new Mat(r, c, m.d)); },
  find: (x) => { const m = mat(x), at = []; m.d.forEach((v, i) => { if (v) at.push(i + 1); }); return m.r === 1 ? row(at) : column(at); }, isfield: (s, k) => s instanceof Struct && k in s.o, isstruct: (s) => s instanceof Struct, isnan: (x) => map(x, (v) => Number(v !== v)),
  fieldnames: (s) => { const k = Object.keys(s.o); return new Cell(k.length, 1, k); }, struct: (...a) => { const s = new Struct(); for (let i = 0; i < a.length; i += 2) s.o[a[i]] = a[i + 1]; return s; }, cell: (r, c = r) => new Cell(r, c), cellstr: (x) => (x instanceof Cell ? x : new Cell(1, 1, [x])),
  num2cell: (x) => { const m = mat(x); return new Cell(m.r, m.c, m.d.map(Number)); }, cell2struct: (c, names) => new Struct(Object.fromEntries(list(names).map((n, i) => [n, c.d[i]]))),
  strcmp: (a, b) => { const [x, y] = a instanceof Cell ? [a, b] : [b, a]; return x instanceof Cell ? slim(new Mat(x.r, x.c, x.d.map((v) => Number(v === y)), true)) : x === y; }, num2str: (x) => text(x), sprintf: (p, ...a) => format(p, ...a), numbers: null,
  func2str: () => "@", isa: () => false, double: (x) => (typeof x === "string" ? slim(mat(x)) : Number.isFinite(x) ? Number(x) : x), true: () => true, false: () => false, pi: () => Math.PI, Inf: () => Infinity, inf: () => Infinity, NaN: () => NaN, nan: () => NaN, eps: () => 2 ** -52,
  fliplr: (x) => { const m = mat(x), out = new Mat(m.r, m.c); for (let j = 0; j < m.c; j++) for (let i = 0; i < m.r; i++) out.d[j * m.r + i] = m.d[(m.c - 1 - j) * m.r + i]; return slim(out); },
};
delete BUILTIN.numbers;

// ---- 词法与语法 ----
const KEY = new Set(["for", "if", "elseif", "else", "end", "while", "break", "continue", "return", "function"]);
function tokenize(source) {
  const out = []; let i = 0; const stack = [];
  const ended = () => { const t = out[out.length - 1]; return t && (t.k === "num" || t.k === "id" || t.k === "str" || (t.k === "key" && t.v === "end" && stack.length) || (t.k === "op" && [")", "]", "}", "'", ".'"].includes(t.v))); };
  while (i < source.length) {
    const c = source[i];
    if (c === " " || c === "\t" || c === "\r") { i++; continue; }
    const gap = i > 0 && /[ \t]/.test(source[i - 1]);
    if (source.startsWith("...", i)) { while (i < source.length && source[i] !== "\n") i++; i++; continue; }
    if (c === "%") { while (i < source.length && source[i] !== "\n") i++; continue; }
    if (c === "\n") { out.push({ k: "op", v: stack[stack.length - 1] === "(" ? " " : "\n", gap, i }); if (stack[stack.length - 1] === "(") out.pop(); i++; continue; }
    const m = /^(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?/.exec(source.slice(i, i + 40));
    if (m && !(m[0].endsWith(".") && /[*/^']/.test(source[i + m[0].length] || ""))) { out.push({ k: "num", v: Number(m[0]), gap, i }); i += m[0].length; continue; }
    if (m) { const s = m[0].slice(0, -1); out.push({ k: "num", v: Number(s), gap, i }); i += s.length; continue; }
    const w = /^[A-Za-z_]\w*/.exec(source.slice(i));
    if (w) { const field = out[out.length - 1]?.v === "." ; out.push({ k: KEY.has(w[0]) && !field ? "key" : "id", v: w[0], gap, i }); i += w[0].length; continue; }
    if (c === "'" && !(ended() && !(gap && (stack[stack.length - 1] === "[" || stack[stack.length - 1] === "{")))) {
      let j = i + 1, s = "";
      while (j < source.length && (source[j] !== "'" || source[j + 1] === "'")) { if (source[j] === "'") j++; s += source[j++]; }
      out.push({ k: "str", v: s, gap, i }); i = j + 1; continue;
    }
    if (c === '"') { const j = source.indexOf('"', i + 1); out.push({ k: "str", v: source.slice(i + 1, j), gap, i }); i = j + 1; continue; }
    const op = [".*", "./", ".^", ".'", "==", "~=", "!=", "<=", ">=", "&&", "||"].find((o) => source.startsWith(o, i)) || c;
    if ("([{".includes(op)) stack.push(op); else if (")]}".includes(op)) stack.pop();
    out.push({ k: "op", v: op === "!=" ? "~=" : op, gap, i }); i += op.length;
  }
  return out;
}

function parse(source, where) {
  const T = tokenize(source); let k = 0;
  const bad = (t) => fail(`${where}：MATLAB 语句看不懂“${t ? t.v : "…"}”：${source.slice(t ? t.i : 0).split("\n")[0].slice(0, 60)}`, `${where}: cannot read the MATLAB statement near "${t ? t.v : "…"}": ${source.slice(t ? t.i : 0).split("\n")[0].slice(0, 60)}`);
  const is = (v, kind = "op") => T[k] && T[k].k === kind && T[k].v === v;
  const need = (v, kind) => { if (!is(v, kind)) bad(T[k]); return T[k++]; };
  const levels = [["||"], ["&&"], ["|"], ["&"], ["==", "~=", "<", ">", "<=", ">="], [":"], ["+", "-"], ["*", "/", ".*", "./", "\\"]];
  const expr = (n = 0, inside = false) => {
    if (n === levels.length) return unary(inside);
    let a = expr(n + 1, inside);
    if (levels[n][0] === ":") {
      if (!is(":")) return a;
      const parts = [a];
      while (is(":")) { k++; parts.push(expr(n + 1, inside)); }
      return parts.length === 2 ? ["range", parts[0], ["num", 1], parts[1]] : ["range", ...parts];
    }
    while (T[k] && T[k].k === "op" && levels[n].includes(T[k].v)) {
      if (inside && (T[k].v === "+" || T[k].v === "-") && T[k].gap && T[k + 1] && !T[k + 1].gap) break;    // [a -b] 是两个元素
      const op = T[k++].v; a = ["bin", op, a, expr(n + 1, inside)];
    }
    return a;
  };
  const unary = (inside) => { if (is("-")) { k++; return ["neg", unary(inside)]; } if (is("+")) { k++; return unary(inside); } if (is("~") || is("!")) { k++; return ["not", unary(inside)]; } return power(inside); };
  const power = (inside) => { let a = post(inside); while (is("^") || is(".^")) { const op = T[k++].v; let s = false; while (is("-")) { k++; s = !s; } let b = post(inside); a = ["bin", op, a, s ? ["neg", b] : b]; } return a; };
  const args = (close) => { const out = []; while (!is(close)) { if (is(":") && T[k + 1]?.k === "op" && [",", close].includes(T[k + 1].v)) { k++; out.push(["all"]); } else out.push(expr()); if (is(",")) k++; else if (!is(close)) bad(T[k]); } k++; return out; };
  const post = (inside) => {
    let a = atom();
    for (;;) {
      const gap = inside && T[k]?.gap;
      if (is("(") && !gap) { k++; a = ["index", a, args(")")]; }
      else if (is("{") && !gap) { k++; a = ["brace", a, args("}")]; }
      else if (is(".") && !gap) { k++; if (is("(")) { k++; const name = expr(); need(")"); a = ["field", a, name]; } else if (T[k]?.k === "id") a = ["field", a, ["str", T[k++].v]]; else bad(T[k]); }
      else if ((is("'") || is(".'")) && !gap) { k++; a = ["quote", a]; }
      else return a;
    }
  };
  const atom = () => {
    const t = T[k++];
    if (!t) bad(t);
    if (t.k === "num") return ["num", t.v];
    if (t.k === "str") return ["str", t.v];
    if (t.k === "id") return ["name", t.v];
    if (t.k === "key" && t.v === "end") return ["end"];
    if (t.v === "(") { const a = expr(); need(")"); return ["paren", a]; }
    if (t.v === "@") {
      if (!is("(")) return ["name", T[k++].v];
      k++; const names = []; while (!is(")")) { names.push(T[k++].v); if (is(",")) k++; } k++;
      return ["lambda", names, expr()];
    }
    if (t.v === "[" || t.v === "{") {
      const close = t.v === "[" ? "]" : "}", rows = [[]];
      while (!is(close)) {
        if (!T[k]) bad(t);
        if (is(";") || is("\n")) { k++; if (rows[rows.length - 1].length) rows.push([]); }
        else if (is(",")) k++;
        else rows[rows.length - 1].push(expr(0, true));
      }
      k++;
      if (!rows[rows.length - 1].length) rows.pop();
      return [t.v === "[" ? "matrix" : "cell", rows];
    }
    return bad(t);
  };
  const separator = () => { while (is(";") || is(",") || is("\n")) k++; };
  const block = (...stops) => { const out = []; for (separator(); T[k] && !(T[k].k === "key" && stops.includes(T[k].v)); separator()) out.push(statement()); if (stops.length && !T[k]) bad(T[k]); return out; };
  const statement = () => {
    const t = T[k];
    if (t.k === "key") {
      k++;
      if (t.v === "for") { const open = is("("); if (open) k++; const name = T[k++].v; need("="); const over = expr(); if (open) need(")"); const body = block("end"); k++; return ["for", name, over, body]; }
      if (t.v === "while") { const test = expr(), body = block("end"); k++; return ["while", test, body]; }
      if (t.v === "if") { const arms = []; let test = expr(); for (;;) { const body = block("elseif", "else", "end"); arms.push([test, body]); const next = T[k++].v; if (next === "end") return ["if", arms]; test = next === "else" ? ["num", 1] : expr(); } }
      if (t.v === "break" || t.v === "continue") return [t.v];
      bad(t);
    }
    if (is("[")) {               // 多个返回值
      let j = k, d = 0;
      do { if (T[j].k === "op") { if ("[({".includes(T[j].v)) d++; if ("])}".includes(T[j].v)) d--; } j++; } while (d && T[j]);
      if (T[j]?.k === "op" && T[j].v === "=") {
        k++; const targets = [];
        while (!is("]")) { if (is(",")) k++; else if (is("~")) { k++; targets.push(null); } else targets.push(post(true)); }
        k += 2; return ["multi", targets, expr()];
      }
    }
    const a = expr();
    if (is("=")) { k++; return ["set", a, expr()]; }
    return ["do", a];
  };
  const program = block();
  if (k < T.length) bad(T[k]);
  return program;
}

// ---- 求值 ----
class Matlab {
  constructor(session) {
    this.space = new Map(); this.session = session; this.known = { ...BUILTIN, ...Dyn.extra };
    const s = session, m = s?.model;
    this.known.set_param_value = (name, v) => { delete s.free[name]; s.param[s.index.par.get(name)] = Number(v); this.space.set(name, v); };
    this.known.get_param_by_name = (name) => s.param[s.index.par.get(name)];
    this.known.disp = (x) => { s.result.log.push(text(x)); }; this.known.fprintf = (p, ...a) => { s.result.log.push(...format(String(p), ...a).trimEnd().split("\n")); };
    if (s) {
      this.space.set("M_", { live: { params: () => column(s.param), param_names: () => new Cell(m.params.length, 1, m.params), endo_names: () => new Cell(m.endo.length, 1, m.endo), exo_names: () => new Cell(m.exo.length, 1, m.exo), endo_nbr: () => m.endo.length, exo_nbr: () => m.exo.length } });
      this.space.set("oo_", { live: {
        steady_state: () => column(s.steady), irfs: () => new Struct(Object.fromEntries(Object.entries(s.irfs).map(([k, v]) => [k, row(v)]))),
        endo_simul: () => { if (!s.path) fail("还没有求解完全预期路径", "The perfect-foresight path has not been computed yet"); return new Mat(m.endo.length, s.path.columns, Array.from(s.path.data)); },
        exo_simul: () => transpose(new Mat(m.exo.length, s.path.columns, Array.from(s.path.exo))),
      } });
    }
  }
  value(source) { const [p] = parse(source, source.trim()); if (p?.[0] !== "do") fail(`这里需要一个表达式：${source}`, `An expression is expected: ${source}`); return this.eval(p[1]); }
  run(source, where) {
    try { this.block(parse(source, where)); }
    catch (e) { if (e instanceof RangeError || e instanceof TypeError) fail(`${where}：MATLAB 语句执行失败（${e.message}）`, `${where}: the MATLAB statements failed (${e.message})`); throw e; }
  }
  block(list) { for (const s of list) { const r = this.step(s); if (r) return r; } }
  step(s) {
    if (s[0] === "do") {
      if (s[1][0] === "name" && !this.space.has(s[1][1]) && !(s[1][1] in this.known) && !this.session?.index.par.has(s[1][1])) fail(`网页版不认识 ${s[1][1]}`, `${s[1][1]} is not available in the web version`);
      this.eval(s[1], 0);
    } else if (s[0] === "set") this.assign(s[1], this.eval(s[2]));
    else if (s[0] === "multi") { const v = this.eval(s[2], s[1].length); const many = Array.isArray(v) ? v : [v]; s[1].forEach((t, i) => { if (t) this.assign(t, many[i]); }); }
    else if (s[0] === "for") {
      const over = this.eval(s[2]), m = over instanceof Cell ? over : mat(over);
      for (let j = 0; j < (m.d.length ? m.c : 0); j++) {
        this.space.set(s[1], m instanceof Cell ? new Cell(m.r, 1, m.d.slice(j * m.r, (j + 1) * m.r)) : slim(new Mat(m.r, 1, m.d.slice(j * m.r, (j + 1) * m.r))));
        if (this.block(s[3]) === "break") break;
      }
    } else if (s[0] === "while") { let n = 0; while (truth(this.eval(s[1]))) { if (++n > 1e6) fail("循环次数太多", "Too many iterations"); if (this.block(s[2]) === "break") break; } }
    else if (s[0] === "if") { for (const [test, body] of s[1]) if (truth(this.eval(test))) return this.block(body); }
    else return s[0];
  }
  lookup(name) {
    if (this.space.has(name)) return this.space.get(name);
    const s = this.session;
    if (s?.index.par.has(name) && Number.isFinite(s.param[s.index.par.get(name)])) return s.param[s.index.par.get(name)];
    return undefined;
  }
  eval(t, want = 1) {
    switch (t[0]) {
      case "num": case "str": return t[1];
      case "paren": return this.eval(t[1]);
      case "name": {
        const v = this.lookup(t[1]);
        if (v !== undefined) return v;
        if (t[1] in this.known) { const f = this.known[t[1]]; return want === "fun" ? new Fun(f) : this.first(f(), want); }
        return fail(`没有定义 ${t[1]}`, `${t[1]} is undefined`);
      }
      case "bin": {
        if (t[1] === "&&") return truth(this.eval(t[2])) && truth(this.eval(t[3]));
        if (t[1] === "||") return truth(this.eval(t[2])) || truth(this.eval(t[3]));
        return OPS[t[1]](this.eval(t[2]), this.eval(t[3]));
      }
      case "neg": return map(this.eval(t[1]), (v) => -v);
      case "not": { const m = mat(this.eval(t[1])); return slim(new Mat(m.r, m.c, m.d.map((v) => Number(!v)), true)); }
      case "quote": return transpose(this.eval(t[1]));
      case "range": { const [a, d, b] = [t[1], t[2], t[3]].map((x) => Number(this.eval(x))), n = Math.max(0, Math.floor((b - a) / d + 1e-10) + 1); return n === 1 ? a : new Mat(1, n, Array.from({ length: n }, (_, i) => a + i * d)); }
      case "end": return fail("end 只能用在下标中", "end is only valid inside an index");
      case "lambda": {
        const seen = new Map(this.space), self = this;
        return new Fun((...a) => { const saved = self.space; self.space = new Map(seen); for (const g of ["M_", "oo_"]) if (saved.has(g)) self.space.set(g, saved.get(g)); t[1].forEach((n, i) => self.space.set(n, a[i])); try { return self.eval(t[2]); } finally { self.space = saved; } });
      }
      case "matrix": return this.matrix(t[1]);
      case "cell": {
        const rows = t[1].map((r) => r.map((x) => this.eval(x))), c = Math.max(0, ...rows.map((r) => r.length)), out = new Cell(rows.length, c);
        rows.forEach((r, i) => r.forEach((v, j) => { out.d[j * rows.length + i] = v; }));
        return out;
      }
      case "field": {
        const s = this.eval(t[1]), name = this.eval(t[2]);
        const v = s?.live ? s.live[name]?.() : s instanceof Struct ? s.o[name] : undefined;
        return v === undefined ? fail(`结构中没有 ${name}`, `Reference to non-existent field ${name}`) : v;
      }
      case "brace": { const c = this.eval(t[1]); if (!(c instanceof Cell)) fail("花括号下标只能用于元胞", "Brace indexing needs a cell array"); const at = this.where(c, t[2]); return c.d[at.list[0]]; }
      case "index": {
        if (t[1][0] === "name" && this.lookup(t[1][1]) === undefined) {
          const f = this.known[t[1][1]];
          if (!f) fail(`网页版没有函数 ${t[1][1]}`, `${t[1][1]} is not available in the web version`);
          return this.first(f(...t[2].map((x) => (x[0] === "name" && !this.lookup(x[1]) && x[1] in this.known && this.known[x[1]].length ? this.eval(x, "fun") : this.eval(x)))), want);
        }
        const v = this.eval(t[1]);
        if (v instanceof Fun) return this.first(v.call(...t[2].map((x) => this.eval(x))), want);
        const m = v instanceof Cell ? v : mat(v), at = this.where(m, t[2]);
        const d = at.list.map((i) => { if (!(i >= 0 && i < m.d.length)) fail("下标超出范围", "Index exceeds the array bounds"); return m.d[i]; });
        if (m instanceof Cell) return new Cell(at.r, at.c, d);
        if (typeof v === "string") return String.fromCharCode(...d);
        return slim(new Mat(at.r, at.c, d, m.bool));
      }
      default: return fail("不支持的语句", "Unsupported statement");
    }
  }
  first(v, want) { return Array.isArray(v) && !(want > 1) ? v[0] : v; }
  matrix(rows) {
    const done = rows.map((r) => {
      const parts = r.map((x) => this.eval(x));
      if (parts.some((p) => typeof p === "string")) return parts.map((p) => (typeof p === "string" ? p : String.fromCharCode(...mat(p).d))).join("");
      const m = parts.map(mat).filter((p) => p.d.length), h = m.length ? m[0].r : 0;
      if (m.some((p) => p.r !== h)) fail("方括号中各部分的行数不同", "Dimensions of the parts in [ ] are not consistent");
      return new Mat(h, m.reduce((a, p) => a + p.c, 0), m.flatMap((p) => p.d.map(Number)));
    });
    if (done.length === 1) return typeof done[0] === "string" ? done[0] : slim(done[0]);
    if (!done.length) return new Mat(0, 0, []);
    const c = done[0].c, h = done.reduce((a, m) => a + m.r, 0), out = new Mat(h, c);
    if (done.some((m) => m.c !== c)) fail("方括号中各行的列数不同", "Rows in [ ] must have the same length");
    let top = 0;
    for (const m of done) { for (let j = 0; j < c; j++) for (let i = 0; i < m.r; i++) out.d[j * h + top + i] = m.d[j * m.r + i]; top += m.r; }
    return slim(out);
  }
  where(m, args) {                // 下标 → 线性位置
    const one = (t, size) => {
      if (t[0] === "all") return Array.from({ length: size }, (_, i) => i);
      const fill = (x) => (Array.isArray(x) ? (x[0] === "end" ? ["num", size] : ["index", "brace"].includes(x[0]) ? x : x.map(fill)) : x);
      const v = this.eval(fill(t)), a = mat(v);
      return a.bool ? a.d.flatMap((x, i) => (x ? [i] : [])) : a.d.map((x) => { if (!(x >= 1) || x !== Math.floor(x)) fail("下标必须是正整数", "Indices must be positive integers"); return x - 1; });
    };
    if (args.length === 1) {
      const at = one(args[0], m.d.length);
      return args[0][0] === "all" || (m.c === 1 && m.r !== 1) ? { r: at.length, c: 1, list: at } : { r: 1, c: at.length, list: at };
    }
    const i = one(args[0], m.r), j = one(args[1], m.c);
    return { r: i.length, c: j.length, list: j.flatMap((c) => i.map((r) => c * m.r + r)), rows: i, cols: j };
  }
  assign(t, v) {
    if (v === undefined) fail("右边没有值", "The right-hand side has no value");
    if (t[0] === "name") {
      const own = this.sets && this.session?.index.par.has(t[1]) && isNum(v);
      if (own) { if (Object.hasOwn(this.session.override, t[1])) v = Number(this.session.override[t[1]]); this.session.free[t[1]] = Number(v); }
      this.space.set(t[1], v);    // 写在 verbatim 之外的赋值同时改变模型参数
      const s = this.session;
      if (this.sets && s?.index.par.has(t[1]) && isNum(v)) { s.param[s.index.par.get(t[1])] = Number(v); s.done = false; }
      return;
    }
    const base = () => { try { return this.eval(t[1]); } catch (e) { if (e instanceof Dyn.ModError) return undefined; throw e; } };
    if (t[0] === "field") {
      let s = base();
      if (!(s instanceof Struct)) { if (s?.live) fail("不能改写 oo_ 与 M_", "oo_ and M_ are read-only here"); s = new Struct(); }
      s.o[this.eval(t[2])] = v;
      return this.assign(t[1], s);
    }
    if (t[0] === "index" || t[0] === "brace") {
      const old = base(), cell = t[0] === "brace" || old instanceof Cell, src = old === undefined ? (cell ? new Cell(0, 0, []) : new Mat(0, 0, [])) : cell ? old : mat(old), at = this.where(src, t[2]);
      let { r, c } = src;
      if (at.rows) { r = Math.max(r, ...at.rows.map((x) => x + 1)); c = Math.max(c, ...at.cols.map((x) => x + 1)); }
      else { const top = Math.max(0, ...at.list.map((x) => x + 1)); if (top > r * c) { if (c === 1 && r > 1) r = top; else { r = 1; c = top; } } }
      const out = cell ? new Cell(r, c) : new Mat(r, c);
      for (let j = 0; j < src.c; j++) for (let i = 0; i < src.r; i++) out.d[j * r + i] = src.d[j * src.r + i];
      const put = t[0] === "brace" ? [v] : cell ? v.d : mat(v).d, places = at.rows ? at.cols.flatMap((x) => at.rows.map((y) => x * r + y)) : at.list;
      if (put.length !== 1 && put.length !== places.length) fail("赋值两边的元素个数不同", "The two sides of the assignment differ in size");
      places.forEach((p, i) => { out.d[p] = put.length === 1 ? put[0] : put[i]; });
      return this.assign(t[1], cell ? out : slim(out));
    }
    fail("等号左边不能赋值", "Cannot assign to the left-hand side");
  }
}

Dyn.Matlab = Matlab;
Dyn.Values = { Mat, Cell, Struct, Fun, mat, slim, row, column };
Dyn.listOf = (x) => Array.from(mat(x).d, Number);
Dyn.plainStruct = (s) => Object.fromEntries(Object.entries(s.o).filter(([, v]) => isNum(v) || v instanceof Mat).map(([k, v]) => [k, isNum(v) ? Number(v) : v.r > 1 && v.c > 1 ? { rows: v.r, columns: v.c, data: v.d.map(Number) } : v.d.map(Number)]));
if (typeof module !== "undefined") module.exports = Dyn;
})(typeof self !== "undefined" ? self.Dyn : globalThis.Dyn);

// 异质性家庭模型的网页求解：hank1_steady.m、hank2_steady.m 的 JavaScript 版本，以及 Dynare 7 的 heterogeneity_* 命令。
// 动态解法与 Dynare 相同：在每个网格点上线性化家庭方程，用“假消息”算法求家庭部门的雅可比矩阵（Auclert 等，2021），再与总量方程合并。
// 数组按（效率，流动资产，非流动资产）排列，最后一维变化最快。
(function (Dyn) {
"use strict";
const { fail, LA } = Dyn, { Mat, Struct, Fun, row } = Dyn.Values;

// ---------------- 两个稳态程序共用的部分 ----------------
function rouwenhorst(rho, sd, n) {
  const p = (1 + rho) / 2;
  let P = [[1]];
  for (let m = 2; m <= n; m++) {
    const Q = Array.from({ length: m }, () => new Array(m).fill(0));
    for (let i = 0; i < m - 1; i++) for (let j = 0; j < m - 1; j++) { Q[i][j] += p * P[i][j]; Q[i][j + 1] += (1 - p) * P[i][j]; Q[i + 1][j] += (1 - p) * P[i][j]; Q[i + 1][j + 1] += p * P[i][j]; }
    for (let i = 1; i < m - 1; i++) for (let j = 0; j < m; j++) Q[i][j] /= 2;
    P = Q;
  }
  const share = [1];
  for (let j = 1; j < n; j++) share.push((share[j - 1] * (n - j)) / j);
  const all = 2 ** (n - 1), e = Float64Array.from({ length: n }, (_, i) => Math.exp((-1 + (2 * i) / (n - 1)) * sd * Math.sqrt(n - 1)));
  const mean = e.reduce((a, x, i) => a + (x * share[i]) / all, 0);
  return { e: e.map((x) => x / mean), P: Float64Array.from(P.flat()) };
}
const dense = (top, n) => Float64Array.from({ length: n }, (_, i) => 0.25 * Math.pow((top + 0.25) / 0.25, i / (n - 1)) - 0.25);   // 靠近零处较密
const powers = (s) => (s === 2 ? { mu: (c) => 1 / (c * c), inv: (v) => 1 / Math.sqrt(v) } : { mu: (c) => Math.pow(c, -s), inv: (v) => Math.pow(v, -1 / s) });
function overChain(P, x, ne) {     // 对下一期效率取期望
  const k = x.length / ne, out = new Float64Array(x.length);
  for (let i = 0; i < ne; i++) for (let j = 0; j < ne; j++) { const p = P[i * ne + j], a = i * k, b = j * k; if (p) for (let m = 0; m < k; m++) out[a + m] += p * x[b + m]; }
  return out;
}
function locate(x, grid) {         // 所在区间与右端点的权重
  const n = grid.length, at = new Int32Array(x.length), w = new Float64Array(x.length);
  for (let k = 0; k < x.length; k++) {
    let lo = 0, hi = n - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (x[k] >= grid[m]) lo = m; else hi = m; }
    at[k] = lo; w[k] = (x[k] - grid[lo]) / (grid[lo + 1] - grid[lo]);
  }
  return { at, w };
}
class Lottery {                    // 直方图法：资产选择按权重分到相邻节点
  constructor(ne, grids, choices) {
    this.ne = ne; this.k = grids.reduce((a, g) => a * g.length, 1); this.n = ne * this.k; this.dims = grids.length;
    this.places = grids.map((g, d) => locate(choices[d], g));
    this.strides = grids.map((_, d) => grids.slice(d + 1).reduce((a, g) => a * g.length, 1));
    this.gaps = grids.map((g, d) => Float64Array.from(this.places[d].at, (i) => 1 / (g[i + 1] - g[i])));
    const c = (this.corners = 1 << this.dims), N = this.n;
    this.to = new Int32Array(N * c); this.weight = new Float64Array(N * c); this.slope = Array.from({ length: this.dims }, () => new Float64Array(N * c));
    for (let e = 0, g = 0; e < ne; e++) for (let m = 0; m < this.k; m++, g++) for (let q = 0; q < c; q++) {
      let to = e * this.k, w = 1;
      const part = [], change = [];
      for (let d = 0; d < this.dims; d++) { const up = (q >> d) & 1, p = this.places[d]; to += (p.at[g] + up) * this.strides[d]; part.push(up ? p.w[g] : 1 - p.w[g]); change.push(up ? this.gaps[d][g] : -this.gaps[d][g]); w *= part[d]; }
      this.to[g * c + q] = to; this.weight[g * c + q] = w;
      for (let d = 0; d < this.dims; d++) this.slope[d][g * c + q] = part.reduce((a, x, k) => a * (k === d ? change[k] : x), 1);
    }
  }
  push(D) { const { to, weight, corners: c, n } = this, out = new Float64Array(n); for (let g = 0, k = 0; g < n; g++) { const d = D[g]; for (let q = 0; q < c; q++, k++) out[to[k]] += d * weight[k]; } return out; }
  pull(x) { const { to, weight, corners: c, n } = this, out = new Float64Array(n); for (let g = 0, k = 0; g < n; g++) { let s = 0; for (let q = 0; q < c; q++, k++) s += x[to[k]] * weight[k]; out[g] = s; } return out; }
}
const turned = (P, ne) => LA.transpose(P, ne, ne);
function stationary(lottery, P, start) {
  const back = turned(P, lottery.ne);
  let D = start;
  for (let it = 0; it < 200000; it++) {
    const next = overChain(back, lottery.push(D), lottery.ne);
    let gap = 0;
    if (it % 20 === 0) for (let i = 0; i < next.length; i++) gap = Math.max(gap, Math.abs(next[i] - D[i]));
    D = next;
    if (it % 20 === 0 && gap < 1e-16) break;
  }
  const sum = D.reduce((a, b) => a + b, 0);
  return D.map((x) => x / sum);
}
const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
function secant(first, assets) {   // 对 log(1-贴现因子×回报) 用割线法，使资产总量的对数差为零
  let [a, b] = first, fa = NaN;
  for (let it = 1; it <= 40; it++) {
    const fb = assets(b, it);
    if (!Number.isFinite(fb)) break;
    if (Math.abs(fb) < 1e-9 && it > 3) return;
    const step = it === 1 ? 0.6 * fb : (-fb * (b - a)) / (fb - fa);
    [a, b, fa] = [b, b + Math.max(Math.min(step, 0.5), -0.5), fb];
  }
  fail("家庭贴现因子没有收敛，请检查收入风险与资产目标", "The household discount factor did not converge; check income risk and the wealth target");
}
function aggregates(p) {
  const R = 1 / p.beta, mc = (p.eps - 1) / p.eps, n = p.nss, rk = R - 1 + p.delta, k = n * Math.pow((p.alpha * mc) / rk, 1 / (1 - p.alpha)), y = Math.pow(k, p.alpha) * Math.pow(n, 1 - p.alpha);
  const x = p.delta * k, g = p.gy * y, w = ((1 - p.alpha) * mc * y) / n, d = y - w * n - x, W = p.wy * y, share = (W * (R - 1)) / d;
  return { R, mc, n, rk, k, y, x, g, c: y - x - g, w, d, W, share, Z: w * n - g + (1 - share) * d };
}
function common(p, s, lamu) {      // 两个模型相同的总量稳态与反推的参数
  const { R, mc, n, rk, k, y, x, g, w, d, W, share, Z } = s, chi = (((p.epsw - 1) / p.epsw) * lamu * w) / Math.pow(n, p.phi);
  return {
    par: { share, betah: s.betah, rnss: R, yss: y, gss: g, tss: g, chi },
    agg: { y, x, n, nd: n, k, w, rk, rr: R, rn: R, a: 0, g, z: 0, q: 1, mc, infl: 1, pstar: 1, dp: 1, f1: y / (1 - p.theta / R), f2: (mc * y) / (1 - p.theta / R), piw: 1, wstar: 1, dw: 1,
      h1: (lamu * w * n) / (1 - p.beta * p.thetaw), h2: (chi * Math.pow(n, 1 + p.phi)) / (1 - p.beta * p.thetaw), lamu, d, v: W, ra: R, inc: Z, b: 0, t: g, tr: 0 },
  };
}
const kept = new Map();            // 稳态用到的参数没有变时不重复计算，只改货币政策等参数时就快得多
const needed = ["alpha", "beta", "chi0", "chi1", "delta", "eps", "epsw", "gy", "nss", "phi", "rhoe", "sde", "sigma", "theta", "thetaw", "wy", "xib"];
const remember = (name, given, make) => { const key = name + JSON.stringify(needed.map((v) => given.o[v] ?? null)); if (!kept.has(key)) { if (kept.size > 4) kept.clear(); kept.set(key, make(Object.fromEntries(Object.entries(given.o).map(([k, v]) => [k, Number(v)])))); } return kept.get(key); };

// ---------------- 一资产模型 ----------------
function oneAsset(p) {
  const s = aggregates(p), { R, Z, W } = s, ne = 7, na = 200, { e, P } = rouwenhorst(p.rhoe, p.sde, ne), N = ne * na, f = powers(p.sigma);
  const a = dense(Math.max(150, (40 * W) / Z), na).map((x) => Z * x), cash = new Float64Array(N);
  let V = new Float64Array(N), ends, ai = new Float64Array(N), ci = new Float64Array(N), D = new Float64Array(N).fill(1 / N), lottery;
  for (let i = 0; i < ne; i++) for (let j = 0; j < na; j++) { cash[i * na + j] = R * a[j] + Z * e[i]; V[i * na + j] = R * f.mu(0.1 * R * a[j] + 0.5 * Z * e[i]); }
  const save = (ends, extra, out) => {   // 由期末资产对应的手头现金反求储蓄；手头现金递增，指针只需前移
    for (let i = 0; i < ne; i++) {
      const at = i * na, last = ends[at + na - 1];
      for (let j = 0, k = 0; j < na; j++) {
        const x = Math.min(cash[at + j] + extra, last);
        if (x <= ends[at]) { out[at + j] = 0; continue; }
        while (k < na - 2 && ends[at + k + 1] < x) k++;
        out[at + j] = a[k] + ((a[k + 1] - a[k]) * (x - ends[at + k])) / (ends[at + k + 1] - ends[at + k]);
      }
    }
    return out;
  };
  secant([Math.log(0.012), Math.log(0.011)], (x, round) => {
    s.betah = (1 - Math.exp(x)) / R;
    const tol = round < 4 ? 1e-8 : 1e-11;
    for (let it = 1, before = NaN; it <= 20000; it++) {
      ends = overChain(P, V, ne);
      for (let i = 0; i < ne; i++) for (let j = 0; j < na; j++) ends[i * na + j] = f.inv(s.betah * ends[i * na + j]) + a[j];
      save(ends, 0, ai);
      const step = new Float64Array(N); let gap = 0;
      for (let g = 0; g < N; g++) { ci[g] = cash[g] - ai[g]; step[g] = Math.log((R * f.mu(ci[g])) / V[g]); gap = Math.max(gap, Math.abs(step[g])); }
      let jump = 0;
      if (it % 25 === 0 && gap > 10 * tol) { jump = Math.min(gap / before, 0.995); jump /= 1 - jump; }
      for (let g = 0; g < N; g++) V[g] *= Math.exp(step[g] * (1 + jump));
      before = gap;
      if (gap < tol) break;
      if (!Number.isFinite(gap)) return NaN;
    }
    lottery = new Lottery(ne, [a], [ai]); D = stationary(lottery, P, D);
    return Math.log(dot(D, ai) / W);
  });
  const mui = ci.map((c, g) => e[(g / na) | 0] * f.mu(c)), lamu = dot(D, mui), dm = 1e-6 * Z, more = save(ends, dm, new Float64Array(N)), mpc = ci.map((c, g) => (cash[g] + dm - more[g] - c) / dm);
  const { par, agg } = common(p, s, lamu);
  Object.assign(agg, { c: s.c, atot: W });
  const bound = ai.reduce((x, v, g) => x + (v <= 1e-12 ? D[g] : 0), 0);
  return { par, agg, note: `beta_h = ${s.betah.toFixed(6)}, A/Y = ${(W / s.y).toFixed(2)}, MPC = ${dot(D, mpc).toFixed(3)}, constrained = ${(100 * bound).toFixed(1)}%`,
    house: { e, P, states: ["ai"], grids: [a], values: { ci, ai, Va: V, mui }, D, lottery, mpc, unit: s.y } };
}

// ---------------- 两资产模型 ----------------
function twoAsset(p) {
  const s = aggregates(p), { R, Z, W } = s, Rb = R - p.xib, ne = 3, nb = 40, na = 50, { e, P } = rouwenhorst(p.rhoe, p.sde, ne), N = ne * nb * na, f = powers(p.sigma), { chi1, chi0 } = p;
  const gb = dense(Math.max(50, (4 * W) / Z), nb), ga = dense(Math.max(400, (120 * W) / Z), na), gm = dense(1, 40).reverse();
  const room = ga.map((x) => R * x + chi0), marg = new Float64Array(na * na), zeros = new Float64Array(gm.length), ones = new Float64Array(nb).fill(1);
  for (let j = 0; j < na; j++) for (let k = 0; k < na; k++) marg[j * na + k] = (chi1 * (ga[j] - R * ga[k])) / room[k];     // 调整 a 的边际成本：下期 a 为行，本期 a 为列
  const V = { a: new Float64Array(N), b: new Float64Array(N) };
  for (let g = 0; g < N; g++) { const A = ga[g % na], B = gb[((g / na) | 0) % nb]; V.a[g] = 1 / (0.6 + 1.1 * B + A); V.b[g] = 1 / (0.5 + B + 1.2 * A); }

  // 由“边际价值之比 = 1 + 边际调整成本”求下期 a，再求消费与本期 b
  const invert = (ratio, Wb, scale, next, gift, nn) => {
    const a1 = new Float64Array(ne * nn * na), b0 = new Float64Array(ne * nn * na);
    for (let i = 0; i < ne; i++) for (let j = 0; j < nn; j++) {
      const at = (i * nn + j) * na;
      for (let k = 0, m = 0; k < na; k++) {
        while (m < na - 2 && ratio[at + m + 1] - 1 - marg[(m + 1) * na + k] > 0) m++;
        const lo = ratio[at + m] - 1 - marg[m * na + k], hi = ratio[at + m + 1] - 1 - marg[(m + 1) * na + k], w = Math.min(Math.max(lo / (lo - hi), 0), 1);
        const x = (1 - w) * ga[m] + w * ga[m + 1], z = (x - R * ga[k]) / room[k];
        a1[at + k] = x;
        b0[at + k] = (f.inv(scale[j] * ((1 - w) * Wb[at + m] + w * Wb[at + m + 1])) + x + (chi1 / 2) * z * z * room[k] + next[j] - e[i] - R * ga[k] - gift) / Rb;
      }
    }
    return [a1, b0];
  };
  const step = (V, betah, gift) => {     // 向后一步：返回新的边际价值与各项选择
    const Wa = overChain(P, V.a, ne).map((x) => betah * x), Wb = overChain(P, V.b, ne).map((x) => betah * x), nm = gm.length;
    const [a1, b1] = invert(Wa.map((x, g) => x / Wb[g]), Wb, ones, gb, gift, nb);
    const rm = new Float64Array(ne * nm * na), wm = new Float64Array(ne * nm * na), scale = gm.map((m) => 1 + m);
    for (let i = 0; i < ne; i++) for (let j = 0; j < nm; j++) for (let k = 0; k < na; k++) { const g = i * nb * na + k, h = (i * nm + j) * na + k; rm[h] = Wa[g] / Wb[g] / scale[j]; wm[h] = Wb[g]; }
    const [a0, b0] = invert(rm, wm, scale, zeros, gift, nm);
    const out = { c: new Float64Array(N), a: new Float64Array(N), b: new Float64Array(N), fee: new Float64Array(N), Va: new Float64Array(N), Vb: new Float64Array(N) };
    for (let i = 0; i < ne; i++) for (let k = 0; k < na; k++) for (let j = 0, m = 0, h = 0; j < nb; j++) {
      const g = (i * nb + j) * na + k, x = gb[j], A = ga[k];
      const place = (b, q, n) => { while (q < n - 2 && b[(i * n + q + 1) * na + k] <= x + 1e-15) q++; return q; };
      const at = (v, n, q, w) => (1 - w) * v[(i * n + q) * na + k] + w * v[(i * n + q + 1) * na + k];
      const weight = (b, n, q) => { const l = b[(i * n + q) * na + k]; return Math.min(Math.max((x - l) / (b[(i * n + q + 1) * na + k] - l), 0), 1); };
      m = place(b1, m, nb);
      const w = weight(b1, nb, m);
      let bi = (1 - w) * gb[m] + w * gb[m + 1], ai = at(a1, nb, m, w);
      if (bi <= 0) { h = place(b0, h, nm); bi = 0; ai = at(a0, nm, h, weight(b0, nm, h)); }
      const z = (ai - R * A) / room[k], fee = (chi1 / 2) * z * z * room[k], c = e[i] + Rb * x + R * A + gift - bi - ai - fee, u = f.mu(c);
      out.c[g] = c; out.a[g] = ai; out.b[g] = bi; out.fee[g] = fee; out.Va[g] = (R + R * chi1 * (z + (z * z) / 2)) * u; out.Vb[g] = Rb * u;
    }
    return out;
  };
  let now, D = new Float64Array(N), lottery;
  for (let i = 0; i < ne; i++) D[i * nb * na] = 1 / ne;
  secant([Math.log(0.015), Math.log(0.0145)], (x, round) => {
    s.betah = (1 - Math.exp(x)) / R;
    const tol = round < 4 ? 1e-7 : 1e-10;
    for (let it = 1, before = NaN; it <= 20000; it++) {
      now = step(V, s.betah, 0);
      let gap = 0, jump = 0;
      for (let g = 0; g < N; g++) gap = Math.max(gap, Math.abs(Math.log(now.Va[g] / V.a[g])), Math.abs(Math.log(now.Vb[g] / V.b[g])));
      if (it % 40 === 0 && gap > 10 * tol) { jump = Math.min(gap / before, 0.98); jump /= 1 - jump; }
      if (jump) for (let g = 0; g < N; g++) { V.a[g] *= Math.pow(now.Va[g] / V.a[g], 1 + jump); V.b[g] *= Math.pow(now.Vb[g] / V.b[g], 1 + jump); }
      else { V.a.set(now.Va); V.b.set(now.Vb); }
      before = gap;
      if (gap < tol) break;
      if (!Number.isFinite(gap)) return NaN;
    }
    lottery = new Lottery(ne, [gb, ga], [now.b, now.a]); D = stationary(lottery, P, D);
    return Math.log((dot(D, now.a) + dot(D, now.b)) / (W / Z));
  });
  const dm = 1e-6, after = step(V, s.betah, dm), mpc = now.c.map((c, g) => (after.c[g] - c) / dm);
  const kind = now.b.map((b, g) => (b > 1e-9 ? 2 : ga[g % na] > 0.01 ? 1 : 0)), share = [0, 0, 0], spend = [0, 0, 0];
  for (let g = 0; g < N; g++) { share[kind[g]] += D[g]; spend[kind[g]] += D[g] * mpc[g]; }
  const mean = spend.map((x, i) => x / share[i]), liq = Z * dot(D, now.b), cost = Z * dot(D, now.fee), C = Z * dot(D, now.c), ci = now.c.map((c) => Z * c), u = ci.map(f.mu), mui = u.map((x, g) => x * e[(g / (nb * na)) | 0]), lamu = dot(D, mui);
  const { par, agg } = common(p, s, lamu), scaled = (x) => x.map((v) => Z * v);
  par.piv = chi0 * Z;
  Object.assign(agg, { c: C, rb: Rb, liq, cost, atot: W - liq });
  const respond = (flow) => {      // 各类家庭对预先公布的一串额外收入的消费反应
    const T = flow.length, plan = new Array(T), back = turned(P, ne);
    let W2 = V;
    for (let t = T - 1; t >= 0; t--) { plan[t] = step(W2, s.betah, Math.max(flow[t], 1e-12)); W2 = { a: plan[t].Va, b: plan[t].Vb }; }
    const moves = plan.map((q) => new Lottery(ne, [gb, ga], [q.b, q.a])), out = [];
    for (let j = 0; j < 3; j++) {
      let H = D.map((x, g) => (kind[g] === j ? x / share[j] : 0)), G = H;
      out.push(plan.map((q, t) => { const v = dot(G, q.c) - dot(H, now.c); G = overChain(back, moves[t].push(G), ne); H = overChain(back, lottery.push(H), ne); return v; }));
    }
    return out;
  };
  const line = (x) => `poor HtM ${x[0].toFixed(3)}, wealthy HtM ${x[1].toFixed(3)}, others ${x[2].toFixed(3)}`;
  return { par, agg, share, mpc: mean, respond, Z,
    note: `beta_h = ${s.betah.toFixed(6)}, B/Y = ${(liq / s.y).toFixed(3)}, A/Y = ${((W - liq) / s.y).toFixed(2)}, MPC = ${dot(D, mpc).toFixed(3)}\nshare  ${line(share)}\nMPC    ${line(mean)}`,
    house: { e, P, states: ["bi", "ai"], grids: [scaled(gb), scaled(ga)], D, lottery: new Lottery(ne, [scaled(gb), scaled(ga)], [scaled(now.b), scaled(now.a)]), mpc, unit: s.y,
      values: { ci, ai: scaled(now.a), bi: scaled(now.b), feei: scaled(now.fee), Va: ci.map((_, g) => (now.Va[g] / f.mu(now.c[g])) * u[g]), Vb: u.map((x) => Rb * x), mui } } };
}

const packed = (r) => { const ss = new Struct({ agg: new Struct(r.agg) }); ss.house = r.house; ss.note = r.note; return ss; };
Dyn.extra.hank1_steady = (given) => { const r = remember("1", given, oneAsset); return [packed(r), new Struct(r.par)]; };
Dyn.extra.hank2_steady = (given) => {
  const r = remember("2", given, twoAsset);
  const more = new Struct({ Z: r.Z, share: row(r.share), mpc: row(r.mpc), respond: new Fun((flow) => { const m = r.respond(flow.d.map(Number)), T = m[0].length, out = new Mat(3, T); m.forEach((x, i) => x.forEach((v, t) => { out.d[t * 3 + i] = v; })); return out; }) });
  return [packed(r), new Struct(r.par), more];
};

// ---------------- heterogeneity_* 命令 ----------------
Dyn.heterogeneity = (s, step, where) => {
  if (step.kind === "heterogeneity_load_steady_state") return load(s, step, where);
  if (!s.house) fail(`${where}：请先用 heterogeneity_load_steady_state 载入稳态`, `${where}: load a steady state with heterogeneity_load_steady_state first`);
  if (step.kind === "heterogeneity_solve") { s.note("household"); s.het = solve(s, Number(step.options.truncation_horizon || 300)); return undefined; }
  if (step.kind === "heterogeneity_simulate") return simulate(s, step, where);
  return fail(`${where}：网页版不支持 ${step.kind}`, `${where}: ${step.kind} is not available in the web version`);
};

function load(s, step, where) {
  const ss = s.matlab.lookup(step.options.variable), m = s.model;
  if (!ss?.house) fail(`${where}：没有找到稳态 ${step.options.variable}`, `${where}: steady state ${step.options.variable} not found`);
  if (ss.note) s.result.log.push(...ss.note.split("\n"));
  m.endo.forEach((v, i) => { if (!(v in ss.o.agg.o)) fail(`${where}：稳态中没有 ${v}`, `${where}: ${v} is missing from the steady state`); s.steady[i] = ss.o.agg.o[v]; });
  s.house = ss.house;
  s.sumSteady = Float64Array.from(s.sums, (v) => dot(ss.house.D, ss.house.values[v]));
  const z = s.fill(new Float64Array(s.at.size)), n = s.n;
  for (let l = 0; l < 3; l++) z.set(s.steady, l * n);
  z.set(s.sumSteady, s.at.sum);
  const gap = s.tapes.map((t, i) => [Math.abs(t.run(z)), m.equations[i].name]).sort((a, b) => b[0] - a[0]);
  const limit = Number(step.options.tolf || 1e-6);
  if (!(gap[0][0] <= limit)) fail(`${where}：总量方程的稳态残差过大：${gap.filter((g) => !(g[0] <= limit)).slice(0, 4).map((g) => `${g[1]}（${g[0].toExponential(1)}）`).join("、")}`, `${where}: residuals of the aggregate equations are too large: ${gap.filter((g) => !(g[0] <= limit)).slice(0, 4).map((g) => `${g[1]} (${g[0].toExponential(1)})`).join(", ")}`);
  s.done = true;
  const h = s.house, grid = h.grids[h.grids.length - 1], k = grid.length, wealth = new Float64Array(k), mpc = new Float64Array(k);
  h.D.forEach((d, g) => { wealth[g % k] += d; mpc[g % k] += d * h.mpc[g]; });
  s.result.households = { grid: Array.from(grid, (x) => x / h.unit), mass: Array.from(wealth), mpc: Array.from(mpc, (x, i) => (wealth[i] > 1e-12 ? x / wealth[i] : null)) };
}

function solve(s, T) {
  const m = s.model, h = s.house, own_par = JSON.stringify(m.hetEquations.map((e) => [e.tree, e.bound])), par0 = m.params.filter((v) => new RegExp(`\\b${v}\\b`).test(own_par)).map((v) => s.param[s.index.par.get(v)]), key = JSON.stringify([T, own_par, par0, s.sums]);
  if (h.solved?.key === key) return h.solved;
  const { D, P, lottery } = h, ne = h.e.length, N = D.length, K = N / ne, own = m.hetEndo, nh = own.length, { endo, exo, par } = s.index;
  if (m.hetEquations.length !== nh) fail(`家庭方程 ${m.hetEquations.length} 个，个体变量 ${nh} 个，两者应当相等`, `There are ${m.hetEquations.length} household equations and ${nh} household variables; the numbers must agree`);
  // 自变量：当期、滞后、超前的个体变量，个体效率，总量，参数
  const inputs = [], base = 3 * nh + 1, slotOf = (e) => {
    const slot = (v, lead) => {
      const i = own.indexOf(v);
      if (i >= 0) return (lead === 0 ? 0 : lead < 0 ? nh : 2 * nh) + i;
      if (m.hetExo.includes(v)) return 3 * nh;
      if (par.has(v)) return base + 100 + par.get(v);
      if (!endo.has(v) && !exo.has(v)) fail(`${e.where}：没有声明 ${v}`, `${e.where}: ${v} is not declared`);
      if (lead !== 0) fail(`${e.where}：网页版的家庭方程只能含当期的总量变量`, `${e.where}: only current aggregate variables are supported in household equations`);
      let k = inputs.indexOf(v);
      if (k < 0) k = inputs.push(v) - 1;
      return base + k;
    };
    slot.active = base + 100;
    return slot;
  };
  const tapes = m.hetEquations.map((e) => new Dyn.Tape(m.unfold(e.tree), slotOf(e))), nu = inputs.length;
  const z = new Float64Array(base + 100 + s.param.length);
  z.set(s.param, base + 100);
  inputs.forEach((v, k) => { z[base + k] = endo.has(v) ? s.steady[endo.get(v)] : 0; });
  const states = h.states.map((v) => own.indexOf(v)), values = own.map((v) => h.values[v]);
  if (values.some((v) => !v)) fail(`稳态程序没有给出 ${own.filter((v) => !h.values[v]).join("、")}`, `The steady-state program does not provide ${own.filter((v) => !h.values[v]).join(", ")}`);
  const bounds = m.hetEquations.map((e) => (e.bound ? own.indexOf(e.bound[0]) : -1));
  // 下期个体变量的期望，及其对期末资产的导数
  const slopes = values.map((v) => { const x = overChain(P, v, ne); return { mean: lottery.pull(x), by: lottery.slope.map((w) => { const out = new Float64Array(N); for (let g = 0, k = 0; g < N; g++) { let a = 0; for (let q = 0; q < lottery.corners; q++, k++) a += x[lottery.to[k]] * w[k]; out[g] = a; } return out; }) }; });
  const used = new Set();
  const F0 = new Float64Array(nh * nh), F1 = new Float64Array(nh * nh), FU = new Float64Array(nh * nu), leads = [];
  const ahead = [], direct = [];   // 每个节点：对下期期望的反应、对本期总量的反应
  const strides = lottery.strides;
  for (let pass = 0; pass < 2; pass++) for (let g = 0; g < N; g++) {
    if (pass === 0 && g) break;    // 第一遍只找出哪些变量带超前项
    const e = (g / K) | 0;
    own.forEach((_, i) => { z[i] = values[i][g]; z[nh + i] = 0; z[2 * nh + i] = slopes[i].mean[g]; });
    states.forEach((i, d) => { z[nh + i] = h.grids[d][((g % K) / strides[d] | 0) % h.grids[d].length]; });
    z[3 * nh] = h.e[e];
    F0.fill(0); F1.fill(0); FU.fill(0);
    tapes.forEach((t, r) => {
      const v = t.run(z), b = bounds[r];
      t.grad((k, x) => { if (k < nh) F0[r * nh + k] += x; else if (k >= 2 * nh && k < 3 * nh) { F1[r * nh + k - 2 * nh] += x; used.add(k - 2 * nh); } else if (k >= base) FU[r * nu + k - base] += x; });
      if (b >= 0 && pass && z[b] < v) { for (let k = 0; k < nh; k++) { F0[r * nh + k] = k === b ? 1 : 0; F1[r * nh + k] = 0; } for (let k = 0; k < nu; k++) FU[r * nu + k] = 0; }   // 约束起作用
    });
    if (!pass) { leads.push(...used); continue; }
    for (let r = 0; r < nh; r++) for (const l of leads) { const x = F1[r * nh + l]; if (x) states.forEach((i, d) => { F0[r * nh + i] += x * slopes[l].by[d][g]; }); }
    const right = new Float64Array(nh * (leads.length + nu)), w = leads.length + nu;
    for (let r = 0; r < nh; r++) { leads.forEach((l, k) => { right[r * w + k] = -F1[r * nh + l]; }); for (let k = 0; k < nu; k++) right[r * w + leads.length + k] = -FU[r * nu + k]; }
    const x = LA.solve(F0, right, nh, w);
    if (!x) fail("某个网格点上的家庭方程无法求解，请检查家庭方程", "The household equations cannot be solved at one of the grid points; check them");
    ahead.push(x);
  }
  const nl = leads.length, w = nl + nu, outs = s.sums.map((v) => own.indexOf(v)), no = outs.length;
  // 向后迭代：第 j 步是 j 期之后的总量变动对当期选择的作用
  let lead = Array.from({ length: nl * nu }, () => new Float64Array(N));
  const instant = Array.from({ length: no * nu }, () => new Float64Array(T)), news = [];
  for (let j = 0; j < T; j++) {
    const expect = j ? lead.map((x) => lottery.pull(overChain(P, x, ne))) : null, next = lead.map(() => new Float64Array(N)), moved = Array.from({ length: nu }, () => new Float64Array(N));
    for (let u = 0; u < nu; u++) {
      const act = (i, g) => { const x = ahead[g]; if (!j) return x[i * w + nl + u]; let v = 0; for (let l = 0; l < nl; l++) v += x[i * w + l] * expect[l * nu + u][g]; return v; };
      for (let l = 0; l < nl; l++) { const to = next[l * nu + u], i = leads[l]; for (let g = 0; g < N; g++) to[g] = act(i, g); }
      for (let o = 0; o < no; o++) { let v = 0; const i = outs[o]; for (let g = 0; g < N; g++) v += D[g] * act(i, g); instant[o * nu + u][j] = v; }
      const to = moved[u], c = lottery.corners;
      states.forEach((i, d) => { const sl = lottery.slope[d]; for (let g = 0; g < N; g++) { const v = D[g] * act(i, g); if (v) for (let q = 0; q < c; q++) to[lottery.to[g * c + q]] += v * sl[g * c + q]; } });
    }
    lead = next; news.push(moved);
  }
  // 期望策略：t 期之后的平均选择。这些向量近似张成一个低维空间，先求正交基，可省去大部分内积
  const basis = [], coef = [];
  for (let o = 0; o < no; o++) {
    let x = overChain(P, values[outs[o]], ne), size = 0;
    const rows = [];
    for (let t = 0; t < T - 1; t++) {
      if (t) x = overChain(P, lottery.pull(x), ne);
      let mean = 0; for (let g = 0; g < N; g++) mean += x[g]; mean /= N;
      const r = new Float64Array(N); for (let g = 0; g < N; g++) r[g] = x[g] - mean;
      x = r.slice();
      if (!t) size = Math.sqrt(dot(r, r)) || 1;
      const c = new Float64Array(basis.length + 1);
      let b = 0;
      for (; b + 4 <= basis.length; b += 4) {      // 四个一组投影，省去重复读写内存
        const p = basis[b], q = basis[b + 1], u = basis[b + 2], w = basis[b + 3];
        let c0 = 0, c1 = 0, c2 = 0, c3 = 0;
        for (let g = 0; g < N; g++) { const v = r[g]; c0 += p[g] * v; c1 += q[g] * v; c2 += u[g] * v; c3 += w[g] * v; }
        for (let g = 0; g < N; g++) r[g] -= c0 * p[g] + c1 * q[g] + c2 * u[g] + c3 * w[g];
        c[b] = c0; c[b + 1] = c1; c[b + 2] = c2; c[b + 3] = c3;
      }
      for (; b < basis.length; b++) { const q = basis[b], v = dot(q, r); c[b] = v; for (let g = 0; g < N; g++) r[g] -= v * q[g]; }
      const rest = Math.sqrt(dot(r, r));
      if (rest > 1e-9 * size) { c[basis.length] = rest; basis.push(r.map((v) => v / rest)); }
      rows.push(c);
    }
    coef.push(rows);
  }
  const J = [];                    // J[o][u] 为 T×T：第 t 期的总量对第 j 期总量变动的反应
  const inner = news.map((moved) => moved.map((x) => {
    const out = new Float64Array(basis.length); let b = 0;
    for (; b + 4 <= basis.length; b += 4) {
      const p = basis[b], q = basis[b + 1], u = basis[b + 2], w = basis[b + 3];
      let c0 = 0, c1 = 0, c2 = 0, c3 = 0;
      for (let g = 0; g < N; g++) { const v = x[g]; if (v !== 0) { c0 += p[g] * v; c1 += q[g] * v; c2 += u[g] * v; c3 += w[g] * v; } }
      out[b] = c0; out[b + 1] = c1; out[b + 2] = c2; out[b + 3] = c3;
    }
    for (; b < basis.length; b++) out[b] = dot(basis[b], x);
    return out;
  }));
  for (let o = 0; o < no; o++) for (let u = 0; u < nu; u++) {
    const A = new Float64Array(T * T);
    A.set(instant[o * nu + u], 0);
    for (let t = 1; t < T; t++) { const c = coef[o][t - 1]; for (let j = 0; j < T; j++) { const y = inner[j][u]; let v = 0; for (let b = 0; b < c.length && b < y.length; b++) v += c[b] * y[b]; A[t * T + j] = v + (j ? A[(t - 1) * T + j - 1] : 0); } }
    J.push(A);
  }
  return (h.solved = { key, T, J, inputs, no, nu, rank: basis.length });
}

// 若把家庭总和当作外生路径，剩下的总量方程没有唯一解。因此先用一个简单的前瞻方程代替家庭部门：
//   O_t = κ·O_{t+1} + A·U_t + B·U_{t+1}
// A、B 取自家庭部门的雅可比矩阵。代替后的模型用一阶解法求解，家庭部门与它的差额 rest 再精确补上，因此 κ 的取值不影响结果。
function proxy(s) {
  const { T, J, inputs, no, nu } = s.het, { n, q } = s, jac = s.jacobian(), N = n + no, mid = 40, row = inputs.map((v) => s.index.endo.get(v) ?? -1);
  let problem;
  for (const kappa of [0.95, 0.9, 0.98, 0.8, 0.6, 0]) {
    const big = { lag: new Float64Array(N * N), now: new Float64Array(N * N), lead: new Float64Array(N * N), exo: new Float64Array(N * q) }, rest = [];
    for (let i = 0; i < n; i++) {
      for (const k of ["lag", "now", "lead"]) big[k].set(jac[k].subarray(i * n, (i + 1) * n), i * N);
      big.now.set(jac.sum.subarray(i * no, (i + 1) * no), i * N + n); big.exo.set(jac.exo.subarray(i * q, (i + 1) * q), i * q);
    }
    for (let o = 0; o < no; o++) {
      const r = n + o;
      big.now[r * N + r] = 1; big.lead[r * N + r] = -kappa;
      for (let u = 0; u < nu; u++) {
        const X = J[o * nu + u], at = (t, j) => X[t * T + j], a = row[u] < 0 ? 0 : at(mid, mid) - kappa * at(mid + 1, mid), b = row[u] < 0 ? 0 : at(mid, mid + 1) - kappa * at(mid + 1, mid + 1), left = X.slice();
        if (row[u] >= 0) { big.now[r * N + row[u]] -= a; big.lead[r * N + row[u]] -= b; }
        for (let t = 0; t < T; t++) for (let j = t, w = a; j < T; j++) { left[t * T + j] -= w; w = j === t ? kappa * w + b : kappa * w; }
        rest.push(left);
      }
    }
    try {
      const { G, H, M, p, F } = s.decision(big, N), add = new Float64Array(N * no);
      add.set(jac.sum);
      return { G, H, F, n: N, rest, S: LA.back(M, p, add, N, no).map((x) => -x) };
    } catch (e) { problem = problem || e; }
  }
  throw problem;
}

function simulate(s, step, where) {
  const { T, inputs, no, nu } = s.het, { q, model: m } = s, H0 = Number(step.options.irf || 40), list = step.list.length ? step.list : m.endo;
  const pick = list.map((v) => { if (!s.index.endo.has(v)) fail(`${where}：${v} 不是内生变量`, `${where}: ${v} is not endogenous`); return s.index.endo.get(v); });
  s.note("linear");
  const { G, H, S, F, n, rest } = proxy(s), row = inputs.map((v) => s.index.endo.get(v) ?? -1);
  // 总量对第 j 期家庭总和变动的反应 X[t][j] = X[t-1][j-1] + G^t F^j S
  const fwd = Array.from({ length: no }, (_, o) => { let x = Float64Array.from({ length: n }, (_, i) => S[i * no + o]); const out = [x]; for (let j = 1; j < T; j++) { x = LA.mul(F, x, n, n, 1); out.push(x); } return out; });
  const free = [], A = [];         // 会对个体变量之和作出反应的总量
  for (let u = 0; u < nu; u++) {
    if (row[u] < 0) continue;
    let g = new Float64Array(n); g[row[u]] = 1;
    const back = [g]; for (let t = 1; t < T; t++) { g = LA.mul(g, G, 1, n, n); back.push(g); }
    const parts = fwd.map((f) => { const X = new Float64Array(T * T); for (let t = 0; t < T; t++) for (let j = 0; j < T; j++) X[t * T + j] = dot(back[t], f[j]) + (t && j ? X[(t - 1) * T + j - 1] : 0); return X; });
    if (parts.some((X) => LA.norm(X) > 1e-13)) { free.push(u); A.push(parts); }
  }
  const k = free.length, size = k * T, B = LA.eye(size), use = Array.from({ length: no }, (_, o) => o).filter((o) => A.some((r) => LA.norm(r[o]) > 1e-13));
  for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) for (const o of use) { const C = LA.mul(A[a][o], rest[o * nu + free[b]], T, T, T); for (let t = 0; t < T; t++) for (let j = 0; j < T; j++) B[(a * T + t) * size + b * T + j] -= C[t * T + j]; }
  const lu = B, piv = LA.lu(lu, size);
  if (!piv) fail("家庭部门与总量方程合并后无法求解", "The combined system of households and aggregates cannot be solved");
  m.exo.forEach((name, e) => {
    if (!(s.variance[e] > 0)) return;
    const scale = Math.sqrt(s.variance[e]);
    let x = Float64Array.from({ length: n }, (_, i) => H[i * q + e] * scale);
    const own = []; for (let t = 0; t < T; t++) { own.push(x); x = LA.mul(G, x, n, n, 1); }        // 冲击的直接作用，个体变量之和不变
    const U = inputs.map((v, u) => (row[u] >= 0 ? Float64Array.from(own, (y) => y[row[u]]) : Float64Array.from({ length: T }, (_, t) => (v === name && !t ? scale : 0))));
    const sums = () => Array.from({ length: no }, (_, o) => { const out = new Float64Array(T); for (let u = 0; u < nu; u++) { const y = LA.mul(rest[o * nu + u], U[u], T, T, 1); for (let t = 0; t < T; t++) out[t] += y[t]; } return out; });
    const first = sums(), right = new Float64Array(size);
    for (let a = 0; a < k; a++) for (const o of use) { const y = LA.mul(A[a][o], first[o], T, T, 1); for (let t = 0; t < T; t++) right[a * T + t] += y[t]; }
    const extra = LA.back(lu, piv, right, size, 1);
    for (let a = 0; a < k; a++) for (let t = 0; t < T; t++) U[free[a]][t] += extra[a * T + t];
    if (U.some((x) => { const top = LA.norm(x); return top > 0 && LA.norm(x.slice(-20)) > 0.3 * top; })) fail("Blanchard–Kahn 条件不满足：响应在远期没有回到稳态。常见原因是利率对通胀反应不足，或财政规则不能稳定债务", "Blanchard-Kahn conditions are not satisfied: the responses do not return to the steady state. A common cause is a weak response of the policy rate to inflation, or a fiscal rule that does not stabilise debt");
    const O = sums(), push = new Array(T);
    let v = new Float64Array(n);
    for (let t = T - 1; t >= 0; t--) { v = LA.mul(F, v, n, n, 1); for (let i = 0; i < n; i++) for (let o = 0; o < no; o++) v[i] += S[i * no + o] * O[o][t]; push[t] = v; }
    let y = new Float64Array(n); const rows = pick.map(() => []);
    for (let t = 0; t < H0; t++) { const g = LA.mul(G, y, n, n, 1); y = Float64Array.from(g, (a, i) => a + push[t][i] + (t ? 0 : H[i * q + e] * scale)); pick.forEach((i, r) => rows[r].push(y[i])); }
    list.forEach((name2, r) => { s.irfs[`${name2}_${name}`] = rows[r]; });
  });
  Object.assign(s.result, { kind: "irf", listed: list, horizon: H0, shocks: m.exo.filter((_, e) => s.variance[e] > 0) });
}
if (typeof module !== "undefined") module.exports = Dyn;
})(typeof self !== "undefined" ? self.Dyn : globalThis.Dyn);

};
