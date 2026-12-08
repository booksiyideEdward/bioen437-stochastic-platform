"use strict";
/* Walkthrough runtime: navigation, the real-source code panel and drawing helpers.
   All data come from the JSON block that walkthrough/build.py writes into the page. */

const DATA = JSON.parse(document.getElementById("wt-data").textContent);
const SVGNS = "http://www.w3.org/2000/svg";
const COLOR = { A: "#006DAA", B: "#BF511D", C: "#008266", D: "#79549A", X: "#5f6368",
  blue: "#1a73e8", green: "#1e8e3e", red: "#d93025", yellow: "#f9ab00", grey: "#9aa0a6", ink: "#202124" };

/* ---------- DOM and SVG helpers ---------- */
function setAttrs(node, attrs) {
  for (const [key, value] of Object.entries(attrs || {})) {
    if (value == null || value === false) continue;
    if (key === "text") node.textContent = value;
    else if (key === "html") node.innerHTML = value;
    else if (key.startsWith("on") && typeof value === "function") node.addEventListener(key.slice(2), value);
    else if (key === "style" && typeof value === "object") Object.assign(node.style, value);
    else node.setAttribute(key, value === true ? "" : value);
  }
}
function append(node, kids) {
  for (const kid of kids.flat(Infinity)) {
    if (kid == null || kid === false) continue;
    node.append(kid instanceof Node ? kid : document.createTextNode(String(kid)));
  }
}
function h(tag, attrs, ...kids) { const n = document.createElement(tag); setAttrs(n, attrs); append(n, kids); return n; }
function s(tag, attrs, ...kids) { const n = document.createElementNS(SVGNS, tag); setAttrs(n, attrs); append(n, kids); return n; }
const esc = (text) => String(text).replace(/[&<>]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;" }[c]));
const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));

/* Numbers: fixed decimals with thin grouping, as shown in the platform. */
function fx(value, digits = 3) {
  if (value == null || !Number.isFinite(value)) return value === Infinity ? "∞" : "—";
  return Number(value).toLocaleString("en-US", { minimumFractionDigits: digits, maximumFractionDigits: digits });
}
function sig(value, digits = 4) {
  if (!Number.isFinite(value)) return "—";
  if (value === 0) return "0";
  const mag = Math.floor(Math.log10(Math.abs(value)));
  return fx(value, clamp(digits - 1 - mag, 0, 8));
}

function scale(d0, d1, r0, r1) {
  const f = (v) => r0 + ((v - d0) * (r1 - r0)) / (d1 - d0 || 1);
  f.inv = (p) => d0 + ((p - r0) * (d1 - d0)) / (r1 - r0 || 1);
  return f;
}
function niceTicks(lo, hi, count = 5) {
  const span = hi - lo;
  if (!(span > 0)) return [lo];
  const raw = span / count, mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((m) => m >= raw) || 10 * mag;
  const out = [];
  for (let t = Math.ceil(lo / step - 1e-9) * step; t <= hi + step * 1e-9; t += step) out.push(+t.toFixed(10));
  return out;
}
const tickText = (t) => (Math.abs(t) >= 1000 ? t.toLocaleString("en-US") : String(+t.toFixed(6)));

/* An SVG plot frame. Returns scales and a layer for marks. */
function plot({ width = 760, height = 300, x, y, xlabel, ylabel, xticks, yticks, margin }) {
  const m = { l: 54, r: 14, t: 12, b: 40, ...(margin || {}) };
  const svg = s("svg", { viewBox: `0 0 ${width} ${height}`, class: "plot", role: "img" });
  const X = scale(x[0], x[1], m.l, width - m.r), Y = scale(y[0], y[1], height - m.b, m.t);
  const axes = s("g");
  for (const t of yticks || niceTicks(y[0], y[1], 5)) {
    axes.append(s("line", { class: "gridline", x1: m.l, x2: width - m.r, y1: Y(t), y2: Y(t) }),
      s("text", { class: "tick", x: m.l - 8, y: Y(t) + 4, "text-anchor": "end" }, tickText(t)));
  }
  for (const t of xticks || niceTicks(x[0], x[1], 6)) {
    axes.append(s("line", { class: "axis", x1: X(t), x2: X(t), y1: Y(y[0]), y2: Y(y[0]) + 5 }),
      s("text", { class: "tick", x: X(t), y: Y(y[0]) + 19, "text-anchor": "middle" }, tickText(t)));
  }
  axes.append(s("line", { class: "axis", x1: m.l, x2: width - m.r, y1: Y(y[0]), y2: Y(y[0]) }),
    s("line", { class: "axis", x1: m.l, x2: m.l, y1: Y(y[0]), y2: m.t }));
  if (xlabel) axes.append(s("text", { class: "lab", x: (m.l + width - m.r) / 2, y: height - 4, "text-anchor": "middle" }, xlabel));
  if (ylabel) axes.append(s("text", { class: "lab", "text-anchor": "middle", transform: `translate(14 ${(m.t + Y(y[0])) / 2}) rotate(-90)` }, ylabel));
  const layer = s("g");
  svg.append(axes, layer);
  return { svg, X, Y, layer, width, height, m };
}

/* Post-firing step path, held to tEnd like plotting._steps. */
function stepPath(times, values, X, Y, tEnd, upto = times.length) {
  let d = `M${X(times[0]).toFixed(2)},${Y(values[0]).toFixed(2)}`;
  for (let i = 1; i < upto; i++) d += `H${X(times[i]).toFixed(2)}V${Y(values[i]).toFixed(2)}`;
  const last = times[upto - 1];
  if (tEnd != null && last < tEnd) d += `H${X(tEnd).toFixed(2)}`;
  return d;
}

/* Packed uint8 cubes from build.py: shape [runs, times, species]. */
function unpack(packed) {
  const bin = atob(packed.b64), data = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) data[i] = bin.charCodeAt(i);
  const [n, t, k] = packed.shape;
  return { n, t, k, data, at: (run, time, sp) => data[(run * t + time) * k + sp] };
}

/* Teaching random numbers (not the platform's PCG64): mulberry32, seeded. */
function teachRng(seed) {
  let a = seed >>> 0;
  const random = () => {
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  return {
    random,
    int: (n) => Math.floor(random() * n),
    poisson(lambda) { // Inversion from zero; fine for the lambdas used here.
      let k = 0, p = Math.exp(-lambda), F = p;
      const u = random();
      while (u > F && k < 10000) { k++; p *= lambda / k; F += p; }
      return k;
    },
  };
}

/* A row of toggle buttons; onChange receives the chosen index. */
function segmented(labels, initial, onChange) {
  const buttons = labels.map((label, i) => h("button", { type: "button", class: i === initial ? "on" : null,
    onclick: () => { set(i); onChange(i); } }, label));
  const set = (i) => buttons.forEach((b, j) => b.classList.toggle("on", j === i));
  return { el: h("div", { class: "seg" }, buttons), set, buttons };
}

function mean(values) { let t = 0; for (const v of values) t += v; return t / values.length; }
function sampleSD(values) {
  const m = mean(values); let ss = 0;
  for (const v of values) ss += (v - m) ** 2;
  return Math.sqrt(ss / (values.length - 1));
}

/* ---------- Python highlighting for the code panel ---------- */
const PY_KEYWORDS = new Set("def return for in if elif else while break raise not and or is None True False with as lambda del import from try except finally continue pass class yield".split(" "));
const PY_BUILTINS = new Set("len sum range enumerate float int abs min max tuple list dict set str zip sorted isinstance repr bool".split(" "));
function highlightPython(line, inDocstring) {
  if (inDocstring) return `<span class="py-s">${esc(line)}</span>`;
  const re = /(#.*$)|([rbfu]{0,2}"(?:[^"\\]|\\.)*"|[rbfu]{0,2}'(?:[^'\\]|\\.)*')|(\b\d[\d_]*(?:\.\d+)?(?:e[+-]?\d+)?\b)|([A-Za-z_]\w*)/g;
  let out = "", last = 0, m;
  while ((m = re.exec(line))) {
    out += esc(line.slice(last, m.index));
    const [, comment, str, num, id] = m;
    if (comment) out += `<span class="py-c">${esc(comment)}</span>`;
    else if (str) out += `<span class="py-s">${esc(str)}</span>`;
    else if (num) out += `<span class="py-n">${num}</span>`;
    else if (PY_KEYWORDS.has(id)) out += `<span class="py-k">${id}</span>`;
    else if (PY_BUILTINS.has(id)) out += `<span class="py-b">${id}</span>`;
    else if (line[re.lastIndex] === "(") out += `<span class="py-f">${id}</span>`;
    else out += id;
    last = re.lastIndex;
  }
  return out + esc(line.slice(last));
}
function docstringFlags(lines) {
  let inside = false;
  return lines.map((line) => {
    const quotes = (line.match(/"""/g) || []).length;
    const flag = inside || quotes > 0;
    if (quotes % 2 === 1) inside = !inside;
    return flag;
  });
}

/* ---------- Code panel: real lines, folds for engineering details, marks ---------- */
function codePanel() {
  const file = h("span", { class: "file" }), range = h("span", { class: "range" });
  const toggle = h("button", { type: "button", title: "Show or fold the engineering details" }, "Show all lines");
  const body = h("div", { class: "code", style: { position: "relative" } });
  const el = h("aside", { class: "codepanel" },
    h("div", { class: "codehead" }, file, range, h("span", { class: "spacer" }),
      h("span", { class: "tag", title: "Cut from the repository source by walkthrough/build.py; line numbers are real" }, "real source"),
      toggle),
    body);
  let id = null, marks = [], expandAll = false;
  const opened = new Set();
  toggle.onclick = () => { expandAll = !expandAll; toggle.textContent = expandAll ? "Fold details" : "Show all lines"; draw(); apply(true); };

  function draw() {
    const sn = DATA.code[id];
    file.textContent = sn.file;
    range.textContent = `lines ${sn.start}–${sn.start + sn.lines.length - 1}`;
    const flags = docstringFlags(sn.lines);
    body.replaceChildren();
    for (let i = 0; i < sn.lines.length;) {
      const no = sn.start + i;
      const fold = !expandAll && !opened.has(no) && sn.folds.find((f) => f[0] === no);
      if (fold) {
        const [a, b, label] = fold;
        const indent = sn.lines[i].match(/^\s*/)[0];
        body.append(h("div", { class: "ln fold", "data-a": a, "data-b": b, title: "Click to show these lines",
          onclick: () => { opened.add(a); draw(); apply(false); } },
          h("span", { class: "no" }, "⋯"), h("span", { class: "tx" }, `${indent}${label} · lines ${a}–${b}`)));
        i += b - a + 1;
        continue;
      }
      body.append(h("div", { class: "ln", "data-no": no },
        h("span", { class: "no" }, no), h("span", { class: "tx", html: highlightPython(sn.lines[i], flags[i]) || " " })));
      i++;
    }
  }
  function apply(scroll) {
    const sn = DATA.code[id];
    const lines = new Set();
    for (const name of marks) {
      if (!sn.marks[name]) console.error(`Unknown mark ${name} in ${id}`);
      for (const n of sn.marks[name] || []) lines.add(n);
    }
    const hits = [];
    for (const row of body.children) {
      let on;
      if (row.dataset.no) on = lines.has(+row.dataset.no);
      else { on = false; for (let n = +row.dataset.a; n <= +row.dataset.b; n++) if (lines.has(n)) on = true; }
      row.classList.toggle("hl", on);
      if (on) hits.push(row);
    }
    body.classList.toggle("focus", hits.length > 0);
    if (scroll && hits.length) {
      const top = hits[0].offsetTop, bottom = hits[hits.length - 1].offsetTop + hits[hits.length - 1].offsetHeight;
      const target = Math.min((top + bottom) / 2 - body.clientHeight / 2, top - 24);
      body.scrollTo({ top: Math.max(0, target), behavior: "smooth" });
    } else if (scroll) body.scrollTo({ top: 0, behavior: "smooth" });
  }
  function show(snippet, markNames) {
    const list = markNames == null ? [] : [].concat(markNames);
    if (snippet !== id) { id = snippet; opened.clear(); marks = list; draw(); }
    else marks = list;
    apply(true);
  }
  return { el, show };
}

/* ---------- Study notes (Chinese, from notes_zh.md) ---------- */
function notesSection(moduleId) {
  const cards = DATA.notes[moduleId] || [];
  const toggle = h("button", { class: "btn", type: "button" }, "全部展开");
  const wrap = h("section", { class: "notes" }, h("div", { class: "bar" }, h("h2", null, "学习笔记 Study notes"), toggle));
  toggle.onclick = () => {
    const open = toggle.textContent === "全部展开";
    wrap.querySelectorAll("details").forEach((d) => { d.open = open; });
    toggle.textContent = open ? "全部收起" : "全部展开";
  };
  if (!cards.length) wrap.append(h("p", { class: "muted" }, "笔记待补充。"));
  for (const card of cards) wrap.append(h("details", null, h("summary", { html: card.title }), h("div", { class: "body", html: card.html })));
  return wrap;
}

/* ---------- App: modules, steps, keyboard ---------- */
const WT = (() => {
  const modules = [];
  const views = new Map();
  const main = document.getElementById("main");
  const tabs = document.getElementById("tabs");
  let current = -1, step = 0, mode = "present", token = 0, home = null;

  function module(def) { modules.push(def); }
  const alive = (t) => t === token;

  function setMode(next) {
    mode = next === "study" ? "study" : "present";
    document.body.classList.toggle("study", mode === "study");
    document.body.classList.toggle("present", mode === "present");
    document.querySelectorAll(".modes button").forEach((b) => b.classList.toggle("on", b.dataset.mode === mode));
    writeHash();
  }

  function buildHome() {
    const group = (title, list) => [h("h2", null, title), h("div", { class: "cards" }, list.map((def) => {
      const i = modules.indexOf(def);
      return h("button", { class: "card", type: "button", onclick: () => go(i, 0) },
        h("div", { class: "n" }, def.num), h("h3", null, def.title), h("div", { class: "zh" }, def.zh), h("p", null, def.blurb));
    }))];
    home = h("section", { class: "home" },
      h("h1", null, "Inside the stochastic simulation platform"),
      h("p", { class: "lead" }, "Six interactive views that sit beside the live platform. The code panel on the right of each view is cut from the repository source with its real line numbers. Press → to step, or 1–6 to open a view."),
      group("Code walkthrough · 核心演示", modules.slice(0, 3)),
      group("Validation walkthrough · 辅助解释与备用", modules.slice(3)),
      h("div", { class: "legend" }, "Labels:",
        h("span", { class: "badge real" }, "Platform data"), "recomputed with the platform's own functions when this page was built;",
        h("span", { class: "badge saved" }, "Saved result"), `from report/validation_summary.json (${DATA.validation_generated.slice(0, 10)});`,
        h("span", { class: "badge teach" }, "Teaching example"), "generated in your browser to explain an idea."));
    main.append(home);
  }

  function build(def) {
    const caption = h("p", { class: "caption" });
    const visual = h("div", { class: "visual" });
    const controls = h("div", { class: "controls" });
    const dots = h("div", { class: "dots" });
    const count = h("span", { class: "count" });
    const code = codePanel();
    const stage = h("div", { class: "stage" },
      h("div", { class: "titlerow" }, h("span", { class: "n" }, def.num), h("h1", null, def.title),
        h("span", { class: "zh" }, def.zh), (def.badges || []).map(([kind, text]) => h("span", { class: `badge ${kind}` }, text)),
        h("div", { class: "stepper" },
          h("button", { class: "arrow", type: "button", title: "Previous step (←)", onclick: prev }, "◀"), dots,
          h("button", { class: "arrow", type: "button", title: "Next step (→)", onclick: next }, "▶"), count)),
      caption, visual, controls);
    const root = h("section", { class: "module", "data-id": def.id }, stage, code.el, notesSection(def.id));
    main.append(root);
    const ctx = { visual, controls, caption, alive, mode: () => mode, cancel: () => ++token };
    const api = def.build(ctx);
    const view = { def, root, api, caption, dots, count, code };
    api.steps.forEach((_, i) => dots.append(h("button", { type: "button", title: `Step ${i + 1}`, onclick: () => { step = i; render(true); } })));
    views.set(def.id, view);
    return view;
  }

  function render(scroll) {
    const view = views.get(modules[current].id);
    const steps = view.api.steps, st = steps[step];
    token += 1;
    view.caption.innerHTML = typeof st.cap === "function" ? st.cap() : st.cap;
    [...view.dots.children].forEach((d, i) => { d.classList.toggle("on", i === step); d.classList.toggle("done", i < step); });
    view.count.textContent = `${step + 1} / ${steps.length}`;
    view.code.show(st.code, st.mark);
    view.api.show(step, token);
    if (scroll) window.scrollTo({ top: 0 });
    writeHash();
  }

  function go(index, s = 0) {
    token += 1;
    for (const v of views.values()) v.root.hidden = true;
    if (home) home.hidden = true;
    [...tabs.querySelectorAll("button")].forEach((b) => b.classList.toggle("on", +b.dataset.i === index));
    if (index < 0 || index >= modules.length) {
      current = -1;
      if (!home) buildHome();
      home.hidden = false;
      writeHash();
      return;
    }
    current = index;
    const view = views.get(modules[index].id) || build(modules[index]);
    view.root.hidden = false;
    step = s === "last" ? view.api.steps.length - 1 : clamp(s, 0, view.api.steps.length - 1);
    render(true);
  }

  function next() {
    if (current < 0) return go(0, 0);
    const view = views.get(modules[current].id);
    if (step < view.api.steps.length - 1) { step += 1; render(false); }
    else if (current < modules.length - 1) go(current + 1, 0);
  }
  function prev() {
    if (current < 0) return;
    if (step > 0) { step -= 1; render(false); }
    else if (current > 0) go(current - 1, "last");
  }

  function writeHash() {
    const id = current < 0 ? "home" : `${modules[current].id}/${step + 1}`;
    const hash = `#${id}${mode === "study" ? "/study" : ""}`;
    if (location.hash !== hash) history.replaceState(null, "", hash);
  }
  function readHash() {
    const [id, n, m] = location.hash.slice(1).split("/");
    setMode(m === "study" || n === "study" ? "study" : "present");
    const index = modules.findIndex((def) => def.id === id);
    go(index, index < 0 ? 0 : Math.max(0, (parseInt(n, 10) || 1) - 1));
  }

  function onKey(e) {
    if (e.metaKey || e.ctrlKey || e.altKey) return;
    const field = e.target.closest("input, select, textarea");
    if (field && (field.type !== "range" || !["PageDown", "PageUp"].includes(e.key))) return;
    const key = e.key;
    if (["ArrowRight", "PageDown", " ", "Enter"].includes(key)) { e.preventDefault(); next(); }
    else if (["ArrowLeft", "PageUp", "Backspace"].includes(key)) { e.preventDefault(); prev(); }
    else if (key === "Home" && current >= 0) { step = 0; render(false); }
    else if (key === "End" && current >= 0) { step = views.get(modules[current].id).api.steps.length - 1; render(false); }
    else if (/^[1-9]$/.test(key) && +key <= modules.length) go(+key - 1, 0);
    else if (key === "h" || key === "0" || key === "Escape") go(-1);
    else if (key === "s") { setMode(mode === "study" ? "present" : "study"); }
    else if (key === "f") { if (document.fullscreenElement) document.exitFullscreen(); else document.documentElement.requestFullscreen?.(); }
  }

  function start() {
    modules.forEach((def, i) => {
      if (i === 3) tabs.append(h("span", { class: "sep" }));
      tabs.append(h("button", { type: "button", "data-i": i, title: `${def.title} (${i + 1})`, onclick: () => go(i, 0) },
        h("b", null, def.num), def.short || def.title));
    });
    document.getElementById("home").onclick = () => go(-1);
    document.querySelectorAll(".modes button").forEach((b) => { b.onclick = () => setMode(b.dataset.mode); });
    document.addEventListener("keydown", onKey);
    // Keep keyboard control on the page after a click on a button.
    document.addEventListener("click", (e) => { const b = e.target.closest("button"); if (b) setTimeout(() => b.blur(), 0); });
    window.addEventListener("hashchange", readHash);
    readHash();
  }

  return { module, start, alive, mode: () => mode };
})();

/* Run fn(progress) for ms milliseconds unless the step changes. Resolves true when finished. */
function animate(ms, tok, fn) {
  return new Promise((resolve) => {
    const t0 = performance.now();
    const frame = (now) => {
      if (!WT.alive(tok)) return resolve(false);
      const p = Math.min(1, (now - t0) / ms);
      fn(p);
      if (p < 1) requestAnimationFrame(frame); else resolve(true);
    };
    requestAnimationFrame(frame);
  });
}
const wait = (ms, tok) => new Promise((resolve) => setTimeout(() => resolve(WT.alive(tok)), ms));
const ease = (p) => 1 - (1 - p) ** 3;
