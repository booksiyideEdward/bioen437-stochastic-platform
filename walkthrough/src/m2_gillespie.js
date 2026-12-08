/* 02 · Gillespie loop: the real seed-437 run of the Section 2 model, replayed draw by draw. */
WT.module({
  id: "gillespie", num: "02", title: "Gillespie loop", short: "Gillespie loop",
  zh: "等待时间 · 两个随机数 · 选择反应",
  blurb: "The first firing of the real seed-437 run, one line of ssa.py at a time, then the remaining firings up to T.",
  badges: [["real", "Platform run · Section 2 model · seed 437 · T = 10"]],
  build(ctx) {
    const G = DATA.gillespie, M = DATA.model, R = M.reactions, order = M.order;
    const all = G.firings;                       // the last entry is the draw that passed T
    const nF = all.filter((f) => f.sel !== null).length;
    const stopDraw = all[all.length - 1];
    const fixed = new Set(M.fixed);
    const RC = ["#1a73e8", "#12b5cb", "#d93025", "#1e8e3e", "#a142f4", "#f9ab00"];
    const term = (side) => (side === "∅" ? "∅" : side.split(" + ").map((t) => {
      const parts = t.split(" "), sp = parts.pop();
      return [...parts, fixed.has(sp) ? `$${sp}` : sp].join(" ");
    }).join(" + "));
    const formula = (r, st) => {
      const a = order[r.slots[0]], b = order[r.slots[1]], ca = st[r.slots[0]], cb = st[r.slots[1]];
      if (r.kind === "synthesis") return [r.rate, `${r.k}`];
      if (r.kind === "first") return [`${r.rate}·${a}`, `${r.k} × ${ca}`];
      if (r.kind === "hetero") return [`${r.rate}·${a}·${b}`, `${r.k} × ${ca} × ${cb}`];
      return [`${r.rate}·${a}(${a}−1)/2`, `${r.k} × ${ca} × ${ca - 1} / 2`];
    };
    const trim = (v) => String(+v.toFixed(4));
    const yLo = Math.min(...G.counts.map((c) => c[0])) - 3, yHi = Math.max(...G.counts.map((c) => c[0])) + 3;

    /* --- panels --- */
    const timeEl = h("span", { class: "num big" });
    const chips = order.map((sp) => h("span", { class: `chip${fixed.has(sp) ? " fixed" : ""}`, style: { color: COLOR[sp] } },
      h("b", null, fixed.has(sp) ? `$${sp}` : sp), h("span", { class: "v" }), fixed.has(sp) ? h("small", null, "fixed") : null));
    const statePanel = h("div", { class: "panel g-state" }, h("h4", null, "Current state"),
      h("div", { class: "g-staterow" }, h("span", { class: "muted" }, "t ="), timeEl, h("div", { class: "chips" }, chips)));

    const rows = R.map((r, j) => h("tr", null,
      h("td", { class: "l mono", style: { color: RC[j], fontWeight: 650 } }, r.name),
      h("td", { class: "l" }, `${term(r.left)} → ${term(r.right)}`),
      h("td", { class: "l g-formula" }), h("td", { class: "mono g-val" }),
      h("td", { class: "g-barcell" }, h("div", { class: "g-bar", style: { background: RC[j] } }))));
    const a0El = h("td", { class: "mono g-val" });
    const propsPanel = h("div", { class: "panel g-props" }, h("h4", null, "Propensities aⱼ = k × combinations"),
      h("table", { class: "data g-table" }, h("tbody", null, rows,
        h("tr", { class: "g-total" }, h("td", { class: "l", colspan: 3 }, "a₀ = sum of all aⱼ"), a0El, h("td")))));

    const u1El = h("span", { class: "num" }), u2El = h("span", { class: "num" });
    const tauEl = h("span", { class: "num" }), nextEl = h("span", { class: "num" }), nextNote = h("div", { class: "note-line" });
    const drawsPanel = h("div", { class: "panel g-draws" }, h("h4", null, "Two random numbers (PCG64)"),
      h("div", { class: "g-kv" }, h("span", null, "u₁ = 1 − rng.random()"), u1El),
      h("div", { class: "g-kv" }, h("span", null, "u₂ = rng.random()"), u2El),
      h("div", { class: "g-kv g-strong" }, h("span", null, "τ = −ln(u₁) / a₀"), tauEl),
      h("div", { class: "g-kv" }, h("span", null, "next time = t + τ"), nextEl), nextNote);

    const ruler = h("div", { class: "g-ruler" });
    const pointer = h("div", { class: "g-pointer" }, h("span"));
    const rulerNote = h("div", { class: "note-line" });
    const choosePanel = h("div", { class: "panel g-choose" },
      h("h4", null, "Choose: the first running sum of aⱼ that passes q = u₂·a₀"),
      h("div", { class: "g-rulerwrap" }, ruler, pointer), rulerNote);

    const plotBox = h("div"), tableBox = h("div");
    const histPanel = h("div", { class: "panel g-hist" }, h("h4", null, "History · one row per firing, as in the CSV"),
      h("div", { class: "g-histgrid" }, plotBox, tableBox));
    const panels = { state: statePanel, props: propsPanel, draws: drawsPanel, choose: choosePanel, hist: histPanel };
    const board = h("div", { class: "g-board dimmed" }, statePanel, propsPanel, drawsPanel, choosePanel, histPanel);
    ctx.visual.append(board);

    /* --- study controls: inspect any firing --- */
    const slider = h("input", { type: "range", min: 1, max: nF, value: 1 });
    const out = h("output", null, "#1");
    const playBtn = h("button", { class: "btn", type: "button" }, "▶ Play all firings");
    ctx.controls.append(h("label", null, "Inspect firing", slider, out), playBtn,
      h("span", { class: "note-line" }, `${nF} firings in this run · values recomputed with stochsim.ssa`));

    /* --- drawing --- */
    function setActive(...names) {
      for (const [name, el] of Object.entries(panels)) el.classList.toggle("active", names.includes(name));
    }
    function drawHistory(upto, xmax, extendTo) {
      const p = plot({ width: 560, height: 180, x: [0, xmax], y: [yLo, yHi], xlabel: "time", ylabel: "A",
        margin: { l: 46, r: 10, b: 38 } });
      const t = G.times.slice(0, upto), a = G.counts.slice(0, upto).map((c) => c[0]);
      for (const time of t.slice(1)) {
        p.layer.append(s("line", { x1: p.X(time), x2: p.X(time), y1: p.Y(yLo), y2: p.Y(yLo) - 7, stroke: COLOR.grey }));
      }
      p.layer.append(s("path", { d: stepPath(t, a, p.X, p.Y, extendTo), fill: "none", stroke: COLOR.A, "stroke-width": 2.2 }));
      p.layer.append(s("circle", { cx: p.X(t[t.length - 1]), cy: p.Y(a[a.length - 1]), r: 4.5, fill: COLOR.A }));
      plotBox.replaceChildren(p.svg);
      const first = Math.max(0, upto - 4);
      const body = [];
      for (let r = first; r < upto; r++) {
        body.push(h("tr", { class: r === upto - 1 && upto > 1 ? "pick" : null }, h("td", null, r),
          h("td", null, fx(G.times[r], 4)), G.counts[r].map((c) => h("td", null, c))));
      }
      tableBox.replaceChildren(h("table", { class: "data g-rowtable" },
        h("thead", null, h("tr", null, h("th", null, "row"), h("th", null, "time"), M.order.slice(0, 4).map((sp) => h("th", null, sp)))),
        h("tbody", null, body)),
        h("div", { class: "note-line" }, `${upto} of ${G.times.length} rows`));
    }
    function drawRuler(F, upto) {
      ruler.replaceChildren();
      let cum = 0;
      F.a.forEach((v, j) => {
        if (v <= 0) return;
        const seg = h("div", { class: "g-seg", "data-j": j, style: { width: `${(100 * v) / F.a0}%`, background: RC[j] } }, R[j].name);
        seg.dataset.lo = cum; cum += v; seg.dataset.hi = cum;
        ruler.append(seg);
      });
      const zero = R.filter((_, j) => F.a[j] <= 0).map((r) => r.name);
      rulerNote.textContent = zero.length ? `${zero.join(" and ")} have aⱼ = 0, so they take no width and cannot fire.` : "";
      setPointer(F, upto);
    }
    function setPointer(F, value) {
      if (value == null) { pointer.style.display = "none"; return; }
      pointer.style.display = "";
      pointer.style.left = `${(100 * value) / F.a0}%`;
      pointer.firstChild.textContent = `q = ${fx(value, 3)}`;
      for (const seg of ruler.children) {
        seg.classList.toggle("passed", +seg.dataset.lo <= value);
        seg.classList.remove("chosen");
      }
    }
    function chooseText(F) {
      const parts = [];
      let cum = 0;
      for (let j = 0; j < F.a.length; j++) {
        if (F.a[j] <= 0) continue;
        cum += F.a[j];
        parts.push(`${R[j].name}: ${trim(cum)}`);
        if (j === F.sel) break;
      }
      return `Running sums ${parts.join(" → ")} > q = ${fx(F.q, 3)}, so ${R[F.sel].name} fires (probability ${fx(F.a[F.sel] / F.a0, 3)}).`;
    }

    /* Show firing f up to a phase: 0 state, 1 aⱼ, 2 a₀, 3 u, 4 τ, 5 choice, 6 update, 7 record. */
    function renderFiring(f, phase, flash = false) {
      const F = all[f];
      const fired = F.sel !== null;
      const after = fired ? [...G.counts[f + 1], ...F.state.slice(G.counts[0].length)] : F.state;
      const st = phase >= 6 && fired ? after : F.state;
      timeEl.textContent = fx(phase >= 7 && fired ? F.next : F.t, 4);
      chips.forEach((chip, i) => {
        chip.querySelector(".v").textContent = st[i];
        chip.classList.toggle("flash", flash && phase >= 6 && after[i] !== F.state[i]);
      });
      R.forEach((r, j) => {
        const [sym, nums] = formula(r, F.state);
        const cells = rows[j].children;
        cells[2].textContent = phase >= 1 ? `${sym} = ${nums}` : sym;
        cells[3].textContent = phase >= 1 ? trim(F.a[j]) : "";
        cells[4].firstChild.style.width = phase >= 1 ? `${(100 * F.a[j]) / F.a0}%` : "0";
        rows[j].classList.toggle("pick", phase >= 5 && j === F.sel);
      });
      a0El.textContent = phase >= 2 ? trim(F.a0) : "";
      u1El.textContent = phase >= 3 ? fx(F.u1, 6) : "";
      u2El.textContent = phase >= 3 ? fx(F.u2, 6) : "";
      tauEl.textContent = phase >= 4 ? fx(F.tau, 4) : "";
      nextEl.textContent = phase >= 4 ? fx(F.next, 4) : "";
      nextNote.textContent = phase < 4 ? "" : fired ? `${fx(F.next, 4)} ≤ T = ${G.T}: the firing happens.`
        : `${fx(F.next, 4)} > T = ${G.T}: break before choosing. The run ends.`;
      nextNote.classList.toggle("g-stopnote", phase >= 4 && !fired);
      if (phase >= 2) drawRuler(F, phase >= 5 && fired ? F.q : null);
      else { ruler.replaceChildren(); rulerNote.textContent = ""; setPointer(F, null); }
      if (phase >= 5 && fired) {
        for (const seg of ruler.children) seg.classList.toggle("chosen", +seg.dataset.j === F.sel);
        rulerNote.textContent = chooseText(F);
      }
      const upto = f + 1 + (phase >= 7 && fired ? 1 : 0);
      const xmax = clamp(G.times[upto - 1] * 1.15 + 0.02, 0.3, G.T);
      drawHistory(upto, xmax);
    }

    async function animateChoice(F, tok) {
      drawRuler(F, 0);
      await animate(1300, tok, (p) => setPointer(F, ease(p) * F.q));
      if (!WT.alive(tok)) return;
      for (const seg of ruler.children) seg.classList.toggle("chosen", +seg.dataset.j === F.sel);
      rulerNote.textContent = chooseText(F);
      rows[F.sel].classList.add("pick");
    }

    async function playAll(tok) {
      setActive("state", "hist");
      for (let f = 1; f < all.length; f++) {
        if (!(await wait(32, tok))) return;
        const last = f === all.length - 1;
        renderFiring(f, last ? 4 : 7);
        slider.value = Math.min(f + 1, nF); out.textContent = `#${slider.value}`;
      }
      if (!(await wait(250, tok))) return;
      setActive("draws", "hist");
      drawHistory(G.times.length, G.T, G.T);
    }

    slider.oninput = () => {
      const k = +slider.value;
      out.textContent = `#${k}`;
      currentToken = ctx.cancel();  // stop any animation, then show the chosen firing in full
      renderFiring(k - 1, 7);
      setActive("props", "draws", "choose", "hist");
    };
    playBtn.onclick = () => { currentToken = ctx.cancel(); playAll(currentToken); };

    const F0 = all[0];
    const fire = R[F0.sel];
    const steps = [
      { cap: `One Gillespie step on the real run: <span class="k">Section 2 model, seed 437, T = 10</span> — the run shown in the Single-run demo.`, code: "simulate", mark: ["init", "loop"] },
      { cap: `Each propensity is a rate constant × the number of reactant combinations. J2 and J5 are 0: there is no C or D yet.`, code: "simulate", mark: "props" },
      { cap: `Their sum <span class="k">a₀ = ${trim(F0.a0)}</span> is the total event rate. a₀ > 0, so some reaction can fire.`, code: "simulate", mark: "total" },
      { cap: `Draw two uniform numbers from the run's PCG64 stream: <span class="k">u₁ = ${fx(F0.u1, 6)}</span>, <span class="k">u₂ = ${fx(F0.u2, 6)}</span>.`, code: "simulate", mark: "draw" },
      { cap: `Waiting time <span class="k">τ = −ln(u₁)/a₀ = ${fx(F0.tau, 4)}</span>. The next firing, at t = ${fx(F0.next, 4)}, comes before T.`, code: "simulate", mark: "tau" },
      { cap: `Choose the reaction: <span class="k">q = u₂·a₀ = ${fx(F0.q, 3)}</span>. The running sum first passes q inside ${fire.name}.`, code: "simulate", mark: "select" },
      { cap: `Fire ${fire.name} (${term(fire.left)} → ${term(fire.right)}): A goes ${F0.state[0]} → ${G.counts[1][0]}. The fixed species X is never updated.`, code: "simulate", mark: "update" },
      { cap: `Advance the clock to t = ${fx(F0.next, 4)} and append one row. Then loop back with the new counts.`, code: "simulate", mark: "record" },
      { cap: `Repeat: <span class="k">${nF} firings</span> by t = ${fx(G.times[G.times.length - 1], 3)}. The next draw lands at t = ${fx(stopDraw.next, 3)} > T, so the loop stops.`, code: "simulate", mark: "stop" },
    ];
    const ACTIVE = [["state"], ["props"], ["props"], ["draws"], ["draws"], ["choose"], ["state"], ["hist"], ["hist"]];
    let currentToken = 0;

    function show(i, tok) {
      currentToken = tok;
      slider.value = 1; out.textContent = "#1";
      setActive(...ACTIVE[i]);
      if (i === 8) { renderFiring(0, 7); playAll(tok); return; }
      renderFiring(0, i === 5 ? 4 : i, i === 6);
      if (i === 5) animateChoice(F0, tok);
    }
    return { steps, show };
  },
});
