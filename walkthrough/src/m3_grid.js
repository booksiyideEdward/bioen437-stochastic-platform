/* 03 · Grid & Ensemble: last-firing sampling with searchsorted, the run × time matrix, mean and SD. */
WT.module({
  id: "grid", num: "03", title: "Grid & Ensemble", short: "Grid & Ensemble",
  zh: "时间网格 · 对齐 · 均值与 SD",
  blurb: "Read every run at common grid times with searchsorted, line the runs up as a matrix, then take the mean and sample SD down each column.",
  badges: [["real", "Platform runs · seed 437"]],
  build(ctx) {
    const G = DATA.gillespie, GR = DATA.grid, E = DATA.ensemble;
    const SP = E.species, DTS = ["0.5", "1", "2"];
    const cube = unpack(E.samples);
    let sp = 0, dtKey = "1", N = E.N, linear = false, current = 0;

    const plotBox = h("div", { class: "gr-plot" });
    const lower = h("div", { class: "gr-lower" });
    ctx.visual.append(plotBox, lower);

    const spSeg = segmented(SP, 0, (i) => { sp = i; redraw(); });
    const dtSeg = segmented(DTS, 1, (i) => { dtKey = DTS[i]; redraw(); });
    const linBox = h("input", { type: "checkbox" });
    linBox.onchange = () => { linear = linBox.checked; redraw(); };
    const nSlider = h("input", { type: "range", min: 2, max: E.N, value: E.N });
    const nOut = h("output", null, E.N);
    nSlider.oninput = () => { N = +nSlider.value; nOut.textContent = N; redraw(); };
    const dtLabel = h("label", null, "Grid spacing dt", dtSeg.el);
    const linLabel = h("label", null, linBox, "Compare straight lines (not used)");
    const nLabel = h("label", null, "Runs N", nSlider, nOut);
    ctx.controls.append(h("label", null, "Species", spSeg.el), dtLabel, linLabel, nLabel);

    const color = () => COLOR[SP[sp]];
    const values = () => G.counts.map((c) => c[sp]);
    const lookup = () => GR[dtKey];

    function singlePlot({ grid = false, picks = 0, cursor = null } = {}) {
      const v = values(), lo = Math.min(...v), hi = Math.max(...v), pad = Math.max(2, 0.12 * (hi - lo));
      const p = plot({ width: 820, height: 290, x: [0, G.T], y: [Math.max(0, lo - pad), hi + pad],
        xlabel: "time", ylabel: `${SP[sp]} count`, margin: { l: 52, r: 14, t: 10, b: 40 } });
      const base = p.Y(Math.max(0, lo - pad));
      for (const t of G.times.slice(1)) p.layer.append(s("line", { x1: p.X(t), x2: p.X(t), y1: base, y2: base - 7, stroke: COLOR.grey }));
      if (grid) {
        for (const g of lookup().grid) {
          p.layer.append(s("line", { x1: p.X(g), x2: p.X(g), y1: base, y2: p.m.t, stroke: COLOR.blue, "stroke-dasharray": "4 5", opacity: 0.55 }));
        }
      }
      p.layer.append(s("path", { d: stepPath(G.times, v, p.X, p.Y, G.T), fill: "none", stroke: color(), "stroke-width": 2 }));
      if (linear) {
        p.layer.append(s("polyline", { points: G.times.map((t, i) => `${p.X(t)},${p.Y(v[i])}`).join(" "),
          fill: "none", stroke: COLOR.red, "stroke-width": 1.4, "stroke-dasharray": "5 4" }));
      }
      const L = lookup();
      for (let k = 0; k < picks; k++) {
        p.layer.append(s("circle", { cx: p.X(L.grid[k]), cy: p.Y(L.samples[k][sp]), r: 5, fill: "#fff", stroke: COLOR.ink, "stroke-width": 2 }));
      }
      if (cursor != null) {
        const g = L.grid[cursor], row = L.rows[cursor], t = G.times[row], y = p.Y(L.samples[cursor][sp]);
        p.layer.append(
          s("line", { x1: p.X(g), x2: p.X(g), y1: base, y2: p.m.t, stroke: COLOR.red, "stroke-width": 2 }),
          s("line", { x1: p.X(t), x2: p.X(g), y1: y, y2: y, stroke: COLOR.red, "stroke-width": 3, opacity: 0.55 }),
          s("circle", { cx: p.X(t), cy: y, r: 5, fill: COLOR.red }),
          s("circle", { cx: p.X(g), cy: y, r: 6, fill: "#fff", stroke: COLOR.red, "stroke-width": 2.5 }),
          s("text", { x: p.X(g) + 8, y: p.m.t + 14, class: "tick", fill: COLOR.red }, `g = ${g}`));
      }
      plotBox.replaceChildren(p.svg);
    }

    function eventTable() {
      const body = [];
      for (let r = 0; r < 6; r++) {
        body.push(h("tr", null, h("td", null, r), h("td", null, fx(G.times[r], 4)), G.counts[r].map((c, i) => h("td", { style: i === sp ? { fontWeight: 700, color: color() } : null }, c))));
      }
      lower.replaceChildren(h("div", { class: "gr-split" },
        h("table", { class: "data" }, h("thead", null, h("tr", null, h("th", null, "row"), h("th", null, "time"), SP.map((n) => h("th", null, n)))), h("tbody", null, body)),
        h("div", { class: "gr-note" },
          h("p", null, `This run has ${G.times.length} rows: time 0 plus ${G.times.length - 1} firings. The times are wherever the firings happened, so a second run would have different times.`),
          h("p", { class: "muted" }, "The grey ticks under the plot mark every firing time."))));
    }

    function gridText() {
      const L = lookup(), n = L.grid.length;
      lower.replaceChildren(h("div", { class: "gr-note" },
        h("p", null, h("code", null, `make_grid(${G.T}, ${dtKey})`), ` → ${n} points: `, h("span", { class: "mono" }, L.grid.map((g) => +g.toFixed(6)).join(", "))),
        h("p", { class: "muted" }, `points = floor(T / dt + 1e-9) + 1 = floor(${G.T} / ${dtKey} + 1e-9) + 1 = ${n}. The small tolerance keeps decimal endpoints such as 0.3 / 0.1 on the grid.`)));
    }

    function lookupTable(cursor) {
      const L = lookup();
      const rows = L.grid.map((g, k) => h("tr", { class: k === cursor ? "pick" : k > cursor ? "next" : null },
        h("td", null, +g.toFixed(6)), h("td", null, L.rows[k] + 1), h("td", null, L.rows[k]),
        h("td", null, fx(G.times[L.rows[k]], 4)), h("td", { style: { color: color(), fontWeight: 650 } }, L.samples[k][sp])));
      const table = h("table", { class: "data" },
        h("thead", null, h("tr", null, h("th", null, "grid time g"), h("th", null, 'searchsorted(times, g, side="right")'),
          h("th", null, "row = that − 1"), h("th", null, "time of that row"), h("th", null, `${SP[sp]}`))), h("tbody", null, rows));
      const box = h("div", { class: "gr-scroll" }, table);
      lower.replaceChildren(box);
      const row = rows[cursor];
      if (row) box.scrollTop = Math.max(0, row.offsetTop - box.clientHeight / 2);
    }

    function tieExample() {
      const times = [0, 0.3, 0.5, 0.9], counts = [5, 6, 7, 4], T = 1;
      const p = plot({ width: 820, height: 250, x: [0, T], y: [3, 8.5], xlabel: "time", ylabel: "count",
        xticks: [0, 0.3, 0.5, 0.9, 1], yticks: [4, 5, 6, 7, 8], margin: { l: 52, r: 14, t: 10, b: 40 } });
      p.layer.append(s("path", { d: stepPath(times, counts, p.X, p.Y, T), fill: "none", stroke: COLOR.ink, "stroke-width": 2 }));
      for (const g of [0, 0.5, 1]) p.layer.append(s("line", { x1: p.X(g), x2: p.X(g), y1: p.Y(3), y2: p.Y(8.5), stroke: COLOR.blue, "stroke-dasharray": "4 5", opacity: 0.6 }));
      p.layer.append(
        s("circle", { cx: p.X(0.5), cy: p.Y(7), r: 7, fill: COLOR.green }),
        s("text", { x: p.X(0.5) + 12, y: p.Y(7) - 8, fill: COLOR.green, "font-weight": 700 }, 'side="right": 7, after the firing'),
        s("circle", { cx: p.X(0.5), cy: p.Y(6), r: 7, fill: "#fff", stroke: COLOR.grey, "stroke-width": 2.5 }),
        s("text", { x: p.X(0.5) + 12, y: p.Y(6) + 20, fill: COLOR.grey }, 'side="left": 6, before it'));
      plotBox.replaceChildren(p.svg);
      lower.replaceChildren(h("div", { class: "gr-split" },
        h("table", { class: "data" },
          h("thead", null, h("tr", null, h("th", { class: "l" }, "rule"), h("th", null, "searchsorted(times, 0.5)"), h("th", null, "row"), h("th", null, "counts[row]"))),
          h("tbody", null,
            h("tr", { class: "pick" }, h("td", { class: "l" }, 'side="right" (platform)'), h("td", null, 3), h("td", null, 2), h("td", null, 7)),
            h("tr", null, h("td", { class: "l" }, 'side="left"'), h("td", null, 2), h("td", null, 1), h("td", null, 6)))),
        h("div", { class: "gr-note" },
          h("p", null, h("span", { class: "badge teach" }, "Teaching example"), " times = [0, 0.3, 0.5, 0.9], counts = [5, 6, 7, 4]. A firing lands exactly on the grid time 0.5."),
          h("p", null, 'With side="right" the grid reads [5, 7, 4]: the platform, like Tellurium\'s reference script, takes the state after a firing at that time.'))));
    }

    function sampleVector() {
      const L = lookup();
      lower.replaceChildren(h("div", { class: "gr-note" },
        h("p", null, h("code", null, "counts[rows]"), ` for ${SP[sp]} on the dt = ${dtKey} grid:`),
        h("p", { class: "mono gr-vector" }, `[${L.samples.map((r) => r[sp]).join(", ")}]`),
        h("p", { class: "muted" }, "Each value is a count that really occurred, held since the last firing. Straight lines would invent fractional counts and would let a jump show up before it happens.")));
    }

    function columnStats(n) {
      const m = [], sd = [];
      for (let t = 0; t < cube.t; t++) {
        const col = [];
        for (let r = 0; r < n; r++) col.push(cube.at(r, t, sp));
        m.push(mean(col)); sd.push(sampleSD(col));
      }
      return { m, sd };
    }

    function ensemblePlot(stats) {
      const runs = E.kept.map((k) => ({ times: k.times, v: k.counts.map((c) => c[sp]) }));
      let lo = Math.min(...runs.flatMap((r) => r.v)), hi = Math.max(...runs.flatMap((r) => r.v));
      if (stats) { lo = Math.min(lo, ...stats.m.map((x, i) => x - stats.sd[i])); hi = Math.max(hi, ...stats.m.map((x, i) => x + stats.sd[i])); }
      const pad = Math.max(2, 0.1 * (hi - lo));
      const p = plot({ width: 820, height: 290, x: [0, E.T], y: [Math.max(0, lo - pad), hi + pad],
        xlabel: "time", ylabel: `${SP[sp]} count`, margin: { l: 52, r: 14, t: 10, b: 40 } });
      for (const g of E.grid) p.layer.append(s("line", { x1: p.X(g), x2: p.X(g), y1: p.Y(Math.max(0, lo - pad)), y2: p.m.t, stroke: COLOR.blue, "stroke-dasharray": "4 5", opacity: 0.4 }));
      if (stats) {
        const top = E.grid.map((g, i) => `${p.X(g)},${p.Y(stats.m[i] + stats.sd[i])}`);
        const bottom = E.grid.map((g, i) => `${p.X(g)},${p.Y(stats.m[i] - stats.sd[i])}`).reverse();
        p.layer.append(s("polygon", { points: [...top, ...bottom].join(" "), fill: color(), opacity: 0.16 }));
      }
      const dash = ["", "6 4", "2 3"];
      runs.forEach((r, i) => {
        p.layer.append(s("path", { d: stepPath(r.times, r.v, p.X, p.Y, E.T), fill: "none", stroke: color(), "stroke-width": 1.4, opacity: stats ? 0.45 : 0.85, "stroke-dasharray": dash[i] }));
        E.grid.forEach((g, t) => p.layer.append(s("circle", { cx: p.X(g), cy: p.Y(cube.at(i, t, sp)), r: 3.6, fill: color(), opacity: stats ? 0.5 : 1 })));
      });
      if (stats) {
        p.layer.append(s("polyline", { points: E.grid.map((g, i) => `${p.X(g)},${p.Y(stats.m[i])}`).join(" "), fill: "none", stroke: COLOR.ink, "stroke-width": 2.6 }));
      }
      plotBox.replaceChildren(p.svg);
    }

    function matrix(stats) {
      const head = h("tr", null, h("th", { class: "l" }, `${SP[sp]} at grid time →`), E.grid.map((g) => h("th", null, g)));
      const body = [0, 1, 2].map((r) => h("tr", null, h("td", { class: "l" }, `run ${r + 1}`), E.grid.map((_, t) => h("td", null, cube.at(r, t, sp)))));
      if (stats) {
        body.push(h("tr", { class: "gr-more" }, h("td", { class: "l muted" }, `… runs 4–${N}`), E.grid.map(() => h("td", { class: "muted" }, "⋮"))));
        body.push(h("tr", { class: "pick" }, h("td", { class: "l" }, `mean (N = ${N})`), stats.m.map((x) => h("td", null, fx(x, 2)))));
        body.push(h("tr", { class: "pick" }, h("td", { class: "l" }, `sample SD (N = ${N})`), stats.sd.map((x) => h("td", null, fx(x, 2)))));
      }
      const parts = [h("div", { class: "gr-scroll wide" }, h("table", { class: "data gr-matrix" }, h("thead", null, head), h("tbody", null, body)))];
      if (stats) {
        let diff = 0;
        if (N === E.N) E.grid.forEach((_, t) => { diff = Math.max(diff, Math.abs(stats.m[t] - E.mean[t][sp]), Math.abs(stats.sd[t] - E.sd[t][sp])); });
        parts.push(h("p", { class: "note-line" }, N === E.N
          ? `Recomputed here from all ${E.N} runs; the platform's streaming (Welford) result differs by at most ${diff.toExponential(1)}.`
          : `Using the first ${N} runs. The SD stays about the same as N grows; the mean just gets steadier.`));
      } else {
        parts.push(h("p", { class: "note-line" }, `These are the 3 overlay runs in the platform's Ensemble result (seed ${E.seed}, N = ${E.N}, dt = ${E.dt}). Each run is read on the same grid, so the rows line up.`));
      }
      lower.replaceChildren(...parts);
    }

    const steps = [
      { cap: `One run records the state after every firing: <span class="k">${G.times.length} rows at irregular times</span> (seed 437, T = 10).`, code: "grid", mark: "sample" },
      { cap: () => `To compare runs, read every run at the same grid times <span class="k">0, dt, 2dt, …</span> (here dt = ${dtKey}).`, code: "grid", mark: "make" },
      { cap: `At each grid time take the last firing at or before it: <span class="k">searchsorted(times, grid, side="right") − 1</span>.`, code: "grid", mark: "search" },
      { cap: `A firing exactly on a grid time counts as already happened: "right" steps past it, then back one row.`, code: "grid", mark: "tie" },
      { cap: `<span class="k">counts[rows]</span> gives one value per grid time: this run's grid sample. No straight lines between firings.`, code: "grid", mark: "read" },
      { cap: `Every run is read on the same grid, so the samples line up as rows of one matrix (3 of the ${E.N} runs).`, code: "ensemble", mark: "runs" },
      { cap: () => `Down each column: <span class="k">mean and sample SD across runs</span>. With N = ${N} this is the band in the platform plot.`, code: "ensemble", mark: ["welford", "final"] },
    ];

    async function sweep(tok) {
      const n = lookup().grid.length, pause = Math.min(420, 5200 / n);
      for (let k = 0; k < n; k++) {
        singlePlot({ grid: true, picks: k, cursor: k });
        lookupTable(k);
        if (!(await wait(pause, tok))) return;
      }
      singlePlot({ grid: true, picks: n });
    }

    function show(i, tok) {
      current = i;
      const singleRun = i <= 4;
      dtLabel.style.display = singleRun && i !== 3 ? "" : "none";
      linLabel.style.display = singleRun && i !== 3 ? "" : "none";
      nLabel.style.display = i === 6 ? "" : "none";
      ctx.caption.innerHTML = typeof steps[i].cap === "function" ? steps[i].cap() : steps[i].cap;
      if (i === 0) { singlePlot(); eventTable(); }
      else if (i === 1) { singlePlot({ grid: true }); gridText(); }
      else if (i === 2) { singlePlot({ grid: true }); lookupTable(-1); sweep(tok); }
      else if (i === 3) tieExample();
      else if (i === 4) { singlePlot({ grid: true, picks: lookup().grid.length }); sampleVector(); }
      else if (i === 5) { ensemblePlot(null); matrix(null); }
      else { const stats = columnStats(N); ensemblePlot(stats); matrix(stats); }
    }
    function redraw() { show(current, ctx.cancel()); }
    return { steps, show };
  },
});
