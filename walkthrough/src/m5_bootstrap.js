/* 05 · Bootstrap (V2): resample whole runs with replacement to get the SE of an SD. */
WT.module({
  id: "bootstrap", num: "05", title: "Bootstrap (V2)", short: "Bootstrap (V2)",
  blurb: "Resample whole runs with replacement to see how uncertain a sample SD is, then read V2's SD z-curve.",
  badges: [["real", "V2 data: 500 platform + 500 Tellurium runs"]],
  build(ctx) {
    const V = DATA.v2, P = unpack(V.platform), Rf = unpack(V.reference);
    const T = V.grid.length, SP = V.species, n = P.n;
    let sp = 1, ti = 100, seed = 3, B = 1000, current = 0;
    const column = (cube, t, k, runs = cube.n) => { const out = new Float64Array(runs); for (let r = 0; r < runs; r++) out[r] = cube.at(r, t, k); return out; };
    const sdCurve = (cube, k) => V.grid.map((_, t) => sampleSD(column(cube, t, k)));
    const curves = SP.map((_, k) => ({ p: sdCurve(P, k), r: sdCurve(Rf, k) }));

    const main = h("div", { class: "bs-main" }), side = h("div", { class: "bs-side" });
    ctx.visual.append(h("div", { class: "bs-grid" }, main, side));
    const spSeg = segmented(SP, sp, (i) => { sp = i; redraw(); });
    const tSlider = h("input", { type: "range", min: 1, max: T - 1, value: ti });
    const tOut = h("output", null, `t = ${V.grid[ti]}`);
    tSlider.oninput = () => { ti = +tSlider.value; tOut.textContent = `t = ${V.grid[ti]}`; redraw(); };
    const resample = h("button", { class: "btn primary", type: "button", onclick: () => { seed += 1; redraw(); } }, "Resample");
    const bSeg = segmented(["200", "1000", "2000"], 1, (i) => { B = [200, 1000, 2000][i]; redraw(); });
    const resampleLabel = resample, bLabel = h("label", null, "Resamples B", bSeg.el);
    ctx.controls.append(h("label", null, "Species", spSeg.el), h("label", null, "Time", tSlider, tOut), resampleLabel, bLabel);

    const color = () => COLOR[SP[sp]];
    function sdPlot() {
      const c = curves[sp], top = Math.max(...c.p, ...c.r) * 1.1;
      const p = plot({ width: 560, height: 290, x: [0, 100], y: [0, top], xlabel: "time", ylabel: `SD of ${SP[sp]} across runs`, margin: { l: 56, r: 10, b: 40 } });
      const line = (arr, stroke, dash) => s("polyline", { points: V.grid.map((g, t) => `${p.X(g)},${p.Y(arr[t])}`).join(" "), fill: "none", stroke, "stroke-width": 2, "stroke-dasharray": dash || null });
      p.layer.append(line(c.p, color()), line(c.r, COLOR.ink, "5 4"),
        s("line", { x1: p.X(V.grid[ti]), x2: p.X(V.grid[ti]), y1: p.Y(0), y2: p.Y(top), stroke: COLOR.red, "stroke-width": 1.5 }),
        s("text", { x: p.width - 14, y: 22, "text-anchor": "end", class: "tick" }, "solid: platform · dashed: Tellurium"));
      return p.svg;
    }
    function spark(r, highlight) {
      const W = 150, H = 54, vals = V.grid.map((_, t) => P.at(r, t, sp));
      const top = Math.max(...vals, 1);
      const X = scale(0, 100, 4, W - 4), Y = scale(0, top, H - 4, 4);
      return s("svg", { viewBox: `0 0 ${W} ${H}`, class: "bs-spark" },
        s("path", { d: stepPath(V.grid, vals, X, Y, 100), fill: "none", stroke: highlight ? color() : COLOR.grey, "stroke-width": 1.6 }),
        s("line", { x1: X(V.grid[ti]), x2: X(V.grid[ti]), y1: 2, y2: H - 2, stroke: COLOR.red, "stroke-width": 1, opacity: 0.6 }));
    }
    function draw8() { const rng = teachRng(500 + seed); return Array.from({ length: 8 }, () => rng.int(8)); }
    function cards(picks, resampled) {
      const mult = Array(8).fill(0);
      for (const k of picks || []) mult[k] += 1;
      const list = resampled ? picks : [0, 1, 2, 3, 4, 5, 6, 7];
      return h("div", { class: "bs-cards" }, list.map((r, i) => h("div", { class: `bs-card${picks && !resampled && mult[r] === 0 ? " out" : ""}` },
        h("div", { class: "bs-cardhead" }, h("b", null, `run ${r + 1}`),
          picks && !resampled ? h("span", { class: `bs-mult m${Math.min(mult[r], 3)}` }, `×${mult[r]}`) : null,
          resampled ? h("span", { class: "muted" }, `draw ${i + 1}`) : null),
        spark(r, !picks || mult[r] > 0),
        h("div", { class: "bs-val" }, `${SP[sp]}(t) = ${P.at(r, ti, sp)}`))));
    }
    function bootstrapSDs() {
      const rng = teachRng(77 + seed), x = column(P, ti, sp), out = new Float64Array(B), pick = new Float64Array(n);
      for (let b = 0; b < B; b++) {
        for (let i = 0; i < n; i++) pick[i] = x[rng.int(n)];
        out[b] = sampleSD(pick);
      }
      return { out, se: sampleSD(out), observed: sampleSD(x) };
    }
    function bootHist(res) {
      const lo = Math.min(...res.out), hi = Math.max(...res.out), bins = 30, w = (hi - lo) / bins || 1;
      const counts = Array(bins).fill(0);
      for (const v of res.out) counts[Math.min(bins - 1, Math.floor((v - lo) / w))] += 1;
      const p = plot({ width: 560, height: 290, x: [lo, hi], y: [0, Math.max(...counts) * 1.1], xlabel: `bootstrap SD of ${SP[sp]} at t = ${V.grid[ti]}`, ylabel: "resamples", margin: { l: 52, r: 10, b: 40 } });
      counts.forEach((c, i) => p.layer.append(s("rect", { x: p.X(lo + i * w) + 0.5, y: p.Y(c), width: Math.max(1, p.X(lo + (i + 1) * w) - p.X(lo + i * w) - 1), height: p.Y(0) - p.Y(c), fill: color(), opacity: 0.55 })));
      const yTop = p.Y(Math.max(...counts) * 1.05);
      p.layer.append(s("line", { x1: p.X(res.observed), x2: p.X(res.observed), y1: p.Y(0), y2: yTop, stroke: COLOR.ink, "stroke-width": 2 }),
        s("line", { x1: p.X(res.observed - res.se), x2: p.X(res.observed + res.se), y1: yTop, y2: yTop, stroke: COLOR.red, "stroke-width": 4 }),
        s("text", { x: p.X(res.observed + res.se) + 6, y: yTop + 4, class: "tick", fill: COLOR.red }, "± 1 SE"));
      return p.svg;
    }
    function zPlot() {
      const z = V.z_sd.map((row) => row[sp]), times = V.grid.slice(1);
      const lim = Math.max(3, ...z.map(Math.abs)) * 1.05;
      const p = plot({ width: 560, height: 290, x: [0, 100], y: [-lim, lim], xlabel: "time", ylabel: `SD z of ${SP[sp]}`, margin: { l: 52, r: 10, b: 40 } });
      p.layer.append(s("rect", { x: p.X(0), y: p.Y(2), width: p.X(100) - p.X(0), height: p.Y(-2) - p.Y(2), fill: COLOR.green, opacity: 0.09 }),
        s("polyline", { points: times.map((g, i) => `${p.X(g)},${p.Y(z[i])}`).join(" "), fill: "none", stroke: color(), "stroke-width": 1.6 }),
        s("line", { x1: p.X(V.grid[ti]), x2: p.X(V.grid[ti]), y1: p.Y(-lim), y2: p.Y(lim), stroke: COLOR.red, "stroke-width": 1.2 }));
      const inside = z.filter((v) => Math.abs(v) <= 2).length;
      return { svg: p.svg, inside, total: z.length, now: z[ti - 1] };
    }

    function redraw() { show(current, ctx.cancel()); }
    const steps = [
      { cap: `V2 compares <span class="k">500 platform runs with 500 Tellurium runs</span> of the A → B chain (T = 100, dt = 0.5). Their SD curves should agree.`, code: "zscores", mark: "zmean" },
      { cap: `How precise is an SD from 500 runs? <span class="k">Bootstrap</span>: treat the runs we have as the population and resample them.`, code: "bootstrap", mark: "loop" },
      { cap: `One resample draws run numbers <span class="k">with replacement</span>: some runs appear twice, some not at all. (8 runs shown.)`, code: "bootstrap", mark: "draw" },
      { cap: `The same run numbers serve every time point and species, so <span class="k">each run moves as a whole</span> and its ups and downs stay together.`, code: "bootstrap", mark: ["draw", "stats"] },
      { cap: () => `Repeat ${B.toLocaleString("en-US")} times on all 500 runs: the spread of the resampled SDs is the <span class="k">standard error of the SD</span>.`, code: "bootstrap", mark: "stats" },
      { cap: `<span class="k">z_SD = (SD_platform − SD_Tellurium) / √(SE_p² + SE_r²)</span> at each time. Points wander around 0; the permutation test (06) makes the decision.`, code: "zscores", mark: ["boot", "zsd"] },
    ];

    function show(i, tok) {
      current = i;
      resampleLabel.style.display = i === 2 || i === 3 || i === 4 ? "" : "none";
      bLabel.style.display = i === 4 ? "" : "none";
      ctx.caption.innerHTML = typeof steps[i].cap === "function" ? steps[i].cap() : steps[i].cap;
      const c = curves[sp], t = V.grid[ti];
      if (i === 0) {
        main.replaceChildren(sdPlot());
        side.replaceChildren(h("p", null, h("span", { class: "badge real" }, "Platform data"), " recomputed from the embedded runs."),
          h("table", { class: "data" }, h("tbody", null,
            h("tr", null, h("td", { class: "l" }, `SD platform, t = ${t}`), h("td", null, fx(c.p[ti], 3))),
            h("tr", null, h("td", { class: "l" }, `SD Tellurium, t = ${t}`), h("td", null, fx(c.r[ti], 3))),
            h("tr", { class: "pick" }, h("td", { class: "l" }, "difference"), h("td", null, fx(c.p[ti] - c.r[ti], 3))))),
          h("p", { class: "muted" }, "Is that difference large? We need the uncertainty of each SD, and there is no simple trusted formula for it."));
      } else if (i === 1) {
        main.replaceChildren(cards(null, false));
        side.replaceChildren(h("p", null, "Each card is one complete platform run (", h("b", null, SP[sp]), " from t = 0 to 100). The red tick marks the chosen time."),
          h("p", { class: "muted" }, "A run is the unit: the platform's runs are independent of each other, but times within one run are not."));
      } else if (i === 2 || i === 3) {
        const picks = draw8();
        main.replaceChildren(cards(picks, i === 3));
        const missing = [0, 1, 2, 3, 4, 5, 6, 7].filter((r) => !picks.includes(r)).map((r) => r + 1);
        side.replaceChildren(h("p", null, h("span", { class: "badge teach" }, "Teaching draw"), " on real runs."),
          h("p", { class: "mono big" }, `indices = [${picks.map((k) => k + 1).join(", ")}]`),
          h("p", null, missing.length ? `Left out this time: run ${missing.join(", ")}.` : "Every run was picked once."),
          i === 3 ? h("p", { class: "muted" }, "Code: indices = rng.integers(n, size=n); paths = samples[indices] — one index vector for all times and species.") : "");
      } else if (i === 4) {
        const res = bootstrapSDs();
        main.replaceChildren(bootHist(res));
        const official = V.sd_se_platform[ti][sp];
        side.replaceChildren(h("p", null, h("span", { class: "badge teach" }, "Live in your browser"), ` ${B} resamples of the 500 platform runs.`),
          h("table", { class: "data" }, h("tbody", null,
            h("tr", null, h("td", { class: "l" }, "observed SD"), h("td", null, fx(res.observed, 3))),
            h("tr", { class: "pick" }, h("td", { class: "l" }, "SE of the SD (browser)"), h("td", null, fx(res.se, 3))),
            h("tr", null, h("td", { class: "l" }, "SE of the SD (platform, PCG64 seed 7101)"), h("td", null, fx(official, 3))))),
          h("p", { class: "muted" }, "The two SEs differ slightly because the browser uses different random draws. Both estimate the same uncertainty."));
      } else {
        const zp = zPlot();
        main.replaceChildren(zp.svg);
        side.replaceChildren(h("p", null, h("span", { class: "badge real" }, "Platform data"), " pointwise SD z-curve from V2."),
          h("table", { class: "data" }, h("tbody", null,
            h("tr", null, h("td", { class: "l" }, `z at t = ${t}`), h("td", null, fx(zp.now, 3))),
            h("tr", { class: "pick" }, h("td", { class: "l" }, "points within ±2"), h("td", null, `${zp.inside} of ${zp.total} (${fx((100 * zp.inside) / zp.total, 1)}%)`)))),
          h("p", { class: "muted" }, "About 5% of points can fall outside ±2 by chance, and neighbouring times move together. So the curve locates differences; the whole-run permutation test decides PASS or FAIL."));
      }
    }
    return { steps, show };
  },
});
