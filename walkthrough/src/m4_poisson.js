/* 04 · Poisson (V1): variance equals mean, the interval for the ratio, and the saved V1 result. */
WT.module({
  id: "poisson", num: "04", title: "Poisson (V1)", short: "Poisson (V1)",
  blurb: "Draw Poisson samples with your own λ and N, see why variance/mean ≈ 1 and how wide its 95% interval is, then read the saved V1 result.",
  badges: [["teach", "Teaching draws"], ["saved", "V1 result from the saved summary"]],
  build(ctx) {
    const V = DATA.v1;
    const lam = (T) => (V.ks / V.kd) * (1 - Math.exp(-V.kd * T));
    let lambda = 100, N = 1000, seed = 1, over = false, current = 0;
    const logFact = [0];
    for (let k = 1; k <= 2000; k++) logFact.push(logFact[k - 1] + Math.log(k));
    const pmf = (k, l) => Math.exp(-l + k * Math.log(l) - logFact[k]);
    const halfWidth = (n) => 1.96 * Math.sqrt(2 / (n - 1));

    const main = h("div", { class: "po-main" }), side = h("div", { class: "po-side" });
    const grid = h("div", { class: "po-grid" }, main, side);
    ctx.visual.append(grid);

    const lSlider = h("input", { type: "range", min: 1, max: 200, value: lambda });
    const lOut = h("output", null, lambda);
    lSlider.oninput = () => { lambda = +lSlider.value; lOut.textContent = lambda; redraw(); };
    const NS = [50, 100, 200, 500, 1000, 2000, 5000];
    const nSeg = segmented(NS.map(String), NS.indexOf(N), (i) => { N = NS[i]; redraw(); });
    const again = h("button", { class: "btn primary", type: "button", onclick: () => { seed += 1; redraw(); } }, "Draw again");
    const overBox = h("input", { type: "checkbox" });
    overBox.onchange = () => { over = overBox.checked; redraw(); };
    const teachControls = h("span", { class: "po-controls" },
      h("label", null, "λ", lSlider, lOut), h("label", null, "Runs N", nSeg.el), again,
      h("label", null, overBox, "Over-dispersed simulator (half the runs use 0.9λ, half 1.1λ)"));
    ctx.controls.append(teachControls);

    function draws(n, l, sd, mixed) {
      const rng = teachRng(9000 + sd), out = new Array(n);
      for (let i = 0; i < n; i++) out[i] = rng.poisson(mixed ? l * (i % 2 ? 0.9 : 1.1) : l);
      return out;
    }
    function summary(x) {
      const m = mean(x), v = sampleSD(x) ** 2, ratio = v / m, w = halfWidth(x.length);
      return { m, v, ratio, lo: ratio - w, hi: ratio + w, ok: ratio - w <= 1 && 1 <= ratio + w };
    }

    function histogram(x) {
      const lo = Math.min(...x), hi = Math.max(...x);
      const width = Math.max(1, Math.ceil((hi - lo + 1) / 45));
      const start = lo - (lo % width), bins = [];
      for (let b = start; b <= hi; b += width) bins.push({ b, n: 0, e: 0 });
      for (const v of x) bins[Math.floor((v - start) / width)].n += 1;
      for (const bin of bins) for (let k = bin.b; k < bin.b + width; k++) bin.e += x.length * pmf(k, lambda);
      const ymax = Math.max(...bins.map((b) => Math.max(b.n, b.e))) * 1.08;
      const p = plot({ width: 560, height: 300, x: [start - 0.5 * width, start + bins.length * width - 0.5 * width], y: [0, ymax],
        xlabel: "final count", ylabel: "number of runs", margin: { l: 52, r: 10, b: 40 } });
      for (const bin of bins) {
        p.layer.append(s("rect", { x: p.X(bin.b - 0.5 * width) + 0.5, y: p.Y(bin.n), width: Math.max(1, p.X(bin.b + 0.5 * width) - p.X(bin.b - 0.5 * width) - 1),
          height: p.Y(0) - p.Y(bin.n), fill: over ? COLOR.red : COLOR.blue, opacity: 0.55 }));
      }
      p.layer.append(s("polyline", { points: bins.map((bin) => `${p.X(bin.b + (width - 1) / 2)},${p.Y(bin.e)}`).join(" "),
        fill: "none", stroke: COLOR.ink, "stroke-width": 2 }));
      p.layer.append(s("text", { x: p.width - 14, y: 22, "text-anchor": "end", class: "tick" }, `line: Poisson(${lambda}) expected counts`));
      return p.svg;
    }

    function readout(st) {
      return h("table", { class: "data po-read" }, h("tbody", null,
        h("tr", null, h("td", { class: "l" }, "sample mean"), h("td", null, fx(st.m, 2))),
        h("tr", null, h("td", { class: "l" }, "sample variance"), h("td", null, fx(st.v, 2))),
        h("tr", { class: "pick" }, h("td", { class: "l" }, "variance / mean"), h("td", null, fx(st.ratio, 4))),
        h("tr", null, h("td", { class: "l" }, "95% interval"), h("td", null, `${fx(st.lo, 4)} – ${fx(st.hi, 4)}`)),
        h("tr", null, h("td", { class: "l" }, "contains 1?"), h("td", null, h("span", { class: `badge ${st.ok ? "real" : "fail"}` }, st.ok ? "yes · PASS" : "no · FAIL")))));
    }

    function intervals() {
      const reps = 100, w = halfWidth(N), rows = [];
      let covered = 0;
      for (let r = 0; r < reps; r++) {
        const st = summary(draws(N, lambda, seed * 1000 + r, over));
        if (st.ok) covered += 1;
        rows.push(st);
      }
      const lo = Math.min(0.6, ...rows.map((r) => r.lo)), hi = Math.max(1.4, ...rows.map((r) => r.hi));
      const p = plot({ width: 560, height: 300, x: [lo, hi], y: [0, reps + 1], xlabel: "variance / mean with its 95% interval",
        yticks: [], margin: { l: 20, r: 10, b: 40 } });
      p.layer.append(s("line", { x1: p.X(1), x2: p.X(1), y1: p.Y(0), y2: p.Y(reps + 1), stroke: COLOR.ink, "stroke-width": 1.5 }));
      rows.forEach((r, i) => {
        const y = p.Y(i + 1), c = r.ok ? COLOR.blue : COLOR.red;
        p.layer.append(s("line", { x1: p.X(r.lo), x2: p.X(r.hi), y1: y, y2: y, stroke: c, "stroke-width": 1.6, opacity: 0.8 }),
          s("circle", { cx: p.X(r.ratio), cy: y, r: 1.8, fill: c }));
      });
      return { svg: p.svg, covered, reps, w };
    }

    function realResult() {
      side.replaceChildren(h("img", { src: V.figure, alt: "Saved V1 figure", class: "po-figure" }));
      main.replaceChildren(
        h("p", null, h("span", { class: "badge saved" }, "Saved result"), ` N = ${V.N} runs, master seed ${V.seed}, birth–death with ks = ${V.ks}, kd = ${V.kd}.`),
        h("table", { class: "data po-real" },
          h("thead", null, h("tr", null, h("th", null, "T"), h("th", null, "λ"), h("th", null, "mean"), h("th", null, "variance"), h("th", null, "var/mean"), h("th", null, "95% interval"))),
          h("tbody", null, V.cases.map((c) => h("tr", { class: c.passed ? "pick" : null },
            h("td", null, c.T), h("td", null, fx(c.poisson_lambda, 2)), h("td", null, fx(c.mean, 3)), h("td", null, fx(c.sample_variance, 3)),
            h("td", null, fx(c.variance_mean_ratio, 4)), h("td", null, `${fx(c.ci95[0], 4)} – ${fx(c.ci95[1], 4)}`))))),
        h("p", null, h("span", { class: `badge ${V.passed ? "real" : "fail"}` }, V.passed ? "PASS" : "FAIL"),
          " Both intervals contain 1, and the histograms match the Poisson curves."),
        h("p", { class: "note-line" }, `Interval: ${V.ci_method}. Half-width for N = ${V.N}: ${fx(halfWidth(V.N), 4)}.`));
    }

    function lambdaCurve() {
      const p = plot({ width: 560, height: 300, x: [0, 200], y: [0, 110], xlabel: "end time T", ylabel: "expected count λ(T)",
        margin: { l: 56, r: 10, b: 40 } });
      const pts = [];
      for (let t = 0; t <= 200; t += 1) pts.push(`${p.X(t)},${p.Y(lam(t))}`);
      p.layer.append(s("polyline", { points: pts.join(" "), fill: "none", stroke: COLOR.blue, "stroke-width": 2.5 }));
      for (const T of [100, 200]) {
        p.layer.append(s("circle", { cx: p.X(T), cy: p.Y(lam(T)), r: 6, fill: COLOR.red }),
          s("text", { x: p.X(T) - 6, y: p.Y(lam(T)) + 24, "text-anchor": "end", class: "tick" }, `T = ${T}: λ = ${fx(lam(T), 3)}`));
      }
      main.replaceChildren(p.svg);
      side.replaceChildren(
        h("p", null, h("strong", null, "∅ → A at ks = 10;  A → ∅ at kd = 0.1 per molecule.")),
        h("p", null, "Molecules are born at random times and each survives independently, so the count at T is Poisson with mean"),
        h("p", { class: "po-formula" }, "λ(T) = (ks / kd) · (1 − e^(−kd·T))"),
        h("p", { class: "muted" }, "By T = 100 the system is at steady state: λ ≈ ks/kd = 100. V1 checks the spread of the final counts, not just their mean."));
    }

    function redraw() { show(current, ctx.cancel()); }
    const steps = [
      { cap: `V1 model: A is made at rate ks = 10 and each A decays at kd = 0.1. At time T the count is <span class="k">Poisson with mean λ ≈ 100</span>.`, code: "v1", mark: ["setup", "lambda"] },
      { cap: `For a Poisson count <span class="k">variance = mean</span>, so variance/mean should be close to 1. Try other λ and N.`, code: "v1", mark: "ratio" },
      { cap: () => `With N runs the ratio is itself noisy: <span class="k">95% interval = ratio ± 1.96·√(2/(N−1))</span> (± ${fx(halfWidth(N), 3)} at N = ${N}).`, code: "v1", mark: "ci" },
      { cap: `A simulator with extra noise fails: when runs differ in λ, variance > mean and the interval <span class="k">excludes 1</span>.`, code: "v1", mark: ["ratio", "ci"] },
      { cap: `Platform result, N = 1,000: T = 100 gives 0.9884 [0.9007, 1.0761]; T = 200 gives 1.0081 [0.9204, 1.0958]. <span class="k">Both contain 1: PASS.</span>`, code: "v1", mark: ["ci", "pass"] },
    ];

    function show(i, tok) {
      current = i;
      teachControls.style.display = i >= 1 && i <= 3 ? "" : "none";
      grid.classList.toggle("single", i === 4);
      if (i === 3 && !over) { over = true; overBox.checked = true; }
      if (i < 3 && over && !overBox.dataset.user) { over = false; overBox.checked = false; }
      ctx.caption.innerHTML = typeof steps[i].cap === "function" ? steps[i].cap() : steps[i].cap;
      if (i === 0) return lambdaCurve();
      if (i === 4) return realResult();
      if (i === 2) {
        const f = intervals(), st = summary(draws(N, lambda, seed, over));
        main.replaceChildren(f.svg);
        side.replaceChildren(h("p", null, h("span", { class: "badge teach" }, "Teaching draws"), ` 100 repeats of N = ${N} runs with λ = ${lambda}${over ? " (over-dispersed)" : ""}.`),
          h("p", { class: "big" }, `${f.covered} of ${f.reps} intervals contain 1.`),
          h("p", { class: "muted" }, over ? "With extra spread the ratio sits near 1 + 0.01·λ, so the intervals miss 1." : "About 95 of 100 is what a correct simulator should give."),
          readout(st));
        return;
      }
      const x = draws(N, lambda, seed, over);
      main.replaceChildren(histogram(x));
      side.replaceChildren(h("p", null, h("span", { class: "badge teach" }, "Teaching draws"), ` N = ${N} samples, λ = ${lambda}${over ? ", over-dispersed" : ""}.`),
        readout(summary(x)),
        h("p", { class: "muted" }, over ? "Half the runs use 0.9λ and half 1.1λ: the variance adds (0.1λ)², so the ratio is about 1 + 0.01λ."
          : "Press Draw again: the ratio moves around 1 by about the interval half-width."));
    }
    overBox.addEventListener("change", () => { overBox.dataset.user = "1"; });
    return { steps, show };
  },
});
