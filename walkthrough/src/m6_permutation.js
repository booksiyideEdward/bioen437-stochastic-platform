/* 06 · Permutation test (V2, V2b): shuffle whole runs, build the null distribution of M and S. */
WT.module({
  id: "permutation", num: "06", title: "Permutation (V2, V2b)", short: "Permutation",
  blurb: "Shuffle whole runs between the two simulators to build the null distribution of the largest z, then read the V2, V2b and positive-control p-values.",
  badges: [["real", "V2 / V2b runs · statistics recomputed in the browser"]],
  build(ctx) {
    /* ---------- teaching example: six cards, two times ---------- */
    const CARDS = [[1, 2], [2, 4], [3, 6], [4, 8], [5, 10], [6, 12]];
    const OBSERVED = [0, 1, 2];
    const others = (g) => [0, 1, 2, 3, 4, 5].filter((i) => !g.includes(i));
    function cardStats(group) {
      const rest = others(group), rows = [];
      let M = 0;
      for (let t = 0; t < 2; t++) {
        const a = group.map((i) => CARDS[i][t]), b = rest.map((i) => CARDS[i][t]);
        const ma = mean(a), mb = mean(b), se = Math.sqrt((sampleSD(a) ** 2 + sampleSD(b) ** 2) / 3);
        const z = ma === mb ? 0 : (ma - mb) / se;
        rows.push({ ma, mb, se, z });
        M = Math.max(M, Math.abs(z));
      }
      return { M, rows, rest };
    }
    const SPLITS = [];
    for (let a = 0; a < 6; a++) for (let b = a + 1; b < 6; b++) for (let c = b + 1; c < 6; c++) SPLITS.push([a, b, c]);
    const obs = cardStats(OBSERVED);

    /* ---------- real data: the same statistics as stochsim.permutation ---------- */
    const SETS = {
      v2: { name: "V2", label: "V2 · A → B chain", P: DATA.v2.platform, R: DATA.v2.reference, grid: DATA.v2.grid, species: DATA.v2.species, official: DATA.v2.official, seed: DATA.v2.permutation_seed },
      v2b: { name: "V2b", label: "V2b · Section 2 model", P: DATA.v2b.platform, R: DATA.v2b.reference, grid: DATA.v2b.grid, species: DATA.v2b.species, official: DATA.v2b.official, seed: DATA.v2b.permutation_seed },
      k3: { name: "V2b with k3 doubled", label: "V2b with k3 doubled", P: DATA.v2b_k3.platform, R: DATA.v2b.reference, grid: DATA.v2b.grid, species: DATA.v2b.species, official: DATA.v2b_k3.official, seed: 7003 },
    };
    const KEYS = ["v2", "v2b"];  /* step 7 always shows the k3 control */
    const prepared = {};
    function prepare(key) {
      if (prepared[key]) return prepared[key];
      const set = SETS[key], P = unpack(set.P), R = unpack(set.R);
      const n = P.n, T = P.t, K = P.k, cols = (T - 1) * K, rows = 2 * n;
      const pool = new Float64Array(rows * cols);
      for (let r = 0; r < rows; r++) {
        const src = r < n ? P : R, rr = r < n ? r : r - n;
        for (let t = 1; t < T; t++) for (let k = 0; k < K; k++) pool[r * cols + (t - 1) * K + k] = src.at(rr, t, k);
      }
      const first = pool.slice(0, cols), shift = new Float64Array(cols);
      for (let i = 0; i < pool.length; i++) pool[i] -= first[i % cols];
      for (let r = 0; r < rows; r++) for (let c = 0; c < cols; c++) shift[c] += pool[r * cols + c];
      for (let c = 0; c < cols; c++) shift[c] = Math.round(shift[c] / rows);
      for (let i = 0; i < pool.length; i++) pool[i] -= shift[i % cols];
      const sdse = new Float64Array(cols), tot = new Float64Array(cols), totSq = new Float64Array(cols), sq = new Float64Array(pool.length);
      for (let i = 0; i < pool.length; i++) sq[i] = pool[i] * pool[i];
      for (let c = 0; c < cols; c++) {
        let mu = 0;
        for (let r = 0; r < rows; r++) mu += pool[r * cols + c];
        mu /= rows;
        let m2 = 0, m4 = 0;
        for (let r = 0; r < rows; r++) { const d = pool[r * cols + c] - mu; m2 += d * d; m4 += d * d * d * d; tot[c] += pool[r * cols + c]; totSq[c] += sq[r * cols + c]; }
        m2 /= rows; m4 /= rows;
        const kurt = m2 > 0 ? m4 / (m2 * m2) : 0, pooledSd = Math.sqrt((m2 * rows) / (rows - 1));
        sdse[c] = pooledSd * Math.sqrt(Math.max(kurt - (n - 3) / (n - 1), 1 / n) / (2 * n));
      }
      const sP = new Float64Array(cols), sqP = new Float64Array(cols);
      for (let r = 0; r < n; r++) for (let c = 0; c < cols; c++) { sP[c] += pool[r * cols + c]; sqP[c] += sq[r * cols + c]; }
      const prep = { key, set, n, T, K, cols, rows, pool, sq, sdse, tot, totSq };
      prep.observed = scores(prep, sP, sqP);
      prepared[key] = prep;
      return prep;
    }
    function scores(prep, sP, sqP) {
      const { n, cols, tot, totSq, sdse } = prep;
      let zMax = -1, sMax = -1, zIdx = 0, sIdx = 0;
      for (let c = 0; c < cols; c++) {
        const sR = tot[c] - sP[c], sqR = totSq[c] - sqP[c];
        const varP = Math.max(sqP[c] - (sP[c] * sP[c]) / n, 0) / (n - 1);
        const varR = Math.max(sqR - (sR * sR) / n, 0) / (n - 1);
        const diff = (sP[c] - sR) / n;
        const z = diff === 0 ? 0 : Math.abs(diff / Math.sqrt((varP + varR) / n));
        const zs = sdse[c] > 0 ? Math.abs((Math.sqrt(varP) - Math.sqrt(varR)) / sdse[c]) : 0;
        if (z > zMax) { zMax = z; zIdx = c; }
        if (zs > sMax) { sMax = zs; sIdx = c; }
      }
      return { zMax, sMax, zIdx, sIdx };
    }
    const where = (prep, c) => ({ time: prep.set.grid[Math.floor(c / prep.K) + 1], species: prep.set.species[c % prep.K] });

    async function shuffles(prep, B, tok, onChunk) {
      const rng = teachRng(4242 + B), idx = Int32Array.from({ length: prep.rows }, (_, i) => i);
      const nullM = new Float64Array(B), nullS = new Float64Array(B);
      const sP = new Float64Array(prep.cols), sqP = new Float64Array(prep.cols);
      const chunk = Math.max(5, Math.round(8e6 / (prep.n * prep.cols * 2)));
      let b = 0;
      while (b < B) {
        const stop = Math.min(B, b + chunk);
        for (; b < stop; b++) {
          for (let i = 0; i < prep.n; i++) { const j = i + rng.int(prep.rows - i); const t = idx[i]; idx[i] = idx[j]; idx[j] = t; }
          sP.fill(0); sqP.fill(0);
          for (let i = 0; i < prep.n; i++) {
            const base = idx[i] * prep.cols;
            for (let c = 0; c < prep.cols; c++) { sP[c] += prep.pool[base + c]; sqP[c] += prep.sq[base + c]; }
          }
          const sc = scores(prep, sP, sqP);
          nullM[b] = sc.zMax; nullS[b] = sc.sMax;
        }
        onChunk(b, nullM.subarray(0, b), nullS.subarray(0, b));
        if (!(await new Promise((r) => requestAnimationFrame(() => r(WT.alive(tok)))))) return null;
      }
      return { nullM, nullS };
    }

    /* ---------- layout ---------- */
    const main = h("div", { class: "pm-main" }), side = h("div", { class: "pm-side" });
    ctx.visual.append(main, side);
    let key = "v2", chosen = "v2", B = 999, current = 0, shuffleSeed = 1, split = OBSERVED.slice(), history = [];
    const setSeg = segmented(KEYS.map((k) => SETS[k].label), 0, (i) => { chosen = KEYS[i]; redraw(); });
    const bSeg = segmented(["999", "9,999"], 0, (i) => { B = [999, 9999][i]; redraw(); });
    const runBtn = h("button", { class: "btn primary", type: "button" }, "Run shuffles");
    const shuffleBtn = h("button", { class: "btn primary", type: "button" }, "Shuffle labels");
    const dataLabel = h("label", null, "Data", setSeg.el);
    const realControls = h("span", { class: "pm-controls" }, dataLabel, h("label", null, "Shuffles B", bSeg.el), runBtn);
    ctx.controls.append(shuffleBtn, realControls);
    shuffleBtn.onclick = () => {
      const rng = teachRng(31 + shuffleSeed++), order = [0, 1, 2, 3, 4, 5];
      for (let i = 0; i < 3; i++) { const j = i + rng.int(6 - i); [order[i], order[j]] = [order[j], order[i]]; }
      split = order.slice(0, 3).sort();
      history.push(cardStats(split).M);
      teach(2);
    };
    runBtn.onclick = () => { const tok = ctx.cancel(); realRun(tok); };

    function cardView(group) {
      const rest = others(group);
      const card = (i, cls) => h("div", { class: `pm-card ${cls}` }, h("b", null, `run ${i + 1}`),
        h("div", { class: "mono" }, `t₁: ${CARDS[i][0]}`), h("div", { class: "mono" }, `t₂: ${CARDS[i][1]}`));
      return h("div", { class: "pm-cards" },
        h("div", { class: "pm-row" }, h("span", { class: "pm-lab p" }, "Platform"), group.map((i) => card(i, "p"))),
        h("div", { class: "pm-row" }, h("span", { class: "pm-lab r" }, "Reference"), rest.map((i) => card(i, "r"))));
    }
    function statTable(st) {
      return h("table", { class: "data" },
        h("thead", null, h("tr", null, h("th", { class: "l" }, "time"), h("th", null, "mean P"), h("th", null, "mean R"), h("th", null, "SE"), h("th", null, "|z|"))),
        h("tbody", null, st.rows.map((r, t) => h("tr", null, h("td", { class: "l" }, `t${t ? "₂" : "₁"}`), h("td", null, fx(r.ma, 2)), h("td", null, fx(r.mb, 2)),
          h("td", null, fx(r.se, 3)), h("td", null, fx(Math.abs(r.z), 3)))),
          h("tr", { class: "pick" }, h("td", { class: "l", colspan: 4 }, "M = largest |z|"), h("td", null, fx(st.M, 3)))));
    }
    function dotPlot(values, observed, label) {
      const p = plot({ width: 560, height: 230, x: [0, 4], y: [0, 12], xlabel: label, yticks: [], margin: { l: 20, r: 10, b: 40 } });
      const stacks = {};
      values.forEach((v) => {
        const k = v.toFixed(2); stacks[k] = (stacks[k] || 0) + 1;
        const hit = v >= observed - 1e-9;
        p.layer.append(s("circle", { cx: p.X(v), cy: p.Y(stacks[k] * 1.6 - 0.6), r: 8, fill: hit ? COLOR.red : COLOR.blue, opacity: 0.8 }));
      });
      p.layer.append(s("line", { x1: p.X(observed), x2: p.X(observed), y1: p.Y(0), y2: p.Y(12), stroke: COLOR.ink, "stroke-width": 2, "stroke-dasharray": "5 4" }),
        s("text", { x: p.X(observed) - 6, y: p.Y(11), "text-anchor": "end", class: "tick" }, `observed M = ${fx(observed, 3)}`));
      return p.svg;
    }

    function teach(i) {
      if (i <= 1) {
        main.replaceChildren(h("div", { class: "pm-teach" }, cardView(OBSERVED), statTable(obs)));
        side.replaceChildren(h("p", null, h("span", { class: "badge teach" }, "Teaching example"), " six runs, one species, two times."),
          i === 0 ? h("p", null, "If both simulators produce runs from the same distribution, a run's label tells us nothing: any 3 of the 6 runs could have been the platform's.")
            : h("p", null, `z = (mean P − mean R) / √(s²_P/3 + s²_R/3). The second time doubles every count, so |z| is the same. M = ${fx(obs.M, 3)}.`),
          h("p", { class: "muted" }, "A run is a card: its values at every time (and every species) move together."));
      } else if (i === 2) {
        const st = cardStats(split);
        main.replaceChildren(h("div", { class: "pm-teach" }, cardView(split), statTable(st)));
        side.replaceChildren(h("p", null, h("span", { class: "badge teach" }, "Teaching example"), " deal the six cards again at random, 3 and 3, without replacement."),
          h("p", { class: "big" }, `This split: M = ${fx(st.M, 3)}`),
          h("p", null, history.length ? `Shuffled so far: ${history.map((m) => fx(m, 2)).join(", ")}` : "Press Shuffle labels."),
          h("p", { class: "muted" }, `The observed split gave ${fx(obs.M, 3)}. Shuffles are usually much smaller.`));
      } else {
        const values = SPLITS.map((g) => cardStats(g).M);
        const count = values.filter((v) => v >= obs.M - 1e-9).length;
        main.replaceChildren(dotPlot(values, obs.M, "M for each of the 20 ways to split six runs 3 + 3"));
        side.replaceChildren(h("p", null, h("span", { class: "badge teach" }, "Teaching example"), " all 20 splits."),
          h("p", { class: "big" }, `${count} of 20 splits reach M ≥ ${fx(obs.M, 2)}: p = ${count}/20 = ${fx(count / 20, 2)}`),
          h("p", null, "The two red dots are the observed split and the same split with the labels swapped."),
          h("p", { class: "muted" }, "With 1,000 runs there are far too many splits to list, so the platform draws 9,999 at random: p = (1 + count) / (1 + 9,999)."));
      }
    }

    function histogram(values, observed, label, color) {
      const hi = Math.max(observed, ...values) * 1.08 || 1, bins = 40, w = hi / bins, counts = Array(bins).fill(0);
      for (const v of values) counts[Math.min(bins - 1, Math.floor(v / w))] += 1;
      const p = plot({ width: 420, height: 230, x: [0, hi], y: [0, Math.max(1, ...counts) * 1.1], xlabel: label, ylabel: "shuffles", margin: { l: 48, r: 10, b: 40 } });
      counts.forEach((c, i) => p.layer.append(s("rect", { x: p.X(i * w) + 0.5, y: p.Y(c), width: Math.max(1, p.X((i + 1) * w) - p.X(i * w) - 1), height: p.Y(0) - p.Y(c), fill: color, opacity: 0.55 })));
      p.layer.append(s("line", { x1: p.X(observed), x2: p.X(observed), y1: p.Y(0), y2: p.m.t, stroke: COLOR.red, "stroke-width": 2.5 }),
        s("text", { x: Math.min(p.X(observed) + 5, p.width - 80), y: p.m.t + 12, class: "tick", fill: COLOR.red }, `observed ${fx(observed, 2)}`));
      return p.svg;
    }
    function realTable(prep, res, done) {
      const o = prep.observed, off = prep.set.official, mWhere = where(prep, o.zIdx), sWhere = where(prep, o.sIdx);
      const pOf = (nul, obsv) => { let c = 0; for (const v of nul) if (v >= obsv) c += 1; return (1 + c) / (1 + nul.length); };
      const pm = res ? pOf(res.m, o.zMax) : null, ps = res ? pOf(res.s, o.sMax) : null;
      const pass = (a, b) => (a >= 0.01 && b >= 0.01);
      return h("table", { class: "data pm-table" },
        h("thead", null, h("tr", null, h("th", { class: "l" }, ""), h("th", null, "observed"), h("th", { class: "l" }, "where"),
          h("th", null, res ? `p · browser, B = ${res.m.length}${done ? "" : "…"}` : "p · browser"), h("th", null, `p · platform, B = ${off.M ? "9,999" : ""}`))),
        h("tbody", null,
          h("tr", null, h("td", { class: "l" }, "M · means"), h("td", null, fx(o.zMax, 3)), h("td", { class: "l" }, `${mWhere.species}, t = ${mWhere.time}`),
            h("td", null, pm == null ? "—" : fx(pm, 4)), h("td", null, fx(off.M.p_value, 4))),
          h("tr", null, h("td", { class: "l" }, "S · SDs"), h("td", null, fx(o.sMax, 3)), h("td", { class: "l" }, `${sWhere.species}, t = ${sWhere.time}`),
            h("td", null, ps == null ? "—" : fx(ps, 4)), h("td", null, fx(off.S.p_value, 4))),
          h("tr", { class: "pick" }, h("td", { class: "l" }, "decision"), h("td", { colspan: 2 }, "PASS needs both p ≥ 0.01"),
            h("td", null, pm == null || !done ? "" : pass(pm, ps) ? "PASS" : "FAIL"), h("td", null, pass(off.M.p_value, off.S.p_value) ? "PASS" : "FAIL"))));
    }
    function realStatic() {
      const prep = prepare(key), o = prep.observed, off = prep.set.official;
      const dm = Math.abs(o.zMax - off.M.observed), ds = Math.abs(o.sMax - off.S.observed);
      main.replaceChildren(h("div", { class: "pm-hists" }, histogram([], o.zMax, "M under shuffling", COLOR.blue), histogram([], o.sMax, "S under shuffling", COLOR.green)));
      side.replaceChildren(h("p", null, h("span", { class: "badge real" }, "Platform data"), ` ${prep.set.label}: ${prep.n} + ${prep.n} runs, ${prep.T - 1} times × ${prep.K} species.`),
        realTable(prep, null, false),
        h("p", { class: "note-line" }, `Recomputed here from the embedded runs. Difference from the platform's saved M and S: ${Math.max(dm, ds).toExponential(1)}.`));
    }
    async function realRun(tok) {
      const prep = prepare(key);
      const draw = (b, m, sNull, done) => {
        main.replaceChildren(h("div", { class: "pm-hists" }, histogram(m, prep.observed.zMax, "M under shuffling", COLOR.blue),
          histogram(sNull, prep.observed.sMax, "S under shuffling", COLOR.green)));
        side.replaceChildren(h("p", null, h("span", { class: "badge real" }, "Platform data"), ` ${prep.set.label}: shuffling whole runs in your browser.`),
          realTable(prep, { m, s: sNull }, done),
          h("p", { class: "note-line" }, done ? `Browser shuffles use their own random numbers, so p differs a little from the platform's PCG64 seed ${prep.set.seed}.`
            : `${b.toLocaleString("en-US")} of ${B.toLocaleString("en-US")} shuffles…`));
      };
      const res = await shuffles(prep, B, tok, (b, m, sNull) => draw(b, m, sNull, false));
      if (res) draw(B, res.nullM, res.nullS, true);
    }

    function redraw() { show(current, ctx.cancel()); }
    const steps = [
      { cap: `Null hypothesis: both simulators give runs from the same distribution. Then the labels <span class="k">platform / reference are exchangeable</span>.`, code: "permutation", mark: "pool" },
      { cap: `Observed split: runs 1–3 vs 4–6. At each time z = difference in means / SE; <span class="k">M = the largest |z|</span>.`, code: "scores", mark: "zmean" },
      { cap: `Shuffle: deal the runs into two groups at random, <span class="k">without replacement</span>, and recompute M.`, code: "permutation", mark: "shuffle" },
      { cap: `All 20 splits: M is at least as large as observed in 2 of them, so <span class="k">p = 2/20 = 0.10</span>.`, code: "peak", mark: ["count", "pvalue"] },
      { cap: () => { const o = SETS[key].official.M; return `Real ${SETS[key].name}: M and S recomputed here from 1,000 embedded runs match the platform: <span class="k">M = ${fx(o.observed, 3)} (${o.species}, t = ${o.time})</span>.`; }, code: "permutation", mark: ["sdse", "observed"] },
      { cap: `Shuffle whole runs 999 times: the null distributions of M and S. <span class="k">p = (1 + shuffles ≥ observed) / (1 + B)</span>.`, code: "permutation", mark: ["shuffle", "null"] },
      { cap: `Positive control: double k3 in the platform. M = ${fx(SETS.k3.official.M.observed, 1)} lies far beyond every shuffle, so <span class="k">p_M = 1/(1 + B)</span>: the error is caught.`, code: "peak", mark: "pvalue" },
    ];

    function show(i, tok) {
      current = i;
      shuffleBtn.style.display = i === 2 ? "" : "none";
      realControls.style.display = i >= 4 ? "" : "none";
      if (i === 2 && !history.length) { split = OBSERVED.slice(); }
      if (i < 4) return teach(i);
      key = i === 6 ? "k3" : chosen;
      dataLabel.style.display = i === 6 ? "none" : "";
      if (typeof steps[i].cap === "function") ctx.caption.innerHTML = steps[i].cap();
      if (i === 4) return realStatic();
      realStatic();
      realRun(tok);
    }
    return { steps, show };
  },
});
