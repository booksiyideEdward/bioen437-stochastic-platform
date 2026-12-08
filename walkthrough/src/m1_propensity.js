/* 01 · Propensity: four kinds of mass-action reaction, molecule pairing, and live shares. */
WT.module({
  id: "propensity", num: "01", title: "Propensity", short: "Propensity",
  blurb: "Count the reactant combinations for the four kinds of reaction, then move the counts and watch each reaction's chance to fire next.",
  badges: [["real", "Section 2 model · checked against stochsim.ssa"]],
  build(ctx) {
    const M = DATA.model, R = M.reactions, order = M.order, fixed = new Set(M.fixed);
    const RC = ["#1a73e8", "#12b5cb", "#d93025", "#1e8e3e", "#a142f4", "#f9ab00"];
    const start = order.map((sp) => M.initial[sp]);
    const counts = start.slice();
    let picN = 5, current = 0;

    /* The same rule as stochsim.ssa.propensities, checked against the platform's values below. */
    const combos = (r, c) => {
      const [i, j] = r.slots;
      if (i === -1) return 1;
      if (j === -1) return c[i];
      if (i === j) return (c[i] * (c[i] - 1)) / 2;
      return c[i] * c[j];
    };
    const platformA = DATA.gillespie.firings[0].a;
    const agrees = R.every((r, k) => Math.abs(r.k * combos(r, start) - platformA[k]) <= 1e-12 * Math.max(1, platformA[k]));
    if (!agrees) console.error("Propensity mirror differs from stochsim.ssa at the initial state.");

    const name = (sp) => (fixed.has(sp) ? `$${sp}` : sp);
    const side = (txt) => (txt === "∅" ? "∅" : txt.split(" + ").map((t) => { const p = t.split(" "); const sp = p.pop(); return [...p, name(sp)].join(" "); }).join(" + "));
    const KINDS = [
      ["synthesis", "No reactant", "1", "k", "J4: ∅ → A"],
      ["first", "One reactant X", "X", "k·X", "J2: C → A + B · J5: D → ∅ · J6: $X → A"],
      ["hetero", "Two different, A + B", "A·B", "k·A·B", "J1: A + B → C"],
      ["homo", "Two of the same, 2 A", "A(A−1)/2", "k·A(A−1)/2", "J3: 2 A → D"],
    ];
    const kindRows = KINDS.map(([kind, label, combo, formula, eg]) => h("tr", { "data-kind": kind },
      h("td", { class: "l" }, label), h("td", { class: "mono" }, combo), h("td", { class: "mono" }, formula), h("td", { class: "l muted" }, eg)));
    const kindTable = h("table", { class: "data p-kinds" },
      h("thead", null, h("tr", null, h("th", { class: "l" }, "Reactants"), h("th", null, "Combinations"), h("th", null, "Propensity aⱼ"), h("th", { class: "l" }, "In the Section 2 model"))),
      h("tbody", null, kindRows));

    const pic = h("div", { class: "p-pic" });
    const picNote = h("div", { class: "p-picnote" });
    const modelRows = R.map((r, j) => h("tr", null,
      h("td", { class: "l mono", style: { color: RC[j], fontWeight: 650 } }, r.name),
      h("td", { class: "l" }, `${side(r.left)} → ${side(r.right)}`),
      h("td", { class: "l p-form" }), h("td", { class: "mono p-a" }), h("td", { class: "mono p-share" }),
      h("td", { class: "p-barcell" }, h("div", { class: "p-bar", style: { background: RC[j] } }))));
    const a0El = h("td", { class: "mono p-a" });
    const modelTable = h("table", { class: "data p-model" },
      h("thead", null, h("tr", null, h("th", { class: "l" }, ""), h("th", { class: "l" }, "Reaction"), h("th", { class: "l" }, "k × combinations"),
        h("th", null, "aⱼ"), h("th", null, "aⱼ / a₀"), h("th", { class: "l" }, "chance to fire next"))),
      h("tbody", null, modelRows, h("tr", { class: "p-total" }, h("td"), h("td", { class: "l", colspan: 2 }, "a₀ = total"), a0El, h("td", { class: "mono" }, "1"), h("td"))));
    const modelPanel = h("div", { class: "panel p-modelpanel" }, h("h4", null, "All six reactions at the counts below"), modelTable,
      h("div", { class: "note-line" }, agrees ? "At the starting counts these values equal stochsim.ssa.propensities exactly." : "Check failed: see console."));
    ctx.visual.append(h("div", { class: "p-top" }, h("div", { class: "panel" }, h("h4", null, "Counting combinations"), pic, picNote),
      h("div", { class: "panel p-kindpanel" }, h("h4", null, "Four kinds of reaction"), kindTable)), modelPanel);

    /* Controls: picture size for the pairing views, model counts for the live table. */
    const picSlider = h("input", { type: "range", min: 2, max: 9, value: picN });
    const picOut = h("output", null, picN);
    picSlider.oninput = () => { picN = +picSlider.value; picOut.textContent = picN; drawPicture(KIND_OF_STEP[current], false); };
    const picLabel = h("label", null, "Molecules in the picture", picSlider, picOut);
    const countLabels = order.map((sp, i) => {
      const slider = h("input", { type: "range", min: 0, max: 200, value: counts[i] });
      const out = h("output", null, counts[i]);
      slider.oninput = () => { counts[i] = +slider.value; out.textContent = counts[i]; drawModel(); };
      return h("label", { style: { color: COLOR[sp] } }, name(sp), slider, out);
    });
    const reset = h("button", { class: "btn", type: "button", onclick: () => {
      start.forEach((v, i) => { counts[i] = v; countLabels[i].querySelector("input").value = v; countLabels[i].querySelector("output").textContent = v; });
      drawModel();
    } }, "Reset counts");
    const countBox = h("span", { class: "p-counts" }, countLabels, reset);
    ctx.controls.append(picLabel, countBox);

    function drawModel() {
      const a = R.map((r) => r.k * combos(r, counts));
      const a0 = a.reduce((x, y) => x + y, 0);
      R.forEach((r, j) => {
        const [i, k] = r.slots;
        const cells = modelRows[j].children;
        let text;
        if (r.kind === "synthesis") text = `${r.k}`;
        else if (r.kind === "first") text = `${r.k} × ${counts[i]}`;
        else if (r.kind === "hetero") text = `${r.k} × ${counts[i]} × ${counts[k]}`;
        else text = `${r.k} × ${counts[i]} × ${counts[i] - 1} / 2`;
        cells[2].textContent = text;
        cells[3].textContent = String(+a[j].toFixed(4));
        cells[4].textContent = a0 > 0 ? fx(a[j] / a0, 3) : "—";
        cells[5].firstChild.style.width = a0 > 0 ? `${(100 * a[j]) / a0}%` : "0";
      });
      a0El.textContent = String(+a0.toFixed(4));
    }

    function drawPicture(kind, animated) {
      const W = 420, H = 250, svg = s("svg", { viewBox: `0 0 ${W} ${H}`, class: "plot" });
      const dot = (x, y, sp, label) => [s("circle", { cx: x, cy: y, r: 13, fill: COLOR[sp] || COLOR.grey }),
        s("text", { x, y: y + 4.5, "text-anchor": "middle", fill: "#fff", "font-size": 12, "font-weight": 700 }, label)];
      const lines = [];
      let note = "";
      if (kind === "synthesis") {
        svg.append(s("text", { x: 120, y: 132, "font-size": 40, fill: COLOR.grey, "text-anchor": "middle" }, "∅"),
          s("line", { x1: 150, y1: 120, x2: 255, y2: 120, stroke: COLOR.ink, "stroke-width": 3, "marker-end": "" }),
          s("polygon", { points: "255,112 271,120 255,128", fill: COLOR.ink }), ...dot(300, 120, "A", "A"));
        note = "Nothing has to meet: one way to fire, so aⱼ = k, whatever the counts.";
      } else if (kind === "first") {
        const n = picN;
        for (let i = 0; i < n; i++) {
          const x = 40 + (i * (W - 80)) / Math.max(1, n - 1);
          svg.append(...dot(x, 80, "D", "D"));
          lines.push(s("line", { x1: x, y1: 96, x2: x, y2: 170, stroke: COLOR.D, "stroke-width": 2.5, opacity: 0.8 }));
        }
        svg.append(s("text", { x: W / 2, y: 210, "text-anchor": "middle", "font-size": 15, fill: COLOR.ink }, `${n} D molecules → ${n} independent ways to react`));
        note = `Each molecule can react on its own, so aⱼ = k × count. A fixed species such as X also counts here.`;
      } else if (kind === "hetero") {
        const n = picN, m = 3;
        const ya = (i) => 30 + (i * 190) / Math.max(1, n - 1), yb = (i) => 30 + (i * 190) / Math.max(1, m - 1);
        for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) {
          lines.push(s("line", { x1: 110, y1: ya(i), x2: 310, y2: yb(j), stroke: COLOR.ink, "stroke-width": 1.4, opacity: 0.55 }));
        }
        note = `Every A can meet every B: ${n} × ${m} = ${n * m} pairs, so aⱼ = k × A × B.`;
        lines.forEach((l) => svg.append(l));
        for (let i = 0; i < n; i++) svg.append(...dot(110, ya(i), "A", "A"));
        for (let j = 0; j < m; j++) svg.append(...dot(310, yb(j), "B", "B"));
      } else {
        const n = picN, cx = W / 2, cy = 120, r = 92;
        const pos = (i) => [cx + r * Math.cos(-Math.PI / 2 + (2 * Math.PI * i) / n), cy + r * Math.sin(-Math.PI / 2 + (2 * Math.PI * i) / n)];
        for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
          const [x1, y1] = pos(i), [x2, y2] = pos(j);
          lines.push(s("line", { x1, y1, x2, y2, stroke: COLOR.red, "stroke-width": 1.8, opacity: 0.6 }));
        }
        lines.forEach((l) => svg.append(l));
        for (let i = 0; i < n; i++) { const [x, y] = pos(i); svg.append(...dot(x, y, "A", String(i + 1))); }
        note = `${n} A molecules: picking a first and then a second gives ${n} × ${n - 1} = ${n * (n - 1)} ordered picks, but 1–2 and 2–1 are the same pair. Unordered pairs: ${n}(${n}−1)/2 = ${(n * (n - 1)) / 2}.`;
      }
      if (kind !== "synthesis" && kind !== "homo" && kind !== "hetero") lines.forEach((l) => svg.append(l));
      pic.replaceChildren(svg);
      picNote.textContent = note;
      if (animated && lines.length) {
        const tok = currentTok;
        lines.forEach((l) => { l.style.opacity = 0; });
        lines.forEach((l, i) => setTimeout(() => { if (WT.alive(tok)) l.style.opacity = ""; }, 90 + i * Math.min(110, 1500 / lines.length)));
      }
    }

    const KIND_OF_STEP = ["homo", "synthesis", "first", "hetero", "homo", "homo"];
    const steps = [
      { cap: `Propensity aⱼ = rate constant × <span class="k">the number of distinct reactant combinations</span>. Four kinds cover every reaction the platform accepts.`, code: "propensities", mark: ["loop", "value"] },
      { cap: `No reactant (J4: ∅ → A): there is exactly one way to fire, so <span class="k">aⱼ = k</span>.`, code: "propensities", mark: "synthesis" },
      { cap: `One reactant (J5: D → ∅): each molecule reacts on its own, so <span class="k">aⱼ = k × D</span>. Fixed X counts the same way in J6.`, code: "propensities", mark: "first" },
      { cap: `Two different reactants (J1: A + B → C): every A can meet every B, so <span class="k">A × B pairs</span>.`, code: "propensities", mark: "hetero" },
      { cap: `Two of the same (J3: 2 A → D): count unordered pairs, <span class="k">A(A−1)/2</span>. Five A molecules make 10 pairs, not 20 or 25.`, code: "propensities", mark: "homo" },
      { cap: `At the starting counts a₀ = 11.475. Each share aⱼ/a₀ is that reaction's chance to fire next. <span class="k">Move the counts</span> to see the shares change.`, code: "propensities", mark: ["branches", "value"] },
    ];
    const ROW_OF_STEP = [null, "synthesis", "first", "hetero", "homo", null];
    let currentTok = 0;

    function show(i, tok) {
      current = i; currentTok = tok;
      kindRows.forEach((row) => row.classList.toggle("pick", row.dataset.kind === ROW_OF_STEP[i]));
      modelPanel.classList.toggle("active", i === 5);
      picLabel.style.display = i >= 2 && i <= 4 ? "" : "none";
      countBox.style.display = i === 5 ? "" : "none";
      drawPicture(KIND_OF_STEP[i], i >= 1 && i <= 4);
      drawModel();
    }
    return { steps, show };
  },
});
