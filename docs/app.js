/* Interactive figures for the project page. Data: window.SCM (docs/data.js, built by src/build_site_data.py). */
(function () {
  "use strict";
  const D = window.SCM;
  const G = D.genes;
  const N = G.length;
  const SVGNS = "http://www.w3.org/2000/svg";
  const RUNS = [
    { key: "cook", name: "Cook", fam: "old", hollow: false },
    { key: "varshney", name: "Varshney", fam: "old", hollow: true },
    { key: "w1", name: "Witvliet adult 1", fam: "new", hollow: false },
    { key: "w2", name: "Witvliet adult 2", fam: "new", hollow: true },
  ];

  // index of gene pair (i, j) in the upper-triangle arrays
  function idx(i, j) {
    if (i > j) { const t = i; i = j; j = t; }
    return i * N - (i * (i - 1)) / 2 + (j - i);
  }
  function el(tag, attrs, parent) {
    const e = document.createElementNS(SVGNS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function css(name) { return getComputedStyle(document.documentElement).getPropertyValue(name).trim(); }
  function fmt(v, d) { return v === null || v === undefined ? "undefined" : v.toFixed(d); }

  /* ---------- tooltip ---------- */
  const tip = document.getElementById("tip");
  function showTip(html, ev) {
    tip.innerHTML = html;
    tip.classList.add("show");
    const pad = 14, w = tip.offsetWidth, h = tip.offsetHeight;
    let x = ev.clientX + pad, y = ev.clientY + pad;
    if (x + w > window.innerWidth - 8) x = ev.clientX - w - pad;
    if (y + h > window.innerHeight - 8) y = ev.clientY - h - pad;
    tip.style.left = Math.max(8, x) + "px";
    tip.style.top = Math.max(8, y) + "px";
  }
  function hideTip() { tip.classList.remove("show"); }
  function row(a, b) { return `<div class="row"><span>${a}</span><span>${b}</span></div>`; }

  /* ---------- theme ---------- */
  const toggle = document.getElementById("themeToggle");
  function currentDark() {
    const t = document.documentElement.getAttribute("data-theme");
    if (t) return t === "dark";
    return window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches;
  }
  function setToggleLabel() { toggle.textContent = currentDark() ? "Light mode" : "Dark mode"; }
  try {
    const saved = localStorage.getItem("scm-theme");
    if (saved) document.documentElement.setAttribute("data-theme", saved);
  } catch (e) { /* storage unavailable */ }
  setToggleLabel();
  toggle.addEventListener("click", function () {
    const next = currentDark() ? "light" : "dark";
    document.documentElement.setAttribute("data-theme", next);
    try { localStorage.setItem("scm-theme", next); } catch (e) { /* ignore */ }
    setToggleLabel();
    renderAll();
  });
  if (window.matchMedia) {
    window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", function () { setToggleLabel(); renderAll(); });
  }

  /* ---------- tabs and segmented controls ---------- */
  document.querySelectorAll(".tabs").forEach(function (tabs) {
    tabs.addEventListener("click", function (ev) {
      const b = ev.target.closest("button");
      if (!b) return;
      tabs.querySelectorAll("button").forEach(function (x) {
        x.classList.toggle("on", x === b);
        document.getElementById(x.dataset.t).classList.toggle("on", x === b);
      });
    });
  });
  const state = { hmData: "cook", hmMetric: "z", hmPairs: "all", trAlpha: "cv", trPairs: "all" };
  function seg(id, onChange) {
    const s = document.getElementById(id);
    s.addEventListener("click", function (ev) {
      const b = ev.target.closest("button");
      if (!b) return;
      s.querySelectorAll("button").forEach(function (x) { x.classList.toggle("on", x === b); });
      state[id] = b.dataset.v;
      onChange();
    });
  }

  /* ---------- nav highlight ---------- */
  const links = Array.from(document.querySelectorAll("nav.toc a"));
  const byId = {};
  links.forEach(function (a) { byId[a.getAttribute("href").slice(1)] = a; });
  if ("IntersectionObserver" in window) {
    const obs = new IntersectionObserver(function (entries) {
      entries.forEach(function (e) {
        if (e.isIntersecting && byId[e.target.id]) {
          links.forEach(function (a) { a.classList.remove("active"); });
          byId[e.target.id].classList.add("active");
        }
      });
    }, { rootMargin: "-30% 0px -60% 0px" });
    document.querySelectorAll("section.sec[id]").forEach(function (s) { obs.observe(s); });
  }

  /* ---------- color scales ---------- */
  function hex2rgb(h) {
    h = h.replace("#", "");
    return [0, 2, 4].map(function (i) { return parseInt(h.slice(i, i + 2), 16); });
  }
  function mix(a, b, t) {
    const A = hex2rgb(a), B = hex2rgb(b);
    return "rgb(" + A.map(function (v, i) { return Math.round(v + (B[i] - v) * t); }).join(",") + ")";
  }
  function diverging(v, lim) {
    const t = Math.max(-1, Math.min(1, v / lim));
    return t >= 0 ? mix(css("--mid"), css("--pos"), t) : mix(css("--mid"), css("--neg"), -t);
  }

  /* ---------- §1 biclique diagram ---------- */
  function drawBiclique() {
    const g = document.getElementById("biclique");
    if (!g) return;
    g.innerHTML = "";
    const L = [0, 1, 2, 3].map(function (k) { return [180, 62 + k * 52]; });
    const R = [0, 1, 2, 3].map(function (k) { return [780, 62 + k * 52]; });
    // touching pairs [left, right, has gap junction]
    const pairs = [[0, 0, 1], [0, 1, 1], [1, 1, 1], [1, 2, 0], [2, 1, 1], [2, 3, 1], [3, 2, 1], [3, 3, 0]];
    pairs.forEach(function (p) {
      const a = L[p[0]], b = R[p[1]];
      el("line", { x1: a[0] + 24, y1: a[1], x2: b[0] - 24, y2: b[1], class: "stroke",
        "stroke-width": p[2] ? 2.5 : 1.2, "stroke-dasharray": p[2] ? "" : "3 4", opacity: p[2] ? 0.9 : 0.6 }, g);
    });
    L.forEach(function (c, k) {
      el("circle", { cx: c[0], cy: c[1], r: 22, fill: css("--old"), opacity: 0.9 }, g);
      const t = el("text", { x: c[0], y: c[1] + 5, "text-anchor": "middle", "font-size": 13, "font-weight": 700, fill: "#fff" }, g);
      t.textContent = "a" + (k + 1);
    });
    R.forEach(function (c, k) {
      el("circle", { cx: c[0], cy: c[1], r: 22, fill: css("--new"), opacity: 0.9 }, g);
      const t = el("text", { x: c[0], y: c[1] + 5, "text-anchor": "middle", "font-size": 13, "font-weight": 700, fill: "#fff" }, g);
      t.textContent = "b" + (k + 1);
    });
  }

  /* ---------- §4 GCV chart ---------- */
  function drawGCV() {
    const box = document.getElementById("gcvChart");
    box.innerHTML = "";
    // small multiples: each connectome on its own y scale (the curves differ in depth by 30x)
    const narrow = box.clientWidth < 620;
    const cols = narrow ? 1 : 2, PW = narrow ? 440 : 450, PH = 200, W = PW * cols, H = PH * (4 / cols);
    const m = { l: 52, r: 18, t: 30, b: 40 };
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Cross-validation score against alpha, one panel per connectome" }, box);
    const lx0 = Math.log10(0.001), lx1 = Math.log10(1000);
    RUNS.forEach(function (r, q) {
      const ox = (q % cols) * PW, oy = Math.floor(q / cols) * PH;
      const pts = D.gcv[r.key];
      const top = Math.max.apply(null, pts.map(function (p) { return p[1]; }));
      const step = top > 1 ? 0.5 : 0.02, ymax = Math.ceil(top / step) * step;
      const X = function (a) { return ox + m.l + (Math.log10(a) - lx0) / (lx1 - lx0) * (PW - m.l - m.r); };
      const Y = function (v) { return oy + m.t + (1 - v / ymax) * (PH - m.t - m.b); };
      const col = css(r.fam === "old" ? "--old" : "--new");
      let t = el("text", { x: ox + m.l, y: oy + 16, "font-size": 13, "font-weight": 700, style: `fill:${css("--text")}` }, svg);
      t.textContent = r.name;
      [0.001, 0.1, 10, 1000].forEach(function (a) {
        el("line", { x1: X(a), x2: X(a), y1: oy + m.t, y2: oy + PH - m.b, stroke: css("--grid") }, svg);
        const tt = el("text", { x: X(a), y: oy + PH - m.b + 16, "text-anchor": "middle", "font-size": 11 }, svg);
        tt.textContent = a;
      });
      for (let v = 0; v <= ymax + 1e-9; v += step) {
        el("line", { x1: ox + m.l, x2: ox + PW - m.r, y1: Y(v), y2: Y(v), stroke: css("--grid") }, svg);
        const tt = el("text", { x: ox + m.l - 6, y: Y(v) + 4, "text-anchor": "end", "font-size": 11 }, svg);
        tt.textContent = (step < 0.1 ? v.toFixed(2) : v.toFixed(1)) + "%";
      }
      el("line", { x1: X(0.215), x2: X(0.215), y1: oy + m.t, y2: oy + PH - m.b, stroke: css("--axis"), "stroke-dasharray": "3 3" }, svg);
      const d = pts.map(function (p, k) { return (k ? "L" : "M") + X(p[0]).toFixed(1) + "," + Y(p[1]).toFixed(1); }).join("");
      el("path", { d: d, fill: "none", stroke: col, "stroke-width": 2 }, svg);
      const best = pts.reduce(function (a, b) { return b[1] < a[1] ? b : a; });
      el("circle", { cx: X(best[0]), cy: Y(best[1]), r: 5, fill: col, stroke: css("--surface-1"), "stroke-width": 2 }, svg);
      t = el("text", { x: X(best[0]), y: Y(best[1]) - 10, "text-anchor": best[0] > 100 ? "end" : "middle", "font-size": 11.5,
        style: `fill:${css("--text")};font-weight:600` }, svg);
      t.textContent = "best α = " + (best[0] >= 1 ? best[0].toFixed(2) : best[0]);
      const cross = el("line", { y1: oy + m.t, y2: oy + PH - m.b, stroke: css("--axis"), opacity: 0 }, svg);
      const hit = el("rect", { x: ox + m.l, y: oy + m.t, width: PW - m.l - m.r, height: PH - m.t - m.b, fill: "transparent" }, svg);
      hit.addEventListener("mousemove", function (ev) {
        const rc = svg.getBoundingClientRect();
        const px = (ev.clientX - rc.left) / rc.width * W;
        const la = lx0 + (px - ox - m.l) / (PW - m.l - m.r) * (lx1 - lx0);
        const p = pts.reduce(function (a, b) { return Math.abs(Math.log10(b[0]) - la) < Math.abs(Math.log10(a[0]) - la) ? b : a; });
        cross.setAttribute("x1", X(p[0])); cross.setAttribute("x2", X(p[0])); cross.setAttribute("opacity", 0.7);
        showTip(`<b>${r.name}</b>` + row("α", p[0]) + row("score above best", p[1].toFixed(3) + "%"), ev);
      });
      hit.addEventListener("mouseleave", function () { cross.setAttribute("opacity", 0); hideTip(); });
    });
    document.getElementById("gcvLegend").innerHTML =
      `<span><span class="sw" style="background:${css("--old")}"></span>Old animals (Cook, Varshney)</span>` +
      `<span><span class="sw" style="background:${css("--new")}"></span>New animals (Witvliet)</span>` +
      `<span><svg width="22" height="10" style="vertical-align:0;margin-right:6px"><line x1="0" y1="5" x2="22" y2="5" stroke="${css("--axis")}" stroke-dasharray="3 3"/></svg>α = 0.215 (the paper's value)</span>`;
  }

  /* ---------- §6 heatmap ---------- */
  function zKey(pairs, alpha) {
    return pairs === "all" ? "z_" + alpha : "z_" + pairs + "_" + alpha;
  }
  function drawHeatmap() {
    const box = document.getElementById("heatmap");
    box.innerHTML = "";
    const run = D.runs[state.hmData];
    const z = run[zKey(state.hmPairs, "cv")];
    const o = state.hmPairs === "all" ? run.o_cv : run["o_" + state.hmPairs + "_cv"];
    const showO = state.hmMetric === "o";
    const cs = 34, ml = 74, mt = 74, W = ml + cs * N + 10, H = mt + cs * N + 10;
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Heatmap of innexin rule z-scores", style: "max-width:720px;margin:0 auto" }, box);
    G.forEach(function (g, i) {
      let t = el("text", { x: ml - 8, y: mt + i * cs + cs / 2 + 4, "text-anchor": "end", "font-size": 11.5 }, svg);
      t.textContent = g;
      t = el("text", { x: 0, y: 0, "font-size": 11.5, transform: `translate(${ml + i * cs + cs / 2 + 4},${mt - 8}) rotate(-60)` }, svg);
      t.textContent = g;
    });
    for (let i = 0; i < N; i++) {
      for (let j = i; j < N; j++) {
        const k = idx(i, j), zv = z[k], ov = showO ? o[k] : null;
        const val = showO ? ov : zv;
        const fill = val === null ? css("--grid") : (showO ? diverging(val, 0.8) : diverging(val, 6));
        const x = ml + j * cs, y = mt + i * cs;
        const sig = zv !== null && zv >= 2;
        el("rect", { x: x + 1, y: y + 1, width: cs - 2, height: cs - 2, rx: 2, fill: fill,
          stroke: sig ? css("--text") : "none", "stroke-width": sig ? 2 : 0 }, svg);
        if (val !== null && (showO ? Math.abs(val) >= 0.3 : Math.abs(val) >= 2)) {
          const t = el("text", { x: x + cs / 2, y: y + cs / 2 + 4, "text-anchor": "middle", "font-size": 10.5,
            style: `fill:${css("--text")};font-weight:${sig ? 700 : 400}` }, svg);
          t.textContent = showO ? val.toFixed(2) : val.toFixed(1);
        }
        const hit = el("rect", { x: x, y: y, width: cs, height: cs, fill: "transparent" }, svg);
        hit.addEventListener("mousemove", function (ev) {
          const html = `<b>${G[i]} / ${G[j]}</b>${i === j ? " (same gene)" : ""}` +
            row("z-score", fmt(zv, 2) + (sig ? " ✓" : "")) + row("weight O", fmt(o[k], 3)) +
            row("neurons expressing", D.neurons_per_gene[i] + (i === j ? "" : " / " + D.neurons_per_gene[j])) +
            (state.hmPairs === "all"
              ? row("gap junctions behind it", run.gj[k]) + row("of these, same-class", run.gj_same_class[k])
              : row("gap junctions behind it", run.gj[k] - run.gj_same_class[k]) +
                row("same-class, left out", run.gj_same_class[k]));
          showTip(html, ev);
        });
        hit.addEventListener("mouseleave", hideTip);
      }
    }
    const nsig = z.filter(function (v) { return v !== null && v >= 2; }).length;
    const lim = showO ? "0.8" : "6";
    document.getElementById("hmLegend").innerHTML =
      `<span>${showO ? "less likely" : "fewer than chance"} <span class="bar" style="background:linear-gradient(90deg,${css("--neg")},${css("--mid")},${css("--pos")})"></span> ${showO ? "more likely" : "more than chance"} (scale ±${lim})</span>` +
      `<span><span class="sw hollow" style="border-color:${css("--text")};border-radius:2px"></span>significant, z ≥ 2: <b>${nsig}</b> rules</span>` +
      `<span>α = ${run.alpha_cv}</span>`;
  }

  /* ---------- §7 rule tracker ---------- */
  function paperRules() {
    const z = D.runs.cook.z_cv, out = [];
    for (let i = 0; i < N; i++) for (let j = i; j < N; j++) {
      const k = idx(i, j);
      if (z[k] !== null && z[k] >= 2) out.push({ i: i, j: j, k: k, z: z[k], same: i === j });
    }
    out.sort(function (a, b) { return (b.same - a.same) || (b.z - a.z); });
    return out;
  }
  function drawTracker() {
    const box = document.getElementById("tracker");
    box.innerHTML = "";
    const rules = paperRules();
    const key = zKey(state.trPairs, state.trAlpha);
    const rh = 26, ml = 138, mr = 70, mt = 26, mb = 40, W = 900, H = mt + rules.length * rh + mb;
    const x0 = -3, x1 = 10;
    const X = function (v) { return ml + (Math.max(x0, Math.min(x1, v)) - x0) / (x1 - x0) * (W - ml - mr); };
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "z-scores of the paper's 19 rules in four connectomes" }, box);
    for (let v = -2; v <= 10; v += 2) {
      el("line", { x1: X(v), x2: X(v), y1: mt - 6, y2: H - mb, stroke: css("--grid") }, svg);
      const t = el("text", { x: X(v), y: H - mb + 18, "text-anchor": "middle", "font-size": 12 }, svg);
      t.textContent = v;
    }
    el("line", { x1: X(2), x2: X(2), y1: mt - 10, y2: H - mb, stroke: css("--pos"), "stroke-width": 1.5, "stroke-dasharray": "5 4" }, svg);
    let t = el("text", { x: X(2) + 6, y: mt - 12, "font-size": 11.5, style: `fill:${css("--pos")}` }, svg);
    t.textContent = "z = 2";
    t = el("text", { x: (ml + W - mr) / 2, y: H - 6, "text-anchor": "middle", "font-size": 12.5 }, svg);
    t.textContent = "z-score (values beyond −3 or 10 are drawn at the edge)";
    t = el("text", { x: W - mr / 2, y: mt - 12, "text-anchor": "middle", "font-size": 11.5 }, svg);
    t.textContent = "of 4";
    let divider = rules.findIndex(function (r) { return !r.same; });
    rules.forEach(function (r, n) {
      const y = mt + n * rh + rh / 2;
      if (n === divider) el("line", { x1: 8, x2: W - 8, y1: y - rh / 2, y2: y - rh / 2, stroke: css("--border") }, svg);
      if (n % 2 === 0) el("rect", { x: ml - 4, y: y - rh / 2, width: W - ml - mr + 8, height: rh, fill: css("--bg-alt"), opacity: 0.5 }, svg);
      let lab = el("text", { x: ml - 12, y: y + 4, "text-anchor": "end", "font-size": 12.5, style: `fill:${css("--text")}` }, svg);
      lab.textContent = G[r.i] + " / " + G[r.j];
      let nsig = 0;
      const vals = RUNS.map(function (run) { return D.runs[run.key][key][r.k]; });
      vals.forEach(function (v) { if (v !== null && v >= 2) nsig++; });
      const lo = Math.min.apply(null, vals.filter(function (v) { return v !== null; }));
      const hi = Math.max.apply(null, vals.filter(function (v) { return v !== null; }));
      if (isFinite(lo)) el("line", { x1: X(lo), x2: X(hi), y1: y, y2: y, stroke: css("--axis"), "stroke-width": 1, opacity: 0.6 }, svg);
      RUNS.forEach(function (run, q) {
        const v = vals[q];
        if (v === null) return;
        const col = css(run.fam === "old" ? "--old" : "--new");
        el("circle", { cx: X(v), cy: y + (q % 2 ? 3 : -3), r: 5.5, fill: run.hollow ? css("--surface-1") : col,
          stroke: col, "stroke-width": 2 }, svg);
      });
      const c = el("text", { x: W - mr / 2, y: y + 4, "text-anchor": "middle", "font-size": 13,
        style: `fill:${css("--text")};font-family:var(--font-mono);font-weight:${nsig === 4 ? 700 : 400}` }, svg);
      c.textContent = nsig;
      const hit = el("rect", { x: 0, y: y - rh / 2, width: W, height: rh, fill: "transparent" }, svg);
      hit.addEventListener("mousemove", function (ev) {
        let html = `<b>${G[r.i]} / ${G[r.j]}</b>`;
        RUNS.forEach(function (run, q) {
          html += row(run.name, fmt(vals[q], 2) + (vals[q] !== null && vals[q] >= 2 ? " ✓" : "") +
            ` · ${D.runs[run.key].gj[r.k]} GJ`);
        });
        showTip(html + `<div style="margin-top:4px;color:var(--text-muted)">GJ: gap junctions where the rule applies (all pairs)</div>`, ev);
      });
      hit.addEventListener("mouseleave", hideTip);
    });
    [["SAME GENE", 0, divider], ["DIFFERENT GENES", divider, rules.length]].forEach(function (g) {
      const cy = mt + (g[1] + g[2]) / 2 * rh;
      const tg = el("text", { x: 12, y: cy, "text-anchor": "middle", "font-size": 10.5,
        transform: `rotate(-90 12 ${cy})`, style: `fill:${css("--text-muted")};letter-spacing:0.08em` }, svg);
      tg.textContent = g[0];
      el("line", { x1: 22, x2: 22, y1: mt + g[1] * rh + 4, y2: mt + g[2] * rh - 4, stroke: css("--border"), "stroke-width": 2 }, svg);
    });
    document.getElementById("trLegend").innerHTML = RUNS.map(function (r) {
      const col = css(r.fam === "old" ? "--old" : "--new");
      return `<span><span class="sw${r.hollow ? " hollow" : ""}" style="background:${col};border-color:${col}"></span>${r.name}</span>`;
    }).join("");
  }

  /* ---------- §8 same-class bars ---------- */
  function drawClassBars() {
    const box = document.getElementById("classBars");
    box.innerHTML = "";
    const modes = [["all", "All neuron pairs"], ["nolr", "Without left/right partners"], ["noclass", "Without same-class pairs"]];
    const counts = modes.map(function (md) {
      let same = 0, diff = 0;
      RUNS.forEach(function (r) {
        const z = D.runs[r.key][zKey(md[0], "cv")];
        for (let i = 0; i < N; i++) for (let j = i; j < N; j++) {
          const v = z[idx(i, j)];
          if (v !== null && v >= 2) { if (i === j) same++; else diff++; }
        }
      });
      return { label: md[1], same: same, diff: diff };
    });
    const W = 900, H = 290, m = { l: 46, r: 16, t: 20, b: 44 }, ymax = 60;
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Significant same-gene and different-gene rules with and without same-class pairs" }, box);
    const Y = function (v) { return m.t + (1 - v / ymax) * (H - m.t - m.b); };
    [0, 20, 40, 60].forEach(function (v) {
      el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), stroke: css("--grid") }, svg);
      const t = el("text", { x: m.l - 8, y: Y(v) + 4, "text-anchor": "end", "font-size": 12 }, svg);
      t.textContent = v;
    });
    const gw = (W - m.l - m.r) / 3, bw = 70;
    const colors = { same: css("--accent"), diff: css("--axis") };
    counts.forEach(function (c, g) {
      const cx = m.l + gw * g + gw / 2;
      [["same", -1], ["diff", 1]].forEach(function (s) {
        const v = c[s[0]], x = cx + s[1] * (bw / 2 + 2) - bw / 2;
        const top = Y(v), base = Y(0);
        // bar with 4px rounded top, square at the baseline
        const r = 4;
        el("path", { d: `M${x},${base}V${top + r}Q${x},${top} ${x + r},${top}H${x + bw - r}Q${x + bw},${top} ${x + bw},${top + r}V${base}Z`,
          fill: colors[s[0]] }, svg);
        const t = el("text", { x: x + bw / 2, y: top - 6, "text-anchor": "middle", "font-size": 13,
          style: `fill:${css("--text")};font-family:var(--font-mono);font-weight:600` }, svg);
        t.textContent = v;
        const hit = el("rect", { x: x - 2, y: m.t, width: bw + 4, height: H - m.t - m.b, fill: "transparent" }, svg);
        hit.addEventListener("mousemove", function (ev) {
          showTip(`<b>${c.label}</b>` + row(s[0] === "same" ? "same-gene rules" : "different-gene rules", v) +
            `<div style="color:var(--text-muted)">summed over Cook, Varshney, Witvliet 1 and 2</div>`, ev);
        });
        hit.addEventListener("mouseleave", hideTip);
      });
      const t = el("text", { x: cx, y: H - m.b + 22, "text-anchor": "middle", "font-size": 13, style: `fill:${css("--text")}` }, svg);
      t.textContent = c.label;
    });
    document.getElementById("classLegend").innerHTML =
      `<span><span class="sw" style="background:${colors.same};border-radius:2px"></span>Same-gene rules (e.g. inx-12/inx-12)</span>` +
      `<span><span class="sw" style="background:${colors.diff};border-radius:2px"></span>Different-gene rules (e.g. inx-8/inx-13)</span>`;
  }

  /* ---------- §5 results scorecard ---------- */
  function drawScorecard() {
    const box = document.getElementById("scorecard");
    if (!box) return;
    const filt = state.scFilter || "all";
    const sig = function (v) { return v !== null && v !== undefined && v >= 2; };
    const count = function (k, key) { return RUNS.filter(function (r) { return sig(D.runs[r.key][key][k]); }).length; };
    const fdr = function (k) { return RUNS.filter(function (r) { return D.runs[r.key].fdr_cv.indexOf(k) >= 0; }).length; };
    const rows = [];
    for (let i = 0; i < N; i++) for (let j = i; j < N; j++) {
      const k = idx(i, j), n = count(k, "z_cv"), paper = sig(D.runs.cook.z_cv[k]);
      if (n < 2 && !paper) continue;
      const checks = [count(k, "z_onecoin_cv"), count(k, "z_noclass_cv"), fdr(k)];
      rows.push({ i: i, j: j, k: k, n: n, paper: paper, checks: checks,
        passed: checks.filter(function (c) { return c >= 2; }).length });
    }
    const shown = rows.filter(function (r) {
      return filt === "all" || (filt === "paper" && r.paper) || (filt === "same" && r.i === r.j) || (filt === "diff" && r.i !== r.j);
    }).sort(function (a, b) { return (b.passed - a.passed) || (b.n - a.n) || (a.k - b.k); });
    const zc = function (v) {
      if (v === null) return '<td class="num">—</td>';
      return `<td class="num${v >= 2 ? " sig" : ""}">${v.toFixed(1)}</td>`;
    };
    let html = '<table><thead><tr><th>Rule</th><th>Paper</th><th class="num">Cook</th><th class="num">Varshney</th>' +
      '<th class="num">Witv. 1</th><th class="num">Witv. 2</th><th class="num">Of 4</th><th class="num">Link once</th>' +
      '<th class="num">No same-class</th><th class="num">FDR 5%</th><th>Holds up</th></tr></thead><tbody>';
    shown.forEach(function (r) {
      const dots = r.checks.map(function (c) { return c >= 2 ? "●" : "○"; }).join(" ");
      html += `<tr data-k="${r.k}"><td style="white-space:nowrap"><strong>${G[r.i]}/${G[r.j]}</strong></td><td>${r.paper ? "✓" : ""}</td>` +
        RUNS.map(function (run) { return zc(D.runs[run.key].z_cv[r.k]); }).join("") +
        `<td class="num"><strong>${r.n}</strong></td>` + r.checks.map(function (c) { return `<td class="num">${c}</td>`; }).join("") +
        `<td class="mono" style="color:var(--accent)">${dots}</td></tr>`;
    });
    html += "</tbody></table>";
    box.innerHTML = html;
    box.querySelectorAll("tr[data-k]").forEach(function (tr) {
      const k = +tr.dataset.k;
      tr.addEventListener("mousemove", function (ev) {
        let h = "<b>Gap junctions where the rule applies</b>";
        RUNS.forEach(function (run) {
          const R = D.runs[run.key];
          h += row(run.name, R.gj[k] + (R.gj_same_class[k] ? ` (${R.gj_same_class[k]} same-class)` : ""));
        });
        showTip(h, ev);
      });
      tr.addEventListener("mouseleave", hideTip);
    });
  }

  function renderAll() {
    drawScorecard();
    drawBiclique();
    drawGCV();
    drawHeatmap();
    drawTracker();
    drawClassBars();
  }
  seg("hmData", drawHeatmap);
  seg("hmMetric", drawHeatmap);
  seg("hmPairs", drawHeatmap);
  seg("trAlpha", drawTracker);
  seg("trPairs", drawTracker);
  seg("scFilter", drawScorecard);
  renderAll();
  let lastNarrow = document.getElementById("gcvChart").clientWidth < 620, timer = null;
  window.addEventListener("resize", function () {
    clearTimeout(timer);
    timer = setTimeout(function () {
      const narrow = document.getElementById("gcvChart").clientWidth < 620;
      if (narrow !== lastNarrow) { lastNarrow = narrow; drawGCV(); }
    }, 150);
  });
})();
