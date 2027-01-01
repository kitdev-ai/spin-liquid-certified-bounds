/* Spin-Liquid v2.0.0 Interactive Static Showcase — Zero External Dependencies
 * All numbers match bitexact_v2_report.json, triangular_v2_certs.json,
 * pillar_c_observables.json, WAVE2_LEAN_AUDIT_REPORT.md, and Lean 4 modules bit-for-bit.
 */
(function () {
  "use strict";

  const SVG_NS = "http://www.w3.org/2000/svg";
  function el(tag, attrs, text) {
    const node = document.createElementNS(SVG_NS, tag);
    if (attrs) {
      Object.entries(attrs).forEach(([k, v]) => node.setAttribute(k, String(v)));
    }
    if (text !== undefined) node.textContent = text;
    return node;
  }

  /* =========================================================================
   * Theme Toggle (Light / Dark)
   * ========================================================================= */
  const htmlEl = document.documentElement;
  const themeBtn = document.getElementById("themeToggle");
  const sunIcon = document.getElementById("themeIconSun");
  const moonIcon = document.getElementById("themeIconMoon");

  function setTheme(theme) {
    htmlEl.setAttribute("data-theme", theme);
    sunIcon.hidden = theme === "dark";
    moonIcon.hidden = theme !== "dark";
    try { localStorage.setItem("sl_theme", theme); } catch (_) {}
  }

  const savedTheme = (() => { try { return localStorage.getItem("sl_theme"); } catch (_) { return null; } })();
  if (savedTheme === "dark") setTheme("dark");
  themeBtn.addEventListener("click", () => {
    setTheme(htmlEl.getAttribute("data-theme") === "dark" ? "light" : "dark");
  });

  /* =========================================================================
   * 1. Triangular J1-J2 Dirac Spin-Liquid Curve Data & Explorer
   * ========================================================================= */
  const TRI_POINTS = [
    {
      key: "0.000", j2: 0.0, j2Q: "0 / 1", phase: "120° Néel",
      hex7: -0.631966, tri13: -0.5975, tri13Q: "-239 / 400 (Python exact-int)", tri13Lean: false,
      tri19: -0.5754, tri19Q: "-2877 / 5000", tri21: -0.5772, tri21Q: "-1443 / 2500",
      dmrg: -0.5510, dmrgStr: "-0.5517 to -0.5503 (Hu / Iqbal)",
      c1: "Endpoint J- = 0 (used for C1/C2 tilt)", c2: "Endpoint J- = 0 (trivial [-0.75, +0.25])",
      headroom: "41–44 bits (tri_19), 33 bits (tri_21)"
    },
    {
      key: "0.080", j2: 0.08, j2Q: "2 / 25", phase: "120° -> DSL transition",
      hex7: -0.586739, tri13: null, tri13Q: "—", tri13Lean: false,
      tri19: -0.5452, tri19Q: "-1363 / 2500", tri21: null, tri21Q: "—",
      dmrg: null, dmrgStr: "— (no single cited point)",
      c1: "[-0.19820, -0.17455] (triv [-0.75, +0.25], cuts 97.6%)",
      c2: "[-0.00982, +0.20583] (triv [-0.75, +0.25], cuts 78.4%)",
      headroom: "41–44 bits (tri_19, 6 D6 blocks)"
    },
    {
      key: "0.100", j2: 0.10, j2Q: "1 / 10", phase: "Dirac Spin Liquid",
      hex7: -0.584166, tri13: -0.5635, tri13Q: "-1127 / 2000 (Python exact-int)", tri13Lean: false,
      tri19: -0.5400, tri19Q: "-27 / 50", tri21: -0.5414, tri21Q: "-2707 / 5000",
      dmrg: -0.52096, dmrgStr: "-0.52096(1) YC6 cylinder (Zhu–White)",
      c1: "[-0.19817, -0.17012] (triv [-0.75, +0.25], cuts 97.2%)",
      c2: "[-0.03511, +0.18167] (triv [-0.75, +0.25], cuts 78.3%)",
      headroom: "42–49 bits (tri_19), 33 bits (tri_21)"
    },
    {
      key: "0.120", j2: 0.12, j2Q: "3 / 25", phase: "Dirac Spin Liquid",
      hex7: null, tri13: null, tri13Q: "—", tri13Lean: false,
      tri19: -0.5366, tri19Q: "-2683 / 5000", tri21: null, tri21Q: "—",
      dmrg: null, dmrgStr: "— (no single cited point)",
      c1: "[-0.19933, -0.16057] (triv [-0.75, +0.25], cuts 96.1%)",
      c2: "[-0.08970, +0.17056] (triv [-0.75, +0.25], cuts 74.0%)",
      headroom: "42–45 bits (tri_19, 6 D6 blocks)"
    },
    {
      key: "0.125", j2: 0.125, j2Q: "1 / 8", phase: "Flagship Dirac Spin Liquid",
      hex7: -0.582992, tri13: -0.5605, tri13Q: "-1121 / 2000 (Tier A Lean 4, 36 Rumer blks)", tri13Lean: true,
      tri19: -0.5334, tri19Q: "-2667 / 5000", tri21: -0.5362, tri21Q: "-2681 / 5000",
      dmrg: -0.5126, dmrgStr: "-0.5126(5) N->inf; -0.5133(5) 8x8 torus (Iqbal)",
      c1: "[-0.19873, -0.15737] (cuts 95.9% of [-0.75, +0.25])",
      c2: "[-0.10800, +0.16747] (cuts 72.5% of [-0.75, +0.25])",
      headroom: "41–44 bits (tri_19), 33 bits (tri_21), Tier A Lean PSD (tri_13)"
    },
    {
      key: "0.140", j2: 0.14, j2Q: "7 / 50", phase: "DSL -> Stripe transition",
      hex7: null, tri13: null, tri13Q: "—", tri13Lean: false,
      tri19: -0.5320, tri19Q: "-133 / 250", tri21: null, tri21Q: "—",
      dmrg: null, dmrgStr: "— (no single cited point)",
      c1: "Bound via J+ = 7/40 tilt", c2: "Bound via J+ = 7/40 tilt",
      headroom: "44–47 bits (tri_19, 6 D6 blocks)"
    }
  ];

  let selectedTriIdx = 4; // Flagship J2/J1 = 1/8

  function renderTriPicker() {
    const picker = document.getElementById("triPointPicker");
    picker.innerHTML = "";
    TRI_POINTS.forEach((pt, idx) => {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "seg-btn" + (idx === selectedTriIdx ? " active" : "");
      btn.textContent = pt.key === "0.125" ? "1/8 (DSL)" : pt.key;
      btn.addEventListener("click", () => {
        selectedTriIdx = idx;
        renderTriPicker();
        renderTriChart();
        renderTriInspector();
      });
      picker.appendChild(btn);
    });
  }

  function renderTriChart() {
    const svg = document.getElementById("triCurveSvg");
    svg.innerHTML = "";
    const W = 740, H = 340, padL = 68, padR = 24, padT = 26, padB = 46;
    const xMin = -0.008, xMax = 0.150, yMin = -0.638, yMax = -0.502;
    const sx = (x) => padL + ((x - xMin) / (xMax - xMin)) * (W - padL - padR);
    const sy = (y) => padT + ((yMax - y) / (yMax - yMin)) * (H - padT - padB);

    // DSL shaded window
    svg.appendChild(el("rect", {
      x: sx(0.07), y: padT, width: sx(0.138) - sx(0.07), height: H - padT - padB,
      fill: "rgba(29, 78, 216, 0.08)"
    }));
    svg.appendChild(el("text", {
      x: (sx(0.07) + sx(0.138)) / 2, y: padT + 14, "text-anchor": "middle",
      "font-size": 11, "font-weight": 700, fill: "var(--cobalt)"
    }, "Dirac Spin Liquid Window"));

    // Gridlines
    [-0.62, -0.60, -0.58, -0.56, -0.54, -0.52].forEach((yv) => {
      svg.appendChild(el("line", {
        x1: padL, x2: W - padR, y1: sy(yv), y2: sy(yv),
        stroke: "var(--border)", "stroke-dasharray": "3 3"
      }));
      svg.appendChild(el("text", {
        x: padL - 8, y: sy(yv) + 4, "text-anchor": "end", "font-size": 11, fill: "var(--ink-muted)"
      }, yv.toFixed(2)));
    });

    // Vertical selection guide
    const selPt = TRI_POINTS[selectedTriIdx];
    svg.appendChild(el("line", {
      x1: sx(selPt.j2), x2: sx(selPt.j2), y1: padT, y2: H - padB,
      stroke: "var(--crimson)", "stroke-width": 1.3, "stroke-dasharray": "4 3", opacity: 0.7
    }));

    function drawSeries(pts, color, dash, width) {
      if (pts.length < 2) return;
      const d = pts.map((p, i) => `${i === 0 ? "M" : "L"}${sx(p.x).toFixed(1)},${sy(p.y).toFixed(1)}`).join(" ");
      svg.appendChild(el("path", {
        d, fill: "none", stroke: color, "stroke-width": width,
        "stroke-dasharray": dash || ""
      }));
    }

    drawSeries(TRI_POINTS.map((p) => ({ x: p.j2, y: p.tri19 })), "var(--crimson)", "", 2.6);
    drawSeries(TRI_POINTS.filter((p) => p.tri21 !== null).map((p) => ({ x: p.j2, y: p.tri21 })), "var(--cobalt)", "5 3", 1.8);
    drawSeries(TRI_POINTS.filter((p) => p.tri13 !== null).map((p) => ({ x: p.j2, y: p.tri13 })), "var(--emerald)", "4 3", 1.8);
    drawSeries(TRI_POINTS.filter((p) => p.hex7 !== null).map((p) => ({ x: p.j2, y: p.hex7 })), "#64748b", "2 3", 1.6);

    // Interactive points
    TRI_POINTS.forEach((pt, idx) => {
      const isSel = idx === selectedTriIdx;
      const g = el("g", { style: "cursor:pointer" });
      g.addEventListener("click", () => {
        selectedTriIdx = idx;
        renderTriPicker();
        renderTriChart();
        renderTriInspector();
      });
      if (pt.dmrg !== null) {
        g.appendChild(el("circle", { cx: sx(pt.j2), cy: sy(pt.dmrg), r: 4.5, fill: "#16a34a" }));
      }
      g.appendChild(el("circle", {
        cx: sx(pt.j2), cy: sy(pt.tri19), r: isSel ? 7.5 : 5.5,
        fill: "var(--crimson)", stroke: "var(--surface)", "stroke-width": isSel ? 2.2 : 1.2
      }));
      if (pt.tri21 !== null) {
        g.appendChild(el("circle", { cx: sx(pt.j2), cy: sy(pt.tri21), r: 4.5, fill: "var(--cobalt)" }));
      }
      if (pt.tri13 !== null) {
        if (pt.tri13Lean) {
          g.appendChild(el("rect", {
            x: sx(pt.j2) - 5, y: sy(pt.tri13) - 5, width: 10, height: 10,
            fill: "var(--emerald)", stroke: "var(--ink)", "stroke-width": 1.1
          }));
        } else {
          g.appendChild(el("circle", {
            cx: sx(pt.j2), cy: sy(pt.tri13), r: 4.5,
            fill: "var(--surface)", stroke: "var(--emerald)", "stroke-width": 2
          }));
        }
      }
      if (pt.hex7 !== null) {
        g.appendChild(el("circle", { cx: sx(pt.j2), cy: sy(pt.hex7), r: 3.8, fill: "#64748b" }));
      }
      svg.appendChild(g);

      svg.appendChild(el("text", {
        x: sx(pt.j2), y: H - padB + 18, "text-anchor": "middle",
        "font-size": 11, "font-weight": isSel ? 700 : 500,
        fill: isSel ? "var(--crimson)" : "var(--ink-muted)"
      }, pt.key === "0.125" ? "0.125" : pt.j2.toString()));
    });

    svg.appendChild(el("text", {
      x: (padL + W - padR) / 2, y: H - 8, "text-anchor": "middle",
      "font-size": 12, "font-weight": 600, fill: "var(--ink)"
    }, "Next-Nearest-Neighbor Coupling J2 / J1"));
    svg.appendChild(el("text", {
      x: 16, y: (padT + H - padB) / 2, "text-anchor": "middle",
      transform: `rotate(-90 16 ${(padT + H - padB) / 2})`,
      "font-size": 12, "font-weight": 600, fill: "var(--ink)"
    }, "Energy per site e0 / J1"));
  }

  function renderTriInspector() {
    const pt = TRI_POINTS[selectedTriIdx];
    const box = document.getElementById("triInspector");
    box.innerHTML = `
      <div class="stat-head">
        <span class="tier-badge tier-aplus">J<sub>2</sub> / J<sub>1</sub> = ${pt.j2Q}</span>
        <span class="stat-model">${pt.phase}</span>
      </div>
      <h4>Certified Bounds at J<sub>2</sub> = ${pt.key}</h4>
      <dl class="kv-list">
        <dt>Tier A+ tri_19_hex</dt><dd>${pt.tri19.toFixed(6)} J1 (${pt.tri19Q})</dd>
        <dt>Tier A+ tri_21_tri</dt><dd>${pt.tri21 !== null ? `${pt.tri21.toFixed(6)} (${pt.tri21Q})` : "—"}</dd>
        <dt>tri_13_star</dt><dd>${pt.tri13 !== null ? `${pt.tri13.toFixed(6)} (${pt.tri13Q})` : "—"}</dd>
        <dt>tri_7_hex baseline</dt><dd>${pt.hex7 !== null ? pt.hex7.toFixed(6) : "—"}</dd>
        <dt>Cited DMRG/VMC</dt><dd>${pt.dmrgStr}</dd>
        <dt>NN C1 (DMRG e_UB)</dt><dd>${pt.c1}</dd>
        <dt>NNN C2 (DMRG e_UB)</dt><dd>${pt.c2}</dd>
        <dt>__int128 Headroom</dt><dd>${pt.headroom}</dd>
      </dl>
    `;
  }

  /* =========================================================================
   * 2. Interactive Parametric Kagome Observable Enclosure Explorer (with Trivial Spectra!)
   * ========================================================================= */
  const CHI_TRIV = Math.sqrt(3) / 16; // 0.1082531755
  const KAGOME_OBS = [
    {
      id: "kagome_C2",
      name: "2nd-Nearest-Neighbor Spin Correlation",
      symbol: "C2 = ⟨S_i·S_j⟩_NNN",
      lam: 1 / 10, lamStr: "±1/10", norm: 2,
      phiPlus: -6941 / 15000, phiPlusStr: "-6941/15000",
      phiMinus: -297 / 625, phiMinusStr: "-297/625",
      trivMin: -0.75, trivMax: 0.25, trivStr: "[-0.7500, +0.2500]",
      axisMin: -0.80, axisMax: 0.30,
      leanThm: "kagome_C2_enclosure_parametric",
      note: "Nontrivial at all 3 e_UB inputs (Fin 4 weights ![1/3, 1/3, 1/3, 1] on coupled k19 + k12)."
    },
    {
      id: "kagome_dimer2_opp",
      name: "VBS Opposite-Hexagon Dimer–Dimer",
      symbol: "⟨(S·S)(S·S)⟩_opp",
      lam: 1 / 5, lamStr: "±1/5", norm: 1,
      phiPlus: -3583 / 7500, phiPlusStr: "-3583/7500",
      phiMinus: -1793 / 3750, phiMinusStr: "-1793/3750",
      trivMin: -0.1875, trivMax: 0.5625, trivStr: "[-0.1875, +0.5625]",
      axisMin: -0.30, axisMax: 0.60,
      leanThm: "kagome_dimer2_opp_enclosure_parametric",
      note: "Upper bound is genuinely nontrivial (< +0.5625); lower bound is weaker than trivial -0.1875."
    },
    {
      id: "kagome_chiral2",
      name: "6-Body Adjacent-Triangle Scalar Chirality",
      symbol: "⟨χ_Δ1 χ_Δ2⟩",
      lam: 1 / 5, lamStr: "±1/5", norm: 1,
      phiPlus: -6847 / 15000, phiPlusStr: "-6847/15000",
      phiMinus: -11 / 24, phiMinusStr: "-11/24",
      trivMin: -CHI_TRIV, trivMax: CHI_TRIV, trivStr: "[-0.1083, +0.1083] (±√3/16)",
      axisMin: -0.17, axisMax: 0.17,
      leanThm: "kagome_chiral2_enclosure_parametric",
      note: "19-site proof-of-concept: ~13% cut at heuristic DMRG; vacuous at PR #414827 and Avon MPS."
    },
    {
      id: "kagome_R6",
      name: "Hexagon Ring-Exchange Resonance",
      symbol: "⟨R6⟩ = ⟨P6 + P6⁻¹⟩",
      lam: 1 / 20, lamStr: "±1/20", norm: 1 / 3,
      phiPlus: -7043 / 15000, phiPlusStr: "-7043/15000",
      phiMinus: -294 / 625, phiMinusStr: "-294/625",
      trivMin: -2.0, trivMax: 2.0, trivStr: "[-2.0000, +2.0000]",
      axisMin: -2.8, axisMax: 2.8,
      leanThm: "kagome_R6_enclosure_parametric",
      note: "19-site proof-of-concept: 5–7% cut per side at heuristic DMRG; vacuous at PR #414827 and Avon MPS."
    }
  ];

  const eubSlider = document.getElementById("eubSlider");
  const eubReadout = document.getElementById("eubReadout");
  const presetBtns = Array.from(document.querySelectorAll(".preset-btn"));

  function renderObservables(eUB) {
    eubReadout.textContent = `${eUB.toFixed(7)} J`;
    const grid = document.getElementById("kagomeObsGrid");
    grid.innerHTML = "";

    KAGOME_OBS.forEach((o) => {
      const lo = (o.phiPlus - eUB) / (o.lam * o.norm);
      const hi = (eUB - o.phiMinus) / (o.lam * o.norm);
      const loVac = lo <= o.trivMin;
      const hiVac = hi >= o.trivMax;
      const effLo = Math.max(lo, o.trivMin);
      const effHi = Math.min(hi, o.trivMax);
      const trivWidth = o.trivMax - o.trivMin;
      const cutPct = Math.max(0, (1 - (effHi - effLo) / trivWidth) * 100);

      let statusText = `Nontrivial (${cutPct.toFixed(1)}% of trivial spectrum cut)`;
      let statusBadgeClass = "tier-a";
      if (loVac && hiVac) {
        statusText = "Vacuous (wider than trivial spectrum)";
        statusBadgeClass = "tier-amber";
      } else if (loVac) {
        statusText = `Lower vacuous; upper cuts ${(o.trivMax - hi).toFixed(4)} (${cutPct.toFixed(1)}% total)`;
        statusBadgeClass = "tier-c";
      } else if (hiVac) {
        statusText = `Upper vacuous; lower cuts ${(lo - o.trivMin).toFixed(4)} (${cutPct.toFixed(1)}% total)`;
        statusBadgeClass = "tier-c";
      }

      const pct = (v) => Math.max(0, Math.min(100, ((v - o.axisMin) / (o.axisMax - o.axisMin)) * 100));
      const pLo = pct(lo), pHi = pct(hi), pZero = pct(0);
      const pTrivLo = pct(o.trivMin), pTrivHi = pct(o.trivMax);

      const card = document.createElement("article");
      card.className = "obs-card";
      card.innerHTML = `
        <div class="obs-card-head">
          <h4>${o.name}</h4>
          <span class="tier-badge ${statusBadgeClass}">${o.symbol}</span>
        </div>
        <div class="obs-interval">[${lo >= 0 ? "+" : ""}${lo.toFixed(5)}${loVac ? " (vac.)" : ""}, ${hi >= 0 ? "+" : ""}${hi.toFixed(5)}${hiVac ? " (vac.)" : ""}]</div>
        <div style="font-size:12px;color:var(--ink-muted);margin-bottom:4px;"><strong>Trivial spectrum:</strong> ${o.trivStr} &middot; <strong>${statusText}</strong></div>
        <svg viewBox="0 0 360 48" style="width:100%;height:auto;display:block" role="img" aria-label="${o.name} interval vs trivial spectral range">
          <rect x="0" y="20" width="360" height="6" rx="3" fill="var(--border)" opacity="0.45"></rect>
          <rect x="${(pTrivLo * 3.6).toFixed(1)}" y="11" width="${Math.max(4, (pTrivHi - pTrivLo) * 3.6).toFixed(1)}" height="24" rx="4" fill="#94a3b8" opacity="0.32" stroke="#64748b" stroke-width="1"></rect>
          <line x1="${(pZero * 3.6).toFixed(1)}" x2="${(pZero * 3.6).toFixed(1)}" y1="6" y2="38" stroke="var(--ink-faint)" stroke-dasharray="3 2"></line>
          <rect x="${(pLo * 3.6).toFixed(1)}" y="17" width="${Math.max(4, (pHi - pLo) * 3.6).toFixed(1)}" height="12" rx="6" fill="${(loVac && hiVac) ? "var(--amber)" : (o.id === "kagome_C2" ? "var(--emerald)" : "var(--crimson)")}" opacity="${(loVac && hiVac) ? "0.7" : "0.92"}"></rect>
          <text x="2" y="46" font-size="10" fill="var(--ink-faint)">${o.axisMin}</text>
          <text x="${(pZero * 3.6).toFixed(1)}" y="46" text-anchor="middle" font-size="10" fill="var(--ink-faint)">0</text>
          <text x="358" y="46" text-anchor="end" font-size="10" fill="var(--ink-faint)">+${o.axisMax}</text>
        </svg>
        <div class="obs-meta">
          <span>Tilt ${o.lamStr} &middot; &phi;<sub>+</sub>=${o.phiPlusStr}, &phi;<sub>&minus;</sub>=${o.phiMinusStr}</span>
          <span>Gray band = trivial spectrum</span>
        </div>
        <div style="font-size:12px;color:var(--ink-muted)"><code>${o.leanThm}</code> &mdash; ${o.note}</div>
      `;
      grid.appendChild(card);
    });
  }

  eubSlider.addEventListener("input", () => {
    const val = parseFloat(eubSlider.value);
    presetBtns.forEach((b) => b.classList.toggle("active", Math.abs(parseFloat(b.dataset.eub) - val) < 1e-6));
    renderObservables(val);
  });

  presetBtns.forEach((btn) => {
    btn.addEventListener("click", () => {
      const val = parseFloat(btn.dataset.eub);
      eubSlider.value = String(val);
      presetBtns.forEach((b) => b.classList.toggle("active", b === btn));
      renderObservables(val);
    });
  });

  /* =========================================================================
   * 3. Kagome Method-Class Ladder Explorer
   * ========================================================================= */
  const KAGOME_MILESTONES = [
    { name: "Anderson (1951)", val: -0.500000, frac: "-1 / 2", cls: "cluster", kind: "lit", note: "3-site triangle analytic lower bound." },
    { name: "Ours Tier A (12-site)", val: -929 / 2000, frac: "-929 / 2000", cls: "cluster", kind: "ours", note: "Lean 4.36.0 Rumer-block PSD proof across 36 exported integer blocks (KagomeCert.lean; Python correspondence)." },
    { name: "Misguich–Bernu (2005)", val: -0.454976, frac: "-0.909952 / 2", cls: "cluster", kind: "lit", note: "PRB 71, 014417 footnote 29 (24-site open cluster; stood 21 years)." },
    { name: "Bright Burrow PR #290556", val: -11297 / 25000, frac: "-11297 / 25000", cls: "cluster", kind: "lit", note: "Dec 14, 2026 open bit-exact 19-site cluster benchmark." },
    { name: "Ours v1 k19+12 (int128)", val: -847 / 1875, frac: "-847 / 1875", cls: "cluster", kind: "ours", note: "v1 Tier A+ zero-float __int128 coupled 19-site D2 + 12-site D6 (+0.000147 J vs Bright Burrow)." },
    { name: "Ours v2 k21+12 (int128)", val: -6769 / 15000, frac: "-6769 / 15000", cls: "cluster", kind: "ours", note: "v2 Wave 2 Tier A+ zero-float __int128 (9 blocks, d_max=117,572, Kagome21Cert.lean)." },
    { name: "Open PRs #236033/#241386", val: -18009 / 40000, frac: "-18009 / 40000", cls: "cluster", kind: "lit", note: "Open, unmerged Dec 2026 LeftToSolve 18-site multi-swap cluster PRs (no Lean 4)." },
    { name: "FLAGSHIP Ours v2 k24_d6", val: -1799 / 4000, frac: "-1799 / 4000", cls: "cluster", kind: "flagship", note: "Crosses -0.450 J bit-exactly! 12 D6xZ2 blocks (2,704,156 states, d_max=225,757, +0.002130 J above Bright Burrow = 14.5x v1 margin, Kagome24Cert.lean)." },
    { name: "Open PR #300432 (+522 [H,O]=0)", val: -0.449033, frac: "-1796130471 / 4e9", cls: "entropy", kind: "ent", note: "Method Class II: open, unmerged 18+16+16 clusters + 522 commutator constraints (no Lean 4)." },
    { name: "Open PR #382474 (Entropy/RDM)", val: -0.446080, frac: "FP entropy dual", cls: "entropy", kind: "ent", note: "Method Class II: open, unmerged floating-point conditional-entropy dual on lefttosolve2/open-math-agents (with FP error analysis, no Lean 4)." },
    { name: "Open PR #414826 (ours, unmerged)", val: -0.446055, frac: "FP entropy dual", cls: "entropy", kind: "ent", note: "Method Class II: our open, unmerged floating-point conditional-entropy dual PR building on #382474 & #359114 (Apache-2.0); alongside open upper PR #414827 (-0.43433 J, building on #399403/#401942)." },
    { name: "Open PR #417466 (Entropy Dual)", val: -0.4460508, frac: "FP entropy dual", cls: "entropy", kind: "ent", note: "Method Class II: open, unmerged floating-point conditional-entropy dual Python verifier (with FP error analysis, no Lean 4)." }
  ];

  let kagMode = "cluster";
  let selKagIdx = 7;

  function renderKagomeLadder() {
    const list = kagMode === "cluster"
      ? KAGOME_MILESTONES.filter((m) => m.cls === "cluster")
      : KAGOME_MILESTONES;
    if (selKagIdx >= list.length) selKagIdx = list.length - 1;

    const svg = document.getElementById("kagomeLadderSvg");
    svg.innerHTML = "";
    const W = 740, H = 340, padL = 68, padR = 24, padT = 26, padB = 56;
    const yMin = -0.504, yMax = -0.435;
    const sx = (i) => padL + (i / Math.max(1, list.length - 1)) * (W - padL - padR);
    const sy = (y) => padT + ((yMax - y) / (yMax - yMin)) * (H - padT - padB);

    // DMRG line
    svg.appendChild(el("line", { x1: padL, x2: W - padR, y1: sy(-0.43865), y2: sy(-0.43865), stroke: "#16a34a", "stroke-width": 1.6, "stroke-dasharray": "5 3" }));
    svg.appendChild(el("text", { x: padL + 6, y: sy(-0.43865) - 5, "font-size": 11, "font-weight": 700, fill: "#16a34a" }, "Heuristic DMRG / iPESS estimate (-0.43865 J)"));

    // -0.450 J reference
    svg.appendChild(el("line", { x1: padL, x2: W - padR, y1: sy(-0.450), y2: sy(-0.450), stroke: "var(--crimson)", "stroke-width": 1.2, "stroke-dasharray": "4 3", opacity: 0.75 }));
    svg.appendChild(el("text", { x: padL + 6, y: sy(-0.450) - 5, "font-size": 10.5, "font-weight": 700, fill: "var(--crimson)" }, "-0.450 J reference"));

    [-0.50, -0.48, -0.46, -0.44].forEach((yv) => {
      svg.appendChild(el("line", { x1: padL, x2: W - padR, y1: sy(yv), y2: sy(yv), stroke: "var(--border)", "stroke-dasharray": "3 3" }));
      svg.appendChild(el("text", { x: padL - 8, y: sy(yv) + 4, "text-anchor": "end", "font-size": 11, fill: "var(--ink-muted)" }, yv.toFixed(2)));
    });

    // Polyline within cluster class
    const clPts = list.map((m, i) => ({ m, i })).filter((x) => x.m.cls === "cluster");
    if (clPts.length > 1) {
      svg.appendChild(el("path", {
        d: clPts.map((p, k) => `${k === 0 ? "M" : "L"}${sx(p.i).toFixed(1)},${sy(p.m.val).toFixed(1)}`).join(" "),
        fill: "none", stroke: "#94a3b8", "stroke-width": 1.8
      }));
    }

    list.forEach((m, i) => {
      const col = m.kind === "flagship" ? "var(--crimson)" : m.kind === "ours" ? "var(--emerald)" : m.kind === "ent" ? "var(--amber)" : "#64748b";
      const isSel = i === selKagIdx;
      const g = el("g", { style: "cursor:pointer" });
      g.addEventListener("click", () => { selKagIdx = i; renderKagomeLadder(); });
      g.appendChild(el("circle", {
        cx: sx(i), cy: sy(m.val), r: m.kind === "flagship" ? 8.5 : (isSel ? 7 : 5.5),
        fill: col, stroke: isSel ? "var(--ink)" : "var(--surface)", "stroke-width": isSel ? 2.2 : 1.2
      }));
      svg.appendChild(g);
      svg.appendChild(el("text", {
        x: sx(i), y: H - padB + 15, "text-anchor": "end",
        transform: `rotate(-25 ${sx(i)} ${H - padB + 15})`,
        "font-size": 9.6, "font-weight": isSel ? 700 : 500, fill: isSel ? col : "var(--ink-muted)"
      }, m.name.replace("FLAGSHIP ", "")));
    });

    const m = list[selKagIdx];
    const insp = document.getElementById("kagomeInspector");
    insp.innerHTML = `
      <div class="stat-head">
        <span class="tier-badge ${m.cls === "cluster" ? "tier-aplus" : "tier-amber"}">${m.cls === "cluster" ? "Method Class I · Pure Cluster" : "Method Class II · Open Entropy/Comm. PR"}</span>
      </div>
      <h4>${m.name}</h4>
      <dl class="kv-list">
        <dt>Lower Bound</dt><dd>${m.val.toFixed(6)} J</dd>
        <dt>Exact / Type</dt><dd>${m.frac}</dd>
        <dt>Gap to DMRG</dt><dd>${(-0.43865 - m.val).toFixed(6)} J</dd>
        <dt>vs Bright Burrow</dt><dd>${(m.val - (-0.45188) >= 0 ? "+" : "")}${(m.val - (-0.45188)).toFixed(6)} J</dd>
      </dl>
      <p style="margin:4px 0 0;font-size:12.8px;color:var(--ink-muted)">${m.note}</p>
    `;
  }

  document.getElementById("kagModeCluster").addEventListener("click", () => {
    kagMode = "cluster"; selKagIdx = 7;
    document.getElementById("kagModeCluster").classList.add("active");
    document.getElementById("kagModeAll").classList.remove("active");
    renderKagomeLadder();
  });
  document.getElementById("kagModeAll").addEventListener("click", () => {
    kagMode = "all"; selKagIdx = 7;
    document.getElementById("kagModeAll").classList.add("active");
    document.getElementById("kagModeCluster").classList.remove("active");
    renderKagomeLadder();
  });

  /* =========================================================================
   * 4. Flagship Kagome-24 12-Block SHA-256 Table (Exact from bitexact_v2_report.json)
   * ========================================================================= */
  const K24_BLOCKS = [
    { irrep: "A1_p", idim: 1, dim: 113121, nnz: 19101842, mode: "In-VRAM", gib: "23.85 GiB", hr: 33, margin: "21,227,673,850,109", shaA: "6430a3f31d8630812ef735ef45751972801bfce8e917a913dfb303fb10ca4354", shaL: "a760a12da7bdea83d44fda27fb662c0dec1589d97916252aa66d9d99b255a9d5" },
    { irrep: "A2_p", idim: 1, dim: 112659, nnz: 19023990, mode: "In-VRAM", gib: "23.65 GiB", hr: 33, margin: "40,323,325,829,666", shaA: "c9baa315dec0af0e5da744cbaa66875358a0eb3a6c621c9fb72e4c023821436b", shaL: "d049c691d3ff2b84aac0bc19f1d61f15df354c8027bfbfb932073d3b889614e3" },
    { irrep: "B1_p", idim: 1, dim: 112468, nnz: 18992564, mode: "In-VRAM", gib: "23.57 GiB", hr: 33, margin: "43,049,601,535,260", shaA: "6c046b288b39e3ec570417a94be5fb76ee3538d3a9f68f101e8e3ceaffa09f66", shaL: "cbba6467305c57d90af64e5aa828bd874313ce8b703a948db588a0e1098764bc" },
    { irrep: "B2_p", idim: 1, dim: 112468, nnz: 18995653, mode: "In-VRAM", gib: "23.57 GiB", hr: 33, margin: "41,628,289,530,721", shaA: "0b3c2724ef9b68e556b76e496d20ad67474240dec66513cc3410fd3a8a5e4037", shaL: "480fb66576134660c20dea1f1585e68db0a14fff5581eb74aaf18012b115dafb" },
    { irrep: "E1_p", idim: 2, dim: 224924, nnz: 50244823, mode: "NVMe OOC", gib: "94.26 GiB", hr: 30, margin: "64,163,456,507,365", shaA: "2978b9e898c08b4a4e2b8b1cc688d17e03bd5092ad5d0dcc1a34f4e6770ef523", shaL: "32e3e1c7aabc2824d03ab5eef04244aecfede2d783dd9c74200daa60520b97a5" },
    { irrep: "E2_p", idim: 2, dim: 225757, nnz: 50417281, mode: "NVMe OOC", gib: "94.96 GiB", hr: 30, margin: "64,643,916,846,445", shaA: "479d6e6f124e9357a2e1a6d1e455e707500d6186eb32738df06a2c1627e67c35", shaL: "64257f20d0843c3bc26b9810c02a94e0b627cbc61ef2c88a9fa45a515661aeed" },
    { irrep: "A1_m", idim: 1, dim: 112777, nnz: 19043390, mode: "In-VRAM", gib: "23.70 GiB", hr: 33, margin: "21,253,255,889,004", shaA: "5b1fc2c669c4ffde6a01f66a333924db9c9a0fdde1391dde741de3e5fddfcc94", shaL: "d95cbf63757a567c31a3066ef8b96dadf017bcb6d36659f7ef61bb5acdc0db54" },
    { irrep: "A2_m", idim: 1, dim: 112315, nnz: 18972394, mode: "In-VRAM", gib: "23.51 GiB", hr: 33, margin: "43,532,875,498,670", shaA: "bd3499fb577c9d334a952c892291bf3e1d47f9d748921f965ae153d14604ef75", shaL: "57c247474261bced60efcfdec493bccdd34c5c1391cfd96ff85c5114b2f76beb" },
    { irrep: "B1_m", idim: 1, dim: 112812, nnz: 19047462, mode: "In-VRAM", gib: "23.72 GiB", hr: 33, margin: "40,005,971,498,531", shaA: "b1a2bc90c74f98e1124678577026102eca9fb637b34d2803e8fa21deb57c493d", shaL: "b4e8eba576eaf1bde2432fb755714a528d83631169b8c1a4146afcefd417ed36" },
    { irrep: "B2_m", idim: 1, dim: 112812, nnz: 19050559, mode: "In-VRAM", gib: "23.72 GiB", hr: 33, margin: "40,766,074,698,933", shaA: "4eefde5692f648d0165a9ed2aa8c8014ac5a7fbc5a1e60287dfd5691928728f6", shaL: "e67591b23a64812a00b4799109248340a20e676327a46efd704ca3e01948f6c6" },
    { irrep: "E1_m", idim: 2, dim: 225604, nnz: 50381702, mode: "NVMe OOC", gib: "94.83 GiB", hr: 30, margin: "64,814,024,302,637", shaA: "54572f2bc9a30961b3d7cb36f1053717ba65c7bc5b33fafb05c8bea4d7e72a9e", shaL: "4c3aa8473125a3091763f53cf672d6d50bfce267d309b11c70517ab689a365fb" },
    { irrep: "E2_m", idim: 2, dim: 225077, nnz: 50280402, mode: "NVMe OOC", gib: "94.39 GiB", hr: 30, margin: "69,264,647,633,912", shaA: "e4200a14b41ee33a5b041b6741575e0dca3c88a61adf20c6bd26a66579284bd8", shaL: "6ba319d2846a50a000d9a65ed4162225cd3eb09f8a081ab9014d68137c9077d1" }
  ];

  function renderK24Table(filter) {
    const body = document.getElementById("k24TableBody");
    body.innerHTML = "";
    const rows = K24_BLOCKS.filter((b) => filter === "all" || (filter === "1d" && b.idim === 1) || (filter === "2d" && b.idim === 2));
    rows.forEach((b) => {
      const tr = document.createElement("tr");
      tr.innerHTML = `
        <td class="mono"><strong>${b.irrep}</strong></td>
        <td><span class="tier-badge ${b.idim === 2 ? "tier-aplus" : "tier-a"}">${b.idim}D</span></td>
        <td class="num mono">${b.dim.toLocaleString()}</td>
        <td class="num mono">${b.nnz.toLocaleString()}</td>
        <td>${b.mode} (${b.gib})</td>
        <td class="num mono">${b.hr} bits</td>
        <td class="num mono">${b.margin}</td>
        <td class="mono">
          A:${b.shaA.slice(0, 12)}&hellip; L:${b.shaL.slice(0, 12)}&hellip;
          <button class="copy-btn" type="button" data-copy="A_csr=${b.shaA} L_packed=${b.shaL}">Copy</button>
        </td>
      `;
      body.appendChild(tr);
    });
    body.querySelectorAll(".copy-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        const text = btn.getAttribute("data-copy");
        if (navigator.clipboard && navigator.clipboard.writeText) {
          navigator.clipboard.writeText(text).catch(() => {});
        }
        btn.textContent = "Copied";
        setTimeout(() => { btn.textContent = "Copy"; }, 1200);
      });
    });
  }

  document.getElementById("k24FilterBar").querySelectorAll(".seg-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.getElementById("k24FilterBar").querySelectorAll(".seg-btn").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      renderK24Table(btn.dataset.filter);
    });
  });

  /* =========================================================================
   * 5. Lean 4.36.0 Axiom Audit Table (All 9 v2 Modules)
   * ========================================================================= */
  const LEAN_MODULES = [
    { mod: "Triangular13Cert.lean", tier: "Tier A (Lean PSD on 36 Rumer blks, J2=1/8)", count: "5 / 41", ax: "2 zero-axiom (∅) · 3 standard [propext, Classical.choice, Quot.sound]" },
    { mod: "TriangularJ1J2Cert.lean", tier: "Tier A+ (tri_19_hex 6-pt DSL; abstract tiling)", count: "13 / 13", ax: "1 zero-axiom (∅) · 6 [propext] · 6 standard" },
    { mod: "ObservableEnclosure.lean", tier: "Pillar C (Abstract Theorems C1–C3)", count: "3 / 3", ax: "3 standard [propext, Classical.choice, Quot.sound]" },
    { mod: "ObservableCert.lean", tier: "Tier A+ (Tri C1/C2 + 4 Kagome demo)", count: "18 / 18", ax: "8 [propext] · 10 standard" },
    { mod: "FrustrationFreeGap.lean", tier: "Standalone (Frustration-Free Only)", count: "2 / 2", ax: "2 standard (Knabe / Gosset–Mozgunov)" },
    { mod: "Kagome21Cert.lean", tier: "Tier A+ (k21 + k12, -6769/15000)", count: "5 / 5", ax: "2 zero-axiom (∅) · 1 [propext] · 2 standard" },
    { mod: "Square21Cert.lean", tier: "Tier A+ (sq_21_oct, -5087/10000)", count: "4 / 4", ax: "1 zero-axiom (∅) · 1 [propext] · 2 standard" },
    { mod: "Triangular21Cert.lean", tier: "Tier A+ (tri_21_tri, 3 J2 pts)", count: "10 / 10", ax: "1 zero-axiom (∅) · 3 [propext] · 6 standard" },
    { mod: "Kagome24Cert.lean", tier: "Tier A+ FLAGSHIP (-1799/4000 J)", count: "4 / 4", ax: "1 zero-axiom (∅) · 1 [propext] · 2 standard" }
  ];

  const leanBody = document.getElementById("leanAuditBody");
  LEAN_MODULES.forEach((m) => {
    const tr = document.createElement("tr");
    tr.innerHTML = `<td class="mono"><strong>${m.mod}</strong></td><td>${m.tier}</td><td class="num mono">${m.count}</td><td>${m.ax}</td>`;
    leanBody.appendChild(tr);
  });

  // Initial renders
  renderTriPicker();
  renderTriChart();
  renderTriInspector();
  renderObservables(-0.4386);
  renderKagomeLadder();
  renderK24Table("all");
})();
