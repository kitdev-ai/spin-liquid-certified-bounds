(() => {
  "use strict";

  const SVG_NS = "http://www.w3.org/2000/svg";

  function el(tag, attrs = {}, parent = null) {
    const node = document.createElementNS(SVG_NS, tag);
    for (const [k, v] of Object.entries(attrs)) {
      node.setAttribute(k, String(v));
    }
    if (parent) parent.appendChild(node);
    return node;
  }

  /* =========================================================================
   * 1. THEME TOGGLE
   * ========================================================================= */
  const themeToggle = document.getElementById("themeToggle");
  const iconSun = document.getElementById("themeIconSun");
  const iconMoon = document.getElementById("themeIconMoon");

  function setTheme(theme) {
    document.documentElement.setAttribute("data-theme", theme);
    const isDark = theme === "dark";
    if (isDark) {
      iconSun.setAttribute("hidden", "");
      iconMoon.removeAttribute("hidden");
    } else {
      iconSun.removeAttribute("hidden");
      iconMoon.setAttribute("hidden", "");
    }
    try {
      localStorage.setItem("spinliquid_theme", theme);
    } catch (_) {}
    renderAllCharts();
  }

  themeToggle.addEventListener("click", () => {
    const cur = document.documentElement.getAttribute("data-theme") || "light";
    setTheme(cur === "dark" ? "light" : "dark");
  });

  /* =========================================================================
   * 2. GROUND-TRUTH DATA (100% matching Release v1.0.1 & SIGNOFF_AUDIT_137B9DC)
   * ========================================================================= */
  const KAGOME_DMRG = -0.43865;
  const SQUARE_DMRG = -0.4968;

  const KAGOME_MILESTONES = [
    {
      id: "anderson1951",
      shortLabel: "Anderson (1951)",
      year: "1951",
      title: "Anderson Triangle Decomposition",
      fraction: "-1 / 2 J",
      decimal: -0.5,
      decimalStr: "-0.500000 J",
      cluster: "3-site triangle",
      method: "Analytic exact diagonalization",
      tier: "lit",
      tierLabel: "Historical Benchmark",
      inZoom: false,
      note: "P. W. Anderson's classic local-Hamiltonian lower bound decomposing the Kagome lattice into corner-sharing equilateral triangles."
    },
    {
      id: "star12_1param",
      shortLabel: "12-Site 1-Param",
      year: "Classic",
      title: "12-Site Star (1-Parameter Bond Reweight)",
      fraction: "-0.471758 J",
      decimal: -0.471758,
      decimalStr: "-0.471758 J",
      cluster: "12-site Star of David",
      method: "1-param bond reweight ED (Gate-0 verified)",
      tier: "lit",
      tierLabel: "Literature",
      inZoom: false,
      note: "Reweighting interior hexagon bonds vs. outer star triangles improves substantially over the 3-site bound without multi-body counterterms."
    },
    {
      id: "ours_kagome12",
      shortLabel: "Ours · Tier A (12-Site)",
      year: "Dec 2026",
      title: "Ours: 12-Site D6 Star (Pure Lean 4 Kernel)",
      fraction: "-929 / 2000 J",
      decimal: -0.4645,
      decimalStr: "-0.464500 J",
      cluster: "12-site D6 Star (36 Rumer blocks, dim 924)",
      method: "Pure Lean 4 kernel (by decide, strict δ = 0)",
      tier: "tiera",
      tierLabel: "Ours · Tier A",
      inZoom: false,
      note: "100% verified inside the Lean 4.36.0 kernel (0 sorry, 0 custom axioms, 0 native_decide). Beats 12-site 1-param bond reweighting by +0.007258 J using 2+4+6-body counterterms."
    },
    {
      id: "misguich2005",
      shortLabel: "Misguich–Bernu (2005)",
      year: "2005",
      title: "Misguich & Bernu (21-Year Standing Bound)",
      fraction: "-0.454976 J",
      decimal: -0.454976,
      decimalStr: "-0.454976 J",
      cluster: "Cluster decomposition",
      method: "Exact diagonalization",
      tier: "lit",
      tierLabel: "21-Year Benchmark",
      inZoom: true,
      note: "Stood as a landmark thermodynamic-limit lower bound on the 2D Kagome Heisenberg antiferromagnet for over two decades."
    },
    {
      id: "marchesi2026",
      shortLabel: "Marchesi (Dec 16, 2026)",
      year: "Dec 16, 2026",
      title: "Marco Marchesi (kagome-bounds)",
      fraction: "-0.452432 J",
      decimal: -0.452432,
      decimalStr: "-0.452432 J",
      cluster: "21-site cluster",
      method: "Cluster SDP / exact-rational decomposition",
      tier: "lit",
      tierLabel: "Dec 2026 Race",
      inZoom: true,
      note: "Published on Zenodo Dec 16, 2026 (marcomarchesi/kagome-bounds), breaking through the -0.453 J barrier on 2D Kagome."
    },
    {
      id: "brightburrow2026",
      shortLabel: "Bright Burrow (PR #290556)",
      year: "Dec 14, 2026",
      title: "Bright Burrow Labs (lefttosolve PR #290556)",
      fraction: "-11297 / 25000 J",
      decimal: -0.45188,
      decimalStr: "-0.451880 J",
      cluster: "19-site cluster (lefttosolve2/open-math-agents PR #290556)",
      method: "Bit-exact cluster benchmark",
      tier: "lit",
      tierLabel: "Open Benchmark PR",
      inZoom: true,
      inOpenPRs: true,
      note: "Bit-exact cluster lower bound submitted Dec 14, 2026 on lefttosolve2/open-math-agents (PR #290556) at exact fraction -11297/25000 = -0.451880 J."
    },
    {
      id: "ours_kagome19_12",
      shortLabel: "Ours · Tier A+ (19+12)",
      year: "Dec 2026",
      title: "Ours: Coupled 19-Site D2 + 12-Site D6 (Lean 4 + Bit-Exact)",
      fraction: "-847 / 1875 J",
      decimal: -847 / 1875,
      decimalStr: "-0.451733333... J",
      cluster: "19-site D2 (92,378 states) + 12-site D6 (36 blocks)",
      method: "Zero-float __int128 Cholesky (strict δ=0) + Lean 4 C*x=b",
      tier: "tieraplus",
      tierLabel: "Ours · Tier A+ Bit-Exact",
      inZoom: true,
      inOpenPRs: true,
      note: "Beats published Misguich–Bernu (-0.454976 J) and Bright Burrow PR #290556 (-11297/25000) by exact +11/75000 J with ZERO floating-point or Krylov trust and the first Lean 4.36.0 formalized framework. Contemporaneous open lefttosolve PRs (#236033–#382474) push KHAF tighter via multi-swap/commutator/entropy methods."
    },
    {
      id: "ours_kagome24",
      shortLabel: "Ours · Tier B (24-Site)",
      year: "Dec 2026",
      title: "Ours: 24-Site D6 Extended Star (All-Irrep Lanczos)",
      fraction: "-9023 / 20000 J",
      decimal: -9023 / 20000,
      decimalStr: "-0.451150 J",
      cluster: "24-site D6 Extended Star (dim S^z=0 = 2,704,156)",
      method: "0-axiom Lean 4 C*x=b + 6-irrep CUDA Lanczos (7.73e-15)",
      tier: "tierb",
      tierLabel: "Ours · Tier B",
      inZoom: true,
      inOpenPRs: true,
      note: "Beats Bright Burrow PR #290556 by +73/100000 = +0.000730 J. Global min λ_min/3 = -0.451138116155 J across all 6 D6 irreps + 3 seeds; safety cushion +1.188e-5 J (> 1.5e9 x residual)."
    },
    {
      id: "lts_pr236033",
      shortLabel: "PR #236033 (dicksonsam)",
      year: "Dec 13, 2026",
      title: "Open PR #236033 (dicksonsam · lefttosolve)",
      fraction: "-1801 / 4000 J",
      decimal: -1801 / 4000,
      decimalStr: "-0.450250 J",
      cluster: "18-site cluster, 13,213 multi-swap words",
      method: "Contemporaneous open (unmerged) PR; checked in PR comments",
      tier: "openpr",
      tierLabel: "Open PR (Unmerged)",
      inZoom: false,
      inOpenPRs: true,
      onlyOpenPRs: true,
      note: "Contemporaneous open (unmerged) community PR #236033 on lefttosolve2/open-math-agents (dicksonsam, Dec 13, 2026) using 13,213 multi-swap operator words on an 18-site cluster; independently checked in PR comments."
    },
    {
      id: "lts_pr241386",
      shortLabel: "PR #241386 (hrishikeshio)",
      year: "Dec 9–18, 2026",
      title: "Open PR #241386 (hrishikeshio · lefttosolve)",
      fraction: "-18009 / 40000 J",
      decimal: -18009 / 40000,
      decimalStr: "-0.450225 J",
      cluster: "18-site cluster, 5,030 1- to 4-swap D3 orbits",
      method: "Contemporaneous open (unmerged) PR",
      tier: "openpr",
      tierLabel: "Open PR (Unmerged)",
      inZoom: false,
      inOpenPRs: true,
      onlyOpenPRs: true,
      note: "Contemporaneous open (unmerged) community PR #241386 on lefttosolve2/open-math-agents (hrishikeshio, Dec 9–18, 2026) using 5,030 1- to 4-swap D3 orbits on 18 sites, plus an exact integer upper bound of -81/200 = -0.405 J."
    },
    {
      id: "lts_pr300432",
      shortLabel: "PR #300432 (treybeathard)",
      year: "Dec 15–23, 2026",
      title: "Open PR #300432 (treybeathard-jpg · lefttosolve)",
      fraction: "-1796130471 / 4000000000 J",
      decimal: -1796130471 / 4000000000,
      decimalStr: "-0.449033 J",
      cluster: "18+16+16 clusters, 11,965 multi-swap orbits + 522 commutators",
      method: "Contemporaneous open (unmerged) PR; checked in PR comments",
      tier: "openpr",
      tierLabel: "Open PR (Unmerged)",
      inZoom: false,
      inOpenPRs: true,
      onlyOpenPRs: true,
      note: "Contemporaneous open (unmerged) community PR #300432 on lefttosolve2/open-math-agents (treybeathard-jpg, Dec 15–23, 2026) combining 18+16+16 clusters, 11,965 multi-swap orbits, and 522 ground-state commutator constraints [H, O_k] = 0; independently checked in PR comments."
    },
    {
      id: "lts_pr382474",
      shortLabel: "PR #382474 (retiredrats)",
      year: "Dec 27, 2026",
      title: "Open PR #382474 (retiredrats · lefttosolve)",
      fraction: "-0.446080 J",
      decimal: -0.44608,
      decimalStr: "-0.446080 J",
      cluster: "Entropy / RDM relaxation (building on #359114)",
      method: "Contemporaneous open (unmerged) PR; awaiting replay & review",
      tier: "openpr",
      tierLabel: "Open PR (Review Pending)",
      inZoom: false,
      inOpenPRs: true,
      onlyOpenPRs: true,
      note: "Contemporaneous open (unmerged) community PR #382474 on lefttosolve2/open-math-agents (retiredrats, Dec 27, 2026, building on #359114) using entropy/RDM bounds; currently awaiting container replay and mathematical review."
    }
  ];

  const SQUARE_MILESTONES = [
    {
      id: "sq_2x2",
      shortLabel: "2x2 Anderson",
      year: "Classic",
      title: "Square 2×2 Anderson Plaquette",
      fraction: "-3 / 4 J1",
      decimal: -0.75,
      decimalStr: "-0.750000 J1",
      cluster: "2×2 plaquette (4 sites)",
      method: "Analytic / Gate-0 exact ED",
      tier: "lit",
      tierLabel: "Historical",
      inFrontier: false,
      note: "Elementary 4-site plaquette lower bound for the frustrated Square J1-J2 model at J2/J1 = 0.5."
    },
    {
      id: "sq_3x3",
      shortLabel: "3x3 1-Param (N → ∞)",
      year: "Literature",
      title: "Published 3×3 1-Parameter Bound (N → ∞)",
      fraction: "-0.548588 J1",
      decimal: -0.548588,
      decimalStr: "-0.548588 J1",
      cluster: "3×3 patch (9 sites)",
      method: "1-parameter bond reweighting",
      tier: "lit",
      tierLabel: "Literature N → ∞",
      inFrontier: true,
      note: "Standing small-patch thermodynamic-limit reference bound for Square J1-J2 (J2/J1 = 0.5)."
    },
    {
      id: "ours_sq3x4",
      shortLabel: "Ours · Tier A (3x4)",
      year: "Dec 2026",
      title: "Ours: 3×4 D2 Rectangle (Pure Lean 4 Kernel)",
      fraction: "-1069 / 2000 J1",
      decimal: -0.5345,
      decimalStr: "-0.534500 J1",
      cluster: "3×4 D2 (25 Rumer blocks, dim 924)",
      method: "Pure Lean 4 kernel (by decide, strict δ = 0)",
      tier: "tiera",
      tierLabel: "Ours · Tier A",
      inFrontier: true,
      note: "First-ever pure Lean 4 kernel-certified thermodynamic lower bound for 2D Square J1-J2 (0 sorry, 0 custom axioms, 0 native_decide). Beats 3×3 by +0.014088 J1."
    },
    {
      id: "sq_4x4_ceiling",
      shortLabel: "4x4 PBC Ceiling",
      year: "Structural Limit",
      title: "4×4 Periodic-Torus Structural Ceiling",
      fraction: "-0.528620 J1",
      decimal: -0.52862,
      decimalStr: "-0.528620 J1",
      cluster: "4×4 patch (16 sites)",
      method: "Exact 4×4 PBC ground-state ceiling",
      tier: "lit",
      tierLabel: "Structural Ceiling",
      inFrontier: true,
      note: "Any local relaxation supported on a 4×4 patch cannot exceed E0(PBC 4×4)/16 = -0.528620 J1 (even with distance-3 counterterms, since every 4×4 translate bijects onto Z4×Z4). Our 4×4 bundle hit -0.529043 J1 (99.92% of ceiling), showing that breaking past -0.52862 J1 cannot be achieved by any 4×4-patch relaxation."
    },
    {
      id: "qmbcertify",
      shortLabel: "QMBCertify (10x10 finite)",
      year: "PRX 2024 / SciPost 2026",
      title: "QMBCertify (Wang, Surace/Jansen, Frérot, Renou, Magron, Acín — Finite 10×10 PBC)",
      fraction: "-0.510800 J1",
      decimal: -0.5108,
      decimalStr: "-0.510800 J1 (N = 100)",
      cluster: "Finite 10×10 PBC torus (N = 100)",
      method: "Floating-point noncommutative polynomial / SDP relaxation",
      tier: "lit",
      tierLabel: "Finite-Size SciPost 2026",
      inFrontier: true,
      note: "Tightest published floating-point SDP lower bound on a finite 10×10 periodic torus (N = 100 sites) by Wang, Jansen, Frérot, Renou, Magron, and Acín (SciPost Phys. 21, 074, 2026; building on PRX 14, 031006, 2024). Separate from Kull, Schuch, Dive, and Navascués (PRX 14, 021008, 2024)."
    },
    {
      id: "ours_sq18",
      shortLabel: "Ours · Tier A+ (18-Site)",
      year: "Dec 2026",
      title: "Ours: 18-Site Diamond (Bit-Exact N → ∞)",
      fraction: "-1277 / 2500 J1",
      decimal: -1277 / 2500,
      decimalStr: "-0.510800 J1 (N → ∞)",
      cluster: "18-site D2 Diamond (48,620 states, 4 blocks)",
      method: "Zero-float __int128 Cholesky (strict δ=0) + Lean 4 C*x=b",
      tier: "tieraplus",
      tierLabel: "Ours · Tier A+ N → ∞",
      inFrontier: true,
      note: "Matches finite-size 10×10 QMBCertify (-0.5108 J1) rigorously in the thermodynamic limit N → ∞ with 100% zero-float __int128 Cholesky (43–47 bits headroom, 0 Krylov trust)."
    },
    {
      id: "ours_sq21",
      shortLabel: "Ours · Tier B (21-Site)",
      year: "Dec 2026",
      title: "Ours: 21-Site D4 Octagon (All-Irrep Lanczos)",
      fraction: "-5087 / 10000 J1",
      decimal: -5087 / 10000,
      decimalStr: "-0.508700 J1 (N → ∞)",
      cluster: "21-site D4 Octagon (dim S^z=1/2 = 352,716)",
      method: "0-axiom Lean 4 C*x=b + 5-irrep CUDA Lanczos (2.96e-15)",
      tier: "tierb",
      tierLabel: "Ours · Tier B N → ∞",
      inFrontier: true,
      note: "Surpasses finite 10×10 QMBCertify by +21/10000 = +0.002100 J1 rigorously in N → ∞. Global min -0.508660758689 J1 across all 5 D4 irreps + 3 seeds; safety cushion +3.924e-5 J1 (> 1.3e10 x residual)."
    }
  ];

  /* Exact coordinates and bonds extracted directly from spin_liquid_gpu/lattices.py */
  const GEOM_RAW = {
    kagome12: {
      pos: [[1.0, 0.0], [2.0, 0.0], [2.5, 0.866], [2.0, 1.7321], [1.0, 1.7321], [0.5, 0.866], [1.5, -0.866], [3.0, 0.0], [3.0, 1.7321], [1.5, 2.5981], [0.0, 1.7321], [0.0, 0.0]],
      sub: [1, 0, 2, 1, 0, 2, 2, 1, 0, 2, 1, 0],
      nn: [[0, 1], [0, 5], [0, 6], [0, 11], [1, 2], [1, 6], [1, 7], [2, 3], [2, 7], [2, 8], [3, 4], [3, 8], [3, 9], [4, 5], [4, 9], [4, 10], [5, 10], [5, 11]],
      nnn: [[0, 2], [0, 4], [1, 3], [1, 5], [2, 4], [3, 5], [6, 7], [6, 11], [7, 8], [8, 9], [9, 10], [10, 11]],
      rings: [[0, 1, 2, 3, 4, 5]],
      dimerPairs: [[[0, 1], [3, 4]], [[1, 6], [4, 9]]]
    },
    kagome19: {
      pos: [[0.0, 1.7321], [0.0, 0.0], [1.0, 0.0], [0.5, 0.866], [1.0, 1.7321], [2.0, 1.7321], [1.5, 2.5981], [1.5, -0.866], [2.0, 0.0], [3.0, 0.0], [2.5, 0.866], [3.0, 1.7321], [4.0, 1.7321], [3.5, 2.5981], [3.5, -0.866], [4.0, 0.0], [5.0, 0.0], [4.5, 0.866], [5.0, 1.7321]],
      sub: [1, 0, 1, 2, 0, 1, 2, 2, 0, 1, 2, 0, 1, 2, 2, 0, 1, 2, 0],
      nn: [[0, 3], [0, 4], [1, 2], [1, 3], [2, 3], [2, 7], [2, 8], [3, 4], [4, 5], [4, 6], [5, 6], [5, 10], [5, 11], [7, 8], [8, 9], [8, 10], [9, 10], [9, 14], [9, 15], [10, 11], [11, 12], [11, 13], [12, 13], [12, 17], [12, 18], [14, 15], [15, 16], [15, 17], [16, 17], [17, 18]],
      nnn: [[0, 1], [0, 6], [1, 7], [2, 4], [2, 10], [3, 5], [3, 8], [4, 10], [5, 8], [5, 13], [6, 11], [7, 9], [8, 14], [9, 11], [9, 17], [10, 12], [10, 15], [11, 17], [12, 15], [13, 18], [14, 16], [16, 18]],
      rings: [[2, 8, 10, 5, 4, 3], [9, 10, 11, 12, 17, 15]],
      dimerPairs: [[[4, 5], [2, 8]], [[11, 12], [9, 15]], [[5, 10], [8, 9]]]
    },
    kagome24: {
      pos: [[-1.0, 0.0], [-1.0, 1.7321], [0.0, 1.7321], [-0.5, 2.5981], [1.0, 3.4641], [-0.5, -0.866], [0.0, 0.0], [1.0, 0.0], [0.5, 0.866], [1.0, 1.7321], [2.0, 1.7321], [1.5, 2.5981], [2.0, 3.4641], [1.0, -1.7321], [2.0, -1.7321], [1.5, -0.866], [2.0, 0.0], [3.0, 0.0], [2.5, 0.866], [3.0, 1.7321], [4.0, 1.7321], [3.5, 2.5981], [3.5, -0.866], [4.0, 0.0]],
      sub: [1, 0, 1, 2, 1, 2, 0, 1, 2, 0, 1, 2, 0, 0, 1, 2, 0, 1, 2, 0, 1, 2, 2, 0],
      nn: [[0, 5], [0, 6], [1, 2], [1, 3], [2, 3], [2, 8], [2, 9], [4, 11], [4, 12], [5, 6], [6, 7], [6, 8], [7, 8], [7, 15], [7, 16], [8, 9], [9, 10], [9, 11], [10, 11], [10, 18], [10, 19], [11, 12], [13, 14], [13, 15], [14, 15], [15, 16], [16, 17], [16, 18], [17, 18], [17, 22], [17, 23], [18, 19], [19, 20], [19, 21], [20, 21], [22, 23]],
      nnn: [[0, 1], [0, 8], [1, 8], [2, 6], [2, 11], [3, 4], [3, 9], [4, 9], [5, 7], [5, 13], [6, 15], [7, 9], [7, 13], [7, 18], [8, 10], [8, 16], [9, 18], [10, 12], [10, 16], [10, 21], [11, 19], [12, 21], [14, 16], [14, 22], [15, 17], [16, 22], [17, 19], [18, 20], [18, 23], [20, 23]],
      rings: [[7, 8, 9, 10, 18, 16]],
      dimerPairs: [[[9, 10], [7, 16]], [[4, 12], [13, 14]], [[1, 3], [22, 23]]]
    },
    square18: {
      pos: [[0.0, 0.0], [1.0, -1.0], [1.0, 0.0], [1.0, 1.0], [2.0, -2.0], [2.0, -1.0], [2.0, 0.0], [2.0, 1.0], [2.0, 2.0], [3.0, -2.0], [3.0, -1.0], [3.0, 0.0], [3.0, 1.0], [3.0, 2.0], [4.0, -1.0], [4.0, 0.0], [4.0, 1.0], [5.0, 0.0]],
      sub: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      nn: [[0, 2], [1, 2], [1, 5], [2, 3], [2, 6], [3, 7], [4, 5], [4, 9], [5, 6], [5, 10], [6, 7], [6, 11], [7, 8], [7, 12], [8, 13], [9, 10], [10, 11], [10, 14], [11, 12], [11, 15], [12, 13], [12, 16], [14, 15], [15, 16], [15, 17]],
      nnn: [[0, 1], [0, 3], [1, 4], [1, 6], [2, 5], [2, 7], [3, 6], [3, 8], [4, 10], [5, 9], [5, 11], [6, 10], [6, 12], [7, 11], [7, 13], [8, 12], [9, 14], [10, 15], [11, 14], [11, 16], [12, 15], [13, 16], [14, 17], [16, 17]],
      rings: [[1, 5, 6, 2], [2, 6, 7, 3], [4, 9, 10, 5], [5, 10, 11, 6], [6, 11, 12, 7], [7, 12, 13, 8], [10, 14, 15, 11], [11, 15, 16, 12]],
      dimerPairs: [[[5, 6], [10, 11]], [[6, 7], [11, 12]]]
    },
    square21: {
      pos: [[0.0, 1.0], [0.0, 2.0], [0.0, 3.0], [1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0], [1.0, 4.0], [2.0, 0.0], [2.0, 1.0], [2.0, 2.0], [2.0, 3.0], [2.0, 4.0], [3.0, 0.0], [3.0, 1.0], [3.0, 2.0], [3.0, 3.0], [3.0, 4.0], [4.0, 1.0], [4.0, 2.0], [4.0, 3.0]],
      sub: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      nn: [[0, 1], [0, 4], [1, 2], [1, 5], [2, 6], [3, 4], [3, 8], [4, 5], [4, 9], [5, 6], [5, 10], [6, 7], [6, 11], [7, 12], [8, 9], [8, 13], [9, 10], [9, 14], [10, 11], [10, 15], [11, 12], [11, 16], [12, 17], [13, 14], [14, 15], [14, 18], [15, 16], [15, 19], [16, 17], [16, 20], [18, 19], [19, 20]],
      nnn: [[0, 3], [0, 5], [1, 4], [1, 6], [2, 5], [2, 7], [3, 9], [4, 8], [4, 10], [5, 9], [5, 11], [6, 10], [6, 12], [7, 11], [8, 14], [9, 13], [9, 15], [10, 14], [10, 16], [11, 15], [11, 17], [12, 16], [13, 18], [14, 19], [15, 18], [15, 20], [16, 19], [17, 20]],
      rings: [[0, 4, 5, 1], [1, 5, 6, 2], [3, 8, 9, 4], [4, 9, 10, 5], [5, 10, 11, 6], [6, 11, 12, 7], [8, 13, 14, 9], [9, 14, 15, 10], [10, 15, 16, 11], [11, 16, 17, 12], [14, 18, 19, 15], [15, 19, 20, 16]],
      dimerPairs: [[[4, 5], [9, 10]], [[10, 11], [15, 16]]]
    }
  };

  const CLUSTER_META = {
    kagome12: {
      tierClass: "tier-a",
      tierText: "Tier A · Pure Lean 4 Kernel",
      title: "Kagome 12-Site D6 Star of David",
      boundExact: "-929 / 2000 J",
      boundDec: "-0.464500000 J (μ = -2787/2000)",
      sites: "12 sites",
      group: "D6 (order 12, 1 orientation)",
      hilbert: "2^12 = 4,096",
      szDim: "dim(S^z = 0) = 924",
      blocks: "36 SU(2) × D6 Rumer blocks (max d = 52, sum = 924)",
      zeroSum: "C*x = b verified in Lean 4 (0 axioms, 0 defect)",
      summary: "All 36 symmetry-reduced integer Rumer blocks are certified strictly δ = 0 (min Gershgorin margin = 524,400) directly inside the Lean 4.36.0 kernel via by decide. Beats classic 12-site bond reweighting (-0.471758 J) by +0.007258 J."
    },
    kagome19_12: {
      tierClass: "tier-aplus",
      tierText: "Tier A+ · Bit-Exact Zero-Float",
      title: "Coupled Kagome 19-Site D2 Double-Star + 12-Site D6 Star",
      boundExact: "-847 / 1875 J",
      boundDec: "-0.451733333... J (μ19 = -6769/5000, μ12 = -7/5000)",
      sites: "19 + 12 sites (coupled)",
      group: "D2 (3 rot.) + D6 (1 rot.)",
      hilbert: "2^19 = 524,288 | 2^12 = 4,096",
      szDim: "92,378 (S^z=1/2) + 924 (S^z=0)",
      blocks: "4 orthogonal D2 blocks (23,224 / 23,098 / 23,028 / 23,028) + 36 D6 Rumer blocks",
      zeroSum: "567 × 312 sparse C*x = b (250 free vars, 0 defect, Lean [propext])",
      summary: "Coupling the 19-site Double-Star (2 hexagons + 2/4/6-body counterterms) with a 12-site Star partner unlocks 250 zero-sum degrees of freedom, beating published Misguich–Bernu (-0.454976 J) and Bright Burrow PR #290556 (-11297/25000) by exact +11/75000 J with ZERO floating-point or Krylov trust and the first Lean 4.36.0 formalized framework."
    },
    kagome24: {
      tierClass: "tier-b",
      tierText: "Tier B · < 8e-15 All-Irrep Lanczos",
      title: "Kagome 24-Site D6 Extended Star",
      boundExact: "-9023 / 20000 J",
      boundDec: "-0.451150000 J (μ = -27069/20000)",
      sites: "24 sites",
      group: "D6 (order 12, 1 orientation)",
      hilbert: "2^24 = 16,777,216",
      szDim: "dim(S^z = 0) = 2,704,156",
      blocks: "All 6 D6 irreps (A1, A2, B1, B2, E1, E2) + 3 independent seeds",
      zeroSum: "69 × 27 C*x = b (18 free vars, 0 defect, Lean 0 axioms)",
      summary: "Global minimum λ_min/3 = -0.451138116155 J (S = 0 in A1) verified to max_irrep_res0 = 7.729e-15 with conservative cushion +1.188e-5 J (> 1.54e9 x worst residual). Beats Bright Burrow PR #290556 by +73/100000 = +0.000730 J."
    },
    square18: {
      tierClass: "tier-aplus",
      tierText: "Tier A+ · Bit-Exact N → ∞",
      title: "Square J1–J2 18-Site D2 Diamond (J2/J1 = 0.5)",
      boundExact: "-1277 / 2500 J1",
      boundDec: "-0.510800000 J1 (exact Q e0 = -0.5107387045 J1)",
      sites: "18 sites",
      group: "D2 (order 4, 2 orientations)",
      hilbert: "2^18 = 262,144",
      szDim: "dim(S^z = 0) = 48,620",
      blocks: "4 orthogonal D2 blocks (12,300 / 12,300 / 12,010 / 12,010)",
      zeroSum: "122 × 185 sparse C*x = b (159 free vars, 0 defect, Lean [propext])",
      summary: "Breaks far past the 4×4 periodic ceiling (-0.528620 J1) and matches finite 10×10 QMBCertify (-0.5108 J1) rigorously in N → ∞ using 100% zero-float __int128 Cholesky (strict δ = 0, 43–47 bits headroom)."
    },
    square21: {
      tierClass: "tier-b",
      tierText: "Tier B · < 3e-15 All-Irrep Lanczos",
      title: "Square J1–J2 21-Site D4 Octagon (J2/J1 = 0.5)",
      boundExact: "-5087 / 10000 J1",
      boundDec: "-0.508700000 J1 (λ_min = -0.508660758689 J1)",
      sites: "21 sites (5×5 minus 4 corners)",
      group: "D4 (order 8, 1 orientation)",
      hilbert: "2^21 = 2,097,152",
      szDim: "dim(S^z = 1/2) = 352,716",
      blocks: "All 5 D4 irreps (A1, A2, B1, B2, E) + 3 independent seeds",
      zeroSum: "122 × 128 C*x = b (102 free vars, 0 defect, Lean 0 axioms)",
      summary: "Surpasses finite 10×10 QMBCertify by +21/10000 = +0.002100 J1 rigorously in N → ∞. Global min in B1 verified to max_irrep_res0 = 2.964e-15 with conservative cushion +3.924e-5 J1 (> 1.32e10 x worst residual)."
    }
  };

  /* =========================================================================
   * 3. CHART COLOR HELPERS
   * ========================================================================= */
  function cssVar(name) {
    return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  }

  function tierColor(tier) {
    if (tier === "tiera") return cssVar("--cobalt");
    if (tier === "tieraplus") return cssVar("--emerald");
    if (tier === "tierb") return cssVar("--indigo");
    if (tier === "openpr") return cssVar("--ink-faint");
    return cssVar("--amber");
  }

  function tierBadgeClass(tier) {
    if (tier === "tiera") return "tier-a";
    if (tier === "tieraplus") return "tier-aplus";
    if (tier === "tierb") return "tier-b";
    if (tier === "openpr") return "tier-openpr";
    return "tier-lit";
  }

  /* =========================================================================
   * 4. SECTION 1 — KAGOME TIMELINE & SQUARE LADDER SVGS
   * ========================================================================= */
  let kagomeMode = "full";
  let selectedKagomeId = "ours_kagome19_12";
  let squareMode = "frontier";
  let selectedSquareId = "ours_sq18";

  function renderInspector(containerId, item, dmrgValue, unit, extraComparison) {
    const box = document.getElementById(containerId);
    const gap = Math.abs(dmrgValue - item.decimal);
    box.innerHTML = `
      <div>
        <div class="inspector-top">
          <span class="tier-badge ${tierBadgeClass(item.tier)}">${item.tierLabel}</span>
          <span class="inspector-year">${item.year}</span>
        </div>
        <h4 class="inspector-title">${item.title}</h4>
        <div class="inspector-value">${item.fraction}</div>
        <div class="inspector-subval">${item.decimalStr}</div>
        <dl class="inspector-dl">
          <div class="inspector-row"><dt>Cluster</dt><dd>${item.cluster}</dd></div>
          <div class="inspector-row"><dt>Verification</dt><dd>${item.method}</dd></div>
          <div class="inspector-row"><dt>Margin to DMRG (${dmrgValue} ${unit})</dt><dd>${gap.toFixed(5)} ${unit}</dd></div>
          ${extraComparison ? `<div class="inspector-row"><dt>${extraComparison.label}</dt><dd>${extraComparison.value}</dd></div>` : ""}
        </dl>
      </div>
      <p class="inspector-note">${item.note}</p>
    `;
  }

  function renderKagomeTimeline() {
    const svg = document.getElementById("kagomeTimelineSvg");
    svg.innerHTML = "";
    const items = kagomeMode === "zoom"
      ? KAGOME_MILESTONES.filter((m) => m.inZoom)
      : kagomeMode === "openprs"
        ? KAGOME_MILESTONES.filter((m) => m.inOpenPRs)
        : KAGOME_MILESTONES.filter((m) => !m.onlyOpenPRs);

    if (!items.some((m) => m.id === selectedKagomeId)) {
      selectedKagomeId = "ours_kagome19_12";
    }

    const W = 760, H = 360;
    const pad = { top: 36, right: 34, bottom: 82, left: 102 };
    const plotW = W - pad.left - pad.right;
    const plotH = H - pad.top - pad.bottom;

    const yMin = kagomeMode === "zoom" ? -0.4562 : kagomeMode === "openprs" ? -0.4530 : -0.506;
    const yMax = kagomeMode === "zoom" ? -0.4372 : kagomeMode === "openprs" ? -0.4372 : -0.434;
    const mapY = (val) => pad.top + ((yMax - val) / (yMax - yMin)) * plotH;
    const mapX = (i) => pad.left + (items.length === 1 ? plotW / 2 : (i / (items.length - 1)) * plotW);

    const gridColor = cssVar("--border");
    const inkMuted = cssVar("--ink-muted");
    const ink = cssVar("--ink");
    const rose = cssVar("--rose");
    const surface = cssVar("--surface");

    // Y grid ticks
    const ticks = kagomeMode === "zoom"
      ? [-0.455, -0.452, -0.450, -0.445, -0.440, -0.43865]
      : kagomeMode === "openprs"
        ? [-0.452, -0.450, -0.448, -0.446, -0.442, -0.43865]
        : [-0.50, -0.48, -0.46, -0.45, -0.44];

    ticks.forEach((t) => {
      const y = mapY(t);
      const isDmrg = Math.abs(t - KAGOME_DMRG) < 1e-6;
      el("line", {
        x1: pad.left, y1: y, x2: W - pad.right, y2: y,
        stroke: isDmrg ? rose : gridColor,
        "stroke-width": isDmrg ? 1.8 : 1,
        "stroke-dasharray": isDmrg ? "6 4" : "none",
        opacity: isDmrg ? 0.9 : 0.7
      }, svg);
      if (!isDmrg) {
        const lbl = el("text", {
          x: pad.left - 10, y: y + 4,
          "text-anchor": "end", fill: inkMuted, "font-size": 11,
          "font-family": "ui-monospace, Menlo, monospace"
        }, svg);
        lbl.textContent = t.toFixed(3);
      }
    });

    // DMRG ceiling line & shaded unsolved gap
    const yDmrg = mapY(KAGOME_DMRG);
    const topShownVal = kagomeMode === "openprs" ? -0.44608 : -9023 / 20000;
    const yBest = mapY(topShownVal);
    el("rect", {
      x: pad.left, y: yDmrg, width: plotW, height: Math.max(0, yBest - yDmrg),
      fill: rose, opacity: 0.06
    }, svg);
    el("line", {
      x1: pad.left, y1: yDmrg, x2: W - pad.right, y2: yDmrg,
      stroke: rose, "stroke-width": 1.8, "stroke-dasharray": "6 4"
    }, svg);
    const dmrgText = el("text", {
      x: W - pad.right - 6, y: yDmrg - 7,
      "text-anchor": "end", fill: rose, "font-size": 11, "font-weight": 700,
      "font-family": "ui-monospace, Menlo, monospace"
    }, svg);
    dmrgText.textContent = "DMRG upper bound: -0.43865 J";

    // Unsolved gap annotation
    const gapText = el("text", {
      x: pad.left + 10, y: (yDmrg + yBest) / 2 + 4,
      fill: rose, "font-size": 10.5, "font-weight": 600, opacity: 0.85
    }, svg);
    gapText.textContent = kagomeMode === "openprs"
      ? "Open spin-liquid window (0.00743 J from open PR #382474 to DMRG)"
      : "Open spin-liquid window (0.01250 J from our Tier B to DMRG)";

    // Step polyline connecting milestones
    let pathD = "";
    items.forEach((m, i) => {
      const x = mapX(i), y = mapY(m.decimal);
      pathD += (i === 0 ? `M ${x} ${y}` : ` L ${x} ${y}`);
    });
    el("path", {
      d: pathD, fill: "none", stroke: cssVar("--border-strong"),
      "stroke-width": 2.2, "stroke-linejoin": "round"
    }, svg);

    // Axis title
    const yAxisTitle = el("text", {
      x: 18, y: pad.top + plotH / 2,
      transform: `rotate(-90 18 ${pad.top + plotH / 2})`,
      "text-anchor": "middle", fill: inkMuted, "font-size": 11.5, "font-weight": 600
    }, svg);
    yAxisTitle.textContent = "Energy Lower Bound e0 / J (higher = tighter)";

    // Nodes
    items.forEach((m, i) => {
      const x = mapX(i);
      const y = mapY(m.decimal);
      const col = tierColor(m.tier);
      const isSelected = m.id === selectedKagomeId;

      const g = el("g", { class: "milestone-node", tabindex: "0", role: "button", "aria-label": `${m.title}: ${m.decimalStr}` }, svg);

      // Vertical drop guideline
      el("line", {
        x1: x, y1: y, x2: x, y2: pad.top + plotH,
        stroke: isSelected ? col : gridColor,
        "stroke-width": isSelected ? 1.5 : 1,
        "stroke-dasharray": "3 3",
        opacity: isSelected ? 0.8 : 0.45
      }, g);

      // Outer pulse ring
      el("circle", {
        class: "node-ring",
        cx: x, cy: y, r: isSelected ? 14 : 11,
        fill: col, opacity: isSelected ? 0.24 : 0.08
      }, g);

      // Core dot
      el("circle", {
        cx: x, cy: y, r: isSelected ? 7.5 : 6,
        fill: col, stroke: surface, "stroke-width": 2.2
      }, g);

      // Value callout for our bounds or selected
      if (isSelected || m.tier === "tieraplus" || m.tier === "tierb") {
        const yOff = ((m.id === "ours_kagome19_12" && (kagomeMode === "zoom" || kagomeMode === "openprs")) || (m.id === "lts_pr241386" && kagomeMode === "openprs")) ? 22 : -13;
        const valText = el("text", {
          x: i === items.length - 1 ? x - 4 : x,
          y: y + yOff,
          "text-anchor": i === items.length - 1 ? "end" : "middle",
          fill: col, "font-size": 10.5, "font-weight": 700,
          "font-family": "ui-monospace, Menlo, monospace"
        }, g);
        valText.textContent = m.decimal.toFixed(5);
      }

      // X-axis rotated label
      const xLbl = el("text", {
        x: x, y: pad.top + plotH + 18,
        "text-anchor": "end",
        transform: `rotate(-26 ${x} ${pad.top + plotH + 18})`,
        fill: isSelected ? ink : inkMuted,
        "font-size": 11,
        "font-weight": isSelected ? 700 : 500
      }, g);
      xLbl.textContent = m.shortLabel;

      const selectHandler = () => {
        selectedKagomeId = m.id;
        renderKagomeTimeline();
      };
      g.addEventListener("click", selectHandler);
      g.addEventListener("mouseenter", selectHandler);
      g.addEventListener("keydown", (e) => {
        if (e.key === "Enter" || e.key === " ") {
          e.preventDefault();
          selectHandler();
        }
      });
    });

    const active = items.find((m) => m.id === selectedKagomeId) || items[items.length - 2];
    const diffBB = active.decimal - (-11297 / 25000);
    const diffStr = Math.abs(diffBB) < 1e-12
      ? "0.000000 J (baseline)"
      : `${diffBB > 0 ? "+" : ""}${diffBB.toFixed(6)} J`;
    renderInspector("kagomeInspector", active, KAGOME_DMRG, "J", {
      label: "vs. Bright Burrow (-11297/25000)",
      value: diffStr
    });
  }

  function renderSquareLadder() {
    const svg = document.getElementById("squareLadderSvg");
    svg.innerHTML = "";
    const items = squareMode === "frontier"
      ? SQUARE_MILESTONES.filter((m) => m.inFrontier)
      : SQUARE_MILESTONES;

    if (!items.some((m) => m.id === selectedSquareId)) {
      selectedSquareId = "ours_sq18";
    }

    const W = 760, H = 350;
    const pad = { top: 34, right: 34, bottom: 44, left: 174 };
    const plotW = W - pad.left - pad.right;
    const plotH = H - pad.top - pad.bottom;

    const xMin = squareMode === "frontier" ? -0.554 : -0.765;
    const xMax = -0.493;
    const mapX = (val) => pad.left + ((val - xMin) / (xMax - xMin)) * plotW;
    const rowH = plotH / items.length;

    const gridColor = cssVar("--border");
    const inkMuted = cssVar("--ink-muted");
    const ink = cssVar("--ink");
    const rose = cssVar("--rose");
    const surface = cssVar("--surface");

    const ticks = squareMode === "frontier"
      ? [-0.55, -0.54, -0.53, -0.52, -0.51, -0.50]
      : [-0.75, -0.70, -0.65, -0.60, -0.55, -0.50];

    ticks.forEach((t) => {
      const x = mapX(t);
      el("line", {
        x1: x, y1: pad.top, x2: x, y2: H - pad.bottom,
        stroke: gridColor, "stroke-width": 1, opacity: 0.7
      }, svg);
      const lbl = el("text", {
        x: x, y: H - pad.bottom + 18,
        "text-anchor": "middle", fill: inkMuted, "font-size": 11,
        "font-family": "ui-monospace, Menlo, monospace"
      }, svg);
      lbl.textContent = t.toFixed(2);
    });

    // DMRG ceiling vertical line
    const xDmrg = mapX(SQUARE_DMRG);
    el("line", {
      x1: xDmrg, y1: pad.top - 6, x2: xDmrg, y2: H - pad.bottom,
      stroke: rose, "stroke-width": 2, "stroke-dasharray": "6 4"
    }, svg);
    const dmrgLbl = el("text", {
      x: xDmrg - 6, y: pad.top - 12,
      "text-anchor": "end", fill: rose, "font-size": 11, "font-weight": 700,
      "font-family": "ui-monospace, Menlo, monospace"
    }, svg);
    dmrgLbl.textContent = "DMRG (N → ∞): -0.4968 J1";

    // Axis title
    const axLbl = el("text", {
      x: pad.left + plotW / 2, y: H - 8,
      "text-anchor": "middle", fill: inkMuted, "font-size": 11.5, "font-weight": 600
    }, svg);
    axLbl.textContent = "Certified Energy Lower Bound e0 / J1 (further right = tighter)";

    // Horizontal ladder rungs
    items.forEach((m, i) => {
      const cy = pad.top + rowH * (i + 0.5);
      const xVal = mapX(m.decimal);
      const col = tierColor(m.tier);
      const isSelected = m.id === selectedSquareId;

      const g = el("g", { class: "milestone-node", tabindex: "0", role: "button", "aria-label": `${m.title}: ${m.decimalStr}` }, svg);

      // Subtle row highlight
      el("rect", {
        x: 8, y: cy - rowH * 0.42, width: W - 16, height: rowH * 0.84, rx: 8,
        fill: isSelected ? col : "transparent",
        opacity: isSelected ? 0.09 : 0
      }, g);

      // Label on left
      const lbl = el("text", {
        x: pad.left - 12, y: cy + 4,
        "text-anchor": "end", fill: isSelected ? ink : inkMuted,
        "font-size": 11.5, "font-weight": isSelected ? 700 : 500
      }, g);
      lbl.textContent = m.shortLabel;

      // Bar from left axis to bound
      el("line", {
        x1: pad.left, y1: cy, x2: xVal, y2: cy,
        stroke: col, "stroke-width": isSelected ? 6 : 4,
        "stroke-linecap": "round", opacity: isSelected ? 0.95 : 0.65
      }, g);

      // Endpoint marker
      el("circle", {
        class: "node-ring",
        cx: xVal, cy: cy, r: isSelected ? 12 : 9,
        fill: col, opacity: isSelected ? 0.25 : 0.08
      }, g);
      el("circle", {
        cx: xVal, cy: cy, r: isSelected ? 6.5 : 5.2,
        fill: col, stroke: surface, "stroke-width": 2
      }, g);

      // Value readout on right of dot
      const vTxt = el("text", {
        x: xVal + 11, y: cy + 4,
        "text-anchor": "start", fill: isSelected ? col : inkMuted,
        "font-size": 11, "font-weight": isSelected ? 700 : 600,
        "font-family": "ui-monospace, Menlo, monospace"
      }, g);
      vTxt.textContent = m.decimal.toFixed(4);

      const selectHandler = () => {
        selectedSquareId = m.id;
        renderSquareLadder();
      };
      g.addEventListener("click", selectHandler);
      g.addEventListener("mouseenter", selectHandler);
      g.addEventListener("keydown", (e) => {
        if (e.key === "Enter" || e.key === " ") {
          e.preventDefault();
          selectHandler();
        }
      });
    });

    const active = items.find((m) => m.id === selectedSquareId) || items[items.length - 2];
    const diffQmb = active.decimal - (-0.5108);
    const diffStr = Math.abs(diffQmb) < 1e-12
      ? "Matches finite 10×10 in N → ∞"
      : `${diffQmb > 0 ? "+" : ""}${diffQmb.toFixed(6)} J1`;
    renderInspector("squareInspector", active, SQUARE_DMRG, "J1", {
      label: "vs. QMBCertify (-0.5108)",
      value: diffStr
    });
  }

  function setKagomeMode(mode) {
    kagomeMode = mode;
    [
      ["kagomeModeFull", "full"],
      ["kagomeModeZoom", "zoom"],
      ["kagomeModeOpenPRs", "openprs"]
    ].forEach(([id, key]) => {
      const btn = document.getElementById(id);
      if (!btn) return;
      const active = key === mode;
      btn.classList.toggle("active", active);
      btn.setAttribute("aria-selected", active ? "true" : "false");
    });
    renderKagomeTimeline();
  }

  document.getElementById("kagomeModeFull").addEventListener("click", () => setKagomeMode("full"));
  document.getElementById("kagomeModeZoom").addEventListener("click", () => setKagomeMode("zoom"));
  document.getElementById("kagomeModeOpenPRs").addEventListener("click", () => setKagomeMode("openprs"));

  document.getElementById("squareModeFrontier").addEventListener("click", (e) => {
    squareMode = "frontier";
    e.currentTarget.classList.add("active");
    e.currentTarget.setAttribute("aria-selected", "true");
    document.getElementById("squareModeFull").classList.remove("active");
    document.getElementById("squareModeFull").setAttribute("aria-selected", "false");
    renderSquareLadder();
  });

  document.getElementById("squareModeFull").addEventListener("click", (e) => {
    squareMode = "full";
    e.currentTarget.classList.add("active");
    e.currentTarget.setAttribute("aria-selected", "true");
    document.getElementById("squareModeFrontier").classList.remove("active");
    document.getElementById("squareModeFrontier").setAttribute("aria-selected", "false");
    renderSquareLadder();
  });

  /* =========================================================================
   * 5. SECTION 2 — INTERACTIVE CLUSTER GEOMETRY EXPLORER
   * ========================================================================= */
  let activeCluster = "kagome19_12";
  const motifState = { "2body": true, "4body": true, "6body": true, indices: false };

  function drawSingleClusterIntoBox(svg, geomKey, box, labelText) {
    const g = GEOM_RAW[geomKey];
    const xs = g.pos.map((p) => p[0]);
    const ys = g.pos.map((p) => p[1]);
    const minX = Math.min(...xs), maxX = Math.max(...xs);
    const minY = Math.min(...ys), maxY = Math.max(...ys);
    const spanX = Math.max(1e-6, maxX - minX);
    const spanY = Math.max(1e-6, maxY - minY);
    const pad = 34;
    const scale = Math.min((box.w - 2 * pad) / spanX, (box.h - 2 * pad - 24) / spanY);
    const cxBox = box.x + box.w / 2;
    const cyBox = box.y + box.h / 2 + 10;
    const cxData = (minX + maxX) / 2;
    const cyData = (minY + maxY) / 2;

    const pt = (i) => [
      cxBox + (g.pos[i][0] - cxData) * scale,
      cyBox - (g.pos[i][1] - cyData) * scale
    ];

    const emerald = cssVar("--emerald");
    const cobalt = cssVar("--cobalt");
    const indigo = cssVar("--indigo");
    const amber = cssVar("--amber");
    const borderStrong = cssVar("--border-strong");
    const surface = cssVar("--surface");
    const ink = cssVar("--ink");
    const inkMuted = cssVar("--ink-muted");

    if (labelText) {
      const title = el("text", {
        x: box.x + box.w / 2, y: box.y + 22,
        "text-anchor": "middle", fill: inkMuted,
        "font-size": 12, "font-weight": 700,
        "font-family": "ui-monospace, Menlo, monospace"
      }, svg);
      title.textContent = labelText;
    }

    // 6-body (Kagome hexagon) or 4-body (Square 2x2 plaquette) ring fills
    const isSquare = geomKey.startsWith("square");
    if ((isSquare && motifState["4body"]) || (!isSquare && motifState["6body"])) {
      g.rings.forEach((cyc) => {
        const pts = cyc.map((idx) => pt(idx).join(",")).join(" ");
        el("polygon", {
          points: pts,
          fill: isSquare ? cobalt : emerald,
          opacity: isSquare ? 0.1 : 0.14,
          stroke: isSquare ? cobalt : emerald,
          "stroke-width": 1.6,
          "stroke-dasharray": isSquare ? "none" : "4 3"
        }, svg);
      });
    }

    // 2-body NNN dashed lines
    if (motifState["2body"]) {
      g.nnn.forEach(([i, j]) => {
        const [x1, y1] = pt(i), [x2, y2] = pt(j);
        el("line", {
          x1, y1, x2, y2,
          stroke: isSquare ? amber : borderStrong,
          "stroke-width": isSquare ? 1.25 : 1,
          "stroke-dasharray": "3 4",
          opacity: isSquare ? 0.45 : 0.38
        }, svg);
      });
    }

    // 2-body NN edges
    const nnLines = [];
    g.nn.forEach(([i, j]) => {
      const [x1, y1] = pt(i), [x2, y2] = pt(j);
      const line = el("line", {
        x1, y1, x2, y2,
        stroke: ink,
        "stroke-width": 2.2,
        opacity: 0.72
      }, svg);
      nnLines.push({ i, j, line });
    });

    // 4-body dimer-dimer counterterm motif highlight
    if (motifState["4body"] && g.dimerPairs) {
      g.dimerPairs.forEach(([[a, b], [c, d]]) => {
        const [xa, ya] = pt(a), [xb, yb] = pt(b);
        const [xc, yc] = pt(c), [xd, yd] = pt(d);
        el("line", {
          x1: xa, y1: ya, x2: xb, y2: yb,
          stroke: indigo, "stroke-width": 4.4, "stroke-linecap": "round", opacity: 0.65
        }, svg);
        el("line", {
          x1: xc, y1: yc, x2: xd, y2: yd,
          stroke: indigo, "stroke-width": 4.4, "stroke-linecap": "round", opacity: 0.65
        }, svg);
        el("line", {
          x1: (xa + xb) / 2, y1: (ya + yb) / 2,
          x2: (xc + xd) / 2, y2: (yc + yd) / 2,
          stroke: indigo, "stroke-width": 1.6, "stroke-dasharray": "3 3", opacity: 0.85
        }, svg);
      });
    }

    // Sublattice site colors
    const subColors = [emerald, cobalt, amber];
    const radius = g.pos.length > 20 ? 7.5 : 8.8;
    const caption = document.getElementById("clusterHoverCaption");

    g.pos.forEach((coord, idx) => {
      const [cx, cy] = pt(idx);
      const siteColor = isSquare ? cobalt : subColors[g.sub[idx] % 3];
      const group = el("g", { style: "cursor:pointer" }, svg);
      const circ = el("circle", {
        cx, cy, r: radius,
        fill: siteColor, stroke: surface, "stroke-width": 2.1
      }, group);

      if (motifState.indices) {
        const t = el("text", {
          x: cx, y: cy + 3.2,
          "text-anchor": "middle", fill: "#ffffff",
          "font-size": 8.5, "font-weight": 700,
          "font-family": "ui-monospace, Menlo, monospace",
          "pointer-events": "none"
        }, group);
        t.textContent = String(idx);
      }

      group.addEventListener("mouseenter", () => {
        circ.setAttribute("r", String(radius + 2.4));
        const deg = nnLines.filter((e) => e.i === idx || e.j === idx).length;
        nnLines.forEach((e) => {
          if (e.i === idx || e.j === idx) {
            e.line.setAttribute("stroke", emerald);
            e.line.setAttribute("stroke-width", "3.4");
            e.line.setAttribute("opacity", "1");
          }
        });
        caption.textContent = `${labelText || geomKey} · Site #${idx} at (${coord[0]}, ${coord[1]}) · sublattice τ=${g.sub[idx]} · ${deg} NN bonds inside cluster`;
      });

      group.addEventListener("mouseleave", () => {
        circ.setAttribute("r", String(radius));
        nnLines.forEach((e) => {
          e.line.setAttribute("stroke", ink);
          e.line.setAttribute("stroke-width", "2.2");
          e.line.setAttribute("opacity", "0.72");
        });
      });
    });
  }

  function renderClusterExplorer() {
    const svg = document.getElementById("clusterExplorerSvg");
    svg.innerHTML = "";
    const meta = CLUSTER_META[activeCluster];

    if (activeCluster === "kagome19_12") {
      // Side-by-side coupled cluster diagram
      drawSingleClusterIntoBox(svg, "kagome19", { x: 8, y: 12, w: 405, h: 396 }, "19-Site D2 Double-Star (μ19 = -6769/5000)");
      // Subtle divider + coupling badge
      el("line", {
        x1: 424, y1: 36, x2: 424, y2: 384,
        stroke: cssVar("--border"), "stroke-width": 1.3, "stroke-dasharray": "4 4"
      }, svg);
      const plusBg = el("circle", {
        cx: 424, cy: 210, r: 15,
        fill: cssVar("--emerald-soft"), stroke: cssVar("--emerald"), "stroke-width": 1.6
      }, svg);
      const plusTxt = el("text", {
        x: 424, y: 215, "text-anchor": "middle", fill: cssVar("--emerald"),
        "font-size": 16, "font-weight": 800
      }, svg);
      plusTxt.textContent = "+";
      drawSingleClusterIntoBox(svg, "kagome12", { x: 438, y: 40, w: 234, h: 340 }, "12-Site D6 Star (μ12 = -7/5000)");
      void plusBg;
    } else {
      drawSingleClusterIntoBox(svg, activeCluster, { x: 16, y: 10, w: 648, h: 400 }, meta.title);
    }

    const info = document.getElementById("clusterInfoPanel");
    info.innerHTML = `
      <span class="tier-badge ${meta.tierClass}">${meta.tierText}</span>
      <h3>${meta.title}</h3>
      <div class="cluster-bound-box">
        <div class="cluster-bound-label">Certified Infinite-Lattice Bound (N &rarr; &infin;)</div>
        <div class="cluster-bound-val">${meta.boundExact}</div>
        <div class="cluster-bound-sub">${meta.boundDec}</div>
      </div>
      <div class="spec-grid">
        <div class="spec-item"><span>Cluster Size</span><strong>${meta.sites}</strong></div>
        <div class="spec-item"><span>Point Group</span><strong>${meta.group}</strong></div>
        <div class="spec-item"><span>Full Hilbert Space</span><strong>${meta.hilbert}</strong></div>
        <div class="spec-item"><span>Certified S<sup>z</sup> Sector</span><strong>${meta.szDim}</strong></div>
      </div>
      <div class="block-breakdown">
        <p><strong>Symmetry / Block Decomposition:</strong> ${meta.blocks}</p>
        <p><strong>Zero-Sum Equation:</strong> ${meta.zeroSum}</p>
        <p>${meta.summary}</p>
      </div>
    `;
  }

  document.querySelectorAll(".cluster-tab").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".cluster-tab").forEach((b) => {
        b.classList.remove("active");
        b.setAttribute("aria-selected", "false");
      });
      btn.classList.add("active");
      btn.setAttribute("aria-selected", "true");
      activeCluster = btn.dataset.cluster;
      renderClusterExplorer();
    });
  });

  document.querySelectorAll(".motif-chip").forEach((chip) => {
    chip.addEventListener("click", () => {
      const k = chip.dataset.motif;
      motifState[k] = !motifState[k];
      chip.classList.toggle("active", motifState[k]);
      renderClusterExplorer();
    });
  });

  /* =========================================================================
   * 6. SECTION 3 — 3-TIER VERIFICATION & TRANSPARENT TCB EXPLORER
   * ========================================================================= */
  const TIER_CONTENT = {
    tierA: `
      <div class="panel-toolbar">
        <div>
          <h3 class="panel-title">Tier A · Pure Lean 4.36.0 Kernel Block-PSD &amp; Zero-Sum Proofs (Strict &delta; = 0)</h3>
          <p class="panel-subtitle">Cleared-integer zero-sum equation, sector dimension identities, all 36/25 Rumer block PSD certificates, and the abstract periodic Bravais tiling theorem proved inside Lean 4 (Python lattice-to-matrix bridge explicitly scoped below).</p>
        </div>
        <span class="tier-badge tier-a">0 sorry · 0 custom axioms · 0 native_decide</span>
      </div>
      <div class="tcb-grid">
        <div class="tcb-box">
          <h4>Verified Inside Pure Lean 4.36.0 Kernel</h4>
          <ul>
            <li><strong>Kagome 12-Site D6 Star (<code>KagomeCert.lean</code>):</strong> <code>e0 &ge; -929/2000 = -0.464500 J</code>; all 36 <code>SU(2) &times; D6</code> Rumer blocks (max <code>d = 52</code>, sum <code>924</code>) proved PSD via <code>by decide</code> + <code>posSemidef_of_checkIntCholeskyRows</code> (strict <code>&delta; = 0</code>, min margin <code>524,400</code>).</li>
            <li><strong>Square 3&times;4 D2 (<code>SquareJ1J2Cert.lean</code>):</strong> <code>e0 &ge; -1069/2000 = -0.534500 J1</code>; all 25 <code>SU(2) &times; D2</code> Rumer blocks (max <code>d = 84</code>, sum <code>924</code>) proved PSD inside Lean 4 kernel (strict <code>&delta; = 0</code>, min margin <code>524,400</code>).</li>
            <li><strong>Zero-Sum &amp; Tiling:</strong> <code>CInt * xInt = bInt</code> and sector dimension sums depend on <strong>0 axioms (&empty;)</strong>; abstract Bravais tiling theorem uses only standard Mathlib axioms.</li>
          </ul>
        </div>
        <div class="tcb-box tcb-external">
          <h4>Transparent TCB Boundary</h4>
          <ul>
            <li><strong>No external numerical trust:</strong> Neither floating-point arithmetic nor Krylov solvers are trusted for Tier A block PSD or zero-sum verification.</li>
            <li><strong>Explicit Python-to-Lean bridge (all tiers):</strong> Lean verifies concrete integer <code>CInt</code>/<code>bInt</code> identities and Rumer block PSD matrices, taking <code>hDecomp</code>/<code>hZeroSum</code>/<code>hLoc</code> as explicit hypotheses. The bridge from physical lattice spin operators to <code>CInt</code>/<code>bInt</code> and Rumer blocks is audited externally in Python (<code>validate_gate0.py</code> vs. brute-force 2<sup>12</sup> ED to &lt; 4.3&times;10<sup>&minus;14</sup> + exact-<code>Fraction</code> torus tiling).</li>
          </ul>
        </div>
      </div>
      <div class="table-scroll">
        <table class="data-table">
          <thead>
            <tr>
              <th>Model (N &rarr; &infin;)</th>
              <th>Cluster / Group</th>
              <th>Exact Rational Bound</th>
              <th class="num">Decimal</th>
              <th class="num">Rumer Blocks</th>
              <th class="num">Min Margin (&delta; = 0)</th>
              <th>Lean Module</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td><strong>Kagome KHAF</strong></td>
              <td>12-site Star (<em>D</em><sub>6</sub>)</td>
              <td class="mono"><strong>-929 / 2000 J</strong></td>
              <td class="num">-0.464500</td>
              <td class="num">36 / 36 (&Sigma; = 924)</td>
              <td class="num">+524,400</td>
              <td class="mono">KagomeCert.lean</td>
            </tr>
            <tr>
              <td><strong>Square J1–J2 (0.5)</strong></td>
              <td>3&times;4 Rectangle (<em>D</em><sub>2</sub>)</td>
              <td class="mono"><strong>-1069 / 2000 J1</strong></td>
              <td class="num">-0.534500</td>
              <td class="num">25 / 25 (&Sigma; = 924)</td>
              <td class="num">+524,400</td>
              <td class="mono">SquareJ1J2Cert.lean</td>
            </tr>
          </tbody>
        </table>
      </div>
    `,

    tierAPlus: `
      <div class="panel-toolbar">
        <div>
          <h3 class="panel-title">Tier A+ · 100% Bit-Exact Zero-Float <code>__int128</code> Cholesky + Lean 4 <code>C*x = b</code></h3>
          <p class="panel-subtitle">Orthogonal diagonal-Gram <em>S<sup>z</sup></em> &times; <em>D</em><sub>2</sub> blocks (<em>G<sub>ab</sub></em> = |<em>O<sub>a</sub></em>|&delta;<sub><em>ab</em></sub>) eliminate Rumer ill-conditioning and certify <code>S &middot; A_int &minus; L_int L_int<sup>T</sup> = E</code> with <code>E<sub>ii</sub> &ge; &Sigma;<sub>j&ne;i</sub> |E<sub>ij</sub>|</code> using zero floating-point instructions.</p>
        </div>
        <span class="tier-badge tier-aplus">ZERO Krylov Trust · Strict &delta; = 0</span>
      </div>
      <div class="tcb-grid">
        <div class="tcb-box">
          <h4>Verified With Zero Floats + Lean 4 Kernel</h4>
          <ul>
            <li><strong>Lean 4 Kernel:</strong> Cleared-integer <code>C*x = b</code> (<code>567&times;312</code> for Kagome 19+12; <code>122&times;185</code> for Square 18; <code>[propext]</code> only), exact <em>D</em><sub>2</sub> dimension completeness (<code>0</code> axioms), bound-margin inequalities, and periodic Bravais tiling theorems.</li>
            <li><strong>Zero-Float <code>__int128</code> Cholesky:</strong> Exact <code>int64</code> matrix assembly + PTX 128-bit integer Cholesky&ndash;Gershgorin check across all 8 blocks (35&ndash;47 bits signed headroom) + 36/36 zero-float Rumer blocks for the coupled Kagome 12-site partner (min margin <code>8,390,400</code>).</li>
            <li><strong>Independent CPU Audit:</strong> All 8 <code>A_int</code>/<code>L_int</code> SHA-256 digests, <code>563,992</code> full-column entries in pure-Python <code>Fraction</code>, and exact arbitrary-precision Python <code>int</code> margins matched bit-for-bit.</li>
          </ul>
        </div>
        <div class="tcb-box tcb-external">
          <h4>Transparent TCB Boundary</h4>
          <ul>
            <li><strong>Floating-point Cholesky is untrusted:</strong> FP64 only computes an integer candidate factor <code>L_int</code>. Soundness rests strictly on the exact integer residual check <code>S&middot;A_int &minus; L_int L_int<sup>T</sup> = E</code>.</li>
            <li><strong>External verifier:</strong> The 23k&times;23k and 12k&times;12k integer matrix checks run outside Lean (in <code>int128_cholesky_check.cu</code> + pure-Python <code>int</code> row cross-checks) because 21 GB of <code>L_int</code> matrices exceed Lean kernel memory.</li>
          </ul>
        </div>
      </div>
      <div class="table-scroll">
        <table class="data-table">
          <thead>
            <tr>
              <th>Cluster &amp; D<sub>2</sub> Block</th>
              <th class="num">Dim d</th>
              <th class="num">Gram |O<sub>a</sub>|</th>
              <th class="num">Scale S</th>
              <th class="num">__int128 Headroom</th>
              <th class="num">Min Gershgorin Margin (&delta;=0)</th>
              <th class="num">Min Row</th>
              <th>SHA-256 (L<sub>int</sub>)</th>
            </tr>
          </thead>
          <tbody>
            <tr><td><strong>Kagome-19</strong> · <code>A1_++</code></td><td class="num">23,224</td><td class="num">{1,2,4}</td><td class="num">2<sup>24</sup></td><td class="num">35 bits</td><td class="num">+12,524,375,458,581</td><td class="num">17080</td><td class="mono">1c8bdc8d778c0af0</td></tr>
            <tr><td><strong>Kagome-19</strong> · <code>B1_+-</code></td><td class="num">23,098</td><td class="num">{2,4}</td><td class="num">2<sup>20</sup></td><td class="num">39 bits</td><td class="num">+471,027,426</td><td class="num">16253</td><td class="mono">d26adb0a3696ec72</td></tr>
            <tr><td><strong>Kagome-19</strong> · <code>B2_-+</code></td><td class="num">23,028</td><td class="num">{2,4}</td><td class="num">2<sup>20</sup></td><td class="num">39 bits</td><td class="num">+189,214,169,892</td><td class="num">16754</td><td class="mono">aef38d4c4350358a</td></tr>
            <tr><td><strong>Kagome-19</strong> · <code>A2_--</code></td><td class="num">23,028</td><td class="num">{2,4}</td><td class="num">2<sup>20</sup></td><td class="num">39 bits</td><td class="num">+285,301,550,477</td><td class="num">22328</td><td class="mono">223172fd98364423</td></tr>
            <tr><td><strong>Square-18</strong> · <code>A1_++</code></td><td class="num">12,300</td><td class="num">{2,4}</td><td class="num">2<sup>24</sup></td><td class="num">43 bits</td><td class="num">+716,441,176,557</td><td class="num">9404</td><td class="mono">4e4fc085bf7564e8</td></tr>
            <tr><td><strong>Square-18</strong> · <code>B1_+-</code></td><td class="num">12,300</td><td class="num">{2,4}</td><td class="num">2<sup>24</sup></td><td class="num">43 bits</td><td class="num">+707,236,520,937</td><td class="num">9404</td><td class="mono">b494b19d7be287c3</td></tr>
            <tr><td><strong>Square-18</strong> · <code>B2_-+</code></td><td class="num">12,010</td><td class="num">{4}</td><td class="num">2<sup>20</sup></td><td class="num">47 bits</td><td class="num">+367,328,897,031</td><td class="num">4160</td><td class="mono">2d57b225fc74b498</td></tr>
            <tr><td><strong>Square-18</strong> · <code>A2_--</code></td><td class="num">12,010</td><td class="num">{4}</td><td class="num">2<sup>24</sup></td><td class="num">43 bits</td><td class="num">+1,912,446,989,244</td><td class="num">4160</td><td class="mono">09f19d9b6267bd70</td></tr>
          </tbody>
        </table>
      </div>
    `,

    tierB: `
      <div class="panel-toolbar">
        <div>
          <h3 class="panel-title">Tier B · 0-Axiom Lean 4 <code>C*x = b</code> + <code>&lt; 8&times;10<sup>&minus;15</sup></code> All-Irrep Full-<em>S<sup>z</sup></em> Lanczos</h3>
          <p class="panel-subtitle">Pushes cluster sizes to 24 sites (2.70M states) on Kagome and 21 sites (352.7k states) on Square J1–J2 with conservative safety buffers &gt; 10<sup>9</sup>&times; worst residual.</p>
        </div>
        <span class="tier-badge tier-b">All Point-Group Irreps + 3 Seeds</span>
      </div>
      <div class="tcb-grid">
        <div class="tcb-box">
          <h4>Verified Inside Lean 4 Kernel (0 Axioms for C*x = b)</h4>
          <ul>
            <li><strong>Kagome 24-Site (<code>KagomeWorldRecordCert.lean</code>):</strong> <code>69&times;27</code> exact cleared-integer <code>C*x = b</code> proved with <strong>0 axioms (&empty;)</strong> + periodic Bravais tiling theorem (<code>L1, L2 &ge; 7</code>) for <code>-9023/20000 = -0.451150 J</code>.</li>
            <li><strong>Square 21-Site (<code>SquareJ1J2WorldRecordCert.lean</code>):</strong> <code>122&times;128</code> exact cleared-integer <code>C*x = b</code> proved with <strong>0 axioms (&empty;)</strong> + periodic Bravais tiling theorem (<code>L1, L2 &ge; 9</code>) for <code>-5087/10000 = -0.508700 J1</code>.</li>
          </ul>
        </div>
        <div class="tcb-box tcb-external">
          <h4>Transparent TCB Boundary (External Krylov)</h4>
          <ul>
            <li><strong>Local spectral floor:</strong> Dense Cholesky on <code>dim = 2,704,156</code> is infeasible (58 TB), so local cluster eigenvalues are verified via FP64 CUDA Thick-Restart Lanczos across <strong>every</strong> point-group irrep + 3 independent random seeds (<code>m_max = 120, max_restarts = 120, tol = 1e-13</code>).</li>
            <li><strong>Safety cushions &amp; Bauer&ndash;Fike note:</strong> Partition-of-unity error &le; <code>2.18&times;10<sup>&minus;16</sup></code> (Kagome-24: <code>2.18e-16</code>; Square-21: <code>1.64e-16</code>); Kagome cushion <code>+1.188&times;10<sup>&minus;5</sup> J</code> (<code>1.54&times;10<sup>9</sup>&times;</code> max cluster res); Square cushion <code>+3.924&times;10<sup>&minus;5</sup> J1</code> (<code>1.32&times;10<sup>10</sup>&times;</code> max res). By Bauer&ndash;Fike, small residuals certify an eigenpair near &lambda;<sub>0</sub> rather than ruling out unvisited subspaces; mitigated by full-<em>S<sup>z</sup></em> all-irrep projection and 3 seeds.</li>
          </ul>
        </div>
      </div>
      <div class="table-scroll">
        <table class="data-table">
          <thead>
            <tr>
              <th>Cluster &amp; Irrep</th>
              <th class="num">d<sub>&Gamma;</sub></th>
              <th class="num">&lambda;<sub>0</sub> / site</th>
              <th class="num">Residual res0</th>
              <th class="num">Irrep Leak</th>
              <th>Lowest 4 Spins S</th>
            </tr>
          </thead>
          <tbody>
            <tr><td><strong>Kagome-24 (D<sub>6</sub>)</strong> · <code>A1</code> (global min)</td><td class="num">1</td><td class="num"><strong>-0.451138116155</strong></td><td class="num">5.461e-15</td><td class="num">4.21e-16</td><td class="mono">[0, 0, 1, 1]</td></tr>
            <tr><td><strong>Kagome-24 (D<sub>6</sub>)</strong> · <code>E2</code></td><td class="num">2</td><td class="num">-0.451137490649</td><td class="num">7.729e-15</td><td class="num">8.34e-16</td><td class="mono">[0, 0, 0, 1]</td></tr>
            <tr><td><strong>Kagome-24 (D<sub>6</sub>)</strong> · <code>A2</code></td><td class="num">1</td><td class="num">-0.451137387439</td><td class="num">4.921e-15</td><td class="num">4.44e-16</td><td class="mono">[0, 0, 0, 0]</td></tr>
            <tr><td><strong>Kagome-24 (D<sub>6</sub>)</strong> · <code>B1 / E1 / B2</code></td><td class="num">1,2,1</td><td class="num">-0.451064 &hellip; -0.451022</td><td class="num">&le; 6.415e-15</td><td class="num">&le; 1.21e-15</td><td class="mono">S &isin; {0, 1, 2}</td></tr>
            <tr><td><strong>Square-21 (D<sub>4</sub>)</strong> · <code>B1</code> (global min)</td><td class="num">1</td><td class="num"><strong>-0.508660758689</strong></td><td class="num">2.964e-15</td><td class="num">4.16e-16</td><td class="mono">[2.5, 0.5, 1.5, 0.5]</td></tr>
            <tr><td><strong>Square-21 (D<sub>4</sub>)</strong> · <code>A1 / E / B2 / A2</code></td><td class="num">1,2,1,1</td><td class="num">-0.508632 &hellip; -0.507057</td><td class="num">&le; 1.959e-15</td><td class="num">&le; 3.04e-16</td><td class="mono">S &isin; {0.5, 1.5, 2.5}</td></tr>
          </tbody>
        </table>
      </div>
    `
  };

  let activeTier = "tierAPlus";

  function renderTierPanel() {
    document.getElementById("tierDetailPanel").innerHTML = TIER_CONTENT[activeTier];
  }

  document.querySelectorAll(".tier-tab").forEach((tab) => {
    tab.addEventListener("click", () => {
      document.querySelectorAll(".tier-tab").forEach((t) => {
        t.classList.remove("active");
        t.setAttribute("aria-selected", "false");
      });
      tab.classList.add("active");
      tab.setAttribute("aria-selected", "true");
      activeTier = tab.dataset.tier;
      renderTierPanel();
    });
  });

  /* =========================================================================
   * 7. ONE-CLICK COPY BUTTONS
   * ========================================================================= */
  document.querySelectorAll(".copy-btn").forEach((btn) => {
    btn.addEventListener("click", async () => {
      const text = btn.dataset.copy;
      try {
        if (navigator.clipboard && navigator.clipboard.writeText) {
          await navigator.clipboard.writeText(text);
        } else {
          const ta = document.createElement("textarea");
          ta.value = text;
          ta.style.position = "fixed";
          ta.style.opacity = "0";
          document.body.appendChild(ta);
          ta.select();
          document.execCommand("copy");
          document.body.removeChild(ta);
        }
        const orig = btn.textContent;
        btn.textContent = "Copied";
        btn.classList.add("copied");
        setTimeout(() => {
          btn.textContent = orig;
          btn.classList.remove("copied");
        }, 1600);
      } catch (_) {
        btn.textContent = "Select & Copy";
      }
    });
  });

  /* =========================================================================
   * 8. INITIAL RENDER
   * ========================================================================= */
  function renderAllCharts() {
    renderKagomeTimeline();
    renderSquareLadder();
    renderClusterExplorer();
  }

  renderTierPanel();
  renderAllCharts();
})();
