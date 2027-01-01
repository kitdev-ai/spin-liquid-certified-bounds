// Publication-grade 8-10 page SciPost / PRX two-column Typst manuscript
// Compiled to paper/spin_liquid_certified_bounds.pdf (100% content parity with paper/main.tex)

#let paper_author = "Mohit (kitdev-ai)" // Note: replace with full legal name upon arXiv submission
#let paper_affil = "Independent Research / Maxwell-Lean Formalization Project"
#let paper_date = "December 31, 2026"
#let paper_release = "v2.0.0"
#let paper_repo = "https://github.com/kitdev-ai/spin-liquid-certified-bounds"
#let paper_showcase = "https://spinliquid.pages.dev/"

#set page(
  paper: "us-letter",
  margin: (top: 0.62in, bottom: 0.64in, left: 0.58in, right: 0.58in),
  columns: 2,
  header: context {
    if counter(page).get().first() > 1 [
      #set text(size: 7.4pt, fill: luma(100))
      #grid(
        columns: (1fr, auto),
        [Thermodynamic Lower Bounds & Observable Enclosures for 2D Quantum Spin Liquids],
        [Release #raw(paper_release)],
      )
      #v(-1pt)
      #line(length: 100%, stroke: 0.4pt + luma(195))
    ]
  },
  footer: context [
    #set align(center)
    #set text(size: 8pt, fill: luma(90))
    #counter(page).display("1")
  ],
)

#set columns(gutter: 13pt)
#set text(font: "New Computer Modern", size: 8.8pt, lang: "en")
#set par(justify: true, leading: 0.50em, first-line-indent: 1em, spacing: 0.50em)
#set math.equation(numbering: "(1)")
#set heading(numbering: "1.1")

#show heading.where(level: 1): it => {
  v(0.72em, weak: true)
  block(sticky: true)[
    #set text(size: 10.4pt, weight: "bold", fill: rgb("#0f172a"))
    #counter(heading).display() #h(0.35em) #it.body
  ]
  v(0.28em, weak: true)
}

#show heading.where(level: 2): it => {
  v(0.52em, weak: true)
  block(sticky: true)[
    #set text(size: 9.3pt, weight: "bold", fill: rgb("#1e3a5f"))
    #counter(heading).display() #h(0.3em) #it.body
  ]
  v(0.26em)
}

#show raw.where(block: false): it => text(font: "DejaVu Sans Mono", size: 7.3pt, fill: rgb("#1e293b"), it)
#show raw.where(block: true): it => block(
  fill: rgb("#f8fafc"),
  stroke: 0.5pt + rgb("#cbd5e1"),
  inset: (x: 6.5pt, y: 4.5pt),
  radius: 2.5pt,
  width: 100%,
  text(font: "DejaVu Sans Mono", size: 7.35pt, it),
)

#show figure.caption: it => {
  set text(size: 8.0pt, fill: rgb("#1e293b"))
  set par(leading: 0.46em, first-line-indent: 0pt, justify: true)
  it
}

#let thmcounter = counter("theorem")
#let theorem(title, body) = {
  thmcounter.step()
  v(0.32em)
  block(
    fill: rgb("#f8fafc"),
    stroke: (left: 2.2pt + rgb("#1e3a5f"), rest: 0.4pt + rgb("#cbd5e1")),
    inset: (x: 6.5pt, y: 5pt),
    radius: (right: 2.5pt),
    width: 100%,
    breakable: false,
  )[
    #set par(first-line-indent: 0pt)
    *Theorem #context thmcounter.display() (#title).* #emph(body)
  ]
  v(0.32em)
}

#let boldS = $bold(S)$
#let Qset = $bb(Q)$
#let Zset = $bb(Z)$
#let Rset = $bb(R)$
#let Cset = $bb(C)$

// =============================================================================
// Full-Width Title & Abstract Banner (Abstract strictly <= 1,920 chars for arXiv)
// =============================================================================
#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #set par(first-line-indent: 0pt)
  #align(center)[
    #block(width: 98%)[
      #text(size: 13.0pt, weight: "bold", fill: rgb("#0f172a"))[
        Thermodynamic Lower Bounds and Observable Enclosures for 2D Quantum Spin Liquids \ via Lean~4 Formalizations and Zero-Sqrt Dihedral `__int128` Cholesky
      ]
    ]
    #v(0.5em)
    #text(size: 10.0pt, weight: "semibold")[#paper_author] \
    #text(size: 8.5pt, style: "italic", fill: luma(75))[#paper_affil] \
    #v(0.15em)
    #text(size: 8.0pt, fill: luma(95))[#paper_date #h(0.45em) $dot.c$ #h(0.45em) Release #raw(paper_release) #h(0.45em) $dot.c$ #h(0.45em) #link(paper_repo)[#raw("github.com/kitdev-ai/spin-liquid-certified-bounds")] #h(0.45em) $dot.c$ #h(0.45em) #link(paper_showcase)[#raw("spinliquid.pages.dev")]]
  ]
  #v(0.5em)
  #block(
    width: 100%,
    fill: rgb("#f8fafc"),
    stroke: (top: 1.0pt + rgb("#1e3a5f"), bottom: 0.7pt + rgb("#94a3b8")),
    inset: (x: 9.5pt, y: 7pt),
  )[
    #set text(size: 8.35pt)
    #set par(justify: true, leading: 0.49em, first-line-indent: 0pt)
    *Abstract.* We present a Lean~4.36.0 and zero-float `__int128` framework for thermodynamic ($N -> oo$) energy bounds and observable enclosures on three frustrated 2D spin-$1/2$ magnets. Lean~4 verifies sector completeness, cleared-integer $C x = b$ cancellation, PSD of all 36 exported Rumer blocks for `tri_13_star` at $J_2/J_1 = 1/8$ (Tier~A), and abstract Bravais tiling and observable-enclosure reductions from abstract matrix hypotheses; Python bridges the Heisenberg Hamiltonian (audited via ED and exact-`Fraction` $L in {6,8,12}$ tori); an external zero-float `__int128` Cholesky--Gershgorin verifier checks Tier~A+ positivity. To our knowledge, we establish the first zero-float lower-bound curve for the 2D triangular $J_1$--$J_2$ Dirac spin liquid ($J_2/J_1 in {0,0.08,0.10,0.12,0.125,0.14}$), reaching $-2667/5000 J_1$ ($-0.533400 J_1$) at $J_2/J_1 = 1/8$ (`tri_19_hex`; `tri_13_star` $-1121/2000 J_1$). Parametric dual-tilted enclosures tightly bound triangular $C_1, C_2$ (cutting $>95\%, >72\%$ of $[-0.75, 0.25]$ at heuristic DMRG $e_"UB"$), while 19-site kagome tilts illustrate the method beside trivial spectral ranges. On square $J_1$--$J_2$ ($J_2/J_1 = 1/2$), `square_21_octagon` certifies $e_0 >= -5087/10000 J_1$ in $N -> oo$ ($+0.002100 J_1$ over v1 `square_18`). Zero-sqrt diagonal-Gram projection ($D_(2,3,4,6) times Zset_2^"flip"$, `non_orth_2d=0`), packed `int32` `mul.wide.s32->i128` ($185 times$ speedup, $8.5 times$ VRAM cut), TF32 Ozaki, and NVMe OOC scale to $d = 225,757$ ($2,704,156$-dim $S^z = 0$), certifying 24-site kagome KHAF at $e_0 >= -1799/4000 J = -0.449750 J$ ($+0.002130 J$ over Bright Burrow), contrasted with open FP entropy-dual PRs. All 64 top-level (100 total) v2 Lean~4 theorems have 0 `sorry`, 0 `native_decide`, and 0 custom axioms.
  ]
  #v(0.5em)
]

// =============================================================================
// Section 1: Introduction
// =============================================================================
= Introduction <sec:intro>

Rigorous thermodynamic-limit ($N -> oo$) bounds on ground-state energies and local order parameters of frustrated two-dimensional quantum spin-$1/2$ antiferromagnets anchor the quantitative study of quantum spin liquids where the quantum Monte Carlo sign problem precludes unbiased sampling. Throughout this paper we adopt the standard condensed-matter normalization $boldS_i = 1/2 bold(sigma)_i$, $boldS_i dot.op boldS_j = 1/2 P_(i j) - 1/4 I$ (with eigenvalues ${-3/4, +1/4}$), counting every undirected edge once:
$
  H_"tri" (Lambda; J_2) &= sum_(chevron.l i,j chevron.r) boldS_i dot.op boldS_j + J_2 sum_(chevron.l.double i,j chevron.r.double) boldS_i dot.op boldS_j, \
  H_"sq" (Lambda) &= sum_(chevron.l i,j chevron.r) boldS_i dot.op boldS_j + 1/2 sum_(chevron.l.double i,j chevron.r.double) boldS_i dot.op boldS_j, \
  H_"kag" (Lambda) &= sum_(chevron.l i,j chevron.r) boldS_i dot.op boldS_j,
$ <eq:hams>
with $J_1 = J = 1$, $m_"uc" = 1$ site per unit cell on triangular and square lattices, and $m_"uc" = 3$ on kagome.

Variational methods---DMRG @YanHuseWhite2011 @Depenbrock2012 @Gong2014 @ZhuWhite2015 @HuGong2015, variational Monte Carlo (VMC) @Iqbal2016, tensor networks @Liao2017, and neural quantum states @NomuraImada2021 @ChenHeyl2024 --- provide accurate heuristic energy estimates ($e_0 approx -0.5126 J_1$ on triangular $J_2/J_1 = 1/8$, $-0.4968 J_1$ on square $J_2/J_1 = 1/2$, and $-0.43865 J$ on kagome) but cannot bound their own truncation or finite-size extrapolation error. Complementary lower bounds originated with Anderson's 1951 single-cluster bound @Anderson1951, progressed through Misguich--Bernu's 2005 kagome benchmark ($-0.909952 / 2 = -0.454976 J$ on a 24-site open cluster, footnote~29 of Ref.~@MisguichBernu2005), and entered the modern convex-optimization era via translation-invariant reduced-density-matrix (RDM) SDPs @BarthelHubener2012 @Kull2024, structured noncommutative polynomial optimization (`QMBCertify`) @Wang2024QMBCertify @Wang2026SciPost, and multi-body zero-sum counterterm clusters @Marchesi2026 @AvonLabs2026 @BrightBurrow2026.

A methodological distinction has emerged in recent December~2026 kagome benchmark activity on `lefttosolve2/open-math-agents` @LeftToSolveOpenPRs2026. *Pure finite-cluster lower bounds* decompose $H(Lambda)$ into positive-semidefinite local cluster operators, admitting exact rational zero-sum proofs in Lean~4 and zero-float signed `__int128` Cholesky--Gershgorin verification with zero floating-point trust in the verifier. By contrast, open, unmerged *conditional-entropy dual pull requests* based on Lieb--Ruskai strong subadditivity @LiebRuskai1973 and Poulin--Hastings Markov entropy decomposition @PoulinHastings2011 achieve tighter numerical kagome lower bounds---e.g., open PR `#382474` at $-0.446080 J$, our open, unmerged PR `#414826` at $-0.446055 J$ (building on `#382474` and `#359114` under Apache-2.0), and open PR `#417466` at $-0.4460508 J$, alongside our open, unmerged variational upper-bound PR `#414827` at $-0.43433 J$ (building on `#399403` and `#401942`). These PRs carry floating-point error analyses, but rely on floating-point matrix logarithms and nonlinear convex duality without machine-checked Lean~4 formalizations.

Release `v2.0.0` of `MaxwellLean.SpinLiquid` advances zero-float certification and formal algebraic checking across five contributions:
- *2D Triangular $J_1$--$J_2$ Dirac Spin-Liquid Lower-Bound Curve:* To our knowledge, the first zero-float `__int128` thermodynamic lower-bound curve across $J_2/J_1 in {0, 0.08, 0.10, 0.12, 0.125, 0.14}$, anchored by `Triangular13Cert.lean` (`tri_13_star` at $J_2/J_1 = 1/8$, Tier~A Lean~4 PSD check on all 36 exported integer Rumer blocks, $-1121/2000 = -0.560500 J_1$) and Tier~A+ bit-exact `tri_19_hex` ($-2667/5000 = -0.533400 J_1$ at $J_2/J_1 = 1/8$), plus 21-site `tri_21_tri`.
- *Parametric $N -> oo$ Two-Sided Observable Enclosures (`ObservableEnclosure.lean`, `ObservableCert.lean`):* Abstract Lean~4 reductions parametric in $e_"UB"$ yielding genuinely tight nontrivial triangular $C_1, C_2$ enclosures (cutting $>95\%$ and $>72\%$ of $[-0.75, +0.25]$ at heuristic DMRG $e_"UB"$), together with a 19-site kagome proof-of-concept demonstration across four observables reported beside their exact trivial spectral ranges.
- *2D Square $J_1$--$J_2$ ($J_2/J_1 = 1/2$) in $N -> oo$:* `square_21_octagon` ($D_4$, 5 blocks up to $d = 88,116$, `int64`) promoted from v1 Lanczos to strict $delta = 0$ bit-exact `__int128` at $-5087/10000 = -0.508700 J_1$, improving on v1 `square_18` (`-0.510800 J_1`) by $+0.002100 J_1$ in the infinite-lattice limit (contrasted transparently with finite $10 times 10$ PBC `QMBCertify` @Wang2026SciPost).
- *Zero-Sqrt Strictly-Diagonal-Gram Dihedral + Packed `int32` `__int128` Engine:* Generalizes diagonal-Gram integer projection to all 1D and 2D irreps of $D_2, D_3, D_4, D_6$ and $D_m times Zset_2^"flip"$ (`non_orth_2d = 0`, $kappa(G) <= 6$ on 2D irreps), delivering $185 times$ faster `__int128` verification (`0.596s` on $d = 23,224$), $8.5 times$ lower VRAM, 4-slice TF32 Ozaki proposals, and NVMe out-of-core scaling to $225,757 times 225,757$ blocks ($51$ billion entries/block).
- *Flagship 24-Site Kagome KHAF Crossing $-0.450 J$ Bit-Exactly:* `kagome_24_d6` (`v2_rich`) certified across all 12 $D_6 times Zset_2^"flip"$ blocks (weighted dim $2,704,156$) at $-1799/4000 = -0.449750 J$ ($+0.000250 J$ past $-0.450 J$ and $+0.002130 J$ above Bright Burrow $-0.451880 J$, i.e. $14.5 times$ our v1 margin $+0.000147 J$, plus `kagome_21 + 12` at $-6769/15000 = -0.451267 J$).

// =============================================================================
// Section 2: Zero-Sum Gauges & Observable Enclosures
// =============================================================================
= Exact Rational Zero-Sum Gauges & Observable Enclosures <sec:theory>

Let $Lambda = Zset_(L_1) times Zset_(L_2)$ be a periodic Bravais torus of $N_"uc" = L_1 L_2$ unit cells and $N = m_"uc" N_"uc"$ spin-$1/2$ sites. Given clusters ${A_1, dots, A_K}$ with positive rational orientation weights $w_alpha in Qset_(>0)$ and point-group-invariant local operators $H_alpha(x) = sum_(p in cal(P)_alpha) x_p sum_(O in cal(O)_p) O$ built from exact rational combinations of spin permutations (2-body exchanges, 4-body dimer--dimer, 4- and 6-body ring exchanges, 6-body 3-dimer, and real $T$-even 6-body scalar chirality products $1/2 (chi_1 chi_2 + chi_2 chi_1)$), summing all Bravais translates $T_u(H_alpha(x))$ yields a linear system $C x = b$ over $Qset$ whose rows index Bravais translation orbits.

We compute an exact rational particular solution $x_0 in Qset^P$ and nullspace basis $N in Qset^(P times q)$ ($C x_0 = b, C N = 0$) once offline via exact $Qset$-RREF. Any floating-point optimum $x^* = x_0 + N z^*$ from a Helmberg--Rendl spectral bundle solver @HelmbergRendl2000 is snapped via dyadic rounding $hat(z) = 2^(-s) "round"(2^s z^*)$ to $hat(x) := x_0 + N hat(z) in Qset^P$, guaranteeing $C hat(x) = b$ with identically zero defect over $Qset$. Clearing denominators produces an exact integer identity $C_"int" x_"int" = b_"int"$ checked by kernel reduction (`by decide`) in Lean~4.36.0.

#theorem("Multi-Cluster Bravais Tiling Lower Bound")[
  If $hat(x) in Qset^P$ satisfies $C hat(x) = b$, $w_alpha > 0$, and $H_alpha(hat(x)) - hat(mu)_alpha I_(A_alpha) succ.eq 0$ on $(Cset^2)^(times.o |A_alpha|)$ for every $alpha in {1, dots, K}$, then on every periodic torus $Lambda$ admitting injective embeddings of all translates $T_u(A_alpha)$,
  $
    (chevron.l psi | H(Lambda) | psi chevron.r) / (N ||psi||^2) >= e_"LB" := 1 / m_"uc" sum_(alpha=1)^K w_alpha hat(mu)_alpha quad (forall psi != 0).
  $ <eq:tiling>
]

== Parametric $N -> oo$ Two-Sided Observable Enclosures

Any translation-invariant Hermitian observable density $S_O = sum_(u in Lambda) T_u(O_0)$ can be bounded from *both* sides by certifying energy lower bounds on two tilted Hamiltonians $H(Lambda) plus.minus lambda S_O$ (formalized abstractly in `ObservableEnclosure.lean`, Theorems C1--C3):

#theorem("Parametric Two-Sided Observable Enclosure")[
  Let $H_N, S_O in Rset^(D times D)$ be symmetric, $N > 0$, and $lambda_+, lambda_- > 0$. Suppose certified lower bounds $phi_+, phi_- in Qset$ satisfy
  $
    H_N + lambda_+ S_O - N phi_+ I succ.eq 0, quad H_N - lambda_- S_O - N phi_- I succ.eq 0.
  $ <eq:tilted>
  Then for every nonzero state $psi in Cset^D$ on that torus with per-site energy $chevron.l H_N chevron.r_psi \/ N <= e_"UB"$, the expectation value per site $o_psi := chevron.l S_O chevron.r_psi \/ N$ obeys the exact two-sided enclosure
  $
    (phi_+ - e_"UB") / lambda_+ <= o_psi <= (e_"UB" - phi_-) / lambda_-.
  $ <eq:obs_enclosure>
]

Two caveats on the energy input $e_"UB"$ must be stated explicitly. First, literature DMRG energies are *heuristic benchmarks* rather than rigorous upper bounds, so intervals evaluated at DMRG $e_"UB"$ are physically conditioned rather than unconditional. Second, @eq:obs_enclosure applies directly to any finite torus $Lambda$ possessing a state $psi$ with $chevron.l H_N chevron.r_psi \/ N <= e_"UB"$ (and in the thermodynamic limit to any sequence of states with $limsup chevron.l H_N chevron.r_(psi_N) \/ N <= e_"UB"$); a thermodynamic-limit upper bound on $e_0$ alone does not automatically guarantee the finite-torus hypothesis `hEnergyUB` on a single fixed $N$. On $J_1$--$J_2$ Hamiltonians $H(J_2) = H_1 + J_2 H_2$ with coordination $z$ ($z = 3$ undirected NN and NNN bonds per site on the triangular lattice), Theorem~2 specializes to a "free" enclosure on $C_2 = chevron.l H_2 chevron.r \/ (z N)$ directly from any certified $J_2$-sweep $J_- < J_2 < J_+$, which in turn bounds $C_1 = chevron.l H_1 chevron.r \/ (z N)$ via $e_"LB" <= z C_1 + z J_2 C_2 <= e_"UB"$ (`bond_correlation_enclosure_of_J2_sweep`).

*Standalone Frustration-Free Gap Module.* For completeness of the formal spin-algebra library, `FrustrationFreeGap.lean` proves the operator-algebraic Knabe @Knabe1988 and Gosset--Mozgunov @GossetMozgunov2016 spectral-gap reductions (`spectral_gap_of_sq_ge_gamma_mul`, `knabe_operator_gap_from_local_decomposition`). We explicitly emphasize that this module is scoped *solely* to frustration-free parent Hamiltonians and is never applied to frustrated spin-liquid models.

// =============================================================================
// Section 3: Zero-Sqrt Dihedral + Packed int32 __int128 Engine
// =============================================================================
= Zero-Sqrt Dihedral + Packed `int32` `__int128` Engine <sec:engine>

In v1, bit-exact `__int128` Cholesky certification was limited to abelian $D_2$ symmetry and dense `int64` storage (`16 d^2` bytes, `8.6 GiB` VRAM and `~110s` kernel time on $d = 23,224$). Scaling zero-float certification by $10 times$ in dimension to $d = 225,757$ required four mathematical and GPU-systems advances in `int128_cholesky_v2.cu` and `verify_bitexact_cholesky_v2.py`.

== Zero-Sqrt Strictly-Diagonal-Gram Dihedral Projection

Because every operator in @eq:hams and our counterterm orbits is $"SU"(2)$-invariant, certifying $H_alpha(hat(x)) - hat(mu)_alpha I succ.eq 0$ on $(Cset^2)^(times.o n)$ is equivalent to certifying its restriction to the single magnetization sector $cal(H)_(M_0)$ with $M_0 = (n mod 2)\/2$ and $dim cal(H)_(M_0) = binom(n, floor(n\/2))$. To handle *non-abelian* dihedral groups $D_m$ ($m in {2, 3, 4, 6}$) and $D_m times Zset_2^"flip"$ without introducing algebraic square roots ($sqrt(3)\/2$ in $D_3, D_6$) or non-diagonal Gram blocks:

#theorem("Zero-Sqrt Strictly-Diagonal-Gram Dihedral Basis")[
  For $G in {D_2, D_3, D_4, D_6}$ (and $G times Zset_2^"flip"$ for even $n$), every real 1D character $chi$ takes values in ${plus.minus 1}$, and every 2D irreducible representation $Gamma in {E, E_1, E_2}$ admits an integral projection basis over $Zset$ using reflections/rotations in the integer group ring $Zset[G]$ such that for every computational-basis orbit $O_a subset cal(H)_(M_0)$:
  1. distinct orbits are strictly orthogonal across and within all 1D and 2D irreps (`non_orth_2d == 0`);
  2. the integer Gram matrix $G^((Gamma))_(a b) = g_a delta_(a b)$ is *strictly diagonal* with tiny integer weights ($kappa(G) <= 6$ on all 2D irreps; $kappa(G) <= 12$ on 1D $A_1$);
  3. weighted block dimensions satisfy exact completeness:
  $
    sum_(chi in "1D") d_chi + 2 sum_(Gamma in "2D") d_Gamma = binom(n, floor(n\/2)).
  $ <eq:dim_complete>
]

Clearing the uniform common denominator $Q_0 = Q_"op" Q_x q_mu \/ g_"all" in Zset_(>0)$ assembles each symmetry block directly as a *lower-triangular sparse-CSR* exact `int64` matrix $A_"int"^((Gamma)) = Q_0 (G^(1\/2) (H_alpha(hat(x)) - hat(mu)_alpha I) G^(1\/2))|_Gamma$ using integer bit operations only (never allocating dense $A_"int"$---a $290 times$--$450 times$ memory reduction on $A$).

== Strict $delta = 0$ Packed `int32` `mul.wide.s32 -> i128` Verifier

Adapting Rump's verified Cholesky principle @Rump2006 to exact fixed-point signed 128-bit integer arithmetic eliminates floating-point rounding trust in the positivity check:

#theorem("Exact Integer Cholesky–Gershgorin Positivity")[
  Let $A in Zset^(d times d)$ be symmetric, $S = 2^(2 b) > 0$, and $L in Zset^(d times d)$ lower-triangular. Define the exact integer residual $E := S A - L L^T in Zset^(d times d)$. If every row satisfies strict diagonal dominance ($delta = 0$),
  $
    E_(i i) - sum_(j != i) |E_(i j)| >= 0 quad forall i in {0, dots, d-1},
  $ <eq:gershgorin>
  then $E succ.eq 0$, whence $S A = L L^T + E succ.eq 0$ and $A succ.eq 0$ over $Rset$ and $Cset$.
]

To keep the untrusted Cholesky proposal $L_"int" = "round"(2^b tilde(L))$ both compact and accurate up to $d = 225,757$:
1. *Row-Packed Lower-Triangular `int32` Storage:* Stores only $d(d+1)\/2$ entries (`2 d^2` bytes vs v1's `16 d^2` dense `int64` + dense `A_int`, an *$8.5 times$ VRAM reduction* on `kagome_19`: `1.01 GiB` vs `8.6 GiB`), with automatic `int64` fallback (used for `square_21_octagon` where $max |L_"int"| = 3.34 times 10^9 > 2^(31)-1$).
2. *Register-Tiled `64 × 64` `mul.wide.s32 -> i128` Kernel:* Uses inline PTX 32-to-64 widening multiplies accumulated directly into signed 128-bit registers with zero floating-point instructions and an explicit overflow guard. On RTX PRO 6000 Blackwell (`sm_120`), verification time drops from `~110s` (v1) to *`0.596s`* on `kagome_19` ($d = 23,224$, *$185 times$ speedup*), *`0.093s`* on `square_18` ($d = 12,300$), and *`0.22s`* on `tri_19_hex` ($d = 15,414$).
3. *4-Slice 10-Bit TF32 Tensor Core Ozaki Proposal @Ozaki2012:* Splits mantissas into four exact 10-bit slices (`0xFFFFE000u`) grouped by exponent tier and executes `cublasGemmEx` (`CUBLAS_COMPUTE_32F_FAST_TF32`), delivering ~40-bit untrusted Cholesky proposals (`~95s` for $d = 113"k"$, `~1050s` for $d = 225.7"k"$) while leaving the zero-float `__int128` verifier untouched.
4. *58 GiB VRAM Tile Cache + NVMe Out-of-Core Streaming:* For the four `kagome_24_d6` 2D blocks (`94.3`--`95.0 GiB` packed `int32`, $51 times 10^9$ entries/block), tiles stream to NVMe while caching the hottest early-column tiles in VRAM (peak VRAM `<= 68.4 GiB`, anonymous host RAM `<= 23 GiB` via `np.memmap`). Every certified block is locked by `sha256_A_csr` and `sha256_L_packed` and cross-checked bit-for-bit on `min_margin_row` plus random rows in 24-worker pure-Python arbitrary-precision `int`.

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    image("figures/fig4_dihedral_engine_scaling.pdf", width: 97%),
    caption: [(a) Zero-float `__int128` Cholesky–Gershgorin verification time vs block dimension $d$: v2's sparse-CSR + packed `int32` `mul.wide.s32 -> i128` kernel achieves a $185 times$ kernel speedup (`0.596s` vs `~110s`) and $8.5 times$ VRAM cut (`1.01` vs `8.6 GiB`) at $d = 23,224$, scaling via NVMe OOC to $d = 225,757$ ($51 times 10^9$ entries/block in `764s` vs `~1.2` days projected for v1). (b) Complete 12-block $D_6 times Zset_2^"flip"$ profile of flagship `kagome_24_d6` (weighted sum $2,704,156 = binom(24,12)$, `non_orth_2d = 0`, strict $delta = 0$, $30$--$33$ bits of `__int128` overflow headroom).],
  ) <fig:scaling>
]

Gate~0 validation (`validate_gate0_v2.py`) confirms: `0.000e+00` Pauli Kronecker error on `chiral2` across disjoint, vertex-sharing, and edge-sharing triangles; exact spectrum agreement vs brute-force $S^z$ ED to `1.776e-15` (`square_3x3` $D_4$), `2.043e-14` (`kagome_12_star` $D_6$), and `2.576e-14` (`kagome_12_star` $D_6 times Zset_2^"flip"$) with `non_orth_2d = 0` and 2D $kappa(G) <= 6$; exact completeness on `kagome_21` ($D_3$: `352,716`), `square_21` ($D_4$: `352,716`), and `tri_19_hex` ($D_6$: `92,378`); and strict $delta = 0$ pass across all four verifier modes (`int32`, `int64`, Ozaki, and NVMe OOC).

// =============================================================================
// Section 4: Triangular J1-J2 Dirac Spin Liquid & Square J1-J2
// =============================================================================
= Triangular $J_1$--$J_2$ Dirac Spin Liquid & Square $J_1$--$J_2$ <sec:tri_sq>

== Certified Thermodynamic Curve on 2D Triangular $J_1$--$J_2$

The 2D triangular-lattice spin-$1/2$ $J_1$--$J_2$ Heisenberg antiferromagnet hosts a $U(1)$ Dirac spin liquid (DSL) between $120 degree$ Néel order ($J_2/J_1 lt.tilde 0.07$) and stripe order ($J_2/J_1 gt.tilde 0.14$) @ZhuWhite2015 @HuGong2015 @Iqbal2016. To our knowledge, no zero-float bit-exact thermodynamic lower-bound curve paired with Lean~4 algebraic certificates existed previously across the DSL regime.

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    image("figures/fig1_triangular_and_square.pdf", width: 98%),
    caption: [(a) Certified thermodynamic lower-bound curve for the 2D triangular $J_1$--$J_2$ Dirac spin liquid (`tri_7_hex` baseline, Python exact-int `tri_13_star` at $J_2=0, 0.10$ plus Lean~4 Tier~A 36-block Rumer PSD `Triangular13Cert.lean` at $J_2/J_1=1/8$ giving $-1121/2000 = -0.560500 J_1$, Tier~A+ bit-exact `tri_19_hex` reaching $-2667/5000 = -0.533400 J_1$ at $J_2/J_1 = 1/8$, and Wave~2 21-site $D_3$ `tri_21_tri`, vs cited DMRG/VMC benchmarks @ZhuWhite2015 @HuGong2015 @Iqbal2016). (b) 2D square $J_1$--$J_2$ ($J_2/J_1 = 1/2$) ladder contrasting infinite-lattice ($N -> oo$) Tier~A+ `square_21_octagon` ($-5087/10000 = -0.508700 J_1$, $+0.002100 J_1$ above v1 `square_18`) against finite $10 times 10$ PBC `QMBCertify` @Wang2024QMBCertify @Wang2026SciPost (distinct finite-torus quantities).],
  ) <fig:tri_sq>
]

Using our v2 zero-sqrt engine, we certify three complementary cluster families (@fig:tri_sq\(a) and @tab:triangular):
- *`tri_13_star` ($D_6$, 36 Rumer blocks, max $96 times 96$):* At the flagship DSL point $J_2/J_1 = 1/8$, `Triangular13Cert.lean` checks positive-semidefiniteness of all 36 exported integer Rumer block matrices (`tri13_J2_125_all_blocks_posSemidef`, strict $delta = 0$), exact sector completeness (`1,716`), cleared-integer $C x = b$, and the abstract Bravais tiling reduction giving $e_0 >= -1121/2000 = -0.560500 J_1$ (Python establishes the Heisenberg-to-matrix correspondence). The companion `tri_13_star` points at $J_2 = 0$ ($-239/400 = -0.597500$) and $J_2 = 0.10$ ($-1127/2000 = -0.563500$) are Python exact-integer Cholesky checks recorded in `triangular_v2_certs.json` (not formalized in Lean).
- *Tier~A+ Bit-Exact `__int128` Curve (`tri_19_hex`, `TriangularJ1J2Cert.lean`):* All 6 $D_6$ blocks (`7915, 7509, 7761, 7621, 15372, 15414`; weighted sum $92,378 = binom(19,10)$; `0.44 GiB` packed `int32`; `i128 <= 0.22s`) pass strict $delta = 0$ with $41$--$49$ bits of `__int128` headroom across all six physical points plus the $J_2 = 7/40$ Pillar~C tilt point ($42$ blocks total). At $J_2/J_1 = 1/8$, $e_0 >= -2667/5000 = -0.533400 J_1$ (`+0.0496 J_1` above `tri_7_hex`, within `0.0208 J_1` of Iqbal et al.'s $-0.5126(5) J_1$ infinite-size VMC estimate).
- *Wave~2 21-Site $D_3$ Family (`tri_21_tri`, `Triangular21Cert.lean`):* Three $D_3$ blocks up to $d = 117,572$ (`352,716` states, `Fin 2` weights `![1/2, 1/2]`) certified bit-exact at $J_2 in {0, 1/10, 1/8}$ (`-1443/2500`, `-2707/5000`, `-2681/5000`). Because `tri_21_tri` has a triangular perimeter with lower interior-to-boundary bond ratio than compact $D_6$ `tri_19_hex`, it provides an independent large-block cross-check confirming the DSL curve shape.

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    kind: table,
    caption: [Certified thermodynamic-limit ($N -> oo$) lower-bound curve for the 2D triangular $J_1$--$J_2$ Heisenberg antiferromagnet ($J_1 = 1$, single-counted edges). Every point passes exact-`Fraction` $C hat(x) = b$ and periodic-torus tiling on $L in {6, 8, 12}$ (`0` defect, exact $e_"FM" = 3/4 (1 + J_2)$). Note: only `tri_13_star` at $J_2 = 1/8$ is a Lean~4 Tier~A 36-block PSD module (`Triangular13Cert.lean`); $J_2 = 0, 0.10$ are Python exact-integer checks.],
    [
      #set text(size: 7.5pt)
      #table(
        columns: (auto, auto, auto, auto, auto, auto, auto),
        align: (center, left, right, right, right, right, left),
        stroke: none,
        table.hline(stroke: 0.9pt),
        table.header(
          [$J_2/J_1$ ($Qset$)], [Phase], [`tri_7_hex`], [`tri_13_star`], [Tier~A+ `tri_19_hex` ($Qset$)], [Tier~A+ `tri_21_tri`], [Cited DMRG/VMC Ref.],
        ),
        table.hline(stroke: 0.5pt),
        [`0` ($0/1$)], [$120 degree$ Néel], [$-0.631966$], [$-0.597500$ (Py, `-239/400`)], [$-0.575400$ (`-2877/5000`)], [$-0.577200$ (`-1443/2500`)], [$-0.5517$ to $-0.5503$ @HuGong2015 @Iqbal2016],
        [`0.08` ($2/25$)], [$120 degree ->$ DSL], [$-0.586739$], [---], [$-0.545200$ (`-1363/2500`)], [---], [---],
        [`0.10` ($1/10$)], [Dirac SL], [$-0.584166$], [$-0.563500$ (Py, `-1127/2000`)], [$-0.540000$ (`-27/50`)], [$-0.541400$ (`-2707/5000`)], [$-0.52096(1)$ (YC6) @ZhuWhite2015],
        [`0.12` ($3/25$)], [Dirac SL], [---], [---], [$-0.536600$ (`-2683/5000`)], [---], [---],
        [*`0.125`* ($1/8$)], [*Flagship DSL*], [$-0.582992$], [*$-0.560500$* (*Tier~A Lean~4*)], [*$-0.533400$* (*`-2667/5000`*)], [$-0.536200$ (`-2681/5000`)], [$-0.5126(5)$ ($N->oo$); $-0.5133(5)$ ($8 times 8$) @Iqbal2016],
        [`0.14` ($7/50$)], [DSL $->$ Stripe], [---], [---], [$-0.532000$ (`-133/250`)], [---], [---],
        [`0.175` ($7/40$)], [Pillar~C tilt], [---], [---], [$-0.528800$ (`-661/1250`)], [---], [(upper $C_1, C_2$ tilt)],
        table.hline(stroke: 0.9pt),
      )
    ],
  ) <tab:triangular>
]

== Bit-Exact $N -> oo$ Bound on Square $J_1$--$J_2$ ($J_2/J_1 = 1/2$)

At maximal frustration $J_2/J_1 = 1/2$ on the 2D square lattice, finite-size floating-point RDM SDPs (`QMBCertify`) achieved $-0.51496 J_1$ ($6 times 6$) and $-0.51463 J_1$ ($10 times 10$) in Ref.~@Wang2024QMBCertify, and $-0.5108 J_1$ ($10 times 10$ PBC) in Ref.~@Wang2026SciPost. Because finite-torus lower bounds ($N = 100$) and infinite-lattice ($N -> oo$) lower bounds are distinct physical quantities (finite-size effects can shift $e_0(L)$ in either direction), we compare them transparently rather than equating them. In v1, our 18-site Diamond (`Square18BitExactCert.lean`) achieved $-1277/2500 = -0.510800 J_1$ bit-exactly in $N -> oo$, while our 21-site $D_4$ Octagon reached $-5087/10000 = -0.508700 J_1$ only via Tier~B Lanczos.

In v2 (`Square21Cert.lean`), we promote `square_21_octagon` ($C = 122 times 128$, 102 free vars, $352,716 = binom(21,11)$ states) to *zero-float Tier~A+ bit-exact `__int128` certification* across all 5 $D_4$ blocks (`A1=44506`, `A2=43736`, `B1=44254`, `B2=43988`, `E=88116`, packed `int64`, `sb = 12`, $S = 2^(24)$, min `__int128` margin `4.997e13`, $31$--$32$ bits headroom, `564.1s` total). As shown in @fig:tri_sq\(b), to our knowledge this is the tightest zero-float $N -> oo$ lower bound on square $J_1$--$J_2$ at $J_2/J_1 = 1/2$, improving on v1 `square_18` by $+21/10000 = +0.002100 J_1$ (and numerically exceeding the finite-$10 times 10$ `QMBCertify` value $-0.5108 J_1$ by the same amount, checked in `square21_v2_beats_square18_and_qmbcertify`).

// =============================================================================
// Section 5: Pillar C Observable Enclosures
// =============================================================================
= Dual-Tilted $N -> oo$ Observable Enclosures <sec:observables>

Applying Theorem~2 and its $J_2$-sweep specialization (`ObservableEnclosure.lean`, `ObservableCert.lean`), we demonstrate two-sided thermodynamic-limit enclosures on local spin correlations and multi-body order parameters, always calibrated against each operator's exact trivial spectral range (verified by exact diagonalization on small support in `audit_wave2_cpu.py`; @fig:observables and @tab:observables).

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    image("figures/fig2_observable_enclosures.pdf", width: 98%),
    caption: [(a) Tight, nontrivial $N -> oo$ enclosures on triangular NN $C_1$ and NNN $C_2$ across $J_2/J_1 in {0.08, 0.10, 0.12, 1/8}$ from the certified `tri_19_hex` tilt pair $J_- = 0, J_+ = 7/40$ at heuristic DMRG $e_"UB"$ (cutting $>95\%$ and $>72\%$ of the trivial `[-0.75, +0.25]` spectrum at $J_2=1/8$). (b) Proof-of-concept 19-site kagome method demonstration: top shows the parametric cone for 6-body chirality $chevron.l chi_(triangle.t_1) chi_(triangle.t_2) chevron.r$ against its trivial spectral range $plus.minus sqrt(3)/16 approx plus.minus 0.1083$ (shaded regions vacuous); bottom compares all four kagome observables against their gray trivial spectra at heuristic DMRG (`-0.4386`), open PR `#414827` (`-0.43433`), and Avon Labs' exact rational MPS bound (`-4266797/10000000`).],
  ) <fig:observables>
]

*Genuinely Tight Enclosures: Triangular $C_1, C_2$ Across the DSL Regime.* Pairing our certified `tri_19_hex` endpoints at $J_- = 0$ ($-2877/5000$) and $J_+ = 7/40$ ($-661/1250$) with each interior point yields strong nontrivial enclosures across $J_2 in {0.08, 0.10, 0.12, 1/8}$. Against the trivial single-bond spectral range `[-0.75, +0.25]` (width `1.0`), at $J_2/J_1 = 1/8$ and heuristic DMRG $e_"UB" = -2563/5000 = -0.5126 J_1$, `tri19_J2_125_C1_C2_dmrg_eval` evaluates:
$
  C_1 in [-2981/15000, -4721/30000] = [-0.19873, -0.15737], \
  C_2 in [-27/250, +314/1875] = [-0.10800, +0.16747],
$ <eq:tri_c1c2>
eliminating *$95.9\%$* of the trivial range for $C_1$ and *$72.5\%$* for $C_2$ (conditional on the abstract tilted-positivity and energy hypotheses in `tri19_J2_125_C1_C2_enclosure_parametric`).

*Proof-of-Concept Demonstration: Four 19-Site Kagome Observables (`Fin 4` Weights).* On kagome, we certify 8 tilted Hamiltonians $H plus.minus lambda S_O$ on coupled `kagome_19_doublestar` ($D_2$, 3 orientations, weight $1/3$) plus `kagome_12_star` ($D_6$, weight $1$) with strict $delta = 0$ `__int128` Cholesky across all $4 + 6$ blocks (audited on $L = 6, 8, 12$ periodic tori and checked against $2^(12)$ torus ED). Comparing against each operator's exact trivial spectral range (@tab:observables) makes the current tightness completely transparent:
- *2nd-NN $C_2$ (trivial `[-0.75, +0.25]`):* nontrivial at all three energy inputs, cutting `69.6%` at heuristic DMRG (`-0.4386`), `65.4%` at open, unmerged PR `#414827` (`-0.43433`, building on `#399403`/`#401942`), and `57.7%` at Avon Labs' exact rational MPS bound `-4266797/10000000 = -0.4266797 J` @AvonLabs2026 (where the upper endpoint `+0.2426` is near `+0.25`).
- *Opposite-hexagon VBS dimer--dimer (trivial `[-0.1875, +0.5625]`):* the lower endpoint is vacuous ($< -0.1875$) at all three $e_"UB"$ values, while the upper endpoint is genuinely nontrivial (`+0.1977` to `+0.2573` vs `+0.5625`).
- *Hexagon resonance $chevron.l R_6 chevron.r$ (trivial `[-2, +2]`) and 6-body chirality $chevron.l chi_(triangle.t_1) chi_(triangle.t_2) chevron.r$ (trivial $plus.minus sqrt(3)/16 approx plus.minus 0.1083$):* at heuristic DMRG (`-0.4386`), the 19-site tilts yield only modest cuts (`5`--`7%` per side for $R_6$, `~13%` width reduction for chirality, `[-0.08933, +0.09867]`); at both open PR `#414827` (`-0.43433`) and Avon Labs' `-4266797/10000000`, both endpoints exceed the trivial spectral range and are vacuous. Thus the 19-site kagome tilts serve strictly as a proof-of-concept demonstration of the dual-tilted Lean~4 + `__int128` methodology, whose quantitative tightness scales directly with tighter $e_"UB"$ and larger tilted clusters (e.g., 24-site tilts).

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    kind: table,
    caption: [Pillar~C dual-tilted $N -> oo$ observable enclosures (`ObservableCert.lean`) alongside exact operator trivial spectral ranges. Vacuous endpoints (wider than the trivial spectrum) are marked `vac.` DMRG values are heuristic benchmarks (not rigorous upper bounds); PR `#414827` (`-0.43433 J`) is an open, unmerged PR building on `#399403`/`#401942`; Avon Labs' certified MPS bound is exact rational `-4266797/10000000 = -0.4266797 J` @AvonLabs2026.],
    [
      #set text(size: 7.05pt)
      #table(
        columns: (1.28fr, 0.45fr, 0.92fr, 1.05fr, 1.05fr, 1.08fr),
        align: (left, center, center, center, center, center),
        stroke: none,
        inset: (x: 3.5pt, y: 3.5pt),
        table.hline(stroke: 0.9pt),
        table.header(
          [System & Observable $O$], [Tilt $lambda$], [Trivial Spectrum], [DMRG (heur.)], [Open PR `#414827` (`-0.43433`)], [Avon MPS (`-4266797/1e7`)],
        ),
        table.hline(stroke: 0.5pt),
        [Tri $J_2=1/8$: NN $C_1$], [$0, 7\/40$], [`[-0.75, +0.25]`], [*`[-0.1987, -0.1574]`*], [(param. in $e_"UB"$)], [(param. in $e_"UB"$)],
        [Tri $J_2=1/8$: NNN $C_2$], [$0, 7\/40$], [`[-0.75, +0.25]`], [*`[-0.1080, +0.1675]`*], [(param. in $e_"UB"$)], [(param. in $e_"UB"$)],
        table.hline(stroke: 0.35pt),
        [Kagome 2nd-NN $C_2$], [$plus.minus 1/10$], [`[-0.75, +0.25]`], [`[-0.1207, +0.1830]`], [`[-0.1420, +0.2044]`], [`[-0.1803, +0.2426]`],
        [Kagome VBS Dimer–Dimer], [$plus.minus 1/5$], [`[-0.1875, +0.5625]`], [`[-0.1957 (vac.), +0.1977]`], [`[-0.2170 (vac.), +0.2190]`], [`[-0.2553 (vac.), +0.2573]`],
        [Kagome Hex $chevron.l R_6 chevron.r$], [$plus.minus 1/20$], [`[-2.00, +2.00]`], [`[-1.8560, +1.9080]`], [`[-2.112, +2.164]` (vac.)], [`[-2.571, +2.623]` (vac.)],
        [Kagome 6-Body $chevron.l chi_1 chi_2 chevron.r$], [$plus.minus 1/5$], [`[-0.1083, +0.1083]`], [`[-0.0893, +0.0987]`], [`[-0.1107, +0.1200]` (vac.)], [`[-0.1489, +0.1583]` (vac.)],
        table.hline(stroke: 0.9pt),
      )
    ],
  ) <tab:observables>
]

// =============================================================================
// Section 6: Flagship Kagome KHAF & Method-Class Comparison
// =============================================================================
= Flagship Kagome KHAF: Crossing $-0.450 J$ Bit-Exactly <sec:kagome>

On the 2D Kagome Heisenberg antiferromagnet, Wave~2 certifies two new cluster families bit-exactly in zero-float `__int128` arithmetic:
1. *Coupled `kagome_21_trihex + kagome_12_star` (`Kagome21Cert.lean`):* Combines a 21-site $D_3$ cluster (`352,716` states, 3 blocks up to $d = 117,572$, `25.7 GiB` packed `int32` 100% in-VRAM) with the 12-site $D_6$ Star (`924` states, 6 blocks) under explicit `Fin 3` weights `![1/2, 1/2, 1]` ($C = 567 times 260$, 199 free vars). All 9 blocks pass strict $delta = 0$ in `1,210.0s`, certifying $e_0 >= -6769/15000 = -0.451267 J$ ($+0.000467 J$ above our v1 `kagome_19 + 12`).
2. *Flagship `kagome_24_d6` (`v2_rich`, `Kagome24Cert.lean`):* A single $D_6$-symmetric 24-site extended double-ring star (`Fin 1` weight `![1]`, $C = 447 times 119$, 72 free vars, $m_"uc" = 3$) spanning the full $2,704,156$-dimensional $S^z = 0$ sector across all *12* $D_6 times Zset_2^"flip"$ blocks (`8` in-VRAM 1D blocks up to $d = 113,121$ and `4` NVMe OOC 2D blocks up to $d = 225,757$).

*Denominator Selection & First-Try Packed `int32` Certification.* Our Wave~1 bundle optimum snapped at `-26971/60000` $= -0.449517 J$ (pre-target, $q_mu = 20,000$, $Q_0 = 1,310,720,000$). At that tight denominator, `A1_p` ($kappa(G) = 12$) missed 19 high-symmetry rows at `sb = 12` (`int32`) while `sb = 13` exceeded `INT32_MAX` (`2.28e9 > 2.15e9`). Choosing $q_mu = 4,000$ ($hat(mu)_24 = -5397/4000 = -1.349250$, leaving $hat(x)$ unchanged) simultaneously reduced $Q_0$ by $5 times$ (`262,144,000`) and expanded the spectral cushion by $5 times$ (`8.71e-4`), enabling *all 12 blocks* to pass first-try strict $delta = 0$ in packed `int32` at `sb = 13` ($S = 2^(26)$) with `>= 30` bits of signed `__int128` headroom (`10,751.2s` total, @tab:k24). This establishes:
$
  e_0^"kagome" >= -1799 / 4000 J = -0.449750 J,
$ <eq:k24_bound>
crossing $-0.450 J$ by $+1/4000 = +0.000250 J$ and improving on Bright Burrow Labs' Dec~2026 bit-exact cluster bound ($-11297/25000 = -0.451880 J$) by *$+213/100000 = +0.002130 J$* ($14.5 times$ our v1 margin $+0.000147 J$, checked arithmetically in `kagome24_v2_shatters_minus_0450`).

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    kind: table,
    caption: [Complete per-block bit-exact `__int128` certification ledger for flagship `kagome_24_d6` (`v2_rich`, $D_6 times Zset_2^"flip"$, `sb = 13`, packed `int32`, strict $delta = 0$, `non_orth_2d = 0`, weighted dim $2,704,156 = binom(24,12)$). Every block was independently cross-checked on `min_margin_row` + random rows in pure-Python `int`; full 64-char SHA-256 digests are embedded in `Kagome24Cert.lean` and `bitexact_v2_report.json`.],
    [
      #set text(size: 7.35pt)
      #table(
        columns: (auto, auto, auto, auto, auto, auto, auto, auto, auto, auto),
        align: (center, center, right, right, center, center, right, right, center, center),
        stroke: none,
        table.hline(stroke: 0.9pt),
        table.header(
          [Block], [Irrep], [Dim $d$], [Lower `nnz`], [$kappa(G)$], [Mode], [Packed `L`], [Min `i128` Margin], [`chol`/`i128`/`py` (s)], [`sha256_L` (12c)],
        ),
        table.hline(stroke: 0.5pt),
        [`A1_p`], [1D], [`113,121`], [`19,101,842`], [`12`], [VRAM], [`23.85 GiB`], [`21,227,673,850,109`], [`105`/`85`/`38`], [`a760a12da7bd`],
        [`A2_p`], [1D], [`112,659`], [`19,023,990`], [`6`], [VRAM], [`23.65 GiB`], [`40,323,325,829,666`], [`117`/`83`/`35`], [`d049c691d3ff`],
        [`B1_p`], [1D], [`112,468`], [`18,992,564`], [`6`], [VRAM], [`23.57 GiB`], [`43,049,601,535,260`], [`95`/`83`/`30`], [`cbba6467305c`],
        [`B2_p`], [1D], [`112,468`], [`18,995,653`], [`6`], [VRAM], [`23.57 GiB`], [`41,628,289,530,721`], [`94`/`84`/`42`], [`480fb6657613`],
        [`E1_p`], [2D], [`224,924`], [`50,244,823`], [`6`], [OOC], [`94.26 GiB`], [`64,163,456,507,365`], [`1287`/`813`/`174`], [`32e3e1c7aabc`],
        [`E2_p`], [2D], [`225,757`], [`50,417,281`], [`6`], [OOC], [`94.96 GiB`], [`64,643,916,846,445`], [`1052`/`764`/`153`], [`64257f20d084`],
        [`A1_m`], [1D], [`112,777`], [`19,043,390`], [`12`], [VRAM], [`23.70 GiB`], [`21,253,255,889,004`], [`95`/`84`/`38`], [`d95cbf63757a`],
        [`A2_m`], [1D], [`112,315`], [`18,972,394`], [`6`], [VRAM], [`23.51 GiB`], [`43,532,875,498,670`], [`94`/`83`/`45`], [`57c247474261`],
        [`B1_m`], [1D], [`112,812`], [`19,047,462`], [`6`], [VRAM], [`23.72 GiB`], [`40,005,971,498,531`], [`95`/`84`/`33`], [`b4e8eba576ea`],
        [`B2_m`], [1D], [`112,812`], [`19,050,559`], [`6`], [VRAM], [`23.72 GiB`], [`40,766,074,698,933`], [`95`/`84`/`31`], [`e67591b23a64`],
        [`E1_m`], [2D], [`225,604`], [`50,381,702`], [`6`], [OOC], [`94.83 GiB`], [`64,814,024,302,637`], [`1081`/`780`/`135`], [`4c3aa8473125`],
        [`E2_m`], [2D], [`225,077`], [`50,280,402`], [`6`], [OOC], [`94.39 GiB`], [`69,264,647,633,912`], [`1058`/`778`/`138`], [`6ba319d2846a`],
        table.hline(stroke: 0.9pt),
      )
    ],
  ) <tab:k24>
]

== Transparent Method-Class Contrast: Cluster Zero-Float vs Entropy Duals

@fig:kagome and @tab:master place our Kagome KHAF results in scientific context. Within *Method Class~I (Pure Finite-Cluster Bounds)*, to our knowledge `kagome_24_d6` at `-1799/4000 = -0.449750 J` is the tightest pure finite-cluster, zero-float `__int128` + Lean~4 bound, surpassing Anderson ($-0.500 J$), Misguich--Bernu ($-0.909952/2 = -0.454976 J$, 24-site open cluster, footnote~29 of Ref.~@MisguichBernu2005), Marchesi ($-0.452432 J$), Avon Labs ($-0.452310 J$), Bright Burrow open PR `#290556` ($-0.451880 J$), our v1 `k19+12` ($-0.451733 J$), our v2 `k21+12` ($-0.451267 J$), and open, unmerged cluster PRs `#236033` ($-0.450250 J$) and `#241386` ($-0.450225 J$).

Within *Method Class~II (Commutator & Conditional-Entropy Duals)* on `lefttosolve2/open-math-agents` @LeftToSolveOpenPRs2026, adding $[H, O_k] = 0$ commutator constraints (open PR `#300432`, $-0.449033 J$) or Poulin--Hastings--Lieb @PoulinHastings2011 @LiebRuskai1973 conditional-entropy dual inequalities in Python verifiers (with floating-point error analyses, without Lean~4 formalizations) achieves tighter numerical kagome lower bounds: open, unmerged PR `#382474` ($-0.446080 J$), our open, unmerged PR `#414826` ($-0.446055 J$, building on `#382474` and `#359114` under Apache-2.0), and open PR `#417466` ($-0.4460508 J$), complementing our open, unmerged variational upper-bound PR `#414827` ($-0.43433 J$, building on `#399403` and `#401942`). Because entropy duals involve non-polynomial matrix logarithms and floating-point duality gaps whereas pure finite-cluster proofs reduce strictly to integer linear algebra checked in Lean~4 + `__int128`, the two classes represent distinct trade-offs between numerical tightness and formal-verification assurance.

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    image("figures/fig3_kagome_ladder.pdf", width: 97%),
    caption: [2D Kagome KHAF thermodynamic-limit ($N -> oo$) lower-bound ladder, explicitly separating *Method Class~I* (pure finite-cluster bounds, where flagship `kagome_24_d6` crosses $-0.450 J$ bit-exactly at $-1799/4000 = -0.449750 J$ with Lean~4 + `__int128`) from *Method Class~II* (open, unmerged commutator PR `#300432` and floating-point conditional-entropy dual PRs `#382474`, `#414826` at $-0.446055 J$ building on `#382474`/`#359114`, and `#417466` at $-0.4460508 J$), alongside open, unmerged upper-bound PR `#414827` ($-0.43433 J$, building on `#399403`/`#401942`) and heuristic DMRG ($-0.43865 J$).],
  ) <fig:kagome>
]

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    kind: table,
    caption: [Master cross-model summary of Spin-Liquid `v2.0.0` thermodynamic bounds ($N -> oo$, single-counted edges) and transparent method-class comparison on 2D Kagome KHAF.],
    [
      #set text(size: 7.35pt)
      #table(
        columns: (auto, auto, auto, auto, auto, auto),
        align: (left, left, left, center, right, left),
        stroke: none,
        table.hline(stroke: 0.9pt),
        table.header(
          [Class / Tier], [Model ($N -> oo$)], [Cluster / Method], [Exact $Qset$ Bound], [Decimal], [Lean~4 Module / Verification Notes],
        ),
        table.hline(stroke: 0.5pt),
        [Tier~A (Lean PSD)], [Triangular $J_2=1/8$], [`tri_13_star` ($D_6$, 36 Rumer)], [`-1121/2000`], [$-0.560500 J_1$], [`Triangular13Cert.lean` (36 Rumer blks PSD in Lean; Py bridge)],
        [Tier~A+ (`i128`)], [*Triangular $J_2=1/8$*], [*`tri_19_hex` ($D_6$, 6 blks)*], [*`-2667/5000`*], [*$-0.533400 J_1$*], [`TriangularJ1J2Cert.lean` (6-pt DSL curve, $delta=0$)],
        [Tier~A+ (`i128`)], [Triangular $J_2=1/8$], [`tri_21_tri` ($D_3$, 3 blks)], [`-2681/5000`], [$-0.536200 J_1$], [`Triangular21Cert.lean` ($d_"max"=117,572$, `Fin 2`)],
        table.hline(stroke: 0.35pt),
        [Tier~A (Lean PSD)], [Square $J_2=1/2$], [`3x4` ($D_2$, 25 Rumer)], [`-1069/2000`], [$-0.534500 J_1$], [`SquareJ1J2Cert.lean` (v1 25 Rumer blks PSD in Lean)],
        [Tier~A+ (`i128`)], [Square $J_2=1/2$], [`square_18_diamond` ($D_2$)], [`-1277/2500`], [$-0.510800 J_1$], [`Square18BitExactCert.lean` (v1 $N->oo$)],
        [Tier~A+ (`i128`)], [*Square $J_2=1/2$*], [*`square_21_octagon` ($D_4$)*], [*`-5087/10000`*], [*$-0.508700 J_1$*], [`Square21Cert.lean` (`+0.0021 J_1` above v1 `sq_18` in $N->oo$)],
        table.hline(stroke: 0.35pt),
        [Tier~A (Lean PSD)], [Kagome KHAF], [`kagome_12_star` ($D_6$, 36 Rumer)], [`-929/2000`], [$-0.464500 J$], [`KagomeCert.lean` (v1 36 Rumer blks PSD in Lean)],
        [Tier~A+ (`i128`)], [Kagome KHAF], [`kagome_19 + 12` ($D_2 + D_6$)], [`-847/1875`], [$-0.451733 J$], [`Kagome19BitExactCert.lean` (v1 `Fin 4`)],
        [Tier~A+ (`i128`)], [Kagome KHAF], [`kagome_21 + 12` ($D_3 + D_6$)], [`-6769/15000`], [$-0.451267 J$], [`Kagome21Cert.lean` (`Fin 3`, $d_"max"=117,572$)],
        [*Tier~A+ (`i128`)*], [*Kagome KHAF*], [*`kagome_24_d6` ($D_6 times Zset_2^"flip"$)*], [*`-1799/4000`*], [*$-0.449750 J$*], [*`Kagome24Cert.lean` (`+0.002130 J` vs BB, $d_"max"=225,757$)*],
        table.hline(stroke: 0.35pt),
        [Class~I (Open PR)], [Kagome KHAF], [Cluster PRs `#236033`/`#241386`], [`-18009/40000`], [$-0.450225 J$], [Open, unmerged 18-site multi-swap (no Lean~4) @LeftToSolveOpenPRs2026],
        [Class~II (Open PR)], [Kagome KHAF], [PR `#300432` ($[H,O_k]=0$)], [`-1796130471/4e9`], [$-0.449033 J$], [Open, unmerged clusters + 522 commutators @LeftToSolveOpenPRs2026],
        [Class~II (FP Dual)], [Kagome KHAF], [Open PRs `#382474`/`#414826`/`#417466`], [FP dual], [$-0.44608$ to $-0.446051 J$], [Open, unmerged FP entropy duals (FP err. analysis, no Lean) @LeftToSolveOpenPRs2026],
        [Upper (Open PR)], [Kagome KHAF], [Open PR `#414827` (`#399403`/`#401942`)], [Variational], [$-0.43433 J$], [Open, unmerged variational upper PR (`lefttosolve`)],
        table.hline(stroke: 0.9pt),
      )
    ],
  ) <tab:master>
]

// =============================================================================
// Section 7: Lean 4.36.0 Architecture, TCB & Reproducibility
// =============================================================================
= Lean~4.36.0 Formalization, TCB & Reproducibility <sec:lean_tcb>

The complete `MaxwellLean.SpinLiquid` library spans *18 modules* in Lean~4.36.0 @deMouraUllrich2021 (standalone Mathlib `v4.36.0` build with 0 errors, 0 `sorry`, 0 `native_decide`, 0 custom axioms): 9 v1 foundation & certificate modules plus *9 new v2 modules* (`Triangular13Cert`, `TriangularJ1J2Cert`, `ObservableEnclosure`, `ObservableCert`, `FrustrationFreeGap`, `Kagome21Cert`, `Square21Cert`, `Triangular21Cert`, `Kagome24Cert`) totaling *64 top-level theorems* (*100 theorems total* including the 36 individual Tier~A `tri_13_star` Rumer block PSD theorems).

Running `lake env lean scripts/audit_spinliquid_axioms.lean` mechanically audits `#print axioms` on all 64 top-level v2 theorems:
- *8 zero-axiom (`∅`) theorems:* all 7 exact dihedral/Rumer dimension-completeness proofs plus `tri13_J2_125_zeroSum_exact`;
- *20 `[propext]`-only theorems:* all sparse cleared-integer `List.foldl`/`List.getD` `*_zeroSum_exact` proofs;
- *36 standard-axiom theorems (`[propext, Classical.choice, Quot.sound]`):* all abstract Bravais tiling reductions, observable-enclosure reductions, frustration-free gap lemmas, rational comparison identities, and `tri13_J2_125_all_blocks_posSemidef`.

*Surgical Trusted Computing Base (@tab:tcb).* We state the exact boundary between Lean~4 and external code with zero ambiguity. Inside the Lean~4.36.0 kernel, Lean checks: (a)~exact sector-dimension completeness (`∅` axioms), (b)~exact cleared-integer zero-sum cancellation `CInt * xInt = bInt` (`∅` or `[propext]`), (c)~for Tier~A (`Triangular13Cert.lean` at $J_2 = 1/8$, plus v1 `KagomeCert`/`SquareJ1J2Cert`), positive-semidefiniteness of all 36 / 36 / 25 exported integer Rumer block matrices (`by decide`, strict $delta = 0$), and (d)~the abstract Bravais tiling and observable-enclosure reductions taking *abstract* matrix hypotheses `hLoc`, `hDecomp`, and `hZeroSum`. No concrete spin-$1/2$ Heisenberg Hamiltonian is constructed inside those certificate theorems: Python establishes the correspondence between the concrete spin-$1/2$ Heisenberg Hamiltonian and the exported integer `CInt`/`bInt` and block matrices, cross-checked via brute-force $2^(12)$ exact diagonalization (`validate_gate0_v2.py`) and exact-`Fraction` $L in {6, 8, 12}$ periodic torus tilings (`audit_wave2_cpu.py`). For Tier~A+, local positivity `hLoc` is certified externally by our zero-float `__int128` Cholesky–Gershgorin verifier (strict $delta = 0$, `>= 30` bits headroom, zero Krylov/FP trust) cross-checked on `min_margin_row` + random rows in pure-Python `int`, with every 64-char `sha256_A_csr` and `sha256_L_packed` digest recorded in both `bitexact_v2_report.json` and the Lean modules.

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    kind: table,
    caption: [Exact Trusted Computing Base (TCB) boundary in Spin-Liquid `v2.0.0`, separating Lean~4 kernel checks from Python correspondence audits and external GPU `__int128` positivity checks.],
    [
      #set text(size: 7.1pt)
      #table(
        columns: (1.35fr, 1.85fr, 1.60fr, 1.90fr, 1.05fr),
        align: (left, left, left, left, left),
        stroke: none,
        inset: (x: 4pt, y: 3.5pt),
        table.hline(stroke: 0.9pt),
        table.header(
          [Tier / Scope], [Checked in Lean~4.36.0 Kernel], [Local Positivity Mechanism], [External Audited Components], [`#print axioms`],
        ),
        table.hline(stroke: 0.5pt),
        [*Tier~A* \ `Triangular13Cert` ($J_2=1/8$ only), \ `KagomeCert`, `SquareJ1J2Cert`], [Sector dims, `CInt*xInt=bInt`, *PSD of all 36 / 36 / 25 exported integer Rumer blocks* (`by decide`, $delta=0$), and abstract tiling Thm~1 (taking abstract `hLoc`/`hDecomp`)], [Lean~4 kernel integer Cholesky–Gershgorin on exported integer Rumer block matrices], [Python correspondence between concrete Heisenberg $H$ and exported integer matrices (audited via ED & exact-$Qset$ $L=6,8,12$ torus tilings)], [`∅` (dims, $C x = b$); std 3 (PSD, abstract tiling)],
        [*Tier~A+* \ `TriangularJ1J2Cert`, `ObservableCert`, `Kagome21/24Cert`, `Square21Cert`, `Triangular21Cert`], [Sector dims, sparse `CInt*xInt=bInt`, `Fin 1..4` weights, rational inequalities, and abstract Thm~1/Thm~2 reductions (taking abstract `hLoc`/`hDecomp`)], [External zero-float `__int128` PTX Cholesky–Gershgorin (strict $delta=0$, `>= 30`-bit headroom, GPU-generated)], [Python Heisenberg-to-matrix bridge (exact-$Qset$ $L=6,8,12$ tori) + CPU CSR assembly + `int128_cholesky_v2.cu` + pure-Python `int` row audits + SHA-256 parity], [`∅` (dims); `[propext]` ($C x = b$); std 3 (abstract tiling, obs.)],
        [*Standalone* \ `FrustrationFreeGap`], [Abstract Knabe / Gosset–Mozgunov operator gap lemmas (`Fin D`)], [Pure algebraic operator inequalities], [None (scoped strictly to frustration-free parent Hamiltonians; never applied to spin liquids)], [std 3 axioms (`0 sorry`)],
        table.hline(stroke: 0.9pt),
      )
    ],
  ) <tab:tcb>
]

*Honest CPU Verification Scope vs GPU Re-Certification.* On an ordinary Linux/macOS CPU machine (standalone `lakefile.toml` pinned directly to upstream Mathlib `v4.36.0` by git), install Python dependencies and run the CPU verification suite:
```sh
pip install -r requirements.txt
lake exe cache get
bash release/verify_all.sh
```
This CPU suite checks: (1)~`lake build MaxwellLean` and forbidden-token scan (`0 sorry`, `0 native_decide`, `0 custom axioms`), (2)~the 64-theorem `#print axioms` audit (`scripts/audit_spinliquid_axioms.lean`), (3)~`spin_liquid_gpu/audit_wave2_cpu.py`, which independently verifies exact-`Fraction` $C hat(x) = b$ and $L = 6, 8, 12$ periodic torus tilings for *all* Wave~1 (`tri_13_star`, all 7 `tri_19_hex` points), Pillar~C (all 8 tilted kagome Hamiltonians + small-support ED trivial spectra + Avon/PR/DMRG enclosures), and Wave~2 targets, plus bit-for-bit JSON--Lean--report SHA-256 parity, and (4)~CPU-only Gate~0 exact-ED and dihedral completeness checks (`validate_gate0_v2.py --cpu-only`). *Explicit limitation:* `verify_all.sh` does *not* re-run Tier~A+ `__int128` Cholesky positivity on large clusters (dimensions up to $d = 225,757$), because raw multi-hundred-GB packed $L$ factors are not stored in Git; regenerating and re-checking those `L` factors requires a GPU.

// =============================================================================
// Section 8: Conclusions & Acknowledgements
// =============================================================================
= Conclusions & Outlook <sec:conclusions>

Spin-Liquid `v2.0.0` demonstrates that Lean~4.36.0 formal algebraic checking and zero-floating-point 128-bit integer Cholesky verification can scale to frontier 2D quantum many-body Hilbert spaces ($dim = 2,704,156$, block sizes up to $225,757 times 225,757$). Beyond crossing $-0.450 J$ on 2D Kagome KHAF at $-1799/4000 J$ ($+0.002130 J$ above Bright Burrow) and pushing 2D Square $J_1$--$J_2$ to $-5087/10000 J_1$ in $N -> oo$, the framework provides a zero-float certified lower-bound curve across the 2D Triangular $J_1$--$J_2$ Dirac spin liquid and parametric two-sided observable enclosures (yielding tight $C_1, C_2$ bounds on triangular $J_1$--$J_2$ and a proof-of-concept demonstration on 19-site kagome tilts). Two concrete next milestones stand out: (i)~formalizing the concrete Heisenberg-to-matrix correspondence directly inside Lean~4 to close the Python bridge in the TCB, and (ii)~formalizing interval-arithmetic matrix-logarithm and Lieb--Ruskai strong-subadditivity bounds in Lean~4 so that floating-point conditional-entropy dual certificates (reaching $-0.44605 J$ on kagome) can achieve the same zero-float, kernel-checked assurance.

*Disclosure & Authorship Note.* Large language models assisted with Lean~4 proof engineering, CUDA/Python solver engineering, and manuscript drafting; every mathematical inequality, zero-sum identity, torus tiling, exact-ED check, and `__int128` certificate was independently verified by the Lean~4.36.0 kernel, exact-`Fraction` CPU scripts, and zero-float integer kernels. The author handle `Mohit (kitdev-ai)` will be replaced with the author's full legal name upon arXiv submission.

#v(0.25em)
#show bibliography: set text(size: 7.75pt)
#show bibliography: set par(leading: 0.43em, spacing: 0.35em)
#bibliography("references.bib", style: "ieee", title: [References])
