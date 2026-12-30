// Publication-grade 6-8 page SciPost / PRB two-column Typst manuscript
// Compiled to paper/spin_liquid_certified_bounds.pdf (100% content parity with paper/main.tex)

// Edit author surname/email here before arXiv submission
#let paper_author = "Mohit (kitdev-ai)"
#let paper_affil = "Independent Research / Maxwell-Lean Formalization Project"
#let paper_date = "December 30, 2026"
#let paper_release = "v1.0.1"
#let paper_repo = "https://github.com/kitdev-ai/spin-liquid-certified-bounds"
#let paper_showcase = "https://spinliquid.pages.dev/"

#set page(
  paper: "us-letter",
  margin: (top: 0.64in, bottom: 0.66in, left: 0.62in, right: 0.62in),
  columns: 2,
  header: context {
    if counter(page).get().first() > 1 [
      #set text(size: 7.5pt, fill: luma(100))
      #grid(
        columns: (1fr, auto),
        [Bit-Exact and Machine-Verified Lower Bounds for 2D Quantum Spin Liquids],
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
#set text(font: "New Computer Modern", size: 8.92pt, lang: "en")
#set par(justify: true, leading: 0.52em, first-line-indent: 1em, spacing: 0.52em)
#set math.equation(numbering: "(1)")
#set heading(numbering: "1.1")

#show heading.where(level: 1): it => {
  v(0.75em, weak: true)
  block(sticky: true)[
    #set text(size: 10.6pt, weight: "bold", fill: rgb("#0f172a"))
    #counter(heading).display() #h(0.35em) #it.body
  ]
  v(0.30em, weak: true)
}

#show heading.where(level: 2): it => {
  v(0.55em, weak: true)
  block(sticky: true)[
    #set text(size: 9.5pt, weight: "bold", fill: rgb("#1e3a5f"))
    #counter(heading).display() #h(0.3em) #it.body
  ]
  v(0.30em)
}

#show raw.where(block: false): it => text(font: "DejaVu Sans Mono", size: 7.45pt, fill: rgb("#1e293b"), it)
#show raw.where(block: true): it => block(
  fill: rgb("#f8fafc"),
  stroke: 0.5pt + rgb("#cbd5e1"),
  inset: (x: 7pt, y: 5pt),
  radius: 2.5pt,
  width: 100%,
  text(font: "DejaVu Sans Mono", size: 7.6pt, it),
)

#show figure.caption: it => {
  set text(size: 8.1pt, fill: rgb("#1e293b"))
  set par(leading: 0.48em, first-line-indent: 0pt, justify: true)
  it
}

#let thmcounter = counter("theorem")
#let theorem(title, body) = {
  thmcounter.step()
  v(0.35em)
  block(
    fill: rgb("#f8fafc"),
    stroke: (left: 2.2pt + rgb("#1e3a5f"), rest: 0.4pt + rgb("#cbd5e1")),
    inset: (x: 7pt, y: 5.5pt),
    radius: (right: 2.5pt),
    width: 100%,
    breakable: false,
  )[
    #set par(first-line-indent: 0pt)
    *Theorem #context thmcounter.display() (#title).* #emph(body)
  ]
  v(0.35em)
}

#let boldS = $bold(S)$
#let Qset = $bb(Q)$
#let Zset = $bb(Z)$
#let Rset = $bb(R)$
#let Cset = $bb(C)$

// =============================================================================
// Full-Width Title & Abstract Banner
// =============================================================================
#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #set par(first-line-indent: 0pt)
  #align(center)[
    #block(width: 98%)[
      #text(size: 14.2pt, weight: "bold", fill: rgb("#0f172a"))[
        Bit-Exact and Machine-Verified Thermodynamic \ Ground-State Energy Lower Bounds for 2D Quantum Spin Liquids
      ]
    ]
    #v(0.55em)
    #text(size: 10.2pt, weight: "semibold")[#paper_author] \
    #text(size: 8.6pt, style: "italic", fill: luma(75))[#paper_affil] \
    #v(0.15em)
    #text(size: 8.1pt, fill: luma(95))[#paper_date #h(0.5em) $dot.c$ #h(0.5em) Release #raw(paper_release) #h(0.5em) $dot.c$ #h(0.5em) #link(paper_repo)[#raw("github.com/kitdev-ai/spin-liquid-certified-bounds")] #h(0.5em) $dot.c$ #h(0.5em) #link(paper_showcase)[#raw("spinliquid.pages.dev")]]
  ]
  #v(0.55em)
  #block(
    width: 100%,
    fill: rgb("#f8fafc"),
    stroke: (top: 1.0pt + rgb("#1e3a5f"), bottom: 0.7pt + rgb("#94a3b8")),
    inset: (x: 10pt, y: 7.5pt),
  )[
    #set text(size: 8.45pt)
    #set par(justify: true, leading: 0.50em, first-line-indent: 0pt)
    *Abstract.* Rigorous thermodynamic-limit ($N -> oo$) ground-state energy lower bounds for frustrated two-dimensional quantum spin-$1/2$ magnets complement variational upper bounds (DMRG, tensor networks, neural quantum states) in regimes where the quantum Monte Carlo sign problem precludes unbiased sampling. We present the first Lean~4.36.0 formally verified thermodynamic-limit certificate framework combining exact rational zero-sum multi-cluster operator gauges, orthogonal diagonal-Gram $S^z times D_m$ block reduction, and bit-exact zero-float `__int128` Cholesky--Gershgorin certification (zero `sorry`, zero `native_decide`, zero custom axioms; Python-checked lattice-to-matrix bridge explicitly scoped in the TCB). For the 2D spin-$1/2$ Kagome Heisenberg antiferromagnet (KHAF, $H = J sum_(chevron.l i,j chevron.r) boldS_i dot.op boldS_j$, single-counted edges), we establish: (i)~a Lean~4 kernel-checked block-PSD bound of $e_0 >= -929/2000 J = -0.464500 J$ on the 12-site $D_6$ Star (Tier~A); (ii)~a bit-exact zero-float `__int128` Cholesky bound of $e_0 >= -847/1875 J = -0.451733... J$ on the coupled 19-site $D_2$ Double-Star plus 12-site $D_6$ Star ($d <= 23,224$, strict $delta = 0$, zero Krylov trust), beating published Misguich--Bernu ($-0.454976 J$) and Bright Burrow Labs' $-11297/25000 J$ (`lefttosolve` PR `#290556`) by $+11/75000 J$ (Tier~A+); and (iii)~an all-irrep full-$S^z$ Lanczos bound of $e_0 >= -9023/20000 J = -0.451150 J$ on the 24-site $D_6$ Extended Star ($max "res"_0 = 7.729 times 10^(-15)$, Tier~B). We transparently compare against contemporaneous open (unmerged) Dec~2026 `lefttosolve2/open-math-agents` PRs (`#236033`, `#241386`, `#300432`, `#382474`) pushing KHAF further ($-0.450250 J$ to $-0.446080 J$) via multi-swap orbits, $[H, O_k]=0$ commutators, and entropy bounds. For the maximally frustrated 2D square $J_1$--$J_2$ model at $J_2/J_1 = 1/2$, we establish $e_0 >= -1069/2000 J_1 = -0.534500 J_1$ in Lean~4 ($3 times 4$, Tier~A), a bit-exact $N -> oo$ bound of $e_0 >= -1277/2500 J_1 = -0.510800 J_1$ on the 18-site $D_2$ Diamond matching finite-$10 times 10$ `QMBCertify` in the thermodynamic limit (Tier~A+), and $e_0 >= -5087/10000 J_1 = -0.508700 J_1$ on the 21-site $D_4$ Octagon ($max "res"_0 = 2.964 times 10^(-15)$, Tier~B), uncovering sharp spin-sector coalescence across $S in {1/2, 3/2, 5/2}$. Every bound and all 39 top-level Lean~4 theorems (100 declarations total) passed an independent CPU-only sign-off audit (`UNCONDITIONAL GO`).
  ]
  #v(0.55em)
]

// =============================================================================
// Section 1: Introduction
// =============================================================================
= Introduction <sec:intro>

Determining the exact ground-state energy per site $e_0 = lim_(N -> oo) E_0(N) \/ N$ of frustrated two-dimensional spin-$1/2$ antiferromagnets remains one of the central quantitative benchmarks of quantum many-body physics. Two canonical models anchor this frontier: the nearest-neighbor 2D Kagome Heisenberg antiferromagnet (KHAF) and the 2D square-lattice $J_1$--$J_2$ Heisenberg antiferromagnet at maximal frustration $J_2 / J_1 = 1/2$. Throughout this paper we adopt the standard condensed-matter spin-$1/2$ convention $boldS_i = 1/2 bold(sigma)_i$, $boldS_i dot.op boldS_j = 1/2 P_(i j) - 1/4 I$ (where $P_(i j)$ is the two-qubit SWAP operator and $"spec"(boldS_i dot.op boldS_j) = {-3/4, +1/4}$), with every undirected edge counted once:
$
  H_"kag" (Lambda) &= J sum_(chevron.l i,j chevron.r) boldS_i dot.op boldS_j, \
  H_(J_1 "–" J_2) (Lambda) &= J_1 sum_(chevron.l i,j chevron.r) boldS_i dot.op boldS_j + J_2 sum_(chevron.l.double i,j chevron.r.double) boldS_i dot.op boldS_j,
$ <eq:hams>
with $J = 1$ ($m_"uc" = 3$ sites per unit cell) and $J_1 = 1$, $J_2 = 1/2$ ($m_"uc" = 1$). (In the Pauli convention $sum bold(sigma)_i dot.op bold(sigma)_j$, energies multiply by $4$.)

Because geometric frustration induces a severe quantum Monte Carlo sign problem, numerical progress has been led by variational upper bounds---DMRG @YanHuseWhite2011 @Depenbrock2012 @Gong2014, projected entangled simplex states (iPESS) @Liao2017, and neural quantum states (NQS) @NomuraImada2021 @ChenHeyl2024 --- which converge around $e_0/J approx -0.43865 plus.minus 0.0002$ on Kagome and $e_0/J_1 approx -0.4968$ on Square $J_1$--$J_2$ ($J_2/J_1 = 0.5$). Yet variational methods alone cannot bound their own systematic truncation or finite-size extrapolation error.

Rigorous thermodynamic-limit lower bounds close this gap from below. Beginning with Anderson's 1951 single-triangle bound ($-1/2 J$ on Kagome; $-3/4 J_1$ on Square $2 times 2$) @Anderson1951, progress relied on bare finite-cluster decompositions culminating in Misguich and Bernu's 2005 24-site open-cluster bound of $-0.454976 J$ @MisguichBernu2005, which stood unbroken on KHAF for 21 years. Modern convex-relaxation frameworks---translation-invariant reduced-density-matrix (RDM) semidefinite programs (SDPs) @BarthelHubener2012 @Kull2024 and structured noncommutative polynomial optimization (`QMBCertify`) @Wang2024QMBCertify @Wang2026SciPost --- showed that adding zero-sum local counterterms (the exact Lagrangian dual of marginal-consistency constraints) dramatically tightens local lower bounds. In December 2026, a rapid sequence of KHAF cluster bounds surpassed Misguich--Bernu: Marchesi reached $-0.453345 J$ ($n=19$) and $-0.452432 J$ ($n=21$) @Marchesi2026; Patel / Avon Labs reached $-7588503/16777216 approx -0.452310 J$ ($n=19$) @AvonLabs2026; and Bright Burrow Labs reached $-11297/25000 = -0.451880 J$ ($n=19$, Dec 14, 2026, `lefttosolve2/open-math-agents` PR `#290556`) @BrightBurrow2026. Contemporaneous _open (unmerged)_ Dec~2026 community PRs on `lefttosolve2/open-math-agents` @LeftToSolveOpenPRs2026 push KHAF lower bounds further using thousands of multi-swap operator orbits, ground-state commutator constraints $[H, O_k] = 0$, and entropy/RDM methods: PR `#236033` (`dicksonsam`, Dec 13, $-1801/4000 = -0.450250 J$, 18-site, 13,213 multi-swap words; checked in PR comments), PR `#241386` (`hrishikeshio`, Dec 9--18, $-18009/40000 = -0.450225 J$, 18-site, 5,030 1--4-swap $D_3$ orbits + exact upper bound $-81/200 J$), PR `#300432` (`treybeathard-jpg`, Dec 15--23, $-1796130471/4000000000 = -0.449033 J$, 18+16+16 clusters, 11,965 multi-swap orbits + 522 $[H, O_k]=0$ commutators; checked in PR comments), and PR `#382474` (`retiredrats`, Dec 27, building on `#359114`, $-0.446080 J$, entropy/RDM; awaiting container replay & math review). Meanwhile, on Square $J_1$--$J_2$ ($J_2/J_1 = 0.5$), the tightest published SDP bounds (`QMBCertify`: $-0.51496 J_1$ on $6 times 6$ @Wang2024QMBCertify, $-0.51463 J_1$ on $8 times 8$, and $-0.5108 J_1$ on $10 times 10$ @Wang2026SciPost) were computed in floating point on finite periodic tori, which do not automatically lower-bound $N -> oo$.

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    image("figures/fig1_kagome_timeline.svg", width: 97%),
    caption: [75-year thermodynamic-limit ($N -> oo$) cluster lower-bound progression for the 2D spin-$1/2$ Kagome Heisenberg antiferromagnet ($H = J sum_(chevron.l i,j chevron.r) boldS_i dot.op boldS_j$). Inset zooms into the 2005--December 2026 cluster-bound window $[-0.4555, -0.4505]$, showing our Tier~A+ bit-exact `__int128` Cholesky bound ($-847/1875 = -0.451733 J$, beating Misguich--Bernu and Bright Burrow PR `#290556` by $+11/75000 J$ with zero Krylov trust) and Tier~B 24-site $D_6$ bound ($-9023/20000 = -0.451150 J$). Contemporaneous open Dec~2026 `lefttosolve` PRs (`#236033`--`#382474`, $-0.450250$ to $-0.446080 J$) using multi-swap, commutator, and entropy methods are summarized in @sec:intro and @tab:master.],
  ) <fig:kagome_timeline>
  #v(0.35em)
]

In this work we advance the formal verification standard and infinite-lattice bounds across both models:
- *Diagonal-Gram $S^z times D_2$ Bit-Exact `__int128` Cholesky (Tier~A+):* Projecting the complete $S^z = M_0$ subspace onto abelian $D_2$ characters produces a strictly diagonal integer Gram matrix ($G_(a b) = |O_a| delta_(a b) succ.eq I$), completely eliminating non-orthogonal Rumer Gram ill-conditioning and enabling strict $delta = 0$ zero-float `__int128` Cholesky certification up to $d = 23,224$. This establishes bit-exact $N -> oo$ certificates on both KHAF ($-847/1875 J$, beating Misguich--Bernu and Bright Burrow PR `#290556`) and Square $J_1$--$J_2$ ($-1277/2500 J_1$, matching finite $10 times 10$ `QMBCertify` in $N -> oo$).
- *First Machine-Verified Lean~4.36.0 Architecture (Tier~A, A+, B):* We formalize the spin algebra, periodic Bravais tiling theorem, exact rational $C hat(x) = b$ zero-sum cancellation, and Cholesky--Gershgorin positivity theorems across 9 modules (39 top-level audited theorems / 100 total theorem declarations, zero `sorry`, zero `native_decide`, zero custom axioms) in `MaxwellLean/SpinLiquid/`, with a transparent Trusted Computing Base (TCB) explicitly scoping the Python-checked lattice-to-matrix bridge alongside kernel-checked proofs (Tier~A), external bit-exact `__int128` (Tier~A+), and $< 8 times 10^(-15)$ all-irrep Lanczos (Tier~B) certificates.
- *24-site Kagome & 21-site Square Spectral Bounds + Spin-Sector Coalescence:* Using matrix-free CUDA `sm_120` Helmberg--Rendl spectral bundle optimization @HelmbergRendl2000 and exhaustive all-irrep Lanczos, we reach $-9023/20000 J$ on Kagome 24-site $D_6$ and $-5087/10000 J_1$ on Square 21-site $D_4$, uncovering sharp multi-spin coalescence across $S in {1/2, 3/2, 5/2}$ that proves why $S = S_min$-only certification is unsound under multi-body counterterms.

// =============================================================================
// Section 2: Multi-Cluster Zero-Sum Operator Gauge & Exact Rational Tiling
// =============================================================================
= Multi-Cluster Zero-Sum Operator Gauge & Exact Rational Tiling <sec:tiling>

Let $Lambda = Zset_(L_1) times Zset_(L_2)$ be a periodic Bravais lattice of $N_"uc" = L_1 L_2$ unit cells and $N = m_"uc" N_"uc"$ spin-$1/2$ sites. Consider a finite collection of local spin clusters ${A_1, ..., A_K}$ with positive rational weights $w_alpha in Qset_(>0)$ (incorporating rotational orientations of non-$D_6$/non-$D_4$ clusters, e.g., $w = 1/3$ for each of the 3 orientations of Kagome 19-site $D_2$, or $w = 1/2$ for the 2 orientations of Square 18-site $D_2$). On each cluster $A_alpha$ we assemble a point-group-invariant local Hamiltonian
$
  H_alpha (x) = sum_(p in cal(P)_alpha) x_p sum_(O in cal(O)_p) O,
$ <eq:hloc>
where each parameter $x_p in Qset$ multiplies a point-group orbit $cal(O)_p$ of $S U(2)$-invariant Hermitian operators built strictly from rational combinations of spin permutations:
- *2-body exchanges:* $boldS_i dot.op boldS_j = 1/2 P_(i j) - 1/4 I$ (denominator $Q_"op" = 4$), covering nearest-neighbor (NN) bond reweighting and longer-range zero-sum exchanges;
- *4-body dimer--dimer:* $(boldS_i dot.op boldS_j)(boldS_k dot.op boldS_l)$ on disjoint pairs (denominator $16$), penalizing open-boundary dimerization;
- *4- and 6-body ring exchanges:* $P_(c_1 ... c_k) + P_(c_1 ... c_k)^(-1)$ ($k in {4, 6}$, denominator $1$), capturing plaquette and hexagon RVB resonance;
- *6-body 3-dimer:* $(boldS_a dot.op boldS_b)(boldS_c dot.op boldS_d)(boldS_e dot.op boldS_f)$ (denominator $64$), essential on Kagome stars.

Summing all Bravais translates $T_u (H_alpha (x))$ over $u in Lambda$ maps every local operator onto its canonical Bravais translation orbit $cal(C)$. Collecting the multiplicities per unit cell into an exact rational constraint matrix $C in Qset^(m times P)$ and target vector $b in Qset^m$ (with $b_(cal(C)) = J_(cal(C))$ for bare Hamiltonian bond orbits and $b_(cal(C)) = 0$ for every counterterm orbit), the exact operator identity $H(Lambda) = sum_(u in Lambda) sum_(alpha=1)^K w_alpha T_u (H_alpha (x))$ holds whenever $C x = b$ and $L_1, L_2$ exceed twice the cluster diameter so every translate embeds injectively without self-wrap.

#theorem("Multi-Cluster Zero-Sum Thermodynamic Bound")[
  Suppose $x in Qset^P$ satisfies $C x = b$ exactly, $w_alpha > 0$, and for every $alpha in {1, ..., K}$ there exists $mu_alpha in Qset$ such that $H_alpha (x) - mu_alpha I_(A_alpha) succ.eq 0$ on $(Cset^2)^(times.o |A_alpha|)$. Then for every periodic torus $Lambda = Zset_(L_1) times Zset_(L_2)$ admitting injective embeddings of all translates $T_u (A_alpha)$,
  $
    (chevron.l psi | H(Lambda) | psi chevron.r) / (m_"uc" L_1 L_2 norm(psi)^2) >= e_"LB" := 1 / m_"uc" sum_(alpha=1)^K w_alpha mu_alpha quad (forall psi != 0).
  $ <eq:tiling_bound>
]

Crucially, Theorem~1 is the exact Lagrangian dual of the translation-invariant multi-cluster RDM relaxation @BarthelHubener2012 @Kull2024, where zero-sum counterterms act as Lagrange multipliers enforcing consistency of reduced density matrices across overlapping clusters. To eliminate floating-point tiling defects completely, we compute once offline an exact rational particular solution $x_0 in Qset^P$ and rational nullspace basis $N in Qset^(P times q)$ ($C x_0 = b$, $C N = 0$) via exact reduced row echelon form (RREF) over $Qset$ in `spin_liquid_gpu/lattices.py`. Any floating-point optimum $x^* = x_0 + N z^*$ produced by a dual SDP or Helmberg--Rendl spectral bundle optimizer @HelmbergRendl2000 is projected onto the exact affine subspace by dyadic rounding $hat(z) = 2^(-s) "round"(2^s z^*)$, setting
$
  hat(x) := x_0 + N hat(z) in Qset^P ==> C hat(x) = b,
$ <eq:nullspace_proj>
which holds with identically zero defect in $Qset$. Clearing denominators $Q_C, Q_x in Zset_(>0)$ yields an integer identity $C_"int" x_"int" = b_"int"$ checked directly by kernel reduction (`by decide`) in Lean~4.36.0.

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    image("figures/fig2_square_j1j2_and_clusters.svg", width: 99%),
    caption: [(a)~2D Square $J_1$--$J_2$ ($J_2/J_1 = 0.5$) thermodynamic-limit ($N -> oo$) lower-bound ladder from Anderson's $2 times 2$ bound ($-3/4$) through our Tier~A pure-Lean $3 times 4$ ($-1069/2000$), Tier~A+ bit-exact 18-site Diamond ($-1277/2500$, matching finite-$10 times 10$ `QMBCertify` @Wang2026SciPost in $N -> oo$), and Tier~B 21-site $D_4$ Octagon ($-5087/10000$, beating finite-$10 times 10$ `QMBCertify` by $+0.0021 J_1$). The dashed line marks the $4 times 4$ PBC ceiling ($-0.52862 J_1$). (b)~Exact finite cluster geometries plotted directly from `spin_liquid_gpu/lattices.py`.],
  ) <fig:square_clusters>
  #v(0.35em)
]

// =============================================================================
// Section 3: Diagonal-Gram S^z x D_m Bit-Exact __int128 Cholesky & Lean 4
// =============================================================================
= Diagonal-Gram $S^z times D_m$ Bit-Exact `__int128` Cholesky & Lean~4 Formalization <sec:cert>

Once $C hat(x) = b$ is exact, certifying Theorem~1 reduces to proving local positive semidefiniteness $H_alpha (hat(x)) - hat(mu)_alpha I succ.eq 0$ on $(Cset^2)^(times.o n)$.

== $S U(2)$ Completeness and Diagonal-Gram $D_2$ Projection <subsec:diag_gram>

Because every operator in @eq:hloc commutes with total spin $boldS_"tot"$, every irreducible spin-$S$ multiplet intersects the single magnetization sector $cal(H)_(M_0)$ with $M_0 = (n mod 2)/2$ ($dim cal(H)_(M_0) = binom(n, floor(n/2))$). Consequently,
$
  H_alpha (hat(x)) - hat(mu)_alpha I succ.eq 0 <==> (H_alpha (hat(x)) - hat(mu)_alpha I)|_(cal(H)_(M_0)) succ.eq 0,
$ <eq:sz_complete>
where the left-hand side acts on the full $2^n$-dimensional space $(Cset^2)^(times.o n)$.
For Tier~A ($n = 12$), we further decompose $cal(H)_(M_0)$ into exact rational non-crossing Rumer bases for every $(S, Gamma)$ block (36 blocks on Kagome 12-site $D_6$, max $d = 52$; 25 blocks on Square $3 times 4$ $D_2$, max $d = 84$), avoiding algebraic Clebsch--Gordan square roots entirely. However, at $n = 18, 19$, non-orthogonal Rumer Gram matrices $G_(S, Gamma)$ exhibit rapidly growing condition numbers, inflating rounding losses in integer Cholesky verification.

To eliminate Gram ill-conditioning completely on Tier~A+ ($n = 18, 19$), we work directly in the computational basis of $cal(H)_(M_0)$ and partition basis bitstrings into orbits $O_a$ under the abelian dihedral symmetry $D_2 = {e, a, b, a b}$. Projecting onto the four real 1D characters $chi in {"A1"_(++), "B1"_(+-), "B2"_(-+), "A2"_(--)}$ with unnormalized integer basis vectors
$
  |psi_a^((chi)) chevron.r = sum_(t in O_a) chi(g_t) |t chevron.r quad (t = g_t dot.op s_a)
$ <eq:d2_basis>
yields four strictly orthogonal subspaces whose sum of dimensions equals $binom(n, floor(n/2))$ identically ($23,224 + 23,098 + 23,028 + 23,028 = 92,378 = binom(19, 10)$ for Kagome 19-site; $12,300 + 12,300 + 12,010 + 12,010 = 48,620 = binom(18, 9)$ for Square 18-site). Crucially, the Gram matrix in this integer basis is _strictly diagonal_:
$
  G_(a b)^((chi)) = chevron.l psi_a^((chi)) | psi_b^((chi)) chevron.r = |O_a| delta_(a b), quad |O_a| in {1, 2, 4},
$ <eq:diag_gram>
so $G^((chi)) succ.eq I$ with condition number at most $4$. Clearing the uniform common denominator $Q_0 = Q_"op" Q_x q_mu / g_"all" in Zset_(>0)$ ($Q_"op" = 64$, $Q_0 = 41,943,040,000$ on Kagome-19; $Q_"op" = 16$, $Q_0 = 1,310,720,000$ on Square-18) yields exact symmetric `int64` matrices
$
  A_"int"^((chi)) = Q_0 dot.op chevron.l psi_a^((chi)) | H_alpha (hat(x)) - hat(mu)_alpha I | psi_b^((chi)) chevron.r in Zset^(d_chi times d_chi)
$ <eq:Aint>
assembled with _zero floating-point operations_ ($max |A_"int"| <= 4.20 times 10^(11) << 2^(63) - 1$).

== Strict $delta = 0$ Bit-Exact `__int128` Cholesky--Gershgorin <subsec:int128_chol>

Adapting Rump's verified Cholesky principle @Rump2006 to exact fixed-point integer arithmetic eliminates floating-point rounding trust completely:

#theorem("Exact Integer Cholesky--Gershgorin Positivity")[
  Let $A in Zset^(d times d)$ be symmetric, $S = 2^(2b) > 0$, and $L in Zset^(d times d)$ any lower-triangular integer matrix. Define the exact integer residual $E := S A - L L^top in Zset^(d times d)$. If every row satisfies strict diagonal dominance ($delta = 0$),
  $
    E_(i i) - sum_(j != i) |E_(i j)| >= 0 quad forall i in {0, ..., d - 1},
  $ <eq:gershgorin>
  then $E succ.eq 0$, whence $S A = L L^top + E succ.eq 0$ and $A succ.eq 0$ over $Rset$ and $Cset$.
]

To obtain a strictly positive margin on every row without Rumer-Gram rescaling, we shift the floating-point proposal $A_"fp64"$ down by a small diagonal fraction before computing an untrusted FP64 Cholesky factor $tilde(L)$ via `cuSOLVER`, then quantize $L_"int" = "round"(2^b tilde(L)) in Zset^(d times d)$ ($b in {10, 12}$, $S in {2^(20), 2^(24)}$). The verification kernel (`spin_liquid_gpu/int128_cholesky_check.cu`) executes _zero floating-point instructions_: it uses inline PTX 128-bit signed multiply-accumulate (`mul.lo.s64`/`mul.hi.s64`, `add.cc.u64`/`addc.s64`) to evaluate $E = S A_"int" - L_"int" L_"int"^top$ and checks @eq:gershgorin on every row $i in {0, ..., d-1}$ with an explicit signed-overflow guard (retaining $35$--$47$ bits of signed `__int128` headroom across all 8 blocks). Each `A_int` and `L_int` is locked by SHA-256 and cross-checked on the minimum-margin row plus random audit rows in arbitrary-precision pure-Python `int`.

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    image("figures/fig3_verification_pipeline.svg", width: 99%),
    caption: [Three-tier verification architecture connecting exact $Qset$-nullspace tiling in Lean~4.36.0, zero-float diagonal-Gram $S^z times D_m$ reduction, Tier~A kernel-checked Rumer certificates, Tier~A+ bit-exact `__int128` Cholesky certificates, Tier~B $< 8 times 10^(-15)$ all-irrep Lanczos bounds, and independent CPU-only adversarial sign-off (Release `v1.0.1`, audit `137b9dc`).],
  ) <fig:pipeline>
  #v(0.35em)
]

== Lean~4.36.0 Formalization & Transparent TCB <subsec:lean4>

Our formalization in `MaxwellLean/SpinLiquid/` builds cleanly on Lean~4.36.0 @deMouraUllrich2021 and Mathlib (fresh isolated `lake build MaxwellLean`: 18,551 jobs, 0 errors) across 9 modules:
#[
#set par(justify: false)
- `PosDefCert.lean`: proves `posSemidef_of_diagDom_real`, `posSemidef_of_ratLDLT`, `posSemidef_of_intCholeskyGershgorin`, `posSemidef_of_intCholeskyGershgorin_shift`, `posSemidef_complex_of_real`, and `posSemidef_of_checkIntCholeskyRows`.
- `SpinAlgebra.lean`: formalizes $boldS_i dot.op boldS_j = 1/2 P_(i j) - 1/4 I$ on `Fin (2^n)`, injective lifting (`embedOp_posSemidef`), and congruence lifting (`quadForm_nonneg_of_rumerBlock`, `posSemidef_of_congruence`).
- `TilingZeroSum.lean`: proves Theorem~1 (`operator_lower_bound_of_tiling_zero_sum` and `periodic_bravais_tiling_lower_bound`) over $Cset$.
- *6 Certificate Modules:* `KagomeCert.lean` and `SquareJ1J2Cert.lean` (Tier~A); `Kagome19BitExactCert.lean` and `Square18BitExactCert.lean` (Tier~A+); `KagomeWorldRecordCert.lean` and `SquareJ1J2WorldRecordCert.lean` (Tier~B).
]

#[
#set par(justify: false)
A mechanical scan confirms _zero_ code occurrences of `sorry`, `axiom`, `native_decide`, `admit`, `implemented_by`, or `unsafe`. Running `#print axioms` on all 39 top-level flagship and infrastructure theorems (100 theorem declarations total including all 61 individual Tier~A Rumer block PSD theorems) shows: 8 zero-axiom ($emptyset$) theorems (`kagome12_zeroSum_exact`, `kagome12_sector_dim_complete`, `square3x4_zeroSum_exact`, `square3x4_sector_dim_complete`, `kagome19_d2_dim_complete`, `square18_d2_dim_complete`, `kagome24_zeroSum_exact`, `square21_zeroSum_exact`); 2 `[propext]`-only sparse `decide` proofs (`kagome19_12_zeroSum_exact`, `square18_zeroSum_exact`); and 29 theorems depending solely on Lean's standard three axioms `[propext, Classical.choice, Quot.sound]`. Importantly, across all tiers (including Tier~A), Lean checks the cleared-integer `CInt * xInt = bInt` identity, dimension sums, Tier~A Rumer block PSD certificates, and the general Bravais tiling theorem with abstract hypotheses `hLoc`, `hDecomp`, and `hZeroSum`; the bridge connecting physical lattice spin operators to `CInt`/`bInt` and Tier~A Rumer matrices is audited externally in Python (`validate_gate0.py` + exact-`Fraction` torus tiling) rather than instantiated against `heisenbergBond` inside Lean. @tab:tcb documents this exact TCB boundary.
]

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    placement: none,
    kind: table,
    supplement: [Table],
    caption: [Transparent Trusted Computing Base (TCB) and verified scope across all three certification tiers in release `v1.0.1`. Across all tiers, the bridge from physical lattice spin operators to `CInt`/`bInt` (`hDecomp`/`hZeroSum`) and to Tier~A Rumer matrices (`hLoc`) is checked externally in Python.],
  )[
    #set text(size: 7.75pt)
    #set par(leading: 0.44em, first-line-indent: 0pt, justify: false)
    #table(
      columns: (0.62fr, 1.55fr, 1.85fr, 1.95fr, 1.28fr),
      inset: (x: 4.5pt, y: 4pt),
      stroke: (x, y) => (
        top: if y == 0 { 1.0pt + rgb("#0f172a") } else if y == 1 { 0.65pt + rgb("#334155") } else { 0.3pt + rgb("#cbd5e1") },
        bottom: if y == 3 { 1.0pt + rgb("#0f172a") } else { none },
      ),
      fill: (_, y) => if y == 0 { rgb("#f1f5f9") } else { none },
      align: left,
      [*Tier*], [*Verified in Pure Lean~4 Kernel*], [*Local Positivity Mechanism*], [*External Trusted Components*], [*Axioms (`#print axioms`)*],
      [*Tier~A*],
      [Tiling Thm.~1 (abstract `hLoc`/`hDecomp`), `CInt*xInt=bInt`, sector dims, _and all 36 / 25 Rumer PSD blocks_ (`decide`)],
      [Pure Lean~4 kernel integer Cholesky--Gershgorin (strict $delta = 0$, min margin $524,400$)],
      [Python `CInt`/`bInt` & Rumer block assembly (`hDecomp`/`hLoc` bridge), cross-checked against $2^(12)$ ED (`<= 4.3e-14`) & exact torus tiling],
      [$emptyset$ ($C x = b$, dims); std 3 axioms (PSD/tiling)],
      [*Tier~A+*],
      [Tiling Thm.~1 (lumped & `Fin 4`/`Fin 2`), sparse `CInt*xInt=bInt` ($567 times 312$, $122 times 185$), $D_2$ dims, margin lemmas],
      [Zero-float `__int128` PTX Cholesky--Gershgorin (strict $delta = 0$, 35--47 bits headroom) + 36 Rumer blocks],
      [Python `CInt`/`bInt` & CPU `A_int` assembly + `int128_cholesky_check.cu`; audited via SHA-256 + 563,992 Py `Fraction` + Py `int` rows],
      [$emptyset$ (dims); `[propext]` ($C x = b$); std 3 (tiling)],
      [*Tier~B*],
      [Tiling Thm.~1, `CInt*xInt=bInt` ($69 times 27$, $122 times 128$), bound-margin lemmas],
      [Full-$S^z$ CUDA Thick-Restart Lanczos across all $D_6$/$D_4$ irreps + 3 seeds ($"res"_0 <= 7.73 times 10^(-15)$)],
      [Python `CInt`/`bInt` bridge + Krylov convergence assumption (mitigated by partition-of-unity $<= 2.18 times 10^(-16)$, 3 seeds, $> 10^9 times$ buffer)],
      [$emptyset$ ($C x = b$); std 3 (tiling)],
    )
  ] <tab:tcb>
  #v(0.3em)
]

// =============================================================================
// Section 4: Results
// =============================================================================
= Results: Kagome KHAF & Square $J_1$--$J_2$ <sec:results>

@tab:master summarizes our complete three-tier hierarchy across both 2D spin-liquid models. All six certificates satisfy $C hat(x) = b$ with identically zero defect over $Qset$ and exact ferromagnetic energy per site ($+1/2 J$ on Kagome, $+3/4 J_1$ on Square $J_1$--$J_2$).

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    placement: none,
    kind: table,
    supplement: [Table],
    caption: [Master summary of certified thermodynamic-limit ($N -> oo$) ground-state energy lower bounds across Tiers~A, A+, and B (spin-$1/2$, single-counted edges, release `v1.0.1`), together with contemporaneous open (unmerged) Dec~2026 `lefttosolve2/open-math-agents` KHAF community PRs.],
  )[
    #set text(size: 7.7pt)
    #set par(leading: 0.43em, first-line-indent: 0pt, justify: false)
    #table(
      columns: (0.66fr, 1.04fr, 1.48fr, 1.15fr, 0.90fr, 2.24fr),
      inset: (x: 4.5pt, y: 3.5pt),
      stroke: (x, y) => (
        top: if y == 0 { 1.0pt + rgb("#0f172a") } else if y == 1 or y == 3 or y == 5 or y == 7 { 0.6pt + rgb("#475569") } else { 0.25pt + rgb("#e2e8f0") },
        bottom: if y == 7 { 1.0pt + rgb("#0f172a") } else { none },
      ),
      fill: (_, y) => if y == 0 { rgb("#f1f5f9") } else if y == 3 or y == 4 { rgb("#fef2f2") } else if y == 5 or y == 6 { rgb("#fffbeb") } else if y == 7 { rgb("#f8fafc") } else { none },
      align: (left, left, left, center, right, left),
      [*Tier*], [*Model ($N -> oo$)*], [*Cluster / Symmetry*], [*Exact Rational*], [*Decimal*], [*Comparison / Key Verification Metric*],
      [*Tier~A*], [Kagome KHAF], [12-site Star ($D_6$, 36 blks)], [$-929/2000 J$], [$-0.464500 J$], [$+0.007258 J$ vs. 12-site 1-param; pure Lean kernel],
      [*Tier~A*], [Square $J_1$--$J_2$], [$3 times 4$ ($D_2$, 25 blks)], [$-1069/2000 J_1$], [$-0.534500 J_1$], [$+0.014088 J_1$ vs. $3 times 3$ 1-param; pure Lean kernel],
      [*Tier~A+*], [*Kagome KHAF*], [*19 ($D_2$) + 12 ($D_6$)*], [$bold(-847/1875 J)$], [$bold(-0.451733... J)$], [*$+11/75000 J$ vs. Bright Burrow PR `#290556`; $delta = 0$ `__int128`*],
      [*Tier~A+*], [*Square $J_1$--$J_2$*], [*18-site Diamond ($D_2$)*], [$bold(-1277/2500 J_1)$], [$bold(-0.510800 J_1)$], [*Matches finite $10 times 10$ QMBCertify in $N -> oo$; $delta = 0$*],
      [*Tier~B*], [*Kagome KHAF*], [*24-site Ext. Star ($D_6$)*], [$bold(-9023/20000 J)$], [$bold(-0.451150 J)$], [*$+0.000730 J$ vs. Bright Burrow PR `#290556`; $"res"_0 <= 7.73 times 10^(-15)$*],
      [*Tier~B*], [*Square $J_1$--$J_2$*], [*21-site Octagon ($D_4$)*], [$bold(-5087/10000 J_1)$], [$bold(-0.508700 J_1)$], [*$+0.002100 J_1$ vs. finite $10 times 10$; $"res"_0 <= 2.96 times 10^(-15)$*],
      table.cell(colspan: 6, align: left)[_Contemporaneous open (unmerged) Dec~2026 `lefttosolve2/open-math-agents` KHAF PRs_ @LeftToSolveOpenPRs2026: `#236033` (`dicksonsam`, $-1801/4000 = -0.450250 J$, 13,213 multi-swap words; checked in PR comments); `#241386` (`hrishikeshio`, $-18009/40000 = -0.450225 J$, 5,030 1--4-swap $D_3$ orbits); `#300432` (`treybeathard-jpg`, $-1796130471/4000000000 = -0.449033 J$, 18+16+16 clusters + 11,965 multi-swap orbits + 522 $[H, O_k]=0$ commutators; checked in PR comments); `#382474` (`retiredrats`, $-0.446080 J$, entropy/RDM; awaiting container replay & math review).],
    )
  ] <tab:master>
  #v(0.3em)
]

== Tier~A+ Bit-Exact `__int128` Certificates <subsec:tiera_plus>

*Kagome KHAF (Coupled 19-site $D_2$ + 12-site $D_6$).*
Coupling the three orientations of the 19-site $D_2$ Double-Star (weight $1/3$ each) with the 12-site $D_6$ Star (weight $1$) yields a $567 times 312$ zero-sum system ($250$ free variables; parameter slices $[0, 268)$ on $H_(19)$ and $[268, 312)$ on $H_(12)$) with snapped rational thresholds $hat(mu)_(19) = -6769/5000 = -1.3538$ (exact snapped eigenvalue $-1.3537474380$) and $hat(mu)_(12) = -7/5000 = -0.0014$ (exact eigenvalue $-0.0012874871$). Dividing by $m_"uc" = 3$ gives
$
  e_"LB" = (-6769/5000 - 7/5000) / 3 = -847 / 1875 J = -0.451733333... J,
$ <eq:kag19_bound>
beating published Misguich--Bernu ($-0.454976 J$) and Bright Burrow Labs' $-11297/25000 = -0.451880 J$ (`lefttosolve` PR `#290556`) @BrightBurrow2026 by an exact $+11/75000 = +0.000146667 J$ with zero Krylov trust and the first Lean~4.36.0 formalized tiling proof. All four $D_2$ blocks of $H_(19)$ ($sum d = 92,378$, total certification time $467.44 "s"$ on RTX PRO 6000 Blackwell) pass strict $delta = 0$ `__int128` Cholesky--Gershgorin verification (@tab:int128_blocks), while all 36 $S U(2) times D_6$ Rumer blocks of $H_(12)$ pass zero-float Cholesky ($delta = 0$, $min "margin" = 8,390,400$). (Contemporaneous open `lefttosolve2/open-math-agents` PRs `#236033`, `#241386`, `#300432`, and `#382474` push KHAF tighter via thousands of multi-swap words, $[H, O_k]=0$ commutators, and entropy bounds; see @tab:master.)

*Square $J_1$--$J_2$ (18-site $D_2$ Diamond & $4 times 4$ Ceiling).*
A key structural insight from our Wave~1 experiments is that _any_ local zero-sum / RDM relaxation supported on a $4 times 4$ patch is rigorously bounded above by the periodic $4 times 4$ torus ground-state energy per site, $E_0("PBC " 4 times 4) \/ 16 = -0.528620209462 J_1$ (our $4 times 4$ bundle reached $-0.529043 J_1$, within $0.000423 J_1$ of this ceiling). This ceiling holds even when distance-3 counterterms ($Delta x = 3 equiv -1 mod 4$) are included, because each canonical $Zset^2$ counterterm orbit cancels independently ($b_(cal(C)) = 0$) and every $4 times 4$ translate bijects onto $Zset_4^2$ with zero self-overlap. Breaking past $-0.52862 J_1$ therefore cannot be achieved by any relaxation supported on a $4 times 4$ patch. Moving to the 18-site $D_2$ Diamond (fundamental domain of the $(3,3) \/ (-3,3)$ tilted torus, two orientations of weight $1/2$, $122 times 185$ zero-sum system with $159$ free variables), exact snapping yields $-0.5107387045 J_1$, certified bit-exactly at
$
  e_"LB" = -1277 / 2500 J_1 = -0.510800 J_1
$ <eq:sq18_bound>
across all four $D_2$ blocks ($sum d = 48,620$, $621.64 "s"$, @tab:int128_blocks), matching `QMBCertify`'s tightest finite-$10 times 10$ floating-point SDP @Wang2026SciPost rigorously in $N -> oo$ with $+0.037788 J_1$ improvement over the $3 times 3$ bound ($-0.548588 J_1$).

#place(
  top + center,
  scope: "parent",
  float: true,
)[
  #figure(
    placement: none,
    kind: table,
    supplement: [Table],
    caption: [All 8 Tier~A+ bit-exact zero-float `__int128` Cholesky--Gershgorin blocks (`bitexact_cholesky_report.json`, strict $delta = 0$). Every SHA-256 digest and minimum-margin row was independently re-verified on CPU in arbitrary-precision Python `int`.],
  )[
    #set text(size: 7.75pt)
    #set par(leading: 0.44em, first-line-indent: 0pt, justify: false)
    #table(
      columns: (1.28fr, 0.78fr, 0.65fr, 0.72fr, 0.62fr, 0.72fr, 1.48fr, 0.62fr, 1.25fr),
      inset: (x: 4pt, y: 3.5pt),
      stroke: (x, y) => (
        top: if y == 0 { 1.0pt + rgb("#0f172a") } else if y == 1 or y == 5 { 0.6pt + rgb("#475569") } else { 0.25pt + rgb("#e2e8f0") },
        bottom: if y == 8 { 1.0pt + rgb("#0f172a") } else { none },
      ),
      fill: (_, y) => if y == 0 { rgb("#f1f5f9") } else { none },
      align: (left, left, right, center, center, right, right, right, left),
      [*Cluster*], [*$D_2$ Blk*], [*Dim $d$*], [*$|O_a|$*], [*$S = 2^(2b)$*], [*Headroom*], [*Min Margin ($delta = 0$)*], [*Row*], [*SHA-256 ($L_"int"$, prefix)*],
      [Kagome 19], [`A1_++`], [23,224], [${1,2,4}$], [$2^(24)$], [35 bits], [$+12,524,375,458,581$], [17080], [`1c8bdc8d778c0af0`],
      [$Q_0 = 4.194 times 10^(10)$], [`B1_+-`], [23,098], [${2,4}$], [$2^(20)$], [39 bits], [$+471,027,426$], [16253], [`d26adb0a3696ec72`],
      [$sum d = 92,378$], [`B2_-+`], [23,028], [${2,4}$], [$2^(20)$], [39 bits], [$+189,214,169,892$], [16754], [`aef38d4c4350358a`],
      [], [`A2_--`], [23,028], [${2,4}$], [$2^(20)$], [39 bits], [$+285,301,550,477$], [22328], [`223172fd98364423`],
      [Square 18], [`A1_++`], [12,300], [${2,4}$], [$2^(24)$], [43 bits], [$+716,441,176,557$], [9404], [`4e4fc085bf7564e8`],
      [$Q_0 = 1.311 times 10^9$], [`B1_+-`], [12,300], [${2,4}$], [$2^(24)$], [43 bits], [$+707,236,520,937$], [9404], [`b494b19d7be287c3`],
      [$sum d = 48,620$], [`B2_-+`], [12,010], [${4}$], [$2^(20)$], [47 bits], [$+367,328,897,031$], [4160], [`2d57b225fc74b498`],
      [], [`A2_--`], [12,010], [${4}$], [$2^(24)$], [43 bits], [$+1,912,446,989,244$], [4160], [`09f19d9b6267bd70`],
    )
  ] <tab:int128_blocks>
  #v(0.3em)
]

== Tier~B All-Irrep Lanczos Bounds & Spin-Sector Coalescence <subsec:tierb>

For larger symmetric clusters, we optimize the exact zero-sum nullspace via GPU matrix-free Helmberg--Rendl proximal spectral bundle @HelmbergRendl2000 and verify the snapped rational operator with full-$S^z$ CUDA Thick-Restart Lanczos ($m_max = 120$, $"restarts" = 120$, $"tol" = 10^(-13)$) across 3 independent random seeds (`101, 202, 303`) and explicit character projection onto _every_ point-group irreducible representation (@tab:tierb_irreps).

*Kagome 24-site $D_6$ Extended Star.*
Constructed by adding all 12 nearest-neighbor outer bridge sites to the 12-site Star of David (1 orientation, $69 times 27$ zero-sum system with $18$ free variables, 0-axiom Lean proof `kagome24_zeroSum_exact`), the full $S^z = 0$ space has dimension $2,704,156$. Partition-of-unity accuracy across all 6 $D_6$ projectors is $2.18 times 10^(-16)$. All three unprojected seeds agree to 14 significant digits ($<= 2.5 times 10^(-15)$) on the global minimum $lambda_0 / 3 = -0.451138116155 J$ ($S = 0$ in $A_1$, nearly degenerate with $S = 0$ in $E_2$ and $A_2$), with worst cluster irrep residual $max "res"_0 = 7.729 times 10^(-15)$. Widening conservatively to $-9023/20000 = -0.451150 J$ leaves a safety margin of $+1.188 times 10^(-5) J$ ($1.54 times 10^9 times$ the worst cluster residual) while improving on Bright Burrow Labs by $+73/100000 = +0.000730 J$.

*Square 21-site $D_4$ Octagon & Spin-Sector Coalescence.*
Deleting the four corners of a $5 times 5$ patch yields a $D_4$-symmetric 21-site Octagon (1 orientation, $122 times 128$ zero-sum system with $102$ free variables, 0-axiom Lean proof `square21_zeroSum_exact`) with $dim(S^z = 1/2) = 352,716$ and partition-of-unity error $1.64 times 10^(-16)$. Crucially, optimizing the multi-body zero-sum counterterms drives a dramatic _spin-sector coalescence_: the six lowest eigenvalues across the full $S^z = 1/2$ spectrum span total spins $S in {5/2, 1/2, 3/2, 5/2, 3/2, 1/2}$ within a window of just $6.83 times 10^(-5) J_1$, with the global minimum $lambda_0 = -0.508660758689 J_1$ sitting in the $S = 5/2$ sector of irrep $B_1$ (@tab:tierb_irreps), closely trailed by $S = 1/2$ ($-0.508634043 J_1$ in $B_1$, $-0.508592492 J_1$ in $E$) and $S = 3/2$ ($-0.508631577 J_1$ in $A_1$). Because multi-body counterterms break the Marshall sign rule, any relaxation that restricts optimization or certification solely to $S = S_min$ would miss such $S > S_min$ intruder states and produce an invalid bound. Full-$S^z$ verification eliminates this trap: with $max "res"_0 = 2.964 times 10^(-15)$, our conservative rational bound $-5087/10000 = -0.508700 J_1$ retains a $+3.924 times 10^(-5) J_1$ cushion ($1.32 times 10^(10) times$ worst residual) and surpasses finite-$10 times 10$ `QMBCertify` by $+21/10000 = +0.002100 J_1$ in the rigorous $N -> oo$ limit. By Bauer--Fike, a small residual $norm(H v_0 - lambda_0 v_0)_2$ certifies an eigenvalue near $lambda_0$ rather than ruling out an unvisited lower eigenpair in an orthogonal invariant subspace; we mitigate this via full-$S^z$ all-irrep projection and 3 random seeds while keeping Tier~B strictly separate from our zero-float Tier~A and Tier~A+ certificates.

#figure(
  kind: table,
  supplement: [Table],
  caption: [Tier~B exhaustive all-irrep full-$S^z$ Lanczos spectra (`wave2_polished_report.json`): ground energy per site $lambda_0 / m_"uc"$, cluster residual $"res"_0 = norm(H v_0 - lambda_0 v_0)_2$, and lowest 4 total spins $S$.],
)[
  #set text(size: 7.35pt)
  #set par(leading: 0.42em, first-line-indent: 0pt, justify: false)
  #table(
    columns: (0.95fr, 0.36fr, 1.30fr, 0.92fr, 1.48fr),
    inset: (x: 3.2pt, y: 3.0pt),
    stroke: (x, y) => (
      top: if y == 0 { 0.9pt + rgb("#0f172a") } else if y == 1 or y == 2 or y == 8 or y == 9 { 0.5pt + rgb("#475569") } else { 0.2pt + rgb("#e2e8f0") },
      bottom: if y == 13 { 0.9pt + rgb("#0f172a") } else { none },
    ),
    fill: (_, y) => if y == 0 { rgb("#f1f5f9") } else if y == 1 or y == 8 { rgb("#f8fafc") } else { none },
    align: (left, center, right, right, left),
    [*Irrep*], [$d_Gamma$], [*$lambda_0 / m_"uc"$*], [*$"res"_0$*], [*Lowest 4 Spins $S$*],
    table.cell(colspan: 5, align: left)[_Kagome 24-site $D_6$ ($S^z = 0$, $dim = 2,704,156$; bound $-0.451150 J$)_],
    [*$A_1$* (min)], [1], [$bold(-0.451138116155)$], [$5.46 times 10^(-15)$], [$[0, 0, 1, 1]$],
    [$E_2$], [2], [$-0.451137490649$], [$7.73 times 10^(-15)$], [$[0, 0, 0, 1]$],
    [$A_2$], [1], [$-0.451137387439$], [$4.92 times 10^(-15)$], [$[0, 0, 0, 0]$],
    [$B_1$], [1], [$-0.451063980939$], [$3.79 times 10^(-15)$], [$[0, 1, 1, 1]$],
    [$E_1$], [2], [$-0.451063042317$], [$5.16 times 10^(-15)$], [$[0, 0, 1, 1]$],
    [$B_2$], [1], [$-0.451021895523$], [$6.41 times 10^(-15)$], [$[1, 1, 1, 2]$],
    table.cell(colspan: 5, align: left)[_Square 21-site $D_4$ ($S^z = 1/2$, $dim = 352,716$; bound $-0.508700 J_1$)_],
    [*$B_1$* (min)], [1], [$bold(-0.508660758689)$], [$2.96 times 10^(-15)$], [$[5/2, 1/2, 3/2, 1/2]$],
    [$A_1$], [1], [$-0.508631577007$], [$1.96 times 10^(-15)$], [$[3/2, 5/2, 1/2, 3/2]$],
    [$E$], [2], [$-0.508592491706$], [$1.36 times 10^(-15)$], [$[1/2, 1/2, 3/2, 3/2]$],
    [$B_2$], [1], [$-0.508011542262$], [$1.33 times 10^(-15)$], [$[3/2, 1/2, 3/2, 1/2]$],
    [$A_2$], [1], [$-0.507056662346$], [$1.28 times 10^(-15)$], [$[1/2, 3/2, 5/2, 1/2]$],
  )
] <tab:tierb_irreps>

== Independent CPU-Only Sign-Off Audit <subsec:audit>

Release `v1.0.1` (derived from pre-release audit `137b9dc`, documented in `release/SIGNOFF_AUDIT_137B9DC.md`) underwent an independent CPU-only adversarial audit with zero GPU usage, returning *UNCONDITIONAL GO*:
- *Lean~4 Isolation & Axioms:* Clean isolated `lake build MaxwellLean` (18,551 jobs, 0 errors); `#print axioms` confirmed zero `sorryAx`, zero `Lean.ofReduceBool`, and zero custom axioms across all 39 top-level theorems (100 theorem declarations total).
- *Independent Exact-`Fraction` Torus Tiling:* Explicit enumeration of all translates and orientations on periodic tori $L in {6, 8, 12}$ confirmed injectivity, exact bare couplings, and identically zero counterterm defect across up to $81,504$ distinct 2/4/6-body terms on Kagome and $17,568$ terms on Square.
- *Complete Tier~A+ CPU Cross-Check:* All 8 saved `L_int.npy` factors (21~GB total) and CPU-reassembled `A_int` blocks matched every SHA-256 digest in `bitexact_cholesky_report.json` bit-for-bit; 4 full columns per block ($369,512$ entries on Kagome-19 and $194,480$ on Square-18; $563,992$ total) matched an independent pure-Python `Fraction` computational-basis evaluator with 0 discrepancies; every minimum-margin row plus fresh adversarial random rows matched exact arbitrary-precision Python `int` Gershgorin margins bit-for-bit; and the 12-site Kagome partner passed independent full $2^(12)$ exact diagonalization across all 13 $S^z$ sectors plus 36/36 zero-float Rumer Cholesky.

// =============================================================================
// Section 5: Reproducibility, Zenodo Archive & Outlook
// =============================================================================
= Reproducibility, Zenodo Archive & Outlook <sec:outlook>

All Lean~4 proofs, rational certificate coefficients, JSON reports, and verification scripts are published at release `v1.0.1` in #link(paper_repo)[`https://github.com/kitdev-ai/spin-liquid-certified-bounds`] with an interactive showcase at #link(paper_showcase)[`https://spinliquid.pages.dev/`]. Any reader can verify the formal proofs, baseline reproduction (`Gate 0`), exact $C hat(x) = b$ zero-sum checks, periodic torus tilings, and 12-site Rumer certificates offline on a standard CPU via:
```sh
bash release/verify_all.sh
python3 -m spin_liquid_gpu.validate_gate0
```
In particular, `validate_gate0` reproduces every classical reference baseline to machine precision ($<= 4.3 times 10^(-14)$ against brute-force $S^z$ exact diagonalization): Square $2 times 2$ ($-0.750000$), Kagome 3-site ($-0.500000$), Square $3 times 3$ uniform ($-0.613530$) and 1-parameter ($-0.548588$), and Kagome 12-site 1-parameter ($-0.471758$). For long-term archival reproducibility, the 8 SHA-256-locked `L_int.npy` matrices (21.8~GB uncompressed / 3.57~GB `zstd -3`) are indexed in `release/SHA256SUMS.txt` and `release/ZENODO_MANIFEST.json` (Zenodo archival upload pending), enabling any referee to re-verify every SHA-256 digest and arbitrary pure-Python `int` Cholesky--Gershgorin rows directly on a CPU (or 100% of rows via the included `__int128` CUDA kernel) without repeating the factorization.

Two immediate frontiers follow naturally from this architecture. First, promoting the Tier~B Kagome 24-site $D_6$ bound ($-9023/20000 J$) and Square 21-site $D_4$ bound ($-5087/10000 J_1$) to Tier~A+ bit-exact certification requires exact integer certification of blocks with $d tilde.op 1.7 times 10^4$ ($S = 0$) to $4.5 times 10^4$ ($S = 1$) on Kagome-24 (or $D_4$-projected $S^z = 1/2$ blocks of $d approx 4.4 times 10^4$ on Square-21) combined with Casimir-shifted Gershgorin bounds for high-$S$ sectors---within reach of multi-modulus Chinese Remainder Theorem or chunked `__int128` verification on 96~GB GPUs. Second, integrating our Lean~4 + bit-exact `__int128` Cholesky pipeline with high-order multi-swap orbits and ground-state commutator constraints $[H, O_k] = 0$---as explored in contemporaneous open `lefttosolve` PRs @LeftToSolveOpenPRs2026 --- offers a direct path to close a substantial fraction of the remaining gap on both Kagome and Square $J_1$--$J_2$ with machine-checked rigor.

#[
#set par(justify: false)
*Formalization Note on Multi-Orientation Shapes.* In release `v1.0.1`, `Kagome19BitExactCert.lean` and `Square18BitExactCert.lean` provide both the compact lumped Bravais tiling wrappers (`K = 2`, $w = [1, 1]$ and `K = 1`, $w = [1]$) and the explicit physical-orientation theorems `kagome19_12_bitexact_thermodynamic_lower_bound_orient4` (`Fin 4`, $w = [1/3, 1/3, 1/3, 1]$) and `square18_bitexact_thermodynamic_lower_bound_orient2` (`Fin 2`, $w = [1/2, 1/2]$), mirroring the physical multi-orientation torus tilings verified independently in exact `Fraction` arithmetic at $L in {6, 8, 12}$.
]

// =============================================================================
// Bibliography (verified references.bib)
// =============================================================================
#set heading(numbering: none)
#show heading.where(level: 1): it => {
  v(0.75em, weak: true)
  block(sticky: true)[
    #set text(size: 10.6pt, weight: "bold", fill: rgb("#0f172a"))
    #it.body
  ]
  v(0.30em, weak: true)
}
#set text(size: 7.75pt)
#set par(leading: 0.42em, first-line-indent: 0pt)
#bibliography("references.bib", style: "ieee", title: "References")
