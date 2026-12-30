# Wave 1 Report: Exact Integer Rumer-$SU(2) \times D_m$ Engine & Pure Lean 4.36.0 Thermodynamic Lower Bounds

**Branch:** `Mohit/kagome-spin-liquid-cert`  
**Normalization:** $H = \sum_{\langle i,j\rangle} \mathbf{S}_i \cdot \mathbf{S}_j$ (and $+ J_2 \sum_{\langle\!\langle i,j\rangle\!\rangle} \mathbf{S}_i \cdot \mathbf{S}_j$ for Square $J_1$–$J_2$ with $J_2 / J_1 = 1/2$), with $\mathbf{S}_i = \frac{1}{2}\boldsymbol{\sigma}_i$ and single-counted edges in the thermodynamic limit $N \to \infty$.

---

## 1. Architecture Summary (`spin_liquid_gpu/` & `MaxwellLean/SpinLiquid/`)

1. **Zero-Square-Root Integer Rumer-$SU(2) \times D_m$ Engine (`spin_liquid_gpu/rumer.py`):**
   - Constructs the exact non-crossing Rumer basis for every total-spin sector $S \in \{S_{\min}, \dots, n/2\}$ of an $n$-site spin-$1/2$ cluster.
   - Gram matrices $G_S \in \mathbb{Z}^{d_S \times d_S}$ and permutation/Heisenberg operators $M_{\pi, S} \in \mathbb{Z}^{d_S \times d_S}$ are **100% exact integers** (zero Clebsch–Gordan square roots).
   - Exact rational point-group symmetry reduction ($D_2, D_3, D_4, D_6$) with 2D irrep partner halving.
2. **Exact Rational Zero-Sum Nullspace Engine (`spin_liquid_gpu/lattices.py`):**
   - Generates canonical translation-invariant operator classes (2-body, 4-body dimer–dimer & ring-exchange, 6-body ring-exchange) on periodic Bravais tori and computes the exact rational RREF particular solution $x_0$ and nullspace basis $N$ of $C x = b$ over $\mathbb{Q}$.
   - Any snapped rational vector $\hat{x} = x_0 + N \hat{z}$ satisfies $C \hat{x} = b$ with **identically zero defect over $\mathbb{Q}$**.
3. **Dual SDP & Spectral Bundle Optimizer (`spin_liquid_gpu/bundle_solver.py`):**
   - Exact Clarabel dual SDP over symmetry-reduced Rumer blocks (for $n \le 12$) and Numba/CUDA-`sm_120` Helmberg–Rendl proximal spectral bundle over full $S^z = (n \bmod 2)/2$ (simultaneously monitoring **all** total-spin sectors $S \ge S^z$ to eliminate high-spin intruders).
4. **Strict $\delta = 0$ Exact Integer Cholesky–Gershgorin Certifier (`spin_liquid_gpu/certify.py`):**
   - Shifts the integer block $A_{\text{int}}$ by $0.5 \lambda_{\min} I$ prior to Cholesky factorization so $E = 2^{2b} A_{\text{int}} - L L^\top$ is strictly diagonally dominant ($E_{ii} - \sum_{j \ne i} |E_{ij}| \ge 0$, i.e. **strict $\delta = 0$**, avoiding any Gershgorin slack against the non-orthonormal Rumer Gram matrix $G_b$).
   - Also provides `certify_gram_lower_bound` for rigorous $\delta / \lambda_{\min}(G_b)$ scaling whenever $\delta > 0$, plus a standalone zero-float Python verifier (`verify_certificate_zero_float`) using strictly Python `int` and `fractions.Fraction`.
5. **Pure Lean 4.36.0 Kernel Formalization (`MaxwellLean/SpinLiquid/`):**
   - `PosDefCert.lean`: proves `posSemidef_of_diagDom_real`, `posSemidef_of_ratLDLT`, `posSemidef_of_intCholeskyGershgorin`, `posSemidef_of_intCholeskyGershgorin_shift`, `posSemidef_complex_of_real`, and `posSemidef_of_checkIntCholeskyRows` (0 `sorry`, 0 custom `axiom`, 0 `native_decide`).
   - `SpinAlgebra.lean`: proves `embedOp_posSemidef`, `embedOp_one`, `quadForm_nonneg_of_rumerBlock`, and `posSemidef_of_congruence`.
   - `TilingZeroSum.lean`: proves `operator_lower_bound_of_tiling_zero_sum`, `rayleigh_lower_bound_real`, `rayleigh_lower_bound_complex`, and `periodic_bravais_tiling_lower_bound`.
   - `KagomeCert.lean` & `SquareJ1J2Cert.lean`: 100% pure Lean 4 kernel certificates verifying every symmetry-reduced Rumer block (`by decide` + `posSemidef_of_checkIntCholeskyRows`, strict $\delta = 0$), exact cleared-integer $C \hat{x} = b$, sector dimension completeness, and thermodynamic lower-bound reduction.

---

## 2. Validation Gate 0 Results (`python -m spin_liquid_gpu.validate_gate0`)

| Test Case | Computed Value | Literature / ED Target | Error vs. Exact $S^z$ ED | Status |
| :--- | ---: | ---: | ---: | :---: |
| Square $2\times 2$ Anderson | `-0.750000000000` | `-0.750000000000` | `3.331e-16` | PASS |
| Kagome 3-site Anderson | `-0.500000000000` | `-0.500000000000` | `6.661e-16` | PASS |
| Square $3\times 3$ uniform | `-0.613529612905` | `-0.613530` | — | PASS |
| Square $3\times 3$ 1-param ($w_{\text{in}}=0.39$) | `-0.548587797365` | `-0.548588` | — | PASS |
| Square $3\times 3$ 1-param opt ($w_{\text{in}}=0.387411$) | `-0.548545409874` | — | — | PASS |
| Square $3\times 3$ full 2+4-body Rumer spectrum | all $S, \Gamma$ blocks | brute-force $S^z$ ED | `3.331e-15` | PASS |
| Kagome 12-site Star ($w_{\text{in}}=0.42$) | `-0.471757637886` | `-0.471758` | — | PASS |
| Kagome 12-site Star 1-param opt ($w_{\text{in}}=0.425352$) | `-0.471714212386` | — | — | PASS |
| Kagome 12-site full 2+4+6-body Rumer spectrum | 36 blocks, $\max d=52$ | brute-force $S^z$ ED | `4.308e-14` | PASS |

---

## 3. Pure Lean 4 Kernel + Zero-Float Certified Bounds (Tier A)

Both 12-site clusters below are **100% verified inside the pure Lean 4.36.0 kernel** (`0 sorry`, `0 custom axiom`, `0 native_decide`) AND independently verified by `verify_certificate_zero_float` using zero floating-point operations:

| Model ($N \to \infty$) | Cluster / Group | Exact Certified Bound | Decimal | Blocks Verified | Max Block Dim | Min Gershgorin Margin ($\delta = 0$) | Lean 4 Module |
| :--- | :--- | :---: | ---: | :---: | :---: | ---: | :--- |
| **Kagome KHAF** | 12-site Star ($D_6$) | **`-929 / 2000 J`** | `-0.464500000 J` | 36 / 36 (sum = 924) | 52 | `524,400` ($\ge 0$) | `MaxwellLean/SpinLiquid/KagomeCert.lean` |
| **Square $J_1$–$J_2$ ($J_2=0.5$)** | $3\times 4$ ($D_2$) | **`-1069 / 2000 J_1`** | `-0.534500000 J_1` | 25 / 25 (sum = 924) | 84 | `524,400` ($\ge 0$) | `MaxwellLean/SpinLiquid/SquareJ1J2Cert.lean` |

- `KagomeCert.lean` beats the classic 12-site bond-reweighted Kagome bound (`-0.471758 J`) by **`+0.007258 J`**.
- `SquareJ1J2Cert.lean` is the **first-ever pure Lean 4 kernel-certified thermodynamic lower bound** for 2D Square $J_1$–$J_2$ ($J_2 = 0.5$), beating the $3\times 3$ 1-parameter bound (`-0.548588 J_1`) by **`+0.014088 J_1`**.

---

## 4. Wave 1 / Wave 1.5 Benchmark Comparison Tables (Larger Clusters)

### 4.1 2D Kagome Heisenberg Antiferromagnet (KHAF, $N \to \infty$)

| Method / Cluster | Bound ($e_0 / J$) | Exact $\mathbb{Q}$ Zero-Sum | Verification Tier |
| :--- | ---: | :---: | :--- |
| Anderson 3-site triangle | `-0.500000` | Yes | Analytic / Gate 0 |
| 12-site Star (1-param bond reweight) | `-0.471758` | Yes | Gate 0 |
| **Ours: 12-site Star ($D_6$, 2+4+6-body)** | **`-0.464500` (`-929/2000`)** | **Yes (0 defect)** | **Pure Lean 4 Kernel (36/36 blocks) + Zero-Float** |
| Misguich–Bernu (2005) | `-0.454976` | — | Literature |
| Marchesi (Dec 2026, 21-site) | `-0.452432` | — | Literature |
| **Ours: 19-site Double-Star ($D_2$, rich)** | **`-0.452239389`** | **Yes (0 defect)** | Exact $\mathbb{Q}$ $C\hat{x}=b$ + Full-$S^z$ CUDA Lanczos |
| **Ours: 21-site Tri-Hexagon ($D_3$, rich)** | **`-0.452148047`** | **Yes (0 defect)** | Exact $\mathbb{Q}$ $C\hat{x}=b$ + Full-$S^z$ CUDA Lanczos |
| Bright Burrow Labs (Dec 2026 record) | `-0.451880000` (`-11297/25000`) | — | Literature |
| **Ours (Wave 2A): 24-site $D_6$ Extended Star** | **`-0.451150000` (`-9023/20000`)** *(pre-polish Wave 2A: `-22557/50000`)* | **Yes (0 defect, Lean 4)** | **See `WAVE2_WORLD_RECORD_REPORT.md`** |

### 4.2 2D Square $J_1$–$J_2$ Heisenberg ($J_2/J_1 = 0.5$, $N \to \infty$)

| Method / Cluster | Bound ($e_0 / J_1$) | Exact $\mathbb{Q}$ Zero-Sum | Verification Tier |
| :--- | ---: | :---: | :--- |
| $2\times 2$ Anderson | `-0.750000` | Yes | Gate 0 |
| $3\times 3$ Uniform | `-0.613530` | Yes | Gate 0 |
| $3\times 3$ 1-param | `-0.548588` | Yes | Gate 0 |
| **Ours: $3\times 4$ ($D_2$, 2+4-body)** | **`-0.534500` (`-1069/2000`)** | **Yes (0 defect)** | **Pure Lean 4 Kernel (25/25 blocks) + Zero-Float** |
| **Ours: $4\times 4$ ($D_4$, 2+4+6-body)** | **`-0.529043`** | **Yes (0 defect)** | Exact $\mathbb{Q}$ $C\hat{x}=b$ + Full-$S^z$ Lanczos (99.92% of $-0.528620$ PBC $4\times 4$ ceiling!) |
| **Ours: 18-site Diamond ($D_4$, rich)** | **`-0.511161`** | **Yes (0 defect)** | Exact $\mathbb{Q}$ $C\hat{x}=b$ + Full-$S^z$ CUDA Lanczos |
| `QMBCertify` (finite $10\times 10$ PBC) | `-0.510800` | — | Literature (finite $N=100$) |
| **Ours (Wave 2A): 21-site $D_4$ Octagon** | **`-0.508700` (`-5087/10000`)** | **Yes (0 defect, Lean 4)** | **See `WAVE2_WORLD_RECORD_REPORT.md`** |

> **Key Structural Discovery (Square $4\times 4$ Ceiling):** Any local cluster zero-sum / reduced-density-matrix relaxation supported on a $4\times 4$ patch is rigorously bounded above by the periodic $4\times 4$ torus ground-state energy per site, $E_0(\text{PBC } 4\times 4)/16 = -0.528620209462\, J_1$. Our $4\times 4$ bundle reached `-0.529043175 J_1` (within `0.000423 J_1` of the theoretical $4\times 4$ limit); breaking past `-0.52862 J_1` cannot be achieved by any relaxation supported on a $4\times 4$ patch, motivating the 18-site diamond and 21-site $D_4$ octagon unlocked in Wave 2A.
