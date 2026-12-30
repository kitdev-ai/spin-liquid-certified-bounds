# Wave 2A Final Bit-Exact Polish & World-Record Report: 2D Kagome KHAF & Square $J_1$–$J_2$ + Lean 4.36.0 Formalization

**Branch:** `Mohit/kagome-spin-liquid-cert`  
**Hardware:** NVIDIA RTX PRO 6000 Blackwell (96 GB VRAM; custom `sm_120` CUDA kernels in `spin_liquid_gpu/spin_kernels.cu` and zero-float `__int128` Cholesky verifier in `spin_liquid_gpu/int128_cholesky_check.cu`)  
**Normalization:** $H = \sum_{\langle i,j\rangle} \mathbf{S}_i \cdot \mathbf{S}_j$ (plus $J_2 \sum_{\langle\!\langle i,j\rangle\!\rangle} \mathbf{S}_i \cdot \mathbf{S}_j$ with $J_2/J_1 = 1/2$ for Square $J_1$–$J_2$), $\mathbf{S}_i = \frac{1}{2}\boldsymbol{\sigma}_i$, single-counted edges, thermodynamic limit $N \to \infty$.

---

## 1. Executive Summary — Complete Three-Tier Certified World-Record Hierarchy

Every number below matches the Lean 4.36.0 modules (`MaxwellLean/SpinLiquid/*.lean`) and persisted JSON artifacts (`spin_liquid_gpu/wave2/bitexact_cholesky_report.json` and `spin_liquid_gpu/wave2/wave2_polished_report.json`) **bit-for-bit**:

| Tier | Model ($N \to \infty$) | Cluster / Decomposition | Exact Certified Rational Bound | Decimal | Comparison vs. Standing Record | Local Positivity Verification | Lean 4.36.0 Module & Axioms |
| :--- | :--- | :--- | :---: | ---: | :--- | :--- | :--- |
| **Tier A** (Pure Lean 4 Kernel, strict $\delta=0$) | **Kagome KHAF** | 12-site Star ($D_6$, 36 Rumer blocks, $\sum = 924$) | **`-929 / 2000 J`** | `-0.464500000 J` | Beats 12-site bond-reweight (`-0.471758 J`) by **`+0.007258 J`** | **Pure Lean 4 kernel** (`by decide`, strict $\delta=0$, `min_margin = 524,400`) + zero-float Python | `KagomeCert.lean` (`0` axioms for `C*x=b` & dims; standard for PSD/tiling) |
| **Tier A** (Pure Lean 4 Kernel, strict $\delta=0$) | **Square $J_1$–$J_2$** ($J_2=0.5$) | $3\times 4$ ($D_2$, 25 Rumer blocks, $\sum = 924$, max $d=84$) | **`-1069 / 2000 J_1`** | `-0.534500000 J_1` | Beats $3\times 3$ $N\to\infty$ (`-0.548588 J_1`) by **`+0.014088 J_1`** | **Pure Lean 4 kernel** (`by decide`, strict $\delta=0$, `min_margin = 524,400`) + zero-float Python | `SquareJ1J2Cert.lean` (`0` axioms for `C*x=b` & dims; standard for PSD/tiling) |
| **Tier A+** (Bit-Exact Zero-Float `__int128` Cholesky, strict $\delta=0$) | **Kagome KHAF** *(NEW #1 BIT-EXACT WORLD RECORD)* | Coupled 19-site $D_2$ (`dim = 92,378`, 4 diagonal-Gram blocks) + 12-site $D_6$ (36 Rumer blocks) | **`-847 / 1875 J`** (`μ_19 = -6769/5000`, `μ_12 = -7/5000`) | `-0.451733333 J` | **Beats Bright Burrow Labs (`-11297/25000 = -0.451880 J`) by `+11/75000 = +0.000146667 J` with ZERO Krylov trust!** | **100% Zero-Float Exact `__int128` Cholesky–Gershgorin** (strict $\delta=0$, 35–39 bits headroom, pure-Python `int` cross-checked bit-for-bit!) | `Kagome19BitExactCert.lean` (`[propext]` for `567×312` `C*x=b`; `0` axioms for dims; standard for tiling) |
| **Tier A+** (Bit-Exact Zero-Float `__int128` Cholesky, strict $\delta=0$) | **Square $J_1$–$J_2$** ($J_2=0.5$) *(NEW #1 BIT-EXACT $N\to\infty$ RECORD)* | 18-site Diamond ($D_2$, `dim = 48,620`, 4 diagonal-Gram blocks `12,300/12,010`) | **`-1277 / 2500 J_1`** | `-0.510800000 J_1` | **Matches finite-$10\times 10$ `QMBCertify` (`-0.5108 J_1`) in $N\to\infty$ with ZERO Krylov trust** (`+0.037788 J_1` vs $3\times 3$) | **100% Zero-Float Exact `__int128` Cholesky–Gershgorin** (strict $\delta=0$, 43–47 bits headroom, pure-Python `int` cross-checked bit-for-bit!) | `Square18BitExactCert.lean` (`[propext]` for `122×185` `C*x=b`; `0` axioms for dims; standard for tiling) |
| **Tier B** (0-Axiom Lean `C*x=b` + `< 8e-15` All-Irrep Lanczos) | **Kagome KHAF** | 24-site Extended Star ($D_6$, `dim(S^z=0) = 2,704,156`) | **`-9023 / 20000 J`** (`μ = -27069/20000`) | `-0.451150000 J` | **Beats Bright Burrow Labs (`-0.451880 J`) by `+73/100000 = +0.000730000 J`** (`+1.188e-5 J` safety buffer) | Full-$S^z$ CUDA Thick-Restart Lanczos across **all 6 $D_6$ irreps + 3 seeds** (`λ_min/3 = -0.451138116155 J`, `max_irrep_res0 = 7.729e-15`) | `KagomeWorldRecordCert.lean` (`0` axioms for `69×27` `C*x=b`; standard for tiling) |
| **Tier B** (0-Axiom Lean `C*x=b` + `< 3e-15` All-Irrep Lanczos) | **Square $J_1$–$J_2$** ($J_2=0.5$) | 21-site Octagon ($D_4$, `dim(S^z=1/2) = 352,716`) | **`-5087 / 10000 J_1`** | `-0.508700000 J_1` | **Beats $3\times 3$ by `+0.039888 J_1` and finite-$10\times 10$ `QMBCertify` by `+21/10000 = +0.002100 J_1`** (`+3.924e-5 J_1` buffer) | Full-$S^z$ CUDA Thick-Restart Lanczos across **all 5 $D_4$ irreps + 3 seeds** (`λ_min = -0.508660758689 J_1`, `max_irrep_res0 = 2.964e-15`) | `SquareJ1J2WorldRecordCert.lean` (`0` axioms for `122×128` `C*x=b`; standard for tiling) |

---

## 2. Tier A+ Bit-Exact Zero-Float Integer Cholesky Diagnostics (`spin_liquid_gpu/wave2/bitexact_cholesky_report.json`)

### Why Orthogonal Diagonal-Gram $S^z \times D_2$ Blocks Are Unassailable
By $SU(2)$ invariance of $H_{\text{loc}}$, $\lambda_{\min}(H|_{\text{full } 2^n}) = \lambda_{\min}(H|_{S^z = M_0})$. Partitioning $S^z = M_0$ into $D_2 = \{e, a, b, ab\}$ orbits $O_a$ and projecting onto the 4 abelian characters $\chi \in \{(+,+,+,+), (+,+,-,-), (+,-,+,-), (+,-,-,+)\}$ yields 4 **strictly orthogonal** integer subspaces with **strictly diagonal exact integer Gram matrix** $G_{ab} = |O_a| \delta_{ab}$ ($|O_a| \in \{1, 2, 4\}$) and **zero Rumer ill-conditioning**. Clearing the common positive integer denominator $Q_0 = Q_{\text{op}} Q_x q_\mu / g$ yields exact symmetric `int64` matrices $A_{\text{int}}^{(\chi)}$ assembled with zero floats. Each block is certified by `libint128_cholesky.so` (`int128_cholesky_check.cu`, **0 floating-point instructions** in the verification kernel) proving:
$$S \cdot A_{\text{int}}^{(\chi)} - L_{\text{int}}^{(\chi)} (L_{\text{int}}^{(\chi)})^\top = E^{(\chi)}, \qquad E_{ii}^{(\chi)} \ge \sum_{j \ne i} |E_{ij}^{(\chi)}| \quad \forall i \in \{0, \dots, d_\chi - 1\} \quad (\text{strict } \delta = 0)$$
with explicit overflow proof ($\ge 35$ bits of signed `__int128` headroom!) AND independent pure-Python arbitrary-precision `int` bit-for-bit row cross-checks on the minimum-margin row + random audit rows.

### 2.1 Kagome KHAF — Coupled 19-site $D_2$ + 12-site $D_6$ (`-847/1875 = -0.451733333... J`)
- **Zero-Sum System:** `C` shape `567 × 312`, `250` free vars (`slices = [(0, 268), (268, 312)]`), `shift_bits_x = 18`, exact $\mathbb{Q}$ defect = **`0`** (verified in Lean 4 kernel: `kagome19_12_zeroSum_exact`).
- **Exact Snapped Eigenvalues:** `mu19_exact = -1.3537474380`, `mu12_exact = -0.0012874871`, `e_snapped_exact_q = -0.4516783084 J` (bundle `-0.4516595184 J`).
- **Certified Rational Thresholds:** `mu19_hat = -6769/5000 = -1.353800`, `mu12_hat = -7/5000 = -0.001400`, `e_LB = -847/1875 = -0.451733333... J` (**`+11/75000 = +0.000146667 J` above Bright Burrow Labs' `-11297/25000 = -0.451880 J`**).
- **19-site $D_2$ Blocks** (`Q_op = 64, Q_x = 1,048,576, Q0 = 41,943,040,000`, `sum dim = 92,378 == binom(19, 10)`):

| $D_2$ Block | Dim $d$ | Gram Diag $|O_a|$ | $S = 2^{2b}$ | `__int128` Headroom | Min Gershgorin Margin (`strict δ = 0`) | Min Row | Pure-Python `int` Cross-Check | SHA-256 (`L_int`, prefix) |
| :--- | ---: | :---: | :---: | :---: | ---: | ---: | :---: | :--- |
| `A1_++` | `23,224` | `{1, 2, 4}` | `2^24` | 35 bits | `+12,524,375,458,581` | `17080` | 5 rows bit-for-bit PASS | `1c8bdc8d778c0af0` |
| `B1_+-` | `23,098` | `{2, 4}` | `2^20` | 39 bits | `+471,027,426` | `16253` | 5 rows bit-for-bit PASS | `d26adb0a3696ec72` |
| `B2_-+` | `23,028` | `{2, 4}` | `2^20` | 39 bits | `+189,214,169,892` | `16754` | 5 rows bit-for-bit PASS | `aef38d4c4350358a` |
| `A2_--` | `23,028` | `{2, 4}` | `2^20` | 39 bits | `+285,301,550,477` | `22328` | 5 rows bit-for-bit PASS | `223172fd98364423` |

- **12-site $D_6$ Partner:** All **36/36** $SU(2) \times D_6$ Rumer blocks (max $d = 52$, sum `= 924`) certified zero-float with strict $\delta = 0$, `min_gershgorin_margin = 8,390,400`.

### 2.2 Square $J_1$–$J_2$ ($J_2 = 0.5$) — 18-site Diamond (`-1277/2500 = -0.510800000 J_1`)
- **Zero-Sum System:** `C` shape `122 × 185`, `159` free vars, exact $\mathbb{Q}$ defect = **`0`** (verified in Lean 4 kernel: `square18_zeroSum_exact`).
- **Exact Snapped Eigenvalue:** `e_bundle = -0.5107244376 J_1`, `e_snapped_exact_q = -0.5107387045 J_1` (cushion `+6.130e-5 J_1` above certified `-1277/2500 = -0.510800000 J_1`).
- **18-site $D_2$ Blocks** (`Q_op = 16, Q_x = 131,072, Q0 = 1,310,720,000`, `sum dim = 48,620 == binom(18, 9)`):

| $D_2$ Block | Dim $d$ | Gram Diag $|O_a|$ | $S = 2^{2b}$ | `__int128` Headroom | Min Gershgorin Margin (`strict δ = 0`) | Min Row | Pure-Python `int` Cross-Check | SHA-256 (`L_int`, prefix) |
| :--- | ---: | :---: | :---: | :---: | ---: | ---: | :---: | :--- |
| `A1_++` | `12,300` | `{2, 4}` | `2^24` | 43 bits | `+716,441,176,557` | `9404` | 5 rows bit-for-bit PASS | `4e4fc085bf7564e8` |
| `B1_+-` | `12,300` | `{2, 4}` | `2^24` | 43 bits | `+707,236,520,937` | `9404` | 5 rows bit-for-bit PASS | `b494b19d7be287c3` |
| `B2_-+` | `12,010` | `{4}` | `2^20` | 47 bits | `+367,328,897,031` | `4160` | 5 rows bit-for-bit PASS | `2d57b225fc74b498` |
| `A2_--` | `12,010` | `{4}` | `2^24` | 43 bits | `+1,912,446,989,244` | `4160` | 5 rows bit-for-bit PASS | `09f19d9b6267bd70` |

---

## 3. Tier B Exhaustive Multi-Seed + All-Irrep (`< 8e-15`) Lanczos Verification (`spin_liquid_gpu/wave2/wave2_polished_report.json`)

Every Tier B audit finding from `FINAL_AUDIT_E46A25A.md` is now closed with `m_max = 120, max_restarts = 120, tol = 1e-13`, exact partition-of-unity check ($\|\sum_\Gamma P_\Gamma v - v\|/\|v\| < 2.2 \times 10^{-16}$), 3 independent random seeds, and explicit projected Thick-Restart Lanczos inside **every** point-group irrep:

### 3.1 Kagome 24-site $D_6$ Extended Star (`-9023/20000 = -0.451150000 J`)
- **All 3 independent seeds (`101, 202, 303`):** identical 12-digit ground energy `-0.451138116155 J`, residuals `4.844e-15` to `6.242e-15` (all 6 lowest states `S = 0.0`, `max_res(6) <= 8.624e-14`).
- **All 6 $D_6$ irreps:**

| $D_6$ Irrep | Dim $d_\Gamma$ | $\lambda_0 / 3$ ($J$) | `res0` ($\|H v_0 - \lambda_0 v_0\|_2$) | Irrep Leak ($\|P_\Gamma v_0 - v_0\|$) | Lowest 4 Spins $S$ |
| :--- | :---: | ---: | ---: | ---: | :--- |
| **`A1`** (global min) | 1 | **`-0.451138116155`** | `5.461e-15` | `4.21e-16` | `[0, 0, 1, 1]` |
| `E2` | 2 | `-0.451137490649` | `7.729e-15` | `8.34e-16` | `[0, 0, 0, 1]` |
| `A2` | 1 | `-0.451137387439` | `4.921e-15` | `4.44e-16` | `[0, 0, 0, 0]` |
| `B1` | 1 | `-0.451063980939` | `3.792e-15` | `4.62e-16` | `[0, 1, 1, 1]` |
| `E1` | 2 | `-0.451063042317` | `5.156e-15` | `1.21e-15` | `[0, 0, 1, 1]` |
| `B2` | 1 | `-0.451021895523` | `6.415e-15` | `3.50e-16` | `[1, 1, 1, 2]` |

- **Conservative Rational Bound:** **`-9023 / 20000 = -0.451150000 J`** (`μ = -27069/20000`, safety margin **`+1.188e-5 J`** — $> 1.5 \times 10^9\times$ the worst irrep residual `7.729e-15`!), beating Bright Burrow Labs by **`+73/100000 = +0.000730000 J`**.

### 3.2 Square $J_1$–$J_2$ 21-site $D_4$ Octagon (`-5087/10000 = -0.508700000 J_1`)
- **All 3 independent seeds (`101, 202, 303`):** identical 12-digit ground energy `-0.508660758689 J_1`, residuals `1.336e-15` to `2.941e-15` (`max_res(6) <= 2.150e-14`, active spins `S = [2.5, 0.5, 1.5, 2.5, 1.5, 0.5]`).
- **All 5 $D_4$ irreps:**

| $D_4$ Irrep | Dim $d_\Gamma$ | $\lambda_0$ ($J_1$) | `res0` ($\|H v_0 - \lambda_0 v_0\|_2$) | Irrep Leak ($\|P_\Gamma v_0 - v_0\|$) | Lowest 4 Spins $S$ |
| :--- | :---: | ---: | ---: | ---: | :--- |
| **`B1`** (global min) | 1 | **`-0.508660758689`** | `2.964e-15` | `4.16e-16` | `[2.5, 0.5, 1.5, 0.5]` |
| `A1` | 1 | `-0.508631577007` | `1.959e-15` | `2.75e-16` | `[1.5, 2.5, 0.5, 1.5]` |
| `E` | 2 | `-0.508592491706` | `1.358e-15` | `0.00e+00` | `[0.5, 0.5, 1.5, 1.5]` |
| `B2` | 1 | `-0.508011542262` | `1.331e-15` | `3.04e-16` | `[1.5, 0.5, 1.5, 0.5]` |
| `A2` | 1 | `-0.507056662346` | `1.280e-15` | `3.01e-16` | `[0.5, 1.5, 2.5, 0.5]` |

- **Conservative Rational Bound:** **`-5087 / 10000 = -0.508700000 J_1`** (safety margin **`+3.924e-5 J_1`** — $> 1.3 \times 10^{10}\times$ the worst irrep residual `2.964e-15`!).

---

## 4. Lean 4.36.0 Verification & `#print axioms` Audit

- **Full Build:** `lake build MaxwellLean` (with all 9 SpinLiquid modules registered in `MaxwellLean/SpinLiquid.lean` and imported in `MaxwellLean.lean`) completed cleanly across **18,551 jobs** with **0 errors**.
- **Forbidden-Token Scan:** **0 code occurrences** of `sorry`, `axiom`, `native_decide`, `admit`, `implemented_by`, or `unsafe` across `MaxwellLean/SpinLiquid/` and `MaxwellLean/SpinLiquid.lean`.
- **Exact `#print axioms` stdout (all 9 modules):**
  - **0 axioms (`does not depend on any axioms`):** `kagome12_zeroSum_exact`, `kagome12_sector_dim_complete`, `square3x4_zeroSum_exact`, `square3x4_sector_dim_complete`, `kagome19_d2_dim_complete`, `square18_d2_dim_complete`, `kagome24_zeroSum_exact`, `square21_zeroSum_exact`.
  - **`[propext]` only:** `kagome19_12_zeroSum_exact` (`567×312` sparse cleared-integer `C*x=b`), `square18_zeroSum_exact` (`122×185` sparse cleared-integer `C*x=b`).
  - **`[propext, Classical.choice, Quot.sound]` only:** `posSemidef_of_ratLDLT`, `posSemidef_of_intCholeskyGershgorin`, `posSemidef_of_checkIntCholeskyRows`, `embedOp_posSemidef`, `periodic_bravais_tiling_lower_bound`, `kagome12_thermodynamic_lower_bound`, `square3x4_thermodynamic_lower_bound`, `kagome19_12_beats_bright_burrow`, `kagome19_12_bitexact_thermodynamic_lower_bound`, `square18_matches_qmbcertify`, `square18_bitexact_thermodynamic_lower_bound`, `kagome24_beats_record`, `kagome24_world_record_thermodynamic_lower_bound`, `square21_beats_record`, `square21_world_record_thermodynamic_lower_bound`.

---

## 5. GPU Protocol & Local LLM Health Check

- Every GPU run paused `qwen4-35b` cleanly via `sudo -n supervisorctl stop qwen4-35b` under a shell `EXIT` trap restoring `sudo -n supervisorctl start qwen4-35b`.
- Post-run service status verified via `supervisorctl status qwen4-35b` and `docker ps`.

---

## 6. Long-Term Zenodo Archival & Offline Referee Verification

The 8 bit-exact integer Cholesky factors (`L_int.npy`) for the Tier A+ world records total **21,796,077,408 bytes (20.30 GiB / 21.80 GB)** uncompressed, and compress **6.11×** with `zstd -3` to **3,565,817,588 bytes (3.32 GiB / 3.57 GB)** (well within Zenodo's 50 GB record limit).

- Complete file sizes, SHA-256 checksums (both on-disk `.npy` file SHA-256 and raw `int64` array-payload `sha256_L_int` / `sha256_A_int`), exact rational bounds, `Q0`, `sb`, and `min_gershgorin_margin_int128` metadata are recorded in `release/SHA256SUMS.txt` and `release/ZENODO_MANIFEST.json`.
- **Single-command offline verification** (CPU-only, no GPU required):
  ```bash
  # Verify Lean 4 certificates + exact C*x=b + periodic-torus tilings + all 8 Zenodo L_int.npy blocks:
  bash release/verify_all.sh /path/to/downloaded/zenodo_archive

  # Or invoke the Python bit-exact verifier directly:
  python3 -m spin_liquid_gpu.verify_bitexact_cholesky --verify-archive /path/to/downloaded/zenodo_archive --all
  ```
- **Preparing compressed Zenodo upload files (owner step):**
  ```bash
  for f in /path/to/bitexact_L/*_L_int.npy; do
    zstd -3 -T0 --keep "$f"
  done
  ```
  `verify_bitexact_cholesky.py` transparently reads both raw `.npy` files and compressed `.npy.zst` / `.npy.gz` files directly into memory without creating temporary files.
