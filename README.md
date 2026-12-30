# Certified Thermodynamic-Limit Lower Bounds for 2D Quantum Spin Liquids (Lean 4 + Bit-Exact `__int128` Cholesky)

- **Live Interactive Showcase:** [https://spinliquid.pages.dev](https://spinliquid.pages.dev)
- **Paper (7-page PDF):** [`paper/spin_liquid_certified_bounds.pdf`](paper/spin_liquid_certified_bounds.pdf) ([PDF direct view](https://spinliquid.pages.dev/spin_liquid_certified_bounds.pdf); arXiv source tarball in [`paper/arxiv_source.tar.gz`](paper/arxiv_source.tar.gz))
- **Release Tag:** `v1.0.1` (with independent CPU-only sign-off audit of commit `137b9dc` in [`release/SIGNOFF_AUDIT_137B9DC.md`](release/SIGNOFF_AUDIT_137B9DC.md), **UNCONDITIONAL GO**)
- **Zenodo Bit-Exact Certificate Archive (`L_int.npy`, 3.57 GB `zstd -3`):** Zenodo archive pending upload *(SHA-256 checksums & manifest verified in [`release/SHA256SUMS.txt`](release/SHA256SUMS.txt) and [`release/ZENODO_MANIFEST.json`](release/ZENODO_MANIFEST.json))*

Machine-checkable ground-state energy lower bounds in the **thermodynamic limit ($N \to \infty$)** for two canonical frustrated 2D spin-1/2 quantum magnets:

- **2D Kagome Heisenberg Antiferromagnet (KHAF):**
  $$H = \sum_{\langle i, j \rangle} \mathbf{S}_i \cdot \mathbf{S}_j, \qquad \mathbf{S}_i = \tfrac{1}{2}\boldsymbol{\sigma}_i \;\; (\text{single-counted edges},\; J = 1)$$
- **2D Square $J_1$–$J_2$ Heisenberg Antiferromagnet at maximal frustration ($J_2 / J_1 = 1/2$):**
  $$H = \sum_{\langle i, j \rangle} \mathbf{S}_i \cdot \mathbf{S}_j + \frac{1}{2} \sum_{\langle\!\langle i, j \rangle\!\rangle} \mathbf{S}_i \cdot \mathbf{S}_j, \qquad \mathbf{S}_i = \tfrac{1}{2}\boldsymbol{\sigma}_i \;\; (\text{single-counted edges},\; J_1 = 1)$$

Every certificate combines **exact rational multi-body zero-sum counterterm decompositions** ($C \hat{x} = b$ with identically zero defect over $\mathbb{Q}$, checked inside the Lean 4.36.0 kernel) with **positive-semidefiniteness certificates** structured into three transparent verification tiers (**Tier A**, **Tier A+**, and **Tier B**).

---

## 1. Three-Tier Verification Hierarchy ($N \to \infty$)

| Tier | System ($N \to \infty$) | Cluster Decomposition | Exact Rational Bound | Decimal | Local Positivity Certification | Lean 4.36.0 Module & `#print axioms` |
| :--- | :--- | :--- | :---: | ---: | :--- | :--- |
| **Tier A** *(Pure Lean 4 Kernel)* | **Kagome KHAF** | 12-site Star ($D_6$, 36 Rumer blocks, $\sum = 924$) | **`-929 / 2000 J`** | `-0.464500 J` | Pure Lean 4 kernel (`by decide`, strict $\delta = 0$, `min_margin = 524,400`) + zero-float Python | `KagomeCert.lean` (`0` axioms for `C*x=b` & dims; standard for PSD/tiling) |
| **Tier A** *(Pure Lean 4 Kernel)* | **Square $J_1$–$J_2$** ($J_2 = 1/2$) | $3\times 4$ ($D_2$, 25 Rumer blocks, $\sum = 924$, max $d = 84$) | **`-1069 / 2000 J_1`** | `-0.534500 J_1` | Pure Lean 4 kernel (`by decide`, strict $\delta = 0$, `min_margin = 524,400`) + zero-float Python | `SquareJ1J2Cert.lean` (`0` axioms for `C*x=b` & dims; standard for PSD/tiling) |
| **Tier A+** *(Bit-Exact Zero-Float `__int128` Cholesky)* | **Kagome KHAF** | Coupled 19-site $D_2$ (`dim = 92,378`, 4 diagonal-Gram blocks) + 12-site $D_6$ (36 Rumer blocks) | **`-847 / 1875 J`** ($\mu_{19} = -6769/5000$, $\mu_{12} = -7/5000$) | `-0.451733333... J` | **100% zero-float exact `__int128` Cholesky–Gershgorin** (strict $\delta = 0$, 35–39 bits headroom, pure-Python `int` cross-checked bit-for-bit, **zero Krylov trust**) | `Kagome19BitExactCert.lean` (`[propext]` only for `567×312` `C*x=b`; `0` axioms for dims; standard for `K=2` & `K=4` tilings) |
| **Tier A+** *(Bit-Exact Zero-Float `__int128` Cholesky)* | **Square $J_1$–$J_2$** ($J_2 = 1/2$) | 18-site Diamond ($D_2$, `dim = 48,620`, 4 diagonal-Gram blocks) | **`-1277 / 2500 J_1`** | `-0.510800 J_1` | **100% zero-float exact `__int128` Cholesky–Gershgorin** (strict $\delta = 0$, 43–47 bits headroom, pure-Python `int` cross-checked bit-for-bit, **zero Krylov trust**) | `Square18BitExactCert.lean` (`[propext]` only for `122×185` `C*x=b`; `0` axioms for dims; standard for `K=1` & `K=2` tilings) |
| **Tier B** *(0-Axiom Lean `C*x=b` + `< 8e-15` All-Irrep Lanczos)* | **Kagome KHAF** | 24-site $D_6$ Extended Star (`dim(S^z = 0) = 2,704,156`) | **`-9023 / 20000 J`** ($\mu = -27069/20000$) | `-0.451150 J` | Full-$S^z$ CUDA Thick-Restart Lanczos across **all 6 $D_6$ irreps + 3 seeds** (`λ_min/3 = -0.451138116155 J`, `max_irrep_res0 = 7.729e-15`, cushion `+1.188e-5 J`) | `KagomeWorldRecordCert.lean` (`0` axioms for `69×27` `C*x=b`; standard for tiling) |
| **Tier B** *(0-Axiom Lean `C*x=b` + `< 3e-15` All-Irrep Lanczos)* | **Square $J_1$–$J_2$** ($J_2 = 1/2$) | 21-site $D_4$ Octagon (`dim(S^z = 1/2) = 352,716`) | **`-5087 / 10000 J_1`** | `-0.508700 J_1` | Full-$S^z$ CUDA Thick-Restart Lanczos across **all 5 $D_4$ irreps + 3 seeds** (`λ_min = -0.508660758689 J_1`, `max_irrep_res0 = 2.964e-15`, cushion `+3.924e-5 J_1`) | `SquareJ1J2WorldRecordCert.lean` (`0` axioms for `122×128` `C*x=b`; standard for tiling) |

Zero `sorry`, zero custom `axiom`, and zero `native_decide` across all 9 Lean 4 modules in `MaxwellLean/SpinLiquid/` (**39 top-level audited theorems**, **100 theorem declarations total** including the 61 individual Tier A Rumer block PSD theorems).

---

## 2. Benchmark Progression & Contemporaneous Community Context

### 2.1 2D Kagome Heisenberg Antiferromagnet (KHAF, $N \to \infty$)

Our coupled 19+12 bit-exact bound (`-847/1875 = -0.451733333... J`) and 24-site $D_6$ Lanczos bound (`-9023/20000 = -0.451150 J`) beat peer-reviewed **Misguich & Bernu (PRB 2005, `-0.454976 J`)** and **Bright Burrow Labs (Dec 14, 2026, `lefttosolve2/open-math-agents` PR `#290556`, `-11297/25000 = -0.451880 J`)** with the **first Lean 4.36.0 formally verified thermodynamic-limit certificate framework** and bit-exact `__int128` Cholesky pipeline. Contemporaneous **open (unmerged)** community PRs on [`lefttosolve2/open-math-agents`](https://lefttosolve.com/physics/p/kagome-heisenberg-ground-state-energy) (Dec 2026) push Kagome lower bounds further via thousands of multi-swap operator orbits, ground-state commutator constraints $[H, O_k] = 0$, and entropy/RDM methods; they are listed transparently below alongside published and cluster-gauge benchmarks.

| Year / Source | Cluster / Method | Lower Bound ($e_0 / J$) | Exact $\mathbb{Q}$ Zero-Sum | Verification Tier / Status |
| :--- | :--- | ---: | :---: | :--- |
| Anderson (1951) | 3-site triangle | `-0.500000` (`-1/2`) | Yes | Analytic (published) |
| Classic 12-site bond reweight | 12-site Star (1-param) | `-0.471758` | Yes | Exact diagonalization |
| **This work (Tier A)** | **12-site Star ($D_6$, 2+4+6-body)** | **`-0.464500` (`-929/2000`)** | **Yes (Lean 4)** | **Pure Lean 4 kernel (36/36 Rumer blocks)** |
| Misguich & Bernu (2005) | Cluster decomposition (PRB 71, 014417) | `-0.454976` | — | Peer-reviewed benchmark (stood 21 yr) |
| Marchesi (Dec 16, 2026) | 21-site cluster (`marcomarchesi/kagome-bounds`) | `-0.452432` | Yes | Zenodo release (`10.5281/zenodo.25262293`) |
| Patel / Avon Labs (Dec 9, 2026) | 19-site cluster | `-0.452310` (`-7588503/16777216`) | Yes | Technical report (`10.5281/zenodo.25025685`) |
| Bright Burrow Labs (Dec 14, 2026) | 19-site bit-exact cluster (`lefttosolve` PR `#290556`) | `-0.451880` (`-11297/25000`) | Yes | Open benchmark PR (bit-exact) |
| **This work (Tier A+)** | **Coupled 19-site $D_2$ + 12-site $D_6$** | **`-0.451733333...` (`-847/1875`)** | **Yes (Lean 4)** | **First Lean 4 + bit-exact `__int128` Cholesky (`+11/75000 J` over Bright Burrow PR `#290556`, zero Krylov trust)** |
| **This work (Tier B)** | **24-site $D_6$ Extended Star** | **`-0.451150` (`-9023/20000`)** | **Yes (Lean 4)** | **0-axiom Lean `C*x=b` + `< 8e-15` all-irrep Lanczos (`+73/100000 J` over Bright Burrow PR `#290556`)** |
| *`dicksonsam` (Dec 13, 2026, open PR `#236033`)* | *18-site, 13,213 multi-swap words* | *`-0.450250` (`-1801/4000`)* | *Yes* | *Contemporaneous open (unmerged) `lefttosolve` PR; independently checked in PR comments* |
| *`hrishikeshio` (Dec 9–18, 2026, open PR `#241386`)* | *18-site, 5,030 1- to 4-swap $D_3$ orbits* | *`-0.450225` (`-18009/40000`)* | *Yes* | *Contemporaneous open (unmerged) `lefttosolve` PR (+ exact integer upper bound `-81/200 = -0.405 J`)* |
| *`treybeathard-jpg` (Dec 15–23, 2026, open PR `#300432`)* | *18+16+16 clusters, 11,965 multi-swap orbits + 522 $[H, O_k] = 0$ commutators* | *`-0.449033` (`-1796130471/4000000000`)* | *Yes* | *Contemporaneous open (unmerged) `lefttosolve` PR; independently checked in PR comments* |
| *`retiredrats` (Dec 27, 2026, open PR `#382474`, building on `#359114`)* | *Entropy / RDM bound* | *`-0.446080`* | *—* | *Contemporaneous open (unmerged) `lefttosolve` PR; awaiting container replay & math review* |
| *Variational / DMRG upper bound (context)* | *Yan–Huse–White / Depenbrock et al.* | *$\approx -0.4386$* | — | *Upper bound (not a lower bound)* |

> **Distinct headline contributions of this package:** (1) the **first Lean 4.36.0 formally verified thermodynamic-limit certificate framework** combined with strict $\delta = 0$ zero-float `__int128` Cholesky–Gershgorin certification, beating published Misguich–Bernu (`-0.454976 J`) and Bright Burrow Labs (`-0.451880 J`, PR `#290556`) on Kagome; and (2) rigorous infinite-lattice ($N \to \infty$) **Square $J_1$–$J_2$ ($J_2/J_1 = 0.5$)** lower bounds (`-1277/2500 = -0.510800 J_1` bit-exact and `-5087/10000 = -0.508700 J_1` Lanczos), which are not covered by the Kagome-only `lefttosolve` PRs.

### 2.2 2D Square $J_1$–$J_2$ Heisenberg Model ($J_2 / J_1 = 1/2$, $N \to \infty$)

| Year / Source | Cluster / Method | Lower Bound ($e_0 / J_1$) | Exact $\mathbb{Q}$ Zero-Sum | Verification Tier |
| :--- | :--- | ---: | :---: | :--- |
| Anderson (1951) | $2 \times 2$ plaquette | `-0.750000` (`-3/4`) | Yes | Analytic |
| $3 \times 3$ Uniform | $3 \times 3$ patch | `-0.613530` | Yes | Exact diagonalization |
| $3 \times 3$ 1-parameter | $3 \times 3$ bond-reweighted | `-0.548588` | Yes | Exact diagonalization |
| **This work (Tier A)** | **$3 \times 4$ ($D_2$, 2+4-body)** | **`-0.534500` (`-1069/2000`)** | **Yes (Lean 4)** | **Pure Lean 4 kernel (25/25 Rumer blocks)** |
| **This work (Wave 1)** | **$4 \times 4$ ($D_4$, 2+4+6-body)** | **`-0.529043`** | **Yes (0 defect)** | **99.92% of the PBC $4 \times 4$ ceiling (`-0.528620 J_1`)** |
| `QMBCertify` (Wang et al., PRX 2024 / SciPost Phys. 2026; finite $10\times 10$ PBC) | Floating-point RDM SDP ($N = 100$) | `-0.510800` | — | Literature (finite $N = 100$, floating-point SDP) |
| **This work (Tier A+)** | **18-site Diamond ($D_2$, 4 blocks)** | **`-0.510800` (`-1277/2500`)** | **Yes (Lean 4)** | **Bit-exact zero-float `__int128` Cholesky (matches finite $10\times 10$ `QMBCertify` in $N \to \infty$)** |
| **This work (Tier B)** | **21-site $D_4$ Octagon** | **`-0.508700` (`-5087/10000`)** | **Yes (Lean 4)** | **0-axiom Lean `C*x=b` + `< 3e-15` all-irrep Lanczos (`+21/10000 J_1` over finite `QMBCertify`)** |
| *Variational / DMRG / VMC upper bound (context)* | *Literature consensus* | *$\approx -0.4968$* | — | *Upper bound (not a lower bound)* |

---

## 3. Transparent Trusted Computing Base (TCB)

We separate what is checked inside the Lean 4 kernel from what is verified by external exact-integer or floating-point checkers:

1. **Inside the Pure Lean 4.36.0 Kernel (Zero `sorry`, Zero Custom Axioms, Zero `native_decide`; 39 Top-Level Theorems / 100 Declarations Total):**
   - `PosDefCert.lean`: proves diagonal-dominance PSD, exact rational $LDL^\top$ PSD, and strict $\delta = 0$ integer Cholesky–Gershgorin PSD (`posSemidef_of_checkIntCholeskyRows`).
   - `SpinAlgebra.lean` & `TilingZeroSum.lean`: prove `embedOp_posSemidef`, `operator_lower_bound_of_tiling_zero_sum`, `rayleigh_lower_bound_complex`, and the general $K$-orientation thermodynamic-limit theorem `periodic_bravais_tiling_lower_bound`.
   - **Tier A (`KagomeCert.lean`, `SquareJ1J2Cert.lean`):** kernel-verifies every symmetry-reduced Rumer block (`36/36` and `25/25`, strict $\delta = 0$, `by decide`), exact cleared-integer `CInt * xInt = bInt` (`0` axioms), sector dimension arithmetic identities (`0` axioms), and the abstract Bravais tiling reduction.
   - **Tier A+ (`Kagome19BitExactCert.lean`, `Square18BitExactCert.lean`):** kernel-verifies exact cleared-integer `CInt * xInt = bInt` (`[propext]` only via `List.getD`/`List.foldl`), exact $D_2$ dimension identities (`0` axioms), rational bound-margin comparisons, and both the lumped and explicit physical-orientation tiling theorems (`Fin 4`, $w = [1/3, 1/3, 1/3, 1]$ for Kagome 19+12; `Fin 2`, $w = [1/2, 1/2]$ for Square 18).
   - **Tier B (`KagomeWorldRecordCert.lean`, `SquareJ1J2WorldRecordCert.lean`):** kernel-verifies exact cleared-integer `CInt * xInt = bInt` (`0` axioms), rational bound-margin comparisons, and the abstract Bravais tiling theorem.
   - **Explicit Lean-to-Physics Bridge (Applies to All Tiers A, A+, B):** In Lean, the cleared-integer `CInt`/`bInt` matrices, sector dimension sums, and (for Tier A) Rumer block matrices are verified as concrete integer identities/matrices, while the thermodynamic theorems take `H_N`, `H_loc`, `hLoc`, `hDecomp`, and `hZeroSum` as explicit hypotheses rather than instantiating `heisenbergBond` directly inside Lean. The physical bridge from lattice spin operators to `CInt`/`bInt` and Tier A Rumer blocks is verified externally in Python (`spin_liquid_gpu/validate_gate0.py` to `< 4.3e-14` against brute-force $2^{12}$ ED, plus exact-`Fraction` periodic-torus tiling on $L = 6, 8, 12$ with `0` defect).
2. **Tier A+ External Bit-Exact Zero-Float Verifier (Zero Floating-Point Arithmetic, Zero Krylov Trust):**
   - Orthogonal diagonal-Gram $S^z \times D_2$ block assembly (`verify_bitexact_cholesky.py`) constructs exact symmetric `int64` matrices $A_{\text{int}}$ using integer bit operations only (`0` floats).
   - Each block is certified by `int128_cholesky_check.cu` (`0` floating-point instructions) proving $S \cdot A_{\text{int}} - L_{\text{int}} L_{\text{int}}^\top = E$ with $E_{ii} \ge \sum_{j \ne i} |E_{ij}|$ for **every** row $i \in \{0, \dots, d-1\}$ (strict $\delta = 0$) and $\ge 35$ bits of signed `__int128` overflow headroom, cross-checked bit-for-bit in pure-Python arbitrary-precision `int` on the minimum-margin row and random audit rows.
   - All 8 saved `L_int.npy` certificate factors (21.80 GB uncompressed / 3.57 GB `zstd -3` compressed) are indexed with full SHA-256 checksums in `release/SHA256SUMS.txt` and `release/ZENODO_MANIFEST.json`.
3. **Tier B External Numerical Verifier (High-Precision Krylov, NOT Zero-Float):**
   - Uses double-precision CUDA Thick-Restart Lanczos (`verify_tier_b_lanczos.py`) across all point-group irreps ($D_6$ / $D_4$) and 3 independent random seeds on the full $S^z$ sector, achieving `< 8e-15` cluster eigenvector residuals (`partition_of_unity_err <= 2.18e-16`) with conservative safety cushions (`> 1.5 × 10^9 ×` residual). By Bauer–Fike, a small residual certifies an eigenvalue near $\lambda_0$ rather than ruling out an unvisited lower eigenpair in an orthogonal invariant subspace; this is mitigated by full-$S^z$ all-irrep projection and 3 seeds, and Tier B bounds are kept strictly separate from our zero-float Tier A and Tier A+ certificates.

---

## 4. One-Command Offline Verification

### Prerequisites
- **Lean 4:** `elan` with toolchain `leanprover/lean4:v4.36.0` (automatically selected by `lean-toolchain`).
- **Python (CPU-only, no GPU needed):** Python $\ge 3.10$ with `pip install -r requirements.txt` (`numpy`, `numba`, `scipy`, `matplotlib`; plus `zstd` if verifying `.npy.zst` files directly).

### Step 1 — Verify Lean 4 Certificates + Gate-0 Exact ED + Exact $C\hat{x} = b$ + Periodic Torus Tilings + 12-Site Zero-Float Rumer
```bash
bash release/verify_all.sh
```
Or run Gate-0 exact-diagonalization baseline validation directly on CPU:
```bash
python3 -m spin_liquid_gpu.validate_gate0
```
*(Set `PYTHON=/path/to/venv/bin/python` if using a virtual environment, or `SKIP_LEAN=1` to run only the Python checks.)*

### Step 2 — Verify All 8 Tier A+ Zenodo Bit-Exact `L_int.npy` Blocks (CPU-Only)
Download the 8 certificate files from the companion Zenodo archive (`.npy` or `.npy.zst`, ~3.57 GB compressed / ~21.80 GB raw) into a local folder `<zenodo_dir>`, then run:
```bash
bash release/verify_all.sh <zenodo_dir>
```
Or invoke the standalone Python verifier directly:
```bash
python3 -m spin_liquid_gpu.verify_bitexact_cholesky \
  --verify-archive <zenodo_dir> \
  --all \
  --random-rows 4
```
This parses `x_hat` directly from `Kagome19BitExactCert.lean` and `Square18BitExactCert.lean`, checks $C\hat{x} = b$ (`0` defect), verifies periodic-torus tilings ($L = 6, 8$), verifies all 36 Rumer blocks of the 12-site Kagome partner (`strict δ = 0`), re-assembles all 8 `A_int` blocks on CPU with zero floats, verifies every `sha256_file`, `sha256_A_int`, and `sha256_L_int` digest bit-for-bit, checks strict lower-triangularity and `__int128` overflow bounds, and verifies `min_margin_row` (matching the exact 128-bit margin bit-for-bit) plus fresh random rows in pure-Python arbitrary-precision `int`.

If a CUDA GPU is available, compile the `__int128` verification kernel with `nvcc -O3 -shared -Xcompiler -fPIC -arch=native spin_liquid_gpu/int128_cholesky_check.cu -o spin_liquid_gpu/libint128_cholesky.so` (or `-arch=sm_120` on Blackwell) and pass `--full-gpu` (or `FULL_GPU=1 bash release/verify_all.sh <zenodo_dir>`) to additionally re-run the zero-float `__int128` kernel across 100% of all rows of all 8 blocks.

> **Script guide (`spin_liquid_gpu/`):** Offline CPU verifiers that run directly on a fresh clone are `validate_gate0.py` and `verify_bitexact_cholesky.py` (invoked automatically by `bash release/verify_all.sh`). The `run_*.py` and `polish_and_verify_wave2.py` / `verify_tier_b_lanczos.py` scripts are GPU discovery/polishing drivers archived for provenance that expect local optimizer checkpoint JSONs and compiled CUDA `.so` libraries (`spin_kernels.cu`).

---

## 5. Repository Layout

- `MaxwellLean/SpinLiquid/` — All 9 Lean 4.36.0 formalization and certificate modules (`PosDefCert.lean`, `SpinAlgebra.lean`, `TilingZeroSum.lean`, `KagomeCert.lean`, `SquareJ1J2Cert.lean`, `Kagome19BitExactCert.lean`, `Square18BitExactCert.lean`, `KagomeWorldRecordCert.lean`, `SquareJ1J2WorldRecordCert.lean`).
- `spin_liquid_gpu/` — Exact rational zero-sum nullspace engine (`lattices.py`), exact integer Rumer-$SU(2) \times D_m$ engine (`rumer.py`), strict $\delta = 0$ certifier (`certify.py`), bit-exact `__int128` Cholesky verifier (`verify_bitexact_cholesky.py`, `int128_cholesky_check.cu`), all-irrep Lanczos verifier (`verify_tier_b_lanczos.py`), and persisted JSON verification reports (`spin_liquid_gpu/wave2/`).
- `paper/` — 7-page paper PDF (`spin_liquid_certified_bounds.pdf`), LaTeX/Typst sources (`main.tex`, `main.typ`, `references.bib`), reproducible figure generator (`generate_figures.py`, `figures/`), and `arxiv_source.tar.gz`.
- `showcase/` — Zero-dependency static web showcase deployed at [https://spinliquid.pages.dev](https://spinliquid.pages.dev).
- `release/` — Independent sign-off audit (`SIGNOFF_AUDIT_137B9DC.md`), Zenodo manifest (`ZENODO_MANIFEST.json`), file checksums (`SHA256SUMS.txt`), Zenodo record metadata (`ZENODO_METADATA.json`), one-command offline verifier (`verify_all.sh`), and licenses (`LICENSE-APACHE`, `LICENSE-CC-BY-4.0`).

---

## 6. Licenses

- **Source code** (`MaxwellLean/`, `spin_liquid_gpu/`, `release/verify_all.sh`): [Apache License 2.0](LICENSE) (also mirrored at [`release/LICENSE-APACHE`](release/LICENSE-APACHE)).
- **Reports, manuscripts, and certificate datasets** (`*.md`, `*.json`, Zenodo `L_int.npy` archive): [Creative Commons Attribution 4.0 International (CC BY 4.0)](release/LICENSE-CC-BY-4.0).

---

## 7. Citation

```bibtex
@misc{kitdev2026spinliquidcerts,
  title        = {Certified Thermodynamic-Limit Ground-State Energy Lower Bounds for 2D Kagome and Square $J_1$--$J_2$ Quantum Spin Liquids via Lean 4 and Bit-Exact Integer Cholesky},
  author       = {{kitdev-ai Contributors}},
  year         = {2026},
  month        = dec,
  howpublished = {\url{https://github.com/kitdev-ai/spin-liquid-certified-bounds}},
  note         = {Lean 4.36.0 formalization and Zenodo bit-exact \texttt{\_\_int128} Cholesky certificate archive (Kagome KHAF: $e_0 \ge -847/1875\,J$ bit-exact, $-9023/20000\,J$ Lanczos; Square $J_1$--$J_2$ at $J_2/J_1=1/2$: $e_0 \ge -1277/2500\,J_1$ bit-exact, $-5087/10000\,J_1$ Lanczos)}
}
```
