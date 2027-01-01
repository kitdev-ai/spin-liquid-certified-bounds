# Spin-Liquid v2.0.0 — Thermodynamic Lower Bounds & Observable Enclosures for 2D Quantum Spin Liquids (Lean 4.36.0 + Zero-Float `__int128` Cholesky)

- **Live Interactive Showcase:** [https://spinliquid.pages.dev/](https://spinliquid.pages.dev/)
- **Paper (PDF):** [`paper/spin_liquid_certified_bounds.pdf`](paper/spin_liquid_certified_bounds.pdf) ([direct PDF](https://spinliquid.pages.dev/spin_liquid_certified_bounds.pdf); arXiv source in [`paper/arxiv_source.tar.gz`](paper/arxiv_source.tar.gz))
- **Release Tag:** `v2.0.0` (audited via `scripts/audit_spinliquid_axioms.lean` and `spin_liquid_gpu/audit_wave2_cpu.py`: **PASS**)
- **Repository:** [https://github.com/kitdev-ai/spin-liquid-certified-bounds](https://github.com/kitdev-ai/spin-liquid-certified-bounds)

Thermodynamic-limit ($N \to \infty$) ground-state energy lower bounds and **two-sided observable enclosures** for three canonical frustrated 2D spin-$1/2$ quantum magnets ($\mathbf{S}_i = \tfrac{1}{2}\boldsymbol{\sigma}_i$, single-counted undirected edges):

- **2D Triangular $J_1$–$J_2$ Dirac Spin Liquid:** $H = \sum_{\langle i,j\rangle} \mathbf{S}_i\cdot\mathbf{S}_j + J_2 \sum_{\langle\!\langle i,j\rangle\!\rangle} \mathbf{S}_i\cdot\mathbf{S}_j$ ($J_1 = 1$, $m_{\text{uc}} = 1$)
- **2D Square $J_1$–$J_2$ ($J_2/J_1 = 1/2$):** $H = \sum_{\langle i,j\rangle} \mathbf{S}_i\cdot\mathbf{S}_j + \tfrac{1}{2} \sum_{\langle\!\langle i,j\rangle\!\rangle} \mathbf{S}_i\cdot\mathbf{S}_j$ ($J_1 = 1$, $m_{\text{uc}} = 1$)
- **2D Kagome Heisenberg Antiferromagnet (KHAF):** $H = \sum_{\langle i,j\rangle} \mathbf{S}_i\cdot\mathbf{S}_j$ ($J = 1$, $m_{\text{uc}} = 3$)

---

## 1. Headline Contributions in Release `v2.0.0`

1. **Zero-Float Thermodynamic Lower-Bound Curve on 2D Triangular $J_1$–$J_2$ (Dirac Spin Liquid):**
   - **Tier A Lean 4 Rumer-Block PSD (`Triangular13Cert.lean`, $J_2/J_1 = 1/8$ only):** all 36 exported integer $\mathrm{SU}(2)\times D_6$ Rumer blocks of `tri_13_star` (up to $96\times 96$, strict $\delta = 0$) are checked `PosSemidef` inside Lean 4 (`tri13_J2_125_all_blocks_posSemidef`), giving **`e_0 >= -1121/2000 = -0.560500 J_1`** (Python establishes the Heisenberg-to-matrix correspondence). Companion `tri_13_star` points at $J_2=0$ (`-239/400`) and $J_2=0.10$ (`-1127/2000`) are Python exact-integer Cholesky checks recorded in `spin_liquid_gpu/v2/triangular_v2_certs.json` (not formalized in Lean).
   - **Tier A+ Bit-Exact `__int128` (`TriangularJ1J2Cert.lean`):** `tri_19_hex` ($D_6$, 6 blocks up to $d=15{,}414$, `0.44 GiB` packed `int32`, 41–49 bits headroom) certifies all 6 physical points across $J_2/J_1 \in \{0, 0.08, 0.10, 0.12, 0.125, 0.14\}$ plus the $J_2=7/40$ tilt, reaching **`-2667/5000 = -0.533400 J_1`** at $J_2/J_1 = 1/8$ (within `0.0208 J_1` of Iqbal et al.'s $-0.5126(5) J_1$ infinite-size VMC estimate), complemented by 21-site `tri_21_tri` (`Triangular21Cert.lean`, $d_{\max} = 117{,}572$).
2. **Parametric $N \to \infty$ Two-Sided Observable Enclosures (`ObservableEnclosure.lean`, `ObservableCert.lean`):**
   - **Tight Triangular $C_1, C_2$ Enclosures:** At $J_2/J_1 = 1/8$ and heuristic DMRG $e_{\text{UB}} = -0.5126\,J_1$, $C_1 \in [-0.19873, -0.15737]$ eliminates **95.9%** and $C_2 \in [-0.10800, +0.16747]$ eliminates **72.5%** of the exact trivial spectrum `[-0.75, +0.25]`.
   - **19-Site Kagome Proof-of-Concept Demo:** All four Kagome observables are evaluated alongside their exact trivial spectral ranges below, explicitly marking vacuous endpoints at open PR `#414827` (`-0.43433 J`) and Avon Labs' exact rational MPS bound (`-4266797/10000000 = -0.4266797 J`, Zenodo `10.5281/zenodo.25025685`).
3. **Bit-Exact $N \to \infty$ Bound on 2D Square $J_1$–$J_2$ ($J_2/J_1 = 1/2$):**
   - **`Square21Cert.lean` (`square_21_octagon`, $D_4$, 5 blocks up to $d = 88{,}116$, `int64`):** promoted to zero-float bit-exact `__int128` at **`-5087/10000 = -0.508700 J_1`**, improving on v1 `square_18` (`-0.510800 J_1`) by **`+0.002100 J_1`** in the infinite-lattice ($N \to \infty$) limit. *(Note: finite $10\times 10$ PBC `QMBCertify` at `-0.5108 J_1` [Wang et al. 2026] bounds the finite $N=100$ torus, which is a distinct physical quantity.)*
4. **Zero-Sqrt Strictly-Diagonal-Gram Dihedral + Packed `int32` `__int128` Engine (`int128_cholesky_v2.cu`, `verify_bitexact_cholesky_v2.py`):**
   - Generalizes diagonal-Gram integer projection to all 1D and 2D irreps of $D_2, D_3, D_4, D_6$ and $D_m \times \mathbb{Z}_2^{\text{flip}}$ (`non_orth_2d = 0`, $\kappa(G) \le 6$ on 2D irreps), delivering **`185×` kernel speedup** (`0.596s` on $d=23{,}224$), **`8.5×` VRAM cut** (`1.01 GiB` vs `8.6 GiB`), 4-slice 10-bit TF32 Ozaki proposals, and NVMe out-of-core scaling to **`225,757 × 225,757`** (`51` billion entries per block).
5. **Flagship 24-Site Kagome KHAF Crossing `-0.450 J` Bit-Exactly (`Kagome24Cert.lean`):**
   - **`kagome_24_d6` (`v2_rich`):** certified across all 12 $D_6 \times \mathbb{Z}_2^{\text{flip}}$ blocks (`2,704,156`-dim full $S^z = 0$ space, `sb = 13`, packed `int32`, strict $\delta = 0$, $\ge 30$-bit signed `__int128` headroom) at **`-1799/4000 = -0.449750 J`** (`+0.000250 J` past `-0.450 J` and **`+0.002130 J`** above Bright Burrow `-0.451880 J`, i.e., **`14.5×`** our v1 margin `+0.000147 J`), plus `kagome_21 + 12` (`Kagome21Cert.lean`) at **`-6769/15000 = -0.451267 J`**.

---

## 2. Pillar C Observable Enclosures vs Exact Trivial Spectral Ranges

DMRG values are **heuristic benchmarks** (not rigorous upper bounds), and a thermodynamic-limit upper bound on $e_0$ does not by itself supply the single-torus energy condition `hEnergyUB` assumed on a finite torus. Endpoints weaker than the exact operator trivial spectrum are marked `(vac.)`:

| System & Observable | Tilt $\lambda$ | Trivial Spectral Range | DMRG (heuristic) | Open PR `#414827` (`-0.43433`, unmerged) | Avon Labs MPS (`-4266797/10^7`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Triangular $J_2=1/8$: NN $C_1$ | $0 / 7/40$ | `[-0.7500, +0.2500]` | **`[-0.1987, -0.1574]`** (95.9% cut) | *(parametric in $e_{\text{UB}}$)* | *(parametric in $e_{\text{UB}}$)* |
| Triangular $J_2=1/8$: NNN $C_2$ | $0 / 7/40$ | `[-0.7500, +0.2500]` | **`[-0.1080, +0.1675]`** (72.5% cut) | *(parametric in $e_{\text{UB}}$)* | *(parametric in $e_{\text{UB}}$)* |
| Kagome 2nd-NN $C_2$ | $\pm 1/10$ | `[-0.7500, +0.2500]` | `[-0.1207, +0.1830]` | `[-0.1420, +0.2044]` | `[-0.1803, +0.2426]` |
| Kagome VBS Dimer–Dimer | $\pm 1/5$ | `[-0.1875, +0.5625]` | `[-0.1957 (vac.), +0.1977]` | `[-0.2170 (vac.), +0.2190]` | `[-0.2553 (vac.), +0.2573]` |
| Kagome Hex $\langle R_6\rangle$ | $\pm 1/20$ | `[-2.0000, +2.0000]` | `[-1.8560, +1.9080]` | `[-2.112, +2.164]` (vac.) | `[-2.571, +2.623]` (vac.) |
| Kagome 6-Body $\langle\chi_1\chi_2\rangle$ | $\pm 1/5$ | `[-0.1083, +0.1083]` | `[-0.0893, +0.0987]` | `[-0.1107, +0.1200]` (vac.) | `[-0.1489, +0.1583]` (vac.) |

---

## 3. Transparent Method-Class Comparison on 2D Kagome KHAF

We explicitly separate **Method Class I** (pure finite-cluster bounds certified in zero-float `__int128` + Lean 4 algebraic reductions) from **Method Class II** (open, unmerged commutator & conditional-entropy dual pull requests on [`lefttosolve2/open-math-agents`](https://lefttosolve.com/physics/p/kagome-heisenberg-ground-state-energy), which include floating-point error analyses without Lean 4 formalizations):

| Method Class | Source / Target | Bound ($e_0 / J$) | Exact $\mathbb{Q}$ / Notes |
| :--- | :--- | ---: | :--- |
| Class I (Cluster) | Anderson (1951) | `-0.500000` | `-1/2` (analytic) |
| Class I (Cluster) | Ours Tier A `kagome_12_star` (`KagomeCert.lean`) | `-0.464500` | `-929/2000` (36 Rumer blks PSD in Lean; Py bridge) |
| Class I (Cluster) | Misguich & Bernu (PRB 2005, fn. 29) | `-0.454976` | `-0.909952 / 2` (24-site open cluster) |
| Class I (Cluster) | Marchesi (`10.5281/zenodo.25262293`) / Avon Labs (`25025685`) | `-0.452432` / `-0.452310` | Rational cluster bounds |
| Class I (Cluster) | Bright Burrow Labs (open PR `#290556`) | `-0.451880` | `-11297/25000` (bit-exact cluster) |
| Class I (Cluster) | Ours v1 `kagome_19 + 12` (`Kagome19BitExactCert.lean`) | `-0.451733` | `-847/1875` (Lean 4 + `__int128`) |
| Class I (Cluster) | Ours v2 `kagome_21 + 12` (`Kagome21Cert.lean`) | `-0.451267` | `-6769/15000` (Lean 4 + `__int128`) |
| Class I (Cluster) | Open, unmerged cluster PRs `#236033` / `#241386` | `-0.450250` / `-0.450225` | 18-site multi-swap (no Lean 4) |
| **Class I (Cluster)** | **Ours v2 FLAGSHIP `kagome_24_d6` (`Kagome24Cert.lean`)** | **`-0.449750`** | **`-1799/4000` (`+0.002130 J` above Bright Burrow; Lean 4 + `__int128`)** |
| Class II (Commutator) | Open, unmerged PR `#300432` (`treybeathard-jpg`, +522 $[H,O_k]=0$) | `-0.449033` | Clusters + commutators (no Lean 4) |
| Class II (FP Entropy) | Open, unmerged PR `#382474` (`retiredrats`) | `-0.446080` | FP conditional-entropy dual (with FP err. analysis, no Lean) |
| Class II (FP Entropy) | Open, unmerged PR `#414826` (ours, building on `#382474`/`#359114`) | `-0.446055` | FP conditional-entropy dual (Apache-2.0 lineage, no Lean) |
| Class II (FP Entropy) | Open, unmerged PR `#417466` | `-0.4460508` | FP conditional-entropy dual (no Lean) |
| Upper (Open PR) | Open, unmerged PR `#414827` (ours, building on `#399403`/`#401942`) | `-0.43433` | Variational upper bound (unmerged) |
| Upper (Certified) | Avon Labs MPS (`10.5281/zenodo.25025685`) | `-0.4266797` | Exact rational `-4266797/10000000` |
| Upper (Heuristic) | Yan–Huse–White / Depenbrock DMRG | `~ -0.43865` | Heuristic variational estimate (not a rigorous upper bound) |

---

## 4. Surgical Lean 4.36.0 Trusted Computing Base (TCB) & Axiom Audit

- **Build:** `lake build MaxwellLean` on standalone upstream Mathlib `v4.36.0` (18 SpinLiquid modules, **0 errors**, **0 `sorry`**, **0 `native_decide`**, **0 custom axioms**).
- **v2 Mechanical Axiom Audit (`scripts/audit_spinliquid_axioms.lean`):** **64 top-level / 100 total v2 theorems**:
  - **8** zero-axiom (`∅`) theorems (all 7 sector-dimension completeness theorems + `tri13_J2_125_zeroSum_exact`)
  - **20** `[propext]`-only sparse cleared-integer `*_zeroSum_exact` proofs
  - **36** standard `[propext, Classical.choice, Quot.sound]` theorems (abstract Bravais tiling & observable-enclosure reductions, frustration-free gap lemmas, rational comparison identities, and `tri13_J2_125_all_blocks_posSemidef`)
- **Exact Boundary Between Lean 4 and External Code:**
  - **Checked inside Lean 4.36.0:** (a) exact sector-dimension completeness (`∅`), (b) cleared-integer `CInt * xInt = bInt` (`∅` or `[propext]`), (c) for Tier A (`Triangular13Cert.lean` at $J_2=1/8$, plus v1 `KagomeCert`/`SquareJ1J2Cert`), positive-semidefiniteness of all 36 / 36 / 25 exported integer Rumer block matrices (`by decide`, strict $\delta=0$), and (d) the abstract Bravais tiling and observable-enclosure reductions taking **abstract** matrix hypotheses `hLoc` and `hDecomp`/`hZeroSum`.
  - **Established externally in Python:** The correspondence between the concrete spin-$1/2$ Heisenberg Hamiltonian and those exported integer matrices (`CInt`, `bInt`, and block matrices) is established in Python and audited via $2^{12}$ exact diagonalization (`validate_gate0_v2.py`) and exact-`Fraction` $L \in \{6, 8, 12\}$ periodic torus tilings across all Wave 1, Pillar C, and Wave 2 targets (`audit_wave2_cpu.py`).
  - **Certified externally in zero-float `__int128` CUDA + Python `int`:** For Tier A+, local positivity `hLoc` is verified by `int128_cholesky_v2.cu` (strict $\delta=0$, $\ge 30$-bit headroom, zero Krylov/FP trust) cross-checked on `min_margin_row` + random rows in pure-Python `int`, with every 64-char `sha256_A_csr` and `sha256_L_packed` digest locked in JSON and Lean.
  - **Standalone `FrustrationFreeGap.lean`:** scoped strictly to frustration-free parent Hamiltonians (Knabe / Gosset–Mozgunov) only; never applied to frustrated spin liquids.

---

## 5. CPU Verification Suite & GPU Re-Certification Scope

On an ordinary Linux/macOS CPU machine (using the standalone `lakefile.toml` pinned to upstream Mathlib `v4.36.0` by git):

```bash
# 1. Install Python dependencies (numpy, scipy, numba)
pip install -r requirements.txt

# 2. Fetch prebuilt Mathlib oleans (avoids compiling Mathlib from scratch)
lake exe cache get

# 3. Run the CPU verification suite
bash release/verify_all.sh
```

`release/verify_all.sh` verifies on CPU:
1. `lake build MaxwellLean` + static forbidden-token scan (`sorry`, `axiom`, `native_decide`, `admit`, `unsafe`)
2. `lake env lean scripts/audit_spinliquid_axioms.lean` (all 64 top-level v2 theorems)
3. `spin_liquid_gpu/audit_wave2_cpu.py`: exact-`Fraction` $C\hat{x} = b$ and $L = 6, 8, 12$ periodic torus tilings for **all** Wave 1 (`tri_13_star`, all 7 `tri_19_hex` points), Pillar C (all 8 tilted Kagome Hamiltonians + small-support ED trivial spectra + Avon/PR/DMRG enclosures), and Wave 2 targets, plus bit-for-bit JSON $\leftrightarrow$ Lean $\leftrightarrow$ report SHA-256 parity
4. `spin_liquid_gpu/validate_gate0_v2.py --cpu-only` (exact Pauli `chiral2`, exact $S^z$ ED spectrum match across $D_4, D_6, D_6 \times \mathbb{Z}_2^{\text{flip}}$, and `kagome_21_trihex` $D_3$ basis audit)

**Explicit GPU limitation:** `verify_all.sh` does **not** re-run Tier A+ `__int128` Cholesky positivity on large clusters (block dimensions up to $d = 225{,}757$), because raw multi-hundred-GB packed `L` factors are not stored in Git. Re-generating and re-verifying those `L` factors requires an NVIDIA GPU (`spin_liquid_gpu/run_wave2_certify.py`).

To stage a clean standalone public release directory from a development checkout:
```bash
bash release/stage_public_release.sh /path/to/staging_dir
```

---

## 6. Licenses & Citation

- **Code** (`MaxwellLean/`, `spin_liquid_gpu/`, `scripts/`, `release/verify_all.sh`): [Apache License 2.0](LICENSE) (`LICENSE-APACHE`).
- **Paper, Reports & Certificate Datasets** (`paper/`, `spin_liquid_gpu/v2/*.json`, `release/ZENODO_MANIFEST.json`): [CC BY 4.0](LICENSE-CC-BY-4.0).
- See [`CITATION.cff`](CITATION.cff) for BibTeX / CFF citation metadata (`version: 2.0.0`).
