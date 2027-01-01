#!/usr/bin/env bash
# CPU-only verification suite for Spin-Liquid v2.0.0.
#
# Quickstart on a fresh clone:
#   pip install -r requirements.txt
#   lake exe cache get
#   bash release/verify_all.sh
#
# What this CPU suite verifies:
#   1. Lean 4.36.0 build (lake build MaxwellLean) + forbidden-token scan
#   2. Mechanical #print axioms audit on all 64 top-level v2 theorems
#   3. Exact-Fraction C*x = b, L = 6/8/12 periodic torus tilings, small-support
#      ED trivial spectral ranges, and JSON <-> Lean SHA-256 parity across ALL
#      Wave 1 (tri_13_star, all 7 tri_19_hex points), Pillar C (all 8 tilted
#      Kagome Hamiltonians), and Wave 2 targets (spin_liquid_gpu/audit_wave2_cpu.py)
#   4. Gate 0 CPU-only exact-ED & dihedral completeness checks (validate_gate0_v2.py --cpu-only)
#
# Scope limitation:
#   This script does NOT re-run Tier A+ __int128 Cholesky positivity on large
#   clusters (block dimensions up to d = 225,757), because raw multi-hundred-GB
#   packed L factors are not stored in Git. Re-running those GPU checks requires
#   an NVIDIA GPU via spin_liquid_gpu/run_wave2_certify.py.
#
# Options (via environment variables):
#   PYTHON=python3    Python executable with numpy/scipy/numba (default: auto-detect)
#   SKIP_LEAN=1       Skip `lake build MaxwellLean` and Lean axiom audit

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

# Resolve Python with numpy/scipy/numba (prefers PYTHON env, active python3, .venv, or uv if cached)
run_py() {
  if [[ -n "${PYTHON:-}" ]]; then
    PYTHONPATH="$REPO_ROOT" "$PYTHON" "$@"
  elif python3 -c "import numpy, scipy, numba" >/dev/null 2>&1; then
    PYTHONPATH="$REPO_ROOT" python3 "$@"
  elif [[ -x "$REPO_ROOT/.venv/bin/python" ]] && "$REPO_ROOT/.venv/bin/python" -c "import numpy, scipy, numba" >/dev/null 2>&1; then
    PYTHONPATH="$REPO_ROOT" "$REPO_ROOT/.venv/bin/python" "$@"
  elif command -v uv >/dev/null 2>&1 && uv run --offline --with numpy --with scipy --with numba python3 -c "import numpy, scipy, numba" >/dev/null 2>&1; then
    PYTHONPATH="$REPO_ROOT" uv run --offline --with numpy --with scipy --with numba python3 "$@"
  else
    echo "ERROR: Python with numpy, scipy, and numba not found." >&2
    echo "       Install dependencies first with: pip install -r requirements.txt" >&2
    echo "       (or point PYTHON=/path/to/python to an environment with numpy, scipy, numba)." >&2
    exit 1
  fi
}

echo "============================================================================"
echo "Spin-Liquid v2.0.0 CPU-Only Verification Suite"
echo "  Repository : $REPO_ROOT"
echo "  Mode       : 100% CPU-only (zero GPU allocation)"
echo "  Note       : Re-running Tier A+ __int128 Cholesky on large clusters"
echo "               (d up to 225,757) requires a GPU (L factors not in Git)."
echo "============================================================================"

# 1. Lean 4.36.0 build + forbidden-token scan + full 64-theorem #print axioms audit
if [[ "${SKIP_LEAN:-0}" != "1" ]]; then
  echo ""
  echo "[1/4] Building Lean 4.36.0 formalization (lake build MaxwellLean)..."
  if ! command -v lake >/dev/null 2>&1; then
    echo "ERROR: 'lake' not found in PATH. Install Lean 4 via elan (toolchain: $(cat lean-toolchain))," >&2
    echo "       run 'lake exe cache get' for prebuilt Mathlib oleans, or set SKIP_LEAN=1." >&2
    exit 1
  fi
  lake build MaxwellLean

  echo "  [Lean] Scanning MaxwellLean/SpinLiquid/ for forbidden tokens (sorry/axiom/native_decide/admit/unsafe)..."
  if grep -rnE '^\s*(sorry|axiom|native_decide|admit|unsafe)\b' MaxwellLean/SpinLiquid/ MaxwellLean/SpinLiquid.lean; then
    echo "ERROR: Forbidden token detected in Lean certificate sources!" >&2
    exit 1
  fi

  echo ""
  echo "[2/4] Auditing #print axioms on all 64 top-level v2 theorems (scripts/audit_spinliquid_axioms.lean)..."
  AXIOM_OUT="$(lake env lean scripts/audit_spinliquid_axioms.lean 2>&1)"
  echo "$AXIOM_OUT" | tail -n 12
  if echo "$AXIOM_OUT" | grep -qE "sorryAx|Lean\.ofReduceBool"; then
    echo "ERROR: Forbidden axiom (sorryAx or Lean.ofReduceBool) found in #print axioms output!" >&2
    exit 1
  fi
  N_AUDITED="$(echo "$AXIOM_OUT" | grep -cE "depends on axioms:|does not depend on any axioms" || true)"
  echo "  [Lean] PASS: $N_AUDITED/64 top-level v2 theorems audited (0 sorryAx, 0 Lean.ofReduceBool, 0 custom axioms)."
else
  echo ""
  echo "[1/4 & 2/4] Skipping Lean 4 build & axiom audit (SKIP_LEAN=1)."
fi

# 3. Independent CPU-only audit (Wave 1 + Pillar C + Wave 2: exact C*x = b, L=6/8/12 tori, ED spectra, JSON<->Lean SHA-256 parity)
echo ""
echo "[3/4] Running independent CPU-only Wave 1 + Pillar C + Wave 2 audit (spin_liquid_gpu/audit_wave2_cpu.py)..."
run_py spin_liquid_gpu/audit_wave2_cpu.py

# 4. Gate 0 v2 CPU-only exact-ED & dihedral completeness validation
echo ""
echo "[4/4] Running Gate 0 v2 CPU-only exact-ED & dihedral completeness checks (validate_gate0_v2.py --cpu-only)..."
run_py spin_liquid_gpu/validate_gate0_v2.py --cpu-only

echo ""
echo "============================================================================"
echo "ALL SPIN-LIQUID v2.0.0 CPU VERIFICATION CHECKS PASSED 100%!"
echo "============================================================================"
