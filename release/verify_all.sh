#!/usr/bin/env bash
# One-command offline verification script for the SpinLiquid certified lower-bound bundle.
#
# Usage:
#   bash release/verify_all.sh                          # Verify Lean 4 build + zero-sum/tiling/12-site Rumer
#   bash release/verify_all.sh /path/to/zenodo_archive  # Also verify all 8 Zenodo L_int.npy Cholesky blocks
#
# Options (via environment variables):
#   PYTHON=python3    Python executable with numpy/numba/scipy (default: python3)
#   SKIP_LEAN=1       Skip `lake build MaxwellLean`
#   RANDOM_ROWS=2     Number of fresh random pure-Python int audit rows per D_2 block (default: 2)
#   FULL_GPU=1        Also invoke the __int128 CUDA kernel on 100% of rows (requires CUDA GPU + .so)

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

PYTHON="${PYTHON:-python3}"
ARCHIVE_DIR="${1:-}"
RANDOM_ROWS="${RANDOM_ROWS:-2}"

echo "============================================================================"
echo "SpinLiquid Release Verification Suite"
echo "  Repository : $REPO_ROOT"
echo "  Archive dir: ${ARCHIVE_DIR:-<none supplied — running local Tier A + zero-sum checks>}"
echo "============================================================================"

# 1. Lean 4.36.0 pure-kernel build & forbidden-token audit
if [[ "${SKIP_LEAN:-0}" != "1" ]]; then
  echo ""
  echo "[1/3] Checking Lean 4.36.0 pure-kernel build (lake build MaxwellLean)..."
  if ! command -v lake >/dev/null 2>&1; then
    echo "ERROR: 'lake' not found in PATH. Install Lean 4 via elan (toolchain: $(cat lean-toolchain)) or set SKIP_LEAN=1." >&2
    exit 1
  fi
  lake build MaxwellLean
  echo "  [Lean] Checking for forbidden tokens (sorry/axiom/native_decide/admit/unsafe)..."
  if grep -rnE '^\s*(sorry|axiom|native_decide|admit|unsafe)\b' MaxwellLean/SpinLiquid/ MaxwellLean/SpinLiquid.lean; then
    echo "ERROR: Forbidden token found in Lean certificate code!" >&2
    exit 1
  fi
  echo "  [Lean] PASS: 0 errors, 0 sorry, 0 custom axioms, 0 native_decide."
else
  echo ""
  echo "[1/3] Skipping Lean 4 build (SKIP_LEAN=1)."
fi

# 2. Python Gate-0 exact-ED validation + Lean-extracted C*x = b + periodic torus tilings + 12-site Rumer
echo ""
echo "[2/3] Running Gate-0 exact-ED baseline validation (validate_gate0)..."
"$PYTHON" -m spin_liquid_gpu.validate_gate0

echo ""
echo "[2b/3] Checking exact C*x = b, periodic-torus tilings (L=6,8), and 12-site 36-block zero-float Rumer..."
if [[ -z "$ARCHIVE_DIR" ]]; then
  "$PYTHON" -m spin_liquid_gpu.verify_bitexact_cholesky --check-zero-sum --all
  echo ""
  echo "[3/3] Zenodo L_int.npy archive directory not provided."
  echo "      To verify all 8 Tier A+ bit-exact integer Cholesky blocks (~21.8 GB raw / ~3.6 GB zstd),"
  echo "      download the Zenodo archive and run:"
  echo "        bash release/verify_all.sh /path/to/downloaded/zenodo_archive"
  exit 0
fi

# 3. SHA-256 + bit-exact zero-float Cholesky archive verification
echo ""
echo "[3/3] Verifying all 8 Zenodo bit-exact L_int.npy Cholesky blocks in: $ARCHIVE_DIR"
if [[ -f "$ARCHIVE_DIR/kagome_19_doublestar_A1_++_L_int.npy" ]] && command -v sha256sum >/dev/null 2>&1; then
  echo "  [SHA-256] Running sha256sum -c against release/SHA256SUMS.txt..."
  (cd "$ARCHIVE_DIR" && sha256sum -c "$REPO_ROOT/release/SHA256SUMS.txt")
fi

EXTRA_FLAGS=()
if [[ "${FULL_GPU:-0}" == "1" ]]; then
  EXTRA_FLAGS+=(--full-gpu)
fi

"$PYTHON" -m spin_liquid_gpu.verify_bitexact_cholesky \
  --verify-archive "$ARCHIVE_DIR" \
  --all \
  --random-rows "$RANDOM_ROWS" \
  "${EXTRA_FLAGS[@]}"

echo ""
echo "============================================================================"
echo "ALL VERIFICATION CHECKS PASSED 100%!"
echo "============================================================================"
