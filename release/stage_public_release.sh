#!/usr/bin/env bash
# Explicit allow-list staging script for the standalone public Spin-Liquid v2.0.0 repository.
#
# Usage:
#   bash release/stage_public_release.sh <dest_dir>
#
# Produces a clean, portable standalone tree that:
#   - Uses standalone Mathlib v4.36.0 lakefile.toml + lake-manifest.json (zero local paths, no Physlib)
#   - Promotes release/README_PUBLIC.md -> README.md and release/MaxwellLean.lean -> MaxwellLean.lean
#   - Includes only allow-listed Lean, Python, CUDA, paper, showcase, and release files
#   - Excludes showcase/OUTREACH_PLAIN_TEXT.txt, internal WAVE*_REPORT.md dev logs, legacy run_*smash.py,
#     WAVE2_WORLD_RECORD_REPORT.md, compiled .so binaries, and any non-release scratch files.

set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: bash release/stage_public_release.sh <dest_dir>" >&2
  exit 1
fi

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$(mkdir -p "$1" && cd "$1" && pwd)"

if [[ "$DEST" == "$REPO_ROOT" ]]; then
  echo "ERROR: Destination directory must not be the source repository root." >&2
  exit 1
fi

echo "Staging standalone Spin-Liquid v2.0.0 public release into: $DEST"

# Clean destination subdirectories if re-staging into an existing staging dir
rm -rf "$DEST/MaxwellLean" "$DEST/scripts" "$DEST/spin_liquid_gpu" "$DEST/paper" "$DEST/showcase" "$DEST/release"
mkdir -p "$DEST/MaxwellLean/SpinLiquid" "$DEST/scripts" "$DEST/spin_liquid_gpu/v2" "$DEST/paper/figures" "$DEST/showcase" "$DEST/release"

# 1. Top-level standalone metadata & portable Lean 4.36.0 build files
cp "$REPO_ROOT/release/README_PUBLIC.md"     "$DEST/README.md"
cp "$REPO_ROOT/release/lakefile.toml"        "$DEST/lakefile.toml"
cp "$REPO_ROOT/release/lake-manifest.json"   "$DEST/lake-manifest.json"
cp "$REPO_ROOT/release/MaxwellLean.lean"     "$DEST/MaxwellLean.lean"
cp "$REPO_ROOT/lean-toolchain"               "$DEST/lean-toolchain"
cp "$REPO_ROOT/LICENSE"                      "$DEST/LICENSE"
cp "$REPO_ROOT/LICENSE-APACHE"               "$DEST/LICENSE-APACHE"
cp "$REPO_ROOT/LICENSE-CC-BY-4.0"            "$DEST/LICENSE-CC-BY-4.0"
cp "$REPO_ROOT/CITATION.cff"                 "$DEST/CITATION.cff"
cp "$REPO_ROOT/requirements.txt"             "$DEST/requirements.txt"
cp "$REPO_ROOT/.gitignore"                   "$DEST/.gitignore"

# 2. Lean 4 SpinLiquid library (all 18 modules + umbrella module; zero Physlib imports)
cp "$REPO_ROOT/MaxwellLean/SpinLiquid.lean" "$DEST/MaxwellLean/SpinLiquid.lean"
cp "$REPO_ROOT/MaxwellLean/SpinLiquid/"*.lean "$DEST/MaxwellLean/SpinLiquid/"

# 3. Axiom audit script
cp "$REPO_ROOT/scripts/audit_spinliquid_axioms.lean" "$DEST/scripts/audit_spinliquid_axioms.lean"

# 4. Allow-listed Python / CUDA verifiers & v2 certificate JSONs (NO legacy smash/world-record scripts or .so binaries)
PY_ALLOW=(
  "__init__.py"
  "audit_wave2_cpu.py"
  "bundle_solver.py"
  "certify.py"
  "cuda_engine.py"
  "export_lean.py"
  "export_v2_lean.py"
  "int128_cholesky_check.cu"
  "int128_cholesky_v2.cu"
  "lattices.py"
  "rumer.py"
  "run_kagome_v2_prep.py"
  "run_pillar_c_observables.py"
  "run_triangular_v2.py"
  "run_wave2_certify.py"
  "spin_kernels.cu"
  "torus_verify.py"
  "validate_gate0.py"
  "validate_gate0_v2.py"
  "verify_bitexact_cholesky.py"
  "verify_bitexact_cholesky_v2.py"
)
for f in "${PY_ALLOW[@]}"; do
  cp "$REPO_ROOT/spin_liquid_gpu/$f" "$DEST/spin_liquid_gpu/$f"
done

JSON_ALLOW=(
  "bitexact_v2_report.json"
  "pillar_c_observables.json"
  "triangular_v2_certs.json"
  "wave2_ready_configs.json"
)
for f in "${JSON_ALLOW[@]}"; do
  cp "$REPO_ROOT/spin_liquid_gpu/v2/$f" "$DEST/spin_liquid_gpu/v2/$f"
done

# 5. Paper sources, figures, compiled PDF, and arXiv tarball
for f in main.typ main.tex main.bbl references.bib generate_figures.py spin_liquid_certified_bounds.pdf arxiv_source.tar.gz; do
  cp "$REPO_ROOT/paper/$f" "$DEST/paper/$f"
done
cp "$REPO_ROOT/paper/figures/"*.{pdf,svg,png} "$DEST/paper/figures/"

# 6. Static showcase site (EXPLICITLY EXCLUDES showcase/OUTREACH_PLAIN_TEXT.txt)
for f in index.html app.js styles.css spin_liquid_certified_bounds.pdf; do
  cp "$REPO_ROOT/showcase/$f" "$DEST/showcase/$f"
done

# 7. Release metadata & verification scripts
for f in LICENSE-APACHE LICENSE-CC-BY-4.0 MaxwellLean.lean README_PUBLIC.md SHA256SUMS.txt ZENODO_MANIFEST.json ZENODO_METADATA.json lake-manifest.json lakefile.toml stage_public_release.sh verify_all.sh; do
  cp "$REPO_ROOT/release/$f" "$DEST/release/$f"
done
chmod +x "$DEST/release/verify_all.sh" "$DEST/release/stage_public_release.sh"

# 8. Post-stage hygiene assertions
echo "Running post-stage hygiene checks..."
if [[ -e "$DEST/showcase/OUTREACH_PLAIN_TEXT.txt" ]]; then
  echo "ERROR: Private outreach file leaked into staged release!" >&2
  exit 1
fi
if find "$DEST" -iname "*smash*" -o -iname "*WORLD_RECORD_REPORT*" -o -iname "WAVE*_REPORT.md" | grep -q .; then
  echo "ERROR: Legacy smash, world-record, or internal WAVE*_REPORT.md dev log leaked into staged release!" >&2
  exit 1
fi
FORBIDDEN_HOME="/home/""kit"
if grep -rnI "$FORBIDDEN_HOME" "$DEST" >/dev/null 2>&1; then
  echo "ERROR: Hardcoded local user-home path detected in staged release:" >&2
  grep -rnI "$FORBIDDEN_HOME" "$DEST" >&2
  exit 1
fi
if grep -rnI "Physlib" "$DEST/lakefile.toml" "$DEST/lake-manifest.json" "$DEST/MaxwellLean.lean" >/dev/null 2>&1; then
  echo "ERROR: Unexpected Physlib reference in standalone Lean configuration!" >&2
  exit 1
fi

echo "PASS: Standalone public release staged cleanly at $DEST (0 local-home paths, 0 private files, 0 legacy scratch)."
