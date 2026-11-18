#!/usr/bin/env bash
# Strict local proof and regression checks. Never runs GitHub Actions.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
mode="${1:---all}"
case "$mode" in
  --all|--python-only|--lean-only) ;;
  *) echo "Usage: bash scripts/verify_local.sh [--all|--python-only|--lean-only]" >&2; exit 2 ;;
esac
# Windows Git Bash may expose Python as python or py -3.
if ! command -v python3 >/dev/null 2>&1 || ! python3 -c 'import sys' >/dev/null 2>&1; then
  mkdir -p .local-verification/bin
  if command -v python >/dev/null 2>&1 && python -c 'import sys' >/dev/null 2>&1; then
    printf '#!/usr/bin/env bash\nexec python "$@"\n' > .local-verification/bin/python3
  elif command -v py >/dev/null 2>&1 && py -3 -c 'import sys' >/dev/null 2>&1; then
    printf '#!/usr/bin/env bash\nexec py -3 "$@"\n' > .local-verification/bin/python3
  else
    echo "BLOCKED: Python 3 is missing" >&2; exit 1
  fi
  chmod +x .local-verification/bin/python3
  export PATH="$ROOT/.local-verification/bin:$PATH"
fi
python3 --version
echo "Local verification for rickyjreyes/protein-folding at $(git rev-parse HEAD 2>/dev/null || echo untracked)"
if [[ "$mode" != --lean-only ]]; then
  python3 -m unittest discover -s tests -p 'test_*.py' -v
fi
if [[ "$mode" != --python-only ]]; then
  # Git Bash can have elan installed without $HOME/.elan/bin on PATH.
  export PATH="$HOME/.elan/bin:$PATH"
  for executable in lean lake; do
    if ! command -v "$executable" >/dev/null 2>&1; then
      echo "BLOCKED: $executable is missing; install elan and use the pinned lean/lean-toolchain." >&2
      exit 1
    fi
  done
  # Resolve tool versions from the project-pinned lean/lean-toolchain.
  (
    cd lean
    lean --version
    lake --version
  )
  if grep -REn '(^|[[:space:]])(sorry|admit|axiom)([[:space:]]|$)' lean/ProteinProofs; then
    echo "BLOCKED: unreviewed Lean axiom/placeholder" >&2; exit 1
  fi
  (
    cd lean
    mkdir -p ../.local-verification
    lake build
    cat > /tmp/protein-audit-local.lean <<'LEAN'
import ProteinProofs
#print axioms ProteinProofs.RigidTranslationNullDerivative.centeredBulkDifference_zero
#print axioms ProteinProofs.TopologyFlowStationarity.evolveN_eq_self
#print axioms ProteinProofs.TopologyFlowStationarity.vertexDifference_pos
#print axioms ProteinProofs.DimensionalTransportCounterexample.turningScore_embedding
#print axioms ProteinProofs.TurningClosureFixtures.square_closes_in_dim_three_and_four
#print axioms ProteinProofs.TurningClosureFixtures.source_tolerance_asymmetry_dimensional
#print axioms ProteinProofs.TurningClosureFixtures.unsigned_sum_does_not_determine_rotation
#print axioms ProteinProofs.DihedralSymmetry.dihedralXY_orth
#print axioms ProteinProofs.DihedralSymmetry.dihedralAngle_reflection
#print axioms ProteinProofs.DihedralSymmetry.approach_plus
#print axioms ProteinProofs.DihedralSymmetry.approach_minus
#print axioms ProteinProofs.DihedralSymmetry.uChain_window_passes_but_open
LEAN
    lake env lean /tmp/protein-audit-local.lean | tee ../.local-verification/protein-axioms-local.out
    python3 - <<'PY'
import re
from pathlib import Path
output = Path('../.local-verification/protein-axioms-local.out').read_text(encoding='utf-8')
allowed = {'propext', 'Classical.choice', 'Quot.sound'}
blocks = re.findall(r"depends on axioms: \[([^\]]*)\]", output, re.S)
bad = [a for b in blocks for a in (x.strip() for x in b.split(',')) if a and a not in allowed]
if len(blocks) != 12 or bad or 'sorryAx' in output:
    raise SystemExit(f'axiom audit failed: {len(blocks)} reports, unexpected axioms={bad}')
print(f'{len(blocks)} declarations audited: standard axioms only')
PY
  )
fi
echo "PASS: local requested regression and proof commands, no hosted CI used."
