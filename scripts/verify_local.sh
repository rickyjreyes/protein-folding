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
  command -v lake >/dev/null || { echo "BLOCKED: Lean/Lake not on PATH. Install elan, then run the pinned project." >&2; exit 1; }
  if grep -REn '(^|[[:space:]])(sorry|admit|axiom)([[:space:]]|$)' lean/ProteinProofs; then
    echo "BLOCKED: unreviewed Lean axiom/placeholder" >&2; exit 1
  fi
  (
    cd lean
    lake build
    cat > /tmp/protein-audit-local.lean <<'LEAN'
import ProteinProofs
#print axioms ProteinProofs.TopologyFlowStationarity.evolveN_eq_self
#print axioms ProteinProofs.TurningClosureFixtures.square_closes_in_dim_three_and_four
#print axioms ProteinProofs.DihedralSymmetry.dihedralAngle_reflection
LEAN
    lake env lean /tmp/protein-audit-local.lean
  )
fi
echo "PASS: local requested regression and proof commands, no hosted CI used."
