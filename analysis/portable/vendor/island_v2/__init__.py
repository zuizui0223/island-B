"""B-local compatibility namespace; historical geometry modules are code-only."""
from pathlib import Path

# Preserve the exact old matcher path required by the frozen status scripts.
_historical = Path(__file__).resolve().parents[3] / "legacy/work/historical/src/island_v2"
__path__.append(str(_historical))
