"""Recompute native spatial refinement, independent references and fixed-basis budgets."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gaussian_dynamics.v308_benchmark import run_v308_campaign


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/v0308_soc_spatial_evidence.json")
    parser.add_argument("--workers", type=int, default=2, help="number of independent trajectory workers")
    parser.add_argument("--trace-directory", type=Path, help="optional new or empty directory for full replay receipts")
    args = parser.parse_args()
    if args.trace_directory and args.trace_directory.exists() and any(args.trace_directory.iterdir()):
        parser.error("use a new or empty trace directory")
    dirty = subprocess.check_output(
        ["git", "status", "--porcelain", "--", "gaussian_dynamics", "examples", "pyproject.toml"],
        cwd=ROOT, text=True,
    )
    if dirty:
        parser.error("commit the implementation before recording generation provenance")
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    evidence = run_v308_campaign(generation_commit=commit, workers=args.workers,
                                trace_directory=args.trace_directory)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(evidence, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n")
    print(json.dumps({k: evidence[k] for k in ("measurements", "gates", "passed")}, indent=2))
    return 0 if evidence["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
