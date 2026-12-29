"""Recompute and replay matched moving-SOC packet budgets and guarded removals."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gaussian_dynamics.v309_benchmark import run_v309_campaign


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/local-v0309.json")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--trace-directory", type=Path, help="new or empty directory for full receipts")
    args = parser.parse_args()
    report = run_v309_campaign(workers=args.workers, trace_directory=args.trace_directory)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n")
    print(json.dumps(report["gates"], indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
