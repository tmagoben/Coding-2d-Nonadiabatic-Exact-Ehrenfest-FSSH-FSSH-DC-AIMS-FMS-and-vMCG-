"""Reproduce the matched SOC controls, replay each attempt and score complete arms."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gaussian_dynamics.v310_benchmark import run_v310_campaign


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--trace-directory", type=Path, help="new or empty directory for full receipts")
    parser.add_argument("--output", type=Path, default=ROOT / "results/local-v0310.json")
    args = parser.parse_args()
    report = run_v310_campaign(workers=args.workers, trace_directory=args.trace_directory)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n")
    print(json.dumps({k: report[k] for k in ("completed", "blocked", "gates", "passed")}, indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
