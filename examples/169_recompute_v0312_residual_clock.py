"""Run and replay adaptive seven-packet SOC growth or rescore stored endpoints."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gaussian_dynamics.v312_benchmark import SCHEMA, report_v312, run_v312_campaign


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, default=ROOT / "results/local-v0312.json")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--trace-directory", type=Path, help="new or empty directory for full clock receipts")
    mode.add_argument("--rescore", type=Path, help="use stored rows without trajectory replay")
    args = parser.parse_args()
    controls = [ROOT / "results" / name for name in
                ("v0309_moving_soc_evidence.json", "v0311_birth_order_evidence.json")]
    for path in controls:
        if not path.is_file():
            parser.error(f"missing control {path}")
        if args.output.resolve() == path.resolve():
            parser.error("choose an output separate from the controls")
    old, prior = (json.loads(p.read_text())["rows"] for p in controls)
    if args.rescore is None:
        report = run_v312_campaign(old, prior, workers=args.workers, trace_directory=args.trace_directory)
    else:
        if args.output.resolve() == args.rescore.resolve():
            parser.error("choose a different output from the rescore input")
        evidence = json.loads(args.rescore.read_text())
        if evidence.get("schema") != SCHEMA:
            parser.error("expected v0.30.12 residual clock evidence")
        report = report_v312(evidence["rows"], old, prior)
        # Rescoring reuses the archived replay declarations and original runtime.
        report["rescore_runtime"] = report["runtime"]
        report["runtime"] = evidence["runtime"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n")
    print(json.dumps(dict(passed=report["passed"], checks=len(report["gates"]),
                          failed=[k for k, ok in report["gates"].items() if not ok]), indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
