"""Simulate and replay finite-horizon spawning, or rescore stored physical states."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gaussian_dynamics.v314_benchmark import SCHEMA, report_v314, run_v314_campaign, verify_traces_v314


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, default=ROOT / "results/local-v0314.json")
    parser.add_argument("--rescore", type=Path, help="reconstruct scores without propagating")
    parser.add_argument("--trace-directory", type=Path,
                        help="new or empty for simulation, existing raw traces for offline checks")
    args = parser.parse_args()
    archives = [ROOT / "results" / name for name in ("v0313_joint_evidence.json",
                                                    "v0312_residual_clock_evidence.json")]
    protected = [*archives, ROOT / "results/v0314_horizon_evidence.json", args.rescore]
    if args.output.resolve() in {p.resolve() for p in protected if p}:
        parser.error("write the report separately from the evidence")
    if args.trace_directory and args.output.resolve().is_relative_to(args.trace_directory.resolve()):
        parser.error("write the report outside the trace directory")
    prior = [json.loads(f.read_text())["rows"] for f in archives]
    if args.rescore is None:
        report = run_v314_campaign(*prior, workers=args.workers, trace_directory=args.trace_directory)
    else:
        stored = json.loads(args.rescore.read_text())
        if stored.get("schema") != SCHEMA or not stored.get("sensitivity"):
            parser.error("expected complete v0.30.14 evidence")
        report = report_v314(stored["rows"], *prior, stored["sensitivity"]["rows"])
        report["rescore_runtime"] = report["runtime"]
        report["runtime"] = stored["runtime"]
        if args.trace_directory:
            print("Verified traces", verify_traces_v314(report, args.trace_directory))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n")
    print(json.dumps(dict(passed=report["passed"], checks=len(report["gates"]),
                          failed=[k for k, ok in report["gates"].items() if not ok]), indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
