"""Simulate and replay first-birth forecasting, or rescore stored physical states."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gaussian_dynamics.v316_benchmark import SCHEMA, report_v316, run_v316_campaign, verify_traces_v316
from gaussian_dynamics.v316_traces import verify_controls_v316, verify_pairs_v316


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, default=ROOT / "results/local-v0316.json")
    parser.add_argument("--rescore", type=Path, help="reconstruct scores without propagating")
    parser.add_argument("--trace-directory", type=Path,
                        help="new or empty for simulation, existing raw traces for offline checks")
    parser.add_argument("--archive-trace-directory", type=Path,
                        help="all 180 earlier control traces for rescoring and live-path comparisons")
    args = parser.parse_args()
    if args.archive_trace_directory and not (args.trace_directory and args.rescore):
        parser.error("--archive-trace-directory requires --trace-directory and --rescore")
    archives = [ROOT / "results" / name for name in ("v0315_margin_evidence.json",
                                                    "v0314_horizon_evidence.json",
                                                    "v0313_joint_evidence.json",
                                                    "v0312_residual_clock_evidence.json")]
    protected = [*archives, ROOT / "results/v0316_first_evidence.json", args.rescore]
    output = args.output.resolve()
    if any(output == p.resolve() or (output.exists() and p.exists() and output.samefile(p))
           for p in protected if p is not None):
        parser.error("write the report separately from the evidence")
    for directory in (args.trace_directory, args.archive_trace_directory):
        if not directory:
            continue
        traces = directory.resolve()
        if (output.is_relative_to(traces)
                or (output.exists() and any(output.samefile(p) for p in traces.glob("*.json")))):
            parser.error("write the report outside the trace directory")
    prior = [json.loads(f.read_text())["rows"] for f in archives]
    if args.rescore is None:
        report = run_v316_campaign(*prior, workers=args.workers, trace_directory=args.trace_directory)
    else:
        stored = json.loads(args.rescore.read_text())
        if (not isinstance(stored, dict) or stored.get("schema") != SCHEMA
                or not isinstance(stored.get("rows"), list) or not isinstance(stored.get("runtime"), dict)):
            parser.error("expected complete v0.30.16 evidence")
        report = report_v316(stored["rows"], *prior)
        report["rescore_runtime"] = report["runtime"]
        report["runtime"] = stored["runtime"]
        if args.trace_directory:
            print("Verified traces", verify_traces_v316(report, args.trace_directory))
        if args.archive_trace_directory:
            print("Verified archived traces", verify_controls_v316(args.archive_trace_directory, *prior))
            print("Verified pairs", verify_pairs_v316(report, args.trace_directory, args.archive_trace_directory))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n")
    print(json.dumps(dict(passed=report["passed"], checks=len(report["gates"]),
                          failed=[k for k, ok in report["gates"].items() if not ok]), indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
