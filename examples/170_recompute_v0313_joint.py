"""Run and replay the seven-packet study, or rescore saved trajectories."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gaussian_dynamics.v313_benchmark import SCHEMA, report_v313, run_v313_campaign
from gaussian_dynamics.v313_examples import write_candidate_audit_v313


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, default=ROOT / "results/local-v0313.json")
    parser.add_argument("--rescore", type=Path, help="stored evidence, without trajectory replay")
    parser.add_argument("--trace-directory", type=Path,
                        help="new or empty directory for simulation, existing traces for rescore")
    parser.add_argument("--candidates", type=Path, help="new JSONL file, requires --trace-directory")
    args = parser.parse_args()
    control = ROOT / "results/v0312_residual_clock_evidence.json"
    if not control.is_file():
        parser.error(f"missing v0.30.12 archive {control}")
    if args.output.resolve() in {p.resolve() for p in (control, args.rescore, args.candidates) if p}:
        parser.error("choose an output separate from inputs and candidate records")
    if args.candidates and (not args.trace_directory or args.candidates.exists()):
        parser.error("candidate export requires a new file and --trace-directory")
    if args.trace_directory and args.output.resolve().is_relative_to(args.trace_directory.resolve()):
        parser.error("write the report outside the trace directory")
    archived = json.loads(control.read_text())["rows"]
    if args.rescore is None:
        report = run_v313_campaign(archived, workers=args.workers, trace_directory=args.trace_directory)
    else:
        old = json.loads(args.rescore.read_text())
        if old.get("schema") != SCHEMA:
            parser.error("expected v0.30.13 evidence")
        report = report_v313(old["rows"], archived)
        report["rescore_runtime"] = report["runtime"]
        report["runtime"] = old["runtime"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n")
    if report["passed"] and args.candidates:
        print("Candidate records", write_candidate_audit_v313(report, args.trace_directory, args.candidates))
    print(json.dumps(dict(passed=report["passed"], checks=len(report["gates"]),
                          failed=[k for k, ok in report["gates"].items() if not ok]), indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
