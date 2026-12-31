"""Reproduce the single prescribed birth comparison and its timing intervention."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from gaussian_dynamics.v317_archive import check_archive_v317
from gaussian_dynamics.v317_benchmark import SCHEMA, report_v317
from gaussian_dynamics.v317_cross import cross_rows_v317
from gaussian_dynamics.v317_receipts import seed_rows_v317
from gaussian_dynamics.v317_traces import (verify_controls_v317, verify_cross_v317,
                                         verify_pairs_v317, verify_traces_v317)

STORED = ROOT / "results/v0317_seed_evidence.json"
ARCHIVES = [ROOT / "results" / f"{stem}_evidence.json" for stem in
            ("v0316_first", "v0315_margin", "v0314_horizon", "v0313_joint", "v0312_residual_clock")]


def _arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, default=ROOT / "results/local-v0317.json")
    parser.add_argument("--rescore", type=Path, help="rebuild measurements from stored rows")
    parser.add_argument("--trace-directory", type=Path,
                        help="new or empty for simulation, existing for offline verification")
    parser.add_argument("--archive-trace-directory", type=Path, help="the 144 original control traces")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("a positive worker count is required")
    if args.archive_trace_directory and not (args.rescore and args.trace_directory):
        parser.error("archived trace verification requires --trace-directory and --rescore")
    out = args.output.resolve()
    protected = [STORED, *ARCHIVES, args.rescore]
    if any(out == p.resolve() or (out.exists() and p.exists() and out.samefile(p))
           for p in protected if p is not None):
        parser.error("write the report separately from its inputs")
    for directory in (args.trace_directory, args.archive_trace_directory):
        if directory and (out.is_relative_to(directory.resolve())
                          or (out.exists() and any(out.samefile(p) for p in directory.rglob("*.json")))):
            parser.error("write the report outside the trace directory")
    return args


def main():
    args = _arguments()
    prior = [json.loads(p.read_text())["rows"] for p in ARCHIVES]
    traces = args.trace_directory
    crossed = traces / "cross" if traces else None
    if args.rescore:
        stored = json.loads(args.rescore.read_text())
        if (not isinstance(stored, dict) or stored.get("schema") != SCHEMA
                or not isinstance(stored.get("runtime"), dict)
                or not all(isinstance(stored.get(k), list) for k in ("rows", "cross_rows"))):
            raise ValueError("expected v0.30.17 seed evidence")
        report = report_v317(stored["rows"], *prior, cross_rows=stored["cross_rows"])
        report["rescore_runtime"] = report["runtime"]
        report["runtime"] = stored["runtime"]
        if traces:
            print("Fresh traces", verify_traces_v317(report, traces))
            print("Timing controls", verify_cross_v317(report, crossed))
        if args.archive_trace_directory:
            print("Archived controls", verify_controls_v317(args.archive_trace_directory, *prior))
            print("Paired paths", verify_pairs_v317(report, traces, args.archive_trace_directory))
    else:
        check_archive_v317(*prior)
        rows = seed_rows_v317(workers=args.workers, trace_directory=traces)
        cross_rows = cross_rows_v317(workers=args.workers, trace_directory=crossed)
        report = report_v317(rows, *prior, cross_rows=cross_rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n")
    print(json.dumps(dict(passed=report["passed"], checks=len(report["gates"]),
                          failed=[key for key, ok in report["gates"].items() if not ok]), indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
