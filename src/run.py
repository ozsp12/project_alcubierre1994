"""Run from any directory. Use --check for a read-only audit."""
import argparse
import sys
from checks import Audit, geometry_checks, hypersurface_checks
from experiments import run as experiments
from geometry import Geometry
from outputs import export


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="Run all tests without writing results.")
    mode.add_argument("--compute", action="store_true", help="Regenerate CSV and PNG files only.")
    mode.add_argument("--report", type=int, choices=range(1, 35), metavar="N",
                      help="Regenerate data, plots and only verification PDF N.")
    parser.add_argument("--jobs", type=int, default=3, help="Parallel TeX processes (default 3).")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    h = Geometry()
    audit = Audit()
    geometry_checks(h, audit)
    hypersurface_checks(h, audit)
    samples = experiments(h, audit)
    if {r[0] for r in audit.rows} != set(range(1, 35)):
        raise RuntimeError("Incomplete verification coverage")
    for kind in ("symbolic", "numerical"):
        subset = [r for r in audit.rows if r[2] == kind]
        print(f"{kind}: {len(subset)} groups, {sum(r[3] for r in subset)} scalar entries passed")
    sys.stdout.flush()
    if not args.check:
        from figures import draw
        export(h, audit, samples)
        draw(samples)
        print("Generated data tables and figures.", flush=True)
        if not args.compute:
            from reports import build
            build(h, audit, samples, args.report, args.jobs)


if __name__ == "__main__":
    main()

