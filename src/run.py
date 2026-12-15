"""Compute and verify the original Alcubierre shift convention. Run from any directory."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

from checks import Audit, geometry_checks, hypersurface_checks
from experiments import run as experiments
from geometry import Geometry
from outputs import (ASSETS, DATA, FIGURE_DIR, MANIFEST, ROOT, TEST_RESULTS,
                     TEX, export, write_csv)
from probes import evaluate
from reports import write_sources, compile_all, render
from results import CATALOG, collect


def calculate():
    h = Geometry()
    audit = Audit()
    geometry_checks(h, audit)
    hypersurface_checks(h, audit)
    analytic, samples = experiments(h, audit)
    probes = evaluate(h, audit)
    results = collect(h, audit, analytic)
    if {r[0] for r in audit.rows} != set(CATALOG):
        raise RuntimeError("Incomplete test coverage")
    if any(r[6] != "PASS" for r in audit.rows):
        raise RuntimeError("Unverified result")
    return h, audit, samples, probes, results


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generated_files(root):
    """Only the assets tree belongs to this calculation."""
    for path in (root/ASSETS).rglob("*"):
        if path.is_file() and path != root/MANIFEST:
            yield path


def manifest(root):
    tracked = [*sorted((ROOT/"src").glob("*.py")), ROOT/"requirements.txt"]
    return {
        "generator": "python src/run.py",
        "sources": {p.relative_to(ROOT).as_posix(): digest(p) for p in tracked},
        "outputs": {p.relative_to(root).as_posix(): digest(p) for p in sorted(generated_files(root))},
    }


def verify_assets(root):
    expected = json.loads((root/MANIFEST).read_text(encoding="utf-8"))
    actual = manifest(root)
    for group in ("sources", "outputs"):
        left, right = expected[group], actual[group]
        bad = [key for key in left.keys() | right.keys() if left.get(key) != right.get(key)]
        if bad:
            raise ValueError(f"Stale or modified {group}: {sorted(bad)}")


def generate(folder, calculation, plots=True):
    h, audit, samples, probes, results = calculation
    export(folder/DATA, h, audit, samples, probes, results)
    write_sources(folder, h, results, audit, probes, samples)
    if plots:
        from figures import draw
        draw(samples, folder/FIGURE_DIR)


def compare_calculations(folder, repository):
    for part in (DATA, TEX):
        fresh = {p.name: digest(p) for p in (folder/part).iterdir()}
        current = {p.name: digest(p) for p in (repository/part).iterdir()}
        different = [k for k in fresh.keys() | current.keys() if fresh.get(k) != current.get(k)]
        if different:
            raise ValueError(f"Regenerated {part} differs: {sorted(different)}")


def test_report(destination, tested_root, calculation):
    from test_calculations import regression_results
    rows = regression_results(tested_root, calculation)
    write_csv(destination/TEST_RESULTS.parent, TEST_RESULTS.stem, "test status", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="Run all calculation checks, write nothing.")
    mode.add_argument("--verify", action="store_true",
                      help="Check hashes, recalculate, then compare every CSV and TeX file.")
    mode.add_argument("--compute", action="store_true", help="Write CSV, PNG and generated TeX only.")
    mode.add_argument("--report", type=int, choices=CATALOG, metavar="N",
                      help="Recompute results and compile one PDF (1 through 34).")
    mode.add_argument("--print-tex", type=int, choices=CATALOG, metavar="N",
                      help="Print a computed TeX report to stdout without reading or writing assets.")
    parser.add_argument("--jobs", type=int, default=3, help="Parallel pdfLaTeX jobs.")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.verify:
        verify_assets(ROOT)
    calculation = calculate()
    if args.print_tex is not None:
        h, audit, samples, probes, results = calculation
        number = args.print_tex
        sys.stdout.buffer.write(render(number, h, results[number], audit, probes, samples).encode("utf-8"))
        return
    audit = calculation[1]
    for kind in ("symbolic", "numerical"):
        subset = [r for r in audit.rows if r[2] == kind]
        print(f"PASS {kind}: {len(subset)} groups, {sum(r[3] for r in subset)} entries", flush=True)
    if args.check:
        return
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        generate(root, calculation, plots=not args.verify)
        if args.verify:
            compare_calculations(root, ROOT)
            test_report(root, ROOT, calculation)
            if digest(root/TEST_RESULTS) != digest(ROOT/TEST_RESULTS):
                raise ValueError("Regression results differ from the saved test report")
            print("PASS source and output hashes, regenerated CSV, TeX and test results.")
            return
        if not args.compute:
            compile_all(root, args.jobs, args.report)
        if not args.report and not args.compute:
            test_report(root, root, calculation)
            data = json.dumps(manifest(root), indent=2, sort_keys=True)+"\n"
            (root/MANIFEST).write_bytes(data.encode())
        # Only a full build certifies the complete set. A partial build cannot
        # silently approve old or manually edited outputs.
        for path in generated_files(root):
            target = ROOT/path.relative_to(root)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target)
        if (root/MANIFEST).exists():
            shutil.copyfile(root/MANIFEST, ROOT/MANIFEST)
        print("Wrote", sum(p.is_file() for p in root.rglob("*")), "generated files.")


if __name__ == "__main__":
    main()
