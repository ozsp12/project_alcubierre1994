"""Build all lessons, or specify individual lesson numbers, e.g. 03 05 21."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import tempfile

GUIDE = Path(__file__).resolve().parent
TEX = GUIDE / "tex"


def build(source):
    with tempfile.TemporaryDirectory() as work:
        command = ["pdflatex", "-no-shell-escape", "-interaction=nonstopmode",
                   "-halt-on-error", "-output-directory=" + work, source.name]
        for _ in range(2):
            run = subprocess.run(command, cwd=TEX, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, text=True, errors="replace")
            if run.returncode:
                raise RuntimeError(source.name + "\n" + run.stdout[-1400:])
        log = (Path(work) / source.with_suffix(".log").name).read_text(errors="replace")
        issues = [line for line in log.splitlines() if any(msg in line for msg in
                  ("Overfull", "Missing character", "undefined references",
                   "multiply defined", "Rerun to get", "Rerun LaTeX"))]
        if issues:
            raise RuntimeError(source.name + "\n" + "\n".join(issues))
        pdf = source.with_suffix(".pdf").name
        shutil.copyfile(Path(work) / pdf, GUIDE / pdf)
        return pdf


def main():
    sources = {int(p.name[:2]): p for p in sorted(TEX.glob("[0-9][0-9]_*.tex"))}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lessons", nargs="*", type=int)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if not shutil.which("pdflatex"):
        parser.error("Install pdfLaTeX to build the lessons.")
    numbers = dict.fromkeys(args.lessons or sources)
    if args.jobs < 1 or numbers.keys() - sources.keys():
        parser.error("Use a positive job count and existing lesson numbers.")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for pdf in pool.map(build, (sources[n] for n in numbers)):
            print(pdf, flush=True)


if __name__ == "__main__":
    main()
