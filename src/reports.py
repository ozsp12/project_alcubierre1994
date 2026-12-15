"""Build independent LaTeX notes from the tensors and their residuals."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, combinations_with_replacement as pairs
from pathlib import Path
import os
import re
import shutil
import subprocess
import tempfile
import sympy as s
from geometry import B, I, X
from outputs import ASSETS, ROOT

HERE = Path(__file__).resolve().parent


def catalog():
    text = (HERE/"notes.tex").read_text(encoding="utf-8")
    result = {}
    for chunk in text.split("%% REPORT ")[1:]:
        header, body = chunk.split("\n", 1)
        number, stem, title, task, source = header.split(" | ")
        if int(number) in result:
            raise ValueError(f"Duplicate report {number}")
        result[int(number)] = (f"{number}_{stem}", title, task, source, body.strip())
    if set(result) != set(range(1, 35)):
        raise ValueError("Missing report section")
    return result


def tex(expr):
    """Print partial derivatives compactly without changing the algebra."""
    substitutions = {B: s.Symbol("B")}
    for derivative in expr.atoms(s.Derivative):
        suffix = "".join(str(w) for w in sorted(derivative.variables, key=X.index))
        substitutions[derivative] = s.Symbol("B_"+suffix)
    return s.latex(s.factor(expr.xreplace(substitutions)))


def array(M):
    return (r"\begin{pmatrix}" +
            r" \\ ".join(" & ".join(tex(M[i, j]) for j in range(M.cols))
                         for i in range(M.rows)) + r"\end{pmatrix}")


def listed(entries):
    return (r"\begin{center}\small\renewcommand{\arraystretch}{1.17}"
            r"\begin{tabular}{@{}rl@{}}\toprule " +
            "\n".join("$"+label+"$ & $="+tex(value)+r"$ \\" for label, value in entries) +
            r"\bottomrule\end{tabular}\end{center}")


def rank_four(T, symbol):
    terms = []
    for a, b in pairs(combinations(I, 2), 2):
        ind = a+b
        if T[ind] != 0:
            terms.append((symbol+"_{"+''.join(map(str, ind))+"}", T[ind]))
    return listed(terms)


def rank_two(M, symbol):
    return listed([(symbol+"_{"+str(i)+str(j)+"}", M[i, j]) for i, j in pairs(I, 2)])


def placeholders(h, samples):
    names = "txyz"
    terms = [(r"\Gamma^{"+names[i]+"}_{"+names[j]+names[k]+"}", v)
             for (i, j, k), v in h.connection.items() if v != 0 and j <= k]
    integral_rows = "\n".join(
        f"{k} & {i:.7f} & {en:.7f} & {approx:.7f} & {err:.4f}"+r"\%\\"
        for k, i, _, en, approx, err in samples["integrals"])
    optical = "\n".join(
        f"{lam:.1f} & {time:.6f} & {x:.6f} & {y:.6f} & {z:.6f}"+r"\\"
        for lam, time, x, y, z, *_ in samples["oblique"][::50])
    tide = samples["tides"][len(samples["tides"])//2]
    return {
        "metric": array(h.g), "inverse": array(h.inverse), "det": tex(h.g.det()),
        "symbols": listed(terms), "riemann": rank_four(h.Rf, "R"),
        "ricci": rank_two(h.Ric, "R"), "einstein": rank_two(h.G, "G"),
        "scalar": tex(h.scalar), "weyl": rank_four(h.Cf, "C"),
        "K": array(h.K), "shear": array(h.shear), "density": tex(h.energy),
        "J": array(8*s.pi*h.momentum), "Kdot": array(h.evolution),
        "integrals": integral_rows, "oblique": optical,
        "modes": r",\quad ".join(f"{v:.6f}" for v in tide[3:6]),
        "nn": tex(h.Ric[0, 0]), "tides": array(h.tides),
        "flux": array(s.diag(1, -1, -1, -1)*h.G[:, 0]),
        "nullplus": tex(h.null[0]), "nullminus": tex(h.null[1]),
    }


def residuals(rows):
    output = []
    for _, label, mode, n, err, tol in rows:
        if mode == "numerical":
            def fmt(v):
                coeff, exp = v.split("e")
                return rf"\({float(coeff):.2f}\cdot10^{{{int(exp)}}}\)"
            val, limit = fmt(err), fmt(tol)
        else:
            val, limit = "0", "exact"
        output.append(f"{label} & {n} & {val} & {limit}"+r"\\")
    return "\n".join(output)


def command(args, work):
    env = os.environ.copy()
    env.setdefault("SOURCE_DATE_EPOCH", "1735689600")
    env["TEXINPUTS"] = str(ASSETS/"figures")+os.pathsep+env.get("TEXINPUTS", "")
    process = subprocess.run(args, cwd=work, env=env, capture_output=True,
                             text=True, errors="replace")
    if process.returncode:
        raise RuntimeError(f"Failed {args}:\n{process.stdout[-1300:]}\n{process.stderr[-400:]}")
    return process.stdout


def build(h, audit, samples, selected=None, jobs=3):
    programs = ["pdflatex"] + ([] if selected else ["bibtex"])
    for tool in programs:
        if not shutil.which(tool):
            raise RuntimeError(f"Missing {tool}. Use --compute to skip PDF generation.")
    template = (HERE/"report.tex").read_text(encoding="utf-8")
    reports = catalog()
    values = placeholders(h, samples)
    compile_tex = ["pdflatex", "-halt-on-error", "-interaction=nonstopmode"]

    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)

        def one(number):
            stem, title, task, source, body = reports[number]
            rows = [r for r in audit.rows if r[0] == number]
            work = base/stem
            work.mkdir()
            block = re.sub(r"@@(\w+)@@", lambda m: values[m[1]], body)
            content = template
            for key, value in dict(id=f"{number:02d}", title=title, task=task,
                                   source=source, body=block, residuals=residuals(rows)).items():
                content = content.replace("@@"+key+"@@", value)
            (work/(stem+".tex")).write_text(content, encoding="utf-8")
            log = command(compile_tex+[stem+".tex"], work)
            if not re.search(r"\(1 page,", log) or "Overfull" in log or "Missing character" in log:
                raise RuntimeError(stem+" needs a layout check:\n"+'\n'.join(
                    line for line in log.splitlines() if "Overfull" in line or "page," in line
                    or "pages," in line or "Missing character" in line))
            return work/(stem+".pdf"), ASSETS/(stem+".pdf")

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            pairs_to_copy = list(pool.map(one, [selected] if selected else sorted(reports)))

        if not selected:
            guide = base/"guide"
            guide.mkdir()
            shutil.copytree(ASSETS/"figures", base/"figures")
            for suffix in ("*.tex", "*.bib"):
                for path in (ASSETS/"guide").glob(suffix):
                    shutil.copyfile(path, guide/path.name)
            stem = "alcubierre_study_guide"
            command(compile_tex+[stem+".tex"], guide)
            command(["bibtex", stem], guide)
            for _ in range(2):
                log = command(compile_tex+[stem+".tex"], guide)
            if "undefined" in log.lower() or "Overfull" in log or "Missing character" in log:
                raise RuntimeError("Check the study guide layout and cross-references")
            pairs_to_copy.append((guide/(stem+".pdf"), ASSETS/"guide"/(stem+".pdf")))
        for original, destination in pairs_to_copy:
            shutil.copyfile(original, destination)
        print(f"Published {len(pairs_to_copy)} local PDFs under {ASSETS.relative_to(ROOT)}.")

