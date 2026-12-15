"""Typeset computed objects. No TeX or document files are read by the exporter."""
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
from pathlib import Path
import os
import re
import shutil
import subprocess
import tempfile
import sympy as s

from geometry import X, beta, n, shift
from outputs import DATA, PDF, TEX
from results import CATALOG, FIGURES

# Layout only. Equation right sides and all test cells come from the run.
STYLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=22mm,top=19mm,bottom=18mm]{geometry}
\usepackage[T1]{fontenc}
\usepackage{amsmath,amssymb,mathpazo,graphicx,xcolor,booktabs,tabularx}
\usepackage[scaled=.91]{helvet}
\renewcommand{\ttdefault}{lmtt}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\definecolor{ink}{HTML}{142F45}
\definecolor{teal}{HTML}{006A66}
\definecolor{muted}{HTML}{496172}
\definecolor{pale}{HTML}{EBF5F4}
\pagestyle{empty}
\setlength{\parindent}{0pt}
\setlength{\tabcolsep}{4pt}
\setlength{\emergencystretch}{1em}
\newsavebox{\form}
\newcommand{\fit}[1]{\sbox{\form}{$\displaystyle #1$}%
\ifdim\wd\form>.738\linewidth\resizebox{.738\linewidth}{!}{\usebox{\form}}%
\else\usebox{\form}\fi}
\newcommand{\block}[1]{\par\vspace{10pt}{\sffamily\bfseries\color{teal}#1}\par\vspace{4pt}}
\begin{document}\color{ink}
"""


def escape(value):
    return str(value).replace("_", r"\_").replace("%", r"\%").replace("&", r"\&")


def math(value):
    """Compress repeated beta arguments, retaining every derivative index."""
    lookup = {beta: s.Symbol("beta")}
    for field in value.atoms(s.Function):
        if field.func == beta.func:
            lookup[field] = s.Symbol("beta")
    for derivative in value.atoms(s.Derivative):
        if derivative.expr.func == beta.func:
            suffix = "".join(map(str, sorted(derivative.variables, key=X.index)))
            lookup[derivative] = s.Symbol("beta_"+suffix)
    result = value.xreplace(lookup)
    return s.latex(result, mat_delim="(", mat_str="matrix")


def label(key):
    match = re.fullmatch(r"Gamma\^(\d)_(\d+)", key)
    if match:
        return r"$\Gamma^{"+match[1]+"}_{"+match[2]+"}$"
    if re.fullmatch(r"[CRG]_\d+", key):
        return "$"+s.latex(s.Symbol(key))+"$"
    if key == "w_allowed":
        return r"$w_{\mathrm{allowed}}$"
    if key == "ds2":
        return r"$ds^2$"
    if key in ("beta_s", "beta_c", "E_ADM", "E_thin", "E_radial", "E_eq", "q_eq", "w",
               "Theta_s", "q_s", "E_s", "p_t", "Q", "U_y", "U_z", "I_C", "I_R", "I_K", "R", "K", "Theta",
               "omega", "sigma", "xi", "q", "E", "fprime", "f_u", "beta", "gamma",
               "v_peak", "tau", "tau_t", "r_s", "u_H", "v_s", "H", "a", "h", "g"):
        return "$"+s.latex(s.Symbol(key))+"$"
    return r"\textsf{\small "+escape(key.replace("_", " "))+"}"


def expression_grid(number, rows):
    dense = number in (2, 3, 7, 20)
    if dense:
        gap = "2.5pt"
    elif number in FIGURES or number in (1,4,5,8):
        gap = "7pt"
    else:
        gap = "10pt plus .10fill"
    qualifier = {
        1: "Coordinate basis / t, x, y, z",
        2: "Coordinate basis / nonzero entries, ordered lower pair",
        3: "Normal frame / nonzero pair representatives",
        4: "Normal frame / upper triangle",
        5: "Normal frame / upper triangle",
        7: "Normal frame / nonzero pair representatives",
        8: "Ricci, Kretschmann and Weyl contractions",
        9: "Algebraic and differential cyclic sums",
        20: "Spatial components / x, y, z",
        31: "Planar restriction / t, x",
    }.get(number, "Computed expressions")
    lines = [r"\block{"+qualifier+"}", r"\begingroup"]
    if dense:
        lines.append(r"\small")
    for key, value in rows:
        # Keep long invariant polynomials readable without shrinking to one line.
        groups = [value]
        if number == 8 and value.is_Add and len(value.args) > 6:
            terms = value.as_ordered_terms()
            groups = [s.Add(*terms[j:j+5], evaluate=False) for j in range(0, len(terms), 5)]
        for j, group in enumerate(groups):
            formula = math(group)
            if j and not formula.startswith("-"):
                formula = "+"+formula
            left = label(key) if j == 0 else ""
            lines.append(r"\noindent\makebox[.21\linewidth][l]{"+left+
                         r"}\makebox[.045\linewidth][l]{"+("$=$" if not j else "")+
                         r"}\fit{"+formula+r"}\par\vspace{"+gap+"}")
    lines.append(r"\endgroup")
    return "\n".join(lines)


def table(title, names, rows, alignment):
    out = [r"\block{"+title+"}", r"{\small\renewcommand{\arraystretch}{1.18}",
           r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}"+alignment+r"@{}}\toprule",
           " & ".join(r"\textsf{"+escape(n)+"}" for n in names)+r"\\\midrule"]
    out.extend(" & ".join(map(escape, row))+r"\\" for row in rows)
    out.append(r"\bottomrule\end{tabular*}\par}")
    return "\n".join(out)


def sample_table(number, probes, samples):
    if number <= 6:
        entries = [r for r in probes if r[0] == number]
        snapshots = []
        for point, group in groupby(entries, lambda item: (item[1], item[3:7])):
            row = max(group, key=lambda r: abs(r[8]))
            snapshots.append([row[1]+" "+row[2], str(point[1]), row[7], *row[8:]])
        return table("Exact probes / largest absolute component at each point",
                     ["Quantity", "(t, x, y, z)", "Shift", "Symbolic", "Stencil", "Residual"],
                     snapshots, "llrrrr")
    if number == 22:
        return table("Radial quadratures",
                     ["kappa", "Wall", "Radial", "Scaled energy", "Thin limit", "Error (%)"],
                     [[k, *[f"{v:.7f}" for v in row]] for k, *row in samples["integrals"]],
                     "rrrrrr")
    if number == 28:
        return table("Stationary roots / kappa = 4",
                     ["Speed", "Brent", "Closed form", "Linear rate"],
                     [[f"{v:g}", *[f"{w:.10f}" for w in rest]]
                      for v, k, *rest in samples["roots"] if k == 4], "rrrr")
    if number == 30:
        return table("Tidal eigenvalues / unit radius and speed",
                     ["y/R", "Mode 1", "Mode 2", "Mode 3", "Trace", "Ricci nn"],
                     [[f"{r[0]:.2f}", *[f"{w:.5f}" for w in r[3:]]] for r in samples["tides"][::25]],
                     "rrrrrr")
    if number == 32:
        return table("Middle leg / samples",
                     ["Time", "Coordinate speed", "Distance"],
                     [[f"{w:.5f}" for w in r] for r in samples["trip"][::25]], "rrr")
    if number == 33:
        return table("Affine transport / samples",
                     ["Parameter", "t", "x", "y", "z", "Null norm", "Charge"],
                     [[*[f"{w:.4f}" for w in r[:5]], f"{r[-3]:.2e}", f"{r[-2]:.5f}"]
                      for r in samples["oblique"][::30]], "rrrrrrr")
    return ""


def checks(rows):
    if not rows:
        raise ValueError("A result has no associated tests")
    lines = [r"\block{Verification}",
             r"{\footnotesize\sffamily\renewcommand{\arraystretch}{1.21}",
             r"\begin{tabularx}{\linewidth}{@{}lXrrrl@{}}\toprule",
             r"ID & Test & Entries & Max. abs. residual & Tolerance & Status\\\midrule"]
    for _, name, mode, size, maximum, tolerance, status, group in rows:
        observed = str(maximum) if mode == "symbolic" else f"{maximum:.3e}"
        bound = "exact" if mode == "symbolic" else f"{tolerance:.1e}"
        lines.append(" & ".join([group, escape(name), str(size), observed, bound,
                                r"\textbf{\color{teal}"+status+"}"])+r"\\")
    lines.append(r"\bottomrule\end{tabularx}\par}")
    return "\n".join(lines)


def render(number, h, rows, audit, probes, samples):
    _, title, source = CATALOG[number]
    tests = [r for r in audit.rows if r[0] == number]
    header = (r"$\boldsymbol{\beta}="+math(shift.T)+r"\quad g_{tx}="+math(h.g[0,1])+
              r"\quad n^\mu="+math(n.T)+r"$")
    parts = ["% Generated by python src/run.py from evaluated SymPy and SciPy results.",
             STYLE, r"\pdfinfo{/Title ("+title+r") /Creator (Python / reports.py)}",
             r"{\small\sffamily\bfseries\color{teal} WDT\quad / \quad ALCUBIERRE"
             +r"\hfill COMPUTATION\quad "+f"{number:02d}"+r"}\par\vspace{5pt}",
             r"{\color{teal}\hrule height 1pt}\vspace{10pt}",
             r"{\fontsize{21}{24}\selectfont\bfseries "+title+r"\par}\vspace{8pt}",
             r"{\setlength{\fboxsep}{7pt}\colorbox{pale}{\makebox[\dimexpr\linewidth-14pt\relax][l]{"
             +header+r"\hfill\small\sffamily $(-,+,+,+)$}}}\par",
             expression_grid(number, rows)]
    samples_block = sample_table(number, probes, samples)
    if samples_block:
        parts.append(samples_block)
    if number in FIGURES:
        width = {14: ".72", 28: ".70", 30: ".71", 32: ".72", 33: ".79"}.get(number, ".84")
        parts.extend([r"\par\vspace{6pt}\centerline{\includegraphics[width="+width+
                      r"\linewidth]{../figures/"+FIGURES[number]+r".png}}"])
    data = DATA.as_posix()+"/"
    parts.extend([r"\vfill", checks(tests),
                  r"\vspace{7pt}{\footnotesize\sffamily\color{muted}"+
                  r"\texttt{"+data+escape(source)+r".csv}\hfill\texttt{"+data+r"residuals.csv}"+
                  r"\quad/\quad\texttt{"+data+r"verification.csv}\par}",
                  r"\end{document}", ""])
    return "\n".join(parts)


def write_sources(root, h, results, audit, probes, samples):
    destination = root/TEX
    destination.mkdir(parents=True, exist_ok=True)
    for number, (stem, _, _) in CATALOG.items():
        text = render(number, h, results[number], audit, probes, samples)
        (destination/(stem+".tex")).write_bytes(text.encode("utf-8"))


def compile_all(root, jobs, selected=None):
    if not shutil.which("pdflatex"):
        raise RuntimeError("pdfLaTeX is required for PDFs. Use --compute for TeX and data.")
    env = dict(os.environ, SOURCE_DATE_EPOCH="1735689600", FORCE_SOURCE_DATE="1")
    (root/PDF).mkdir(parents=True, exist_ok=True)

    def compile_one(number):
        name = CATALOG[number][0]
        with tempfile.TemporaryDirectory() as temp:
            proc = subprocess.run(["pdflatex", "-no-shell-escape", "-halt-on-error",
                                   "-interaction=nonstopmode", "-output-directory="+temp, name+".tex"],
                                  cwd=root/TEX, env=env, capture_output=True, text=True,
                                  errors="replace")
            log = proc.stdout
            issues = [line for line in log.splitlines()
                      if "Overfull" in line or "Missing character" in line or "pages," in line]
            if proc.returncode or issues or "(1 page," not in log:
                return name+"\n"+("\n".join(issues) if issues else log[-900:])
            shutil.copyfile(Path(temp)/(name+".pdf"), root/PDF/(name+".pdf"))
        return None

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        issues = list(filter(None, pool.map(compile_one, [selected] if selected else CATALOG)))
    if issues:
        raise RuntimeError("\n".join(issues))

