"""Self-contained calculation records. TeX is output only, never input."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import re
import shutil
import subprocess
import tempfile
import sympy as s

from outputs import DATA, FIGURE_DIR, PDF, TEX, latex_value
from results import CATALOG, FIGURES
from sections import SECTIONS, PROFILE
from probes import polynomial

STYLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=21mm,top=17mm,bottom=17mm]{geometry}
\usepackage[T1]{fontenc}
\usepackage{amsmath,amssymb,mathpazo,graphicx,xcolor,booktabs,tabularx}
\usepackage[scaled=.91]{helvet}
\renewcommand{\ttdefault}{lmtt}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\definecolor{ink}{HTML}{142D43}
\definecolor{teal}{HTML}{00655F}
\definecolor{muted}{HTML}{455F71}
\pagestyle{empty}
\raggedbottom
\clubpenalty=10000
\widowpenalty=10000
\setlength{\parindent}{0pt}
\setlength{\tabcolsep}{4pt}
\setlength{\emergencystretch}{1em}
\setlength{\abovedisplayskip}{5pt}
\setlength{\belowdisplayskip}{5pt}
\newcommand{\parttitle}[2]{\par\addvspace{7pt}%
{\sffamily\bfseries\color{teal}\small #1\enspace #2}\par\nobreak\vspace{2pt}}
\newcommand{\basis}[1]{\par\addvspace{5pt}{\sffamily\small\bfseries\color{muted}#1}\par\nobreak}
\newsavebox{\formula}
% Adjacent results share a centered line and a single equation number.
\newcommand{\rowmath}[1]{%
  \par\addvspace{3.5pt}\begingroup
  \refstepcounter{equation}%
  \sbox{\formula}{$\displaystyle #1$}%
  \noindent\makebox[\linewidth][c]{%
    \ifdim\wd\formula>\dimexpr\linewidth-48pt\relax
      \resizebox{\dimexpr\linewidth-48pt\relax}{!}{\usebox{\formula}}%
    \else\usebox{\formula}\fi}%
  \llap{\normalfont(\theequation)}\par
  \endgroup\addvspace{3.5pt}\ignorespaces}
\begin{document}\color{ink}
"""

# Keys name evaluated expressions. Labels specify notation, never a value.
FIELDS = {
 1: [('g',r'(g_{\mu\nu})'),('inverse',r'(g^{\mu\nu})'),
     ('det',r'\det g'),('normal',r'n^\mu'),('beta',r'\beta_{\rm spherical}')],
 6: [('R','R'),('Q','Q'),('trace_G',r'G^\mu{}_\mu'),('R_uniform',r'R\vert_{\beta=\beta(t)}')],
 8: [('R','R'),('I_R','I_R'),('I_K','I_K'),('I_C','I_C')],
 9: [('R_0123',r'R_{\hat0\hat1\hat2\hat3}'),('R_0231',r'R_{\hat0\hat2\hat3\hat1}'),
     ('R_0312',r'R_{\hat0\hat3\hat1\hat2}'),('cyclic_sum',r'\text{Cyclic sum}'),
     ('abcde','(a,b,c,d,e)'),('term_1',r'\nabla_e R^a{}_{bcd}'),
     ('term_2',r'\nabla_c R^a{}_{bde}'),('term_3',r'\nabla_d R^a{}_{bec}'),
     ('differential_sum',r'\text{Differential sum}')],
 10: [('div_G',r'(\nabla_\mu G^\mu{}_\nu)_\nu'),
      *[('divRic_'+i,r'\nabla^\mu R_{\mu '+i+'}') for i in 'txyz'],
      ('residual',r'(2\nabla^\mu R_{\mu\nu}-\partial_\nu R)_\nu')],
 11: [('beta_s',r'\beta(u)'),('f_u',r'df/du'),('f(0)','f(0)'),('f(1)','f(1)'),
      ('f_infty',r'\lim_{u\to\infty}f(u)')],
 12: [('coframe','C'),('normal','n^\\mu'),('normal_dual','n_\\mu'),('norm','g(n,n)'),
      ('a','a^\\mu'),('beta_c',r'\beta(0)'),('tau_t',r'(d\tau/dt)_{\rm center}')],
 13: [('grad_beta',r'(\partial_j\beta^i)'),('K',r'(K_{ij})'),('trace_K','K'),
      ('norm2_K','K_{ij}K^{ij}'),('R_1212','R_{xyxy}'),('R_1213','R_{xyxz}'),('R_1313','R_{xzxz}')],
 14: [('Theta',r'\Theta'), ('Theta_s',r'\Theta(\xi)'),('Theta_reflected',r'\Theta(-\xi)')],
 15: [('deformation','(L_{ij})'),('sigma',r'(\sigma_{ij})'),('trace_sigma',r'\sigma^i{}_i'),
      ('norm2_sigma',r'\sigma_{ij}\sigma^{ij}'),('eigenvalues',r'\mathrm{spec}(\sigma)_{\rm example}')],
 16: [('grad_n',r'(\nabla_\mu n_\nu)'),('omega',r'(\omega_{ij})'),
      ('curl_beta',r'\nabla\times\boldsymbol\beta')],
 17: [('Theta',r'\Theta'),('D_Theta',r'D\Theta'),('shear2',r'\sigma_{ij}\sigma^{ij}'),
      ('rotation2',r'\omega_{ij}\omega^{ij}'),('Ric_nn',r'R_{\mu\nu}n^\mu n^\nu'),
      ('residual',r'\text{Evolution residual}')],
 18: [('K','(K_{ij})'),('trace2','K^2'),('norm2','K_{ij}K^{ij}'),
      ('constraint',r'K^2-K_{ij}K^{ij}=16\pi\rho'),('residual',r'\text{Constraint residual}')],
 19: [('K','(K_{ij})'),('momentum','(j_i)'),('residual',r'(\partial^jK_{ji}-\partial_iK-8\pi j_i)_{i}')],
 20: [('dt_K',r'\partial_t K_{ij}'),('Lie_K',r'\mathcal L_{\boldsymbol\beta}K_{ij}'),
      ('evolution',r'\mathcal D K_{ij}'),('residual',r'\text{Evolution residual}')],
 21: [('G_nn',r'G(n,n)'),('E',r'\rho'),('q_s',r'q_{\rm spherical}'),('E_s',r'\rho_{\rm spherical}')],
 22: [('Omega_eff',r'\int\sin^2\theta\,d\Omega'),('I_wall',r'\int_{-\infty}^\infty\mathrm{sech}^4w\,dw'),
      ('E_radial','E'),('E_thin',r'E_{\rm thin}')],
 23: [('E',r'\rho'),('q_eq',r'q_{\rm equator}'),('E_eq',r'\rho_{\rm equator}'),
      ('w','w'),('G(U,U)',r'G(U,U)_{\rm reduced}'),('condition',None)],
 24: [('flux_n',r'J(n)'),('w','w'),('flux(U)',r'J(U)_{\rm reduced}'),
      ('flux norm',r'J(2,0,1,0)^2'),('w_allowed',r'w_{\rm allowed}')],
 25: [('G_plus','G(k_+,k_+)'),('G_minus','G(k_-,k_-)'),('G_mean',r'\text{Axial mean}'),
      ('G_0',r'(G_{\hat a\hat b})_{q=0}'),('solution','(a,p,r,u,v)'),
      ('w','w'),('condition',None)],
 26: [('norm_epsilon',r'g(U_\pm,U_\pm)'),('Ric_nn',r'R(n,n)'),
      ('Ric_limit1',r'\lim_{\epsilon\to 0^+}R(U_+,U_+)'),
      ('Ric_limit2',r'\lim_{\epsilon\to 0^+}R(U_-,U_-)'),
      ('w','w'),('Ric(U,U)',r'R(U,U)_{\rm reduced}'),('condition',None)],
 27: [('k_plus','k_+'),('a_plus',r'\nabla_{k_+} k_+'),('k_minus','k_-'),('a_minus',r'\nabla_{k_-} k_-')],
 28: [('du/dtau',r'du/d\tau'), ('u_H',r'u_{\rm H}')],
 29: [('g_inverse_tt','g^{tt}'), ('norm',r'g(V,V)'),('speeds',r'(u_+,u_-)_{\rm axial}'),
      ('spatial',r'(\gamma_{ij})')],
 30: [('R_i0j0',r'(\mathcal R_{ij})'),('trace',r'\mathrm{tr}\,\mathcal R=R_{\hat0\hat0}')],
 31: [('burgers',r'D\beta'),('R_0101',r'R_{\hat0\hat1\hat0\hat1}=Q'),
      ('G_plane',r'(G_{\hat a\hat b})'),('Q_linear',r'Q\vert_{\beta=H(t)x}')],
 32: [('h','h'),('v_peak','v_{\\rm peak}'),('duration',r'\Delta t'),('tau',r'\Delta\tau'),
      ('duration_example',r'\Delta t_{\rm example}'),('tau_example',r'\Delta\tau_{\rm example}'),
      ('duration_infty',r'\lim_{a\to\infty}\Delta t'),('tau_infty',r'\lim_{a\to\infty}\Delta\tau')],
 33: [('H',r'\mathcal H'),('dX',r'dx^\mu/d\lambda')],
 34: [('gamma',r'(\gamma_{ij})'),('surface','(V_i)'),('surface_flux','V_i s^i'),
      ('E_ADM',r'E_{\rm ADM}'),('normal_energy',r'\rho'),('f_infty',r'\lim_{u\to\infty}f(u)'),
      ('slope_infty',r'\lim_{u\to\infty}u^2 f_u')],
}


def escape(value):
    return str(value).replace("_", r"\_").replace("%", r"\%").replace("&", r"\&")


def formula(label, value):
    """Convert a SymPy object, keeping the sign of each printed continuation."""
    if label is None:
        return r'\text{Reduced case}\quad '+latex_value(value)
    if isinstance(value, s.Expr) and value.is_Add and len(value.args)>6:
        terms = value.as_ordered_terms()
        parts = []
        width = 7 if len(terms) == 7 else 6
        for j in range(0, len(terms), width):
            group = latex_value(s.Add(*terms[j:j+width], evaluate=False))
            if j and not group.startswith("-"):
                group = "+"+group
            parts.append(group)
        return label+r'=\begin{aligned}[t]&'+r'\\&'.join(parts)+r'\end{aligned}'
    return label+"="+latex_value(value)


def component_groups(number, h):
    """Return only symmetry representatives. Full arrays remain available in the CSVs."""
    if number in (4,5):
        glyph, coordinate, frame = (("G",h.einstein,h.G) if number==5 else ("R",h.ricci,h.Ric))
        indices = "txyz"
        coord = [(glyph+"_{t"+indices[i]+"}",coordinate[0,i]) for i in range(4)]
        normal = [(glyph+r"_{\hat0\hat"+str(i)+"}",frame[0,i]) for i in range(4)]
        spatial = [(glyph+"_{"+indices[i]+indices[j]+"}",coordinate[i,j])
                   for i in range(1,4) for j in range(i,4)]
        return [
            (r"Coordinate basis \quad $"+glyph+r"_{\mu\nu}$",coord),
            (r"Eulerian orthonormal frame \quad $"+glyph+r"_{\hat a\hat b}$",normal),
            (r"Shared spatial block \quad $"+glyph+r"_{ij}="+glyph+r"_{\hat i\hat j}$",spatial)]
    if number==2:
        return [("Coordinate basis",[
            (r"\Gamma^{"+str(a)+"}_{"+str(b)+str(c)+"}",v)
            for (a,b,c),v in h.connection.items() if b<=c and v!=0])]
    if number in (3,7):
        name, array = ("R",h.Rf) if number==3 else ("C",h.Cf)
        groups = {}
        for (a,b,c,d), value in array.items():
            if a<b and c<d and (a,b)<=(c,d) and value!=0:
                indices = "".join(r"\hat"+str(i) for i in (a,b,c,d))
                groups.setdefault(value,[]).append(name+"_{"+indices+"}")
        return [("Eulerian orthonormal frame", [("=".join(keys),v) for v,keys in groups.items()])]
    return []


def formula_grid(lines, limit=66):
    """Pair short expressions without splitting an equality across columns."""
    out = []
    pending = []
    for item in lines:
        if len(item)>limit or r"\begin" in item or r"\int" in item or r"\lim" in item:
            if pending:
                out.append(r"\rowmath{"+pending.pop()+"}")
            out.append(r"\rowmath{"+item+"}")
        elif pending:
            out.append(r"\rowmath{"+pending.pop()+r",\qquad "+item+"}")
        else:
            pending.append(item)
    if pending:
        out.append(r"\rowmath{"+pending[0]+"}")
    return "\n".join(out)


def expression_grid(number, h, rows):
    parts = [r"\begingroup\small"]
    groups = component_groups(number,h)
    if groups:
        for heading, items in groups:
            parts.append(r"\basis{"+heading+"}")
            parts.append(formula_grid([formula(k,v) for k,v in items if v!=0], limit=150))
    else:
        values = dict(rows)
        parts.append(formula_grid([formula(label,values[key]) for key,label in FIELDS[number]],
                                  limit=130 if number == 21 else 66))
    parts.append(r"\endgroup")
    return "\n".join(parts)


def sample_table(number, samples):
    if number == 22:
        title = r"Radial integral and scaled magnitude $|E|/(Rv_s^2)$"
        names = [r"$\kappa$",r"$I$ (wall)",r"$I$ (radius)",r"$|E|/(Rv_s^2)$","Thin limit",r"Error (\%)"]
        rows = [[k,*[f"{x:.6f}" for x in row]] for k,*row in samples["integrals"]]
    elif number == 28:
        title = r"Forward root and linearized rate at $\kappa=4$"
        names = [r"$v_s$", "Numerical root","Analytic root",r"$v_s f_u(u_{\rm H})$"]
        rows = [[v,*[f"{x:.7f}" for x in row]] for v,k,*row in samples["roots"] if k==4]
    elif number == 30:
        title = r"Eigenvalues in units of $R^{-2}$ at $x=x_s$ and $z=0$"
        names = [r"$y/R$",r"$\lambda_1$",r"$\lambda_2$",r"$\lambda_3$","Trace",r"$R_{\hat0\hat0}$"]
        rows = [[f"{row[0]:.2f}",*[f"{x:.3g}" for x in row[3:]]]
                for i,row in enumerate(samples["tides"]) if i % 50 == 0 or row[0] == 1.0]
    elif number == 33:
        title = r"Affine parameter, position, null norm and conserved charge"
        names = [r"$\lambda$","$t$","$x$","$y$","$z$","$g(k,k)$",r"$p_t+v_s p_x$"]
        rows = [[*[f"{x:.3f}" for x in r[:5]],f"{r[-3]:.1e}",f"{r[-2]:.5f}"] for r in samples["oblique"][::50]]
    else:
        return ""
    return "\n".join([r"\basis{"+title+r"}{\small\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}"
                      +"r"*len(names)+r"@{}}\toprule",
                      " & ".join(names)+r"\\\midrule",
                      *[" & ".join(map(str,row))+r"\\" for row in rows],
                      r"\bottomrule\end{tabular*}\par}"])


def checks(rows):
    if not rows:
        raise ValueError("Missing verification")
    lines = [r"{\footnotesize\sffamily\renewcommand{\arraystretch}{1.22}",
             r"\par\noindent\begin{tabularx}{\linewidth}{@{}lXrrrl@{}}\toprule",
             r"ID & Identity or comparison & Entries & Max. $|\Delta|$ & Tolerance & Status\\\midrule"]
    for _, name, method, size, maximum, tolerance, status, group in rows:
        observed = str(maximum) if method=="symbolic" else f"{maximum:.3e}"
        bound = "exact" if method=="symbolic" else f"{tolerance:.1e}"
        lines.append(" & ".join([group,escape(name),str(size),observed,bound,
                                r"\textbf{\color{teal}"+status+"}"])+r"\\")
    lines.append(r"\bottomrule\end{tabularx}\par}")
    return "\n".join(lines)


def probe_note(number, probes):
    """Describe the exact rational check using its actual sample points and polynomial."""
    if number > 6:
        return ""
    points = dict.fromkeys(tuple(row[3:7]) for row in probes if row[0] == number)
    x = s.Matrix(s.symbols("t x y z"))
    expr = s.latex(s.expand(32*polynomial(x)))
    coordinates = ", ".join(s.latex(p) for p in points)
    method = ("We compare the metric and its inverse directly." if number == 1 else
              r"We use five-point centered differences on $g$." if number == 2 else
              r"We use five-point differences on $g$ and nine-point differences on $\Gamma$.")
    return (r"{\footnotesize We test the polynomial shift at $"+coordinates+r"$. "+method+
            r"\par\rowmath{32\beta_{\rm test}="+expr+r".}}")

def render(number, h, rows, audit, probes, samples):
    _,title,source = CATALOG[number]
    definition, convention, calculation = SECTIONS[number]
    tests = [r for r in audit.rows if r[0]==number]
    metric = (r"\rowmath{ds^2=-dt^2+(dx+\beta\,dt)^2+dy^2+dz^2,\qquad g_{tx}="
              + latex_value(h.g[0,1]) + r".}")
    if number in (14, 21, 30, 33):
        convention += " " + PROFILE
        if number in (14, 21):
            convention += r" Plots use $v_s=1$, $\kappa=8$, $z=0$."
        else:
            convention += r" For uniform motion we use \rowmath{\beta=-v_s f,\qquad r_s^2=(x-v_s t)^2+y^2+z^2.}"
    parts = [
        "% Generated by python src/run.py from evaluated SymPy and SciPy results.",
        STYLE,r"\pdfinfo{/Title ("+title+r") /Creator (Python / reports.py)}",
        r"{\small\sffamily\bfseries\color{teal} ALCUBIERRE \quad / \quad CALCULATION RECORD"
        +r"\hfill "+f"{number:02d}"+r"}\par\vspace{5pt}",
        r"{\color{teal}\hrule height .9pt}\vspace{8pt}",
        r"{\fontsize{21}{24}\selectfont\bfseries "+title+r"\par}",
        r"\parttitle{01}{Definition}",definition,
        r"\parttitle{02}{Convention}",
        r"In geometrized units with zero cosmological constant, the metric has signature $(-,+,+,+)$,",
        metric,
        r"Subscripts on $\beta$ denote partial derivatives. "+convention,
        r"\parttitle{03}{Calculation}",calculation,
        r"\parttitle{04}{Results}",expression_grid(number,h,rows),sample_table(number,samples)]
    if number in FIGURES:
        image = Path(os.path.relpath(FIGURE_DIR/(FIGURES[number]+".png"),TEX))
        width = {14:".68",21:".74",28:".64",30:".59",33:".68"}.get(number,".78")
        parts.append(r"\par\vspace{4pt}\centerline{\includegraphics[width="+width+
                     r"\linewidth]{"+image.as_posix()+r"}}")
    if number in (14, 21):
        caption = {14: r"Expansion (teal) lies behind the center. Contraction (red) lies ahead along $+x$.",
                   21: r"The density $\mathcal E=\rho$ vanishes at P, while the expansion vanishes at Q."}
        parts.append(r"\centerline{\footnotesize\sffamily "+caption[number]+"}")
    parts.extend([r"\par\addvspace{6pt}\begin{minipage}{\linewidth}\parttitle{05}{Verification}",probe_note(number,probes), checks(tests),
                  r"\vspace{6pt}{\footnotesize\sffamily\color{muted}"+
                  r"\texttt{"+DATA.as_posix()+"/"+escape(source)+r".csv}\hfill "
                  r"Exact residuals vanish. Numerical checks require $|\Delta|$ within tolerance.\par}",
                  r"\end{minipage}\end{document}",""])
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
            for _ in range(3):
                proc = subprocess.run(["pdflatex", "-no-shell-escape", "-halt-on-error",
                                       "-interaction=nonstopmode", "-output-directory="+temp, name+".tex"],
                                      cwd=root/TEX, env=env, capture_output=True, text=True,
                                      errors="replace")
                log = proc.stdout
                if proc.returncode or "Rerun LaTeX" not in log:
                    break
            issues = [line for line in log.splitlines() if any(
                flag in line for flag in ("Overfull", "Missing character", "Rerun LaTeX"))]
            if proc.returncode or issues or not (Path(temp)/(name+".pdf")).is_file():
                return name+"\n"+("\n".join(issues) if issues else log[-900:])
            shutil.copyfile(Path(temp)/(name+".pdf"), root/PDF/(name+".pdf"))
        return None

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        issues = list(filter(None, pool.map(compile_one, [selected] if selected else CATALOG)))
    if issues:
        raise RuntimeError("\n".join(issues))

