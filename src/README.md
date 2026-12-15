# Reproducing the calculations

Use the repository root as the working directory. The code was tested with CPython 3.12 and the versions in [requirements.txt](../requirements.txt). It uses the noninteractive Matplotlib backend and needs no display server.

~~~bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/run.py --check
~~~

On Windows PowerShell, activate with `.\.venv\Scripts\Activate.ps1`.

| Command | Result |
| --- | --- |
| `python src/run.py --check` | Run the complete symbolic and numerical audit without changing any research outputs |
| `python src/run.py --compute` | Run the audit, then write 14 CSV tables and 8 PNG figures |
| `python src/run.py --report 3` | Rebuild data and figures, then compile only verification 03. Any number from 1 through 34 is valid |
| `python src/run.py` | Rebuild all data, figures, 34 verification PDFs and the study guide |
| `python src/run.py --jobs 1` | Build all outputs with one LaTeX process at a time. The default is three |

The Python-only modes need no TeX installation. PDF builds use pdfLaTeX with AMS math and symbols, Palatino and Helvetica from PSNFSS, Latin Modern, microtype, graphicx, xcolor, geometry, booktabs, tabularx and hyperref. The guide also uses BibTeX, ragged2e, fancyhdr, enumitem, xurl and bookmark. TeX Live with the recommended fonts, Latin Modern and the extra LaTeX packages supplies these dependencies.

For a separate guide build with the existing figures, change to [`assets/guide/`](../assets/guide/) and run pdfLaTeX, BibTeX and two further pdfLaTeX passes on `alcubierre_study_guide`. The automatic build does this in a temporary directory.

## Source map

| File | Responsibility |
| --- | --- |
| [run.py](run.py) | Select the build mode, verify report coverage and report the number of residuals |
| [geometry.py](geometry.py) | Construct the general metric, connection, curvature, stress projections, scalar invariants and kinematics |
| [checks.py](checks.py) | Compare curvature routes, verify geometric identities, the 3+1 equations and the energy tests |
| [experiments.py](experiments.py) | Specialize the profile, integrate the energy and light rays, find stationary roots and diagonalize tidal matrices |
| [outputs.py](outputs.py) | Write component arrays, scalar expressions, numerical samples and verification results |
| [figures.py](figures.py) | Generate the eight figures from the profile and the sampled trajectories and tides |
| [reports.py](reports.py) | Insert computed expressions and residuals, run LaTeX and check page counts and overflows |
| [report.tex](report.tex) and [notes.tex](notes.tex) | Common page layout and individual mathematical derivations |

## Coordinate and frame conventions

Coordinates have indices $0,1,2,3$ in the order $t,x,y,z$. The Riemann convention is $[\nabla_c,\nabla_d]V^a=R^a{}_{bcd}V^b$ and $R_{bd}=R^a{}_{bad}$. Columns of the matrix `P` are the frame vectors $(n,\partial_x,\partial_y,\partial_z)$ in coordinates. Hence $P^TgP=\mathrm{diag}(-1,1,1,1)$. Spatial components of the shift have sign $\beta^x=-B$. Extrinsic curvature is $K_{ij}=-g(\nabla_i n,e_j)$.

In a component CSV, `u` indicates an upper index, `d` a lower index and `frame` covariant orthonormal components. The component string `0123` preserves slot order. Read it as text. In the kinematic matrices the three spatial indices run from 0 through 2 in the order $x,y,z$. The four-dimensional `nabla_n` array has both slots down. The second index of `momentum_column` is the single matrix-column index, always zero. Expressions use SymPy syntax, including `Derivative(B(t, x, y, z), (x, 2))` for a repeated derivative. The guide's scalar $j=T(n,e_x)$ in its null-direction exercise is the negative of the projected momentum $j_x=-T(n,e_x)$ in note 19.

## What a successful audit establishes

The program constructs all coordinate components before checking symmetries. It computes the Riemann tensor first by differentiating the connection and then from second derivatives of the metric and quadratic connection terms. These routes share the inverse metric and Christoffel symbols. Ricci curvature is also computed directly from the connection, and all sixteen frame components of the Einstein tensor are checked against explicit formulas. The Bianchi tests include the 64 cyclic differential sums with distinct antisymmetrized slots.

The pointwise energy tests retain second derivatives when $B_y=B_z=0$ at a point. In contrast, the planar test substitutes a function $B(t,x)$ over an open region. The tests cover all four classical pointwise conditions for this metric family at zero cosmological constant. Averaged conditions along complete geodesics and quantum inequalities lie outside that classification.

Symbolic residuals must reduce exactly to zero. Numerical tests require finite absolute errors within their stated tolerances. An exception stops the run on failure, even with Python optimization enabled. [verification.csv](../assets/data/verification.csv) records each group, the associated PDF number and the number of scalar entries. The audit counts include repeated or symmetry-related components.

## Numerical experiments

All profile samples use $u=r_s/R$ and $\kappa=\sigma R$. The plotted results are illustrative solutions for prescribed shifts. Residuals compare formulations, integration schemes or conserved quantities on the chosen grids.

| Experiment | Parameters | Check |
| --- | --- | --- |
| [Integrated energy](../assets/data/integrals.csv) | $\kappa=2,4,8,16,32$ | Compare integration in $u$ over the half-line with the wall variable $s=\kappa(u-1)$ truncated at $s=40$ |
| [Axial roots](../assets/data/roots.csv) | $v_s=1.2,1.5,2,5$ and $\kappa=2,4,8$ | Compare Brent's method with the analytic root and test the sign of the linearized rate |
| [Axial light rays](../assets/data/rays.csv) | $\kappa=4$, $v_s=0.6,2$, three initial offsets, 121 samples each | Compare DOP853 and RK45 on $0\le t/R\le3$ and test for crossing of the forward stationary limit |
| [Tidal spectrum](../assets/data/tides.csv) | $R=v_s=1$, $\kappa=8$, 151 points with $0.25\le y/R\le1.75$ | Compare the trace of the tidal matrix with $R_{ab}n^a n^b$ at $x=x_s$, $z=0$ |
| [Oblique null ray](../assets/data/oblique.csv) | $R=1$, $v_s=0.6$, $\kappa=4$, 151 affine samples | Compare four coordinates from Christoffel and Hamiltonian transport. Monitor the null norm and Killing charge |

For the oblique ray, `H_t` through `H_z` are the positions from Hamilton's equations. The `p_` columns are the corresponding covariant momenta. The two formulations use DOP853 with relative tolerance $10^{-11}$ and absolute tolerance $10^{-13}$. Agreement measures internal consistency at the sampled points. It gives no rigorous global error bound.
