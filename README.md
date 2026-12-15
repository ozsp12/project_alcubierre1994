# The Alcubierre warp drive

[Undergraduate study guide](assets/guide/alcubierre_study_guide.pdf) · [Research taskboard and 34 verification notes](assets/README.md) · [Python source](src/) · [Verification results](assets/data/verification.csv)

This repository reconstructs the spacetime proposed by Miguel Alcubierre in 1994 [1]. It addresses three questions. How can the central observer follow a timelike geodesic with an arbitrarily prescribed coordinate velocity? Which stress tensor does that geometry require? Which parts of a moving wall can a signal from the center reach?

**Original publication**  
[1] M. Alcubierre, “The warp drive: hyper-fast travel within general relativity,” *Classical and Quantum Gravity* **11** (5), L73–L77 (1994). [DOI 10.1088/0264-9381/11/5/001](https://doi.org/10.1088/0264-9381/11/5/001) · [Open preprint](https://arxiv.org/abs/gr-qc/0009013)

## Geometry and conventions

The calculation starts with a smooth function $B(t,x,y,z)$ in geometrized units $G=c=1$, signature $(-,+,+,+)$ and zero cosmological constant. The lapse is one, the spatial metric is Euclidean, and the 3+1 shift is $\beta^x=-B$.

$$
ds^2=-dt^2+(dx-B\,dt)^2+dy^2+dz^2.
$$

Alcubierre's original profile is recovered by taking $B=v_s(t)f(r_s)$ with $v_s=\dot x_s$ and $r_s^2=[x-x_s(t)]^2+y^2+z^2$. The normal observer has four-velocity $n=\partial_t+B\partial_x$. Its expansion and energy density are

$$
\Theta=\partial_x B,\qquad
\mathcal E=T_{ab}n^a n^b=-\frac{(\partial_y B)^2+(\partial_z B)^2}{32\pi}.
$$

![Expansion and Eulerian energy density on the equatorial cross section of a translating spherical profile](assets/figures/wall_maps.png)

*Section through the center at $z=0$, with $v_s=1$ and $\sigma R=8$.* At P the longitudinal gradient produces contraction and the transverse gradient vanishes. At Q the expansion vanishes and the density is most negative on that sphere. [Verification 14](assets/14_expansion.pdf) checks the displacement factor in Eq. (12) of the printed letter. [Verification 21](assets/21_energy_density.pdf) reconstructs Eq. (19).

## Reading and reproducing the calculation

The [study guide](assets/guide/alcubierre_study_guide.pdf) follows the original letter and includes twelve exercises with worked solutions. Start the tensor calculation with the [metric](assets/01_metric.pdf), [Christoffel symbols](assets/02_christoffel.pdf), [Riemann tensor](assets/03_riemann.pdf), [Ricci tensor](assets/04_ricci.pdf) and [Einstein tensor](assets/05_einstein.pdf). The [taskboard](assets/README.md) maps the eighteen investigations of the research program to their evidence.

| Directory | Contents |
| --- | --- |
| [`src/`](src/) | Symbolic geometry, exact tests, numerical integrations, plots and LaTeX report generation |
| [`assets/`](assets/) | One self-contained PDF per calculation, with the assumptions, derivation and measured residuals |
| [`assets/data/`](assets/data/) | Full component arrays, scalar contractions, sampled trajectories and test results in CSV |
| [`assets/figures/`](assets/figures/) | Eight PNG figures generated from the analytic expressions and numerical samples |
| [`assets/guide/`](assets/guide/) | Teaching manuscript, LaTeX source and [BibTeX database](assets/guide/alcubierre_references.bib) |

From the repository root, use Python 3.12 in a virtual environment.

~~~bash
python -m pip install -r requirements.txt
python src/run.py --check
~~~

The audit evaluates 2,999 symbolic and 1,801 numerical scalar residuals in 102 groups. The [CSV log](assets/data/verification.csv) records the count, maximum absolute residual and tolerance for each group. Counts include symmetry-related entries. The [reproduction instructions](src/README.md) describe the tests and numerical domains.

Run `python src/run.py --compute` to rebuild the data and figures, `python src/run.py --report 3` for the Riemann note, or `python src/run.py` for all outputs. PDF generation uses pdfLaTeX and the full build also requires BibTeX.

## Scope

Einstein's equations determine the stress tensor required by the prescribed geometry. A realizable material source, formation process and dynamical stability would each require further analysis. The pointwise energy tests include locations where the Eulerian density vanishes. The stationary horizon calculation assumes constant speed. The planar Burgers reduction imposes transverse independence throughout an open region [2–5].

## Further references

[2] É. Gourgoulhon, *3+1 Formalism and Bases of Numerical Relativity* (2007). [arXiv:gr-qc/0703035](https://arxiv.org/abs/gr-qc/0703035).

[3] C. Clark, W. A. Hiscock and S. L. Larson, “Null geodesics in the Alcubierre warp drive spacetime: the view from the bridge,” *Classical and Quantum Gravity* **16**, 3965–3972 (1999). [DOI 10.1088/0264-9381/16/12/313](https://doi.org/10.1088/0264-9381/16/12/313).

[4] F. S. N. Lobo and M. Visser, “Fundamental limitations on warp drive spacetimes,” *Classical and Quantum Gravity* **21**, 5871–5892 (2004). [DOI 10.1088/0264-9381/21/24/011](https://doi.org/10.1088/0264-9381/21/24/011).

[5] O. L. Santos-Pereira, E. M. C. Abreu and M. B. Ribeiro, “Dust content solutions for the Alcubierre warp drive spacetime,” *European Physical Journal C* **80**, 786 (2020). [DOI 10.1140/epjc/s10052-020-8355-2](https://doi.org/10.1140/epjc/s10052-020-8355-2).

## About the author

**Dr. Osvaldo L. Santos-Pereira**

Physics Institute, Universidade Federal do Rio de Janeiro (UFRJ), Rio de Janeiro, Brazil.

<a href="mailto:olsp@if.ufrj.br">✉</a> **E-mail:** [olsp@if.ufrj.br](mailto:olsp@if.ufrj.br)  
<a href="https://ozsp12.github.io/">🌐</a> **Academic website:** [https://ozsp12.github.io/](https://ozsp12.github.io/)  
<a href="http://lattes.cnpq.br/6730251976463283">🎓</a> **Lattes CV:** [http://lattes.cnpq.br/6730251976463283](http://lattes.cnpq.br/6730251976463283)  
<a href="https://orcid.org/0000-0003-2231-517X"><img src="https://cdn.simpleicons.org/orcid/A6CE39" height="22" alt="ORCID" align="absmiddle"></a> **ORCID:** [https://orcid.org/0000-0003-2231-517X](https://orcid.org/0000-0003-2231-517X)  
<a href="https://scholar.google.com/citations?user=HIZp0X8AAAAJ&amp;hl=en"><img src="https://cdn.simpleicons.org/googlescholar/4285F4" height="22" alt="Google Scholar" align="absmiddle"></a> **Google Scholar:** [https://scholar.google.com/citations?user=HIZp0X8AAAAJ&hl=en](https://scholar.google.com/citations?user=HIZp0X8AAAAJ&hl=en)  
<a href="https://www.researchgate.net/profile/Osvaldo-Santos-Pereira"><img src="https://cdn.simpleicons.org/researchgate/00CCBB" height="22" alt="ResearchGate" align="absmiddle"></a> **ResearchGate:** [https://www.researchgate.net/profile/Osvaldo-Santos-Pereira](https://www.researchgate.net/profile/Osvaldo-Santos-Pereira)  
<a href="https://github.com/ozsp12"><img src="https://cdn.simpleicons.org/github/888888" height="22" alt="GitHub" align="absmiddle"></a> **GitHub:** [https://github.com/ozsp12](https://github.com/ozsp12)  
<a href="https://br.linkedin.com/in/ozsp12">in</a> **LinkedIn:** [https://br.linkedin.com/in/ozsp12](https://br.linkedin.com/in/ozsp12)  
<a href="https://substack.com/@olsp1982"><img src="https://cdn.simpleicons.org/substack/FF6719" height="22" alt="Substack" align="absmiddle"></a> **Substack:** [https://substack.com/@olsp1982](https://substack.com/@olsp1982)  
<a href="https://medium.com/@ozsp12"><img src="https://cdn.simpleicons.org/medium/888888" height="22" alt="Medium" align="absmiddle"></a> **Medium:** [https://medium.com/@ozsp12](https://medium.com/@ozsp12)  
<a href="https://www.youtube.com/@ozlsp12"><img src="https://cdn.simpleicons.org/youtube/FF0000" height="22" alt="YouTube" align="absmiddle"></a> **YouTube (Education):** [https://www.youtube.com/@ozlsp12](https://www.youtube.com/@ozlsp12)  
<a href="https://www.youtube.com/@olsp1982"><img src="https://cdn.simpleicons.org/youtube/FF0000" height="22" alt="YouTube" align="absmiddle"></a> **YouTube (Research):** [https://www.youtube.com/@olsp1982](https://www.youtube.com/@olsp1982)  
<a href="https://x.com/ozsp12"><img src="https://cdn.simpleicons.org/x/888888" height="22" alt="X" align="absmiddle"></a> **X:** [https://x.com/ozsp12](https://x.com/ozsp12)
