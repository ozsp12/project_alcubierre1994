# The Alcubierre warp drive

This study reconstructs the spacetime proposed by Miguel Alcubierre in 1994 [1] using the $3+1$ formalism. How can the central observer follow a [timelike geodesic](guide/12_eulerian.pdf) with an arbitrarily prescribed coordinate velocity? How do the coordinate and Eulerian components of the [Einstein tensor](guide/05_einstein.pdf) differ? Which parts of the moving wall can a [light signal from the center](guide/28_horizons.pdf) reach?

The analysis takes the geometry as given and assumes constant bubble speed when locating stationary horizons. The physical source, formation and dynamical stability of the bubble lie outside its scope.

## Geometry and Eulerian observers

We use $G=c=1$, signature $(-,+,+,+)$ and $\Lambda=0$. With Euclidean spatial slices, unit lapse and a shift along the $x$ axis, Alcubierre's [metric](guide/01_metric.pdf) takes the form

$$
ds^2=-dt^2+(dx+\beta\,dt)^2+dy^2+dz^2,\qquad
\beta=\beta^x=-v_s(t)f(r_s).
$$

The center moves with coordinate velocity $v_s=\dot x_s$. The [shape function](guide/11_shape_function.pdf) $f$ depends on $r_s^2=\xi^2+y^2+z^2$, where $\xi=x-x_s(t)$. For Eulerian observers with four-velocity $n=\partial_t-\beta\partial_x$, the [expansion](guide/14_expansion.pdf) and [energy density](guide/21_energy_density.pdf) are

$$
\Theta=-\partial_x\beta,\qquad
\mathcal E=\frac{G_{ab}n^a n^b}{8\pi}
=-\frac{(\partial_y\beta)^2+(\partial_z\beta)^2}{32\pi}.
$$

![Expansion and Eulerian energy density through the bubble center. P is on the forward axis and Q is on the equator.](assets/figures/wall_maps.png)

*Cross section at $z=0$ for $v_s=1$ and $\sigma R=8$.* At P the longitudinal gradient produces contraction while the energy density vanishes. At Q the expansion vanishes and the energy density is most negative on the same sphere.

The [study guide](guide/README.md) contains 34 independent lessons. Each pairs a [reading question](guide/tex/README.md) with a derivation and a physical interpretation. From the repository root, run `python guide/build_lessons.py 05` to compile the Einstein tensor lesson or `python guide/build_lessons.py` to rebuild all 34 individual PDFs. The [Python scripts](src/run.py) independently produce [LaTeX sources](assets/tex/), [calculation reports](assets/pdf/) and [component data](assets/data/). The [verification results](assets/data/verification.csv) give residuals and tolerances for the tensor identities and numerical experiments. The [regression tests](src/test_calculations.py) include [exact comparisons](assets/data/probes.csv) at three points for a polynomial shift.

## Reference

[1] M. Alcubierre, “The warp drive: hyper-fast travel within general relativity,” *Classical and Quantum Gravity* **11** (5), L73–L77 (1994). [DOI 10.1088/0264-9381/11/5/001](https://doi.org/10.1088/0264-9381/11/5/001) · [Open preprint](https://arxiv.org/abs/gr-qc/0009013)

## About the author

**Dr. Osvaldo L. Santos-Pereira**  
Physics Institute, Universidade Federal do Rio de Janeiro (UFRJ), Rio de Janeiro, Brazil.

[olsp@if.ufrj.br](mailto:olsp@if.ufrj.br) · [Academic website](https://ozsp12.github.io/) · [ORCID](https://orcid.org/0000-0003-2231-517X) · [Lattes CV](http://lattes.cnpq.br/6730251976463283) · [Google Scholar](https://scholar.google.com/citations?user=HIZp0X8AAAAJ&hl=en) · [ResearchGate](https://www.researchgate.net/profile/Osvaldo-Santos-Pereira)
