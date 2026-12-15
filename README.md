# The Alcubierre warp drive

This study reconstructs the spacetime proposed by Miguel Alcubierre in 1994 [1] using the $3+1$ formalism. How can the central observer follow a [timelike geodesic](guide/12_eulerian.pdf) with an arbitrarily prescribed coordinate velocity? What [stress tensor](guide/05_einstein.pdf) does the geometry require? Which parts of the moving wall can a [light signal from the center](guide/28_horizons.pdf) reach?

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
\mathcal E=T_{ab}n^a n^b
=-\frac{(\partial_y\beta)^2+(\partial_z\beta)^2}{32\pi}.
$$

![Expansion and Eulerian energy density through the bubble center. P is on the forward axis and Q is on the equator.](guide/figures/wall_maps.png)

*Cross section at $z=0$ for $v_s=1$ and $\sigma R=8$.* At P the longitudinal gradient produces contraction while the energy density vanishes. At Q the expansion vanishes and the energy density is most negative on the same sphere.

## Reading Alcubierre

<details>
<summary>Study questions and calculations for the 1994 letter</summary>

1. **L73.** How can opposite [local light rays](guide/figures/local_cones.png) have [coordinate velocities](guide/27_axial_null_geodesics.pdf) of the same sign?
2. **Eqs. (1)–(5), (8).** At $|\beta|=1$, which [metric component](guide/01_metric.pdf) vanishes, $g_{tt}$ or $g^{tt}$?
3. **Eqs. (6)–(7).** How does $\sigma R$ affect the [profile and its radial derivative](guide/figures/shape.png) at the wall?
4. **Eqs. (8), (13), (18).** Which [connection terms](guide/02_christoffel.pdf) cancel the coordinate acceleration of the [central observer](guide/12_eulerian.pdf)?
5. **Eqs. (14)–(17).** What [time](guide/32_travel_times.pdf) does each clock record along the [prescribed trajectory](assets/data/trip.csv)?
6. **Eqs. (11)–(12).** Why does the [expansion](guide/14_expansion.pdf) change sign across the [equatorial plane](guide/figures/expansion_surface.png)?
7. **Eqs. (9)–(11), (19).** Which terms in the [extrinsic curvature](guide/13_extrinsic_curvature.pdf) cancel in the [Hamiltonian constraint](guide/18_hamiltonian.pdf)?
8. **Eqs. (18)–(19).** Where on a sphere of fixed radius is the [Eulerian energy density](guide/21_energy_density.pdf) most negative?
9. **L77.** Which of the [weak](guide/23_weak_energy.pdf), [dominant](guide/24_dominant_energy.pdf), [null](guide/25_null_energy.pdf) and [strong](guide/26_strong_energy.pdf) energy conditions can a single timelike observer rule out directly?
10. **Eq. (19).** How does the [volume integral](guide/22_integrated_energy.pdf) depend on wall thickness, and why can the [ADM surface integral](guide/34_adm_energy.pdf) vanish?
11. **Eq. (8).** How do [stationary roots](guide/28_horizons.pdf) constrain [axial rays](guide/figures/outgoing_rays.png)? How does an [oblique ray](guide/33_oblique_geodesics.pdf) depart from the axis?
12. **L74, L77.** How do the [time function and causal speed bound](guide/29_global_hyperbolicity.pdf) distinguish a short round trip from a closed causal curve?

**Further calculations**

- How do [shear](guide/15_shear.pdf) and [vorticity](guide/16_vorticity.pdf) enter the [Raychaudhuri equation](guide/17_raychaudhuri.pdf)? Compare the [tidal spectrum](guide/30_tidal_forces.pdf) with the normal projection of the Ricci tensor.
- Contract the [Riemann tensor](guide/03_riemann.pdf) to obtain the [Ricci tensor](guide/04_ricci.pdf) and [scalar curvature](guide/06_ricci_scalar.pdf). Check the [Einstein tensor](guide/05_einstein.pdf) against the [momentum constraints](guide/19_momentum.pdf) and [spatial evolution](guide/20_evolution.pdf). Relate the [Weyl tensor](guide/07_weyl.pdf) to the [curvature invariants](guide/08_curvature_invariants.pdf) and the [Bianchi identities](guide/09_bianchi.pdf) to [stress conservation](guide/10_stress_conservation.pdf).
- How does the shift convention determine the sign of the nonlinear term in the [planar Burgers equation](guide/31_burgers.pdf)?
- Compare the [two radial quadratures](assets/data/integrals.csv) before estimating the thin-wall error. Repeat the comparison for [stationary roots](assets/data/roots.csv) and [axial trajectories](assets/data/rays.csv).

</details>

The [Python calculations](src/run.py) generate the [LaTeX sources](assets/tex/) and record each [symbolic expression](assets/data/expressions.csv) in SymPy and LaTeX. Each report lists the [checks](assets/data/verification.csv), their tolerances and the largest absolute [residuals](assets/data/residuals.csv). The [regression tests](src/test_calculations.py) include an independent [component comparison](assets/data/probes.csv) at three points for a polynomial shift. The [test results](assets/test_results.csv) record each successful check as `PASS`.

## Reference

[1] M. Alcubierre, “The warp drive: hyper-fast travel within general relativity,” *Classical and Quantum Gravity* **11** (5), L73–L77 (1994). [DOI 10.1088/0264-9381/11/5/001](https://doi.org/10.1088/0264-9381/11/5/001) · [Open preprint](https://arxiv.org/abs/gr-qc/0009013)

## About the author

**Dr. Osvaldo L. Santos-Pereira**  
Physics Institute, Universidade Federal do Rio de Janeiro (UFRJ), Rio de Janeiro, Brazil.

[olsp@if.ufrj.br](mailto:olsp@if.ufrj.br) · [Academic website](https://ozsp12.github.io/) · [ORCID](https://orcid.org/0000-0003-2231-517X) · [Lattes CV](http://lattes.cnpq.br/6730251976463283) · [Google Scholar](https://scholar.google.com/citations?user=HIZp0X8AAAAJ&hl=en) · [ResearchGate](https://www.researchgate.net/profile/Osvaldo-Santos-Pereira)
