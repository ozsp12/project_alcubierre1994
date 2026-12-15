# Reading Alcubierre

This study guide follows [Alcubierre’s 1994 letter](../../README.md#reference). The [guide PDFs](../) and the editable LaTeX sources in this directory share the same filenames apart from the extension. For example, [03_riemann.tex](03_riemann.tex) produces [03_riemann.pdf](../03_riemann.pdf). Each section starts from the original calculation sheet and can be revised independently.

The [Python calculations](../../src/run.py) write only to [assets](../../assets/). For the Riemann tensor, compare the [generated TeX](../../assets/tex/03_riemann.tex), [full report](../../assets/pdf/03_riemann.pdf) and [component data](../../assets/data/riemann.csv). The guide preserves the checks from its last revision. The [verification table](../../assets/data/verification.csv) and [regression results](../../assets/test_results.csv) record the latest full calculation.

## Revising a section

From `guide/tex/`, compile the section with pdfLaTeX and move the resulting PDF up one directory. For example, to update the Riemann tensor section, run

```sh
pdflatex -halt-on-error 03_riemann.tex && mv 03_riemann.pdf ../
```

Sections with plots use the [computed figures](../../assets/figures/). Rebuilding the calculations leaves the guide sources and PDFs unchanged.

From the repository root, `python src/run.py` rebuilds the computational results and `python src/run.py --verify` checks them. To print the freshly calculated TeX for the Riemann tensor directly to standard output, run `python src/run.py --print-tex 3`.

## Questions on the original letter

1. **L73.** How can opposite [local light rays](../../assets/figures/local_cones.png) have [coordinate velocities](../27_axial_null_geodesics.pdf) of the same sign?
2. **Eqs. (1)–(5), (8).** At $|\beta|=1$, which [metric component](../01_metric.pdf) vanishes, $g_{tt}$ or $g^{tt}$?
3. **Eqs. (6)–(7).** How does $\sigma R$ affect the [profile and its radial derivative](../../assets/figures/shape.png) at the wall?
4. **Eqs. (8), (13), (18).** Which [connection terms](../02_christoffel.pdf) cancel the coordinate acceleration of the [central observer](../12_eulerian.pdf)?
5. **Eqs. (14)–(17).** What [time](../32_travel_times.pdf) does each clock record along the [prescribed trajectory](../../assets/data/trip.csv)?
6. **Eqs. (11)–(12).** Why does the [expansion](../14_expansion.pdf) change sign across the [equatorial plane](../../assets/figures/expansion_surface.png)?
7. **Eqs. (9)–(11), (19).** Which terms in the [extrinsic curvature](../13_extrinsic_curvature.pdf) cancel in the [Hamiltonian constraint](../18_hamiltonian.pdf)?
8. **Eqs. (18)–(19).** Where on a sphere of fixed radius is the [Eulerian energy density](../21_energy_density.pdf) most negative?
9. **L77.** Which of the [weak](../23_weak_energy.pdf), [dominant](../24_dominant_energy.pdf), [null](../25_null_energy.pdf) and [strong](../26_strong_energy.pdf) energy conditions can a single timelike observer rule out directly?
10. **Eq. (19).** How does the [volume integral](../22_integrated_energy.pdf) depend on wall thickness, and why can the [ADM surface integral](../34_adm_energy.pdf) vanish?
11. **Eq. (8).** How do [stationary roots](../28_horizons.pdf) constrain [axial rays](../../assets/figures/outgoing_rays.png)? How does an [oblique ray](../33_oblique_geodesics.pdf) depart from the axis?
12. **L74, L77.** How do the [time function and causal speed bound](../29_global_hyperbolicity.pdf) distinguish a short round trip from a closed causal curve?

## Further calculations

- How do [shear](../15_shear.pdf) and [vorticity](../16_vorticity.pdf) enter the [Raychaudhuri equation](../17_raychaudhuri.pdf)? Compare the [tidal spectrum](../30_tidal_forces.pdf) with the normal projection of the Ricci tensor.
- Contract the [Riemann tensor](../03_riemann.pdf) to obtain the [Ricci tensor](../04_ricci.pdf) and [scalar curvature](../06_ricci_scalar.pdf). Check the [Einstein tensor](../05_einstein.pdf) against the [momentum constraints](../19_momentum.pdf) and [spatial evolution](../20_evolution.pdf). Relate the [Weyl tensor](../07_weyl.pdf) to the [curvature invariants](../08_curvature_invariants.pdf) and the [Bianchi identities](../09_bianchi.pdf) to [stress conservation](../10_stress_conservation.pdf).
- How does the shift convention determine the sign of the nonlinear term in the [planar Burgers equation](../31_burgers.pdf)?
- Compare the [two radial quadratures](../../assets/data/integrals.csv) before estimating the thin-wall error. Repeat the comparison for [stationary roots](../../assets/data/roots.csv) and [axial trajectories](../../assets/data/rays.csv).
