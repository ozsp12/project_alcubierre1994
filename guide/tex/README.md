# Reading Alcubierre

These [34 study notes](../) accompany [Alcubierre’s 1994 letter](../../README.md#reference). Each begins with a question. **Definition** identifies the object of interest. **Convention** fixes the signs, basis and assumptions. **Calculation** develops the argument, **Results** interprets it and **Verification** provides a check that can be worked by hand.

## Reading tensor components

The [metric](../01_metric.pdf) fixes the sign of the shift. In the [connection matrices](../02_christoffel.pdf) the upper index selects the matrix and the lower indices select its row and column. For [Riemann](../03_riemann.pdf) and [Weyl](../07_weyl.pdf), each axis instead carries an antisymmetric index pair. Reversing one pair changes the sign, reversing both preserves it, and repeating either index within a pair gives zero. The Riemann note also shows how to raise the first index.

The [Ricci](../04_ricci.pdf) and [Einstein](../05_einstein.pdf) notes give both bases. In [einstein.csv](../../assets/data/einstein.csv), `G_dd` denotes coordinate components and `G_frame` the Eulerian orthonormal components. The common spatial block is written once. The [coframe](../12_eulerian.pdf) relates these descriptions. Compare the [tidal matrix](../30_tidal_forces.pdf) with the upper left block of the Eulerian Riemann array, remembering the factor of four in that array.

For the spatial tensors, follow the normal gradient through [extrinsic curvature](../13_extrinsic_curvature.pdf), [shear](../15_shear.pdf) and [vorticity](../16_vorticity.pdf). The [momentum constraint](../19_momentum.pdf) and [evolution equation](../20_evolution.pdf) give two applications. Each PDF contains the formulas used in its derivation. The linked calculation record supplies the symbolic and numerical checks.

## Revising a section

Edit the corresponding source here. The [shared style](alcubierre.sty) sets the typography and links each note to its calculation record. From `guide/tex/`, compile twice to resolve equation references. For example, the following commands compile [05_einstein.tex](05_einstein.tex) and update its PDF without leaving auxiliary files in the guide.

```sh
build=$(mktemp -d)
pdflatex -halt-on-error -output-directory="$build" 05_einstein.tex &&
pdflatex -halt-on-error -output-directory="$build" 05_einstein.tex &&
cp "$build/05_einstein.pdf" ../
```

The [Python scripts](../../src/run.py) write exclusively to [assets](../../assets/), including the [figures](../../assets/figures/) used here. From the repository root, `python src/run.py` rebuilds the reports. Use `python src/run.py --verify` to check the recorded hashes and repeat the calculations, or `python src/run.py --print-tex 5` to inspect the [computed LaTeX](../../assets/tex/05_einstein.tex). The [verification table](../../assets/data/verification.csv) lists residuals and tolerances. The [regression results](../../assets/test_results.csv) cover the calculations and their export.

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
- Contract the [Riemann tensor](../03_riemann.pdf) to obtain the [Ricci tensor](../04_ricci.pdf) and [scalar curvature](../06_ricci_scalar.pdf). Check the [Einstein tensor](../05_einstein.pdf) against the [momentum constraints](../19_momentum.pdf) and [spatial evolution](../20_evolution.pdf). Relate the [Weyl tensor](../07_weyl.pdf) to the [curvature invariants](../08_curvature_invariants.pdf) and the [Bianchi identities](../09_bianchi.pdf) to [the divergence of the Einstein tensor](../10_contracted_bianchi.pdf).
- How does the shift convention determine the sign of the nonlinear term in the [planar Burgers equation](../31_burgers.pdf)?
- Compare the [two radial quadratures](../../assets/data/integrals.csv) before estimating the thin-wall error. Repeat the comparison for [stationary roots](../../assets/data/roots.csv) and [axial trajectories](../../assets/data/rays.csv).
