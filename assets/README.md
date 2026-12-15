# Calculations and teaching material

[Study guide](guide/alcubierre_study_guide.pdf) · [LaTeX](guide/alcubierre_study_guide.tex) · [BibTeX](guide/alcubierre_references.bib) · [Full test results](data/verification.csv) · [Reproduction instructions](../src/README.md)

The first five PDFs follow the construction of spacetime curvature. Start with [01 Metric and inverse](01_metric.pdf), then read [02 Christoffel symbols](02_christoffel.pdf), [03 Riemann curvature](03_riemann.pdf), [04 Ricci tensor](04_ricci.pdf) and [05 Einstein tensor](05_einstein.pdf). Each PDF states its own conventions, calculation, tests and command to reproduce it.

## Section 12 research taskboard

The task numbers preserve the research plan from Section 12 of the original discussion. The PDF numbers follow the calculation order. The [public teaching manuscript](guide/alcubierre_study_guide.pdf) has its own section numbering. A completed task refers to the calculation or argument in the linked material and its stated hypotheses.

| ID | Investigation | Verification and evidence | Status |
| --- | --- | --- | --- |
| T01 | Critical reading of [Alcubierre (1994)](https://doi.org/10.1088/0264-9381/11/5/001) | [Reading plan, p. 3](guide/alcubierre_study_guide.pdf#page=3) · [14 Expansion sign](14_expansion.pdf) · [32 Travel times](32_travel_times.pdf) | [done] |
| T02 | Metric, inverse and determinant | [01 Metric](01_metric.pdf) · [12 Eulerian frame](12_eulerian.pdf) | [done] |
| T03 | Shape function and limiting behavior | [11 Smooth wall and limits](11_shape_function.pdf) | [done] |
| T04 | Extrinsic curvature and expansion | [13 Extrinsic curvature](13_extrinsic_curvature.pdf) · [14 Expansion](14_expansion.pdf) | [done] |
| T05 | Hamiltonian constraint and energy density | [18 Hamiltonian constraint](18_hamiltonian.pdf) · [21 Eulerian density](21_energy_density.pdf) | [done] |
| T06 | Integrated negative energy | [22 Volume integral](22_integrated_energy.pdf) · [34 Energy at spatial infinity](34_adm_energy.pdf) | [done] |
| T07 | Complete Christoffel symbols | [02 Connection](02_christoffel.pdf) · [64 entries](data/christoffel.csv) | [done] |
| T08 | Complete Riemann and Ricci tensors | [03 Riemann](03_riemann.pdf) · [04 Ricci](04_ricci.pdf) · [06 Ricci scalar](06_ricci_scalar.pdf) | [done] |
| T09 | Complete Einstein tensor | [05 Einstein tensor](05_einstein.pdf) · [Source and curvature arrays](data/einstein.csv) | [done] |
| T10 | Momentum constraints and evolution equations | [19 Momentum](19_momentum.pdf) · [20 Evolution](20_evolution.pdf) | [done] |
| T11 | Raychaudhuri equation, shear and vorticity | [15 Shear](15_shear.pdf) · [16 Vorticity](16_vorticity.pdf) · [17 Raychaudhuri equation](17_raychaudhuri.pdf) | [done] |
| T12 | Pointwise classical energy conditions | [23 Weak](23_weak_energy.pdf) · [24 Dominant](24_dominant_energy.pdf) · [25 Null](25_null_energy.pdf) · [26 Strong](26_strong_energy.pdf) | [done] |
| T13 | Null geodesics and causal horizons | [27 Axial rays](27_axial_null_geodesics.pdf) · [28 Stationary horizons](28_horizons.pdf) · [29 Cauchy surfaces](29_global_hyperbolicity.pdf) · [33 Oblique ray](33_oblique_geodesics.pdf) | [done] |
| T14 | Curvature invariants and tidal forces | [07 Weyl tensor](07_weyl.pdf) · [08 Invariants](08_curvature_invariants.pdf) · [30 Tidal forces](30_tidal_forces.pdf) | [done] |
| T15 | Reduction to the Burgers equation | [31 Smooth planar vacuum sector](31_burgers.pdf) | [done] |
| T16 | Symbolic verification in Python | [09 Bianchi identities](09_bianchi.pdf) · [10 Stress conservation](10_stress_conservation.pdf) · [All checks](data/verification.csv) | [done] |
| T17 | Numerical simulations and visualizations | [22 Quadrature](22_integrated_energy.pdf) · [28 Axial rays](28_horizons.pdf) · [30 Tidal spectrum](30_tidal_forces.pdf) · [33 Oblique ray](33_oblique_geodesics.pdf) · [Figures](figures/) | [done] |
| T18 | Self-contained pedagogical manuscript | [Reading Alcubierre](guide/alcubierre_study_guide.pdf) · [Exercises and solutions, pp. 20–22](guide/alcubierre_study_guide.pdf#page=20) | [done] |

## Reading the evidence

The PDFs display symmetry representatives for long tensors. The comma-separated tables retain the zeros and the symmetry-related entries. Indices in the coordinate arrays run over $t,x,y,z$. In the orthonormal arrays they run over $n,\partial_x,\partial_y,\partial_z$. Import the index column as text to preserve leading zeros.

| Computed quantity | Data files |
| --- | --- |
| Metric and connection | [Metric and inverse](data/metric.csv) · [Christoffel symbols](data/christoffel.csv) |
| Curvature and stresses | [Riemann](data/riemann.csv) · [Ricci](data/ricci.csv) · [Einstein and stress tensors](data/einstein.csv) · [Weyl](data/weyl.csv) |
| Projections and contractions | [Kinematics](data/kinematics.csv) · [Scalar expressions](data/scalars.csv) |
| Energy and tides | [Two quadratures](data/integrals.csv) · [Tidal eigenvalues](data/tides.csv) |
| Light propagation | [Stationary roots](data/roots.csv) · [Axial trajectories](data/rays.csv) · [Oblique trajectory](data/oblique.csv) |
| Test evidence | [Residuals and tolerances by PDF number](data/verification.csv) |

The symbolic checks test exact identities. The numerical results refer to the sampled parameter values. The existence of Cauchy surfaces in note 29 follows from an analytic argument on the stated domain. The code verifies the local metric identities used in that argument.
