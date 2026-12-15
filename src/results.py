"""Computed result sets shared by the machine-readable and TeX exporters."""
from itertools import combinations, combinations_with_replacement
import sympy as s
from geometry import (A, beta, D, F, I, J, P, X, Y, Z, eta, n, q, shift,
                      spatial, t, x, y, z)

CATALOG = {
    1: ("01_metric", "Metric and inverse", "metric"),
    2: ("02_christoffel", "Christoffel symbols", "christoffel"),
    3: ("03_riemann", "Riemann tensor", "riemann"),
    4: ("04_ricci", "Ricci tensor", "ricci"),
    5: ("05_einstein", "Einstein tensor", "einstein"),
    6: ("06_ricci_scalar", "Ricci scalar", "scalars"),
    7: ("07_weyl", "Weyl tensor", "weyl"),
    8: ("08_curvature_invariants", "Quadratic curvature invariants", "scalars"),
    9: ("09_bianchi", "Bianchi identities", "riemann"),
    10: ("10_stress_conservation", "Covariant divergences", "einstein"),
    11: ("11_shape_function", "Spherical profile", "expressions"),
    12: ("12_eulerian", "Eulerian normal", "kinematics"),
    13: ("13_extrinsic_curvature", "Extrinsic curvature", "kinematics"),
    14: ("14_expansion", "Expansion scalar", "kinematics"),
    15: ("15_shear", "Shear tensor", "kinematics"),
    16: ("16_vorticity", "Vorticity tensor", "kinematics"),
    17: ("17_raychaudhuri", "Raychaudhuri equation", "kinematics"),
    18: ("18_hamiltonian", "Hamiltonian constraint", "kinematics"),
    19: ("19_momentum", "Momentum constraints", "kinematics"),
    20: ("20_evolution", "Spatial evolution", "kinematics"),
    21: ("21_energy_density", "Eulerian energy density", "einstein"),
    22: ("22_integrated_energy", "Integrated Eulerian energy", "integrals"),
    23: ("23_weak_energy", "Weak energy condition", "einstein"),
    24: ("24_dominant_energy", "Dominant energy condition", "einstein"),
    25: ("25_null_energy", "Null energy condition", "einstein"),
    26: ("26_strong_energy", "Strong energy condition", "ricci"),
    27: ("27_axial_null_geodesics", "Axial null geodesics", "christoffel"),
    28: ("28_horizons", "Stationary axial roots", "roots"),
    29: ("29_global_hyperbolicity", "Causal speed and time function", "metric"),
    30: ("30_tidal_forces", "Tidal spectrum", "tides"),
    31: ("31_burgers", "Planar Burgers reduction", "einstein"),
    32: ("32_travel_times", "Travel times", "expressions"),
    33: ("33_oblique_geodesics", "Oblique null geodesic", "oblique"),
    34: ("34_adm_energy", "ADM surface integrand", "metric"),
}

FIGURES = {
    11: "shape", 14: "expansion_surface", 21: "wall_maps", 27: "local_cones",
    28: "outgoing_rays", 30: "tides", 32: "travel_time", 33: "oblique",
}


def tensor_sets(h):
    """Map each CSV quantity to its report number and its evaluated array.

    Covariant and mixed coordinate tensors and normal-frame tensors are kept
    separately. The same arrays feed both exporters, including all zeros.
    """
    return {
        "metric": {"g_down": (1, h.g), "g_up": (1, h.inverse)},
        "christoffel": {"Gamma_udd": (2, h.connection)},
        "riemann": {"R_uddd": (3, h.mixed), "R_dddd": (3, h.riemann),
                    "R_frame": (3, h.Rf)},
        "ricci": {"Ricci_dd": (4, h.ricci), "Ricci_frame": (4, h.Ric)},
        "einstein": {"G_dd": (5, h.einstein), "G_frame": (5, h.G),
                     "T_dd": (5, h.einstein/(8*s.pi)), "T_frame": (5, h.stress)},
        "weyl": {"C_dddd": (7, h.weyl), "C_frame": (7, h.Cf)},
        "kinematics": {"nabla_n": (12, h.grad_n), "K": (13, h.K),
                       "shear": (15, h.shear), "vorticity": (16, h.rotation),
                       "tidal": (30, h.tides), "lie_shift_K": (20, h.lie_K),
                       "normal_evolution_K": (20, h.evolution),
                       "momentum_column": (19, h.momentum), "stress_spatial": (20, h.S)},
        "frame": {"shift": (1, shift), "normal": (12, n), "coframe": (12, h.coframe)},
    }


def representatives(tensor, name):
    pairs = combinations(I, 2)
    return [(name+"_"+''.join(map(str, i+j)), tensor[i+j])
            for i, j in combinations_with_replacement(pairs, 2) if tensor[i+j] != 0]


def triangle(tensor, name):
    return [(f"{name}_{i}{j}", tensor[i, j]) for i, j in combinations_with_replacement(I, 2)]


def compact_invariants(h, audit):
    definitions = {s.Symbol("Q"): F, s.Symbol("U_y"): D(Y)-2*A*Y,
                   s.Symbol("U_z"): D(Z)-2*A*Z}
    pivots = [beta.diff(t, i) for i in spatial]
    eliminate = {deriv: s.solve(value-symbol, deriv)[0]
                 for (symbol, value), deriv in zip(definitions.items(), pivots)}
    rows = [(str(sym), val) for sym, val in definitions.items()]
    for (name, value), short in zip(h.invariants.items(), ("R", "I_R", "I_K", "I_C")):
        compact = s.expand(value.xreplace(eliminate))
        audit.zero(8, "Re-expand "+name.replace("_", " "), compact.xreplace(definitions)-value)
        rows.append((short, compact))
    return rows


def collect(h, audit, analytic):
    """Compute display quantities from the checked tensors, including both sides
    of the projection and evolution equations. All arrays retain exact entries.
    """
    K = h.K
    norm = s.trace(K*K)
    shear_norm = s.trace(h.shear.T*h.shear)
    contraction = (n.T*h.einstein*n)[0].expand()
    spatial_rhs = (s.trace(K)*K - 2*K*K - 8*s.pi*h.S
                   + 4*s.pi*(s.trace(h.S)-h.energy)*s.eye(3))
    constraints = s.Matrix([sum(K[j,i].diff(spatial[j]) for j in J)
                            - s.trace(K).diff(spatial[i]) for i in J])
    ray_rhs = -h.theta**2/3 - shear_norm + s.trace(h.rotation.T*h.rotation) - h.Ric[0,0]
    plane = s.Function("beta")(t, x)
    def restrict(expr):
        return s.expand(expr.subs(beta, plane).doit())

    v = s.Matrix([1, *s.symbols("u_x u_y u_z", real=True)])
    pi = s.Matrix(s.symbols("p_t p_x p_y p_z"))
    H = s.expand((pi.T*h.inverse*pi)[0]/2)
    eps = s.Symbol("epsilon", positive=True)
    velocities = [s.Matrix([1, d*(1-eps), 0, 0]) for d in (1, -1)]
    scale = s.Symbol("ell")
    plus, minus = h.axial
    tangent = s.Matrix([1, s.Symbol("u"), 0, 0])
    light_speeds = s.solve((tangent.T*h.g*tangent)[0], tangent[1])
    shear_eig = h.shear.xreplace({A:0, Y:scale, Z:0}).eigenvals()
    gauge = s.Function('u')(t)
    cyclic = [h.Rf[(0,)+i] for i in [(1,2,3), (2,3,1), (3,1,2)]]
    dt, dx, dy, dz = s.symbols("dt dx dy dz")
    differentials = s.Matrix([dt, dx, dy, dz])
    forms = h.coframe*differentials
    interval = sum(eta[i,i]*forms[i]**2 for i in I)
    audit.zero(1, "Interval from coframe and metric",
               [interval-(differentials.T*h.g*differentials)[0],
                interval+dt**2-(dx+beta*dt)**2-dy**2-dz**2])
    # Pick a non-trivial differential cycle before displaying the sum.
    candidates = []
    for idx, terms in h.cycles.items():
        values = [s.expand(term) for term in terms]
        if all(values):
            candidates.append((sum(s.count_ops(e) for e in values), idx, values))
    _, index, terms = min(candidates)
    metric_terms = h.g[1:,1:]
    spatial_gradient = shift.jacobian(spatial)
    curvature = -s.trace(h.K)
    results = {
        1: [("ds2", interval), ("g", h.g), ("inverse", h.inverse), ("det", h.g.det()),
            ("normal", n.T), ("normal_dual", (h.g*n).T), ("frame", P.T*h.g*P)],
        2: [("Gamma^"+str(i)+"_"+str(j)+str(k), val)
            for (i,j,k), val in h.connection.items() if j <= k and val != 0],
        3: representatives(h.Rf, "R"),
        4: triangle(h.Ric, "R"),
        5: triangle(h.G, "G"),
        6: [("Ric_diag", h.Ric.diagonal()), ("R", h.scalar),
            ("R_frame", s.trace(eta*h.Ric).expand()), ("Q", F), ("q", q),
            ("trace_G", s.trace(eta*h.G).expand()),
            ("R_uniform", h.scalar.subs(beta, gauge).doit())],
        7: representatives(h.Cf, "C"),
        8: compact_invariants(h, audit),
        9: [("R_0123", cyclic[0]), ("R_0231", cyclic[1]), ("R_0312", cyclic[2]),
            ("cyclic_sum", sum(cyclic)), ("cyclic_nonzero", sum(v!=0 for v in h.cyclic)),
            ("abcde", s.Matrix(index).T),
            ("term_1", terms[0]), ("term_2", terms[1]), ("term_3", terms[2]),
            ("differential_sum", sum(terms).expand()),
            ("differential_nonzero", sum(v!=0 for v in h.differential))],
        10: [("div_G", s.Matrix(h.divergence()).T),
             ("div_T", s.Matrix(h.divergence()).T/(8*s.pi)),
             *[(f"divRic_{w}", h.ricci_divergence[j]) for j,w in enumerate(X)],
             ("residual", (2*h.ricci_divergence-s.Matrix([h.scalar.diff(w) for w in X]))
              .applyfunc(s.expand).T)],
        11: [],
        12: [("coframe", h.coframe), ("normal", n.T), ("normal_dual", (h.g*n).T),
             ("norm", (n.T*h.g*n)[0].expand()), ("a", h.acceleration.T)],
        13: [("grad_beta", spatial_gradient), ("K", K),
             ("trace_K", s.trace(K)), ("norm2_K", norm),
             ("R_1212", h.Rf[1,2,1,2]), ("R_1213", h.Rf[1,2,1,3]),
             ("R_1313", h.Rf[1,3,1,3])],
        14: [("Theta", h.theta), ("minus_trace", curvature)],
        15: [("deformation", h.deform), ("sigma", h.shear),
             ("trace_sigma", s.trace(h.shear)), ("norm2_sigma", shear_norm),
             ("grad_example", s.Matrix([[0,scale,0]])), ("eigenvalues", s.Matrix(list(shear_eig)).T)],
        16: [("grad_n", h.grad_n), ("dn", h.grad_n-h.grad_n.T),
             ("omega", h.rotation), ("curl_beta",
              s.Matrix([spatial_gradient[i, j] - spatial_gradient[j, i]
                        for i,j in [(2,1), (0,2), (1,0)]]).T)],
        17: [("Theta", h.theta), ("D_Theta", D(h.theta)),
             ("shear2", shear_norm), ("rotation2", s.trace(h.rotation.T*h.rotation)),
             ("Ric_nn", h.Ric[0,0]), ("rhs", ray_rhs.expand()),
             ("residual", (D(h.theta)-ray_rhs).expand())],
        18: [("K", K), ("trace2", s.trace(K)**2), ("norm2", norm),
             ("constraint", s.trace(K)**2-norm), ("source", 16*s.pi*h.energy),
             ("residual", (s.trace(K)**2-norm-16*s.pi*h.energy).expand())],
        19: [("K", K), ("constraint", constraints), ("momentum", h.momentum),
             ("source", 8*s.pi*h.momentum),
             ("residual", (constraints-8*s.pi*h.momentum).T)],
        20: [("dt_K", K.diff(t)), ("Lie_K", h.lie_K), ("evolution", h.evolution),
             ("source", spatial_rhs.applyfunc(s.expand)),
             ("residual", (h.evolution-spatial_rhs).applyfunc(s.expand))],
        21: [("G_nn", contraction), ("E", h.energy)],
        22: [],
        23: [("E", h.energy)],
        24: [("flux_n", h.flux), ("flux_time", h.flux[0])],
        25: [("G_plus", h.null[0]), ("G_minus", h.null[1]),
             ("G_mean", s.expand(sum(h.null)/2))],
        26: [("norm_epsilon", (velocities[0].T*eta*velocities[0])[0].factor()),
             ("Ric_nn", h.Ric[0,0]),
             *[("Ric_limit"+str(i+1), s.expand((w.T*h.Ric*w)[0].subs(eps, 0)))
               for i, w in enumerate(velocities)]],
        27: [("speeds", s.Matrix(light_speeds).T), ("k_plus", plus[0].T),
             ("a_plus", plus[1].T), ("k_minus", minus[0].T), ("a_minus", minus[1].T)],
        28: [],
        29: [("g_inverse_tt", h.inverse[0,0]), ("tangent", v.T),
             ("norm", (v.T*h.g*v)[0].expand()), ("speeds", s.Matrix(light_speeds).T),
             ("normal_norm", (n.T*h.g*n)[0].expand()), ("spatial", metric_terms)],
        30: [("R_i0j0", h.tides), ("trace", s.trace(h.tides)),
             ("Ric_nn", h.Ric[0,0])],
        31: [("beta", plane), ("G_plane", h.G.applyfunc(restrict)),
             ("R_0101", restrict(h.Rf[0,1,0,1])), ("Q", restrict(F)),
             ("burgers", restrict(D(beta))),
             ("Q_linear", restrict(F).subs(plane, s.Function("H")(t)*x).doit())],
        32: [],
        33: [("H", H), ("dX", s.Matrix([H.diff(w) for w in pi]).T)],
        34: [("gamma", metric_terms), ("surface", h.boundary.T),
             ("surface_flux", h.boundary.dot(s.Matrix(s.symbols("s_x s_y s_z")))),
             ("E_ADM", h.boundary.dot(s.Matrix(s.symbols("s_x s_y s_z")))/(16*s.pi)),
             ("normal_energy", h.energy)],
    }
    for extra in [analytic, h.pointwise]:
        for number, rows in extra.items():
            results[number].extend(rows)
    audit.zero(31, "Burgers flux derivative", restrict(D(beta)).diff(x)-restrict(F))
    audit.zero(33, "Hamiltonian from inverse metric",
               2*H + (pi[0]-beta*pi[1])**2 - pi[1:,0].dot(pi[1:,0]))
    if results.keys() != CATALOG.keys() or not all(results.values()):
        raise RuntimeError("Missing computed expressions")
    return {number: [(name, s.sympify(value)) for name, value in rows]
            for number, rows in results.items()}

