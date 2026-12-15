"""Profile limits, angular/radial integrals, worldlines and optical experiments."""
from itertools import product
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
import sympy as s
from geometry import A, beta, I, X, q, t, x, y, z


def f(u, k=8.0):
    """Dimensionless radial profile, u = r/R, k = sigma R."""
    return (np.tanh(k*(u+1))-np.tanh(k*(u-1)))/(2*np.tanh(k))


def df(u, k=8.0):
    """Derivative with respect to u, using sech² = 1 - tanh²."""
    return k*(np.tanh(k*(u-1))**2-np.tanh(k*(u+1))**2)/(2*np.tanh(k))


def half_limit(v, k):
    """Positive stationary axial root for v > 1 (moderate k)."""
    if v <= 1:
        raise ValueError("A finite forward root requires v > 1.")
    return np.arccosh((np.cosh(2*k)+v)/(v-1))/(2*k)


TRIP = (100, 1, s.Rational(4, 5), 4)


def trip(audit):
    distance, _, _, acceleration = TRIP
    half = np.sqrt(distance/acceleration)
    times = np.linspace(0., 2*half, 101)
    velocities = acceleration*np.minimum(times, 2*half-times)
    position = np.r_[0., np.cumsum(np.diff(times)*(velocities[1:]+velocities[:-1])/2)]
    audit.bound(32, "Integrated travel distance", [position[-1]-distance], 1e-11)
    return list(zip(times, velocities, position))


def analytic(geometry, audit):
    zero = audit.zero
    r, k, v, R = s.symbols("r kappa v_s R", positive=True)
    c, u, w = s.symbols("x_s u w", real=True)
    C = s.cosh(2*k)
    shape = (C+1)/(C+s.cosh(2*k*u))
    raw = (s.tanh(k*(u+1))-s.tanh(k*(u-1)))/(2*s.tanh(k))
    zero(11, "Profile identity", s.cancel((raw-shape).rewrite(s.exp).expand()))
    zero(11, "Central value, slope and far limit", [
        shape.subs(u, 0)-1, shape.diff(u).subs(u, 0), s.limit(raw, u, s.oo)])
    zero(11, "Thin wall at half radius, wall and twice radius",
         (s.limit(raw.subs(u, p), k, s.oo)-goal
          for p, goal in [(s.Rational(1, 2), 1), (1, s.Rational(1, 2)), (2, 0)]))
    zero(11, "Wall height", shape.subs(u, 1)-(1+1/C)/2)
    profile_shift = -v*shape
    tangent = s.Matrix([1, v, 0, 0])
    clock_squared = -(tangent.T*geometry.g*tangent)[0]
    center = s.sqrt(clock_squared.subs(beta, profile_shift.subs(u, 0)).expand())
    zero(11, "Original center shift sign", profile_shift.subs(u, 0)+v)
    zero(12, "Central proper time", center-1)
    radius = s.sqrt((x-c)**2+y**2+z**2)
    profile = s.Function("f")
    b = -v*profile(radius)
    prime = profile(r).diff(r).subs(r, radius)
    theta = geometry.theta.subs(beta, b).doit()
    zero(14, "Chain rule at fixed center", theta-v*(x-c)*prime/radius)
    zero(14, "Oddness about center", theta+theta.subs(x, 2*c-x))
    zero(14, "Odd angular integral of expansion", s.integrate(w, (w, -1, 1)))
    # Derive the radial density from the Einstein projection computed for
    # the general shift. Its coefficient is independent of the profile.
    density_per_q = s.cancel(geometry.energy/q)
    qr = q.subs(beta, b).doit()
    density = geometry.energy.subs(beta, b).doit()
    zero(21, "Spherical density", s.cancel(qr-v**2*(y*y+z*z)*prime**2/radius**2))
    zero(21, "Angular identity", s.cancel(qr+b.diff(x)**2-v*v*prime**2))
    angular = 2*s.pi*s.integrate(1-w*w, (w, -1, 1))
    factor = s.integrate(1-w*w, (w, -1, 1))  # w = tanh(sigma (r - R))
    zero(22, "Solid angle and boundary layer coefficient",
         [angular-8*s.pi/3, factor-4*s.Rational(1, 3), angular*factor/(32*s.pi*4)-s.S.One/36])
    # At the equator, the normal has negative energy for any nonzero speed.
    L = s.symbols("L", positive=True)
    wall_q = v**2*shape.diff(u).subs(u, 1)**2/R**2
    if wall_q.is_positive is not True:
        raise ArithmeticError("Strict positivity at the equator was not established")
    zero(23, "Equator squared gradient", wall_q-(v*k*(1+C)*s.sinh(2*k)/(2*R*C**2))**2)
    cosine = s.Symbol("c_H")
    roots = s.solve(1-v*(1-(1+C)/(C+cosine)), cosine)
    if len(roots) != 1:
        raise ArithmeticError("Non-unique horizon equation")
    root = s.acosh(roots[0])/(2*k)
    zero(28, "Root equation in cosh form", s.cancel(1-v*(1-(1+C)/(C+roots[0]))))
    a, d, speed = s.symbols("a d v0", positive=True)
    half_time = s.Symbol("h", positive=True)
    middle_distance = 2*s.integrate(a*t, (t, 0, half_time))
    h, = s.solve(middle_distance-L, half_time)
    coast_rate = s.sqrt(clock_squared.subs({beta: 0, v: speed}))
    duration = 2*(d/speed+h)
    proper = 2*(d*coast_rate/speed+h*center)
    zero(32, "Distance and end-leg limits", [
        2*s.integrate(a*t, (t, 0, h))-L,
        s.limit(duration, a, s.oo)-2*d/speed,
        s.limit(proper, a, s.oo)-2*d*s.sqrt(1-speed**2)/speed,
        s.diff(duration-proper, a)])
    example = dict(zip((L, d, speed, a), TRIP))
    zero(32, "Worked one-way example", [duration.subs(example)-s.Rational(25, 2),
                                         proper.subs(example)-s.Rational(23, 2)])
    decay = [s.limit(raw, u, s.oo), s.limit(u**2*raw.diff(u), u, s.oo)]
    zero(34, "Decay of the shape and its derivative", decay)
    # Record the calculated expressions themselves for export and typesetting.
    delta = s.Symbol("xi", real=True)
    rho = s.Symbol("r_s", positive=True)
    fprime = s.Symbol("fprime")
    radial = {prime: fprime, radius: rho, radius**2: rho**2,
              radius**(-1): 1/rho, radius**(-2): 1/rho**2}
    radial_theta = theta.xreplace(radial).subs(x, delta+c)
    radial_q = qr.xreplace(radial)
    zero(14, "Radial contraction", radial_theta.subs({delta:x-c, rho:radius, fprime:prime})-theta)
    zero(21, "Radial projection", radial_q.subs({rho:radius, fprime:prime})-qr)
    zero(21, "Profile substitution in the energy projection", density-density_per_q*qr)
    return {
        1: [("beta", -v*profile(rho))],
        11: [("f(u)", raw), ("beta_s", profile_shift), ("f_u", shape.diff(u)),
             ("f(0)", shape.subs(u, 0)), ("f(1)", shape.subs(u, 1)),
             ("f_infty", decay[0])],
        12: [("beta_c", profile_shift.subs(u, 0)), ("tau_t", center)],
        14: [("xi", x-c), ("r_s", radius.subs(x, delta+c)),
             ("fprime", profile(r).diff(r)), ("Theta_s", radial_theta),
             ("Theta_reflected", radial_theta.subs(delta, -delta))],
        21: [("r_s", radius), ("fprime", profile(r).diff(r)),
             ("q_s", s.factor(radial_q)), ("E_s", s.factor(density.xreplace(radial)))],
        22: [("Omega_eff", angular), ("I_wall", factor),
             ("E_radial", density_per_q*v**2*angular*s.Integral(
                r**2*profile(r).diff(r)**2, (r, 0, s.oo))),
             ("E_thin", density_per_q*v**2*R*k*angular*factor/4)],
        23: [("q_eq", wall_q), ("E_eq", density_per_q*wall_q),
             ("positive(q_eq)", wall_q.is_positive)],
        28: [("du/dtau", 1-v-profile_shift), ("u_H", root)],
        32: [("h", h), ("v_peak", a*h), ("duration", duration), ("tau", proper),
             ("duration_example", duration.subs(example)), ("tau_example", proper.subs(example)),
             ("duration_infty", s.limit(duration, a, s.oo)),
             ("tau_infty", s.limit(proper, a, s.oo))],
        34: [("f_infty", decay[0]), ("slope_infty", decay[1])],
    }


def integrals(audit):
    rows = []
    for k in (2, 4, 8, 16, 32):
        def weight(w):
            return (1+w/k)**2*df(1+w/k, k)**2/k
        value = quad(weight, -k, 40, points=[0], epsabs=1e-12, epsrel=1e-12)[0]
        # Separate hyperbolic expression, dimensionless radius, infinite interval.
        C = np.cosh(2*k)

        def independent(u):
            e = np.exp(-2*k*u)
            derivative = -4*k*(1+C)*e*(1-e**2)/(1+2*C*e+e**2)**2
            return (u*derivative)**2

        second = sum(quad(independent, lo, hi, epsabs=1e-12, epsrel=1e-12)[0]
                     for lo, hi in [(0., 1.), (1., np.inf)])
        rows.append([k, value, second, value/12, k/36, 100*abs(value-k/3)/value])
    audit.bound(22, "Radial integrals in two variables", (v-b for _, v, b, *_ in rows), 1e-10)
    audit.bound(22, "Reference at kappa = 8", [rows[2][1]-2.68010399948112], 1e-11)
    return rows


def axial(audit):
    times = np.linspace(0, 3, 121)
    rows, roots = [], []
    for v in (1.2, 1.5, 2.0, 5.0):
        for k in (2, 4, 8):
            root = brentq(lambda u: 1-v*(1-f(u, k)), 0., 4., xtol=1e-14)
            roots.append([v, k, root, half_limit(v, k), v*df(root, k)])
    audit.bound(28, "Stationary root versus bisection and interpolation",
                (u-b for _, _, u, b, _ in roots), 2e-13)
    if any(rate >= 0 for *_, rate in roots):
        raise ArithmeticError("Forward root is not attracting")
    for v, start in product((.6, 2.), (0., .4, 1.45)):
        def rhs(time, u):
            beta_x_component = -v*f(abs(u), 4)
            return 1-beta_x_component-v
        solves = [solve_ivp(rhs, (0., 3.), [start], method=method, t_eval=times,
                            rtol=1e-10, atol=1e-12, max_step=.018)
                  for method in ("DOP853", "RK45")]
        if not all(sol.success for sol in solves):
            raise ArithmeticError("Axial integration failed")
        path, check = (sol.y[0] for sol in solves)
        audit.bound(28, f"Axial solvers v={v:g}, initial offset {start:g}", path-check, 1e-8)
        if v > 1 and np.min((start-half_limit(v, 4))*(path-half_limit(v, 4))) < -1e-11:
            raise ArithmeticError("Ray crossed the stationary limit")
        rows.extend([v, 4, start, tau, pos, pos2] for tau, pos, pos2 in zip(times, path, check))
    return rows, roots


def geodesic(h, audit):
    """Independent 4D affine integrations with an oblique ray at the center.

    Coordinates are inertial at infinity and R=1. The canonical momentum is
    p=g k. Initial k=n+e with |e|=1, so the ray is null by construction.
    """
    speed, k = .6, 4.
    def field(pos):
        time, x0, y0, z0 = pos
        rel = np.array([x0-speed*time, y0, z0])
        radius = np.linalg.norm(rel)
        grad = -speed*df(radius, k)*rel/radius if radius else np.zeros(3)
        return -speed*f(radius, k), np.r_[-speed*grad[0], grad]

    args = (beta, *(beta.diff(i) for i in X))
    conn = s.lambdify(args, list(h.connection.values()), "numpy", cse=True, dummify=True)
    def transport(affine, state):
        b, gradient = field(state[:4])
        gamma = np.asarray(conn(b, *gradient)).reshape(4, 4, 4)
        vel = state[4:]
        return np.r_[vel, -np.einsum("ijk,j,k->i", gamma, vel, vel)]

    def canonical(affine, state):
        b, gradient = field(state[:4])
        pt, px, py, pz = state[4:]
        u = pt-b*px
        return np.r_[-u, px+b*u, py, pz, -u*px*gradient]

    e = np.array([.8, .48, .36])  # norm = 1
    init = np.r_[np.zeros(4), 1., e+[speed, 0, 0]]
    dual = np.r_[np.zeros(4), -1-speed*e[0], e]
    grid = np.linspace(0., 3., 151)
    solves = [solve_ivp(func, [0, 3], start, t_eval=grid, method="DOP853",
                        rtol=1e-11, atol=1e-13, max_step=.025)
              for func, start in [(transport, init), (canonical, dual)]]
    if not all(sol.success for sol in solves):
        raise ArithmeticError("Oblique integration failed")
    trajectory, phase = (sol.y.T for sol in solves)
    errors = trajectory[:, :4]-phase[:, :4]
    rows = []
    for lam, row, alternate, diff in zip(grid, trajectory, phase, errors):
        b, _ = field(row[:4])
        kt, kx, ky, kz = row[4:]
        null = -kt**2+(kx+b*kt)**2+ky**2+kz**2
        # The uniform translating profile admits the Killing vector d_t+v_s d_x.
        charge = -kt+(speed+b)*(kx+b*kt)
        rows.append([lam, *row, *alternate, null, charge, np.max(np.abs(diff))])
    audit.bound(33, "Null norm", (r[-3] for r in rows), 2e-9)
    audit.bound(33, "Killing charge plus unity", (r[-2]+1 for r in rows), 2e-9)
    audit.bound(33, "Affine versus Hamiltonian positions", errors.ravel(), 2e-9)
    return rows


def samples(h, audit):
    """Evaluate the six tidal components at the equator of a translating wall."""
    k = 8.
    # Sample on xi = z = 0, y/R = u; v_s = R = 1, so d_t beta = -d_x beta.
    rows = []
    for u in np.linspace(.25, 1.75, 151):
        b, dy = f(u, k), df(u, k)
        fpp = k**2*(np.tanh(k*(u-1))*(1-np.tanh(k*(u-1))**2)
                   - np.tanh(k*(u+1))*(1-np.tanh(k*(u+1))**2))/np.tanh(k)
        vals = {beta: -b, beta.diff(t): 0, A: 0, beta.diff(y): -dy, beta.diff(z): 0}
        for i, j in product(I, repeat=2):
            vals[beta.diff(X[i], X[j])] = {
                (0, 0): -dy/u, (1, 1): -dy/u, (2, 2): -fpp, (3, 3): -dy/u,
                (0, 1): dy/u, (1, 0): dy/u}.get((i, j), 0)
        tidal = np.array(h.tides.xreplace(vals), dtype=float)
        rows.append([u, b, dy, *np.linalg.eigvalsh(tidal), np.trace(tidal),
                     float(h.Ric[0, 0].xreplace(vals))])
    audit.bound(30, "Tidal trace on the equator", (r[-1]-r[-2] for r in rows), 1e-11)
    return rows


def run(h, audit):
    analytic_results = analytic(h, audit)
    rays, roots = axial(audit)
    return analytic_results, {"trip": trip(audit), "integrals": integrals(audit), "rays": rays, "roots": roots,
            "oblique": geodesic(h, audit), "tides": samples(h, audit)}

