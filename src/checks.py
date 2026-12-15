"""Residuals for the general shift, evaluated before substituting a profile."""
from itertools import product
import math
import sympy as s
from geometry import (A, beta, D, F, I, J, P, X, Y, Z, eta, in_frame, matrix, n,
                      q, shift, sign, spatial, t, weyl, x, y, z)


class Audit:
    """Only record a check after every component has passed, even with python -O."""

    def __init__(self):
        self.rows = []
        self.details = []

    def record(self, report, name, method, errors, tolerance):
        if not errors:
            raise ValueError(f"Empty check: {name}")
        maximum = max(abs(e) for e in errors)
        group = f"{report:02d}.{1+sum(row[0] == report for row in self.rows):02d}"
        self.rows.append((report, name, method, len(errors), maximum, tolerance, "PASS", group))
        self.details.extend((report, group, i, value, tolerance)
                            for i, value in enumerate(errors, 1))

    def zero(self, report, name, expressions):
        if isinstance(expressions, (s.Expr, int)):
            expressions = [expressions]
        errors = []
        for count, value in enumerate(expressions, 1):
            r = s.expand(value)
            if r != 0:
                r = s.simplify(r)
            if r != 0:
                raise ArithmeticError(f"{report:02d} {name}, entry {count}: {r}")
            errors.append(r)
        self.record(report, name, "symbolic", errors, 0)

    def bound(self, report, name, errors, tolerance):
        values = [float(e) for e in errors]
        if not math.isfinite(tolerance) or tolerance < 0:
            raise ValueError(f"Invalid tolerance: {tolerance}")
        for i, value in enumerate(values, 1):
            if not math.isfinite(value) or abs(value) > tolerance:
                raise ArithmeticError(f"{report:02d} {name}, entry {i}: {value} exceeds {tolerance}")
        self.record(report, name, "numerical", values, tolerance)


def target_einstein():
    """Closed expressions in the normal frame, independent of the curvature loops."""
    a = -(Y.diff(y) + Z.diff(z))/2
    p, r = A.diff(y)/2, A.diff(z)/2
    u, v = -D(Y)/2+A*Y, -D(Z)/2+A*Z
    w = (Y**2-Z**2)/4
    return s.Matrix([
        [-q/4, a, p, r],
        [a, -3*q/4, u, v],
        [p, u, F+w, Y*Z/2],
        [r, v, Y*Z/2, F-w],
    ])


def geometry_checks(h, audit):
    zero = audit.zero
    g, u, C, R = h.g, h.inverse, h.connection, h.riemann
    zero(1, "Longitudinal shift and mixed terms", [
        shift[0]-beta, g[0, 1]-beta, u[0, 1]-beta, n[1]+beta])
    zero(1, "Inverse on both sides", list(g*u-s.eye(4))+list(u*g-s.eye(4)))
    zero(1, "Determinant and inverse time component", [g.det()+1, u[0, 0]+1])
    zero(1, "Orthonormal frame", P.T*g*P-eta)
    zero(2, "Zero torsion", (v-C[a, c, b] for (a, b, c), v in C.items()))
    zero(2, "Metric compatibility", (
        g[i, j].diff(X[k])-sum(C[m, k, i]*g[m, j]+C[m, k, j]*g[i, m] for m in I)
        for i, j, k in product(I, repeat=3)))
    zero(2, "Connection trace", (sum(C[m, m, a] for m in I) for a in I))

    zero(3, "Second derivative route", (v-h.metric_riemann(*i) for i, v in R.items()))
    zero(3, "Both pair antisymmetries and pair exchange",
         (w for (a, b, c, d), v in R.items() for w in
          (v+R[b, a, c, d], v+R[a, b, d, c], v-R[c, d, a, b])))
    zero(3, "Back transformation", (R[k]-v for k, v in in_frame(h.Rf, P.inv()).items()))
    zero(4, "Direct Ricci calculation", h.ricci-matrix(4, h.direct_ricci))
    zero(4, "Ricci symmetry", h.ricci-h.ricci.T)
    zero(4, "Frame contraction", h.Ric-matrix(4, lambda i, j:
         sum(sign[m]*h.Rf[m, i, m, j] for m in I)))
    zero(5, "Closed frame components", h.G-target_einstein())
    zero(5, "Inverse tetrad transformation", P.inv().T*h.G*P.inv()-h.einstein)
    zero(5, "Normal and mixed projections", [
        h.G[0,0]-h.einstein[0,0]+2*beta*h.einstein[0,1]-beta**2*h.einstein[1,1],
        *(h.G[0,i]-h.einstein[0,i]+beta*h.einstein[1,i] for i in (1,2,3))])
    zero(5, "Einstein trace and symmetry", [s.trace(eta*h.G)+h.scalar,
                                            *list(h.einstein-h.einstein.T)])
    zero(6, "Frame trace and scalar formula", [h.scalar-s.trace(eta*h.Ric), h.scalar+2*F-q/2])
    zero(6, "Uniform translation is flat", (v.subs(beta, s.Function('u')(t)).doit()
                                            for v in R.values()))
    zero(7, "Weyl traces", (sum(u[a, c]*h.weyl[a, b, c, d] for a, c in product(I, repeat=2))
                           for b, d in product(I, repeat=2)))
    frame_weyl = weyl(h.Rf, eta, h.Ric, h.scalar)
    zero(7, "Independent frame decomposition", (v-frame_weyl[k] for k, v in h.Cf.items()))
    inv = h.invariants
    zero(8, "Four dimensional scalar decomposition", inv["Kretschmann"]-inv["Weyl_squared"]
         -2*inv["Ricci_squared"]+inv["R"]**2/3)
    # A separate raising-and-contraction in coordinates tests the Lorentzian signs.
    for name, tensor in (("Kretschmann", R), ("Weyl_squared", h.weyl)):
        raised = in_frame(tensor, u)
        zero(8, name.replace("_", " ")+" in coordinates", inv[name]-sum(tensor[k]*v for k, v in raised.items()))
    zero(8, "Ricci norm in coordinates", inv["Ricci_squared"]-s.trace((u*h.ricci)**2))
    h.cyclic = [s.expand(v+R[a,c,d,b]+R[a,d,b,c]) for (a,b,c,d), v in R.items()]
    h.cycles = dict(h.differential_bianchi(split=True))
    h.differential = [s.expand(sum(terms)) for terms in h.cycles.values()]
    zero(9, "First Bianchi identity", h.cyclic)
    zero(9, "Second Bianchi identity", h.differential)
    zero(10, "Divergence of the mixed Einstein tensor", h.divergence())
    h.ricci_divergence = s.Matrix([
        sum(u[i, k]*(h.ricci[i, j].diff(X[k])
            -sum(C[m, k, i]*h.ricci[m, j]+C[m, k, j]*h.ricci[i, m] for m in I))
            for i, k in product(I, repeat=2)) for j in I]).applyfunc(s.expand)
    zero(10, "Contracted Ricci identity", h.ricci_divergence
         -s.Matrix([h.scalar.diff(w)/2 for w in X]))


def hypersurface_checks(h, audit):
    zero = audit.zero
    C, K = h.connection, h.K
    zero(12, "Normal covector and norm", [*list(h.g*n+s.eye(4)[:, 0]), (n.T*h.g*n)[0]+1])
    zero(12, "Four acceleration", h.acceleration)
    zero(13, "Shift gradient versus projected connection", K-matrix(3, lambda i, j:
         (shift[i].diff(spatial[j])+shift[j].diff(spatial[i]))/2))
    zero(13, "Spatial Gauss equation", (h.Rf[i+1, j+1, k+1, l+1]
         -K[i, k]*K[j, l]+K[i, l]*K[j, k] for i, j, k, l in product(J, repeat=4)))
    zero(13, "Trace and norm", [s.trace(K)-A, s.trace(K*K)-A**2-q/2])
    div = sum(n[i].diff(X[i])+sum(C[i, i, j]*n[j] for j in I) for i in I)
    zero(14, "Divergence, unit lapse and trace", [div-h.theta, h.theta+A, div+s.trace(K)])
    zero(15, "Trace-free symmetric part", [s.trace(h.shear), *list(h.shear-h.shear.T)])
    shear2 = s.trace(h.shear.T*h.shear)
    zero(15, "Shear norm", shear2-2*A**2/3-q/2)
    zero(16, "Exterior derivative of the normal", h.grad_n-h.grad_n.T)
    zero(16, "Projected vorticity", h.rotation)
    zero(17, "Raychaudhuri evolution", D(h.theta)+h.theta**2/3+shear2
         -s.trace(h.rotation.T*h.rotation)+h.Ric[0, 0])
    zero(17, "Ricci focusing", h.Ric[0, 0]-F+q/2)
    zero(18, "Hamiltonian constraint", s.trace(K)**2-s.trace(K*K)-16*s.pi*h.energy)
    zero(18, "Energy projection", (h.inverse*h.einstein*h.inverse)[0, 0]-h.G[0, 0])
    zero(19, "Momentum constraints", (sum(K[j, i].diff(spatial[j]) for j in J)
         -s.trace(K).diff(spatial[i])-8*s.pi*h.momentum[i] for i in J))
    zero(19, "Codazzi equation", (h.Rf[0, i+1, j+1, k+1]
         -K[i, k].diff(spatial[j])+K[i, j].diff(spatial[k]) for i, j, k in product(J, repeat=3)))

    # Compute the spatial Ricci block independently by trace reversing G.
    spatial_ricci = h.G[1:, 1:] - s.trace(eta*h.G)*s.eye(3)/2
    rhs = s.trace(K)*K - 2*K*K - spatial_ricci
    zero(20, "Extrinsic curvature evolution", h.evolution-rhs)
    zero(20, "Spatial metric evolution", matrix(3, lambda i, j:
         shift[i].diff(spatial[j])+shift[j].diff(spatial[i]))-2*K)
    zero(21, "Eulerian density", 32*s.pi*h.energy+q)
    zero(21, "Projection in the coordinate basis", (n.T*h.einstein*n)[0]+q/4)
    zero(23, "Weak condition witness", h.G[0, 0]+q/4)
    zero(24, "Flux in the normal rest frame", h.flux-s.Matrix(
         [-q/4, (Y.diff(y)+Z.diff(z))/2, -A.diff(y)/2, -A.diff(z)/2]))
    directions = h.null_vectors
    zero(25, "Both null norms", ((k.T*eta*k)[0] for k in directions))
    zero(25, "Signed null contractions", (v+q+d*(Y.diff(y)+Z.diff(z))
         for v, d in zip(h.null, [1, -1])))
    zero(25, "Null directional average", sum(h.null)/2+q)
    zero(26, "Trace reversal", h.G-eta*s.trace(eta*h.G)/2-h.Ric)
    eps = s.Symbol("eps", positive=True)
    for d, val in zip((1, -1), h.null):
        w = s.Matrix([1, d*(1-eps), 0, 0])
        zero(26, f"Timelike limit, direction {d}", [
            (w.T*eta*w)[0]+eps*(2-eps), (w.T*h.Ric*w)[0].subs(eps, 0)-val])
    for d, (k, acceleration) in zip((1, -1), h.axial):
        zero(27, f"Null norm, direction {d}", (k.T*h.g*k)[0])
        zero(27, f"Nonaffinity, direction {d}", acceleration+A*k+s.Matrix([0, 0, d*Y, d*Z]))
    vel = s.Matrix(s.symbols("u_x u_y u_z", real=True))
    tangent = s.Matrix([1, *vel])
    zero(29, "Causal speed identity", (tangent.T*h.g*tangent)[0]+1
         -(vel[0]+beta)**2-vel[1]**2-vel[2]**2)
    zero(29, "Temporal function", h.inverse[0, 0]+1)
    zero(30, "Tidal symmetry and trace", [*list(h.tides-h.tides.T),
                                           s.trace(h.tides)-h.Ric[0, 0]])
    zero(30, "Tides from the normal evolution", h.tides-h.evolution-K*K)
    b = s.Function("beta")(t, x)
    plane = lambda e: s.expand(e.subs(beta, b).doit())
    zero(31, "All planar Einstein equations", h.G.applyfunc(plane)
         -s.diag(0, 0, plane(F), plane(F)))
    zero(31, "Planar Riemann bivector", (plane(v)-plane(F)*
         (int(i==0 and j==1)-int(i==1 and j==0))*
         (int(k==0 and l==1)-int(k==1 and l==0)) for (i, j, k, l), v in h.Rf.items()))
    H = s.Function("H")(t)
    zero(31, "Homogeneous gradient example",
         plane(F).subs(b, H*x).doit()-H.diff(t)+H**2)
    h.boundary = s.Matrix([
        sum(h.g[i+1, j+1].diff(spatial[j])-h.g[j+1, j+1].diff(spatial[i])
            for j in J) for i in J])
    zero(34, "ADM energy surface integrand", h.boundary)

    # At q=0 first derivatives vanish transversely, but mixed second derivatives
    # can survive. Do not substitute beta(t,x) for this pointwise classification.
    h.pointwise = pointwise_conditions(h, audit)
    zero(8, "Planar invariant limits", (
        plane(h.invariants[key])-factor*plane(F)**2 for key, factor in
        [("Ricci_squared", 2), ("Kretschmann", 4), ("Weyl_squared", s.Rational(4, 3))]))


def pointwise_conditions(h, audit):
    """The two axial poles and their tangent planes force the exceptional form."""
    zero = audit.zero
    reduced = h.G.xreplace({Y: s.S.Zero, Z: s.S.Zero})
    a, p, r, u, v, w = s.symbols("a p r u v w", real=True)
    general = s.Matrix([[0, a, p, r], [a, 0, u, v], [p, u, w, 0], [r, v, 0, w]])
    subs = {a: -(Y.diff(y)+Z.diff(z))/2, p: A.diff(y)/2, r: A.diff(z)/2,
            u: -D(Y)/2, v: -D(Z)/2, w: F}
    zero(25, "Pointwise zero gradient form", reduced-general.xreplace(subs))
    l, m = s.symbols("l m", real=True)
    poles = []
    for sign_x in (1, -1):
        k = s.Matrix([1, sign_x*s.sqrt(1-l*l-m*m), l, m])
        value = (k.T*general*k)[0]
        poles.extend(expr.subs({l: 0, m: 0}) for expr in [value, value.diff(l), value.diff(m)])
    zero(25, "Values and first derivatives at both poles", [
        expr-ref for expr, ref in zip(poles, [2*a, 2*(p+u), 2*(r+v),
                                              -2*a, 2*(p-u), 2*(r-v)])])
    solution, = s.linsolve(poles, a, p, r, u, v)
    zero(25, "Necessary vanishing coefficients", solution)
    reduced_G = general.subs(dict(zip((a, p, r, u, v), solution)))
    U = s.Matrix(s.symbols("U0:4", real=True))
    zero(23, "Timelike contraction in exceptional case",
         (U.T*reduced_G*U)[0]-w*(U[2]**2+U[3]**2))
    zero(24, "Transverse flux in exceptional case", -eta*reduced_G*U-s.Matrix([0, 0, -w*U[2], -w*U[3]]))
    rev = reduced_G-eta*s.trace(eta*reduced_G)/2
    zero(26, "Trace reversal in exceptional case", (U.T*rev*U)[0]-w*(U[0]**2-U[1]**2))

    transverse = s.Matrix([1, 0, 1, 0])
    bound = s.solve_univariate_inequality((transverse.T*reduced_G*transverse)[0] >= 0, w)
    observer = s.Matrix([2, 0, 1, 0])
    flux = -eta*reduced_G*observer
    flux_norm = (flux.T*eta*flux)[0]
    allowed, = s.solve(flux_norm, w)
    zero(24, "Flux norm for a transverse observer", [flux_norm-w**2, allowed])
    zero(25, "Saturation with transverse null vector", (transverse.T*reduced_G*transverse)[0]-w)
    return {
        23: [("G_poles", reduced_G), ("w", F), ("condition", bound), ("G(U,U)", s.factor((U.T*reduced_G*U)[0]))],
        24: [("G_poles", reduced_G), ("w", F), ("flux(U)", -eta*reduced_G*U),
             ("observer", observer.T), ("flux norm", flux_norm), ("w_allowed", allowed),
             ("G_allowed", reduced_G.subs(w, allowed))],
        25: [("G_0", general), ("poles", s.Matrix(poles).T),
             ("coefficients", s.Matrix([a,p,r,u,v]).T), ("solution", s.Matrix(solution).T),
             ("G_poles", reduced_G), ("w", F), ("condition", bound)],
        26: [("G_poles", reduced_G), ("w", F), ("condition", bound), ("Ric_allowed", rev),
             ("Ric(U,U)", s.factor((U.T*rev*U)[0]))],
    }
