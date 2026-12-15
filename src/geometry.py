"""Levi-Civita geometry of ds² = -dt² + (dx - B dt)² + dy² + dz².

Coordinates have indices 0..3 in the order t, x, y, z. The tetrad matrix P
has coordinate components in rows and orthonormal basis labels in columns.
All derivatives are exact. No field equation or profile restricts B here.
"""
from functools import lru_cache
from itertools import product
import sympy as s

X = t, x, y, z = s.symbols("t x y z", real=True)
B = s.Function("B")(*X)
spatial = X[1:]
A, Y, Z = (B.diff(u) for u in spatial)
q = Y**2 + Z**2
F = s.expand((B.diff(t) + B*A).diff(x))
I = range(4)
J = range(3)
sign = (-1, 1, 1, 1)
eta = s.diag(*sign)
P = s.eye(4)
P[1, 0] = B
n = P[:, 0]


def D(expr):
    """Derivative of a scalar along the geodesic unit normal."""
    return expr.diff(t) + B*expr.diff(x)


def matrix(dim, rule):
    return s.Matrix(dim, dim, lambda i, j: s.expand(rule(int(i), int(j))))


def rank4(rule):
    return {idx: s.expand(rule(*idx)) for idx in product(I, repeat=4)}


def in_frame(tensor, basis):
    """Change each covariant index separately (also used for the reverse map)."""
    result = tensor
    for slot in I:
        def transform(*ind):
            return sum(basis[m, ind[slot]] * result[ind[:slot] + (m,) + ind[slot+1:]]
                       for m in I if basis[m, ind[slot]])
        result = rank4(transform)
    return result


def norm4(tensor):
    """Full contraction of a covariant tensor in an orthonormal frame."""
    return s.expand(sum(sign[i]*sign[j]*sign[k]*sign[l]*v**2
                        for (i, j, k, l), v in tensor.items() if v))


def weyl(R, g, ric, scalar):
    def component(a, b, c, d):
        schouten = (g[a, c]*ric[b, d] - g[a, d]*ric[b, c]
                    - g[b, c]*ric[a, d] + g[b, d]*ric[a, c])
        return (R[a, b, c, d] - schouten/2
                + scalar*(g[a, c]*g[b, d] - g[a, d]*g[b, c])/6)
    return rank4(component)


class Geometry:
    """Compute full coordinate arrays before using any index symmetries."""

    def __init__(self):
        g = self.g = s.Matrix([[B**2-1, -B, 0, 0], [-B, 1, 0, 0],
                               [0, 0, 1, 0], [0, 0, 0, 1]])
        u = self.inverse = g.inv()

        def gamma(a, b, c):
            return sum(u[a, m]*(g[m, c].diff(X[b]) + g[m, b].diff(X[c])
                               - g[b, c].diff(X[m])) for m in I)/2

        C = self.connection = {idx: s.expand(gamma(*idx)) for idx in product(I, repeat=3)}

        def curvature(a, b, c, d):
            return (C[a, b, d].diff(X[c]) - C[a, b, c].diff(X[d])
                    + sum(C[a, c, e]*C[e, b, d] - C[a, d, e]*C[e, b, c] for e in I))

        mixed = self.mixed = rank4(curvature)
        self.riemann = rank4(lambda a, b, c, d: sum(g[a, e]*mixed[e, b, c, d] for e in I))
        self.ricci = matrix(4, lambda b, d: sum(mixed[a, b, a, d] for a in I))
        self.scalar = s.expand(s.trace(u*self.ricci))
        self.einstein = (self.ricci - g*self.scalar/2).applyfunc(s.expand)
        self.weyl = weyl(self.riemann, g, self.ricci, self.scalar)
        self.Rf = in_frame(self.riemann, P)
        self.Cf = in_frame(self.weyl, P)
        self.Ric = (P.T*self.ricci*P).applyfunc(s.expand)
        self.G = (P.T*self.einstein*P).applyfunc(s.expand)
        self.stress = self.G/(8*s.pi)
        self.invariants = {
            "R": self.scalar,
            "Ricci_squared": s.expand(s.trace((eta*self.Ric)**2)),
            "Kretschmann": norm4(self.Rf),
            "Weyl_squared": norm4(self.Cf),
        }

        # n_b = (-1,0,0,0), so nabla_a n_b = Gamma^0_ab.
        self.grad_n = matrix(4, lambda a, b: C[0, a, b])
        self.deform = self.grad_n[1:, 1:]
        self.K = -self.deform
        self.theta = s.trace(self.deform)
        self.shear = (self.deform+self.deform.T)/2 - s.eye(3)*self.theta/3
        self.rotation = (self.deform-self.deform.T)/2
        self.tides = matrix(3, lambda i, j: self.Rf[i+1, 0, j+1, 0])
        self.energy = self.stress[0, 0]
        self.momentum = -self.stress[1:, 0]
        self.S = self.stress[1:, 1:]

    def direct_ricci(self, i, j):
        """Connection-only route, with both traces retained."""
        C = self.connection
        return sum(C[m, i, j].diff(X[m]) - C[m, i, m].diff(X[j]) +
                   sum(C[m, m, k]*C[k, i, j] - C[m, j, k]*C[k, i, m]
                       for k in I) for m in I)

    def metric_riemann(self, a, b, c, d):
        """Second derivatives of the metric plus products of connection symbols."""
        g, C = self.g, self.connection
        part = (g[a, d].diff(X[b], X[c]) + g[b, c].diff(X[a], X[d])
                - g[a, c].diff(X[b], X[d]) - g[b, d].diff(X[a], X[c]))/2
        return part + sum(g[m, k]*(C[m, a, d]*C[k, b, c] - C[m, a, c]*C[k, b, d])
                          for m, k in product(I, repeat=2) if g[m, k])

    def differential_bianchi(self):
        """Return the 64 cyclic sums with three distinct antisymmetrized indices."""
        from itertools import combinations
        R, C = self.mixed, self.connection

        @lru_cache(None)
        def nabla(e, a, b, c, d):
            return R[a, b, c, d].diff(X[e]) + sum(
                C[a, e, h]*R[h, b, c, d] - C[h, e, b]*R[a, h, c, d]
                - C[h, e, c]*R[a, b, h, d] - C[h, e, d]*R[a, b, c, h] for h in I)

        for a, b in product(I, repeat=2):
            for c, d, e in combinations(I, 3):
                yield (nabla(e, a, b, c, d) + nabla(c, a, b, d, e)
                       + nabla(d, a, b, e, c))

    def divergence(self):
        mixed = (self.inverse*self.einstein).applyfunc(s.expand)
        C = self.connection
        return [s.expand(sum(mixed[a, b].diff(X[a]) +
                         sum(C[a, a, k]*mixed[k, b] - C[k, a, b]*mixed[a, k]
                             for k in I) for a in I)) for b in I]

