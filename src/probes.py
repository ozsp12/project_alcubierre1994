"""Exact polynomial reference, independent of the general symbolic engine.

Use a five-point centered stencil on g (degree <= 4) and a nine-point
stencil on the connection (degree <= 7, since det g = -1). Both stencils
use exact rational weights. No symbolic derivatives enter the reference.
"""
from itertools import product
import sympy as sp

from geometry import beta, X

LINEAR = sp.Matrix([2, -3, 5, 1])/8
HESSIAN = sp.Matrix([[2, -1, 3, 2], [-1, 4, 2, -3],
                     [3, 2, -4, 5], [2, -3, 5, 6]])/16
POINTS = [(0, 0, 0, 0), (-1, 2, -1, 1), (3, -2, 1, 2)]
INDICES = range(4)
AXES = sp.eye(4).columnspace()


def polynomial(point):
    return sp.Rational(3, 8) + LINEAR.dot(point) + point.dot(HESSIAN*point)/2


def metric(point):
    value = polynomial(point)
    return sp.Matrix([[value**2-1, value, 0, 0], [value, 1, 0, 0],
                      [0, 0, 1, 0], [0, 0, 0, 1]])


def stencil(radius):
    nodes = list(range(-radius, radius+1))
    weights = sp.finite_diff_weights(1, nodes, 0)[1][-1]
    return [(i, weight) for i, weight in zip(nodes, weights) if weight]


D4, D8 = stencil(2), stencil(4)


def connection(point):
    dg = [sum((w*metric(point+k*d) for k, w in D4), sp.zeros(4)) for d in AXES]
    lower = sp.Matrix(4, 16, lambda i, slot:
        (dg[int(slot)//4][i, int(slot)%4] + dg[int(slot)%4][i, int(slot)//4]
         - dg[int(i)][int(slot)//4, int(slot)%4])/2)
    return metric(point).inv()*lower


def reference(point):
    g = metric(point)
    inverse = g.inv()
    gamma = connection(point)
    deriv = [sum((w*connection(point+k*d) for k, w in D8), sp.zeros(4, 16))
             for d in AXES]
    # Curvature as matrix-valued connection derivatives and commutators.
    blocks = [gamma[:, 4*i:4*i+4] for i in INDICES]
    mixed = {}
    for i, j in product(INDICES, repeat=2):
        block = (deriv[i][:, 4*j:4*j+4] - deriv[j][:, 4*i:4*i+4]
                 + blocks[i]*blocks[j] - blocks[j]*blocks[i])
        for a, b in product(INDICES, repeat=2):
            mixed[a, b, i, j] = block[a, b]
    ricci = sp.Matrix(4, 4, lambda b, d: sum(mixed[a, b, a, d] for a in INDICES))
    scalar = (inverse*ricci).trace()
    return (g, inverse, gamma, mixed, ricci, ricci-scalar*g/2, scalar)


def evaluate(h, audit):
    quantities = [(1, "metric", h.g, 2), (1, "inverse", h.inverse, 2),
                  (2, "connection", h.connection, 3), (3, "Riemann", h.mixed, 4),
                  (4, "Ricci", h.ricci, 2), (5, "Einstein", h.einstein, 2),
                  (6, "scalar", h.scalar, 0)]
    coordinates = []
    for point in POINTS:
        p = sp.Matrix(point)
        substitutions = {beta: polynomial(p)}
        gradient = LINEAR + HESSIAN*p
        for i, j in product(INDICES, repeat=2):
            substitutions[beta.diff(X[i])] = gradient[i]
            substitutions[beta.diff(X[i], X[j])] = HESSIAN[i, j]
        coordinates.append((point, substitutions, reference(p)))
    rows = []
    for index, (report, name, tensor, rank) in enumerate(quantities):
        errors = []
        for point, substitutions, tensors in coordinates:
            expected = tensors[index]
            for key in product(INDICES, repeat=rank):
                actual = (tensor[key] if rank else tensor).xreplace(substitutions)
                if rank == 3:
                    independent = expected[key[0], 4*key[1]+key[2]]
                else:
                    independent = expected[key] if rank else expected
                err = actual-independent
                errors.append(err)
                rows.append((report, name, ''.join(map(str, key)), *point, substitutions[beta],
                             actual, independent, err))
        audit.zero(report, "Rational stencil / "+name, errors)
    return rows

