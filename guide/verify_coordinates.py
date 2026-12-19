"""Check the closed forms in the study notes against the metric calculation.

Run with python guide/verify_coordinates.py. No files are regenerated.
The hand-entered formulas below are independent of the LaTeX renderer.
"""
from itertools import combinations, product
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from geometry import Geometry, X, P, n, beta as b, t, x, y, z  # noqa: E402


def check(label, lhs, rhs):
    differences = lhs - rhs
    if not isinstance(differences, sp.MatrixBase):
        differences = sp.Matrix([differences])
    for k, value in enumerate(differences):
        residual = sp.expand(value)
        if residual != 0:
            raise AssertionError(f"{label}, entry {k}: {residual}")
    print(f"PASS  {label} ({len(differences)})")
    return len(differences)


def main():
    h = Geometry()
    g, inv = h.g, h.inverse
    a, Y, Z = [b.diff(i) for i in (x, y, z)]
    q, delta = Y**2 + Z**2, Y**2 - Z**2
    Q = b.diff(t, x) - a**2 - b*b.diff(x, x)
    L = b.diff(y, y) + b.diff(z, z)
    u, v = [w.diff(t) - b*w.diff(x) - 2*a*w for w in (Y, Z)]
    j, k = Y.diff(x), Z.diff(x)
    c, d = b.diff(y, y), b.diff(z, z)
    e = b.diff(y, z)
    s = 1 - b**2
    m = sp.Matrix
    pairs = list(combinations(range(4), 2))
    def array(T):
        return m([[T[i, j, l, r] for l, r in pairs] for i, j in pairs])

    # 03. Each row and column is one ordered antisymmetric pair.
    D = m([[Q, u/2-b*j/2, v/2-b*k/2, -j/2, -k/2, 0],
           [u/2-b*j/2, -Y**2-b*c, -Y*Z-b*e, -c/2, -e/2, 0],
           [v/2-b*k/2, -Y*Z-b*e, -Z**2-b*d, -e/2, -d/2, 0],
           [-j/2, -c/2, -e/2, 0, 0, 0],
           [-k/2, -e/2, -d/2, 0, 0, 0], [0]*6])
    B = sp.zeros(6)
    B[0, 0] = q/4
    B[1:5, 1:5] = sp.kronecker_product(m([[s, -b], [-b, -1]]),
                                         m([[Y*Y, Y*Z], [Y*Z, Z*Z]]))/4
    direct = m([[(g[i,r].diff(X[j], X[l]) + g[j,l].diff(X[i], X[r])
                  - g[i,l].diff(X[j], X[r]) - g[j,r].diff(X[i], X[l]))/2
                 for l,r in pairs] for i,j in pairs])
    total = check("03 metric derivatives", D, direct)
    R = array(h.riemann)
    total += check("03 connection products", B, R-direct)

    # 04–06. Both index placements and the mixed matrix are checked separately.
    A = 2*s*Q - (1+b**2)*q - 2*b*L
    H = -L - b*(2*Q+q)
    f, r = j-b*u, k-b*v
    ric = m([[A,H,f,r],[H,-2*Q-q,-u,-v],[f,-u,Y*Y,Y*Z],[r,-v,Y*Z,Z*Z]])/2
    total += check("04 coordinate Ricci", ric, h.ricci)
    total += check("06 coordinate trace", sp.trace(inv*ric), -2*Q+q/2)
    A, H = -(1+3*b*b)*q-4*b*L, -2*L-3*b*q
    dy, dz = 2*(b*j-u), 2*(b*k-v)
    p, w, o = 4*Q+delta, 4*Q-delta, 2*Y*Z
    G = m([[A,H,2*f,2*r],[H,-3*q,-2*u,-2*v],[2*f,-2*u,p,o],[2*r,-2*v,o,w]])/4
    mixed = m([[q+2*b*L,2*L,-2*j,-2*k],[b*A+s*H,-3*q-2*b*L,dy,dz],
               [2*f,-2*u,p,o],[2*r,-2*v,o,w]])/4
    upper = m([[-q,2*L+b*q,-2*j,-2*k],[2*L+b*q,-(3+b*b)*q-4*b*L,dy,dz],
               [-2*j,dy,p,o],[-2*k,dz,o,w]])/4
    total += check("05 covariant Einstein", G, h.einstein)
    total += check("05 mixed Einstein", mixed, inv*G)
    total += check("05 contravariant Einstein", upper, inv*G*inv)
    total += check("05 Eulerian projection", P.T*G*P, h.G)
    field = sp.Rational(1,2) + 2*y - 2*y*y + 2*x*y + 3*t*y
    sample = G.subs(b,field).doit().subs(dict.fromkeys(X,0))
    total += check("05 two observers", 4*sample, m([[1,2,2,0],[2,-12,-4,0],
                                                      [2,-4,4,0],[0,0,0,-4]]))

    # 05. A translated profile can be differentiated before assuming radial symmetry.
    center = sp.Function("xs")(t)
    speed = center.diff(t)
    profile = sp.Function("profile")(x-center,y,z)
    def moving(expr):
        return expr.subs(b,-speed*profile).doit()
    expected = [-speed.diff(t)*profile.diff(i) + speed**2*(
        (1-profile)*profile.diff(x,i) - factor*profile.diff(x)*profile.diff(i))
        for i,factor in zip((x,y,z),(1,2,2))]
    total += check("05 moving profile Q and U",m([moving(expr) for expr in (Q,u,v)]),
                   m(expected))
    curvature = sp.Symbol("f2")
    radius2 = (x-center)**2+y*y+z*z
    bubble = -speed*(1+curvature*radius2/2)
    origin = h.einstein.subs(b,bubble).doit().subs({x:center,y:0,z:0})
    at_center = sp.zeros(4)
    at_center[0,0] = -2*speed**2*curvature
    at_center[0,1] = at_center[1,0] = speed*curvature
    total += check("05 central event",origin,at_center)

    # 07–08. Direct coordinate Weyl array and pair contractions.
    W, F, H = (2*Q+q)/6, (d-c)/4, -e/2
    E, T, O = -W/2-delta/4, -W/2+delta/4, -Y*Z/2
    ey, ez = E+2*b*F-b*b*T, T-2*b*F-b*b*E
    fy, fz = F-b*T, -F-b*E
    oo, hh = (1+b*b)*O+2*b*H, H+b*O
    f, r = u-b*j, v-b*k
    C = m([[W,f/4,r/4,-j/4,-k/4,0],
           [f/4,ey,oo,fy,hh,(k-b*v)/4],
           [r/4,oo,ez,hh,fz,-(j-b*u)/4],
           [-j/4,fy,hh,-T,O,-v/4],[-k/4,hh,fz,O,-E,u/4],
           [0,(k-b*v)/4,-(j-b*u)/4,-v/4,u/4,-W]])
    total += check("07 coordinate Weyl", C, array(h.weyl))
    M = m([[inv[i,l]*inv[j,r]-inv[i,r]*inv[j,l] for l,r in pairs] for i,j in pairs])
    for name, value in [('Ricci_squared', sp.trace((inv*ric)**2)),
                        ('Kretschmann',4*sp.trace((M*R)**2)),
                        ('Weyl_squared',4*sp.trace((M*C)**2))]:
        total += check("08 "+name,value,h.invariants[name])
    terms = dict(h.differential_bianchi(split=True))[2,1,1,2,3]
    total += check("09 differential cycle",m(terms),
                   m([2*(Y*e+c*Z), Y*e-c*Z, -3*Y*e-c*Z])/4)
    div = m([sum(mixed[i,l].diff(X[i]) for i in range(4)) for l in range(4)])
    total += check("10 partial divergence",div,m([L*b.diff(i)/2 for i in X]))

    # Spacetime extensions of spatial tensors and the source projections.
    spatial = g+(g*n)*(g*n).T
    K = m([[2*b*b*a,2*b*a,b*Y,b*Z],[2*b*a,2*a,Y,Z],[b*Y,Y,0,0],[b*Z,Z,0,0]])/2
    shear = m([[-4*b*b*a,-4*b*a,-3*b*Y,-3*b*Z],[-4*b*a,-4*a,-3*Y,-3*Z],
               [-3*b*Y,-3*Y,2*a,0],[-3*b*Z,-3*Z,0,2*a]])/6
    total += check("13 spacetime K", K, -h.grad_n)
    total += check("15 spacetime shear", shear, h.grad_n + a*spatial/3)
    total += check("17 Ricci focusing", (n.T*ric*n)[0], Q-q/2)
    total += check("18/21 Eulerian energy", (n.T*G*n)[0], -q/4)
    total += check("19 momentum", -spatial*inv*G*n, m([b*L,L,-j,-k])/2)
    total += check("24 energy current", -mixed*n, m([-q,2*L+b*q,-2*j,-2*k])/4)
    V, l, m0 = sp.symbols("V l m")
    U = m([1,V,l,m0])
    zero = {Y:0,Z:0}
    poly = -(V+b)*L + j*l+k*m0 - (V+b)*(u*l+v*m0)+Q*(l*l+m0*m0)
    total += check("23/25 timelike and null polynomial at q=0",
                   ((U.T*G*U)[0]-poly).xreplace(zero),sp.S.Zero)
    total += check("26 axial Ricci", (m([1,V,0,0]).T*ric*m([1,V,0,0]))[0],
                   (1-(V+b)**2)*Q-(1+(V+b)**2)*q/2-(V+b)*L)
    tidal = m(4,4,lambda i,j: sum(h.riemann[i,l,j,r]*n[l]*n[r]
                                   for l,r in product(range(4), repeat=2)))
    longitudinal = 4*Q+q
    total += check("30 spacetime tides",4*tidal,
                   m([[b*b*longitudinal,b*longitudinal,2*b*u,2*b*v],
                      [b*longitudinal,longitudinal,2*u,2*v],
                      [2*b*u,2*u,-3*Y*Y,-3*Y*Z],[2*b*v,2*v,-3*Y*Z,-3*Z*Z]]))
    planar = sp.Function("B")(t,x)
    total += check("31 planar reduction", (G-sp.diag(0,0,Q,Q)).subs(b,planar).doit(),sp.zeros(4))
    print(f"PASS  {total} individual symbolic comparisons")


if __name__ == "__main__":
    main()
