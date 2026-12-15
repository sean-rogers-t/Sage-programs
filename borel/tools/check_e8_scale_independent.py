"""Exact checks for E8_SCALE_INDEPENDENT_AUDIT.md.

Run with Python 3 and SymPy. No project modules or precomputed roots.
The sign and valuation arguments in that note are proofs, not interpolations.
"""

from collections import Counter
from itertools import product

import sympy as s


def root_check():
    # Generate all roots by reflections, in the basis of simple roots.
    edges = [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8)]
    cartan = 2 * s.eye(8)
    for i, j in edges:
        cartan[i - 1, j - 1] = cartan[j - 1, i - 1] = -1
    todo = [tuple(s.eye(8)[:, j]) for j in range(8)]
    roots = set(todo)
    while todo:
        a = todo.pop()
        labels = cartan * s.Matrix(a)
        for i, b in enumerate(labels):
            r = a[:i] + (a[i] - b,) + a[i + 1 :]
            if r not in roots:
                todo.append(r)
                roots.add(r)
    pos = [a for a in roots if min(a) >= 0]
    assert (len(roots), len(pos)) == (240, 120)
    idx = [0, 7]
    gram = cartan.inv().extract(idx, idx).inv()
    assert gram == s.Matrix([[1, -1], [-1, 2]]) / 2
    a, b = cartan.inv()[0, :], cartan.inv()[7, :]
    for row in (b - a / 2, a - b):
        assert min(row) >= 0 and max(row) > 0

    layer = Counter((a[0], a[7]) for a in pos)
    assert layer[1, 0] == 32 and layer[0, 1] == 12
    e7 = Counter(a[0] for a in pos if not a[7])
    assert e7 == {0: 30, 1: 32, 2: 1}
    assert 6 + 2 * e7[0] == 66
    y = s.symbols("y")
    drift = sum(n * j * (y**j + 1) / (y**j - 1) for j, n in e7.items() if j)
    deriv = s.factor(y * s.diff(drift, y))
    quad = 8 * y**2 + 17 * y + 8
    assert s.cancel(deriv + 8 * y * quad / (y**2 - 1) ** 2) == 0
    assert s.discriminant(quad, y) == 33 and s.Poly(quad, y).is_irreducible
    print("E7 angular counts", dict(e7), "and drift derivative", deriv)


def folding_check():
    # Retain arbitrary transverse jets in a rank-one transverse variable.
    # Other transverse directions merely replace the scalar covariance by a matrix.
    a, b, x, y, h, u, v, hx, ux, vx, cov, t = s.symbols(
        "a b x y h u v hx ux vx cov t"
    )
    # R is the divided first component, w is projective departure,
    # xi is transverse gradient divided by R. Display their first terms.
    r1 = (1 - 1 / a) * x * u + y * v
    r2 = x * u + (1 - 1 / b) * y * v
    w = s.expand(r2 - r1)
    assert s.expand(w - (x * u / a - y * v / b)) == 0
    xi1 = hx * (x * u + y * v - r1) + x * ux + y * vx
    # Derivative of (log R,w,xi) with respect to (log x,log y,z).
    def dz(f):
        return s.diff(f, u) * ux + s.diff(f, v) * vx
    jac = s.Matrix(
        [
            [-a + x * r1.diff(x), -b + y * r1.diff(y), hx + dz(r1)],
            [x * w.diff(x), y * w.diff(y), dz(w)],
            [x * xi1.diff(x), y * xi1.diff(y), cov + t * h],
        ]
    )
    det1 = jac.subs({x: t * x, y: t * y}).det().expand().coeff(t, 1)
    assert s.cancel(det1 - cov * (a * y * v / b + b * x * u / a)) == 0
    root = s.solve([w - t, det1], [x, y])
    assert s.cancel(root[x] - a**2 * t / (u * (a + b))) == 0
    assert s.cancel(root[y] + b**2 * t / (v * (a + b))) == 0
    print("Fold slopes verified with symbolic exponents and transverse jets")


def scaling_check():
    # Check radial chain rules on an arbitrary exponential character term,
    # with varying center and normal. Use logarithmic radial coordinate t.
    t, U, Z, a, b, c, beta, d = s.symbols("t U Z a b c beta d")
    k, center = (s.Function(n)(t) for n in ("k", "center"))
    delta = s.exp(beta * t)
    G = s.exp((a + d) * t + b * (center + delta * U) + c * delta * Z)
    def M(g):
        return (g.diff(t) - d * g - beta * (U * g.diff(U) + Z * g.diff(Z))
                - center.diff(t) * g.diff(U) / delta)
    S, K = a * G, (b - k * a) * G
    assert s.expand(M(G) - S) == 0
    assert s.expand(M(K) + k.diff(t) * S - a * K) == 0
    assert s.expand(M(M(K)) + k.diff(t, 2) * S + 2 * k.diff(t) * a * S - a**2 * K) == 0
    print("Moving normal and moving angular center chain rules verified")


def sign_control():
    # A2 control on the trace-zero plane z1+z2+z3=0 in R^3.
    # H=sum zi^3. Its gradient B there is the projection of (3 zi^2).
    # The radial drift vanishes because each summand is 6(zi+zj).
    x, y = s.symbols("x y")
    z = [x, y, -x-y]
    norm = sum(t*t for t in z)
    B = [3*t*t - norm for t in z]
    drift = sum(s.cancel(2*(B[i]-B[j])/(z[i]-z[j])) for i,j in product(range(3), repeat=2) if i<j)
    assert s.expand(drift) == 0
    assert s.expand(sum(t*t for t in B) - 3 * norm**2 / 2) == 0
    print("A2 example verified: norm squared of harmonic gradient is 3/2 times norm to the fourth")


if __name__ == "__main__":
    root_check()
    folding_check()
    scaling_check()
    sign_control()
