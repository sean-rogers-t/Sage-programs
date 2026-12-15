"""Independent controls for the all-weight E6 joint lift.

Run with python -B tools/check_e6_all_joint.py from borel.  Requires
SymPy, not Sage root data or the project character routines.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd, prod

from sympy import (Matrix, Poly, Rational, cancel, chebyshevt, chebyshevu,
                   expand, eye, rem, resultant, symbols)


A = 2 * eye(6)
for i, j in ((1, 3), (3, 4), (4, 5), (5, 6), (4, 2)):
    A[i - 1, j - 1] = A[j - 1, i - 1] = -1
I = eye(6)
D = A[1:5, 1:5]
outer = [0, 5]


def reflections(cartan):
    return [eye(cartan.rows) - eye(cartan.rows)[:, i] * cartan[i, :]
            for i in range(cartan.rows)]


def orbit(mats, start):
    values = {tuple(start)}
    todo = [start]
    while todo:
        root = todo.pop()
        for s in mats:
            image = s * root
            if tuple(image) not in values:
                todo.append(image)
                values.add(tuple(image))
    return values


def coxeter_and_norm():
    # Additive logarithms in the simple coroot basis, modulo Z^6.
    assert A.det() == 3
    e = I[:, 0]
    z = A.inv() * e
    assert tuple(3 * z) == (4, 3, 5, 6, 4, 2)
    assert z[0] == Rational(4, 3)
    c = prod(reflections(A))
    assert (c - I).det() == 3
    x = (c - I).inv() * z
    assert c * x == x + z
    assert all(u.is_Integer for u in 3 * x)
    p = A.inv() * I
    for s in reflections(A):
        assert all(u.is_Integer for u in (s - I) * p)
    # Check 3 omega_1 against a complete residue grid of P^vee / 3 P^vee.
    for k in product(range(3), repeat=6):
        v = p * Matrix(k)
        assert int(3 * v[0]) % 3 == int((3 * z).dot(Matrix(k))) % 3
        assert (int(3 * v[0]) % 3 == 0) == all(u.is_Integer for u in v)
    print("Coxeter solution, central generator and scalar norm detector verified")


def d4_fixed_plane():
    # D4 simple roots as columns, indexed by E6 nodes 2, 3, 4, 5.
    E = eye(4)
    cols = [E[:, 0] - E[:, 1], E[:, 2] - E[:, 3],
            E[:, 1] - E[:, 2], E[:, 2] + E[:, 3]]
    B = Matrix.hstack(*cols)
    assert B.T * B == D
    inclusion = I[:, 1:5]

    def refl(g):
        v = inclusion * (B.inv() * g)
        assert all(u.is_Integer for u in v) and v.dot(A * v) == 2
        return I - v * v.T * A

    signs = []
    for j in range(1, 4):
        s = refl(E[:, 0] - E[:, j]) * refl(E[:, 0] + E[:, j])
        signs.append(s)
    assert len({tuple(prod(s ** b for s, b in zip(signs, mask)))
                for mask in product(range(2), repeat=3)}) == 8
    diffs = Matrix.hstack(*(s - I for s in signs))

    def index(m):
        result = 0
        for j in combinations(range(m.cols), 4):
            result = gcd(result, int(m[:, list(j)].det()))
            if result == 1:
                break
        return result

    assert diffs[outer, :] == Matrix.zeros(2, diffs.cols)
    assert index(diffs[1:5, :]) == 1
    # Columns of A times inclusion represent the same sublattice
    # in the ambient weight lattice.  Check maximal minors.
    assert index((A * inclusion).T) == 1
    proj = I[:, outer] - inclusion * D.inv() * A[1:5, outer]
    assert 2 * proj.T * A * proj == Matrix([[2, -1], [-1, 2]])
    print("D4 sign changes give a primitive rank-four relation lattice")


def positive_roots(cartan):
    return [r for r in orbit(reflections(cartan), eye(cartan.rows)[:, 0])
            if min(r) >= 0]


def dimension(roots, labels):
    return prod(1 + Rational(sum(a * b for a, b in zip(labels, r)), sum(r))
                for r in roots)


def trace_constants():
    re, rd = positive_roots(A), positive_roots(D)
    assert (len(re), len(rd)) == (36, 12)
    P = A.inv()
    # All balanced projected vertices of height four.
    candidates = {labels for labels in product(range(3), repeat=6)
                  if tuple(P[outer, :] * Matrix(labels)) == (2, 2)}
    expected = {
        (1, 0, 0, 0, 0, 1): (650, Rational(1024, 75)),
        (0, 2, 0, 0, 0, 0): (2430, Rational(7168, 50625)),
        (0, 0, 0, 1, 0, 0): (2925, Rational(32768, 77175)),
    }
    assert candidates == set(expected)
    for labels, (dim, value) in expected.items():
        assert dimension(re, labels) == dim
        w = Matrix(labels)
        c = dim * w.dot(P * (w + 2 * Matrix.ones(6, 1))) / 78
        mu = w[1:5, :]
        C = dimension(rd, mu)
        b = [8 - (dimension(rd, mu - A[1:5, j]) / C if not labels[j] else 0)
             for j in outer]
        assert C * prod(b) ** 2 / c == value
    print("All three equal-height trace constants by Weyl dimensions")


def corners():
    # Reconstruct both characters from a minuscule orbit and its tensor
    # product with the dual.  All exponents below are in the simple roots.
    R = reflections(A)
    orbit27 = orbit(R, A.inv()[:, 0])
    assert len(orbit27) == 27
    w27 = Counter(orbit27)
    w650 = Counter(tuple(x-y for x, y in zip(p, q))
                   for p, q in product(orbit27, repeat=2))
    w650.subtract(orbit(R, I[:, 0]))
    w650[(0,) * 6] -= 7
    assert sum(w650.values()) == 650 and min(w650.values()) >= 0
    a, b, c, r, x = symbols('a b c r x')
    s, t, p = a+b+c, a*b+a*c+b*c, a*b*c

    def restriction(weights, d, m=None):
        poly = 0
        for v, k in weights.items():
            i, j, l = (u + Rational(d, 3) for u in (v[0], v[5]-v[0], -v[5]))
            assert all(h.is_Integer and h >= 0 for h in (i, j, l))
            if m is not None:
                k *= Matrix(v).dot(m)**2
            poly += k * a**i * b**j * c**l
        return expand(poly)

    f = restriction(w27, 2)
    assert f == expand(s**2 + 6*t)
    assert restriction(w27, 2, A[:, 1]) == 4*t
    g = restriction(w650, 6)
    assert g == expand((s*s + 6*t)*(t*t + 6*s*p) - 8*s*t*p - 7*p*p)

    def da(h):
        return a * h.diff(a) - c * h.diff(c)

    def db(h):
        return b * h.diff(b) - c * h.diff(c)

    D = 2*s*s - 3*t
    edge = {b: 1, c: 0}
    Q = expand(D.subs(edge))
    R1 = 4*r*r - 7*r + 4
    R2 = 34*r*r - 67*r + 34
    for h, slope, scale in ((f, R1, 60), (g, R2, 240)):
        u, v = da(h), db(h)
        det = da(u)*db(v) - db(u)**2
        assert expand(resultant(Q, (r*u-v).subs(edge), a) - scale*slope) == 0
        if h == f:
            assert expand(det - 16*t*D) == 0

            def tangent(e):
                return D.diff(a)*e.diff(c) - D.diff(c)*e.diff(a)

            assert rem((u*tangent(v) - v*tangent(u)).subs(edge), Q, a) == 180*(a-2)
        else:
            assert expand(det.subs(edge) - 144*a**5*Q) == 0

    # The two sets of six projective directions are disjoint and reduced.
    all_slopes = []
    for h in (R1, R2):
        for y in (r, 1-r, r/(r-1)):
            all_slopes.append(cancel(h.subs(r, y)).as_numer_denom()[0])
    q = Poly(prod(all_slopes), r)
    assert q.degree() == 12 and q.gcd(q.diff()).degree() == 0

    freq = Counter()
    for v, m in w650.items():
        freq[int(v[0] + v[5])] += m
    assert freq == Counter({i: [180, 144, 74, 16, 1][abs(i)]
                            for i in range(-4, 5)})
    P = sum(j * freq[j] * chebyshevu(j-1, x) for j in range(1, 5))
    assert expand(P - 8*(x+4)*(2*x+1)*(2*x+3)) == 0
    H = x*P - (1-x*x)*P.diff(x)
    assert expand(H - 8*(2*x*x+8*x+5)*(8*x*x+4*x-7)) == 0
    for m, value in [(A[:, 1], 8*(4*x+1)*(2*x*x+8*x+5)),
                     (I[:, 0] - I[:, 5], 16*(4*x+1)*(2*x*x+3))]:
        moment = sum(k * Matrix(v).dot(m)**2 * chebyshevt(int(abs(v[0]+v[5])), x)
                     for v, k in w650.items())
        assert expand(moment - value) == 0
    print("Corner conic, 12 distinct directions, 650 circle and transverse moments verified")


def triples():
    # Exercise the obstruction when three divides the number of packets.
    # Record a permutation on the actual 5*3 labels, the first three
    # packets in one factor and the last two in another.
    for shift in product(range(3), repeat=5):
        def g(i, a):
            return (1 - i if i < 2 else i), (a + shift[i]) % 3

        def cube(i, a):
            return g(*g(*g(i, a)))

        assert all(cube(i, a) == (i, a) for i in range(2, 5)
                   for a in range(3))
        assert cube(0, 0)[0] == 1
        assert all(cube(*cube(i, a)) == (i, a)
                   for i in range(5) for a in range(3))
    print("All 243 lifts of one swap on five triples pass the cube test")


if __name__ == "__main__":
    coxeter_and_norm()
    d4_fixed_plane()
    trace_constants()
    corners()
    triples()
