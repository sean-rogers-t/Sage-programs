"""Independent exact checks of the pin review, including a sharp-root warning."""
from fractions import Fraction
from itertools import permutations, product

import sympy as s


def graph(left, right):
    """Fix value 1 on the first left-hand node of the complete bipartite graph."""
    neighbors = (Fraction(-2), Fraction(-1, 2))
    found = set()
    for r in product(neighbors, repeat=right):
        for other in product([r[0]*t for t in neighbors], repeat=left-1):
            l = (Fraction(1),) + other
            if not all(x/y in neighbors for x in l for y in r):
                continue
            if any(sum(x == -2*y for x in l) > 1 for y in r):
                continue
            if any(sum(y == -2*x for y in r) > 1 for x in l):
                continue
            found.add((l, r))
    return found


def check_graph():
    for left, right in product(range(1, 7), repeat=2):
        found = graph(left, right)
        assert bool(found) == (min(left, right) == 1)
    assert all(x*y*z != 1 for x, y, z in product((Fraction(-2), Fraction(-1, 2)), repeat=3))


def check_triangles():
    # Direct three-column finite determinants avoid using derivative rules for
    # a constant exponential generator. Each variable has its own column.
    x = s.symbols("x:3")
    mat = s.Matrix(3, 3, lambda i, j: (1+2*i+j)*x[j]**2 + (3-i+5*j)*x[j] + (1 if i == j else 0))
    det = mat.det().expand()
    adj = mat.adjugate()
    b_num = adj * s.Matrix(3, 3, lambda i, j: mat[i, j].diff(x[j]))
    for v, w, l in permutations(range(3)):
        a, b, c = x[v], x[w], x[l]
        # d_l B_vw = -B_vl B_lw, with denominators cleared.
        num = b_num[v, w]
        assert s.expand(num.diff(c)*det - num*det.diff(c) + b_num[v, l]*b_num[l, w]) == 0
        # The numerator of B_wv is independent of x_w.
        assert b_num[w, v].diff(b) == 0
        assert s.expand(det.diff(b)*det.diff(c) - det*det.diff(b, c) - b_num[w, l]*b_num[l, w]) == 0


def check_cubic():
    x = s.symbols("x:6")
    a, b, i, k, j, o = x
    t, u, r, q, z = s.symbols("t u r q z")
    li, lk, lj, lo = s.symbols("li lk lj lo")
    y = t*(a+b) + li*i + lk*k + lj*j + lo*o
    m = r*(a+b) + q*(li*i+lk*k) + lj*j + z*lo*o
    h = (y**2-u**2*(a-b)**2)*m
    lap = sum(h.diff(v, 2) for v in x)
    drift = s.cancel(2*(h.diff(a)-h.diff(b))/(a-b))
    norm = sum(y.diff(v)**2 for v in x)
    pairing = sum(y.diff(v)*m.diff(v) for v in x)
    assert s.expand(lap + drift - (2*norm-12*u*u)*m - 4*pairing*y) == 0
    for x1, x2, coeff in ((i, k, li*lk), (i, i, li**2), (k, k, lk**2)):
        assert h.diff(x1, x2, a).subs(q, -s.Rational(1, 2)).expand() == (2*coeff*(r-t)).expand()
    one_exception = h.subs({z: -2, r: t})
    assert s.expand(one_exception.diff(o, a, a) - 4*lo*u**2) == 0
    assert s.expand(one_exception.diff(o, o, a) + 6*t*lo**2) == 0
    for zz in (-2, -s.Rational(1, 2)):
        spec = {r: t, q: -s.Rational(1, 2), z: zz}
        # Impose both translation sums before applying harmonicity.
        eq1 = sum(y.diff(v) for v in x)
        eq2 = sum(m.diff(v) for v in x).subs(spec)
        subs = s.solve([eq1, eq2], [li, lj], dict=True)[0]
        if zz == -2:
            assert subs[lj].subs(t, 0) == lo
        else:
            assert subs[lj] == -2*t
            # Independent elimination of the quadratic sums.
            red = s.expand((norm-6*u**2+2*pairing).subs(spec).subs(subs))
            assert red == 18*t**2-6*u**2


def check_nonunit_roots():
    # Six equal-order amplitudes and a seventh suppressed one. Both nonunit
    # real roots occur, but they cannot coincide in residue after rescaling.
    z, x, e = s.symbols("z x e")
    p = (1-e**12*z**2)*(z**2-1)**5
    assert s.Poly(p, z).degree() == 12
    assert len(s.Poly(p.subs(e, 0), z).terms()) == 6
    assert p.subs(z, 1/e**6) == p.subs(z, -1/e**6) == 0
    init = s.cancel(e**60*p.subs(z, x/e**6)).subs(e, 0)
    assert s.expand(init-x**10*(1-x*x)) == 0
    assert all(init.diff(x).subs(x, t) != 0 for t in (1, -1))
    assert s.cancel(p.subs(z, 1+e*x)/e**5).subs(e, 0) == 32*x**5


if __name__ == "__main__":
    check_graph()
    check_triangles()
    check_cubic()
    check_nonunit_roots()
    print("Pin review passed. Six orientations, 36 graphs, cubic derivatives and sharp-root warning.")
