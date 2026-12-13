"""Exact specialized checks of F4_SHORT_PRODUCT_DEGREE.md.

The final section independently tests the projected arrangements of
the long and short reflections. No external files or packages beyond
SymPy are required.
"""

from collections import Counter
from itertools import combinations, product
from math import gcd, lcm
import sympy as s


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def orient(v):
    return v if next(t for t in v if t) > 0 else tuple(-t for t in v)


def check_facets():
    # Euclidean F4 short roots doubled, one per line.
    short = [tuple(2*int(i == j) for i in range(4)) for j in range(4)]
    short += [(1, *p) for p in product([-1, 1], repeat=3)]
    assert len(set(short)) == 12
    assert tuple(sum(v[i] for v in short) for i in range(4)) == (10, 2, 2, 2)
    # quarter sum gives rho_short=(5,1,1,1)/2.
    oriented = {}
    for trio in combinations(short, 3):
        mat = s.Matrix(trio)
        if mat.rank() != 3:
            continue
        n = mat.nullspace()[0]
        n = n * lcm(*(int(x.q) for x in n))
        v = tuple(map(int, n))
        if sum(v) % 2:
            v = tuple(2*z for z in v)
        for a in [v, tuple(-x for x in v)]:
            # primitive in M dual, the even-sum lattice
            assert gcd(*a, sum(a)//2) == 1
            h = sum(abs(dot(a, w)) for w in short)
            assert h % 4 == 0
            oriented[a] = (dot(a, a), h//4)
    assert Counter(oriented.values()) == {(4, 5): 24, (2, 3): 24}
    b3 = {orient(tuple(z//2 for z in v[1:])) for v in short if v[0] == 0}
    assert b3 == {(1, 0, 0), (0, 1, 0), (0, 0, 1)}
    c3 = {orient((v[0], (v[2]+v[3])//2, (v[2]-v[3])//2))
          for v in short if v[0]+v[1] == 0}
    assert c3 == {(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1),
                  (0, 1, 1), (0, 1, -1)}
    print("Short-root product and all 48 oriented facets checked")


def check_direct_inverse():
    x, U, V, W = s.symbols("x U V W")
    H = (U+V)*(V+W)*(W+U)
    f = [s.cancel(H.diff(z)/H) for z in (U, V, W)]
    X = x+1/x
    counts = []
    for Y, Z, expected, copies in [
        (2, 2, x-3, 1),
        (2, -(X+2)/2, x**2+x+2, 4),
        (-X/3, -X/3, x**2-2, 2),
    ]:
        sub = {U: X, V: Y, W: Z}

        def unit(value):
            num, den = s.cancel(value).as_numer_denom()
            return (s.gcd(num, expected, x) == 1 and
                    s.gcd(den, expected, x) == 1)

        assert unit(x*(X**2-4)*H.subs(sub))
        for i, coord in enumerate((Y, Z), start=1):
            if coord == 2:
                assert unit(f[i].subs(sub))
            else:
                assert s.cancel(f[i].subs(sub)) == 0
                assert unit(coord**2-4)
        eq = s.cancel((x-1/x)*f[0].subs(sub)-1)
        assert unit(eq/expected)
        assert s.Poly(eq.as_numer_denom()[0], x).monic().as_expr() == expected
        assert unit(expected.diff(x))
        if Z != 2:
            free = (W,) if Y == 2 else (V, W)
            jac = s.Matrix([H.diff(z) for z in free]).jacobian(free)
            assert unit(jac.det().subs(sub))
        counts.append(copies*int(s.degree(expected, x)))
    assert counts == [1, 8, 4]
    print("Direct inversion at (1,0,0) yields", counts, "classes")


def check_arrangement():
    # Grid of fourth roots in the C3 angular cover. All full-rank
    # triples of signed pairs have determinant +/-2. The grid therefore
    # contains every solution to their affine equations with RHS 1/2.
    c3 = [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1),
          (0, 1, 1), (0, 1, -1)]
    assert {abs(s.Matrix(rows).det()) for rows in combinations(c3, 3)} == {0, 2}
    vertices = Counter()
    for z in product(range(4), repeat=3):
        if z[0] >= 2:
            continue  # simultaneous sign
        normals = [a for a in c3 if dot(a, z) % 4 == 2]
        if len(normals) < 3:
            continue
        mu = sum((-1)**(k-3) for k in range(3, len(normals)+1)
                 for subset in combinations(normals, k) if s.Matrix(subset).rank() == 3)
        if mu:
            vertices[(len(normals), mu)] += 1
    assert vertices == {(3, 1): 4, (4, 3): 3}
    total = infinity = escape = 0
    for height, table in [(3, vertices), (5, {(3, 1): 1})]:
        for (b, mu), count in table.items():
            m = 24*mu*count
            total += m*height
            infinity += m*(height-1)
            escape += m*(height-gcd(height, b-1))
    actual = 6*total
    assert (total, infinity, escape, actual) == (1056, 720, 288, 6336)
    assert infinity + escape + actual - 2*total == 2*2617-2
    print("Degree 1056, escape and infinity cycle counts, genus 2617 checked")


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def primitive(v):
    return orient(tuple(a//gcd(*v) for a in v))


def projected_degree(long_root):
    # M / Z alpha in basis e2,e3,(e1+e2+e3+e4)/2,
    # with e1=0 for a short root and e1=e2 for a long root.
    t = int(long_root)
    lines = [(t, 0, 0), (1, 0, 0), (0, 1, 0), (-1-t, -1, 2)]
    lines += [(-a*t-b, -c, 1) for a, b, c in product(range(2), repeat=3)]
    lines = [orient(x) for x in lines if any(x)]
    normals = {primitive(cross(a, b)) for a, b in combinations(lines, 2)
               if any(cross(a, b))}
    table = Counter()
    for n in normals:
        h = sum(abs(dot(n, b)) for b in lines)
        assert h % 2 == 0
        # Distinct factors only in the intersection count.
        roots = list({b for b in lines if dot(n, b) == 0})
        # A rank-two pair in n-perp has index gcd(cross(a,b)).
        # Twice this index kills all its angular solutions. The
        # three-letter grid covers each angular grid point m times.
        m = 2*lcm(*(gcd(*cross(a, b)) for a, b in combinations(roots, 2)))
        count = 0
        for z in product(range(m), repeat=3):
            active = [b for b in roots if dot(z, b) % m == m//2]
            for j in range(2, len(active)+1):
                for subset in combinations(active, j):
                    if any(any(cross(subset[0], b)) for b in subset[1:]):
                        count += (-1)**j
        assert count % m == 0
        table[(h//2, count//m)] += 2  # opposite orientations
    if long_root:
        assert table == {(5, 1): 12, (6, 3): 8, (3, 5): 6}
    else:
        assert table == {(3, 3): 12, (5, 1): 6}
    return sum(a*b*c for (a, b), c in table.items())


if __name__ == "__main__":
    check_facets()
    check_direct_inverse()
    check_arrangement()
    assert projected_degree(False) == 138
    assert projected_degree(True) == 294
    print("Projected degrees 138 (short), 294 (long) independently checked")
