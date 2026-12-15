"""Exact checks of A_STRICT_PARITY_FOUR.md.

Run from borel with python tools/check_a_strict_parity_four.py.
We test ordinary-letter jets, the actual Schur character via Jacobi--Trudi,
and the pin obstruction. Synthetic row twists are kept separate from
geometric examples.
"""

from collections import Counter
from itertools import accumulate, combinations, product
from math import comb, lcm, prod

import sympy as sp

from check_a_strict_parity_cubic import schur_series


def det(rows):
    """Fraction-free integer determinant."""
    a = [list(row) for row in rows]
    if not a:
        return 1
    n, sign, previous = len(a), 1, 1
    for k in range(n - 1):
        if not a[k][k]:
            j = next((j for j in range(k + 1, n) if a[j][k]), None)
            if j is None:
                return 0
            a[k], a[j] = a[j], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            m = a[i][k]
            for j in range(k + 1, n):
                v = pivot * a[i][j] - m * a[k][j]
                assert v % previous == 0
                a[i][j] = v // previous
        previous = pivot
    return sign * a[-1][-1]


def tau(nodes, twists):
    n = len(nodes)
    den = [prod(x - y for y in nodes if x != y) for x in nodes]
    common = lcm(*den)
    weights = [t * (common // d) for t, d in zip(twists, den)]
    moment = [sum(t * x**i for t, x in zip(weights, nodes)) for i in range(2*n - 1)]
    return [det([moment[i:i + h] for i in range(h)]) for h in range(n + 1)]


def partitions(degree, length, cap=None):
    if not degree:
        yield ()
    elif length:
        if cap is None:
            cap = degree
        for i in range(1, min(cap, degree) + 1):
            for rest in partitions(degree - i, length - 1, i):
                yield (i,) + rest


def slots(shape, size):
    return tuple(i + (shape[size - 1 - i] if size - i <= len(shape) else 0)
                 for i in range(size))


def content(shape, size):
    return prod(size + j - i for i, width in enumerate(shape) for j in range(width))


def mate(shape, r, s):
    if len(shape) > s or (shape and shape[0] > r):
        return None
    answer = [s - sum(width >= j for width in shape) for j in reversed(range(1, r + 1))]
    return tuple(x for x in answer if x)


def audit_jets(nodes, twists, p, r, s):
    """Independent ordinary columns (1+X)^M and w_M (1+Y)^M."""
    n, q = len(nodes), len(nodes) - p
    hankel = tau(nodes, twists)
    assert hankel[0] and hankel[n] and not hankel[q]
    assert max(i for i in range(q) if hankel[i]) == q-r
    assert min(i for i in range(q + 1, n + 1) if hankel[i]) == q+s
    m = r*s
    aa = [[comb(x, j) for x in nodes] for j in range(p + m)]
    bb = [[w*comb(x, j) for w, x in zip(twists, nodes)] for j in range(q + m)]
    constant = None
    count = terms = 0
    for d in range(m + 1):
        for i in range(d + 1):
            for u in partitions(i, p):
                for v in partitions(d-i, q):
                    cols = [aa[j] for j in slots(u, p)] + [bb[j] for j in slots(v, q)]
                    value = det(cols)
                    count += 1
                    if d < m or mate(u, r, s) != v:
                        assert not value, (nodes, p, q, u, v, value)
                    else:
                        assert value, (nodes, p, q, u, v)
                        ratio = value * (-1)**i * content(u, p) * content(v, q)
                        if constant is None:
                            constant = ratio
                        assert ratio == constant
                        terms += 1
    assert terms == comb(r+s, s)
    return count


def quartic(x, y):
    p, q = len(x), len(y)
    cp = sp.Rational(1, p*(p**2-1))
    cq = sp.Rational(1, q*(q**2-1))
    a, b = sp.Rational(1, p)*sum(x), sp.Rational(1, q)*sum(y)
    z = a - b
    u, v = (sum((xx-a)**j for xx in x) for j in (2, 3))
    w, t = (sum((yy-b)**j for yy in y) for j in (2, 3))
    return (z**4 - 6*z**2*(cp*u+cq*w) - 4*z*(cp*v-cq*t)
            + 3*cp/p*u**2 + 3*cq/q*w**2 - 6*(p*q-1)*cp*cq*u*w)


def actual():
    count = Counter()
    for p in range(2, 6):
        candidates = {
            (3, 3)*(p - 2) + (2, 2, 2),
            (2, 4) + (5, 3)*(p - 2) + (6,),
            (4,) + (3, 3)*(p - 2) + (4, 2),
        }
        for gaps in sorted(candidates):
            assert sum(g % 2 == 0 for g in gaps) == 3
            nodes = tuple(accumulate((0,) + gaps))
            count["quartic jets"] += audit_jets(nodes, [(-1)**m for m in nodes], p, 2, 2)
            count["quartic cases"] += 1
            letters = [1]*p + [-1]*p
            norm = schur_series(gaps[::-1], letters, [1]*p + [0]*p, 4)
            assert norm[:4] == [0]*4 and norm[4]
            vectors = [
                (tuple(range(p)), tuple(range(2, 2*p + 2, 2))),
                (tuple(3*i**2 + 1 for i in range(p)), tuple(-i for i in range(p))),
                ((1, -1) + (0,)*(p-2), (0,)*p),
                ((4,)*p, (4,)*p),
                (tuple(2**i for i in range(p)), tuple(3**i for i in range(p))),
            ]
            for x, y in vectors:
                got = schur_series(gaps[::-1], letters, list(x)+[-v for v in y], 4)
                assert got[:4] == [0]*4
                assert got[4] == norm[4] * quartic(x, y), (gaps, x, y, got)
                count["Jacobi-Trudi"] += 1
    # Large rectangles on staircase examples, including 2+3 of order six.
    for p, q in ((1, 3), (2, 3), (3, 2), (2, 4), (3, 3)):
        nodes = list(range(0, 2*(p + q), 2))
        count["rectangle jets"] += audit_jets(nodes, [1]*len(nodes), p, q, p)
    return count


def synthetic():
    """Nongeometric examples of (4) with unequal cluster sizes."""
    count = Counter()
    for p, q, r, s in ((3, 2, 2, 2), (2, 3, 2, 2), (5, 3, 2, 2),
                       (6, 4, 2, 2), (2, 6, 2, 2), (4, 3, 1, 3),
                       (4, 3, 2, 3), (3, 5, 3, 2)):
        nodes = [i**2 + 2*i for i in range(p+q)]
        den = [x**(q-r)+7 for x in nodes]
        numer = [x**(p-s)+3 for x in nodes]
        twists = [m*(lcm(*den)//d) for m, d in zip(numer, den)]
        count["synthetic jets"] += audit_jets(nodes, twists, p, r, s)
        count["synthetic cases"] += 1
    return count


def negative_ratio_controls():
    """For a 2+3 quartic the zeroth moment has a triple negative root."""
    t = sp.Symbol("t")
    count = 0
    for gaps in product((2, 3, 4, 5), repeat=4):
        if sum(g % 2 == 0 for g in gaps) != 3:
            continue
        nodes = list(accumulate((0,) + gaps))
        f = sp.Poly(sum(t**x/prod(x-y for y in nodes if y != x)
                        for x in nodes), t, domain=sp.QQ)
        triple = sp.gcd(f, sp.gcd(f.diff(), f.diff().diff()))
        assert triple.count_roots(-sp.oo, 0) == 0
        count += 1
    return Counter({"2+3 exclusions": count})


def differential():
    # Independently expand the six Schur products in power sums, including
    # two free means. Then extract the root-normal and Laplacian formulas.
    p, q, a, b, u, v, w, t, h, x = sp.symbols("p q a b u v w t h x")
    cp = 1/(p*(p**2-1))
    cq = 1/(q*(q**2-1))
    e, f, g = p*a, p*a**2+u, p*a**3+3*a*u+v
    i, j, k = q*b, q*b**2+w, q*b**3+3*b*w+t
    schur = (
        cp/p*(e**4+3*f**2-4*e*g) + cq/q*(i**4+3*j**2-4*i*k)
        -4*cp/q*(e**3-g)*i - 4*cq/p*e*(i**3-k)
        +3*(e**2+f)*(i**2-j)/(p*(p+1)*q*(q-1))
        +3*(e**2-f)*(i**2+j)/(p*(p-1)*q*(q+1))
    )
    z = a-b
    expected = (z**4 - 6*z**2*(cp*u+cq*w) - 4*z*(cp*v-cq*t)
                + 3*cp/p*u**2 + 3*cq/q*w**2 - 6*(p*q-1)*cp*cq*u*w)
    assert sp.cancel(schur-expected) == 0
    # Move two equal entries x in opposite directions.
    displaced = schur.subs({u: u+2*h**2, v: v+6*x*h**2})
    second = displaced.diff(h, 2).subs(h, 0)
    predicted = -24*cp*((z+x)**2-x**2-u/p+(p*q-1)*cq*w)
    assert sp.cancel(second-predicted) == 0
    laplacian = (schur.diff(a, 2)/p + schur.diff(b, 2)/q
                 + 2*(p-1)*schur.diff(u) + 2*(q-1)*schur.diff(w)
                 + 4*u*schur.diff(u, 2) + 4*w*schur.diff(w, 2))
    at_mean = {a: 1, b: 0, u: 0, v: 0, w: 0, t: 0}
    assert sp.cancel(laplacian.subs(at_mean)-12/(p+1)-12/(q+1)) == 0

    xx, yy = sp.symbols("x:2"), sp.symbols("y:2")
    assert sp.expand(quartic(xx, yy) - prod(i-j for i in xx for j in yy)) == 0
    point = [1, -1, 8, -8, 4, -4, 7, -7]
    assert len(set(point)) == 8
    for r in range(8):
        coords = list(point)
        coords[r] += h
        value = quartic(coords[:4], coords[4:])
        assert value.subs(h, 0) == value.diff(h).subs(h, 0) == 0
    return Counter({"symbolic identities": 4, "regular singular example": 1})


def pin_witnesses():
    """Search a rational witness on the intersection of the two planes."""
    count = 0
    for p, q in product(range(2, 6), repeat=2):
        n = p + q + 1
        for omit in (True, False):
            weight = list(range(1, n-1)) if omit else list(range(1, n))
            weight.append(-sum(weight))
            if omit:
                weight.append(0)
            assert sum(weight) == 0 and len(set(weight)) == n
            alpha = [1, -1] + [0]*(n-2)
            kernel = sp.Matrix([alpha, weight, [1]*n]).nullspace()
            assert len(kernel) == n-3
            rays = kernel + [x+y for x, y in combinations(kernel, 2)]
            for ray in rays:
                # Ordinary exact centered second difference with two radii.
                def f(h):
                    coords = list(ray + h*sp.Matrix(alpha))
                    return quartic(coords[:p], coords[p:p+q])
                a = f(1) - 2*f(0) + f(-1)
                b = f(2) - 2*f(0) + f(-2)
                if 16*a-b:
                    count += 1
                    break
            else:
                raise AssertionError((p, q, weight))
    return Counter({"pin witnesses": count})


if __name__ == "__main__":
    total = actual() + synthetic() + negative_ratio_controls() + differential() + pin_witnesses()
    print("Two-cluster tangent and pin tests passed")
    for key in sorted(total):
        print(key, total[key])
