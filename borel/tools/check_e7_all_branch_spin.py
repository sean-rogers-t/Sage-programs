"""E7_ALL_BRANCH_SPIN.md, finite certificates from the D5 Weyl formula.

Only Python's standard library is needed. Degree bounds in the note
turn 25 moment tests and ten radial tests per residue into identities.
"""

from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod


AXIS = (1, 0, 0, 0, 0)
LINE = (1, 1, 0, 0, 0)
RHO = (4, 3, 2, 1, 0)
POSITIVE = [tuple(int(k == i) + e*int(k == j) for k in range(5))
            for i, j in combinations(range(5), 2) for e in (1, -1)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


@lru_cache(None)
def data(v):
    # Choose one signed permutation w for each w^{-1}v. The even
    # signs contribute determinant +1. The stabilizer alternant
    # is replaced by the product of its positive-root pairings.
    reps = {}
    for p in permutations(range(5)):
        sign = (-1)**sum(p[i] > p[j] for i, j in combinations(range(5), 2))
        for e in product((-1, 1), repeat=5):
            if prod(e) == 1:
                u = [0]*5
                for i, j in enumerate(p):
                    u[j] = e[i]*v[i]
                reps.setdefault(tuple(u), (p, e, sign))
    roots = [r for r in POSITIVE if not dot(v, r)]
    assert (len(roots), len(reps)) == ((12, 10) if v == AXIS else (7, 40))
    return roots, reps


def shifted(n, blue):
    return [2*r + n + int(blue) - 2*int(blue and i >= 3)
            for i, r in enumerate(RHO)]


@lru_cache(None)
def alternant(n, blue, v):
    # Doubled exponents use the same integer lattice on either line.
    mu = shifted(n, blue)
    roots, reps = data(v)
    series = {}
    for u, (p, e, sign) in reps.items():
        w = [e[i]*mu[j] for i, j in enumerate(p)]
        a = sign*prod(dot(r, w) for r in roots)
        h = dot(u, mu)
        series[h] = series.get(h, 0) + a
    return {k: c for k, c in series.items() if c}


@lru_cache(None)
def character(n, blue, v):
    rem = alternant(n, blue, v).copy()
    den = alternant(0, False, v)
    degree = max(den)
    result = {}
    while rem:
        t = max(rem)
        q, r = divmod(rem[t], den[degree])
        assert not r
        a = t-degree
        assert a not in result and q > 0
        result[a] = q
        for h, c in den.items():
            rem[a+h] = rem.get(a+h, 0)-c*q
            if not rem[a+h]:
                del rem[a+h]
    assert all(result[h] == result[-h] for h in result)
    dimnum = prod(dot(r, shifted(n, blue)) for r in POSITIVE)
    dimden = prod(2*dot(r, RHO) for r in POSITIVE)
    assert sum(result.values())*dimden == dimnum
    return result


def moments(n, blue):
    axis = character(n, blue, AXIS)
    line = character(n, blue, LINE)
    d = sum(axis.values())
    a, b = [sum(c*h**k for h, c in axis.items()) for k in (2, 4)]
    assert sum(c*h**2 for h, c in line.items()) == 2*a
    e, r = divmod(sum(c*h**4 for h, c in line.items())-2*b, 6)
    assert not r
    alpha = b - 3*e + 2*a
    beta = e-a
    if not blue:
        val = d*n*(n-1)*(n+8)*(n+9)
        assert 231*alpha == -2*val
        assert 77*beta == val
    else:
        assert 1155*alpha == -2*d*(n+1)*(n-2)*(5*n*n+89*n+368)
        assert 1155*beta == d*(n+1)*(n+9)*(15*n*n+102*n-40)
        assert 1155*(alpha+10*beta) == 28*d*(n+1)*(5*n**3+79*n*n+300*n-76)
    assert alpha < 0 < beta and alpha + 10*beta > 0


def radial(n, blue):
    line = character(n, blue, LINE)
    assert all(h % 2 == 0 for h in line)
    # (s d/ds)^2 at s = i, using h/2 as exponent.
    value = sum(c*(h//2)**2*(1, 0, -1, 0)[(h//2) % 4] for h, c in line.items())
    red_rhs = [
        -n*(n+4)**2*(n+8)*24,
        -(n-1)*(n+3)**2*(n+7)*(n+20),
        -120*(n+2)*(n+6),
        (n-12)*(n+1)*(n+5)**2*(n+9),
    ]
    blue_rhs = [
        -2*n*(n+4)**2*(n+8)*(n+83),
        -6*(n+3)**2*(n+7)*(n**2+18*n-16),
        2*(n+2)*(n+6)*(n**3+7*n**2-64*n-628),
        6*(n+1)*(n+5)*(n**3-3*n**2-186*n-704),
    ]
    assert 48*value == (blue_rhs if blue else red_rhs)[n % 4]
    assert value


def diagram():
    # Recover the D5 subsystem, attachment and blue weight
    # from the E7 diagram in the orthonormal frame.
    edges = [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7)]
    order = [1, 3, 4, 2, 5]
    delta = [tuple(int(k == j) - int(k == j+1) for k in range(5)) for j in range(4)]
    delta.append((0, 0, 0, 1, 1))
    for i, j in combinations(range(5), 2):
        assert dot(delta[i], delta[j]) == -int(tuple(sorted((order[i], order[j]))) in edges)
    assert all(sum(r) == 2*int((i, 6) in edges) for i, r in zip(order, delta))
    assert shifted(3, True) == [v-2*u for v, u in zip(shifted(4, False), delta[-1])]


def main():
    diagram()
    assert character(1, False, LINE) == {-2: 4, 0: 8, 2: 4}
    assert character(1, False, AXIS) == {-1: 8, 1: 8}
    # On LINE, h = sum of two signs. This is twice the actual s-power.
    for blue in (False, True):
        start = 2+int(blue)
        for n in range(start, start+25):
            moments(n, blue)
        for n in range(start, start+40):
            radial(n, blue)
        print(('blue' if blue else 'red'), '25 moment rows, 10 pole rows per residue passed')


if __name__ == "__main__":
    main()
