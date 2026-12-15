"""Independent finite audit for F4_MIDDLE_EXACT, at two rank-three facets.

Run sage -python tools/audit_f4_mixed_fresh_middle.py from borel/.
All reduced words, character coefficients, moments and modular tests are
computed here. No F4 program, rank-three alternant or data file is used.
"""
from collections import defaultdict
from itertools import combinations, product
from math import prod

from sage.all import GF, PolynomialRing, ZZ, identity_matrix, matrix, vector


if not __debug__:
    raise RuntimeError("Enable assertions")


def root_system(m):
    """Natural order on B3 (m=1) or C3 (m=2), starting at the inactive end."""
    e = identity_matrix(ZZ, 3).rows()
    simple = matrix([e[0]-e[1], e[1]-e[2], m*e[2]])
    roots = [m*v for v in e]
    roots += [e[i]+sign*e[j] for i, j in combinations(range(3), 2) for sign in (-1, 1)]
    C = matrix(ZZ, 3, 3, lambda i, j: 2*simple[i].dot_product(simple[j]) /
               simple[i].dot_product(simple[i]))
    word = (2, 1, 0) * 3
    transform = identity_matrix(ZZ, 3)
    for i in word:
        transform[i, :] -= C[i, :] * transform
    assert len(word) == len(roots) and transform == -identity_matrix(ZZ, 3)
    return simple, roots, C, word


def diagram(m, d, e):
    return vector(ZZ, (0, d, e) if m == 1 else (0, e, d))


def demazure(data, labels):
    """Integer recursion on deficits. No division in a finite field."""
    simple, roots, C, word = data
    mult = {(0, 0, 0): 1}
    for j in word:
        out = defaultdict(int)
        a, b, c = map(int, C.row(j))
        n = int(labels[j])
        for r, value in mult.items():
            length = n - a*r[0] - b*r[1] - c*r[2] + 1
            for l in range(min(0, length), max(0, length)):
                out[r[:j]+(r[j]+l,)+r[j+1:]] += value if length > 0 else -value
        mult = {v: c for v, c in out.items() if c}
    extreme = tuple(2*C.inverse()*labels)
    assert mult[0, 0, 0] == mult[extreme] == min(mult.values()) == 1
    assert all(mult[tuple(i-j for i, j in zip(extreme, r))] == n for r, n in mult.items())
    # Height-one weights in paired letters make a basis with the top.
    assert [mult[r] for r in ((0, 1, 0), (1, 1, 0), (0, 0, 1))] == [1, 1, 1]
    top = sum((extreme[i]/2) * simple[i] for i in range(3))
    rho = sum(roots)/2
    assert sum(mult.values()) == prod(((top+rho)*r)/(rho*r) for r in roots)
    return mult


def border(mult, costs, units, prime):
    """Specialize the integer bordered moments, then reduce and take the determinant."""
    F = GF(prime)
    R = PolynomialRing(F, "t")
    pairs = [(i, j) for i in range(4) for j in range(i+1)]
    data = {key: defaultdict(int) for key in pairs}
    for r, n in mult.items():
        deg = sum(i*j for i, j in zip(r, costs))
        weight = n * prod(pow(u, k, prime) for u, k in zip(units, r)) % prime
        row = (1,) + r
        for i, j in pairs:
            data[i, j][deg] += weight * row[i] * row[j]
    g = matrix(R, 4, 4, lambda i, j: R(dict(data[max(i, j), min(i, j)]))).det()
    assert g
    return g.shift(-g.valuation()).monic()


def coefficient_options(poly, bound):
    """For each degree record the constant coefficients of possible monic divisors."""
    fac = poly.factor()
    assert fac.value() == poly
    options = [set() for _ in range(1+bound)]
    options[0].add(poly.base_ring().one())
    for h, power in fac:
        assert h[0] and h.is_monic() and h.is_irreducible()
        a = h.degree()
        if a > bound:
            continue
        for _ in range(power):
            for i in range(bound-a, -1, -1):
                options[i+a].update(t * h[0] for t in options[i])
    return options


def check_on(m, data, d, e, candidates, prime, costs, units):
    mult = demazure(data, diagram(m, d, e))
    g = border(mult, costs, units, prime)
    exponents = {}
    for i, j in candidates:
        k = vector(ZZ, 2*data[2].inverse()*diagram(m, i, j))
        assert min(k) >= 0
        assert sum(k) == (10*i + 6*j if m == 1 else 9*i + 8*j)
        exponents[i, j] = k
    options = coefficient_options(g, max(vector(costs)*v for v in exponents.values()))
    F = g.base_ring()
    return {pair for pair, k in exponents.items()
            if prod(F(c)**(-v) for c, v in zip(units, k)) in options[vector(costs)*k]}


def remaining(d, e):
    # The character can supply one copy at label 1 on the long side,
    # or at most label 6 on the short side. A coincident attachment
    # contributes one additional copy when the chosen label equals m.
    def choices(l, m):
        copies = int(l <= (1 if m == 1 else 6)) + int(l == m)
        return (l*n for n in range(copies+1))
    return set(product(choices(d, 1), choices(e, 2))) - {(0, 0)}


def main():
    lines = [(1, 2003, (2, 1, 1), (3, 5, 13)),
             (2, 2011, (1, 2, 1), (7, 11, 17))]
    data = {m: root_system(m) for m in (1, 2)}
    todo = {(d, e): remaining(d, e) for d in range(1, 13) for e in range(1, 13)
            if remaining(d, e)}
    count = lambda: (len(todo), sum(map(len, todo.values())))
    print("Weights and vectors before testing", count(), flush=True)
    assert count() == (78, 122)
    for m, prime, costs, units in lines:
        for (d, e), candidates in list(todo.items()):
            left = check_on(m, data[m], d, e, candidates, prime, costs, units)
            if left:
                todo[d, e] = left
            else:
                del todo[d, e]
        print("After", prime, count(), flush=True)
    assert not todo, todo


if __name__ == "__main__":
    main()
