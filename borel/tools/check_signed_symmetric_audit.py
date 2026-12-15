"""Full rational branch-line checks for signed symmetric powers in rank three.

All six critical algebras are computed over QQ. One prime is used for a
nonvanishing certificate on the line parameter. For k=2 the characteristic
polynomial is also computed directly over QQ unless --quick is supplied.
"""

import argparse
from collections import Counter
from itertools import combinations_with_replacement

from sage.all import GF, QQ, PolynomialRing, matrix, prod
from sage.rings.polynomial.term_order import TermOrder


prime = 65537


def weights(typ, k):
    letters = [tuple(int(i == j) * s for j in range(3)) for i in range(3) for s in (-1, 1)]
    if typ == "B":
        letters.append((0, 0, 0))
    result = Counter()
    levels = [(k, 1)] + ([(k - 2, -1)] if typ in ("B", "D") else [])
    for size, coefficient in levels:
        for word in combinations_with_replacement(letters, size):
            mu = tuple(sum(v[i] for v in word) for i in range(3))
            result[mu] += coefficient
    for mu, value in result.items():
        assert result[tuple(map(abs, mu))] == value >= 0
    return {mu: v for mu, v in result.items() if min(mu) >= 0 and v}


def signed_term(x, j):
    if not j:
        return x.parent().one()
    u, v = x.parent()(2), x
    for _ in range(1, j):
        u, v = v, x * v - u
    return v


def system(typ, k):
    P = PolynomialRing(
        QQ, names=("x", "y", "z", "s"), order=TermOrder("wdegrevlex", (1, 1, 1, k))
    )
    x = P.gens()[:3]
    s = P.gen(3)
    phi = sum(
        c * prod(signed_term(a, j) for a, j in zip(x, mu))
        for mu, c in weights(typ, k).items()
    )
    Q = [phi.derivative(t) for t in x]
    J = matrix(
        P,
        [
            [a * q * int(i == j) + (a * a - 4) * q.derivative(t) for j, t in enumerate(x)]
            for i, (a, q) in enumerate(zip(x, Q))
        ],
    ).det()
    line = (1 + 2 * s, 2 - 3 * s, 3 + 5 * s)
    eq = [(a * a - 4) * q * q - h**2 for a, q, h in zip(x, Q, line)] + [J]
    if typ != "B":
        # Exclude a fixed point of x -> -x on the entire line.
        assert P.ideal(eq + list(x)).is_one()
    return P.ideal(eq)


def standard(G, expected):
    P = G[0].parent()
    leads = [g.lm() for g in G]
    seen, todo = set(), {P.one()}
    while todo:
        a = todo.pop()
        if a in seen or any(t.divides(a) for t in leads):
            continue
        seen.add(a)
        assert len(seen) <= expected
        todo.update(a * t for t in P.gens())
    assert len(seen) == expected
    return list(seen)


def characteristic(G, expected):
    P = G[0].parent()
    B = standard(G, expected)
    index = {b.exponents()[0]: i for i, b in enumerate(B)}
    M = matrix(P.base_ring(), expected)
    for i, b in enumerate(B):
        for e, c in (P.gen(3) * b).reduce(G).dict().items():
            M[i, index[e]] = c
    return M.charpoly()


def check_polynomial(f, needed):
    assert f.degree() > 0
    assert (f // f.gcd(f.derivative())).degree() == needed
    t = f.parent().gen()
    assert f.gcd((1 + 2 * t) * (2 - 3 * t) * (3 + 5 * t)) == 1


def run(typ, k, quick):
    length = 3 * (2 * k) ** 3
    needed = length if typ == "B" else length // 2
    I = system(typ, k)
    G = list(I.groebner_basis(algorithm="libsingular:std"))
    G = [g * (1 / g.lc()) for g in G]
    assert all(g.lc() == 1 and g.denominator() % prime for g in G)
    standard(G, length)
    P = I.ring().change_ring(GF(prime))
    Gp = [P(g) for g in G]
    fp = characteristic(Gp, length)
    check_polynomial(fp, needed)
    test = "nonvanishing by reduction"
    if k == 2 and not quick:
        f = characteristic(G, length)
        check_polynomial(f, needed)
        assert f.change_ring(GF(prime)) == fp
        test = "also direct rational characteristic polynomial"
    print(typ, k, "QQ length", length, "distinct branch values", needed, test, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    for k in (2, 3):
        for typ in ("B", "C", "D"):
            run(typ, k, args.quick)
