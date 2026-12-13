"""All signed exterior vector degrees by the ordinary-node recursion.

Run with Sage Python and assertions enabled. With no arguments compare the
second, third, fourth and terminal columns with the independent calculations.
See SIGNED_COLUMN_RECURSION.md for all formulas.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, factorial

from sage.all import QQ, Partitions, PolynomialRing, prod

from check_signed_column_degrees import degrees as terminal, moment
from check_signed_degree_lifts import degree as moment_degree
from check_signed_quartic_euler import degree as quartic


def B(j, d):
    if not j:
        return 1
    if j < d:
        return 0
    return d * sum((-1)**i * comb(j, i) * (d-i)**(j-1) for i in range(d))


def M(b, d, a):
    return sum((-a)**j * comb(b, j) * B(j, d) for j in range(b+1))


def density(typ, ell, X):
    """Twice the coefficient-extraction density against arcsine measure."""
    T = [2, X]
    for _ in range(ell+1):
        T.append(X*T[-1]-T[-2])
    return {"B": T[ell]+T[ell+1], "C": T[ell]-T[ell+2], "D": T[ell]}[typ]


@lru_cache(None)
def cores(typ, ell, m):
    """Return ordered ordinary-node counts in rank m, sorted by exact gap.

    a,b count pins at 2,-2 in r=-x. Free sizes d are at least two.
    rho[j] tests moments after peeling off one factor per free block,
    with pin factors included in the density. By interpolation the first
    h+1 vanishing moments test the value and all free first partials.
    """
    X = PolynomialRing(QQ, "X").gen()
    weight = density(typ, ell, X)
    out = []
    for a in range(m+1):
        for b in range(m+1-a):
            W = weight*(2-X)**a*(2+X)**b
            mom = [moment(X**j * W) for j in range(m+ell+2)]
            for d in Partitions(m-a-b, min_part=2):
                h = len(d)
                # The free values are roots of the same signed exterior
                # partial polynomial of degree m-ell-1 with unit top term.
                if h >= m-ell:
                    continue
                R = PolynomialRing(QQ, h+1, names="r")
                free = R.gens()[:h]
                S = PolynomialRing(R, "x")
                x = S.gen()
                A = prod(((x-r)**(size-1) for r, size in zip(free, d)), S.one())
                rho = [
                    sum(c*mom[j+i] for i, c in enumerate(A.list()))
                    for j in range(h+ell+1)
                ]
                equations = rho[:h+1]
                good = prod([r*r-4 for r in free] + [u-v for u,v in combinations(free, 2)], R.one())

                def ideal(unit):
                    return R.ideal(equations + [unit*R.gen(h)-1])

                if ideal(good).is_one():
                    continue
                for r in free:
                    # Dividing A by one more copy tests the actual mixed
                    # derivative up to the nonzero product of differences.
                    good *= sum(c*mom[j] for j,c in enumerate((A//(x-r)).list()))
                unpeeled = A * prod([x-r for r in free], S.one())
                for endpoint, count in ((2, a), (-2, b)):
                    if count:
                        W1 = W // (X-endpoint)
                        good *= sum(c*moment(W1*X**j) for j,c in enumerate(unpeeled.list()))
                for gap in range(ell):
                    length = ideal(good*rho[h+gap+1]).vector_space_dimension()
                    assert length >= 0
                    if length:
                        out.append((a, b, tuple(d), gap, int(length)))
                    equations.append(rho[h+gap+1])
    return tuple(out)


def additions(total, n):
    """All distributions among n active blocks and a final passive set."""
    if n == 0:
        yield (total,)
        return
    for i in range(total+1):
        for c in additions(total-i, n-1):
            yield (i,)+c


def contributions(typ, n, k):
    ell = n-k
    for s in range(1, k):
        for deleted in range(min(ell, k-s)):
            for pattern in cores(typ, ell, n-s-deleted):
                a, b, sizes, gap, count = pattern
                if gap < deleted:
                    continue
                infinity = B(s, min(s, gap-deleted+1))
                if not infinity:
                    continue
                # Each tuple is retained multiplicity, beta, local power, number of torus lifts.
                blocks = [(u, 1, 2, 1) for u in (a, b) if u]
                blocks += [(u, 2, 1, 2) for u in sizes]
                H = sum(block[-1] for block in blocks)
                repeat = prod(factorial(e) for e in Counter(sizes).values())
                # Divide by repeat only after summing over ordered additions.
                value = 0
                for extra in additions(deleted, len(blocks)):
                    t = extra[-1]
                    labels = factorial(n-s) // (
                        factorial(t)*prod(factorial(x[0]+c) for x,c in zip(blocks, extra))
                    )
                    local = prod((-lifts)**(j+c)*M(j+c, beta+c, power)
                                 for (j,beta,power,lifts),c in zip(blocks, extra))
                    passive = sum(comb(t,j)*H**(t-j)*factorial(j)*2**j for j in range(t+1))
                    value += labels*local*passive
                assert (count*value) % repeat == 0
                term = comb(n,s) * 2**s * infinity * (count*value // repeat)
                yield s, deleted, pattern, int(term)


def degree(typ, n, k, explain=False):
    if typ not in ("B","C","D") or not (1 <= k <= n-int(typ == "D")):
        raise ValueError("Outside the signed column range")
    volume = 2**n * sum((-1)**j*comb(n,j)*(k-j)**n for j in range(k+1))
    if explain:
        print("Vector volume", volume)
    total = volume
    for s, deleted, pattern, value in contributions(typ,n,k):
        if explain:
            print("Escaping", s, "added", deleted, "node pattern", pattern, "loss", value)
        total -= value
    return total


def compare():
    assert not cores("D", 2, 5)
    for n in range(3,9):
        for typ in "BCD":
            for k in range(2, n+1-int(typ == "D")):
                tests = []
                if k in (2,3):
                    tests.append(moment_degree(typ, "col"+str(k), n))
                if k == 4:
                    tests.append(quartic(typ,n))
                if k >= n-1:
                    tests.append(terminal(typ,n,k)[0])
                if tests:
                    result = degree(typ,n,k)
                    assert all(result == v for v in tests), (typ,n,k,result,tests)
                    print(typ,n,k,result,"comparisons",len(tests),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", nargs=3, metavar=("TYPE","N","K"))
    args = parser.parse_args()
    if args.degree:
        typ, n, k = args.degree
        print("Vector degree", degree(typ, int(n), int(k), explain=True))
    else:
        compare()
