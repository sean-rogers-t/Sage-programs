"""Exact controls for STRETCH_ALL_LEVELS and STRETCH_UNIFORM_CONGRUENCE.

Use Sage Python. No imports of the stretch implementation. The A3 controls
use the local node/triple order theorem as a separate input, with its own
independent local standard-basis tests. They test compatibility, not that
the general CSM formula has been proved by checking a finite list.
"""
from itertools import combinations, product
from math import gcd
from sage.all import RootSystem, ZZ, matrix


def corner():
    # Enumerate the local inertia lattice directly and compute the degree
    # of the character on the one-dimensional quotient as a subgroup gcd.
    count = 0
    for m in range(1, 12):
        for a, b in product(range(4), repeat=2):
            # u1=(a,1), u2=(b,1). Allows rank one or two.
            # Scalar orders chosen integral on Lambda by taking one common
            # functional and arbitrary multiples of m.
            reps = [(i, j) for i, j in product(range(m), repeat=2)
                    if (a*i+b*j) % m == (i+j) % m == 0]
            d = m*m // len(reps)
            for k1, k2 in [(-m, m), (-m, 0), (0, -m),
                           (a-2*m-4, b+2*m+1), (a-5, b+m-5)]:
                # Last two need k_i = u_i(L) mod m.
                if not all((i*k1+j*k2) % m == 0 for i, j in reps):
                    continue
                if min(k1, k2) >= 0 or max(k1, k2) < 0:
                    continue
                g = gcd(k1, k2)
                r, s = abs(k2)//g, abs(k1)//g
                e = next(t for t in range(1, m+1) if (t*r % m, t*s % m) in reps)
                degree = gcd(k1, k2, *((i*k1+j*k2)//m for i, j in reps))
                assert (m*degree*e*r, m*degree*e*s) == (d*abs(k2), d*abs(k1))
                count += 1
    print(count, "lattice sectors, including equality in either orientation")


def parabolics():
    # Maximal parabolics suffice by adjoining the missing simple roots
    # of a larger parabolic to any full-rank subset.
    simple = RootSystem(["E", 6]).root_lattice()
    roots = [tuple(int(a[i]) for i in range(1, 7)) for a in simple.positive_roots()]
    exps = set()
    for i in range(6):
        local = [a[:i]+a[i+1:] for a in roots if not a[i]]
        for rows in combinations(local, 5):
            # Every spanning set contains a basis over Q. Supersets lower
            # the quotient exponent by divisibility.
            A = matrix(ZZ, rows)
            if A.det():
                exps.add(int(A.elementary_divisors()[-1]))
    assert exps == {1, 2}
    print("E6 proper parabolic exponents", sorted(exps))


def high_counts(a, b, c):
    # A3_REGULAR_DEGREES, on the simply connected torus. Shifted labels.
    # Along each endpoint we count persistent and sufficiently late polar
    # values of A2 nodes and triples. Pair (a,b) retained at the LAST ray.
    def end(a, b, c):
        h4 = a+2*b+3*c-6
        g, t = gcd(a, b), gcd(a, b, c)
        nodes = 3*(a+b-2*g+1)
        triples = 4*(t-1)*(t-2)+6*(t-1)*(g-t)
        return (nodes*((t-1)+(g-t)*(4*c >= h4))
                + triples+(4*(g-1)*(g-2)-triples)*(6*c >= h4))

    # Middle facet. Each nontrivial pair of string roots is a node.
    # Enumerate their indices rather than using the resulting gcd formula.
    h2 = a+2*b+c-4
    middle = 0
    for i, j in product(range(1, a), range(1, c)):
        left = (i*b) % a == 0
        right = (j*b) % c == 0
        if (left and i*c % a == 0) or (right and j*a % c == 0):
            middle += 1
        else:
            middle += 2*(b+left*c+right*a) >= h2
    # [P:Q]=4. The primitive generators are 4,2,4 times the
    # fundamental coweights, so angular lift degrees are 1,2,1.
    return end(c, b, a), 2*middle, end(a, b, c)


def type_a():
    count = 0
    assert high_counts(2, 3, 2)[1] == 2  # Exact height equality.
    for m in range(1, 15):
        expected = None
        for labels in product(range(1, 6), repeat=3):
            if m*min(labels) < 2:
                continue
            ans = high_counts(*(m*j for j in labels))
            actual = tuple(a % m for a in ans)
            if expected is None:
                expected = actual
            assert expected == actual and actual[0] == actual[-1], (labels, ans)
            count += 1
    print(count, "oriented A3 triples of facet counts from local polar orders")


if __name__ == "__main__":
    corner()
    parabolics()
    type_a()

