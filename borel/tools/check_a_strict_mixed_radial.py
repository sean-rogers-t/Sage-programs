"""Exact controls for mixed lists and the degree bound on the radial line.

These checks are independent of the full real specialization, incidence
and curvature arguments. They do not sample characters to infer a group.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd

import sympy as sp


def balanced(count):
    # An effective central minus is represented by scalar exp(2pi i j/n)
    # with j*k = n/2 modulo n. Evaluate its action on the balanced weight
    # from the integral GL_n lift (1,0,1,0,...), of size n/2.
    for n in range(6, 129, 2):
        for k in range(n):
            q = n // gcd(k, n)
            minus = [j for j in range(n) if j * k % n == n // 2]
            assert bool(minus) == (q % 2 == 0)
            if minus:
                signs = {(-1) ** j for j in minus}
                assert signs == {(-1) ** (q // 2)}
                count["central orders tested"] += 1

    # Actual sign equations on the residues. Each pair ratio is a unit
    # fixed by inversion, so it is +/-1. A real balanced unit must have
    # product of ratios +1. Only q divisible by four should survive.
    for n in range(6, 23, 2):
        for phase in (1, -1):
            found = []
            for ratios in product((-1, 1), repeat=n // 2):
                if any(r != 1 for r in ratios[2:]):
                    continue
                if ratios[0] * ratios[1] != phase:
                    continue
                if sum(r < 0 for r in ratios) % 2 == 0:
                    found.append(ratios)
            assert len(found) == (2 if phase == 1 else 0)
            count["balanced unit systems"] += 1


def shape(count):
    # Curved graph with derivative on B equal to a rank l-1 symmetric
    # matrix, whose kernel maps to the normal. Use an indefinite S too.
    x = sp.Symbol("x")
    for l in range(1, 7):
        v = sp.Matrix([(-1) ** j * (j + 1) for j in range(l)])
        A = sp.eye(l) * v.dot(v) - v * v.T
        for signs in ([1] * l, [(-1) ** j for j in range(l)], [1] + [0] * (l - 1)):
            S = sp.diag(*signs)
            M = A + (x - 3) * S
            det = sp.Poly(M.det(method="berkowitz"), x)
            assert det.eval(3) == 0
            assert det.degree() <= sum(sign != 0 for sign in signs)
            assert det.diff().eval(3) != 0 and v.dot(S * v) != 0
            count["simple pencil roots"] += 1
        # The negative control has zero curvature in the null direction.
        assert (A + (x - 3) * A).det(method="berkowitz").expand() == 0
        count["zero curvature controls"] += 1

    # Orthogonality over a splitting field checked via interpolation for
    # a companion pencil with N real simple roots. The diagonal metric is
    # indefinite in an eigenbasis.
    for d in range(2, 9):
        a = sp.Matrix([[j**k for k in range(d)] for j in range(1, d + 1)])
        J = sp.diag(*[(-1) ** i for i in range(d)])
        S = a.inv() * J * a.inv().T
        R = -a.inv() * J * sp.diag(*range(1, d + 1)) * a.inv().T
        assert S == S.T and R == R.T and a * S * a.T == J
        for j in range(d):
            assert (R + (j + 1) * S) * a[j, :].T == sp.zeros(d, 1)
            count["distinct projected normals"] += 1


def incidence(count):
    # Exhaust the small cardinality constraints of the cubic argument
    # without using the inequality n>=10. A group with fewer than
    # three distinct slopes per leading reciprocal set is also tested.
    for n in range(7, 33):
        for k in range(1, n):
            a = [min(i, k) * (n - max(i, k)) for i in range(1, n)]
            assert Q(max(a), sum(a)) == Q(2, n)
            assert min(a) > 0
            count["Cartan column maxima"] += 1

    for m in range(3, 301):
        lower = Q(2 * m - 3, 5 * m - 4)
        if m == 3:
            assert Q(2, 8) < lower < Q(2, 7)
        else:
            assert lower > Q(2, 7)
        count["outside row bounds"] += 1

    for a in combinations(range(5), 3):
        for b in combinations(range(5), 3):
            assert set(a) & set(b)
            count["two-branch overlaps"] += 1

    # Normalized outside group weight w=W/A, B weight 1-2w.
    # The two B rows have weights >w. One is a singleton.
    for n in range(7, 65):
        for b in (2, 3):
            if n - 1 - b < 6:
                continue
            low = max(Q(0), (1 - Q(2 * b, n)) / 2)
            high = min(Q(1, 4), Q(2, n))
            assert low >= high
            count["impossible cubic intervals"] += 1


if __name__ == "__main__":
    count = Counter()
    balanced(count)
    shape(count)
    incidence(count)
    for k in sorted(count):
        print(k, count[k])
