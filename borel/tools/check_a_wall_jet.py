"""A_WALL_JET.md, exact checks for the one-repeat and five-node arguments.

Run with python tools/check_a_wall_jet.py or sage -python tools/check_a_wall_jet.py.
The checks use just the standard library and require enabled assertions.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod


def possible(left, middle, right):
    n = left + middle + right
    N = set(range(left, left + middle))
    vertices = set(range(n))
    choices = [N ^ set(range(i, j))
               for i in range(n + 1) for j in range(i, n + 1)]
    for mask in range(1, 1 << (n - 1)):
        X = {i for i in vertices if mask >> i & 1}
        Y = vertices - X
        if not (1 <= len(X & N) <= 2 and 1 <= len(Y & N) <= 2):
            continue
        rows = [[D for D in choices if len(D) > 1 and
                 D & (X if i in X else Y) == {i}] for i in range(n)]

        def extend(D):
            i = len(D)
            if i == n:
                reached = {0}
                for _ in vertices:
                    reached |= set().union(*(D[j] for j in reached))
                return len(reached) == n
            for U in rows[i]:
                if U in D or any((i in V) != (j in U) for j, V in enumerate(D)):
                    continue
                if any((U ^ D[j]) <= N or (U ^ D[j]) <= vertices - N
                       for j in U if j < i):
                    continue
                if extend(D + [U]):
                    return True
            return False

        if extend([]):
            return True
    return False


def five_nodes():
    """Switch at 0, then compare the six free edge signs to the seven types."""
    V = range(5)
    T = set(combinations(V, 3))

    def ordered(a):
        return tuple(sorted(a))

    cases = [set(), T, set(product((0,), (1,), (2,3,4))),
             set(product((0,), (1,2), (3,4))),
             {e for e in T if not {0,1} <= set(e)},
             {ordered((i,(i+1)%5,(i+3)%5)) for i in V},
             {e for e in T if 0 not in e} | {(0,1,3),(0,2,4)}]
    covered = {frozenset(ordered(p[i] for i in e) for e in case)
               for case in cases for p in permutations(V)}
    for mask in range(64):
        neg = {e for i, e in enumerate(combinations(range(1,5), 2))
               if mask >> i & 1}
        assert frozenset(e for e in T if len(neg & set(combinations(e,2))) % 2) in covered
    assert len(covered) == 64
    assert len({len(e) for e in cases}) == 7


class Polynomial:
    """Sparse polynomials in s, v, x, y, d with integer coefficients."""

    def __init__(self, terms):
        self.terms = {e: a for e, a in terms.items() if a}

    def __add__(self, other):
        p = defaultdict(int, self.terms)
        for e, a in other.terms.items():
            p[e] += a
        return Polynomial(p)

    def __sub__(self, other):
        return self + (-1) * other

    def __rmul__(self, scalar):
        assert isinstance(scalar, int)
        return Polynomial({e: scalar * a for e, a in self.terms.items()})

    def __mul__(self, other):
        p = defaultdict(int)
        for e, a in self.terms.items():
            for f, b in other.terms.items():
                p[tuple(i + j for i, j in zip(e, f))] += a * b
        return Polynomial(p)

    def __pow__(self, exponent):
        assert exponent == 2
        return self * self

    def evaluate(self, values):
        return sum(a * prod(x ** i for x, i in zip(values, e))
                   for e, a in self.terms.items())


def margin():
    """Expand L^2 Q_A Q_B (H^2 T - V) using the formulas in section 7."""
    s, v, x, y, d = [Polynomial({tuple(int(i == j) for i in range(5)): 1})
                     for j in range(5)]
    Y = s + v
    Z = Y + y
    X = Z + 4 * Y + x
    E = X + Y + Z
    H = v + Z + d
    R = (X + Y)**2 - (Y + Z)**2
    L = (X + Y)**2 + (Y + Z)**2
    w1 = (X + s) * (E + d)
    w2 = s * (Y + Z + d)
    w3 = v * (Z + d)
    w4 = (v + Z) * d
    QA, QB = w1 * w3, w2 * w4
    JA, JB = w1 * Y * Z + w3 * X * E, w2 * Z * E + w4 * X * Y
    K = X * Y * Z * E
    result = (2 * K * L * H**2 * (R * (QA + QB) + L * (JA + JB))
              - L * R * (X + Z)**2 * QA * QB
              - JA * QB * (X + Y)**2 * (2 * L - R)**2
              - JB * QA * (Y + Z)**2 * (2 * L + R)**2)
    assert len(result.terms) == 2075
    assert all(sum(e) == 14 and a > 0 for e, a in result.terms.items())
    return result


def direct(values):
    """Cross-check the expansion from z-coordinates and triangle products.

    Normalize by H. The homogeneous polynomial identity uses only the
    displayed formulas for T and V, so no center-distance relation is needed.
    """
    s, v, x, y, d = values
    H = 2 * v + s + y + d
    s, v, x, y, d = [Fraction(c, H) for c in values]
    z4 = -d
    z3 = v - 1
    z2 = -1 - s
    z1 = z2 - (z4 - z3) - 4 * (z3 - z2) - x
    z = [None, z1, z2, z3, z4]
    a, b = z3 - z1, z4 - z2
    L = a * a + b * b
    r = (a * a - b * b) / L
    m = [r]
    for i in range(1, 5):
        numerator = prod(abs(z[i] - z[j]) for j in range(1, 5) if (i - j) % 2)
        m.append(numerator / abs(z[i] * (1 + z[i])))
    T = 2 * sum(m[i] * m[j] * m[k] for i, j, k in combinations(range(5), 3)
                if i or k - j == 2)
    V = r * (z2 - z1 + z4 - z3)**2
    V += (m[1] + m[3]) * (a * (2 - r))**2
    V += (m[2] + m[4]) * (b * (2 + r))**2
    return H**14 * L**2 * prod(abs(t * (1 + t)) for t in z[1:]) * (T - V)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the checker with assertions enabled.")
    assert not any(possible(a, b, c) for a in range(3)
                   for b in range(2, 5) for c in range(3))
    five_nodes()
    polynomial = margin()
    for point in product((1, 3), repeat=5):
        assert direct(point) == polynomial.evaluate(point)
    print("Section 5: no bipartite survivor")
    print("Section 7: 64 switched graphs, 7 types")
    print("Trace margin: 2075 positive terms, 32 exact evaluation checks")
