"""Finite root and polynomial checks for E6_ALL_FULL_FOLDS.md (Python + SymPy)."""
from collections import Counter
from fractions import Fraction
from itertools import combinations

import sympy as sp


EDGES = {(0, 2), (1, 3), (2, 3), (3, 4), (4, 5)}
C = [[2 if i == j else -int(tuple(sorted((i, j))) in EDGES)
      for j in range(6)] for i in range(6)]
N = [tuple(map(int, row)) for row in (3*sp.Matrix(C).inv()).tolist()]


def orbit(i):
    v = tuple(int(k == i) for k in range(6))
    seen = {v}
    queue = [v]
    for a in queue:
        for j, row in enumerate(C):
            b = tuple(x-a[j]*y for x, y in zip(a, row))
            if b not in seen:
                queue.append(b)
                seen.add(b)
    return queue


def connected(I):
    done = [I[0]]
    for j in done:
        for l in I:
            if C[j][l] == -1 and l not in done:
                done.append(l)
    return len(done) == len(I)


def angular_cases(i, d):
    """Levi-dominant normalized directions in the real span of each face."""
    weights = orbit(i)
    assert len(weights) == (27 if i == 0 else 72)
    faces = set()
    extra = set()
    for k in range(1, 6):
        for I in combinations(range(6), k):
            if i not in I or not connected(I):
                continue
            name = "".join(str(j+1) for j in I)
            faces.add(name)
            labels = Counter()
            for v in weights:
                ratios = {
                    Fraction(sum(x*y for x, y in zip(v, N[j])), N[i][j])
                    for j in range(6) if j not in I
                }
                if len(ratios) != 1 or 0 in ratios:
                    continue
                a, = ratios
                t = tuple(d*v[j]/a for j in I)
                if min(t) < 0:
                    continue
                assert all(u.denominator == 1 for u in t)
                t = tuple(map(int, t))
                labels[t] += 1
                if t != tuple(d*int(j == i) for j in I):
                    extra.add((name, t))
            assert labels
    if i == 0:
        assert faces == {"1", "13", "134", "1234", "1345", "12345", "13456"}
        assert extra == {
            ("1234", (0, 0, 0, 6)),
            ("13456", (0, 0, 0, 0, 3)),
            ("12345", (0, 0, 0, 0, 6)),
            ("12345", (0, 0, 0, 0, 0)),
        }
    else:
        assert faces == {"2", "24", "234", "245", "1234", "2345", "2456",
                         "12345", "23456"}
        assert not extra
    print("Node", i+1, "connected faces", sorted(faces), "exceptions", sorted(extra))


def vector_cubic():
    t, u, z = sp.symbols("t u z")
    V = 4*t+u
    H = u**3+4*t*u**2+10*t**2*u+20*t**3-7*V
    F = sp.diff(H, t)/4
    A = sp.diff(H, u)
    assert sp.expand(F-(u**2+5*t*u+15*t**2-7)) == 0
    assert sp.expand(A-F-(u-t)*(2*u+5*t)) == 0
    P = F.subs(t, 2)
    assert P == u**2+10*u+53
    R = sp.rem(((u*u-4)*A**2 - 9*H**2).subs(t, 2), P, u)
    assert R == 12544*u+121324 and sp.gcd(P, R) == 1
    assert sp.rem(F.subs(u, -6*t), t*t-sp.Rational(1, 3), t) == 0
    assert sp.rem(H.subs(u, -6*t)+70*t**3, t*t-sp.Rational(1, 3), t) == 0
    assert sp.rem(A.subs(u, -6*t)-49*t**2, t*t-sp.Rational(1, 3), t) == 0
    eq = sp.expand(9*F.subs(u, t*z)/t**2+z+6).subs(t**(-2), sp.Rational(2, 9))
    assert sp.expand(eq) == 9*z**2+46*z+127
    assert eq.subs(z, 1) and eq.subs(z, -sp.Rational(23, 9))
    print("D5 vector cubic remainders and mixed derivative tests verified.")


def double_spin():
    a, b = sp.symbols("a b")
    G = a**3+3*b*a**2+9*a+3*b
    assert sp.cancel(2*a*G.subs(b, -(a*a+3)/(2*a))+(a*a-3)**2) == 0
    for w in (0, -3, 3):
        # w=a^2 on four repeated (or paired opposite) coordinates.
        e2 = 6*w if w != 3 else -2*w
        assert (w*w + 2*e2 + 6)**2 != (w-4)**4
    print("D5 double-spin eliminations verified.")


if __name__ == "__main__":
    angular_cases(0, 3)
    angular_cases(1, 2)
    vector_cubic()
    double_spin()
