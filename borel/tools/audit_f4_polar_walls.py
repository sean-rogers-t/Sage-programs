"""Wall checks for F4_POLAR_REVIEW §§9-10. Python 3 with SymPy.

Enumerate exact signed equivalence classes (0, pi, +/-a, +/-b, +/-c);
only equality, opposite equality and axis membership matter.
"""
from itertools import combinations, product
from sympy import Matrix, Poly, Rational, diff, expand, prod

from audit_f4_polar_jets import (x, y, z, a, b, c, P3, P4, P6, P9, XYZ, ABC,
                                  equal, grad)


def walls():
    # The names 0, 1 are the two self-opposite phases, 2,3,4
    # and their negatives are the three other possible signed classes.
    result = set()
    for self_opposite_axis in ((0,), (0, 1)):  # B3, C3
        for v in product((0, 1, 2, 3, 4, -2, -3, -4), repeat=3):
            pinned = {X for X, r in zip(XYZ, v) if r in self_opposite_axis}
            for i, j in combinations(range(3), 2):
                u, w = v[i], v[j]
                if u == w:
                    pinned.add(XYZ[i]-XYZ[j])
                if u == (w if w in (0, 1) else -w):
                    pinned.add(XYZ[i]+XYZ[j])
            result.add(frozenset(pinned))
    return result


AXES = frozenset(XYZ)
DIAGS = frozenset(XYZ[i]+s*XYZ[j] for i, j in combinations(range(3), 2)
                  for s in (1, -1))
FULL = AXES | DIAGS
FOUR = frozenset((y, z, y-z, y+z))
POINTS = set()
for l, m in combinations(FULL, 2):
    v = grad(l).cross(grad(m))
    POINTS.add(tuple(v / next(a for a in v if a)))
INC = {v: frozenset(l for l in FULL if l.subs(dict(zip(XYZ, v))) == 0)
       for v in POINTS}
assert sorted(map(len, INC.values())) == [2]*6+[3]*4+[4]*3
assert prod(FULL).expand() in (P9.expand(), -P9.expand())


def product_checks(pinned, factors, g):
    if not pinned <= factors:
        return False
    R = factors - pinned
    if not R:
        return True
    P = FULL - pinned
    for v, lines in INC.items():
        if len(P & lines) >= 3 and len(R & lines) >= 2:
            if P & lines != R & lines:
                assert factors == DIAGS and len(R & lines) == 2
                assert len(lines) == 4 and not pinned & lines
        if x in lines and R & lines:
            if g == 3 and len(lines & AXES) == 1:
                assert all(diff(r, x) == 0 for r in R & lines)
            else:
                assert g*len(R & lines) != len(R)*len((FULL-factors) & lines)
    return True


def cubic_subspace(pinned):
    # Linear equations on a,b,c imposed by divisibility by the wall product.
    rows = []
    for l in pinned:
        i = next(i for i in XYZ if diff(l, i))
        on = P3.subs(i, i-l/diff(l, i))
        rows.extend([[diff(coeff, ci) for ci in ABC]
                     for coeff in Poly(on.expand(), *XYZ).coeffs()])
    return Matrix(rows).nullspace()


def quotient(p, B):
    q, r = Poly(p, *XYZ).div(Poly(B, *XYZ))
    assert r.as_expr() == 0
    return q.as_expr()


def cubic_checks(pinned):
    space = cubic_subspace(pinned)
    if not space:
        return False
    assert len(pinned) <= 3
    if len(pinned) == 3:
        return True
    polys = [quotient(P3.subs(dict(zip(ABC, v))), prod(pinned)) for v in space]
    P = FULL - pinned
    assert any(all(len(P & inc)*(3-len(pinned)) < len(P)
                   for inc in INC.values() if l in inc) for l in P)
    for v, inc in INC.items():
        if len(P & inc) < 3:
            continue
        at = dict(zip(XYZ, v))
        # Singular R for some nonzero coefficient vector?
        mat = Matrix.hstack(*(grad(f).subs(at) for f in polys))
        if mat.nullspace():
            assert len(pinned) == 1 and pinned <= AXES
            assert len(inc) == 4 and not pinned & inc
    return True


def diagonal_direction():
    R = -a*(x*y+z*z)+c*z*(x+y)
    equal((x-y)*R, P3.subs(b, a))
    H = grad(R).jacobian(XYZ)
    equal(H.det(), 2*a*(a*a-c*c))
    assert H.subs({a: 0, c: 1}).nullspace()[0] == Matrix([-1, 1, 0])
    for sign in (-1, 1):
        equal(R.subs(c, sign*a), -a*(x-sign*z)*(y-sign*z))
        assert H.subs({a: 1, c: sign}).nullspace()[0] == Matrix([sign, sign, 1])
    assert Matrix([[4, 2, 1], [4, 0, 2], [12, 2, 0]]).det() != 0


if __name__ == "__main__":
    patterns = walls() - {frozenset()}
    print("Distinct nonempty wall patterns:", len(patterns))
    print("Applicable degree-six changes:", sum(product_checks(B, DIAGS, 3)
                                                  for B in patterns))
    print("Applicable degree-four changes:", sum(product_checks(B, FOUR, 5)
                                                   for B in patterns))
    print("Applicable cubic changes:", sum(cubic_checks(B) for B in patterns))
    diagonal_direction()
    print("Projective incidence, coefficient subspace and quotient jets passed")
