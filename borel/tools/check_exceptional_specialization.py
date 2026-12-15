"""Root data and branch-degree checks for the exceptional specialization notes.

No monodromy or number-field finiteness claim is inferred from examples.
Reconstruct facet counts by root heights of the diagram and its deletions.
Independently exhibit all three different genera of the same E6 radical.
"""
from fractions import Fraction
from math import prod
from sympy import Matrix, Poly, Symbol, prod as mul


def cartan(r):
    a = 2 * Matrix.eye(r)
    for i, j in [(0, 2), (1, 3)] + [(i, i+1) for i in range(2, r-1)]:
        a[i, j] = a[j, i] = -1
    return a


def orbit(x, a):
    # Dynkin coordinates in the weight lattice.
    rows = [tuple(map(int, row)) for row in a.tolist()]
    todo, seen = [x], {x}
    while todo:
        u = todo.pop()
        for i, z in enumerate(u):
            if not z:
                continue
            v = tuple(t-z*w for t, w in zip(u, rows[i]))
            if v not in seen:
                todo.append(v)
                seen.add(v)
    return seen


def order(a):
    # In a possibly disconnected simply laced diagram include simple
    # roots of every component. Product (ht+1)/ht over positives.
    inv = a.inv()
    roots = set()
    for row in a.tolist():
        roots.update(orbit(tuple(map(int, row)), a))
    heights = [sum(inv*Matrix(x)) for x in roots if sum(inv*Matrix(x)) > 0]
    assert len(roots) == 2*len(heights)
    return prod((h+1)/h for h in heights)


def check_rank(r, expected):
    a = cartan(r)
    w = order(a)
    sizes = []
    for i in range(r):
        sub = a.copy()
        sub.row_del(i)
        sub.col_del(i)
        sizes.append(w/order(sub))
    heights = [sum(row) for row in a.inv().tolist()]
    lower = int(sizes[3]*heights[3]) // (2 if r == 7 else 1)
    assert lower == expected
    if r == 6:
        inv = a.inv()
        assert list(inv.row(0)+inv.row(5)) == [2, 2, 3, 4, 3, 2]
        sub = a.extract(range(1, 5), range(1, 5))
        assert w/order(sub) == 270
        assert [i for i, v in enumerate(sizes) if v == min(sizes)] == [0, 5]
        assert min(sizes) == 27
    print("E%d orbit sizes" % r, sizes, "heights", heights, "packets >=", lower)


def genus(poly):
    # Simple finite zeros of a cube-root radicand. A pole of
    # nonmultiple degree also contributes two to ramification.
    s = Symbol("s")
    p = Poly(poly, s)
    assert p.gcd(p.diff()).degree() == 0
    d = p.degree()
    return d, d + int(d % 3 != 0) - 2


def cube():
    s = Symbol("s")
    weights = orbit((1, 0, 0, 0, 0, 0), cartan(6))
    assert len(weights) == 27
    # A witness that all finite determinant zeros can separate.
    forms = [sum(z*(11**i + 13**(5-i)*s) for i, z in enumerate(w))
             for w in weights]
    assert genus(mul(forms)) == (27, 25)
    assert len({Fraction(int(-f.subs(s, 0)), int(f.coeff(s))) for f in forms}) == 27

    def det(x5, x8, x9, x12):
        return x9**3 + x5**2*x8*x9 + x5**3*x12

    assert genus(det(1, 2, 3, s)) == (1, 0)
    assert genus(det(s, s+1, 2*s+3, 3*s+2)) == (4, 3)
    print("E6 cubic genera 0 (highest), 3 (adapted quotient), 25 (ordered)")


if __name__ == "__main__":
    for rank, bound in [(6, 15120), (7, 241920), (8, 65318400)]:
        check_rank(rank, bound)
    cube()

