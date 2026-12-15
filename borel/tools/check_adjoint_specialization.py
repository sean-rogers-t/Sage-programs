"""Check facet geometry and genus arithmetic in ADJOINT_ORDERED_SPECIALIZATION.
Inputs include previously established affine branch and angular degrees.
"""
from itertools import product
from collections import Counter
from sympy import Matrix, Rational
from check_exceptional_specialization import cartan


def roots(a):
    r = a.rows
    rows = a.tolist()
    todo = [tuple(int(i == j) for i in range(r)) for j in range(r)]
    seen = set(todo)
    while todo:
        u = todo.pop()
        for i in range(r):
            v = list(u)
            v[i] -= sum(x*y for x, y in zip(rows[i], u))
            v = tuple(v)
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return seen


def order(a):
    value = 1
    for v in roots(a):
        h = sum(v)
        if h > 0:
            value *= Rational(h+1, h)
    return value


def triangulate(vertices, height):
    # Cone on a diagonal of a crosspolytope and choose one of each
    # remaining opposite pair. Determinants include radial height.
    center = [2*Rational(sum(col), len(vertices)) for col in zip(*vertices)]
    pairs = set()
    for u in vertices:
        v = tuple(c-x for c, x in zip(center, u))
        assert v in vertices and v != u
        pairs.add(tuple(sorted((u, v))))
    first = pairs.pop()
    return sum(abs(Matrix(first+tail).det()) for tail in product(*pairs))/height


def check(a, degree, branch, exp, g0):
    r = a.rows
    w = order(a)
    phi = roots(a)
    cycles = Counter()
    for i in range(r):
        height = max(u[i] for u in phi)
        face = [u for u in phi if u[i] == height]
        if Matrix(face).rank() != r:
            continue
        b = a.copy()
        b.row_del(i)
        b.col_del(i)
        orbit = w/order(b)
        if len(face) == r:
            ang = abs(Matrix(face).det())/height
            assert ang == 1
        elif r in (4, 8):
            # Remove the F4 short root at the center.
            vertices = [u for u in face if
                        any(len(face)*z != sum(col) for z, col in zip(u, zip(*face)))]
            assert len(vertices) == 2*(r-1)
            ang = triangulate(vertices, height)
        else:
            assert height == 1
            ang = {6:17, 7:280}[r]
        cycles[height] += orbit*ang
    assert dict(cycles) == exp
    assert sum(a*b for a, b in cycles.items()) == degree
    j = degree - sum(cycles.values())
    assert 2*(g0-1) == branch+j-2*degree and 1 < g0 < branch//2-1
    assert branch >= 2*degree and degree >= 18
    assert (branch+j-1)//(2*degree) == {2:1, 4:2, 6:4, 7:4, 8:4}[r]
    print(r, dict(cycles), "infinity index", j, "genus", g0)


if __name__ == "__main__":
    check(Matrix([[2,-3],[-1,2]]), 18, 36, {3:6}, 7)
    check(Matrix([[2,-1,0,0],[-1,2,-1,0],[0,-2,2,-1],[0,0,-1,2]]),
          384, 1536, {2:192}, 481)
    check(cartan(6), 918, 8748, {1:918}, 3457)
    check(cartan(7), 16832, 140224, {1:15680,2:576}, 53569)
    check(cartan(8), 328320, 2626560, {2:138240,3:17280}, 1071361)

