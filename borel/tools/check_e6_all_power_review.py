"""Independent exact checks for E6_ALL_POWER_REVIEW.md, using Python 3 only."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import factorial


# Fundamental-weight coordinates. A is three times the inverse Cartan matrix.
C = ((2, 0, -1, 0, 0, 0), (0, 2, 0, -1, 0, 0),
     (-1, 0, 2, -1, 0, 0), (0, -1, -1, 2, -1, 0),
     (0, 0, 0, -1, 2, -1), (0, 0, 0, 0, -1, 2))
A = ((4, 3, 5, 6, 4, 2), (3, 6, 6, 9, 6, 3),
     (5, 6, 10, 12, 8, 4), (6, 9, 12, 18, 12, 6),
     (4, 6, 8, 12, 10, 5), (2, 3, 4, 6, 5, 4))


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def add(v, w, k=1):
    return tuple(x+k*y for x, y in zip(v, w))


def det(rows):
    """Bareiss elimination, including pivot swaps."""
    a = [list(row) for row in rows]
    n = len(a)
    previous = sign = 1
    for j in range(n-1):
        if not a[j][j]:
            i = next((i for i in range(j+1, n) if a[i][j]), None)
            if i is None:
                return 0
            a[j], a[i] = a[i], a[j]
            sign = -sign
        for i in range(j+1, n):
            for k in range(j+1, n):
                value = a[i][k]*a[j][j] - a[i][j]*a[j][k]
                assert value % previous == 0
                a[i][k] = value // previous
        previous = a[j][j]
    return sign*a[-1][-1]


def orbit(v):
    seen = {v}
    stack = [v]
    while stack:
        x = stack.pop()
        for i, root in enumerate(C):
            y = add(x, root, -x[i])
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return sorted(seen)


def character(lam):
    """Full Demazure strings, finding a reduced longest word using rho."""
    rho = (1,)*6
    f = Counter({lam: 1})
    length = 0
    while max(rho) > 0:
        i = next(i for i, x in enumerate(rho) if x > 0)
        rho = add(rho, C[i], -rho[i])
        length += 1
        g = Counter()
        for m, k in f.items():
            for j in range(min(0, m[i]+1), max(0, m[i]+1)):
                g[add(m, C[i], -j)] += k if m[i] >= 0 else -k
        f = Counter({m: k for m, k in g.items() if k})
    assert length == 36 and rho == (-1,)*6 and min(f.values()) > 0
    return f


def angular(m):
    """Twice the D5 exponent, for simple order 1,3,4,5,2."""
    a, b, c, d, e, _ = m
    return (2*(a+c+d)+b+e, 2*(c+d)+b+e, 2*d+b+e, b+e, b-e)


def faces():
    assert det(C) == 3
    assert all(dot(a, c) == 3*(i == j) for i, a in enumerate(A)
               for j, c in enumerate(C))
    small = orbit((1, 0, 0, 0, 0, 0))
    f = character((2, 0, 0, 0, 0, 0))
    assert len(small) == 27 and sum(f.values()) == 351
    square = Counter(add(x, y) for x, y in combinations_with_replacement(small, 2))
    dual = Counter(tuple(-u for u in x) for x in small)
    assert square == f + dual
    counts = Counter()
    for chosen in product((0, 1), repeat=6):
        if not any(chosen):
            continue
        normal = tuple(dot(chosen, row) for row in A)
        h = max(dot(normal, x) for x in small)
        top = [x for x in small if dot(normal, x) == h]
        face = Counter({x: k for x, k in f.items() if dot(normal, x) == 2*h})
        assert max(dot(normal, x) for x in f) == 2*h
        counts[len(top)] += 1
        if chosen == (0, 0, 0, 0, 0, 1):
            assert h == 2 and len(top) == 10
            assert {angular(x) for x in top} == {
                tuple(s*(j == i) for j in range(5))
                for i in range(5) for s in (-2, 2)}
            assert sum(face.values()) == 54
        else:
            # A nonzero Gram determinant verifies linear independence.
            assert det([[dot(x, y) for y in top] for x in top])
            assert face == Counter(add(x, y)
                                   for x, y in combinations_with_replacement(top, 2))
    assert sum(counts.values()) == 63 and counts[6] == counts[10] == 1
    print("Dominant normal supports by vertex count:", dict(sorted(counts.items())))
    layers = {d: [] for d in (0, 3, 6, 9, 12)}
    for m, k in f.items():
        layers[4-dot(A[5], m)].append((angular(m), k))
    assert [sum(k for _, k in layer) for layer in layers.values()] == [54, 144, 136, 16, 1]
    return layers


def critical_points(layers):
    possibilities = [(l, k) for l in range(6) for k in range(l-5, 6-l, 2)
                     if k*k == (l-2)*(l+1) and (not l or abs(k) != l+1)]
    assert possibilities == [(3, -2), (3, 2)]
    # Coordinates in Z[zeta_6]. The angular letters here are square roots.
    unit = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    count = 0
    for z in product((-1, 0, 1), repeat=5):
        if z.count(0) != 2:
            continue
        count += 1

        def moment(d, *indices):
            a = b = 0
            for e, k in layers[d]:
                x, y = unit[dot(z, e) % 6]
                for i in indices:
                    k *= e[i]
                a += k*x
                b += k*y
            return a, b

        assert moment(0) == moment(3) == (0, 0)
        assert moment(6) == (1, 0)
        assert all(moment(0, i) == (0, 0) for i in range(5))
        h = [[moment(0, i, j) for j in range(5)] for i in range(5)]
        assert not any(b for row in h for _, b in row)
        h = [[a for a, _ in row] for row in h]
        g = [moment(3, i) for i in range(5)]
        assert all(b == -2*a for a, b in g)
        # The gradient equals sqrt(-3) times v.
        v = [-a for a, _ in g]
        assert det(h) == -(4**5)*36*27*4
        bordered = [row+[x] for row, x in zip(h, v)] + [v+[0]]
        assert det(bordered) == det(h)  # v^t h^-1 v = -1
    assert count == 80
    print("80 angular zeros, invertible Hessians, polar coefficient -1/2")


def line_genus():
    facets = ((72, 2, 3*2**5, 0), (27, 4, 2**10//2, 80))
    volume = sum(m*h*v for m, h, v, _ in facets)
    p = sum(m*h*(v-c) for m, h, v, c in facets)
    inf = sum(m*(v-c) for m, _, v, c in facets)
    escaped = sum(m*c for m, _, _, c in facets)
    finite = 6*p+19*escaped
    ramification = finite+p-inf
    genus = 1+ramification//2-p
    assert (volume, p, inf, escaped) == (69120, 60480, 18576, 2160)
    assert (finite, ramification, genus) == (403920, 445824, 162433)
    assert finite-escaped == 6*volume-6*escaped == 401760
    print("Packet degree", p, "and ordered line genus", genus)


def no_pencil(points, degree):
    """Partition 4d projective points into four unordered d-tuples."""
    size = 4*degree
    assert len(points) == len({Fraction(a, b) for a, b in points}) == size
    universe = (1 << size) - 1

    def blocks(bits):
        first = bits & -bits
        others = [1 << j for j in range(size) if (1 << j) & (bits ^ first)]
        for rest in combinations(others, degree-1):
            yield first + sum(rest)

    coeffs = {}
    for group in combinations(range(size), degree):
        c = [1]
        for j in group:
            a, b = points[j]
            c = [a*x+b*y for x, y in zip(c+[0], [0]+c)]
        coeffs[sum(1 << j for j in group)] = c

    def dependent(a, b, c):
        # Test all 3-by-3 minors sharing the leading-coefficient column.
        x = y = 0
        for j in range(degree):
            u = b[j]*a[-1]-a[j]*b[-1]
            v = c[j]*a[-1]-a[j]*c[-1]
            if x*v != y*u:
                return False
            if u:
                x, y = u, v
            elif v:
                return False
        assert x
        return True

    a = [1]+[0]*(degree-1)+[1]
    b = [2]+a[1:]
    assert dependent(a, b, [3]+a[1:])
    assert not dependent(a, b, [1, 1]+a[2:])
    checked = 0
    for i in blocks(universe):
        a = coeffs[i]
        for j in blocks(universe ^ i):
            b = coeffs[j]
            rest = universe ^ i ^ j
            for k in blocks(rest):
                if dependent(a, b, coeffs[k]):
                    assert not dependent(a, b, coeffs[rest ^ k])
                checked += 1
    assert checked == factorial(size)//(factorial(degree)**4*factorial(4))
    return checked


def binary():
    roots = orbit((0, 1, 0, 0, 0, 0))
    v = orbit((0, 0, 0, 0, 0, 1))
    normals = [tuple(dot(row, x) for row in A) for x in v]
    assert len(roots) == 72 and len(v) == 27
    assert not set(v).intersection(tuple(-x for x in m) for m in v)

    def support(f):
        return tuple(i for i, w in enumerate(normals) if dot(f, w) % 2)

    supports = {support(f) for f in product((0, 1), repeat=6)}
    assert Counter(map(len, supports)) == {0: 1, 12: 36, 16: 27}
    assert {s for s in supports if len(s) == 12} == {support(a) for a in roots}
    assert {s for s in supports if len(s) == 16} == {support(x) for x in v}
    a, b = (1, 3, 7, 17, 41, 97), (11, 5, 31, 13, 29, 47)
    values = [(dot(a, w), dot(b, w)) for w in normals]
    assert len({Fraction(x, y) for x, y in values}) == 27
    for d, f in [(3, (0, 1, 0, 0, 0, 0)), (4, (0, 0, 0, 0, 0, 1))]:
        points = [values[j] for j in support(f)]
        checked = no_pencil(points, d)
        print("Support", 4*d, "no pencil in", checked, "partitions")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    critical_points(faces())
    line_genus()
    binary()
