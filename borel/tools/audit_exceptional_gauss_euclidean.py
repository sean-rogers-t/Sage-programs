"""Independent exact replay of the section, fold and facet separation tests.

Run with Python 3 and SymPy. Coordinates of Euclidean roots are doubled.
No Sage, Weyl frame traversal, random search, or extension field arithmetic.
"""

from itertools import combinations, product
from math import comb, isqrt
from collections import defaultdict
from sympy import Matrix, Poly, symbols

X = symbols("X")
P, Q = 1009, 1000003
SECTIONS = {
    4: ((657, 827, 267, 820), (69, 21, 412, 563), 793),
    6: ((813, 588, 842, 83, 497, 781), (825, 747, 272, 679, 823, 625), 362),
    7: ((120, 506, 61, 224, 787, 295, 133), (332, 971, 155, 405, 667, 50, 75), 733),
    8: (
        (32, 471, 500, 465, 400, 507, 587, 197),
        (233, 380, 986, 385, 130, 198, 722, 45),
        906,
    ),
}
NORMALS = {
    4: ((318032, 108178, 221002), (351955, 557615, 590434)),
    8: (
        (600966, 201569, 940929, 870865, 93917, 795895, 57904),
        (446199, 661361, 941880, 890060, 90767, 780747, 188998),
    ),
}


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def euclidean(n):
    for i, j in combinations(range(n), 2):
        for a, b in product((-2, 2), repeat=2):
            yield tuple(a * (k == i) + b * (k == j) for k in range(n))
    for s in product((-1, 1), repeat=n):
        if n == 4 or s.count(-1) % 2 == 0:
            yield s
    if n == 4:
        for i in range(n):
            for a in (-2, 2):
                yield tuple(a * (k == i) for k in range(n))


def basis(n):
    if n == 4:
        return Matrix([[0, 2, -2, 0], [0, 0, 2, -2], [0, 0, 0, 2], [1, -1, -1, -1]])
    rows = [[1, -1, -1, -1, -1, -1, -1, 1], [2, 2, 0, 0, 0, 0, 0, 0]]
    for i in range(6):
        rows.append([2 * (k == i + 1) - 2 * (k == i) for k in range(8)])
    return Matrix(rows)


def roots_and_directions(n):
    A = basis(n)
    ambient = Matrix(list(euclidean(A.rows)))
    coords = ambient * A.inv()
    roots, sections = [], []
    for i in range(ambient.rows):
        row = coords.row(i)
        if any(row[n:]):
            continue
        assert all(x.is_Integer for x in row)
        roots.append(tuple(map(int, row[:n])))
        b = ambient.row(i)
        if dot(b, b) == 8:
            sections.append(tuple(int(dot(b, A.row(j)) // 4) for j in range(n)))
    assert len(roots) == {4: 48, 6: 72, 7: 126, 8: 240}[n]
    # Long roots form one Weyl orbit. Check a spanning minor modulo P.
    squares = [[a[i] * a[j] for i in range(n) for j in range(i, n)] for a in sections]
    assert len(echelon(squares)[1]) == n * (n + 1) // 2
    v = tuple(int(dot(A.row(0), A.row(j)) // 4) for j in range(n))
    assert v in sections
    weights = [dot(a, v) for a in roots]
    assert set(weights) == {-2, -1, 0, 1, 2}
    assert weights.count(-2) == weights.count(2) == 1
    return roots, weights


def echelon(rows):
    R = [[x % P for x in row] for row in rows]
    pivots = []
    det = 1
    for j in range(len(R[0])):
        i = len(pivots)
        k = next((l for l in range(i, len(R)) if R[l][j]), None)
        if k is None:
            continue
        R[i], R[k] = R[k], R[i]
        pivot = R[i][j]
        det = det * pivot * (1 if i == k else -1) % P
        inv = pow(pivot, -1, P)
        R[i] = [x * inv % P for x in R[i]]
        for l, row in enumerate(R):
            if l != i and row[j]:
                R[l] = [(x - row[j] * y) % P for x, y in zip(row, R[i])]
        pivots.append(j)
    return R, pivots, det if len(pivots) == len(R) else 0


def evaluate(z, t, roots, weights):
    vals = []
    for a, e in zip(roots, weights):
        m = pow(t, e, P)
        for u, power in zip(z, a):
            m = m * pow(u, power, P) % P
        vals.append(m)
    n = len(z)
    H = [
        [sum(v * a[i] * a[j] for v, a in zip(vals, roots)) % P for j in range(n)]
        for i in range(n)
    ]
    return H, vals


def interpolate(z, roots, weights):
    # Cauchy-Binet gives degree <= 2n+2 for t^(n+1) det H.
    n = len(z)
    f, g = Poly(0, X, modulus=P), Poly(1, X, modulus=P)
    for t in range(1, 2 * n + 4):
        H, _ = evaluate(z, t, roots, weights)
        value = pow(t, n + 1, P) * echelon(H)[2]
        coeff = (value - int(f.eval(t))) * pow(int(g.eval(t)), -1, P) % P
        f += g * Poly(coeff, X, modulus=P)
        g *= Poly(X - t, X, modulus=P)
    return f


def powmod(a, e, f):
    b = Poly(1, X, modulus=P)
    while e:
        if e & 1:
            b = (b * a).rem(f)
        e >>= 1
        a = (a * a).rem(f)
    return b


def sections(n):
    z, w, t = SECTIONS[n]
    roots, weights = roots_and_directions(n)
    f = interpolate(z, roots, weights)
    N = 2 * n + 2
    assert f.degree() == N and f.eval(0)
    x = Poly(X, X, modulus=P)
    y = x
    for i in range(1, N + 1):
        y = powmod(y, P, f)
        if i <= N // 2:
            assert f.gcd(y - x).degree() == 0
    assert y == x
    g = interpolate(w, roots, weights)
    assert not g.eval(t) and g.diff().eval(t)
    H, vals = evaluate(w, t, roots, weights)
    U, pivots, _ = echelon(H)
    assert len(pivots) == n - 1
    j = next(i for i in range(n) if i not in pivots)
    v = [1] * n
    for i, k in enumerate(pivots):
        v[k] = -U[i][j] % P
    assert all(dot(row, v) % P == 0 for row in H)
    cube = sum(s * dot(a, v) ** 3 for s, a in zip(vals, roots)) % P
    assert cube
    print(n, "section coefficients, descending", [int(t) % P for t in f.all_coeffs()])
    print(
        n,
        "section derivative, normalized kernel, cubic",
        int(g.diff().eval(t)) % P,
        v,
        cube,
        flush=True,
    )


def axes(n):
    # Each opposite pair of long roots determines the facet midpoint
    # and one tangential axis. Store all these vectors at scale four.
    roots = [r for r in euclidean(n) if dot(r, r) == 8]
    data = defaultdict(list)
    for a, b in combinations(roots, 2):
        if dot(a, b):
            continue
        u = tuple(i + j for i, j in zip(a, b))
        v = tuple(i - j for i, j in zip(a, b))
        data[u].append(v)
    assert len(data) == {4: 24, 8: 2160}[n]
    support = list(euclidean(n))
    for u, vs in data.items():
        assert len(vs) == n - 1
        frame = [*vs, u]
        assert all(dot(v, v) == 16 for v in frame)
        assert all(dot(v, w) == 0 for v, w in combinations(frame, 2))
        height = [dot(u, r) for r in support]
        assert max(height) == 8 and height.count(8) == 2 * (n - 1) + int(n == 4)
        # Every first lower layer is of the expected half-sign type.
        first = [r for r, v in zip(support, height) if v == 4]
        assert not any(4 < v < 8 for v in height)
        assert len(first) == {4: 8, 8: 64}[n]
        assert all(abs(dot(r, v)) == 4 for r in first for v in vs)
    return data


def shift_norm(f, a):
    # Send f(X) to f(X+sqrt(a))*f(X-sqrt(a)), avoiding any root choices.
    e, o = [0] * len(f), [0] * len(f)
    powers = [pow(a, j, Q) for j in range(len(f) // 2 + 1)]
    for i, c in enumerate(f):
        if c:
            for j in range(i + 1):
                (o if j % 2 else e)[i - j] += c * comb(i, j) * powers[j // 2]
    out = [0] * (2 * len(f) - 1)
    for i in range(len(f)):
        for j in range(len(f)):
            out[i + j] += e[i] * e[j] - a * o[i] * o[j]
    return [x % Q for x in out]


def separates(n):
    b0, y = NORMALS[n]
    c = int(n == 4)
    assert all(x and t and (x * x + t * t - 1) % Q == 0 for x, t in zip(b0, y))
    assert (c + 2 * sum(y)) % Q == 0
    b = (*b0, 1)
    accepted = []
    for u, vs in axes(n).items():
        h = dot(u, b) % Q
        f = [0, 1]
        for v in vs:
            f = shift_norm(f, 4 * (h * h - dot(v, b) ** 2) % Q)
        value = 0
        for a in reversed(f):
            value = (value * c * h + a) % Q
        if not value:
            accepted.append(u)
    assert set(accepted) == {(0,) * (n - 1) + (i,) for i in (-4, 4)}
    print(n, "admitted scaled facet centers", sorted(accepted), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for p in (P, Q):
        assert all(p % j for j in range(2, isqrt(p) + 1))
    for n in SECTIONS:
        sections(n)
    for n in NORMALS:
        separates(n)
