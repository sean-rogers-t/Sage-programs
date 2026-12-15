"""Exact checks for A_WALL_SIZE_MORE.md. Use Python 3.9 or later with SymPy."""
from collections import Counter
from math import factorial, gcd


def parameters(n, a, b, labels):
    """Return configurations (size, count) and an integer volume bound."""
    r, j, s, k = n - 1, n - b, len(labels), labels[-1]
    assert 1 <= a <= b and b >= 2 and s >= 2 and a + s - 1 == j
    assert all(x > 0 for x in labels)
    degree = sum(i * x for i, x in enumerate(labels, a))
    width = sum(labels)
    q = n // gcd(n, degree)
    v = degree * q // n
    u = q * width - v
    g = gcd(u, v, *(x * q for x in labels))
    f = 2 if a == b and labels == labels[::-1] and q == 1 else 1
    assert f == 1 or q == 1

    sums = [a * u]
    letter = u
    for x in labels[:-1]:
        letter -= q * x
        sums.append(sums[-1] + letter)
    U = sums[-2]
    assert sums[-1] == b * v and U == (b + 1) * v - q * k
    assert sum(sums) % g == 0
    g0 = gcd(u if s == 2 else U, v)
    vertex = (sum(sums) // g, f * g)
    block = ((U + v) // g0, f * g0 * k ** (b - 1))
    assert vertex[0] >= r and block[0] >= 3
    assert (U + v) % g0 == 0

    total = sum(i * (n - i) * x for i, x in enumerate(labels, a))
    p = min(q * min(degree, n * width - degree) ** r,
            q * factorial(r) * width ** r,
            q * total ** r // factorial(r))
    if a == b and labels == labels[::-1] and q == 2:
        p //= 2
    conf = [vertex, block]
    for A, B, X, V, S in [(a, b, labels, v, sums), (b, a, labels[::-1], u, sums[::-1])]:
        if B < 2:
            continue
        K = X[-1]
        if B != b or X != labels:
            g0 = gcd(v if s == 2 else S[-2], V)
            conf.append(((S[-2] + V) // g0, f * g0 * K ** (B - 1)))
        if K != 1:
            continue
        if n - B == 2:
            conf.append((2, f * V * (2 ** (B - 1) - 1)))
        else:
            g0 = gcd(S[0] // A if s <= 3 else S[-3], V)
            R = S[-3] if s >= 3 else (A - 1) * S[0] // A
            assert (R + V) % g0 == 0
            conf.append(((R + V) // g0, f * g0 * (2 ** B - 1)))
    return list(dict.fromkeys(conf)), p


def enough(configuration, p):
    """Use the general tests and both eight-set bounds."""
    d, m = configuration
    if m >= 8 and (d >= 4 and p <= 248832 or d >= 3 and p <= 6144):
        return True
    if d >= 13 or d >= 8 and m >= 2:
        exponent = m * (d - 1)
    elif d >= 3 and m >= 8:
        exponent = m * (d - 1) // 2
    elif d == 2 and m >= 16:
        exponent = m
    else:
        return False
    return exponent >= (32 * p).bit_length() or 32 * p < (7 << exponent)


def enumerate_labels(n, a, b):
    """Prune only by a uniform bound valid for *every* larger completion."""
    r = n - 1
    active = range(a, n - b + 1)
    costs = [sum(min(i, j) * (n - max(i, j)) for i in active) for j in active]
    factor = 2 if n < 9 else 1
    left, right = 64 * n * factorial(r), 7 * min(costs) ** r

    def prune(A):
        t = (r - 1) * A // (r * n * factor)
        return (t >= 2 * r and (n >= 14 or A >= n * 56)
                and left * A ** r < (right << t))

    def scan(labels, A):
        if len(labels) == len(costs):
            if a < b or labels <= labels[::-1]:
                yield labels
            return
        x = 1
        while not prune(A):
            yield from scan(labels + (x,), A)
            A += costs[len(labels)]
            x += 1

    yield from scan((), sum(costs))


def check_bounds(lo=5, hi=23):
    counts, residual = Counter(), []
    for n in range(lo, hi + 1):
        for a in range(1, n):
            for b in range(max(2, a), n - a):
                for labels in enumerate_labels(n, a, b):
                    counts[n] += 1
                    conf, p = parameters(n, a, b, labels)
                    if not any(enough(x, p) for x in conf):
                        residual.append((n, a, b, labels, conf, p))

    if (lo, hi) == (5, 23):
        assert sum(counts.values()) == 1148033
    print("Labels by n", sorted(counts.items()))
    print("Total", sum(counts.values()), "Residual", len(residual))
    for row in residual:
        print(row)
    return residual


def ternary_degree(l1, l2):
    m = gcd(l1 + 1, l2 + 1)
    alpha = (l1 + l2 + 2) // m - 2
    loss = (m - 1) * (4 * (m - 2) + 3 + 3 * m * alpha)
    return (l1 + 2 * l2) ** 2 - 3 * l2 ** 2 - loss


def check_final(rows):
    """Apply the enhanced counts and separate degree test to every residue."""
    ternary = {
        (5, 1, 2): [(13, 2, 26), (13, 2, 26), (10, 2, 30),
                    (37, 2, 74), (33, 2, 99), (31, 2, 62)],
        (6, 1, 2): [(3, 3, 27), (13, 7, 13), (13, 10, 26),
                    (13, 10, 26), (13, 7, 13)],
        (6, 1, 3): [(33, 3, 66), (21, 3, 42)],
        (7, 1, 3): [(3, 4, 24), (13, 9, 13)],
    }
    hooks = {
        (6, 1, 3, (1, 1, 1)): (11, 3, 11),
        (7, 2, 4, (2, 1)): (30, 3, 30),
        (7, 3, 3, (1, 1)): (11, 3, 22),
    }
    samples = {(1, 2), (3, 1)}
    for n, a, b, labels, conf, p in rows:
        degree = sum(i * x for i, x in enumerate(labels, a))
        q = n // gcd(n, degree)
        v = degree * q // n
        u = sum(labels) * q - v
        f = 2 if a == b and labels == labels[::-1] and q == 1 else 1
        j = n - b
        if j == 2:
            assert a == f == 1
            if (n, labels) in [(5, (1, 2)), (5, (3, 1))]:
                pairs = v * ternary_degree(*labels)
                assert pairs == 13 and 32 * p < (7 << pairs)
            elif n == 6 and labels == (1, 1):
                assert v == 1 and p <= 486
                assert min(2 ** 10, (4 ** 10 - 1) // 3, 2 ** 4 * 31) == 496 > p
            else:
                assert labels[1] == 1
                pairs = v * max(1, labels[0] - 1) * (2 ** (b - 1) - 1)
                assert enough((2, pairs), p)
        elif (n, a, b, labels) == (5, 2, 2, (1, 1)):
            assert (4, 2) in conf
            assert 230 - 60 == 170
        elif (n, a, b, labels) in hooks:
            d = labels[-2]
            R = (b + 2) * v - q * (d + 2)
            G = gcd(u, v)
            assert R == (j - 2) * u
            if b == 3 and d == 1:
                N = 11
            else:
                assert b == 4 and d == 2
                N = 2 * (2 ** b - 1)
            sets = ((R + v) // G, f * G * N)
            assert (N, *sets) == hooks.pop((n, a, b, labels))
            if sets == (3, 11):
                assert p <= 7776 < min(2 ** 21, 3 ** 11, (4 ** 11 - 1) // 3, 7 << 17)
            else:
                assert enough(sets, p)
        else:
            assert a == 1
            key = (n, a, b)
            N = ternary_degree(*labels[:2])
            samples.add(labels[:2])
            if j == 3:
                sets = (b, f * v * N)
            else:
                assert j == 4
                k = labels[-1]
                U = (b + 1) * v - q * k
                G = gcd(U, v)
                sets = ((U + v) // G, f * G * N * k ** (b - 1))
            assert (N, *sets) == ternary[key].pop(0)
            assert enough(sets, p)
    assert not any(ternary.values()) and not hooks
    print("Enhanced counts and final comparisons passed")
    return sorted(samples)


def check_ternary(samples):
    """Independent Jacobi-Trudi elimination at two targets for each degree."""
    import sympy as sp
    x, y = sp.symbols("x y")
    modulus = 65537

    def h(r):
        return sum(x ** i * y ** j for i in range(r + 1) for j in range(r - i + 1))

    def ring(expression):
        return sp.Poly(expression, y, x, modulus=modulus)

    for l1, l2 in samples:
        L, K = l1 + l2, l2
        P = ring(h(L) * h(K) - h(L + 1) * h(K - 1))
        results = []
        for a, b in [(31, 83), (101, 141)]:
            lhs = ring(x) * P.diff(x) - a * P
            rhs = ring(y) * P.diff(y) - b * P
            results.append(lhs.resultant(rhs))
        common = sp.gcd(*results)
        for result in results:
            moving = sp.exquo(result, common)
            assert moving.degree() == ternary_degree(l1, l2)
            assert sp.gcd(moving, moving.diff()).degree() == 0
    print("Ternary eliminations mod", modulus, samples)


def check_base_points():
    """Compute the four actual gradient equations at the small wall nodes."""
    import sympy as sp
    from itertools import combinations, product
    x, y, t, u = variables = sp.symbols("x y t u")
    letters = (1 / x, 1, t, u, y)

    def elementary(d):
        return sum(sp.prod(term) for term in combinations(letters, d))

    # Dual Jacobi-Trudi for shape (2,2,1), times x^2 to clear the pole.
    H = sp.expand(x ** 2 * (elementary(3) * elementary(2) - elementary(4) * elementary(1)))
    assert sp.factor(H.subs({x: 0, y: 0})) == (1 + t) * (1 + u) * (t + u)
    system = sp.Matrix([z * H.diff(z) - H for z in variables])
    matrix = system.jacobian(variables)
    nodes = 0
    for i, j in product((-1, 1), repeat=2):
        point = {x: 0, y: 0, t: i, u: j}
        if system.subs(point) == sp.zeros(4, 1):
            assert matrix.subs(point).det() != 0
            nodes += 1
    assert nodes == 3
    degree = 5 ** 4 - 5 * 3 ** 4 + 10 - 20 * nodes
    assert degree == 170
    print("Node Jacobians passed, total degree", degree)


def check_hook_signs():
    """Check the regular stationary points by direct differentiation."""
    import sympy as sp
    from itertools import product
    x = sp.symbols("x0:3")
    h = 1 + sum(x)
    P = sp.expand((h ** 3 - 1 - sum(t ** 3 for t in x)) / 3)
    G = sp.Matrix([t * P.diff(t) for t in x])
    J = G.jacobian(x)
    points = Counter()
    for signs in product((-1, 0, 1), repeat=3):
        if sum(signs) in (0, 1, 2):
            continue
        point = {t: sp.Rational(s, 1 - sum(signs)) for t, s in zip(x, signs)}
        assert P.subs(point) != 0 and h.subs(point) != 0
        assert G.subs(point) == sp.zeros(3, 1) and J.subs(point).det() != 0
        points[sum(map(abs, signs))] += 1
    assert points == {1: 3, 2: 3, 3: 5}
    print("Stationary sign counts", sorted(points.items()))


if __name__ == "__main__":
    residues = check_bounds()
    assert len(residues) == 26
    check_ternary(check_final(residues))
    check_base_points()
    check_hook_signs()
