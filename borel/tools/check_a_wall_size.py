"""Exact checks for A_WALL_SIZE.md. Run with ordinary Python 3.9 or later."""
from collections import Counter
from itertools import permutations
from math import factorial, gcd


def parameters(n, a, b, labels):
    """Return the two configurations (size, count), a volume bound and q,v,U."""
    r, j, s, k = n - 1, n - b, len(labels), labels[-1]
    assert 1 <= a <= b and b >= 2 and s >= 2 and a + s - 1 == j
    assert all(x > 0 and x % 2 == 0 for x in labels)
    degree = sum(i * x for i, x in enumerate(labels, a))
    width = sum(labels)
    q = n // gcd(n, degree)
    v = degree * q // n
    u = q * width - v
    g = gcd(u, v, *(x * q for x in labels))
    f = 2 if a == b and labels == labels[::-1] else 1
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
    return vertex, block, p, (q, v, U)


def enough(configuration, p):
    """Use only the general tests, reserving both exceptional bounds."""
    d, m = configuration
    if d >= 13 or d >= 8 and m >= 2:
        exponent = m * (d - 1)
    elif d >= 3 and m >= 8:
        exponent = m * (d - 1) // 2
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
        x = 2
        while not prune(A):
            yield from scan(labels + (x,), A)
            A += 2 * costs[len(labels)]
            x += 2

    yield from scan((), 2 * sum(costs))


def check_bounds():
    counts, residual = Counter(), []
    for n in range(5, 24):
        for a in range(1, n):
            for b in range(max(2, a), n - a):
                for labels in enumerate_labels(n, a, b):
                    counts[n] += 1
                    vertex, block, p, _ = parameters(n, a, b, labels)
                    if not enough(vertex, p) and not enough(block, p):
                        residual.append((n, a, b, labels, block, p))

    assert sum(counts.values()) == 68882
    assert residual == [
        (5, 1, 3, (6, 2), (4, 8), 10000),
        (5, 2, 2, (2, 2), (3, 8), 6144),
        (6, 1, 3, (2, 2, 2), (4, 8), 248832),
        (6, 1, 4, (2, 2), (4, 8), 7776),
    ]
    for _, _, _, _, block, p in residual:
        assert p <= {(3, 8): 6144, (4, 8): 248832}[block]
    print("Labels by n", sorted(counts.items()))
    print("Total", sum(counts.values()))
    print("Additional tests", residual)


# Two independent algebra checks follow. They use only integer arithmetic.
def mul(x, y, F):
    """Products of ascending coefficient lists modulo a monic F."""
    m = len(F) - 1
    assert F[-1] == 1
    values = [0] * max(m, len(x) + len(y) - 1)
    for i, xi in enumerate(x):
        for j, yj in enumerate(y):
            values[i + j] += xi * yj
    for i in range(len(values) - 1, m - 1, -1):
        c = values[i]
        if c:
            for j in range(m):
                values[i - m + j] -= c * F[j]
    return values[:m]


def determinant(rows, F):
    m, n = len(F) - 1, len(rows)
    total = [0] * m
    for perm in permutations(range(n)):
        parity = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        term = [(-1) ** parity]
        for i, col in enumerate(perm):
            term = mul(term, rows[i][col], F)
        for i, value in enumerate(term):
            total[i] += value
    return total


def schur(partition, variables, F):
    """Jacobi-Trudi in the ring Z[t]/F."""
    m, rows = len(F) - 1, len(partition)
    zero = [0] * m
    h = [[1] + [0] * (m - 1)] + [zero] * (partition[0] + rows - 1)
    for x in variables:
        for i in range(1, len(h)):
            h[i] = [u + v for u, v in zip(h[i], mul(x, h[i - 1], F))]
    return determinant([[h[p - i + j] if p - i + j >= 0 else zero for j in range(rows)]
                        for i, p in enumerate(partition)], F)


def check_schur(n, a, b, labels, cancellation=False):
    # Two specializations z=0,t distinguish the two first corrections.
    j, k = n - b, labels[-1]
    part = [sum(labels[max(i - a, 0):]) for i in range(1, j + 1)]
    x = list(range(1, j))
    if cancellation:
        assert x == [1, 2] and len(labels) == 2
        x = [1, -1]
    y = list(range(1, b + 1))
    F = [0] * (k + 2) + [1]
    variables = [[xi] for xi in x] + [[0, yi] for yi in y]
    direct = schur(part, variables + [[0]], F)
    varied = schur(part, variables + [[0, 0, 1]], F)
    psi = schur(part[:-1], [[xi] for xi in x], [0, 1])[0]
    h = [schur([d], [[yi] for yi in y], [0, 1])[0] for d in [k - 1, k]]
    expected = psi * h[1]
    assert direct[:k + 1] == varied[:k + 1] == [0] * k + [expected]
    assert all(expected % xi == 0 for xi in x)
    assert direct[k + 1] == sum(expected // xi for xi in x) * sum(y)
    assert varied[k + 1] - direct[k + 1] == psi * h[0]


def check_separation(n, a, labels):
    """At Y_1=(k+1)/k certify that L_B^2 separates all binary inverses."""
    _, _, _, (q, v, U) = parameters(n, a, 2, labels)
    k = labels[-1]
    # F=(k+1) h_k(t,1) - t h'_k(t,1).
    F = list(range(k + 1, 0, -1))

    def power(base, exponent):
        result = [1] + [0] * (k - 1)
        for _ in range(exponent):
            result = mul(result, base, F)
        return result

    def independent(rows):
        return determinant([[[x] for x in row] for row in rows], [0, 1])[0] != 0

    def unit(element):
        return independent([mul(element, [0] * i + [1], F) for i in range(k)])

    N = mul(power([0, 1], 2 * v), power([1] * (k + 1), 2 * max(v - q, 0)), F)
    D = mul(power([1] * k, 2 * v), power([1, 1], 2 * U), F)
    D = mul(D, power([1] * (k + 1), 2 * max(q - v, 0)), F)
    assert unit([(i + 1) * c for i, c in enumerate(F[1:])])
    assert unit(N) and unit(D) and unit([1] * (k + 1))
    assert independent([mul(power(N, i), power(D, k - 1 - i), F) for i in range(k)])


if __name__ == "__main__":
    check_bounds()
    for case in [(5, 1, 3, (6, 2)), (5, 2, 2, (2, 2)), (5, 2, 2, (2, 4), True),
                 (6, 1, 3, (2, 2, 2)), (6, 1, 4, (2, 2)), (7, 2, 3, (4, 2, 4)),
                 (7, 2, 2, (2, 4, 6, 2)), (9, 3, 3, (4, 2, 4, 6))]:
        check_schur(*case)
    for case in [(5, 2, (2, 2)), (5, 2, (2, 4)), (6, 1, (2, 2, 4, 6))]:
        check_separation(*case)
    print("Schur and angular checks passed")
