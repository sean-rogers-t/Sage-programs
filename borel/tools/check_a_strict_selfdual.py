"""Exact independent second-derivative checks for A_STRICT_SELFDUAL.md.

Compare derivatives of Jacobi-Trudi to the two pinned row spaces.
Use Python 3.10+ and SymPy.
"""
from sympy import Matrix, Rational as Q
from itertools import combinations_with_replacement
from math import prod


def trace(mat):
    return sum(mat[i, i] for i in range(mat.rows))


def schur_hessian(weights, letters, vectors):
    """Second derivatives of log normalized Schur via H(t) and Jacobi-Trudi."""
    n = len(weights)
    part = [int(w - weights[-1]) for w in weights]
    bound = part[0] + n
    h = [1] + [0] * bound
    for x in letters:
        for i in range(1, bound + 1):
            h[i] += x * h[i - 1]

    def mat(h):
        return Matrix(
            n, n, lambda i, j: h[part[i] - i + j] if part[i] - i + j >= 0 else 0
        )

    H = mat(h)
    value = H.det() * prod(letters) ** weights[-1]
    if not value:
        return value, None
    R = H.inv()

    def convolve(a, b):
        return [sum(b[j] * a[i - j] for j in range(i + 1)) for i in range(bound + 1)]

    def sums(v):
        return [0] + [
            sum(t * x**d for x, t in zip(letters, v)) for d in range(1, bound + 1)
        ]

    first = [sums(v) for v in vectors]
    hm = [convolve(h, g) for g in first]
    jac = [R * mat(a) for a in hm]
    out = {}
    for i, j in combinations_with_replacement(range(len(vectors)), 2):
        mixed = sums([a * b for a, b in zip(vectors[i], vectors[j])])
        sec = [
            x + y
            for x, y in zip(
                convolve(h, [k * z for k, z in enumerate(mixed)]),
                convolve(hm[i], first[j]),
            )
        ]
        out[i, j] = trace(R * mat(sec) - jac[i] * jac[j])
    return value, out


def separated(weights, x, y, pins):
    n = len(weights)
    e = [w + Q(n - 1, 2) - i for i, w in enumerate(weights) if 2 * i <= n - 1]
    half = not e[0].is_integer

    def row(z, space, d):
        # At a negative argument remove a common phase i from half powers.
        def power(j):
            return abs(z) ** j * (
                Q(-1) ** int(j - Q(1, 2))
                if z < 0 and half
                else Q(-1) ** int(j)
                if z < 0
                else 1
            )

        return Matrix(
            [
                [
                    power(j) * j**d + space * power(-j) * (-j) ** d
                    if j
                    else int(d == 0)
                    for j in e
                    if j or space == 1
                ]
            ]
        )

    matrices = {}
    shifts = []
    for space in [1, -1]:
        seq = [row(x, space, 0), row(y, space, 0)]
        for z, m in pins:
            for d in range(m):
                v = row(z, space, d)
                if any(v):
                    assert not any(row(z, -space, d))
                    if d + 1 == m:
                        shifts.append((z, m, space, len(seq)))
                    seq.append(v)
        matrices[space] = Matrix.vstack(*seq)
    value = prod(M.det() for M in matrices.values())
    if not value:
        return value, None
    inv = {s: m.inv() for s, m in matrices.items()}
    di = {s: Matrix.vstack(row(x, s, 1), row(y, s, 1)) * inv[s] for s in [1, -1]}
    out = dict()
    for i, z in enumerate([x, y]):
        core = sum((row(z, s, 2) * inv[s])[0, i] for s in [1, -1])
        out[i, i] = core - sum(di[s][i, i] ** 2 for s in [1, -1])
        out[i + 2, i + 2] = core - 2 * di[1][i, i] * di[-1][i, i]
        for zpin, m, s, index in shifts:
            out[i + 2, 4 + [a for a, b in pins].index(zpin)] = (
                -(row(zpin, -s, m) * inv[-s])[0, i] * di[s][i, index]
            )
    out[0, 1] = -sum(di[s][0, 1] * di[s][1, 0] for s in [1, -1])
    out[2, 3] = -sum(di[s][0, 1] * di[-s][1, 0] for s in [1, -1])
    return value, out


def check(weights, pins):
    n = len(weights)
    tail = [z for z, m in pins for _ in range(m)]
    assert len(tail) == n - 4
    V = [
        list(t) + [0] * len(tail)
        for t in [(1, -1, 0, 0), (0, 0, 1, -1), (1, 1, 0, 0), (0, 0, 1, 1)]
    ]
    V += [[0] * 4 + [int(z == p) for z in tail] for p, m in pins]
    ratios = set()
    count = 0
    for x, y in [(Q(4), Q(9)), (Q(-9), Q(4)), (Q(1, 4), Q(-9))]:
        schur, table = schur_hessian(weights, [x, 1 / x, y, 1 / y] + tail, V)
        top, raw = separated(weights, x, y, pins)
        den, low = separated([0] * n, x, y, pins)
        assert den and bool(schur) == bool(top)
        if schur:
            # Removing i from each half-integral free row contributes
            # -1 per negative reciprocal pair in that alternant.
            phase = Q(-1) ** (int(bool(x < 0)) + int(bool(y < 0))) if Q(weights[0]).q == 2 else 1
            ratios.add(phase * schur * den / top)
            for k in raw:
                assert raw[k] - low[k] == table[k], (
                    weights,
                    pins,
                    k,
                    table[k],
                    raw[k] - low[k],
                )
                count += 1
            for a in range(2):
                for b in range(2, len(V)):
                    assert table[a, b] == 0
    assert len(ratios) <= 1
    return count


if __name__ == "__main__":
    tests = zeros = total = 0
    for n in range(5, 12):
        N = n // 2
        for case in range(3):
            positive = [
                [N - j for j in range(N)],
                [2 * (N - j) for j in range(N)],
                [(N - j) + (N - j) // 2 for j in range(N)],
            ][case]
            weights = (
                positive + ([0] if n % 2 else []) + [-x for x in reversed(positive)]
            )
            for neg in range(0, n - 4, 2):
                pins = [(Q(1), n - 4 - neg)]
                if neg:
                    pins.append((Q(-1), neg))
                count = check(weights, pins)
                zeros += int(count == 0)
                tests += 1
                total += count
    assert total >= 600 and zeros > 0
    print(
        f"self-dual planes: {tests} weights/pins, {zeros} vanishing, {total} log Hessian comparisons"
    )

    assert (tests, zeros, total) == (48, 6, 1134)
    tests = zeros = total = 0
    for n in (6, 8, 10):
        N = n // 2
        for offset in (0, 1, 2):
            positive = [
                Q(1, 2) + offset + (N - 1 - j) + ((N - 1 - j) // 2 if offset else 0)
                for j in range(N)
            ]
            weights = positive + [-p for p in reversed(positive)]
            for neg in range(0, n - 4, 2):
                pins = [(Q(1), n - 4 - neg)]
                if neg:
                    pins.append((Q(-1), neg))
                count = check(weights, pins)
                zeros += int(count == 0)
                tests += 1
                total += count
    print(
        f"paired planes: {tests} weights/pins, {zeros} vanishing, {total} log Hessian comparisons"
    )
    assert total > 200 and zeros > 0
