"""Independent F4 one-end checks. Run with sage -python -B.

Use modular upper bounds on the characteristic-zero edge tests,
Freudenthal multiplicities and a different set of primes for the two
proper faces. For the final test compute the whole F4 character too.
"""
from itertools import product
from functools import lru_cache
from sage.all import GF, QQ, PolynomialRing, vector, identity_matrix
from audit_wall_f4_middle import cartan, divisibility

# Work at a prime with all roots of unity through order 7.
p = 421
F = GF(p)
R = PolynomialRing(F, "x")
x = R.gen()
B = cartan.inverse()


def labels(short, q):
    return (0,) + q if short else q[::-1] + (0,)


def width(short, q):
    w = B * vector(labels(short, q))
    return (w[0], w[3])


@lru_cache(None)
def string(n):
    return R([1] * n)


@lru_cache(None)
def possible(t, N):
    # If the cyclotomic pole identity holds, evaluate at one primitive
    # residue. Solve the resulting linear condition on the height a.
    y = F.multiplicative_generator() ** ((p - 1) // t)
    assert y.multiplicative_order() == t
    L = 1 + y + y**2
    K = 1 + y**2 + y**4
    if N % 2 == 0 or y ** (2 * N) == 1:
        return lambda a: False
    ratio = (y ** (2 * N + 2) - 1) / (L * (y ** (2 * N) - 1))
    c = ratio - 2 * K / L**2 * ((N + 1) ** 2 - 3) / (N - 1)
    return lambda a: c * a == 2 * (N + 2)


def cap(short, u, v, w, target):
    N, n, M = u + 1, v + 1, w + 1
    i = int(u % 2 == 0) if short else 2 * int(u % 3 == 0)
    k = 2 * int(M % 2 == 0)
    j = 2 + 2 * int(n % 2 == 0)
    if not short:
        return i, j, k
    k += 4 * int(M % 3 == n % 3 == 0)
    j += 4 * int(n % 3 == 0)
    a, _, b, c = map(int, B * vector([0, u, v, w]))
    for t, h in [(4, 2), (5, 4), (6, 2), (7, 6)]:
        if n % t == 0 and M % t and possible(t, N)(a):
            j += 2 * h
    if not all(h > l for h, l in zip(width(short, (i, j + 6, k)), target)):
        return None
    D = lambda f: x * f.derivative()
    S, T, U = string(n), string(2), string(3)
    W = S * D(D(S)) - D(S) ** 2
    P = (D(S) - b * S) * T * U + S * (2 * a * D(U) * T + c * D(T) * U)
    # W/x is monic, so reducing at this prime cannot lose any
    # characteristic-zero common divisor with P.
    j += min(6, (W // x).gcd(P).degree())
    return i, j, k


def envelope(short):
    top = width(short, (2, 42 if short else 4, 6))
    axes = [width(short, tuple(int(i == j) for j in range(3))) for i in range(3)]

    # Iterate the integer points strictly below both width caps.
    def visit(v, remaining):
        if len(v) == 3:
            target = width(short, v)
            bound = cap(short, *v, target)
            if not bound:
                return
            cand = {
                labels(short, q)
                for q in product(*(range(k + 1) for k in bound))
                if all(h > l for h, l in zip(width(short, q), target))
            }
            if cand:
                yield labels(short, v), cand
            return
        step = axes[len(v)]
        for k in range(1, 1 + int(min((r - 1) // d for r, d in zip(remaining, step)))):
            yield from visit(
                v + (k,), tuple(r - k * d for r, d in zip(remaining, step))
            )

    yield from visit((), top)


def verify():
    leftover = {}
    for short in (False, True):
        cases = list(envelope(short))
        assert (len(cases), sum(len(c) for _, c in cases)) == (
            (24, 158) if short else (15, 55)
        )
        print(
            "Modular envelope",
            short,
            len(cases),
            sum(len(c) for _, c in cases),
            flush=True,
        )
        for lam, choices in cases:
            for p, c in [
                (211, [3, 16, 7]),
                (223, [1, 9, 17]),
                (227, [13, 17, 2]),
                (229, [11, 53, 25]),
                (233, [21, 15, 4]),
                (239, [4, 3, 9]),
            ]:
                for start in [1, 0]:
                    if not choices:
                        break
                    test = divisibility(lam, start, p, c)
                    choices = {q for q in choices if test(q)}
            if choices:
                leftover[lam] = choices
    print("After proper faces", leftover, flush=True)
    lam = (0, 1, 1, 1)
    candidates = {(0, 0, 3, 1), (0, 0, 3, 2)}
    assert leftover == {lam: candidates}
    for p, c in [(613, [17, 61, 4, 8]), (1021, [2, 3, 7, 13])]:
        # All squared omitted heights here are nonzero at these primes.
        assert all(0 < x < p for x in B * vector(lam))
        test = divisibility(lam, 0, p, c, full=True)
        assert not any(test(q) for q in candidates)
        print("Full Freudenthal at prime", p, "excludes both candidates", flush=True)


def symbolic():
    R = PolynomialRing(QQ, names=("n", "a", "c", "v"))
    n, a, c, v = R.gens()
    y = v + 1 / v
    x = (1 - n * v) / (v**2 - n * v)
    delta = (
        (n * v - 1) / (v + 1)
        - (4 * a + c + n - 1) / 2
        + 2 * a * (x + 2 * x**2) / (1 + x + x**2)
        + c * x / (1 + x)
    )
    cubic = (
        (n + 1) / (y + 2)
        - 4 * a * (y - 2 * n) / (y * y - 3 * n * y + 3 * n * n - 1)
        - c / (y - 2 * n)
    )
    assert 2 * v * delta == (v**2 - 1) * cubic
    # Symbolically check the retained-dominant representatives through
    # the first two relevant opposite costs, in both orientations.
    I = identity_matrix(4)
    S = [I - cartan.column(i).column() * I.row(i).row() for i in range(4)]
    for short in [False, True]:
        P = 1 if short else 2
        missing = 0 if short else 3
        X = I[:, :]
        for j in range(4):
            X[j, missing] = 1 if j == missing else 2
        todo = [X]
        sign = {tuple(X.list()): 1}
        low = {P: [], 3 - P: []}
        while todo:
            Y = todo.pop()
            sg = sign[tuple(Y.list())]
            for reflection in S:
                Z = reflection * Y
                key = tuple(Z.list())
                if key in sign:
                    assert sign[key] == -sg
                else:
                    sign[key] = -sg
                    todo.append(Z)
            for i in low:
                if any(Y[j, missing] <= 0 for j in range(4) if j != i):
                    continue
                assert all(Y[j, k] >= 0 for j in range(4) if j != i for k in range(4))
                deficit = B.row(i) * (X - Y)
                if Y != X:
                    assert deficit[i] >= 1 and min(deficit) >= 0
                if deficit[missing] <= 3:
                    low[i].append((tuple(Y.list()), sg))
        assert len(sign) == 1152
        for i in low:
            expected = {(tuple(X.list()), 1), (tuple((S[i] * X).list()), -1)}
            if i == P:
                expected.add((tuple((S[P] * S[missing] * X).list()), 1))
            assert set(low[i]) == expected
    print("Cubic and all shifted truncations passed")


if __name__ == "__main__":
    symbolic()
    verify()
