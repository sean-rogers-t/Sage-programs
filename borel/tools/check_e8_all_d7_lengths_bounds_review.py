"""Second arithmetic check for E8 D7 pin obstructions.
Evaluate at integer exponents, interpolate the entire obstruction,
then take a norm over a quadratic/cubic extension of QQ(Y).
Run via sage -python.
"""
from math import comb, factorial
from sage.all import QQ, GF, PolynomialRing, matrix, prod, Partitions
from itertools import combinations_with_replacement

A = PolynomialRing(QQ, "n")
n = A.gen()
R = PolynomialRing(QQ, "x")
x = R.gen()
T = [R(2), x]
for j in range(2, 250):
    T.append(x * T[-1] - T[-2])


def cs(P, i):
    # Laurent coefficients after substitution X=t+t^-1.
    return sum(P[j] * comb(j, (j - i) // 2) for j in range(i, 6, 2))


def jets(P, m):
    y, z, v, w, h = [cs(P, j) for j in range(1, 6)]
    a = (m + 1) * y - 3 * (m - 3) * v - (m * m - 25) * h
    b = (
        (m + 1) * (4 * m + 17) * y
        - 27 * (m - 3) * v
        - (m - 5) * (23 * m - 35) * h
        + 8 * (m + 1) * (m + 2) * z
        - 16 * (m * m - 16) * w
    )
    return a, b


def sample(m, p, q, test, low=False):
    D = (x - 2) ** p * (x + 2) ** q
    Q, P = T[m].quo_rem(D)
    b = QQ(1)
    if test == "jet2":
        a = jets(P, m)[0]
        b = jets(D, m)[0]
        P = b * P - a * D
    if test == "jet3":
        M = matrix(QQ, [jets(D, m), jets(D * x, m)])
        b = M.det()
        c, d = (matrix(QQ, [jets(P, m)]) * M.adjugate())[0]
        P = b * P - (c + d * x) * D
    if low:
        if not b:
            assert test == "jet2" and a
            return
        W = (b * T[m] - P) // D
        if test == "repeat":
            W = W.derivative()
        for prime in (65537, 104729, 524287):
            F = W.change_ring(GF(prime))
            if F.degree() == W.degree() and F.gcd(F.derivative()) == 1:
                break
        else:
            raise AssertionError((m, p, q, test))
        if test == "endpoint":
            assert W(2) * W(-2)
        return
    if test == "repeat":

        def op(V):
            return V.derivative(2) * (x * x - 4) + x * V.derivative() - m * m * V

        u, v = op(P), op(D)
        A = P * v - u * D
        B = P.derivative() * v - u * D.derivative()
        C = v
        E = (x * x - 4) * B * B - m * m * (A * A - 4 * C * C)
        inactive = (x - 2) ** (p + 1)
        if q:
            inactive *= (x + 2) ** (q + 1)
    else:
        E = (x * x - 4) * P.derivative() ** 2 - m * m * (P**2 - 4 * b * b)
        inactive = D
    assert E % inactive == 0
    return E // inactive, b, P


def interpolate(vals):
    # m=m0+2j, Newton interpolation with forward differences.
    M, Y = zip(*vals)
    V = list(Y)
    h = A(1)
    f = A(0)
    for i, m in enumerate(M):
        f += h * V[0]
        h *= (n - m) / (2 * (i + 1))
        V = [v - u for u, v in zip(V, V[1:])]
    return f


def norm_coeffs(P, test):
    R = PolynomialRing(A, "Y")
    Y = R.gen()
    Z = PolynomialRing(R, "X")
    X = Z.gen()
    C = X * X - 4
    if test == "endpoint":
        C *= X
    if test == "jet3":
        C = (X - 2) * (X - QQ(2) / 3)
    mod = C - (Y / 3 if test == "jet3" else Y)
    d = mod.degree()
    V = Z([R(v) for v in P])
    rows = []
    for j in range(d):
        W = (V * X**j) % mod
        rows.append([W[i] for i in range(d)])
    return matrix(R, rows).det()


def verify(test, p, q, e):
    samples = list(range(10 + (e == -1), 60 + (e == -1), 2))
    ys = [sample(m, p, q, test) for m in samples]
    deg = max(t.degree() for t, b, r in ys)
    G = [
        interpolate([(m, v[0][j]) for m, v in zip(samples, ys)]) for j in range(deg + 1)
    ]
    assert all(f.degree() <= 22 for f in G)
    H = norm_coeffs(G, test)
    h = interpolate([(m, v[1]) for m, v in zip(samples, ys)])
    assert h.degree() <= 4
    a, b = 1, 1
    idx = H.degree()
    if test == "repeat":
        a = (2 * (p - q)) ** 2
    if test == "jet2":
        idx, b = 3, 13
    if test == "jet3":
        idx, b = 4, 55
    d = max(v.degree() for v in H.list())
    lead = abs(H[idx][d]) * 250**d
    upper = sum(
        abs(c) * 250**k * a ** max(0, idx - j) * b ** max(0, j - idx)
        for j, v in enumerate(H.list())
        for k, c in enumerate(v.list())
    )

    assert upper * 10 < 19 * lead

    def high(v):
        return sum(abs(c) * 250**i for i, c in enumerate(v.list()))

    def dominates(v):
        return 2 * abs(v.leading_coefficient()) * 250 ** v.degree() > high(v)

    assert dominates(h)
    if test == "endpoint":
        for root in (0, 2, -2):
            assert dominates(sum(w * root**j for j, w in enumerate(G)))
    if test in ("jet2", "jet3"):
        V = [interpolate([(m, v[2][j]) for m, v in zip(samples, ys)]) for j in range(6)]
        assert all(f.degree() <= 10 for f in V)
        assert high(h) < 250**5 and sum(high(f) for f in V) < 250**16
    print(test, p, q, e, "norm degree", d, "bound", float(upper / lead - 1), flush=True)


def main():
    for t, k in (("endpoint", 6), ("repeat", 5), ("jet2", 5), ("jet3", 4)):
        for q in range(k // 2 + 1 if k > 4 else 1):
            p = k - q
            for e in [1, -1] if q else [1]:
                verify(t, p, q, e)
            for m in range(8, 250):
                sample(m, p, q, t, low=True)


def disk():
    # n below is a formal real parameter 169/N^2 in [0,1].
    B = PolynomialRing(A, "Z")
    Z = B.gen()
    d = lambda j: QQ((j + 1) * 150**j * factorial(12)) / factorial(2 * j + 12)
    v = [d(j) * prod(1 - n * i * i / 169 for i in range(6, j + 6)) for j in range(12)]
    H = B(v)
    M = B(1)
    for j in range(1, 4):
        M -= (M * H)[j] * Z**j

    def bern(f):
        l = f.degree()
        if not f:
            return QQ(0)
        return max(
            abs(sum(f[j] * QQ(comb(i, j)) / comb(l, j) for j in range(i + 1)))
            for i in range(l + 1)
        )

    est = (
        sum(bern(t) for t in (M * H - 1).list())
        + sum(bern(t) for t in M.list()) * 8 * d(12) / 7
    )
    print("Bernstein estimate", float(est))
    assert est < QQ(1) / 3


def ranks():
    ranks = [0, 0]
    n = 0
    for a in range(8):
        for b in range(a + 1):
            if a + b > 7:
                continue
            for free in Partitions(7 - a - b):
                slots = [u for u in [a, b] if u] + list(free)
                p = len(slots) - len(free)
                for d in range(min(len(slots) - 2, 3) + 1):
                    for bag in combinations_with_replacement(range(len(slots)), d):
                        e = [bag.count(i) for i in range(len(slots))]
                        h = a + b + sum(e[:p])
                        if h > 5:
                            continue
                        if h == 5 and (
                            sum(e[p:])
                            or sum(free) > len(free)
                            or (p == 1 and len(free) > 3)
                        ):
                            continue
                        mult = prod(
                            (1 + e[j] * (1 + (j < p))) ** slots[j]
                            for j in range(len(slots))
                        )
                        ranks[0] = max(ranks[0], mult)
                        if h < 5 and (p != 1 or h < 4):
                            ranks[1] = max(ranks[1], mult)
                        n += 1
    assert ranks == [108, 81]
    print(n, "candidate patterns", ranks)


if __name__ == "__main__":
    main()
    disk()
    ranks()
