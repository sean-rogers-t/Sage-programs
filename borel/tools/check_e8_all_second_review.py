"""Independent verification of the E8 second degree. Run in SageMath."""
from sage.all import QQ, GF, CartanMatrix, PolynomialRing, matrix
from functools import lru_cache
from itertools import combinations
from math import comb, prod
import check_e78_full_volume as prior


# Reconstruct the cleared Gram ideal using Freudenthal and weight convolution.
def direct():
    save = prior.quotient_cases

    def zero(n, test):
        assert n == 7
        test((1, 0, 0, 0, 0, 0, 0))

    try:
        prior.quotient_cases = zero
        prior.root_audit(7)
    finally:
        prior.quotient_cases = save


# Direct Jacobi-Trudi. Use a prime where the stationarity tests below pass.
P = PolynomialRing(GF(65537), "x")
x = P.gen()


@lru_cache(None)
def row(n, r, m):
    if m < 0:
        return (P.zero(),) * 3

    def total(d, r, s):
        return sum(
            (
                x**i * (comb(r + i - 1, i) * comb(s + d - i - 1, d - i))
                for i in range(d + 1)
            ),
            P.zero(),
        )

    s = n - r
    return (total(m, r, s), 2 * x * total(m - 1, r + 2, s), 2 * total(m - 1, r, s + 2))


def lifts(u, r):
    n = len(u) + 1
    k = max(i + 1 for i, v in enumerate(u) if v)
    l = [sum(u[i:]) for i in range(k)]
    blocks = [[row(n, r, l[i] - i + j) for j in range(k)] for i in range(k)]
    A = matrix(P, [[a for a, b, c in L] for L in blocks])
    f = A.det()
    assert f
    R = n * x * f.derivative() - sum(l) * r * f
    assert R and R(1) == 0
    bad = x * (x - 1) * f * R.derivative()
    for v, b in enumerate((r, n - r), 1):
        if b <= 1:
            continue
        h = 0
        for i in range(k):
            M = A.__copy__()
            M[i] = [w[v] for w in blocks[i]]
            h += M.det()
        bad *= h
    # Every root outside this gcd has R' nonzero. Remove the bad set with multiplicity.
    deg = R.degree()
    test = R // R.gcd(pow(bad, deg, R))
    return test.degree() * comb(n, r) // (1 + (2 * r == n))


@lru_cache(None)
def angular(u):
    if not any(u):
        return 1
    # Start at the two ends independently. Only use an A1 degree for a sole letter.
    if len(u) == 1:
        return u[0]
    if u > u[::-1]:
        return angular(u[::-1])
    q = max(angular(u[1:]), angular(u[:-1]))
    if q >= 180:
        return q
    # An end string has polar degree m^k by projective basepoint freeness.
    if not any(u[:-1]):
        return u[-1] ** len(u)
    if not any(u[1:]):
        return u[0] ** len(u)
    c = 1
    for r in range((len(u) + 1) // 2, 0, -1):
        c += lifts(u, r)
        if c >= 180:
            break
    return max(c, q)


def collect(v=(), H=0):
    if len(v) == 7:
        if H:
            yield v
        return
    costs = (3, 6, 9, 12, 15, 10, 5)
    for p in range(16):
        h = H + costs[len(v)] * p
        if h * p >= 720:
            break
        q = v + (p,)
        if h * angular(q) < 720:
            yield from collect(q, h)


def chains():
    out = list(collect())
    assert set(out) == {(1,) * 7, (0,) * 6 + (1,), (1,) + (0,) * 6}
    print("Independent Jacobi-Trudi lower bounds", sorted(out))


# Independent check of transverse derivatives by partial Weyl alternants.
def reps():
    A = tuple(tuple(int(v) for v in row) for row in CartanMatrix("E7"))
    I = tuple(tuple(int(i == j) for i in range(7)) for j in range(7))
    t = (4, 6, 8, 12, 9, 6, 3)
    assert CartanMatrix("E7").inverse().row(3).list() == list(t)

    def reflect(b, j):
        u = list(b)
        u[j] -= sum(v * w for v, w in zip(b, A[j]))
        return tuple(u)

    seen = {t}
    items = [(1, t, I)]
    for sign, b, w in items:
        yield sign, b, w
        for j in range(7):
            y = reflect(b, j)
            if y not in seen:
                seen.add(y)
                items.append((-sign, y, tuple(reflect(row, j) for row in w)))
    assert len(items) == 10080


@lru_cache(None)
def factors(u):
    # The A Levi denominator has already been divided out.
    z = [sum(u[i:]) for i in range(len(u) + 1)]
    n = len(z)
    dim = prod(a - b for a, b in combinations(z, 2)) // prod(
        a - b for a, b in combinations(range(n, 0, -1), 2)
    )
    assert dim
    return dim, 2 * (n * sum(a * a for a in z) - sum(z) ** 2) - n * n * (n * n - 1) // 6


def levi():
    R = PolynomialRing(QQ, "s")
    s = R.gen()
    Q = PolynomialRing(QQ, "z")
    z = Q.gen()
    reps0 = list(reps())
    qs = [
        z**3 + 4 * z**2 + 4 * z - 2,
        5 * z**6 + 26 * z**5 + 39 * z**4 + z**3 - 29 * z**2 - 3 * z + 3,
        3 * z**8
        + 16 * z**7
        + 45 * z**6
        + 38 * z**5
        - 41 * z**4
        - 54 * z**3
        + 20 * z**2
        + 24 * z
        - 12,
    ]
    for a, b in [(0, 0), (0, 1), (1, 1), (0, 2)]:
        E = [{} for _ in range(4)]
        for sign, mu, w in reps0:
            ex = sum(mu) + a * mu[0] + b * mu[1] + 70
            assert ex >= 0
            u = [sum(row) + a * row[0] + b * row[1] for row in w]
            data = [factors((u[0], u[2])), factors((u[1],)), factors(tuple(u[4:]))]
            mass = sign * prod(c for c, d in data)
            for h, I in zip([1] + [d for c, d in data], E):
                I[ex] = I.get(ex, 0) + h * mass
        t, *B = [R(e) for e in E]
        if (a, b) == (0, 0):
            r, C = t, B
            continue
        q = qs.pop(0)
        assert q.is_irreducible() and q.number_of_real_roots() < q.degree()
        H = sum(
            q[i] * (s * s + 1) ** i * s ** (q.degree() - i)
            for i in range(q.degree() + 1)
        )
        p = t.derivative() * r - r.derivative() * t
        assert p % H == 0 and H.gcd(p.derivative() * t * r) == 1
        for c, d in zip(B, C):
            assert H.gcd(c * r - d * t) == 1
        print("E7 retained Weyl sums", a, b, "lower", len(reps0) * q.degree())


# Further verification of the E7 face at a singular zero of its character.
def fano():
    R = PolynomialRing(QQ, 5, "a")
    lines = ["1234", "1256", "3456", "1357", "2457", "2367", "1467"]
    for a in (2, -2):
        for b in (2, -2):
            g = [a, b] + list(R.gens())
            f = sum(x * x - 1 for x in g) + sum(
                prod(g[int(j) - 1] for j in z) for z in lines
            )
            I = R.ideal([f] + [(x * x - 4) * f.derivative(x) for x in R.gens()])
            assert list(I.groebner_basis()) == [1]
    print("E7 via the seven A1 factors passed.")


if __name__ == "__main__":
    direct()
    fano()
    chains()
    levi()
