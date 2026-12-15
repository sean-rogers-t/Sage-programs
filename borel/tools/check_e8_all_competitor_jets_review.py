"""Independent homogeneous exclusion for E8 restricted jets.

Run sage -python. Use alternating divided powers and D6 multiplication
by elementary symmetric functions. All matrices are over a second prime.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod
from sage.all import GF, matrix, Partitions, PolynomialRing

prime = 1009
K = GF(prime)
deg = (2, 4, 6, 6, 8, 10)
powers = (2, 8, 12, 14, 18, 20, 24, 30)
ambient = PolynomialRing(K, "a,b,c,h,d,e")
a, b, c, h, d, e = ambient.gens()
elem = [ambient(1), a, b, c, d, e, h**2] + [ambient(0)] * 10


def vectors(weight, weights=deg):
    if not weights:
        if not weight:
            yield ()
        return
    for k in range(weight // weights[0] + 1):
        for tail in vectors(weight - k * weights[0], weights[1:]):
            yield (k,) + tail


def basis(n, eps):
    """Alternants on decreasing exponents. Store (exponent-eps)/2."""
    if n < 6 * eps:
        return []
    return [
        tuple((p[i] if i < len(p) else 0) + 5 - i for i in range(6))
        for p in Partitions((n - 6 * eps) // 2, max_length=6)
    ]


@lru_cache(None)
def coeff(c):
    """Powers of Euclidean E8 root forms on the first six variables."""
    order = 2 * sum(c)
    size = sum(x > 0 for x in c)
    part = 28 if size == 1 else 4 if size == 2 else 0
    num = factorial(order) // prod(factorial(2 * x) for x in c)
    return num * (part + pow(2, 7 - order, prime)) % prime


def row(L, m):
    """Apply invariant of degree 2m to one alternating divided power."""
    out = defaultdict(int)

    def reduce(i, left, ordered, sign, chosen):
        if i == 6:
            if not left:
                out[ordered] += sign * coeff(chosen)
            return
        for k in range(max(0, left - sum(L[i + 1 :])), min(left, L[i]) + 1):
            v = L[i] - k
            if v in ordered:
                continue
            j = next((j for j, u in enumerate(ordered) if u < v), i)
            reduce(
                i + 1,
                left - k,
                ordered[:j] + (v,) + ordered[j:],
                sign * (-1) ** (i - j),
                chosen + (k,),
            )

    reduce(0, m, (), 1, ())
    return out


@lru_cache(None)
def lift(m):
    """Expand pi times an invariant monomial into ordinary alternants."""
    if not any(m):
        return {(5, 4, 3, 2, 1, 0): 1}
    i = next(j for j, x in enumerate(m) if x)
    v = m[:i] + (m[i] - 1,) + m[i + 1 :]
    if i == 3:
        delta = (0,) * 6 if m[i] % 2 else (1,) * 6
        return {tuple(a + b for a, b in zip(z, delta)): k for z, k in lift(v).items()}
    rank = (1, 2, 3, None, 4, 5)[i]
    out = Counter()
    for L, x in lift(v).items():
        for sub in combinations(range(6), rank):
            y = tuple(q + int(j in sub) for j, q in enumerate(L))
            if len(set(y)) == 6:
                out[y] += x
    return out


@lru_cache(None)
def harmonic(n):
    ans = []
    for eps in (0, 1):
        vals = basis(n, eps)
        if not vals:
            continue
        sizes = [t for t in powers if t <= n - 6 * eps]
        target = {
            (t, r): i
            for i, (t, r) in enumerate((t, r) for t in sizes for r in basis(n - t, eps))
        }
        M = matrix(K, len(target), len(vals))
        for j, z in enumerate(vals):
            for t in sizes:
                for b, q in row(z, t // 2).items():
                    M[target[t, b], j] = q
        H = M.right_kernel().basis_matrix()
        if not H.nrows():
            continue
        mon = [m for m in vectors(n) if m[3] % 2 == eps]
        assert len(mon) == len(vals)
        # Coefficients in alternating divided powers.
        T = matrix(K, len(vals), len(mon))
        index = {v: j for j, v in enumerate(vals)}
        for t, m in enumerate(mon):
            for v, q in lift(m).items():
                i = index[v]
                scale = prod(factorial(2 * x + eps) for x in v)
                T[i, t] = q * scale
        assert T.is_invertible()
        for sol in T.solve_right(H.transpose()).columns():
            ans.append(ambient(dict(zip(mon, sol))))
    return ans


def metric(i, j):
    # Generating function (uE'(u)E(v)-vE'(v)E(u))/(u-v).
    if i == j == 3:
        return e
    if j == 3:
        return metric(j, i)
    if i == 3:
        t = (1, 2, 3, None, 4, 5)[j]
        return 2 * (7 - t) * h * elem[t - 1]
    r, s = sorted((1, 2, 3, None, 4, 5)[k] for k in (i, j))
    return 4 * sum(
        (r + s - 1 - 2 * j) * elem[j] * elem[r + s - 1 - j] for j in range(r)
    )


C = matrix(ambient, 6, 6, metric)


def gradient_products(n):
    H = harmonic(n)
    D = matrix(ambient, [list(f.gradient()) for f in H])
    return D * C * D.transpose()


def family(n):
    G = gradient_products(n)
    out = (harmonic(2 * n - 2) if n <= 20 else []) + [
        G[i, j] * (1 if i == j else 2)
        for i, j in combinations_with_replacement(range(G.nrows()), 2)
    ]
    assert all(
        sum(d * j for d, j in zip(deg, ex)) == 2 * n - 2
        for f in out
        for ex in f.exponents()
    )
    return out


def system(n):
    """Weighted coefficients q_i and h_j of the full homogeneous family."""
    H, Q = harmonic(n), harmonic(2 * n - 2) if n <= 20 else []
    F = family(n)
    terms = sorted({tuple(map(int, m)) for f in F for m in f.exponents()})
    T = matrix(K, [[f[m] for f in F] for m in terms])
    assert T.rank() == len(F)
    q, h = len(Q), len(H)
    w = (2,) * q + (1,) * h
    A = PolynomialRing(K, len(w), "u", order="degrevlex")
    x = A.gens()
    y = list(x[:q]) + [a * b for a, b in combinations_with_replacement(x[q:], 2)]
    return A, w, terms, T, y


def linear(terms, T, v, cap=100):
    """Eliminate incompatible lower weights in each coefficient."""
    kill = [
        i
        for i, m in enumerate(terms)
        if m[v] > cap or sum(deg[j] * m[j] for j in range(v + 1)) < 2 * deg[v]
    ]
    E = T.matrix_from_rows(kill).row_space().basis_matrix()
    U = matrix(K, T)
    for L in E.rows():
        j = L.nonzero_positions()[0]
        assert L[j] == 1
        U -= U.column(j).column() * L.row()
    assert all(not U.row(i) for i in kill)
    it = {m: r for m, r in zip(terms, U.rows()) if r}
    return E, it


def polynomial(row, y):
    return sum(c * f for c, f in zip(row, y) if c)


def discs(A, y, terms, v, d, count):
    """Binary discriminants after specialization of the other variables."""
    from random import Random

    rng = Random(15485863)
    out = []
    for _ in range(count):
        vals = [K(rng.randrange(1, prime)) for i in range(6)]
        vals[v] = K(1)
        G = matrix(K, d + 1, len(y))
        for m, r in terms.items():
            c = prod(a**b for a, b in zip(vals, m) if b)
            G[m[v]] += c * r
        V = PolynomialRing(A, "x")
        g = V([A(polynomial(row, y)) for row in G.rows()])
        if g.degree() == d:
            out.append(g.discriminant())
    return out


def membership(w, eq, forms, n):
    """Check whether each n-th power is in the weighted degree 2n row span."""
    allm = list(vectors(2 * n, w))
    idx = {m: i for i, m in enumerate(allm)}
    types = []
    count = 0
    for f in eq:
        if not f:
            continue
        terms = f.dict()
        h = sum(i * j for i, j in zip(w, next(iter(terms))))
        assert all(sum(i * j for i, j in zip(w, r)) == h for r in terms)
        for x in vectors(2 * n - h, w):
            types.append((terms, x))
            count += 1
    E = matrix(K, count, len(allm))
    for i, (terms, m) in enumerate(types):
        for r, c in terms.items():
            E[i, idx[tuple(a + b for a, b in zip(r, m))]] = c
    r = E.rank()
    if r == len(allm):
        return True, (count, len(allm), r)
    Z = matrix(K, len(forms), len(allm))
    for j, h in enumerate(forms):
        for m, c in (h**n).dict().items():
            Z[j, idx[tuple(m)]] = c
    return E.stack(Z).rank() == r, (count, len(allm), r)


def stage(n, v, args, power=0, samples=0, mask=2, cap=100):
    A, w, terms, T, y = args
    E, L = linear(terms, T, v, cap)
    if not L:
        return True
    d = max(g[v] for g in L)
    if d < 2:
        return True
    lead = (
        matrix(K, [r for g, r in L.items() if g[v] >= mask]).row_space().basis_matrix()
    )
    forms = [polynomial(r, y) for r in lead.rows()]
    eq = [polynomial(r, y) for r in E.rows()]
    assert power > 0 and d >= mask
    eq += discs(A, y, L, v, d, samples)
    ok, info = membership(w, eq, forms, power)
    print(n, v, d, len(forms), power, samples, info, ok, flush=True)
    return ok


# For each (degree, last generator index), give
# (power of each test form, number of necessary discriminants).
data = {
    (6, 0): (2, 0),
    (10, 3): (2, 0),
    (12, 3): (4, 64),
    (12, 4): (2, 0),
    (12, 5): (3, 32),
    (14, 4): (3, 32),
    (14, 5): (3, 32),
    (16, 3): (2, 0),
    (16, 4): (4, 64),
    (16, 5): (5, 192),
    (18, 4): (3, 32),
    (18, 5): (5, 96),
    (20, 4): (2, 0),
    (20, 5): (5, 96),
    (22, 4): (2, 0),
    (22, 5): (7, 240),
    (24, 5): (12, 40),
    (32, 5): (12, 40),
}


def slice22(args):
    """The h-test has two free parameters after necessary relations."""
    A, w, terms, T, y = args
    E, L = linear(terms, T, 3)
    eq = [polynomial(r, y) for r in E.rows()]
    t = A.gens()
    forms = [u**2 for u in (t[0], t[1], t[2] + 122 * t[3] + 366 * t[4])]
    ok, info = membership(w, eq, forms, 1)
    assert ok
    B = PolynomialRing(K, 2, "s", order="degrevlex")
    p, q = B.gens()
    f = A.hom([0, 0, -122 * p - 366 * q, p, q], B)
    u = [f(z) for z in y]
    assert all(not f(z) for z in eq)
    assert all(not polynomial(r, u) for m, r in L.items() if m[3] > 6)
    assert stage(22, 3, (B, (1, 1), terms, T, u), 12, 12, cap=6)


def line_test(n, args):
    """After the d-test linear constraints the family is a line."""
    A, w, terms, T, y = args
    E, L = linear(terms, T, 4)
    assert matrix(K, list(L.values())).rank() == 1
    j = next(iter(L.values())).nonzero_positions()[0]
    F = ambient({m: r[j] for m, r in L.items()})
    assert F and F.gcd(F.derivative(d)).is_unit()
    print(n, "d-line gcd OK", flush=True)


def main():
    expected = [1, 0, 1, 2, 1, 3, 3, 2, 5, 3, 3, 5, 2, 3, 3, 1, 2, 1, 0, 1] + 5 * [0]
    actual = [len(harmonic(n)) for n in range(0, 50, 2)]
    assert actual == expected and sum(actual) == 42
    print("kernel dimensions", actual, flush=True)
    print(
        "degree, last index, degree in variable, forms, power, samples, (rows, cols, rank), result"
    )
    for n in range(4, 40, 2):
        if not harmonic(n):
            continue
        if n > 20 and len(harmonic(n)) == 1:
            F = family(n)[0]
            assert F and F.gcd(F.derivative(a)).gcd(F.derivative(e)).is_unit()
            print(n, "single-polynomial gcd OK", flush=True)
            continue
        args = system(n)
        for v in range(6):
            if n == 22 and v == 3:
                slice22(args)
            elif n in (24, 26, 28) and v == 4:
                line_test(n, args)
            elif n in (26, 28) and v == 5:
                # First force the coefficients of powers 4 and 5 to vanish.
                # Then repeat the argument with the cubic discriminant.
                assert stage(n, v, args, 10, 24, mask=4)
                assert stage(n, v, args, 6, 24, cap=3)
            else:
                assert stage(n, v, args, *data.get((n, v), ()))
    print("PASS: independent modular exclusion for degrees 4 through 38")


if __name__ == "__main__":
    main()
