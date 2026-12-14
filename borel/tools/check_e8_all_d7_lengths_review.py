"""Second verification of the D7 losses. Run sage -python.
Uses the E8 root sum directly, on arcs in the half-letter torus.
"""
from itertools import product
from math import comb

from sage.all import GF, QQ, Partitions, PolynomialRing, prod

p = 37441
K = GF(p)
w = K.multiplicative_generator()
S = PolynomialRing(K, "s")
s = S.gen()
spin = [v for v in product((1, -1), repeat=7) if prod(v) == 1]


def unity(n):
    assert (p - 1) % n == 0
    return w ** ((p - 1) // n)


def tabulate(z, depth):
    # z_i are half-letters.
    a = [f.inverse_series_trunc(depth) for f in z]
    h = [(u * u).truncate(depth) for u in z]
    k = [(v * v).truncate(depth) for v in a]
    E = []
    for g in spin:
        f = S(1)
        for i, e in enumerate(g):
            f = (f * (a[i] if e > 0 else z[i])).truncate(depth)
        E.append((g, 1 - s * f))
    return h, k, E


def power(f, m, d):
    t = S(1)
    for j in range(m):
        t = (t * f).truncate(d)
    return t


def actual(z, m, d):
    """Terms starting at the designated vector roots of E8 through order d."""
    assert d < m + 7 and d < 2 * m + 20
    depth = d + 10
    h, k, E = tabulate(z, depth)
    out = S(0)
    lift = 7
    for i in range(7):
        for e in (1, -1):
            a, b = (h[i], k[i]) if e > 0 else (k[i], h[i])
            F = S(1)
            for j in range(7):
                if j != i:
                    for y in (h[j], k[j]):
                        F = (F * (1 - b * y)).truncate(depth)
                if i != j or e > 0:
                    F = (F * (1 - s * s * k[j])).truncate(depth)
                if i != j or e < 0:
                    F = (F * (1 - s * s * h[j])).truncate(depth)
            for g, t in E:
                if g[i] == e:
                    F = (F * t).truncate(depth)
            r = F.valuation()
            if r > 3:
                return None
            num = power(a, m, depth)
            out += (
                (num * F.shift(-r).inverse_series_trunc(d + r + 1))
                .truncate(d + r + 1)
                .shift(lift - r)
            )
    assert out.valuation() >= lift
    return out.shift(-lift)


def expand(r, D):
    # Half-letter exp(r/2) with r of positive s-order.
    H = S(1)
    for j in reversed(range(1, D + 1)):
        H = 1 + (H * r * (K(2 * j) ** -1)).truncate(D + 1)
    return H


def diagonal(z, m, d, vel):
    """Vary by tau in a general log direction, interpolate the value at tau=0."""
    values = []
    for j in range(1, 2 * d + 8):
        arc = [z[k] * expand(vel[k] + K(j * (k + 1)) * s, d + 9) for k in range(7)]
        Y = actual(arc, m, d)
        if Y is not None:
            values.append((K(j), Y))
            if len(values) == d + 1:
                break
    assert len(values) == d + 1
    ans = sum(V * prod(b / (b - a) for b, _ in values if b != a) for a, V in values)
    return ans


def velocity(z, m, v=0):
    A = prod(t + 1 / t for t in z)
    B = prod(t - 1 / t for t in z)
    x = [t**2 + t**-2 for t in z]
    b = [t**2 - t**-2 for t in z]
    y = [(A * (2 - a) + B * (2 + a)) / (4 * (m + 6)) for a in x]
    y[0] -= v
    return [-s * t / r if r else S(0) for t, r in zip(y, b)]


def low():
    for m, a, b in ((2, 6, 3), (6, 36, 12)):
        z = [unity(8)] * 3 + [K(1)] * 2 + [unity(4)] * 2
        for t in (K(0), K(1), K(2)):
            vel = [t / (2 * unity(4)) * s**2] * 3 + [S(0)] * 4
            V = diagonal(z, m, 4, vel)
            assert V == (a * t**2 + b * t) * s**4
    print("Balanced root arcs passed", flush=True)
    y = unity(20)
    for k in (2, 3):
        z = [y] * 3 + [y**3] * k + [unity(4)] * (4 - k)
        assert diagonal(z, 4, 2, velocity(z, 4)) == s * s * K(3) / 2
    print("Label four root arcs passed", flush=True)


def cubic():
    U = PolynomialRing(K, "u")
    y = unity(32)
    n = 0
    for j in range(1, 8, 2):
        base = [y**j] + [y**k for k in (1, 3, 5, 7) for _ in range(2) if j != k]
        for a, b in product((1, -1), repeat=2):
            z = [a * base[0] ** b] + base[1:]
            vals = []
            for v in range(4):
                f = diagonal(z, 6, 3, velocity(z, 6, v))
                assert f.valuation() >= 3
                vals.append((K(v), f[3]))
            h = U.lagrange_polynomial(vals)
            assert h.degree() == 3 and h.discriminant()
            n += 1
    assert n == 16
    print("All sixteen cubic root arcs passed", flush=True)


def torsion(m):
    N = m + 6
    q = unity(2 * N)
    z = [S(q**i) for i in range(7)]
    # Newton lift through s^6 of W_i^2=1.
    for d in range(1, 7):
        h, k, E = tabulate(z, d + 1)
        move = []
        for i in range(7):
            A = (1 - s * s * h[i]).truncate(d + 1)
            B = (1 - s * s * k[i]).truncate(d + 1)
            for g, v in E:
                if g[i] == 1:
                    B = (B * v).truncate(d + 1)
                else:
                    A = (A * v).truncate(d + 1)
            b = (power(h[i], 2 * N, d + 1) * A - B).truncate(d + 1)
            assert b.valuation() >= d
            move.append(1 - b / (4 * N))
        z = [(f * u).truncate(d + 1) for f, u in zip(z, move)]
    y = actual(z, m, 12)
    assert y == -K(21) * s**12 / 512
    print("Torsion direct radial method", m, "passed", flush=True)


def power_profile(m):
    h = m - 1
    N = m + 6
    expected = {
        (2, (3,), 2, 2): "B",
        (4, (3, 2), 0, 2): "G",
        (4, (3, 3), 0, 1): "G",
        (4, (3, 1, 1), 0, 2): "X",
        (4, (3, 3, 1), 0, 0): "X",
        (6, (3,), 2, 2): "B",
        (6, (2, 2, 2, 1), 0, 0): "C",
        (6, (1, 1, 1, 1, 1), 1, 1): "T",
        (7, (1, 1, 1, 1, 1, 1), 0, 1): "T",
    }
    seen = set()
    for free_count in range(8):
        for L in Partitions(free_count, max_length=h):
            r = len(L)
            coeff = [1 + (L[j] if j < r else 0) for j in range(h)]
            for a in range((7 - free_count) // 2 + 1):
                b = 7 - free_count - a
                target = [
                    (N * comb(k, k // 2) if k % 2 == 0 else 0)
                    - a * 2**k
                    - b * (-2) ** k
                    for k in range(1, m + 1)
                ]
                key = (m, tuple(L), a, b)
                base = QQ if key in expected else K
                R = PolynomialRing(base, h, "y")
                y = R.gens()
                moments = [
                    sum(w * t**k for w, t in zip(coeff, y)) for k in range(1, m + 1)
                ]
                I = R.ideal([f - t for f, t in zip(moments, target)])
                if key not in expected:
                    assert 1 in I
                    continue
                typ = expected[key]
                if typ == "X":
                    D = prod(t**2 - 4 for t in y[:r]) * prod(
                        t - z for i, t in enumerate(y[:r]) for z in y[:i]
                    )
                    assert D**4 in I
                for t in y[:r]:
                    if typ == "B":
                        assert t in I
                    if typ == "G":
                        assert (t * t - t - 1) ** 2 in I
                    if typ == "C":
                        assert (t**4 - 4 * t * t + 2) ** 2 in I
                    if typ == "T":
                        c, d = R(2), t
                        for _ in range(1, N):
                            c, d = d, t * d - c
                        assert (d - 2 * (-1) ** m) in I
                seen.add(key)
    assert seen == {k for k in expected if k[0] == m}
    print("Power moment profiles", m, "passed", flush=True)


def main():
    assert K.characteristic() > 2 * 13 and K.characteristic() == p
    for m in range(2, 8):
        power_profile(m)
    low()
    cubic()
    torsion(6)
    torsion(7)


if __name__ == "__main__":
    main()
