"""Exact good-reduction tests for the E6 facet and ridge monodromy proof.

Run from borel with python tools/check_e6_facet_gluing.py. Requires SymPy.
All assertions concern polynomial arithmetic. The proof note explains why
these open-condition tests suffice over the complex numbers.
"""
from itertools import combinations

import sympy as sp

p = 1009
x = sp.Symbol("x")


def interp(f, count):
    """Interpolate degree < count in w=z+1/z over F_p."""
    P = lambda a: sp.Poly(a, x, modulus=p)
    N, B = P(0), P(1)
    seen = set()
    for z in range(2, p - 1):
        w = (z + pow(z, -1, p)) % p
        if w in seen:
            continue
        seen.add(w)
        new = (f(z) - int(N.eval(w))) * pow(int(B.eval(w)), -1, p)
        N += B.mul_ground(new % p)
        B *= P(x - w)
        if len(seen) == count:
            return N
    raise ValueError


def parity(y, z, derivative=False, rhs=None, linear=False):
    """Norm of rhs-product u, where u^2-(1+z)y_i u+z=0.
    If derivative, return its first y derivative. Newton's identities
    include all roots even at repeated quadratic roots.
    """
    if rhs is None:
        rhs = z
    d = 2 ** len(y)
    trace = [1] * (d + 1)
    deriv = [0] * (d + 1)
    for i, a in enumerate(y):
        b = (a if linear else (1 + z) * a) % p
        v = [2, b]
        t = [0, (1 + z) % p]
        for k in range(2, d + 1):
            v.append((b * v[-1] - z * v[-2]) % p)
            if i == 0:
                t.append(((1 + z) * v[k - 1] + b * t[-1] - z * t[-2]) % p)
        for k in range(1, d + 1):
            trace[k] = trace[k] * v[k] % p
            if i == 0:
                deriv[k] = t[k]
            else:
                deriv[k] = deriv[k] * v[k] % p
    c, h = [1], [0]
    for j in range(1, d + 1):
        t = -pow(j, -1, p)
        c.append(t * sum(c[j - i] * trace[i] for i in range(1, j + 1)) % p)
        if derivative:
            h.append(
                t
                * sum(
                    h[j - i] * trace[i] + c[j - i] * deriv[i] for i in range(1, j + 1)
                )
                % p
            )
    return sum(v * pow(rhs, d - i, p) for i, v in enumerate(h if derivative else c)) % p


def gauss(y, derivative=False):
    return interp(
        lambda z: parity(y, z, derivative)
        * pow(pow(z, 48, p) * pow(1 + z, 16, p), -1, p),
        18,
    )


def adjacent(y):
    inv = pow(1 + y[0], -1, p)
    return [((3 - y[0]) * inv) % p] + [((2 * a - sum(y[1:])) * inv) % p for a in y[1:]]


def nonsingular(g, d):
    return (
        g.degree() == d and g.eval(2) and g.eval(-2) and g.gcd(g.diff()).degree() == 0
    )


def check_distinguish():
    y = [740, 804, 728, 893, 694]
    G = gauss(y)
    H = G.gcd(G.diff())
    w = 362
    assert G.degree() == 17 and H.degree() == 1 and H.eval(w) == 0
    assert G.diff().diff().eval(w) and gauss(y, True).eval(w)
    assert nonsingular(gauss(adjacent(y)), 17)
    print("Separated simple branch modulo", p, "at w =", w)


def ridge(c, i):
    """Poly with roots a P Q for ridge i+."""
    B = sp.Symbol("B")
    v = [sp.Symbol(f"d{j}") for j in range(4)]
    d = c[:i] + c[i + 1 :]
    C = c[i]

    def pair(u, a, b):
        return (u**2 - 2 * x - a**2 - b**2) ** 2 - 4 * (x + a**2) * (x + b**2)

    t = sp.Symbol("t")

    def poly(wrt=None):
        a = [j if h != wrt else h for h, j in zip(v, d)]
        b = C if B != wrt else B
        R = sp.resultant(pair(t, *a[:2]), pair(b - t, *a[2:]), t)
        if wrt is not None:
            R = R.diff(wrt).subs(wrt, (dict(zip(v, d)) | {B: C})[wrt])
        return sp.Poly(R, x, modulus=p)

    M = poly()
    assert M.degree() == 5 and M.eval(0) and M.gcd(M.diff()).degree() == 0
    assert all(M.gcd(sp.Poly(x + j * j, x, modulus=p)).degree() == 0 for j in d)
    ps = [(-poly(B).mul_ground(j) * poly(a).invert(M)) % M for a, j in zip(v, d)]
    for j, h in zip(d, ps):
        assert (h * h - sp.Poly(x + j * j, x, modulus=p)) % M == 0
    assert sum(ps, sp.Poly(0, x, modulus=p)) == sp.Poly(C, x, modulus=p)
    L = sp.Poly(4 * C, x, modulus=p) + (
        sum((a * b * h for a, b, h in combinations(ps, 3)), sp.Poly(0, x, modulus=p))
        * sp.Poly(x, x, modulus=p).invert(M)
    ).mul_ground(4)
    return sp.Poly(sp.resultant(M.as_expr(), t - (L % M).as_expr(), x), t, modulus=p)


def check_ridges():
    c = [17, 34, 134, 21, 98]
    R = [ridge(c, i) for i in range(5)]
    G = sp.Poly(1, R[0].gen, modulus=p)
    for g in R:
        G *= g * g.compose(sp.Poly(-g.gen, g.gen, modulus=p))
    assert G.degree() == 50 and G.eval(0) and G.gcd(G.diff()).degree() == 0
    print("50 distinct nonzero ridge values modulo", p)


def check_walls():
    c = [17, 34, 134, 21, 98]
    for sign in [1, -1]:
        y = c[:4] + [sign - sum(c[:4])]
        assert nonsingular(gauss(y), 17)
    g = gauss([1] + c[:4])
    assert nonsingular(g, 17)
    # The 12 roots that remain in this facet have product of the other
    # four u equal to one. Their norm is reciprocal of degree 32 and
    # divisible by (1+z)^8.
    n = interp(
        lambda z: parity(c[:4], z, rhs=1) * pow(z**12 * (1 + z) ** 8, -1, p), 13
    )
    assert nonsingular(n, 12) and g % n == 0
    print("Nonadjacent degree 17 and adjacent splitting 12+5 checked")


def bulk(u, c):
    # Evaluate norm(-1-product u_i) for u_i^2-v c_i u_i-1=0.
    # Same Newton formulas as parity(), with the linear terms replaced.
    return parity([u * a for a in c], -1, linear=True)


def check_bulk():
    c = [17, 34, 134, 21, 98]
    # Interpolate in U (degree at most 30).
    P = lambda a: sp.Poly(a, x, modulus=p)
    N, B = P(0), P(1)
    for t in range(31):
        new = (bulk(t, c) - int(N.eval(t))) * pow(int(B.eval(t)), -1, p)
        N += B.mul_ground(new % p)
        B *= P(x - t)
    H, R = divmod(N, P(x**16))
    assert not R and H.degree() == 14 and H.eval(0) and H.gcd(H.diff()).degree() == 0
    print("14 simple nonzero bulk roots modulo", p)


if __name__ == "__main__":
    check_distinguish()
    check_walls()
    check_bulk()
    check_ridges()
