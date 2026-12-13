"""Independent exact Weyl determinant test of the signed hook derivative.

Run with sage -python tools/audit_signed_hooks.py.  No stored weight lists or
character routines are used.  Check the derivative on one regular rational
torus tuple per type and rank and the full rational second derivative along
one vector.  The all-rank argument is in SIGNED_HOOK_AUDIT.md.
"""
from sage.all import QQ, PolynomialRing, matrix, vector, diagonal_matrix, prod

R = PolynomialRing(QQ, "X")
X = R.gen()


def weyl_basis(kind, m):
    p = [R.one(), X + int(kind == "B")]
    for j in range(2, m + 1):
        p.append(X * p[-1] - (2 if kind == "D" and j == 2 else 1) * p[-2])
    return p


def first_and_second(p, degrees, x, dx, ddx):
    mat = matrix(QQ, [[p[j](u) for j in degrees] for u in x])
    d = matrix(QQ, [[p[j].derivative()(u) for j in degrees] for u in x])
    dd = matrix(QQ, [[p[j].derivative(2)(u) for j in degrees] for u in x])
    inv = mat.inverse()
    partial = (d * inv).diagonal()
    lin = diagonal_matrix(dx) * d * inv
    quad = (diagonal_matrix([u*u for u in dx]) * dd + diagonal_matrix(ddx) * d) * inv
    return mat.det(), vector(QQ, partial), (quad - lin*lin).trace()


def series(kind, sym, x, dx, m):
    # Simultaneously compute the coefficients and one first variation.
    h = [QQ.one()] + [QQ.zero()] * m
    dh = [QQ.zero()] * (m+1)
    if kind == "B":
        h[1] = 1
    if (kind == "D" and sym) or (kind == "C" and not sym):
        h[2] = -1
    for u, v in zip(x, dx):
        if sym:
            for j in range(1, m+1):
                dh[j] += v*h[j-1] + u*dh[j-1] - (dh[j-2] if j >= 2 else 0)
                h[j] += u*h[j-1] - (h[j-2] if j >= 2 else 0)
        else:
            for j in reversed(range(1, m+1)):
                dh[j] += v*h[j-1] + u*dh[j-1] + (dh[j-2] if j >= 2 else 0)
                h[j] += u*h[j-1] + (h[j-2] if j >= 2 else 0)
    return h, dh


def factors(h, dh, u, v, sign):
    p, dp = [QQ.one()], [QQ.zero()]
    for j in range(1, len(h)):
        p.append(h[j] + sign*u*p[j-1] - (p[j-2] if j >= 2 else 0))
        dp.append(dh[j] + sign*(v*p[j-1] + u*dp[j-1])
                  - (dp[j-2] if j >= 2 else 0))
    return p, dp


def test(kind, n, m):
    t = [QQ(j + 2) for j in range(n)]
    x = [u + 1/u for u in t]
    v = [(-1)**j*(j+1) for j in range(n)]
    dx = vector(QQ, [(u-1/u)*w for u, w in zip(t, v)])
    ddx = vector(QQ, [u*w*w for u, w in zip(x, v)])
    p = weyl_basis(kind, n+m)
    degrees = list(range(n))
    det, g, r = first_and_second(p, degrees, x, dx, ddx)
    h, dh = series(kind, True, x, dx, m)
    e, de = series(kind, False, x, dx, m)
    both = [(factors(h, dh, u, w, 1), factors(e, de, u, w, -1))
            for u, w in zip(x, dx)]
    count = 0
    for k in range(2, m+1):
        for b in range(1, k-1):
            a = k-b
            exponents = degrees[:]
            exponents[n-1-b] = n-1+a
            num, gn, rn = first_and_second(p, exponents, x, dx, ddx)
            chi = (-1)**b*num/det
            gradient = vector(QQ, [s[a-1]*w[b] for (s, _), (w, _) in both])
            dgradient = vector(QQ, [ds[a-1]*w[b]+s[a-1]*dw[b]
                                    for (s, ds), (w, dw) in both])
            assert chi*(gn-g) == gradient
            assert chi*(rn-r+((gn-g)*dx)**2) == dx*dgradient + ddx*gradient
            count += 1
    return count


if __name__ == "__main__":
    for rank, maximum in [(11, 7), (17, 5)]:
        for series_type in "BCD":
            print(series_type, rank, test(series_type, rank, maximum),
                  "hooks, exact gradient and second variation passed", flush=True)
