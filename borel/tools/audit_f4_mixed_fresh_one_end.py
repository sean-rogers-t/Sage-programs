"""Independent checks for F4_ONE_END_EXACT. Run with sage -python.

Use the original four-variable characters at both proposed local scales.
For the two conic exceptions use exactly Q[sqrt(-2)].
"""
from collections import defaultdict
from itertools import product

from sage.all import PolynomialRing, QQ, QuadraticField, matrix, vector

from audit_f4_mixed_fresh import F, Y, Z, E, e, a2_character, chain, heights, jet, zeta


def check_both_scales(m, N):
    """Direct and delayed cosets for the ordinary sign and a primitive cube root."""
    n = M = m+1
    d = chain(m, (M-1, n-1, N-1, 0))
    c, _, _, a = chain(m, heights(d))
    z = zeta(m+1)
    delayed = z**(m*N) == 1
    s = N + delayed
    t = PolynomialRing(F, "t").fraction_field().gen()
    B = -(n - (n+M)*t**M + M*t**(n+M)) / ((1-z)*(1-t)*(1-z*t))
    C = (-1 if delayed else 1) * a2_character(z, t, n+m*s, M) / B
    L = sum(z**j * sum(t**i for i in range(j+1)) for j in range(m+1))
    D = lambda v: t*v.derivative()
    kappa = D(D(B)/B)
    k0 = D(D(C)/C)
    alpha = D(C)/C - s*(c-D(B)/B)/(2*a)
    assert B(0)*C(0)*alpha(0) and not kappa(0) and not L(0) and not k0(0)
    for y in map(F, range(2, 30)):
        if B(y) and L(y) and kappa(y) and C(y):
            break
    b, c0, ell, k, k1, h = (v(y) for v in (B, C, L, kappa, k0, alpha))
    assert b*c0*ell*k
    # Transverse directions are (1,Y), and Z is the normalized value
    # of the stripped character at the current scale.
    H, VH, VVH = [sum((s-2*i)**j * Y**i for i in range(int(delayed), N+1))
                  for j in range(3)]
    assert VVH and H*VVH != VH**2
    result = []
    for scale in (s-1, s):
        x = E(z)
        target = Z*e**scale
        for i in range(1, 2*s+1):
            g = jet(d, chain(m, (y, x, e, Y)), 2*s, scalar=True)
            x -= (z/b) * (g-target)[i] * e**i
        letters = chain(m, (y, x, e, Y))
        assert jet(d, letters, 2*s, scalar=True) == target
        J = jet(d, letters, 2*s)
        if scale == s-1:
            predicted = k*Z*(ell*Z*(1+Y) - b*c0*VVH)
        else:
            predicted = (b*c0)**2*(k1*H*VVH + h**2*(H*VVH-VH**2)) - k*b*c0*Z*VVH
        power = s+scale
        assert J.valuation() == power
        assert J[power] == -a*a*b*b*predicted, (m, N, scale, J[power], predicted)
        result.append((power, J[power].degree(Z)))
    print("m, N, s", (m, N, s), "(raw order, degree in Z)", result, flush=True)


def a2(n, M):
    """Simple deficits of A2 from three integer string operations."""
    f = {(0, 0): 1}
    for i in (0, 1, 0):
        g = defaultdict(int)
        for r, c in f.items():
            length = (n, M)[i] - 2*r[i] + r[1-i]
            for j in range(min(length, 0), max(length, 0)):
                term = (r[0]+j, r[1]) if i == 0 else (r[0], r[1]+j)
                g[term] += c if length > 0 else -c
        f = g
    assert 2*sum(f.values()) == n*M*(n+M)
    return f


def conic():
    K = QuadraticField(-2, "r")
    y = -1+K.gen()
    assert 3 + 2*y + y*y == 0

    def moments(n):
        entries = a2(n, 2)
        ans = matrix(K, 3)
        for (i, j), c in entries.items():
            v = vector(K, [1, i, j])
            ans += c*y**j * (v.column() * v.row())
        return ans

    grad = vector(K, [3+3*y+2*y**2, 2*y+2*y**2])
    for n in (12, 24):
        mat = moments(n)
        f, g = mat[0, 0], mat[1:, 0]
        U = f*mat[1:, 1:] - g*g.transpose()
        assert f and U.det()
        lhs = f*f * (grad*U.inverse()*grad)
        rhs = 3+2*y**2+y**4
        reflected = moments(n+4)[0, 0]
        diffs = [lhs-rhs, lhs-rhs+2*reflected/f]
        assert all(diffs)
        print("Conic n =", n, "two nonzero differences over Q(sqrt(-2))", diffs, flush=True)


if __name__ == "__main__":
    conic()
    for m, N in product((1, 2), (2, 3)):
        check_both_scales(m, N)
