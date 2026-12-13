"""Controls on stronger F4 determinant arguments. Run with sage -python.

The A2 slope and C3 orbit identities here have symbolic parameters. All checks
on four-dimensional determinants use integral Demazure characters followed by
formal jets over GF(3061). These latter checks have finite scope.
"""

from itertools import product

from sage.all import PolynomialRing, QQ, matrix

from audit_f4_mixed_fresh import (
    F, Y, Z, a2_character, a2_terms, chain, dy, e, face, heights,
    isolated_point, jet, moment2, string
)


def upper_sign():
    """The orders 2s in the odd case and the exceptional even cubic shift."""
    u, v = F(5), F(7)
    for k, first, N in ((1, 1, 3), (2, 3, 3), (2, 1, 2), (2, 3, 2),
                        (1, 1, 5), (2, 1, 4), (2, 1, 5)):
        h = 2//k
        d = chain(h, (first, N-1, 0, 0))
        _, b, _, _ = chain(h, heights(d))
        rho = F(2) / (first+1)
        delayed = N % 2 == 0
        s = N + h*delayed
        B = moment2(a2_terms(k, u, v))
        C = moment2(a2_terms(2*k, u, v))
        if N == 2:
            C *= -rho
        if k == 2:
            C -= moment2(a2_terms(4, u, v, True))
        P = (1 if delayed else -1) * moment2(a2_terms(k*s, u, v, delayed))
        line = (-(1 + Y*e**(s-2)), e*u**k, v/u, 1/(u*v*v))
        J = jet(d, chain(h, line), 2*s)
        expected = ((Y**2 * B if s == 3 else 0*B) - Y*C + rho*P).det()
        assert expected.degree(Y) == (4 if s == 3 else 2)
        assert J == (-b**2 / (9*rho**4)) * expected * e**(2*s), (d, J)
    # Vanish the coefficient of the last displacement by e1 e2 = 9,
    # using actual distinct angular units. J_6 should survive.
    g = PolynomialRing(F, "g").gen()
    for j in map(F, range(1, 50)):
        if j**3 in (27, 54):
            continue
        roots = (g**3 - j*g**2 + (9/j)*g - 1).roots()
        if len(roots) == 3:
            break
    assert len(roots) == 3
    u, v, w = [p[0] for p in roots]
    assert u*v*w == 1 and (u+v+w)*(u*v+v*w+w*u) == 9
    d = (0, 0, 1, 2)
    J = jet(d, (w/v, v/u, u*e, -(1 + Y*e**3)), 6)
    assert J.valuation() == 6 and J[6].is_constant()
    print("Upper sign, seven odd determinants and one cubic displacement pole", flush=True)


def separated_end():
    """The polynomial identity before setting opposite transverse directions."""
    for k, N in product((1, 2), (2, 3, 4)):
        h = 2 // k
        d = chain(h, (2, 0, N-1, 0))
        _, _, _, a = chain(h, heights(d))
        i, j, _, _ = chain(h, (0, 1, 2, 3))
        f = face(d, i, j)
        x, y, B, second, C, L = isolated_point(f, h, N, 2)
        # Name the unscaled directions (1,Y), and Z the logarithmic
        # displacement. Leading b/B = Z on this scale.
        J = jet(d, chain(h, (x*(1 + Z*e**(N-1)), y, e, Y)), N+1)
        perp = sum((N-2*t)**2 * Y**t for t in range(N+1))
        # The direction a(D_Y-D_Z) contributes a^2 here.
        expected = a*a * B**4 * second * (Z*L*(1+Y) - C*perp)
        assert J[N] == expected and J.valuation() == N, (k, N, J[N], expected)
        if N % 2 == 0:
            assert J[N](-1, Z) == -a*a * B**4 * second*C*N*(N+2)
            continue
        # At Y=-1 the first quotient has a removable 0/0. The next
        # identity is the decisive test, including the k=1 correction.
        C1 = a2_character(x, y, 3, h*(N+1)+1) / B
        C2 = (k == 1) * y * a2_character(x, y, 4, h*(N+1)-1) / B
        g2 = L**2 / 2 if h == 1 else sum(y**(2*t)*string(t, x*x) for t in range(3))/2
        R = C*(N+1)*((N+1)**2-3)/(2*L)
        above = 2*a*L*C*N*(N+1) + a*a*C1*(N*N-1) - a*a*C2*(N+1)*(N+3)
        below = 8*a*a*g2 + 4*a*L*L
        assert not J[N](-1, R)
        expected_next = B**4 * second * (R*below-above)
        assert expected_next and J[N+1](-1, R) == expected_next, (k, J[N+1], expected_next)
    print("Separated end, six formal leading polynomials and both odd next orders", flush=True)


def triangle_all_slopes():
    """All-label check of the bordered determinant for x=-1+Zy.

    Binomial expansion in x+1 to degree five permits two x derivatives
    before truncation to total order three. Only N=2,3 give corrections.
    """
    R = PolynomialRing(QQ, names=("v", "Z"))
    v, slope = R.gens()
    T = PolynomialRing(R, "u")
    u = T.gen()
    E = PolynomialRing(R, "e")
    s = E.gen()

    def sx(offset, odd):
        # S_{v+offset}(-1+u), by (1-(-1+u)^(v+offset+1))/(2-u).
        c = T.one()
        term = T.one()
        for i in range(1, 6):
            term *= (-u)*(v+offset+2-i)/i
            c += term
        inv = sum((u/2)**i/2 for i in range(6))
        return ((1 - (-1)**(odd+offset+1) * c) * inv).truncate(6)

    for odd, N in product((0, 1), (2, 3, 4)):
        # N=4 includes every N>=4 on this jet.
        f = [sx(0, odd)*string(j, u-1) for j in range(4)]
        for j in range(N, 4):
            f[j] -= sx(N, odd)*string(j-N, u-1)
        M = matrix(E, 3, 3)
        for j, coeff in enumerate(f):
            der = (u-1)*coeff.derivative()
            second = (u-1)*der.derivative()
            for p, q, term in ((0, 0, coeff), (0, 1, der), (0, 2, j*coeff),
                               (1, 1, second), (1, 2, j*der), (2, 2, j*j*coeff)):
                M[p, q] += s**j * term(s*slope).truncate(4)
                M[q, p] = M[p, q]
        if not odd:
            expected = s**2 * (v*(v+2)*(slope + 4*(N > 2))/4 - 1)
            assert M.det().truncate(3) == expected
        else:
            C = (v+1)/2
            term = slope*(C*slope-4) if N == 2 else C*slope*(slope+4) - 9*(N == 3)
            assert M.det().truncate(4) == -s**3 * C**2 * term
    print("Triangle sign slopes for symbolic v in all parity and N ranges", flush=True)


def triangle_rank_three():
    """Recover the slope obstruction as a raw order-two determinant."""
    for C, D in ((1, 1), (1, 2), (1, 3), (2, 1), (2, 2)):
        d = (2*D-1, 2*C-1, 0, 1)
        ar = heights(d)[3]
        # Set the fourth active letter to zero only after differentiating.
        J = jet(d, (Z, -(1 + Y*e), e, 0), 2)
        c0 = -sum(Z**(2*j) for j in range(D))
        b = C*c0 + D*sum(Z**(2*j) for j in range(D, C+D))
        # Clear b in c0^2 D_y^2 log c0 + b*c0*Y D_y^2 log b.
        predicted = -ar**2*(b**2*(c0*dy(dy(c0))-dy(c0)**2)
                             + b*c0*Y*(b*dy(dy(b))-dy(b)**2))
        assert J == e**2 * predicted and predicted, (d, J, predicted)
    print("Five rank-three sign determinants as identities in the retained letter", flush=True)


def coincident_short():
    """Reconstruct C3 invariants from the elementary functions of r=(1,x,p)."""
    A = PolynomialRing(QQ, names=("P", "E", "R", "c", "d", "a"))
    P, E, R, c, d, a = A.gens()
    y = PolynomialRing(A, "y").gen()
    # These are R*e_i(U) for U_j=r_j^-1 + y r_j.
    U1 = E + P*R*y
    U2 = P + (P*E-3*R)*y + E*R*y**2
    U3 = 1 + (P**2-2*E)*y + (E**2-2*P*R)*y**2 + R**2*y**3
    B = U2**2 - U1*U3 + y*(c*U1**2 + d*R*U2) + a*R**2*y**2
    L = P**2-E
    V = 2*((P**2-2*E)**2 - E**2 + 2*P*R)
    T = 3*((P**3-3*P*E+3*R)**2 - E**3 + 3*P*E*R - 3*R**2)
    assert B[0] == L and V.subs({E:P**2}) == 4*P*R
    assert B[1].subs({E:P**2}) == (3+c)*P**4+(d-7)*P*R
    test = {c:-3, d:11}
    assert B[1].subs(test) - V == (7*E-2*P**2)*L
    final = B[2].subs(test) - T - (7*E-2*P**2)*V
    assert final.subs({E:P**2}) == -9*P**6+11*P**3*R+(a-42)*R**2
    print("Symbolic short coincident-string obstruction", flush=True)


if __name__ == "__main__":
    triangle_all_slopes()
    coincident_short()
    upper_sign()
    separated_end()
    triangle_rank_three()
