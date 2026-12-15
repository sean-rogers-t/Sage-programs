"""Exact controls for BC_SPECIAL_END.md. Run sage -python.

We form both full Weyl alternants as signed sums. Differentiate each
weight monomial directly in the original vector coordinates and divide
the scalar jets. No moving frame, root isolation or numerical limits.
Compare the actual leading determinant polynomials at both free-neighbor
scales and the weighted persistence scale, including proportional slopes.
"""

from itertools import permutations, product
from math import prod

from sage.all import (QQ, ZZ, CyclotomicField, PolynomialRing,
                      PowerSeriesRing, matrix, vector)


def curvature_tests():
    checks = removable = exceptional = 0
    for delta in (1, 2):
        for m in range(3, 13):
            # M0=2E0, with the parity imposed in C.
            if delta == 2 and m % 2:
                continue
            K = CyclotomicField(m)
            R = PolynomialRing(K, "T")
            T = R.gen()
            t = R.fraction_field()(T)
            for a in range(1, m//2+1):
                u = K.gen()**a
                if u**2 == 1:
                    continue
                den = (T**delta-1)*(T-u)*(T-1/u)
                for p in range(2, 13):
                    if u**(2*p) != 1:
                        continue
                    c = (m+2*p)*u**p/m
                    # Ignore individual powers of T in the logarithmic
                    # curvatures. Restore T^p when forming the ratio.
                    A, rem = (T**m-1).quo_rem(den)
                    assert not rem
                    B, rem = (T**(m+2*p)-1-c*T**p*(T**m-1)).quo_rem(den)
                    assert not rem
                    curv = lambda f: t*(t*f.derivative()/f).derivative()
                    H, J = curv(A), curv(B)
                    assert not J.numerator().gcd(T**m-1).degree()
                    checks += 1
                    if any(z**p != u**p for z in den.roots(multiplicities=False)):
                        removable += 1
                    if not H:
                        assert (delta, m) in [(1, 3), (2, 4)]
                        exceptional += 1
                        continue
                    assert J.numerator().degree()-J.numerator().valuation() > (
                        H.numerator().degree()-H.numerator().valuation()
                    )
                    # There must be a pole of A H / (B J) at a nonzero,
                    # nonterminal point where both A and B are units.
                    d = (t**p*A*H/(t.parent()(B)*J)).denominator()
                    assert d.gcd(J.numerator()).degree() > 0
                    q = d.gcd(J.numerator())
                    q = q // T**q.valuation()
                    assert q.degree() and not q.gcd(A*B*(T**m-1)).degree()
    assert removable and exceptional
    print("Curvature controls:", checks, "including", removable,
          "with cancelled simple roots and", exceptional,
          "constant-numerator cases.")


def alternant(E, t, weights, prec):
    # t_i are unit factors of the vector letters t_i eps^{-weights_i}.
    # Remove the leading vector monomial. Every remaining coordinate
    # power is integral. Return the scalar, gradient and Hessian of the
    # normalized alternant.
    n = len(t)
    R = t[0].parent()
    x = R.gen() if weights is not None else None
    powers = {}
    def letter(i, k):
        if (i,k) not in powers:
            powers[i,k] = t[i]**k
        return powers[i,k]
    s, g, H = R.zero(), vector(R, n), matrix(R, n)
    for p in permutations(range(n)):
        sign = (-1)**sum(p[i] > p[j] for i in range(n) for j in range(i))
        for signs in product((1, -1), repeat=n):
            a = [ZZ(signs[i]*E[p[i]]-E[i]) for i in range(n)]
            if weights is not None:
                deg = -sum(z*w for z, w in zip(a, weights))
                assert deg >= 0
                if deg >= prec:
                    continue
            term = sign*prod(signs)*prod(letter(i,k) for i,k in enumerate(a))
            if weights is not None:
                term = (term*x**deg).add_bigoh(prec)
            s += term
            for i, v in enumerate(a):
                if v:
                    g[i] += term*v
                    for j, w in enumerate(a):
                        if w:
                            H[i,j] += term*(v*w)
    return s, g, H


def data(delta, labels, root_order):
    N = len(labels)-1
    rho = [QQ(delta)/2+j for j in range(N+1)]
    E = [QQ(delta*labels[0])/2]
    for p in labels[1:]:
        E.append(E[-1]+p)
    lam = [e-f for e, f in zip(E, rho)]
    K = CyclotomicField(2*root_order)
    u = K.gen()**2
    assert u**(2*E[0]) == 1 and u**2 != 1
    h = next(j for j in range(1,N+1) if u**(2*labels[j]) != 1)
    assert h >= 2
    alpha = [E[h]-E[j-1] if j <= h else 0 for j in range(1,N+1)]
    b = [sum(lam[j:]) for j in range(1,N+1)]
    return K, u, E, rho, lam, h, list(map(ZZ, alpha)), b


def jets(E, rho, lam, t, wt=None, prec=None):
    # Return Phi, DPhi and Hess Phi up to the same removed monomial.
    f, df, Hf = alternant(E, t, wt, prec)
    g, dg, Hg = alternant(rho, t, wt, prec)
    n = len(t)
    P = f/g
    d = (df-dg*P)/g
    H = matrix([(Hf[i,j]-Hg[i,j]*P-d[i]*dg[j]-d[j]*dg[i])/g
                + lam[i]*d[j]+lam[j]*d[i]+lam[i]*lam[j]*P
                for i in range(n) for j in range(n)], nrows=n)
    return P, vector([d[i]+lam[i]*P for i in range(n)]), H


def ratios(delta, E, h, K, u, T):
    # Multiply both functions by a suitable common power to use
    # ordinary polynomial differentiation, restoring the log slope.
    m, d = ZZ(2*E[0]), ZZ(E[1]-E[0])
    c = (E[1]/E[0])*u**d
    x = PolynomialRing(K,"x").fraction_field().gen()
    den = (x**delta-1)*(x-u)*(x-1/u)
    A = (x**m-1)/den
    B = (x**(m+2*d)-1-c*x**d*(x**m-1))/den
    D = lambda f: x*f.derivative()
    slope = lambda f: D(f)/f
    H, J = [D(slope(f))(T) for f in [A, B]]
    LA, LB = slope(A)(T)-E[0]+QQ(delta)/2+1, slope(B)(T)-E[1]+QQ(delta)/2+1
    # p_h(u)/p'_0(u), without half powers.
    e = ZZ(E[h]-E[0])
    shift = (-1)**(h+1)*(u**e-u**(-e))/(2*E[0])
    return shift*T**d*A(T)/B(T), H, J, LA, LB, shift


def fast(D, a, b):
    dot = lambda x,y: sum(v*w/d for v,w,d in zip(x,y,D))
    return dot(a,a)-dot(a,b)**2/dot(b,b)


def scales(delta, labels, root_order):
    K, u, E, rho, lam, h, a, b = data(delta, labels, root_order)
    N = len(a)
    T = K(7)
    c,H,J,LA,LB,shift = ratios(delta, E, h, K, u, T)
    Z = [K(i+2) for i in range(N)]
    d = sum(a[1:])
    S = c*prod(y**k for y,k in zip(Z[1:],a[1:]))
    D = Z[1:]
    D[0] *= T+1/T+u+1/u+int(delta==1)
    parallel = all(a[i]*b[1] == a[1]*b[i] for i in range(1,N))
    letters = [u,T]+[1/prod(Z[1:i]) for i in range(2,N+1)]
    weights = [0]+list(range(N))
    # Compare leading polynomial by interpolation, up to nonzero scalar.
    ring = PowerSeriesRing(K, "e", default_prec=500)
    eps = ring.gen()

    def compare(order, val, expected, units, wt):
        common = None
        for z in range(2*N+2):
            tp = list(map(ring,units))
            tp[0] *= 1+z*eps**order
            tp = [a.add_bigoh(val+2) for a in tp]
            det = jets(E,rho,lam,tp,wt,val+2)[2].det()
            assert det.valuation() >= val and det.precision_absolute() > val
            ratio = expected(z)
            if not ratio:
                assert not det[val]
            else:
                if common is None:
                    common = det[val]/ratio
                assert common and det[val] == common*ratio
        assert common

    if not parallel:
        R = S*fast(D,a[1:],b[1:])
        compare(d-1,(N-1)*d-1,lambda z:z**(N-2)*(z-R),letters,weights)
        compare(d,(N-1)*d+N-3,
                lambda z:(z-S)**(N-3)*(z-S*H/J),letters,weights)
    else:
        extra = LA-LB+(a[1]/b[1])*LB
        compare(d,(N-1)*d+N-2,
                lambda z:(z-S)**(N-2)*(z-S*(H+extra**2)/J),letters,weights)

    L = sum(u**(-delta*i) for i in range(4-delta))
    m, coef = 1, L
    if not L:
        j = 4 if delta==2 else 3
        t = labels[1]
        m = min(t,j)
        coef = (int(m==j)-(E[1]/E[0])*u**t*int(m==t))*u**(-m)
    wt = [0]+[1+i*m for i in range(N)]
    U = [u]+[u/prod(Z[:i]) for i in range(1,N+1)]
    D = [m*m*coef*Z[0]**m]+Z[1:]
    S = shift*u**(-sum(labels[1:h+1]))*prod(y**k for y,k in zip(Z,a))
    cost = a[0]+m*sum(a[1:])
    R = S*fast(D,a,b)
    compare(cost-m,cost*(N-1),lambda z:z**(N-2)*(z-R),U,wt)
    # Delay the first incompatible coordinate one further unit, as in
    # (6). The restricted diagonal stays nonsingular with a zero at h.
    for i in range(h, N+1):
        wt[i] += 1
    cost += a[h-1]
    R = S*sum((a[i]-a[h-1]*b[i]/b[h-1])**2/D[i]
              for i in range(N) if i != h-1)
    compare(cost-m,cost*(N-1),lambda z:z**(N-2)*(z-R),U,wt)
    print("Full determinant polynomials passed", delta, labels, "h",h,
          "parallel" if parallel else "ordinary","m",m)
    return parallel


def face(delta, labels, root_order):
    K, u, E, rho, lam, h, a, b = data(delta, labels, root_order)
    t = [u]+[K(i+2) for i in range(1,h+1)]
    n = h+1
    P, d, H = jets(E[:n],rho[:n],lam[:n],t)
    assert P
    if n < len(E):
        assert (P*H-d.column()*d.row()).det()
    else:
        assert H.det()
    print("Face passed",delta,labels,"h",h)


def main():
    curvature_tests()
    counts = [
        scales(2,(4,4,3,2),4),   # missing layer repaired in order four
        scales(1,(3,3,2,2),3),
        scales(2,(3,3,3,5),3),   # proportional restricted slope
        scales(2,(2,2,3,2),4),
        scales(1,(6,3,4,2),3),
        scales(1,(4,2,3,2,2),4),  # half-integral, another slow branch
    ]
    assert any(counts) and not all(counts)
    for args in [
        (1,(3,3,2,2),3),(2,(2,2,3,2),4),  # proper h=2
        (1,(3,3,3,2),3),(2,(2,2,2,3),4),  # full h=3
        (1,(3,3,3,4,2),3),(2,(2,2,2,3,2),4), # proper h=3
    ]:
        face(*args)


if __name__ == "__main__":
    main()
