"""Exact finite checks for F4_STRICT_REVIEW.md under Sage's Python.

Generate simple-reflection matrices directly. No character, orbit or Hessian
routine from another audit is used. Labels in this file are shifted.
"""
from functools import lru_cache

from sage.all import ZZ, QQ, CyclotomicField, PolynomialRing, matrix, vector, prod

C = matrix(ZZ, [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -2, 2, -1], [0, 0, -1, 2]])
IC = C.inverse().change_ring(ZZ)
RHO = (1, 1, 1, 1)


def weyl_data():
    """Matrix columns in simple roots, with the actual determinant sign."""
    todo = [matrix.identity(ZZ, 4)]
    group, positive = {}, set()
    while todo:
        g = todo.pop()
        key = tuple(g.list())
        if key in group:
            continue
        group[key] = g
        for i in range(4):
            if min(g.column(i)) >= 0:
                positive.add(tuple(g.column(i)))
            s = matrix.identity(ZZ, 4)
            s.set_row(i, s.row(i) - C.row(i))
            todo.append(g * s)
    assert len(group) == 1152 and len(positive) == 24
    return [(g, g.det()) for g in group.values()], positive


WEYL, ROOTS = weyl_data()


@lru_cache(None)
def numerator(labels):
    top = IC * vector(ZZ, labels)
    terms = [(tuple(top - g*top), sign) for g, sign in WEYL]
    assert all(all(e == 0 or e >= p for e, p in zip(row, labels))
               for row, _ in terms)
    return terms


def indices(i):
    """Test i, retain its single-bond neighbor, then the two omitted nodes."""
    if i < 2:
        return i, 1-i, 2, 3
    return i, 5-i, 1, 0


def heights(labels):
    return IC * vector(ZZ, [v-1 for v in labels])


def spectator(labels):
    """Check the whole normalized log to second order, including spectator u."""
    p, P, q, _ = labels
    R = PolynomialRing(QQ, names=("y", "z", "u"))
    y, z, u = R.gens()

    def truncate(poly):
        return sum((c*y**i*z**j*u**k for (i, j, k), c in poly.dict().items()
                    if i+j <= 2 and k <= 1), R.zero())

    def log_jet(lab, remove):
        # Differentiate at -1 to divide off the exact sign in the even case.
        f = sum((sign * ZZ(-1)**b * (b if remove else 1)*y**a*z**c*u**d
                 for (a, b, c, d), sign in numerator(lab)
                 if a+c <= 2 and d <= 1), R.zero())
        v = f/f.constant_coefficient() - 1
        return truncate(v - v**2/2 + v**3/3)

    jet = log_jet(labels, P % 2 == 0) - log_jet(RHO, False)
    rho = (1 + QQ(2)/P) if P % 2 == 0 else QQ(1)
    expected = u + (1-rho*int(p == 2))*y**2 - (rho*int(q == 2)+u)*z**2 - (1+u)*y*z
    assert jet == expected, (labels, jet)
    assert 2*rho*int(q == 2) != 1


def moving(labels, i, order):
    """Test both moving roots by gcd without using local series in y."""
    i, j, k, l = indices(i)
    P, p, q = labels[i], labels[j], labels[k]
    b = heights(labels)
    R = PolynomialRing(QQ, names=("x", "y"))
    x, y = R.gens()
    S = PolynomialRing(QQ, "t")
    t = S.gen()
    root = S.cyclotomic_polynomial(order)
    assert P % order == 0

    def at_edge(f):
        assert f
        while not f(x, 0):
            f = f // y
        return S(f(t, 0)) % root == 0

    def trunc(lab, degree):
        return sum((sign*x**d[i]*y**d[j] for d, sign in numerator(lab)
                    if d[k] == degree and d[l] == 0), R.zero())

    N, Nq = trunc(labels, 0), trunc(labels, q)
    g, rem = N.quo_rem(trunc(RHO, 0))
    assert not rem
    L = sum(x**d[i]*y**d[j] for d in ROOTS if d[k] == 1 and not d[l])
    X, Y = (x, y) if i in (1, 2) else (y, x)
    m = 1 if i < 2 else 2
    assert L == sum(X**a * Y**c for a in range(m+1) for c in range(a+1))

    def dx(f):
        return x*f.derivative(x)

    def dy(f):
        return y*f.derivative(y)

    xx = g*dx(dx(g)) - dx(g)**2
    xy = g*dy(dx(g)) - dx(g)*dy(g)
    yy = g*dy(dy(g)) - dy(g)**2
    K, rem = (xx*yy-xy**2).quo_rem(g*y)
    assert not rem and at_edge(g) and at_edge(K)
    if p % order:
        assert not at_edge(g.gcd(Nq)) and not at_edge(g.gcd(K))
    else:
        # Only use this branch for the compatible sign, which has one
        # additional curvature factor besides the exact binomial.
        assert order == 2 and at_edge(K.gcd(g))
        K, rem = K.quo_rem(1+x)
        assert not rem and not at_edge(K.gcd(g)) and at_edge(K)
    obstruction = (xx*(b[k]*g*dy(L) - (b[j]*g-dy(g))*L)
                   - xy*(b[k]*g*dx(L) - (b[i]*g-dx(g))*L))
    assert not at_edge(K.gcd(xx))
    assert not at_edge(K.gcd(dx(K)))
    assert not at_edge(K.gcd(obstruction))


def determinant_jet(labels, vals, weights, degree):
    """Full Hessian via the quotient rule, clearing the Weyl denominator."""
    R = vals[0].parent()
    e = R.gen()
    den = R.zero()
    num = R.zero()
    b = heights(labels)
    dn, dd = [vector(R, 4) for _ in range(2)]
    hn, hd = [matrix(R, 4) for _ in range(2)]
    for lab, grad, hess, shift in [(labels, dn, hn, b), (RHO, dd, hd, (0,)*4)]:
        for d, sign in numerator(lab):
            cost = sum(a*k for a, k in zip(d, weights))
            if cost > degree:
                continue
            mon = sign*e**cost*prod(v**a for v, a in zip(vals, d))
            mon = mon.truncate(degree+1)
            if lab == labels:
                num += mon
            else:
                den += mon
            for i in range(4):
                piece = mon*(d[i]-shift[i])
                grad[i] += piece
                for j in range(4):
                    hess[i, j] += piece*(d[j]-shift[j])
    assert den[0]
    out = matrix(R, 4, 4, lambda i, j:
                 hn[i, j]*den**2 - num*den*hd[i, j]
                 - den*(dn[i]*dd[j]+dd[i]*dn[j]) + 2*num*dd[i]*dd[j])
    return out.det().truncate(degree+1)


def scales(labels, i, order):
    """Independent A2 formulas versus raw F4 Hessian in two ordinary scales."""
    i, j, k, l = indices(i)
    assert i in (1, 2)
    P, p, q = labels[i], labels[j], labels[k]
    m = -C[i, k]
    K = CyclotomicField(order)
    zeta = K.gen()
    assert zeta**P == zeta**p == 1 and zeta**(m*q) != 1
    R = PolynomialRing(K, "t")
    t = R.gen()
    T, Z, U = map(K, [5, 2, 3])
    D = (1-t)*(1-zeta*t)
    A = (1-t**p)//D
    B = (P-(P+p)*t**p+p*t**(P+p))//D
    assert A*D == 1-t**p and B*D == P-(P+p)*t**p+p*t**(P+p)

    def curvature(f):
        deriv = t*f.derivative()
        return T*deriv.derivative()(T)/f(T) - (deriv(T)/f(T))**2

    S = Z**q*(zeta**(m*q)-1)*A(T)/B(T)
    L = sum(zeta**d[i]*T**d[j] for d in ROOTS if d[k] == 1 and d[l] == 0)
    b = heights(labels)
    fast = S*q**2*b[l]**2/(b[l]**2*L*Z+b[k]**2*U)
    slow = S*curvature(A)/curvature(B)
    W = PolynomialRing(K, "e")
    e = W.gen()
    weights = [int(n in (k, l)) for n in range(4)]
    for first in (True, False):
        power, degree = q-int(first), 2*q-int(first)
        common = None
        for v in (K(0), K(1), K(2), K(3), fast if first else slow):
            vals = [None]*4
            vals[i], vals[j] = zeta*(1+v*e**power), W(T)
            vals[k], vals[l] = W(Z), W(U)
            poly = determinant_jet(labels, vals, weights, degree)
            expected = v*(v-fast) if first else v-slow
            assert poly == poly[degree]*e**degree
            if not expected:
                assert poly == 0
            else:
                if common is None:
                    common = poly[degree]/expected
                assert common and poly[degree] == expected*common
        assert common


def signed_rows(labels, i, order):
    """Recover the two signed rows from F4, and test the possible denominators."""
    i, j, k, l = indices(i)
    delta = 2 if i == 1 else 1
    K = CyclotomicField(order)
    a = K.gen()
    x = a**(-delta)
    P, q, h = labels[i], labels[k], labels[l]
    M = delta*P
    assert a**M == a**(2*q) == x**labels[j] == 1 and a**(2*h) != 1
    R = PolynomialRing(K, "r")
    r = R.gen()  # r = 1/T, z = a*r, u = (1/t_2)/r

    def row(lab, degree, differentiated=False):
        return sum((sign*x**d[i]*(a*r)**d[k]
                    *((d[k]-delta*d[i]) if differentiated else 1)
                    for d, sign in numerator(lab) if not d[j] and d[l] == degree),
                   R.zero())

    def reduce_row(num, den):
        # Constant multiples and powers of r disappear from the curvatures.
        f, rem = num.quo_rem(den)
        assert f and not rem
        f = f // r**f.valuation()
        return f/f[0]

    den = row(RHO, 0)
    A = reduce_row(row(labels, h), den)
    B = reduce_row(row(labels, 0, True), den)
    divisor = (1-r**delta)*(1-(a+1/a)*r+r**2)
    c = (QQ(M+2*q)/M)*a**q
    assert A*divisor == 1-r**M
    assert B*divisor == 1-r**(M+2*q)-c*r**q*(1-r**M)
    # The union includes every possible zero of the face unit psi.
    same = ((1-r**M)//(1-r**delta)).gcd(1-r**(2*q))
    opposite = (1-r**M).gcd(r**q-a**q)
    union = same.lcm(opposite)
    assert not B % union

    def curvature(f):
        df = r*f.derivative()
        return (r*df.derivative()*f-df**2)/f**2

    if A.degree():
        motion = (A/B)*curvature(A)/curvature(B)
        pole = motion.denominator()
        while pole.gcd(union).degree():
            pole = pole // pole.gcd(union)
        assert pole.degree() > pole.valuation()
    else:
        assert M == delta+2


def last_face(labels, i, order):
    """Nonzero specialization of the proper face directly in the determinant."""
    i, j, k, l = indices(i)
    K = CyclotomicField(order)
    R = PolynomialRing(K, "e")
    vals = [R(0)]*4
    vals[i], vals[j], vals[k], vals[l] = R(K.gen()), R(0), R(3), R(5)
    assert determinant_jet(labels, vals, (0,)*4, 0)


def main():
    for p in (2, 4):
        for P in (3, 4):
            for q in (2, 4):
                spectator((p, P, q, 2))
    print("8 shared-sign spectator identities", flush=True)
    moving_cases = [
        ((2, 3, 2, 2), 0, 2), ((3, 4, 2, 2), 1, 2),
        ((5, 4, 3, 2), 1, 2), ((2, 8, 3, 2), 1, 2),
        ((4, 4, 3, 2), 0, 2), ((2, 2, 4, 3), 2, 2),
        ((2, 2, 3, 4), 3, 2), ((3, 4, 3, 2), 0, 3),
        ((2, 3, 2, 2), 1, 3), ((2, 3, 3, 2), 1, 3),
        ((2, 3, 12, 2), 2, 3), ((2, 2, 3, 2), 2, 3),
        ((2, 2, 4, 3), 3, 3),
    ]
    for args in moving_cases:
        moving(*args)
    print(len(moving_cases), "single-bond moving-factor checks", flush=True)
    scale_cases = [
        ((2, 2, 3, 2), 1, 2), ((4, 2, 3, 2), 1, 2),
        ((3, 3, 2, 2), 1, 3), ((6, 3, 2, 2), 1, 3),
        ((2, 2, 3, 6), 2, 3), ((2, 3, 4, 4), 2, 4),
    ]
    for args in scale_cases:
        scales(*args)
    print(len(scale_cases), "full F4 Hessian comparisons at both scales", flush=True)
    signed_cases = [
        ((2, 2, 2, 3), 1, 4), ((6, 6, 3, 2), 1, 3),
        ((4, 4, 4, 3), 1, 4), ((4, 4, 4, 3), 1, 8),
        ((2, 3, 3, 3), 2, 3), ((2, 3, 6, 6), 2, 3),
        ((3, 2, 4, 4), 2, 4), ((3, 5, 5, 5), 2, 5),
    ]
    for args in signed_cases:
        signed_rows(*args)
    print(len(signed_cases), "signed-row and pole comparisons", flush=True)
    last_face((2, 2, 2, 3), 1, 2)
    last_face((2, 3, 3, 3), 2, 3)
    print("2 last-face evaluations", flush=True)


if __name__ == "__main__":
    main()
