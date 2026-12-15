"""Independent F4 controls. Run sage -python tools/audit_f4_mixed_fresh.py.

Demazure operators compute the full characters over Z before any specialization.
The small jets below test the actual four-dimensional Jacobian over F_3061.
They are sample tests, separate from the all-label proofs. The divisor-degree
test at the end is exhaustive given the edge bounds.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import prod

from sage.all import CartanMatrix, GF, PolynomialRing, ZZ, identity_matrix, matrix, vector

if not __debug__:
    raise RuntimeError("Enable assertions")

NODES = tuple(range(4))
C = matrix(ZZ, CartanMatrix(["F", 4]))
INV = matrix(ZZ, C.inverse())
GRAM = matrix.diagonal(ZZ, [2, 2, 1, 1]) * C
assert GRAM.is_symmetric()
WORD = NODES * 6
REFL = []
for i in NODES:
    op = identity_matrix(ZZ, 4)
    op[i, :] -= C[i, :]
    REFL.append(op)
assert prod(REFL[i] for i in WORD) == -identity_matrix(ZZ, 4)


def positive_roots():
    seen = set()
    todo = list(identity_matrix(ZZ, 4).rows())
    while todo:
        v = todo.pop()
        if tuple(v) in seen:
            continue
        seen.add(tuple(v))
        todo.extend(op * v for op in REFL)
    return [vector(ZZ, v) for v in seen if min(v) >= 0]


ROOTS = positive_roots()
SHORT = [r for r in ROOTS if r * GRAM * r == 2]
assert len(ROOTS) == len(WORD) == 24 and len(SHORT) == 12
assert sum(SHORT) == INV * vector([0, 0, 2, 2])


def heights(labels):
    return tuple(map(int, INV * vector(ZZ, labels)))


@lru_cache(maxsize=2)
def character(labels):
    """Use simple root coordinates throughout. Return deficit -> multiplicity."""
    top = heights(labels)
    values = {top: 1}
    for i in WORD:
        row = list(map(int, C.row(i)))
        result = defaultdict(int)
        for mu, count in values.items():
            h = sum(x * y for x, y in zip(mu, row))
            if h >= 0:
                string = range(mu[i] - h, mu[i] + 1)
            else:
                string = range(mu[i] + 1, mu[i] - h)
                count = -count
            for t in string:
                result[mu[:i] + (t,) + mu[i + 1:]] += count
        values = {mu: n for mu, n in result.items() if n}
    assert min(values.values()) == 1
    assert values[top] == 1 and values[tuple(-i for i in top)] == 1
    rho = sum(ROOTS) / 2
    assert sum(values.values()) == prod(
        ((rho + vector(top)) * GRAM * r) / (rho * GRAM * r) for r in ROOTS
    )
    return {tuple(a - b for a, b in zip(top, mu)): n for mu, n in values.items()}


F = GF(3061)
YZ = PolynomialRing(F, names=("Y", "Z"))
Y, Z = YZ.gens()
E = PolynomialRing(YZ, "e")
e = E.gen()


def zeta(n):
    assert (F.order() - 1) % n == 0
    return F.multiplicative_generator() ** ((F.order() - 1) // n)


def string(n, x):
    return sum(x**i for i in range(n + 1))


@lru_cache(maxsize=1)
def layers(d, cost, k):
    return [(r, n) for r, n in character(d).items()
            if sum(i * j for i, j in zip(r, cost)) <= k]


def jet(d, x, k, scalar=False):
    """Substitute into normalized character or raw Hessian after log derivatives."""
    a = heights(d)
    xx = [E(v) for v in x]
    cost = tuple(int(v.valuation()) if v else k + 1 for v in xx)
    powers = [[E.one()] for _ in NODES]
    f, mat = E.zero(), matrix(E, 4, 4)
    for r, n in layers(d, cost, k):
        term = E(n)
        for j, m in enumerate(r):
            while len(powers[j]) <= m:
                powers[j].append((powers[j][-1] * xx[j]).truncate(k + 1))
            term = (term * powers[j][m]).truncate(k + 1)
        if scalar:
            f += term
        else:
            for j in NODES:
                for l in range(j + 1):
                    mat[j, l] += (r[j] - a[j]) * (r[l] - a[l]) * term
    if scalar:
        return f
    for j in NODES:
        for l in range(j):
            mat[l, j] = mat[j, l]
    return mat.det().truncate(k + 1)


def chain(h, points):
    """Chain order p,i,q,r in the edge proof."""
    return tuple(points if h == 1 else points[::-1])


def check_crossing():
    # The full determinant, not a projection onto the kernel, at T=0.
    for l, m in product((1, 2), repeat=2):
        d = (l, 0, m, 0)
        a, _, b, _ = heights(d)
        for u in (zeta(4), -zeta(4)):
            v = F(7)
            c = v + 1 / v
            J = jet(d, (u * Y * e, u**-2, u * v * e, v**-2), 4)
            assert J.valuation() == 4
            R = PolynomialRing(F, "p")
            p = R.gen()
            Q = b**2 * c * p**2 + (b**2 * c**2 - 4*b*(b+2*a)) * p + 4*a*a*c
            assert Q.is_squarefree()
            remainder = R(J[4](p, 0)) % Q
            assert remainder[0] == (c**2 - 4) * a*a * (4 + 4*(l > 1) - 3*(m == 1))
            assert remainder[0]
    print("13 crossing, eight raw order-four determinants", flush=True)


def check_curvature():
    # d_i=2 gives W/x=x^2+4x+1. Place the transverse adjugate
    # contraction at a zero, so the deformed J_3 must be independent of Y.
    xi = -2 + F(3).sqrt()
    assert xi**2 + 4*xi + 1 == 0
    count = 0
    for name in ("12", "34", "13", "24", "14", "124", "134"):
        active = {int(t) - 1 for t in name}
        for i in sorted(active):
            d = tuple(2 if j == i else int(j in active) for j in NODES)
            a = heights(d)
            paid = sorted(j for j in NODES if j != i and (j in active or C[i, j]))
            x = [F.one() for _ in NODES]
            x[i] = xi * (1 + e * Y)
            if len(paid) == 1:
                # Use the symmetric-direction zero of the A2 angular Hessian.
                t = PolynomialRing(F, "t").gen()
                k = 2 if i == 0 else 1
                g = t**3 + 2 if k == 1 else 12*t**6 + 2*t**3 + 16
                u = g.roots()[0][0]
                x = chain(3 - k, (x[i], e*u**k, 1, u**-3))
            else:
                coeff = {}
                for j in paid:
                    h = -int(C[i, j])
                    L = string(h, xi)
                    if j not in active:
                        L -= string(2 + h, xi) / string(2, xi)
                    size = sum(r[i] == 0 and r[j] == 1 and sum(r[t] for t in paid) == 1
                               for r in ROOTS)
                    assert L * size
                    coeff[j] = F(a[j]**2) / (L * size)
                for j in paid[:-1]:
                    x[j] = (j + 2) * e
                x[paid[-1]] = -e * coeff[paid[-1]] / sum(
                    coeff[j] / (j + 2) for j in paid[:-1])
            J = jet(d, x, 3)
            assert J.valuation() == 3 and J[3].is_constant(), (name, i, J)
            count += 1
    assert count == 16
    print("All 16 curvature obstruction tests", flush=True)


def check_lower():
    for h, v in product((1, 2), (3, 4, 5)):
        d = chain(h, (1, v, 0, 0))
        _, _, aq, _ = chain(h, heights(d))
        z, t = zeta(4), zeta(v)
        J = jet(d, chain(h, (Y*e, t*(1+e*Z), e*z, z**-2)), 3)
        H = -v*(v+2)*t / (1-t)**2
        T1 = -v*t / (1-t)
        expected = aq**2 * (1+t) * (
            2*H*t*(h-1)*string(2, t) + T1**2 * string(h-1, t)**2)
        assert expected and J == Y * expected * e**3, (h, v, J)
    print("Six lower-string order-three determinants", flush=True)


def moment2(terms):
    """Sum the symmetric second moments for two chosen log directions."""
    return matrix(YZ, 2, 2, lambda i, j: sum(c * r[i] * r[j] for c, r in terms))


def a2_terms(k, u, v, schur=False):
    return [
        ((sum(t > 0 for t in (i, j, l)) - 1 if schur else 1)
         * u**(i-l) * v**(j-l), (i-l, j-l))
        for i in range(k+1) for j in range(k-i+1) for l in [k-i-j]
    ]


def check_upper():
    # Immediate and delayed zeros. Include the angular poles for both A2 strings.
    count = 0
    for h, v, w in product((1, 2), (1, 2), (0, 1)):
        k = 2 // h
        d = chain(h, (2, v, 0, w))
        _, b, _, c = chain(h, heights(d))
        t = zeta(3)
        beta = -3 / (1-t)
        delayed = v == 2
        s = v + 1 + h*delayed
        gamma = (1 if delayed else -1) * string(2 + s, t)
        assert gamma
        x = t*(1+Y*e**(s-1))
        for pole in range(1 if w else 2):
            if w:
                u, r = F(7), F(b) / c
                xx = (x, u**k*e, u**-2, e*u*Z)
                L = moment2([((1+t)*u**j, (1, j)) for j in range(-k, k+1, 2)] +
                            [(Z*u**j, (-r, j)) for j in (-1, 1)])
                m = k*(v+1)
                M = moment2([(u**j, (s, j)) for j in range(-m, m+1, 2)])
                scale = 4*r*r
            else:
                u, v0 = F(5), F(7)
                if pole:
                    g = PolynomialRing(F, "g").gen()
                    u = v0 = (g**3 + (2 if k == 1 else 1/F(4))).roots()[0][0]
                xx = (x, u**k*e, v0/u, 1/(u*v0*v0))
                L = (1+t)*moment2(a2_terms(k, u, v0))
                M = moment2(a2_terms(k*s, u, v0, delayed))
                scale = F(9)
            J = jet(d, chain(h, xx), 2*s)
            predicted = (-b**2 * beta**2 / scale) * (beta*Y*L + gamma*M).det()
            assert J == predicted*e**(2*s), (d, pole, J, predicted)
            assert J[2*s].degree(Y) == 2-pole
            count += 1
    print(count, "upper-string determinants including the four A2 trace poles", flush=True)


def face(d, x, y, extra=None):
    """Return the selected face or a specified first transverse coefficient."""
    return YZ({(r[x], r[y]): n for r, n in character(d).items()
               if all(r[i] == int(i == extra) for i in NODES if i not in (x, y))})


def dx(f):
    return Y * f.derivative(Y)


def dy(f):
    return Z * f.derivative(Z)


def test_middle_point(d, h, f, G, Lq, Lr):
    """At a smooth point of G kill the coefficient of the normal displacement."""
    ap, ai, aq, ar = chain(h, heights(d))
    D = PolynomialRing(F, "x")
    for y in map(F, range(2, 25)):
        for x, m in D(G(D.gen(), y)).roots():
            t, q, r = [g(x, y) for g in (f, Lq, Lr)]
            xx = (f*dx(dx(f))-dx(f)**2)(x, y)
            if m > 1 or not x*t*q*r*xx:
                continue
            u = -(f*dx(dy(f))-dx(f)*dy(f))(x, y) / xx
            def v_log(g):
                return (dy(g) + u*dx(g))(x, y) / g(x, y)
            delta = ((1 - aq - ar) * v_log(f) - ap - u*ai
                     + aq*v_log(Lq) + ar*v_log(Lr))
            if not delta:
                continue
            b = -ar**2*q / (aq**2*r)
            J = jet(d, chain(h, (y, x*(1+e*Y), e, b*e)), 2)
            assert J == xx * delta**2 * q * r * b * e**2, (d, J)
            return
    raise RuntimeError("Need another smooth point")


def check_middle():
    v = 2
    for h, u in product((1, 2), (1, 2, 3)):
        d = chain(h, (u, v, 0, 1))
        p, i, q, r = chain(h, NODES)
        f, Lq, Lr = [face(d, i, p, j) for j in (None, q, r)]
        assert Lr == f
        M = matrix(YZ, [[f, dx(f), dy(f)], [dx(f), dx(dx(f)), dx(dy(f))],
                        [dy(f), dx(dy(f)), dy(dy(f))]])
        G, rem = M.det().quo_rem(Y*Z)
        assert not rem
        t, n = zeta(v+1), u+1
        B, slope = dx(f)(t, 0), dx(G)(t, 0)
        assert not f(t, 0) and not G(t, 0) and Lq(t, 0) and B and slope
        if t**n == 1:
            assert not f(t, Z) and not G(t, Z)
            assert not f(Y, t)
            continue
        # Lift the actual G=0 germ in x, with y=e.
        x = E(t)
        for j in range(1, n+1):
            x -= (t/slope) * G(x, e)[j] * e**j
        assert G(x, e).valuation() > n
        ft = f(x, e)
        assert ft.valuation() == n-1
        assert ft[n-1] == n**2 * string(v+n, t) / (1+t)
        # Null direction D_y - H_xy/H_xx D_x. After cancelling f, the
        # numerator of its log(f) derivative vanishes at e=0.
        assert not (f*dx(dy(f)) - dx(f)*dy(f))(t, 0)
        assert not (dx(dx(f))*dy(f) - dx(dy(f))*dx(f))(t, 0)
        test_middle_point(d, h, f, G, Lq, Lr)
    print("Six middle-edge germs and four curvature tests at smooth points", flush=True)


def a2_character(x, y, m, n):
    """Both labels shifted by one."""
    return ((1-x**m) - y**n*(1-x**(m+n)) + x**m*y**(m+n)*(1-x**n)) / (
        (1-x)*(1-y)*(1-x*y))


def isolated_point(f, k, s, w):
    D = PolynomialRing(F, "x")
    for y in map(F, range(2, 25)):
        for x, m in D(f(D.gen(), y)).roots():
            if m != 1 or not x or x == 1 or x*y == 1:
                continue
            B = dx(f)(x, y)
            slope = -dy(f)(x, y) / B
            second = -(dy(dy(f)) + 2*slope*dx(dy(f)) + slope**2*dx(dx(f)))(x, y) / B
            c = a2_character(x, y, w+1, k*s+1) / B
            L = sum(y**i * string(i, x) for i in range(k+1))
            if c * second * L:
                return x, y, B, second, c, L
    raise RuntimeError("Need another isolated point")


def check_isolated():
    for h, (u, v, w) in product((1, 2), ((1, 1, 1), (1, 2, 2), (2, 3, 1))):
        d = chain(h, (u, v, 0, w))
        ap, ai, _, _ = chain(h, heights(d))
        p, i, q, r = chain(h, NODES)
        f = face(d, r, q)
        k, s = 2 // h, v+1
        x0, y, B, second, c, L = isolated_point(f, k, s, w)
        # Recover x by exact order-by-order implicit inversion of the full f.
        # At I=e, P=eY impose f=e^(s-1) Z, retaining formal Y and Z.
        x = E(x0)
        for j in range(1, s+1):
            fx = jet(d, chain(h, (e*Y, e, y, x)), s, scalar=True)
            x -= (x0/B) * (fx - Z*e**(s-1))[j] * e**j
        assert jet(d, chain(h, (e*Y, e, y, x)), s, scalar=True) == Z*e**(s-1)
        J = jet(d, chain(h, (e*Y, e, y, x)), s)
        expected = B**3 * second * (-B*c*s**2*ap**2 + Z*(ap**2*L + ai**2*Y))
        assert J == e**s * expected, (d, J, expected)
        assert J[s](-ap**2 * L / ai**2, Z).is_constant()
        assert J[s](-ap**2 * L / ai**2, Z)
    print("Six isolated-end order-s determinants at s=2,3,4", flush=True)


ZERO = (0, 0, 0, 0)
FORCED = (0, 0, 2, 2)


def exceptions():
    """Enumerate by height at node 1. The cap is strict."""
    extra = defaultdict(set)
    for h, isolated in product((1, 2), (False, True)):
        cap = chain(h, (2, 2, 0, 0) if isolated else (4, 3, 0, 0))
        bound = heights(cap)[0]
        ranges = [range(1, 1+(bound-1)//int(INV[0, j])) for j in NODES]
        ranges[chain(h, NODES)[2]] = [0]
        if not isolated:
            ranges[chain(h, NODES)[3]] = [0]
        for d in product(*ranges):
            a = heights(d)
            if a[0] >= bound:
                continue
            u, v, _, _ = chain(h, d)
            left = (0 if isolated else 2) + 2*(u % 2)
            right = (h if v % 2 else 1) if isolated else (2*(h-1) if v % 2 else h+1)
            b = FORCED if d[2] % 2 and d[3] % 2 else ZERO
            for j, l in product(range(left+1), range(right+1)):
                ell = chain(h, (j, l, 0, 0))
                if any(ei < bi for ei, bi in zip(ell, b)):
                    continue
                t = heights(ell)
                if t[0] <= a[0] or t[3] <= a[3]:
                    continue
                candidates = extra[d, b]
                if ell != b:
                    candidates.add(tuple(ei-bi for ei, bi in zip(ell, b)))
    return extra


def specialized(d, b, units):
    """Build the raw determinant modulo 3061 from the untruncated character."""
    p = int(F.order())
    a = heights(d)
    assert max(a) < p and all(c % p for c in units)
    U = PolynomialRing(F, "t")
    t = U.gen()
    coeff = {(i, j): [0]*(2*sum(a)+1) for i in NODES for j in range(i+1)}
    powers = [[pow(c, i, p) for i in range(2*h+1)] for c, h in zip(units, a)]
    for r, m in character(d).items():
        degree = sum(r)
        mu = tuple(i-j for i, j in zip(a, r))
        scale = m * prod(powers[i][r[i]] for i in NODES) % p
        for (i, j), array in coeff.items():
            array[degree] += scale * mu[i] * mu[j]
    J = matrix(U, 4, 4, lambda i, j: U(coeff[max(i, j), min(i, j)])).det()
    assert J
    if b != ZERO:
        for beta in SHORT:
            scalar = prod(F(c)**v for c, v in zip(units, beta))
            J, rem = J.quo_rem((1+scalar*t**sum(beta))**2)
            assert not rem
    return J.shift(-J.valuation())


def divisor_pairs(f, bound):
    """Reachable (degree, leading / constant) pairs. Respect multiplicities."""
    pairs = {(0, F.one())}
    factors = f.factor()
    assert factors.value() == f
    for g, m in factors:
        assert g.is_irreducible() and g[0]
        k = g.degree()
        ratio = g.leading_coefficient() / g[0]
        for _ in range(m):
            pairs |= {(d+k, t*ratio) for d, t in pairs if d+k <= bound}
    return pairs


def check_finite():
    cases = exceptions()
    assert len(cases) == 14 and sum(map(len, cases.values())) == 31
    assert [d for (d, b), extra in cases.items() if not extra] == [(1, 0, 1, 1)]
    units = (19, 23, 31, 47)
    degree_only = 0
    print("d, eta, degree, required ratio, available ratios at that degree")
    for (d, b), labels in sorted(cases.items()):
        if not labels:
            continue
        candidates = {eta: (2*sum(heights(eta)),
                            prod(F(c)**(2*v) for c, v in zip(units, heights(eta))))
                      for eta in labels}
        J = specialized(d, b, units)
        options = divisor_pairs(J, max(k for k, _ in candidates.values()))
        for eta, (k, ratio) in sorted(candidates.items()):
            rivals = sorted(t for j, t in options if j == k)
            if rivals:
                degree_only += 1
                print("".join(map(str, d)), "".join(map(str, eta)), k, ratio, rivals, flush=True)
                assert ratio not in rivals
    assert degree_only == 5
    print("31 candidates,", degree_only, "survive degree alone, none survive both", flush=True)


if __name__ == "__main__":
    check_crossing()
    check_curvature()
    check_lower()
    check_upper()
    check_middle()
    check_isolated()
    check_finite()
