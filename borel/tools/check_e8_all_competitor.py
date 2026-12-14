"""E8_ALL_COMPETITOR_JETS.md. Run with sage -python.

Reconstruct the restricted E8 invariant harmonic spaces over QQ.
Exclude repeated homogeneous factors by necessary projective
conditions. Their reductions at a single good prime are enough.
"""

from functools import lru_cache
from itertools import combinations_with_replacement
from random import Random

from sage.all import (GF, QQ, ZZ, Partitions, PolynomialRing, TermOrder,
                      binomial, factorial, gcd, lcm, matrix, prod)


WEIGHTS = (2, 4, 6, 8, 10, 6)
R = PolynomialRing(QQ, 'a,b,c,d,e,h',
                   order=TermOrder('wdegrevlex', WEIGHTS))
a, b, c, d, e, h = R.gens()
VARS = R.gens()
ORDER = (a, b, c, h, d, e)
I = [1, a, b, c, d, e, h**2]
P = 32003
K = GF(P)
DEGREES = (2, 8, 12, 14, 18, 20, 24, 30)


def power_sums():
    """Power sums of the six squared variables."""
    p = [6]
    for m in range(1, 16):
        z = sum((-1)**(j+1)*I[j]*p[m-j] for j in range(1, min(6, m-1)+1))
        if m <= 6:
            z += (-1)**(m+1)*m*I[m]
        p.append(z)
    return p


POWER = power_sums()


def root_moments():
    """Restrict sum (alpha.x)^(2m) to x=(z,0,0), for the 240 E8 roots."""
    q = [8]+POWER[1:]
    # product of six cosh series by logarithmic derivatives
    coeff = [QQ(1)/factorial(2*m) for m in range(16)]
    logder, half = [0], [1]
    for m in range(1, 16):
        logder.append(m*coeff[m]-sum(logder[j]*coeff[m-j] for j in range(1, m)))
        half.append(sum(logder[j]*q[j]*half[m-j] for j in range(1, m+1))/m)
    answer = []
    for degree in DEGREES:
        m = degree//2
        pairs = 2*sum(binomial(2*m, 2*j)*(q[j]*q[m-j]-q[m])
                      for j in range(m+1))
        signs = QQ(2)**(7-2*m)*factorial(2*m)*half[m]
        answer.append(R(pairs+signs))
    return answer


J = R.ideal(root_moments())


def quotient():
    assert J.dimension() == 0
    leading = [tuple(f.lm().exponents()[0]) for f in J.groebner_basis()]
    standard = [(0,)*6]
    for m in standard:
        for j in range(6):
            v = m[:j]+(m[j]+1,)+m[j+1:]
            if any(all(u >= w for u, w in zip(v, t)) for t in leading):
                continue
            if v not in standard:
                standard.append(v)
    return [sum(i*j for i, j in zip(m, WEIGHTS)) for m in standard]


@lru_cache(None)
def complete(n):
    if n <= 0:
        return R(int(n == 0))
    return sum((-1)**(j+1)*I[j]*complete(n-j) for j in range(1, min(n, 6)+1))


@lru_cache(None)
def schur(lam):
    if not lam:
        return R(1)
    return matrix(R, len(lam), lambda i, j: complete(lam[i]-i+j)).det()


def normalize(v):
    z = v*lcm([x.denominator() for x in v.coefficients()])
    return R(z/gcd(z.coefficients()))


@lru_cache(None)
def harmonics(degree):
    """Duals to standard monomials after multiplying by the D6 alternant."""
    out = {}
    for eps in range(2):
        if degree < 6*eps:
            continue
        for part in Partitions((degree-6*eps)//2, max_length=6):
            lam = tuple(part)
            s = schur(lam)*h**eps
            n = prod(factorial(2*(j+5-i)+eps)
                     for i, j in enumerate(lam+(0,)*(6-len(lam))))
            for m, u in J.reduce(s).dict().items():
                out[m] = out.get(m, 0)+(u/n)*s
    return [normalize(v) for v in out.values()]


def pair(i, j):
    """Scalar products of gradients of the six invariant generators."""
    if j < i:
        return pair(j, i)
    if i == 5:
        return e
    if j == 5:
        return 2*h*(6-i)*I[i]
    return 4*sum((-1)**(k+l)*POWER[k+l+1]*I[i-k]*I[j-l]
                 for k in range(i+1) for l in range(j+1))


C = matrix(R, 6, lambda i, j: pair(int(i), int(j)))


def inner(u, v):
    return (matrix(R, [u.gradient()])*C*matrix(R, [v.gradient()]).transpose())[0, 0]


@lru_cache(None)
def family(l):
    H, Q = harmonics(l), harmonics(2*l-2)
    pairs = combinations_with_replacement(range(len(H)), 2)
    F = Q+[(2-int(i == j))*inner(H[i], H[j]) for i, j in pairs]
    return [f.dict() for f in F]


def core(F, v):
    """Kill coefficients with too little weight in the variables through v."""
    low = ORDER[:ORDER.index(v)+1]
    ii = [VARS.index(t) for t in low]
    threshold = 2*WEIGHTS[VARS.index(v)]
    terms = sorted(m for m in set().union(*map(set, F))
                   if sum(WEIGHTS[i]*m[i] for i in ii) < threshold)
    mat = matrix(K, len(terms), len(F), lambda i, j: F[j].get(terms[i], 0))
    return mat.right_kernel().basis_matrix()


def equations(l, v, F, M):
    """Coefficients in v after the linear conditions and reduction."""
    T = PolynomialRing(K, M.nrows(), 'x')
    y = matrix(T, [T.gens()])*M.change_ring(T)
    k, j = len(harmonics(l)), len(harmonics(2*l-2))
    H = matrix(T, k, k)
    pairs = list(combinations_with_replacement(range(k), 2))
    for i, (s, t) in enumerate(pairs):
        H[s, t] = H[t, s] = y[0, j+i]
    rank = H.minors(2) if k >= 2 else []
    s = VARS.index(v)
    coeffs = {}
    for m in set().union(*map(set, F)):
        row = M*matrix(K, len(F), 1, lambda i, _: F[i].get(m, 0))
        if not row:
            continue
        vals = T.zero()
        for t in range(T.ngens()):
            vals += T.gens()[t]*K(row[t, 0])
        coeffs.setdefault(m[s], {})[tuple(m[:s])+tuple(m[s+1:])] = vals
    if (l, v) == (16, e):
        assert M.is_one() and (j, k) == (1, 5)
        W = PolynomialRing(K, 'q,t0,t1,t2,t3,t4',
                           order=TermOrder('wdegrevlex', (2, 1, 1, 1, 1, 1)))
        q, *t = W.gens()
        sub = T.hom([q]+[t[i]*t[r] for i, r in pairs], W)
        coeffs = {k: {m: sub(f) for m, f in row.items()}
                  for k, row in coeffs.items()}
        return W, coeffs, []
    return T, coeffs, rank


def discriminants(T, rows, count):
    """Specializations give necessary homogeneous equations only."""
    assert max(rows) in (2, 3)
    rng = Random(12345)
    out = []
    for _ in range(count):
        x = [K(rng.randrange(P)) for _ in range(5)]
        u, v, w, r = [sum((f*prod(y**e for y, e in zip(x, m))
                          for m, f in rows.get(k, {}).items()), T.zero())
                      for k in range(4)]
        if max(rows) == 2:
            out.append(v*v-4*u*w)
        else:
            out.append(18*r*w*v*u-4*w**3*u+w*w*v*v-4*r*v**3-27*r*r*u*u)
    return out


def main():
    degrees = quotient()
    assert len(degrees) == 42 and max(degrees) == 38
    assert [degrees.count(i) for i in range(0, 40, 2)] == [
        1, 0, 1, 2, 1, 3, 3, 2, 5, 3, 3, 5, 2, 3, 3, 1, 2, 1, 0, 1]
    print('E8 restricted relative harmonics verified: dimension 42, top 38.')
    for l in range(4, 22, 2):
        assert len(harmonics(l)) == degrees.count(l)
        assert len(harmonics(2*l-2)) == degrees.count(2*l-2)
        F = family(l)
        terms = sorted(set().union(*map(set, F)))
        assert matrix(K, len(terms), len(F),
                      lambda i, j: F[j].get(terms[i], 0)).rank() == len(F)
        for v in ORDER:
            M = core(F, v)
            if not M.nrows():
                continue
            T, coeffs, rank = equations(l, v, F, M)
            if not coeffs or max(coeffs) < 2 or T.ideal(rank).dimension() == 0:
                continue
            n = 240 if l in (16, 18) and v == e else 16
            conditions = rank+discriminants(T, coeffs, n)
            test = T.ideal(conditions)
            if l in (16, 18) and v == e:
                # For cubic discriminants a drop to degree one is
                # automatic. Verify that degree >=2 is impossible.
                for row in (coeffs[2], coeffs[3]):
                    assert all(f**5 in test for f in row.values())
            else:
                assert test.dimension() == 0
        print('Degree', l, 'excluded.', flush=True)


if __name__ == '__main__':
    main()
