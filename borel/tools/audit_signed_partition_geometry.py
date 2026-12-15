"""Direct Weyl check for the stable signed moment argument. Use sage -python.

No stable restriction, skew-Schur identity or hook-theorem code is used.
The checks are finite controls. The proofs over C are in the note.
"""
from functools import lru_cache
from sage.all import GF, Partitions, PolynomialRing, matrix, prod

K = GF(1000003)


def inner(part):
    return tuple(a-1 for a in part[1:] if a>1)


def core(part):
    # Slide each beta number down its runner of the two-runner abacus.
    L = len(part)
    beads = [a+L-i-1 for i,a in enumerate(part)]
    even = sum(b%2==0 for b in beads)
    packed = sorted([2*i for i in range(even)]+[2*i+1 for i in range(L-even)],reverse=True)
    return tuple(a-L+i+1 for i,a in enumerate(packed) if a>L-i-1)


def characters(kind,n,k):
    """Weyl alternant divided by its monic Vandermonde denominator.

    Keep only the top k diagonals. Reduction by a monic polynomial
    with roots x_i uses just the first k coefficients computed from
    the moments. Lower diagonals cannot return to the retained bands.
    """
    R = PolynomialRing(K,names=["c%d"%j for j in range(1,k+1)])
    c = R.gens()
    # f(X) = X^n exp(-sum c_j/X^j)
    f = [R.one()]
    for j in range(1,k+1):
        f.append(-sum(i*c[i-1]*f[j-i] for i in range(1,j+1))*K(j)**(-1))

    # Laurent expansion from the highest term for each monic Weyl column.
    p = [[1]+[0]*k,[1,int(kind=="B")]+[0]*(k-1)]
    for j in range(2,n+k+1):
        q = p[-1].copy()
        for i in range(2,k+1):
            q[i] -= (2 if kind=="D" and j==2 else 1)*p[-2][i-2]
        p.append(q)

    @lru_cache(None)
    def column(m,last):
        # Remainder on rows P_(n-1),...,P_last of P_m mod f.
        assert m-last<=k
        if m<n:
            return [R(int(j==m)) for j in range(n-1,last-1,-1)]
        v = list(map(R,p[m][:m-last+1]))
        result = []
        for i in range(m-last+1):
            basis = f if m-i>=n else p[m-i]
            z = v[i]
            if m-i<n:
                result.append(z)
            for j in range(1,len(v)-i):
                v[i+j] -= z*basis[j]
        return result

    @lru_cache(None)
    def chi(part):
        if not part:
            return R.one()
        mat = [column(n-i-1+a,n-len(part)) for i,a in enumerate(part)]
        return matrix(R,mat).det()

    return R,chi


def check(kind,n,part,R,chi):
    k = sum(part)
    d = part[0]+len(part)-1
    rho = inner(part)
    assert rho and n>4*d
    h = chi(part)
    c = R.gens()
    deriv = [h.derivative(v) for v in c]
    assert all(not a for a in deriv[d:])
    assert deriv[d-1]==(-1)**(len(part)-1)*chi(rho)
    assert h.monomial_coefficient(c[0]**k)
    staircase = (part==core(part))
    D = (k-sum(core(part)))//2
    assert max(sum(tuple(e)[1::2]) for e in h.dict())==D
    # Coefficient of the highest even-variable power by derivative
    # removes dominoes and leaves the actual character of the core.
    a = h
    for i in range(D):
        a = a.derivative(c[1])
    b = chi(core(part))
    assert a and a*b.lc()==b*a.lc()
    plus = sum(q*2**j for j,q in enumerate(deriv))
    minus = sum(q*(-2)**j for j,q in enumerate(deriv))
    assert (plus==minus)==staircase
    if staircase:
        assert all(not q for q in deriv[1::2])
    if kind=="B":
        assert chi(rho)(*[(v if i%2 else -v) for i,v in enumerate(c)])**2!=chi(rho)**2

    # Check the generic root conclusions at actual moments over a good
    # finite field. Retry parameters only if they meet an exceptional locus.
    P = PolynomialRing(K,"X")
    X = P.gen()
    for seed in range(1,10):
        point = [K((j+2)**(seed+4)+seed*37*j+19) for j in range(k)]
        Q = sum(q(*point)*X**j for j,q in enumerate(deriv))
        T = X*Q+(X*X-4)*Q.derivative()
        if T.degree()!=d or T(2)*T(-2)==0 or Q.gcd(T)!=1 or T.gcd(T.derivative())!=1:
            continue
        variations = [sum(q.derivative(c[i])(*point)*X**j for j,q in enumerate(deriv))
                      for i in range(d)]
        common = T
        for v in variations:
            common = common.gcd(v)
        if common.degree()>0:
            continue
        Y = (X*X-4)*Q**2
        values = P.lagrange_polynomial([(K(i),T.resultant(Y-i)) for i in range(d+1)])
        excess = values.gcd(values.derivative()).degree()
        if values.degree()==d and excess==(d//2 if staircase else 0):
            return
    raise AssertionError((kind,n,part))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for kind in "BCD":
        count = 0
        for k in range(4,11):
            n = 4*k+1
            R,chi = characters(kind,n,k)
            for part in Partitions(k):
                part = tuple(map(int,part))
                if inner(part):
                    check(kind,n,part,R,chi)
                    count += 1
        print(kind,count,"nonhook Weyl and moment tests passed.",flush=True)
