"""Independent exact checks on the three-box counts and odd hook balance."""
from math import comb, gcd
from sage.all import GF, QQ, PolynomialRing, prod


def c(l):
    return comb(l,(l-1)//2)


def type_a_degree(n):
    return n*3**(n-1)-sum(comb(n,l)*c(l)*min(n,3*(n-l)) for l in range(1,n,2))


def signed_degree(n,e):
    def extra(l):
        p = n-l
        return 2**(l+1)*comb(p,p//2) if not e and p%2==0 else 0
    return 6**n-sum(comb(n,l)*c(l)*(2**n+extra(l)) for l in range(1,n+1,2))


def finite_count(n,e):
    # Exact dimension of an actual residue fiber. For signed types the
    # nonzero targets recover t_i uniquely from x_i by the two-term inverse.
    K = GF(32003)
    R = PolynomialRing(K,["x%d"%i for i in range(n)])
    x = R.gens()
    y = list(map(K,[3,7,29,73,103,211][:n]))
    if e is None:
        f = [v*(sum(x)**2-v*v)-u for v,u in zip(x,y)]
        equations = [v-f[-1] for v in f[:-1]]+[prod(x)-1]
        expected = type_a_degree(n)
    else:
        equations = [(v*v-4)*((sum(x)+e)**2-v*v)**2-u*u for v,u in zip(x,y)]
        expected = signed_degree(n,e)
    I = R.ideal(equations)
    assert I.vector_space_dimension()==expected
    print("Residue fiber dimension",n,e,expected,flush=True)


def expansions():
    R = PolynomialRing(QQ,names="t,e,s,b,c")
    t,e,s,b,c = R.gens()

    def reduced(f):
        # Mod out the sign squares and truncate t at degree 7.
        return sum(v*t**i*e**(j%2)*s**(k%2)*b**(l%2)*c**m
                   for (i,j,k,l,m),v in f.dict().items() if i<7)

    v = e-c*t/2-3*e*c**2*t**2/8
    assert not any(r[0]<3 for r in reduced(v-v**3-c*t).dict())
    v = e-s*c*t**3*(1+2*t**2)/2-3*e*c**2*t**6/8
    # Leading large-vector branch y = s*v*sqrt(1-4*t^2/v^2)/t.
    ratio = e-(v-e)
    sqrt1 = 1-2*t**2*ratio**2-2*t**4*ratio**4
    assert reduced(s*v*sqrt1*(1-v*v)-c*t**3)==0
    v = 2*b*t+b*c**2*t**5/4
    # The correction is verified one order farther than needed for the sum.
    assert reduced((v*v-4*t*t)*(1-v*v)**2-c**2*t**6)==0
    print("Active and finite-coordinate inverse expansions passed.")


def balance():
    R = PolynomialRing(QQ,names="u,b,L,M,g,d")
    u,b,L,M,g,d = R.gens()
    n = L+M
    v = (n-b)*((L+u)*g+(M+u-1)*d)-(n+u-1)*((L-b+1)*g+(M-b)*d)
    assert v==(u+b-1)*((M-1)*g+L*d)
    # Compare the two signed coefficient recurrences to explicit sums
    # before imposing the critical equations.
    for l in range(1,5):
        for m in range(2,7):
            def h(j):
                return sum(comb(l+i,i)*comb(m+j-i-1,j-i)*g**i*d**(j-i)
                           for i in range(j+1))
            def e(j):
                return sum(comb(l,i)*comb(m-1,j-i)*g**i*d**(j-i)
                           for i in range(j+1))
            for j in range(1,8):
                assert j*h(j)==((l+j)*g+(m+j-1)*d)*h(j-1)-(l+m+j-1)*g*d*h(j-2)
                assert j*e(j)==((l-j+1)*g+(m-j)*d)*e(j-1)+(l+m-j+1)*g*d*e(j-2)
    print("D balance identity and recurrence checks passed.")


def totals():
    for n in range(3,151):
        odd = False
        d = gcd(n,3)
        assert type_a_degree(n)%d==0
        for l in range(1,n+1,2):
            p = n-l
            if p%2==0:
                odd ^= bool(c(l)*comb(p,p//2)%2)
        assert odd==((n&(n+1))==0)
    print("Signed parity and central divisibility checks passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    expansions()
    balance()
    totals()
    for n in range(3,7):
        finite_count(n,None)
    for n in (3,4):
        for e in (0,1):
            finite_count(n,e)
