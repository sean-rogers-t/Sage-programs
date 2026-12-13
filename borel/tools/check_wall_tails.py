"""Independent algebra tests for the simple-vertex proof.

Symbolic rational identities are checked over Q. Truncated character checks
are controls on the signs and orders, not extrapolations to all labels.
"""
from math import comb
from itertools import product
import sympy as S


def curvature():
    v,n,k,b = S.symbols('v n k b')
    x = (1-n*v)/(v*v-n*v)
    p = S.cancel((x-x*v)/(1-x))
    assert S.cancel(p-(n*v-1)/(v+1)) == 0
    A = (k+1)*b-n+1
    delta = p-b+A*x/(1+x)+(k-1)*b*(p/(n*v-1)-1)
    T = ((k*b-n)*(v+1/v) + b*(n*(1-k)+k+1)+n*n+1)
    assert S.cancel(delta+(v-1)*v*T/((v+1)*(v*v-2*n*v+1))) == 0
    for m in range(3,18):
        z = S.Symbol('z')
        f = sum(z**j for j in range(m))
        D = lambda a: z*S.diff(a,z)
        W = S.cancel((f*D(D(f))-D(f)**2)/z)
        h = S.cancel((f+m)*D(f)-m*f*(f-1))
        assert S.rem(h,W,z) == 0
        assert S.gcd(W,z*D(W)) == 1


def eigen():
    d,n = S.symbols('d n')
    h = d*(d+1)/((d+n)*(d+n-1))
    B = n*(d+1)/(d+n)
    v = ((1-(n-1)/d)*h-1)*(-(n-1)/(B-1))-(n-1)/(d+n)
    assert S.cancel(v-(2*d+n)*(n-1)*(d+n+1)/(d*(d+n)*(d+n-1))) == 0
    for d,n in product(range(2,7),range(2,10)):
        # Compute complete moments by enumerating weak compositions.
        def comps(n,d):
            if d == 1:
                yield (n,)
            else:
                for i in range(n+1):
                    for b in comps(n-i,d-1):
                        yield (i,)+b
        rows = list(comps(n,d))
        a = sum(b[0]*(b[0]-b[1]) for b in rows)
        assert a == comb(d+n,n-1)
        assert sum(b[0]*n for b in rows)*(d+n) == n*(d+1)*a
        t = [S.Integer(1)]*(d-1)+[-S.Rational(1,d-1)]
        val = sum(S.prod(x**j for x,j in zip(t,b))*
                  sum(j/x for x,j in zip(t,b))**2 for b in rows)
        assert val>0 if d>=3 else (val != 0) == (n%2 == 0)


def odd_pair():
    a,L,g,C,D,p,q,e = S.symbols('a L g C D p q e')
    diff = lambda f,j: j*S.diff(f,j)
    for n in range(3,20,2):
        # Compute the perpendicular contraction without differentiated sums.
        h = lambda k: sum(p**i*q**(k-i) for i in range(k+1))
        b = [a-e*L*q,-a+e*L*p]
        num = C*h(n)-e*D*p*q*h(n-1)
        den = L*(p+q)+e*g*(p*p+q*q)
        def Q(f):
            return S.expand(sum(u*v*diff(diff(f,x),y)
                                for x,u in zip([p,q],b)
                                for y,v in zip([p,q],b)))
        N,T = Q(num),Q(den)
        on = {p:1,q:-1}
        R = S.cancel(N.subs(e,0)/T.subs(e,0)).subs(on)
        assert S.simplify(R-C*(n+1)*((n+1)**2-3)/(2*L)) == 0
        assert S.expand(N.coeff(e,1).subs(on)-2*a*L*C*n*(n+1)-a*a*D*(n*n-1)) == 0
        assert S.expand(T.coeff(e,1).subs(on)-8*a*a*g-4*a*L*L) == 0


def alternating():
    # Derive a two-variable transfer using Jacobi-Trudi in the alphabet
    # (1,x,xy) over the cyclotomic coefficient ring. Store polynomials in
    # y as lists of elements of Q[z]/Phi_d, so the substitutions are exact.
    z = S.Symbol('z')
    for order,n,d in [(3,3,6),(4,8,4),(5,5,5),(7,7,14),(8,16,8),(11,11,11)]:
        modulus = S.cyclotomic_poly(order,z)
        red = lambda f: S.rem(f,modulus,z)
        def h(a):
            if a<0:
                return [0]*(d+2)
            return [red(sum(z**j for j in range(i,a+1))) for i in range(d+2)]
        def mul(x,y):
            return [red(sum(x[j]*y[i-j] for j in range(i+1))) for i in range(d+2)]
        def schur(r,s):
            return [red(a-b) for a,b in zip(mul(h(r),h(s)),mul(h(r+1),h(s-1)))]
        r,s = n+d-2,d-1
        f = schur(r,s)
        g = [red(z*(x+y)) for x,y in zip(schur(r-1,s),schur(r,s-1))]
        H = [red(z*z*(x+y)) for x,y in zip(schur(r-2,s),schur(r,s-2))]
        M = [red(x+2*z*z*y) for x,y in zip(H,schur(r-1,s-1))]
        assert not any(f)
        assert not any(g[:d]) and g[d]
        assert not any(H[:d]) and not any(M[:d-1])
        assert red(M[d-1]-2*g[d]) == 0
        # Constant-in-y derivative ratios at the germ from the binary
        # Schur identity s_(a,b)(1,x)=x^b*S_(a-b)(x).
        def edge(a,b):
            return sum(z**j for j in range(b,a+1))
        df = red(S.diff(edge(r,s),z))
        dg = red(S.diff(z*(edge(r-1,s)+edge(r,s-1)),z))
        du = red(S.diff(z*z*(edge(r-2,s)+edge(r,s-2)),z))
        assert df and dg and red(dg-(1+z)*df) == 0
        assert red(H[d]*dg-g[d]*du-2*z*g[d]*df) == 0


if __name__ == "__main__":
    curvature()
    eigen()
    odd_pair()
    alternating()
    print("Curvature, contrast, odd-pair and face-germ checks passed.")

