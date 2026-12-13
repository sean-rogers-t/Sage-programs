"""All A3 effective degrees and ordered central totals.

Use sage -python tools/audit_a3_regular.py a b c with ordinary Dynkin
labels. With no arguments this runs independent finite controls.
"""

from functools import lru_cache
from math import gcd
import sys

from sage.all import GF, PolynomialRing, QQ, SymmetricFunctions, ZZ, prod


def polar(height, area, orders):
    # Keys are finite polar orders, or None for infinity.
    cost = sum(n*(height if j is None else min(height, j))
               for j,n in orders)
    high = sum(n for j,n in orders if j is None or j >= height)
    return height*area-cost, high


def end_orders(A,B,C):
    g = gcd(A,B)
    t = gcd(g,C)
    l = 3*(A+B-2*g+1)
    triple = 4*(g-1)*(g-2)
    persistent = 4*(t-1)*(t-2)+6*(t-1)*(g-t)
    return [(C,l*(g-t)), (QQ(3*C)/2,triple-persistent),
            (None,l*(t-1)+persistent)]


def end(A,B,C):
    a,b = A-1,B-1
    return polar(QQ(A+2*B+3*C-6)/4, a*a+4*a*b+b*b,end_orders(A,B,C))


def middle(A,B,C):
    g = gcd(A,B)
    f = gcd(B,C)
    t = gcd(g,C)
    terms = [(B,(A-g)*(C-f)), (B+C,(g-t)*(C-f)),
             (B+A,(A-g)*(f-t)), (A+B+C,(g-t)*(f-t)),
             (None,(A-1)*(C-1)-(A-t)*(C-t))]
    return polar(QQ(A+2*B+C-4)/2,2*(A-1)*(C-1),terms)


def result(a,b,c):
    if min(a,b,c)<0 or not a+b+c:
        raise ValueError("Use a nonzero dominant triple.")
    A,B,C = a+1,b+1,c+1
    q = 4//gcd(4,a+2*b+3*c)
    v,e3 = end(A,B,C)
    w,e1 = end(C,B,A)
    u,e2 = middle(A,B,C)
    m = q*(4*(v+w)+6*u)
    assert m in ZZ
    paired = a==c and b%2==1
    if q == 1:
        assert (e3-e1)%2 == 0
        total = 1+int((e3-e1)%4 != 0)
    elif paired:
        assert e3%2 == int(a%2 == 1)
        total = 1+e3%2
    else:
        if q == 2:
            assert (e3-e1)%2 == 0
        total = 1
    return dict(q=q, effective_degree=int(m), simply_connected_degree=int(4*m/q),
                high_root_counts=(e1,e2,e3), finite=(e1+e2+e3 == 0),
                paired=paired, ordered_translation_total_size=total)


@lru_cache(None)
def char(a,b,c):
    # Actual GL character on four independent letters.
    return SymmetricFunctions(ZZ).s()[a+b+c,b+c,c].expand(4).dict()


def direct_degree(a,b,c):
    w = a+2*b+3*c
    q = 4//gcd(4,w)

    def exponent(k):
        i,j,l,h = k
        if q == 4:
            return i-h,j-h,l-h
        if q == 2:
            return l+j-w//2,h+l-w//2,2*h-w//2
        return i-w//4,i+j-w//2,i+j+l-3*w//4

    terms = [(exponent(k),m) for k,m in char(a,b,c).items()]
    R = PolynomialRing(GF(1000003), names='x,y,z,t')
    x,y,z,t = R.gens()
    offset = [-min(p[i] for p,m in terms) for i in range(3)]

    def mon(v):
        return prod(z**(u+d) for z,u,d in zip((x,y,z),v,offset))

    den = mon((0,0,0))
    W = [(p,m*mon(p)) for p,m in terms]
    eq = [sum(p[i]*m for p,m in W)-b0*den for i,b0 in enumerate((228,319,485))]
    I = R.ideal(eq+[t*x*y*z-1])
    B = I.groebner_basis(algorithm='libsingular:std')
    m = R.ideal(B).vector_space_dimension()
    assert m == result(a,b,c)['effective_degree'], (a,b,c,m)
    print('Direct torus length', (a,b,c), m, flush=True)


def local_test(A,B,C,is_middle,u,v,twice_orders,N):
    # Replace the root-lattice radial variable by s^2. Compute actual
    # localized polar intersection lengths at two artificial thresholds.
    R = PolynomialRing(GF(1009), names='X,Y,s', order='negdegrevlex')
    X,Y,s = R.gens()
    x,y = X+u,Y+v
    p = R.zero()
    for (_,a,b,c),mult in char(A-1,B-1,C-1).items():
        if is_middle:
            i,j,k = a,c,b+c-C+1
        else:
            i,j,k = a,b,c
        p += mult*x**i*y**j*s**(2*k)
    w = A+2*B+3*C-6
    g = [4*t*p.derivative(r)-w*p for t,r in ((x,X),(y,Y))]
    for H in (N,N-1):
        I = R.ideal(g+[p+137*s**H])
        basis = I.groebner_basis(algorithm='libsingular:std')
        length = R.ideal(basis).vector_space_dimension()
        assert length == sum(H if c is None else min(c,H) for c in twice_orders), (
            A,B,C,u,v,H,length)
    print('Direct local polar lengths', (A,B,C), 'middle' if is_middle else 'end',
          'at cutoffs', N,N-1, flush=True)


def checks():
    for abc in [(1,1,1),(1,1,3),(1,2,1),(2,1,2),(2,2,2),
                (3,3,1),(2,2,1),(1,0,2),(0,3,0)]:
        direct_degree(*abc)
    z = GF(1009).multiplicative_generator()**42
    # z has order 24. The first auxiliary phase squares to -1/2.
    local_test(2,4,1,False,-1,(z**3+z**9)/2,[2],4)
    local_test(2,4,1,False,1,-1,[2],4)
    local_test(2,4,2,False,1,-1,[None],6)
    local_test(3,3,1,False,z**8,z**16,[3]*4,5)
    local_test(4,4,2,False,z**6,-1,[6,6,None,None],8)
    local_test(3,3,3,False,z**8,z**16,[None]*4,10)
    local_test(2,1,4,True,-1,z**6,[2],4)
    local_test(2,2,3,True,-1,z**8,[10],12)
    local_test(2,6,3,True,-1,z**8,[22],24)
    local_test(2,2,2,True,-1,-1,[None],7)
    for a in range(1,9):
        for b in range(1,9):
            for c in range(1,9):
                assert result(a,b,c)['effective_degree'] == result(c,b,a)['effective_degree']
    from audit_rho_alcoves import degree
    for d in range(1,15):
        assert result(d,d,d)['effective_degree'] == degree('A3', d)[1]
    print('Reversal and independent alcove controls passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv)>1:
        print(result(*map(int,sys.argv[1:])))
    else:
        checks()
