"""All B3/C3 polar orders, degree and checks. Run with sage -python.

Use e.g. sage -python tools/audit_bc3_regular.py C 1 1 1
with ordinary Dynkin labels. With no arguments run independent checks.
"""

from collections import Counter
from fractions import Fraction
from math import gcd

from sage.all import GF, PolynomialRing, QQ, WeylCharacterRing
from audit_a3_regular import end_orders, polar


def axis(Btype,A,B,L):
    """Yield (kind, phase pair if used, polar order, multiplicity).

    Phases are rational turns, modulo one. A missing order denotes
    a persistent critical point of zero value on the angular slice.
    """
    R = gcd(L,2*B)
    Z = [Fraction(j,R) for j in range(R)]
    g = gcd(L,B)
    delta = 1 if Btype else 2

    def pin(x):
        return (delta*x)%1 == 0

    def omit(x,y):
        return int(pin(x))+int(pin(y))+int((x-y)%1 == 0)+int((x+y)%1 == 0)

    T = [Fraction(2*j+1,2*L) for j in range(L)
         if B*(2*j+1)%L == 0]

    # Neither column is zero.
    n = 2*(B+L)-3*R-len(T)
    assert n >= 0
    h = gcd(A,g)
    yield "ordinary stationary", None, A, 2*n*(g-h)
    yield "ordinary stationary", None, None, 2*n*(h-1)
    for x in T:
        for y in T:
            if (B*(x-y))%1 or omit(x,y):
                continue
            persistent = (A*(x+y))%1 == 0 or (A*(x-y))%1 == 0
            yield "cos stationary", (x,y), None if persistent else A, 1

    # Exactly one zero column.
    sizes = Counter((B*x)%1 for x in Z)
    for x in Z:
        if pin(x):
            continue
        n = (2*B+L)-R-2*sizes[(B*x)%1]
        assert n >= 0
        yield "one zero", None, None if (2*A*x)%1 == 0 else A, 2*n

    # Both zero.
    for x in Z:
        for y in Z:
            d = omit(x,y)
            u,v = (A*x)%1,(A*y)%1
            pair = (x,y)
            if (B*(x-y))%1:
                if not d:
                    persistent = (2*u)%1 == 0 or (2*v)%1 == 0
                    yield "different", pair, None if persistent else 2*A, 1
                continue
            if d >= 3:
                continue
            if (2*u)%1 == (2*v)%1 == 0:
                if u == v:
                    yield "divisible", pair, None, (3-d)**2
                elif d == 0:
                    yield "quadratic", pair, None, 5
                    yield "quadratic", pair, 2*A, 4
                elif d == 1:
                    yield "quadratic", pair, None, 2
                    yield "quadratic", pair, QQ(3*A)/2, 2
                else:
                    yield "quadratic", pair, A, 1
                continue
            if d:
                assert d == 1
                yield "linear triple", pair, A, 4
                continue
            persistent = (2*u)%1 == 0 or (2*v)%1 == 0 or u == v or (u+v)%1 == 0
            accidental = ((u-v)*2)%1 == 0 or ((u+v)*2)%1 == 0
            if persistent or accidental:
                kind = "linear persistent" if persistent else "linear delayed"
                yield kind, pair, QQ(4*A)/3, 6
                yield kind, pair, None if persistent else QQ(5*A)/3, 3
            else:
                yield "linear general", pair, QQ(4*A)/3, 9


def middle(A,B,L,L0):
    g,h = gcd(A,B),gcd(2*B,L)
    t,u = gcd(g,L),gcd(h,2*A)
    return [(B,(A-g)*(L-h)), (B+L,(g-t)*(L-h)),
            (B+A,(A-g)*(h-u)), (B+L+A,(g-t)*(h-u)),
            (None,(A-1)*(L-L0)-(A-t)*(L-u))]


def result(kind,a,b,c):
    if kind not in ('B','C') or min(a,b,c)<0 or not a+b+c:
        raise ValueError('Use B or C and a nonzero dominant triple.')
    Btype = kind == 'B'
    L0 = 1 if Btype else 2
    A,B,L = a+1,b+1,L0*(c+1)
    z = QQ(L0*c)/2
    y,x = b+z,a+b+z
    q = 1+int((c if Btype else a+c)%2)
    lat = QQ(q)/L0
    terms = [(c0,n) for _,_,c0,n in axis(Btype,A,B,L)]
    v,e1 = polar(x,8*y*y-4*b*b,terms)
    u,e2 = polar(x+y,4*a*z,middle(A,B,L,L0))
    # end(A,B,L) uses height (A+2B+3L-6)/4. Here the same angular
    # table needs the actual signed height x+y+z instead.
    w,e3 = polar(x+y+z,a*a+4*a*b+b*b,end_orders(A,B,L))
    m = lat*(6*v+12*u+8*w)
    assert m > 0 and m.denominator() == 1
    if Btype and q == 1:
        assert e1%2 == 0
    return dict(q=q,effective_degree=int(m),simply_connected_degree=int(2*m/q),
                high_vector_angular_counts=(e1,e2,e3),finite=(e1+e2+e3==0))

def direct(kind,a,b,c):
    """Use all Weyl weights and solve the actual Laurent equations."""
    from sage.all import ZZ, prod
    answer = result(kind,a,b,c)
    q = answer['q']
    A = WeylCharacterRing(kind+'3',style='coroots')

    def coords(mu):
        i,j,k = mu.to_vector()
        if kind=='B' and q==2:
            v = i-j,2*j,k-j
        elif kind=='C' and q==1:
            v = i,j,(i+j+k)/2
        else:
            v = i,j,k
        return tuple(map(ZZ,v))

    W = [(coords(mu),m) for mu,m in A(a,b,c).weight_multiplicities().items()]
    R = PolynomialRing(GF(1000003),names='x,y,z,t')
    x,y,z,t = R.gens()
    off = [-min(p[i] for p,m in W) for i in range(3)]

    def mon(v):
        return prod(z**(u+d) for z,u,d in zip((x,y,z),v,off))

    W = [(p,m*mon(p)) for p,m in W]
    D = mon((0,0,0))
    F = [sum(m*p[i] for p,m in W)-r*D for i,r in enumerate((121,369,917))]
    I = R.ideal(F+[x*y*z*t-1])
    B = I.groebner_basis(algorithm='libsingular:std')
    m = R.ideal(B).vector_space_dimension()
    assert m==answer['effective_degree']
    print(kind,(a,b,c),'direct effective length',m,flush=True)


def axis_length(Btype,A,B,L,u,v,mult,cut,bound,expected):
    """Direct angular jet length from numerator and denominator alternants.

    u,v are angles in units of 1/120 turn. Replace the normal parameter
    by s^mult and use the artificial cutoff cut in this new parameter.
    """
    from sage.all import matrix
    K = GF(1201)
    z = K.multiplicative_generator()
    R = PolynomialRing(K,names='X,Y,s')
    X,Y,s = R.gens()
    i,j = z**(5*u),z**(5*v)
    x,y = i*i,j*j
    L0 = 1 if Btype else 2
    d = L+2*B+2*A

    def alt(freq):
        # Equal angular clearing powers in both determinants. Divide
        # out exactly the common angular denominator lines.
        a = freq[0]
        M = matrix(R,[
            [s**(mult*((a-t)//2))*(1-s**(mult*t)) for t in freq],
            [i**t*(1+X)**(d+t)-i**(-t)*(1+X)**(d-t) for t in freq],
            [j**t*(1+Y)**(d+t)-j**(-t)*(1+Y)**(d-t) for t in freq]])
        p = M.det()
        for test,r in [(x**L0==1,X),(y**L0==1,Y),
                       (x==y,X-Y),(x*y==1,X+Y+X*Y)]:
            if test:
                p,rem = p.quo_rem(r)
                assert not rem
        return p

    f = alt((d,L+2*B,L))
    q = alt((L0+4,L0+2,L0))
    assert q(0,0,0)
    F = [f.derivative(t)*q-q.derivative(t)*f for t in (X,Y)]+[f+137*s**cut*q]

    def length(n):
        # All monomial multiples in the truncated local ring.
        E = [(a,b,c) for a in range(n+1) for b in range(n+1-a)
             for c in range(n+1-a-b)]
        indices = {e:i for i,e in enumerate(E)}
        rows = []
        for p in F:
            W = [(tuple(k),v) for k,v in p.dict().items() if sum(k)<=n]
            for a,b,c in E:
                row = [(indices[(a+i,b+j,c+k)],v) for (i,j,k),v in W
                       if a+b+c+i+j+k<=n]
                if row:
                    rows.append(row)
        H = matrix(K,len(rows),len(E))
        for a,row in enumerate(rows):
            for b,v in row:
                H[a,b] = v
        return len(E)-H.rank()

    assert length(bound-1)==length(bound)==expected
    print('Axis length',(Btype,A,B,L,u,v,mult,cut),expected,flush=True)


def axis_milnor(Btype,B,L):
    """Global angular Tjurina length. Here all singularities are analytic
    products of distinct lines times a unit, so Tjurina equals Milnor.
    Pass to the square-root cover of each angular coordinate.
    """
    R = PolynomialRing(GF(1000003),names='x,y,t')
    x,y,t = R.gens()
    L0 = 1 if Btype else 2
    def det(a,b):
        return ((x**(2*a)-1)*y**(a-b)*(y**(2*b)-1)
                -(y**(2*a)-1)*x**(a-b)*(x**(2*b)-1))
    f,r = det(L+2*B,L).quo_rem(det(L0+2,L0))
    assert not r
    I = R.ideal([f,f.derivative(x),f.derivative(y),t*x*y-1])
    gb = list(I.groebner_basis(algorithm='libsingular:std'))
    count = 0 if gb==[R.one()] else R.ideal(gb).vector_space_dimension()
    assert count == 4*sum(n for _,_,_,n in axis(Btype,1,B,L)), (Btype,B,L,count)


def checks():
    from audit_rho_alcoves import degree
    for kind in 'BC':
        for d in range(1,9):
            assert result(kind,d,d,d)['effective_degree']==degree(kind+'3',d)[1]
            t = 2*d+1
            labels = (d,d,t) if kind=='B' else (t,t,d)
            assert result(kind,*labels)['effective_degree']==degree(kind+'3',d,True)[1]
    print('Independent alcove comparisons passed for 32 regular weights.',flush=True)
    for Btype in (True,False):
        for B in range(1,5):
            for c in range(1,5):
                axis_milnor(Btype,B,c if Btype else 2*c)
    print('32 angular singular lengths passed on the square-root cover.',flush=True)
    for params in [
        # Two cutoffs detect the three delayed values of order 5A/3.
        (True,1,4,8,15,45,3,5,12,39),
        (True,1,4,8,15,45,3,6,13,39),
        (True,1,5,5,24,48,3,5,11,36),
        (True,1,3,6,20,60,3,5,12,39),
        (True,2,4,4,30,60,1,5,12,41),
        (True,3,3,6,20,60,1,3,13,27),
        (True,1,2,4,30,30,1,2,8,4),
        (True,1,2,2,0,60,2,4,12,14),
        (True,1,3,6,20,40,1,3,9,2),
        (False,1,2,4,30,30,1,2,8,4),
    ]:
        axis_length(*params)
    for labels in [('B',1,1,1),('C',1,1,1),('C',1,2,0),
                   ('B',1,1,2),('B',0,3,0),('C',0,1,2)]:
        direct(*labels)


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv)>1:
        print(result(sys.argv[1],*map(int,sys.argv[2:])))
    else:
        checks()
