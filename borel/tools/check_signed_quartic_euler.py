"""Independent rational Euler calculation for the fourth signed exterior power.

Uses moment-fiber Euler integration in SIGNED_STABLE_DEGREE_LIFTS.md.
No Jacobi nodes, torus degenerations or generic perturbation sections enter.
"""

from collections import Counter
from functools import lru_cache
from itertools import permutations
from math import comb, factorial

from sage.all import QQ, Partitions, PolynomialRing, matrix, prod

from check_signed_degree_lifts import chern


K = PolynomialRing(QQ, "c").fraction_field()
c = K.gen()
X = PolynomialRing(K, "x")
Y = PolynomialRing(X, "y")
P = PolynomialRing(K, names=("u", "v"))


def distinct(f):
    if not f:
        raise ValueError("Zero polynomial")
    return f.degree() - f.gcd(f.derivative()).degree()


@lru_cache(None)
def plane(f):
    """Euler number of an arbitrary affine plane curve over geometric Q(c)."""
    if not f:
        return 1
    d = int(f.total_degree())
    if not d:
        return 0
    for a in range(d+1):
        g = Y(f(X.gen()+a*Y.gen(), Y.gen()))
        if g.degree() == d:
            break
    assert g.leading_coefficient().degree() == 0 and g.degree() == d
    g = g * (1 / K(g.leading_coefficient()[0]))
    # Newton sums remain valid at multiple roots. The largest nonzero
    # leading trace minor has size the number of distinct roots by Vandermonde.
    powers = [X(d)]
    for j in range(1,2*d-1):
        powers.append(-sum(g[d-i]*powers[j-i] for i in range(1,min(d,j-1)+1))
                      - (j*g[d-j] if j<=d else 0))
    divisor = X.zero()
    answer = 0
    for j in range(d,0,-1):
        delta = matrix(X, [[powers[r+s] for r in range(j)] for s in range(j)]).det()
        divisor = divisor.gcd(delta)
        if divisor:
            answer += 1-distinct(divisor)
    return int(answer)


def coeffs(typ,n,a,b):
    """Coefficient of each elementary function of degree 0 through 4 after pins."""
    m=n-a-b
    x=PolynomialRing(QQ,"t").gen()
    g={"B":1+x,"C":1-x*x,"D":1}[typ]*(1+2*x+x*x)**a*(1-2*x+x*x)**b
    return tuple(int((g*(1+x*x)**(m-j))[4-j]) if m>=j else 0 for j in range(5))


def column(u,letters,R):
    E=[R.one()]+[R.zero()]*4
    for x in letters:
        for j in range(4,0,-1):
            E[j]+=x*E[j-1]
    return sum(x*y for x,y in zip(u,E))


@lru_cache(None)
def small(u,d):
    if not d:
        return 0
    x,y=P.gens()
    seq=[x]*d[0] + ([y]*d[1] if len(d)>1 else [])
    f=column(u,seq,P)-c
    if len(d)==1:
        return int(f.total_degree())
    if len(d)==2:
        return plane(f)
    assert len(d)==3
    if d[-1]==1:
        # Project the affine equation f+z*g=0 to the other two positions.
        g=column(u[1:]+(0,),seq,P)
        if not g:
            return plane(f)
        # Count points on the reduced coefficient curve, including if a
        # repeated polynomial factor was present in the projection.
        g = g // g.gcd(g.derivative(x)).gcd(g.derivative(y))
        determinant = f.derivative(x)*g.derivative(y)-f.derivative(y)*g.derivative(x)
        assert P.ideal([f,g,determinant]).is_one()
        return 1-plane(g)+P.ideal([f,g]).vector_space_dimension()

    # All multiplicities >=2. Homogenize to a quartic surface.
    # At infinity the only possible singularities of its plane quartic
    # and of the surface are axes whose block size is two. The plane
    # singularity is an ordinary node. On the surface the transverse
    # Hessian is nonsingular, so the residual order along the homogenizing
    # parameter determines the Milnor number, at most three by generic c.
    R=PolynomialRing(K,names=("a","b","w"))
    a,b,w=R.gens()
    total=24-(-4)  # Euler(smooth quartic surface) - Euler(smooth plane quartic)
    for i,size in enumerate(d):
        if size!=2:
            continue
        j,k=[d[t] for t in range(3) if t!=i]
        letters=[R.one()]*2+[a]*j+[b]*k
        h=column(tuple(u[t]*w**(4-t) for t in range(5)),letters,R)-c*w**4
        H=matrix(K, [[t.derivative(z)(0,0,0) for z in R.gens()] for t in h.gradient()])
        assert H[:2,:2].det()
        mu=1
        if not H.det():
            v=H.right_kernel().basis()[0]
            assert v[2]
            cubic=sum(coef*prod(t**i for t,i in zip(v,e))
                      for e,coef in h.dict().items() if sum(e)==3)
            mu=2 if cubic else 3
        total-=mu+1
    return total


def merged(s,perm):
    used=set()
    sizes=[]
    for i in range(len(s)):
        if i in used:
            continue
        value=0
        while i not in used:
            value+=s[i]
            used.add(i)
            i=perm[i]
        sizes.append(value)
    return tuple(sorted(sizes,reverse=True))


def pins(typ,n,a,b):
    m=n-a-b
    u=coeffs(typ,n,a,b)
    if m<4:
        return small(u,(1,)*m)
    val=chern(m,4)
    for j in range(1,4):
        for s in Partitions(m,length=j):
            mult=factorial(m)//(prod(factorial(t) for t in s)
                               *prod(factorial(t) for t in Counter(s).values()))
            val+=(-1)**(m-j)*mult*sum(small(u,merged(s,p)) for p in permutations(range(j)))
    return val


def degree(typ,n):
    return sum((-1)**(n-1+a+b)*comb(n,a)*comb(n-a,b)*2**(n-a-b)*pins(typ,n,a,b)
               for a in range(n+1) for b in range(n-a+1))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n in range(4,9):
        for typ in "BCD":
            if n>4 or typ!="D":
                print(typ,n,degree(typ,n),flush=True)
