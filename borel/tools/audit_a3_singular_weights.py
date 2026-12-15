"""Independent determinant, scale, and edge checks for singular A3 weights.

Run with sage -python. Does not import the project code. The modular
tests are exact irreducibility certificates for the listed examples only.
"""
from sage.all import (QQ, ZZ, GF, PolynomialRing, matrix, vector, prod,
                      WeylCharacterRing, set_random_seed)
from random import Random
from itertools import combinations


def resonance():
    R = PolynomialRing(QQ,names=('a','h'))
    a,h = R.gens()
    t = a*(a+2)/(4*h)-h
    x = (t+1)/(t-1)
    P = h+a/2
    Y = (1+(1-1/x)*P)/(a+1)
    q = (P+1)/(a+2)
    assert Y*(a-P)/(1-Y)==q
    # D log S = P, DP = 0 at the root, and q is held constant.
    pole = (q-1)**2/x+(a-P+q)**2*Y
    assert pole==a*(a-2*h+2)*(a+2*h+2)**2/(4*(a+2)**2*(a+2*h))
    print("Riccati and split-facet pole obstruction verified symbolically")


def cone():
    R = PolynomialRing(QQ,names=('A','C','U','W','s','k','z'))
    A,C,U,W,s,k,z = R.gens()
    one = s+1/s
    two = s-1/s
    Q = (C*C*U+A*A*W)*(U+W)*one**2-(C*U-A*W)**2*two**2
    assert Q==4*(C*U-A*W)**2+(A+C)**2*U*W*one**2
    f,g = (C+k)*z+C-k,(k-A)*z-A-k
    # Denominator-cleared angular equation.
    pol = A*(2*z*f.derivative(z)-f)*g+C*(2*z*g.derivative(z)-g)*f
    assert pol==(A+C)*(z+1)*((C+k)*(k-A)*z+(C-k)*(A+k))
    small = -(C-k)*(A+k)/((C+k)*(k-A))
    t = -C*(2*z*g.derivative(z)-g)/g
    assert t.subs({z:small}).subs({k:C})==C
    print("Four-edge cone, small root and third derivative limit verified")


def moments():
    R = PolynomialRing(QQ,names=('m','j'))
    # Direct moment signs, with the two possible index offsets.
    for m in range(1,200):
        S = lambda k:sum((-1)**j*(m-2*j)**k for j in range(m+1))
        if m%2:
            assert S(1)==m+1 and S(3)==(m+1)*(m*m+2*m-2) and S(2)==0
            c = [sum((-1)**(j//2)*(m-2*j)**2 for j in range(i,m+1,2))
                 for i in range(2)]
            assert c==([m*m+2*m-2]*2 if m%4==1 else [2*(m+1),-2*(m+1)])
        else:
            assert S(2)==m*(m+2)
    print("Alternating moments through 199 verified")


def determinant(labels):
    # Reconstruct the full Hessian from actual weights in determinant-one
    # coordinates. Strip the highest monomial, recording root deficits.
    ring = WeylCharacterRing("A3",style="coroots")
    w = sum(b*ring.fundamental_weights()[i+1] for i,b in enumerate(labels))
    R = PolynomialRing(QQ,names=('x','y','z'))
    M = matrix(R,3,3)
    for mu,m in ring(w).weight_multiplicities().items():
        diff = vector(QQ,w)-vector(QQ,mu)
        # Sage may represent an A weight up to adding a constant tuple.
        d = [v-sum(diff)/4 for v in diff]
        a = [ZZ(sum(d[:i])) for i in range(1,4)]
        assert min(a)>=0
        v = vector(QQ,mu)
        b = vector(QQ,[h-v[-1] for h in v[:3]])
        M += (m*prod(x**j for x,j in zip(R.gens(),a)))*matrix(R,b.column()*b.row())
    return M.det()


def check_modular(labels,rng):
    J = determinant(labels)
    # Section direction e1-e2 pairs with the simple roots as (2,-1,0).
    # The six squares of its orbit modulo sign span Sym^2.
    vals = {tuple(k):2*k[0]-k[1] for k in J.dict()}
    lo,hi = min(vals.values()),max(vals.values())
    F = GF(1009)
    S = PolynomialRing(F,'t')
    L = [(tuple(k),F(c),vals[tuple(k)]-lo) for k,c in J.dict().items()]
    irr,sm = None,None
    for _ in range(3000):
        pts = [rng.randrange(1,1009) for i in range(3)]
        if not all(z%1009 for z in pts):
            continue
        table = [[F(z)**i for i in range(d+1)] for z,d in zip(pts,J.degrees())]
        coeff = [F(0)]*(hi-lo+1)
        for (b,c,d),a,i in L:
            coeff[i] += a*table[0][b]*table[1][c]*table[2][d]
        f = S(coeff)
        if irr is None and f.degree()==hi-lo and f[0] and f.is_irreducible():
            irr = pts
        if sm is None:
            for root,n in f.roots():
                if root and n==1:
                    sm = (pts,int(root))
                    break
        if irr and sm:
            break
    assert irr and sm,labels
    print(labels,'width',hi-lo,'irreducible section',irr,'simple zero',sm,flush=True)


if __name__=='__main__':
    set_random_seed(724)
    rng = Random(724)
    resonance()
    cone()
    moments()
    squares = []
    for i,j in combinations(range(4),2):
        b = [int(h==i)-int(h==j) for h in range(3)]
        squares.append([b[t]*b[u] for t in range(3) for u in range(t+1)])
    assert matrix(QQ,squares).rank()==6
    for labels in [(1,1,0),(2,3,0),(3,1,0),(3,2,0),(5,2,0),(4,4,0),
                   (1,0,2),(2,0,2),(2,0,6),(3,0,7),(3,0,3)]:
        check_modular(labels,rng)
