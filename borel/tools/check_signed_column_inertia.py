"""Exact signed exterior degree, branch and ordered wall inertia checks.

The profile key (e, odd) means vector cycle length e, doubled on the spin
cover exactly when odd is true. Only escaping cycles are listed.
"""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, lcm

from sage.all import QQ, ZZ, PolynomialRing, matrix, prod

from check_signed_column_degrees import degrees as terminal
from check_signed_column_recursion import B, M, additions, cores, degree


@lru_cache(None)
def Q(b,d,a):
    """Ordinary gradient degree and the independent binomial identity."""
    def volume(j):
        if j < d:
            return 1
        return sum(comb(j,h)*a**(j-h)*B(j-h,d-h) for h in range(d))

    value = sum((-1)**(b-j)*comb(b,j)*volume(j) for j in range(b+1))
    beta = 2 if a == 1 else 1
    assert value == sum(comb(b,h)*(-1)**(b-h)*M(b-h,d-h,a) for h in range(d-beta+1))
    assert value > 0
    return value


def profile(typ,n,k):
    if typ not in ("B","C","D") or not (2 <= k <= n-int(typ=="D")) or n<3:
        raise ValueError("Outside the irreducible signed exterior theorem")
    ell = n-k
    N = 2**n*sum((-1)**j*comb(n,j)*(k-j)**n for j in range(k+1))
    radial = pole = 0
    cycles = defaultdict(lambda: QQ.zero())
    for s in range(1,k):
        for D in range(min(ell,k-s)):
            for a,b,sizes,G,count in cores(typ,ell,n-s-D):
                if G < D:
                    continue
                I = B(s,min(s,G-D+1))
                if not I:
                    continue
                blocks = [(u,1,2,1) for u in (a,b) if u]
                blocks += [(u,2,1,2) for u in sizes]
                for c in additions(D,len(blocks)):
                    t = c[-1]
                    labels = QQ(count*factorial(n-s)) / (
                        factorial(t)*prod(factorial(e) for e in Counter(sizes).values())
                        *prod(factorial(x[0]+j) for x,j in zip(blocks,c))
                    )
                    mult = labels*prod(lifts**(x+j)*Q(x+j,y+j,power)
                                       for (x,y,power,lifts),j in zip(blocks,c))
                    term = comb(n,s)*2**s*I*mult
                    N -= term*2**t*factorial(t)
                    if t:
                        continue
                    ms = [power*(y+j)-1 for (_,y,power,_),j in zip(blocks,c)]
                    L = lcm(*ms)
                    total = sum(QQ(x[0]+j)/m for x,j,m in zip(blocks,c,ms))
                    if s==1:
                        cycles[(L//max(ms),bool(L%2))] += 2*mult/L
                        pole += 2*n*mult*(total-QQ.one()/max(ms))
                    else:
                        radial += term*total
    assert N == degree(typ,n,k)
    assert sum(e*size for (e,_),size in cycles.items()) <= N
    assert all(size.denominator()==1 for size in cycles.values())
    branch = QQ(n*N+radial+pole)/(1+int(typ!="B"))
    assert branch.denominator()==1
    return int(N),int(branch),{key:int(v) for key,v in cycles.items()}


def direct_blocks():
    """Independent affine gradient schemes, including balanced log targets."""
    for b in range(1,6):
        R = PolynomialRing(QQ,b,names="x")
        xs = R.gens()
        for d in range(1,b+1):
            for a in (1,2):
                if a*d==1:
                    continue
                Q(b,d,a)
                if (a==2 and b>3) or (a==1 and b>4):
                    continue
                f = sum(prod(term)**a for term in combinations(xs,d))
                g = [f.derivative(x) for x in xs]
                target = [11,19,23,37,61]
                eq = [u-v for u,v in zip(g,target)]
                assert R.ideal(eq).vector_space_dimension() == Q(b,d,a)
                det = matrix(R,[[u.derivative(x) for x in xs] for u in g]).det()
                assert R.ideal(eq+[det*prod(xs)]).is_one()
            if d<b:
                f = sum(prod(term) for term in combinations(xs,d))
                assert R.ideal([x*f.derivative(x)-1 for x in xs]).vector_space_dimension()==B(b,d)


def check_core(typ,ell):
    """Use original coefficient extraction and polynomial remainders.

    Avoid constructing the number field of all core roots simultaneously.
    """
    X = PolynomialRing(QQ,"X").gen()
    T,U = [2,X],[X.parent().one(),X]
    for _ in range(ell):
        T.append(X*T[-1]-T[-2])
        U.append(X*U[-1]-U[-2])
    free = {"D":U[ell-1],"B":U[ell]+U[ell-1],"C":T[ell+1]}[typ]
    pins = {"D":(2,-2),"B":(2,),"C":()}[typ]
    A = free**2 * prod(X-p for p in pins)
    assert A.degree() == 2*ell + "DBC".index(typ)
    assert free.gcd(free.derivative()).degree()==0 and free(2)*free(-2)

    def coeff(f):
        # [z^-ell] P(z) times f(z+z^-1), evaluated directly.
        def take(j):
            return sum(c*comb(i,(i-j)//2) for i,c in enumerate(f.list()) if i>=j and (i-j)%2==0)
        return take(ell) + (take(ell+1) if typ=="B" else -take(ell+2) if typ=="C" else 0)

    assert all(not coeff(A*X**j) for j in range(ell))
    assert coeff(A*X**ell)
    for p in pins:
        assert coeff(A//(X-p))
    # L((A(X)-A(r))/(X-r)) as a polynomial in r. Its derivative at a
    # double root is exactly L(A(X)/(X-r)^2).
    values = [coeff(X**i) for i in range(A.degree())]
    first = X.parent()([sum(A[i+j+1]*values[i] for i in range(A.degree()-j))
                        for j in range(A.degree())])
    assert not first%free and first.derivative().gcd(free).degree()==0


def column(xs,k):
    """Coefficient of the D exterior series on arbitrary x-coordinates."""
    seq = [xs[0].parent().one()]+[0]*k
    for x in xs:
        for j in range(k,0,-1):
            seq[j] += x*seq[j-1]+(seq[j-2] if j>=2 else 0)
    return seq[k]


def critical_order(xs,k,z):
    """Full logarithmic Hessian in x-coordinates, multiplied by no units."""
    R = z.parent()
    H = matrix(R,len(xs))
    for i,x in enumerate(xs):
        rest = xs[:i]+xs[i+1:]
        H[i,i] = x*column(rest,k-1)
        for j in range(i):
            A = column(rest[:j]+rest[j+1:],k-2)
            H[i,j] = (x*x-4)*A
            H[j,i] = (xs[j]**2-4)*A
    # Denominators are monomials. Fraction-free elimination avoids
    # fraction swell in generic rational-function matrix methods.
    A = z.numerator().parent()
    shift = max(v.denominator().degree() for v in H.list())
    entries = [[A(z**shift * H[i,j]) for j in range(len(xs))] for i in range(len(xs))]
    prev = A.one()
    for i in range(len(xs)-1):
        pivot = entries[i][i]
        assert pivot
        for j in range(i+1,len(xs)):
            for k in range(i+1,len(xs)):
                num = pivot*entries[j][k]-entries[j][i]*entries[i][k]
                entries[j][k],remainder = num.quo_rem(prev)
                assert not remainder
        prev = pivot
    return entries[-1][-1].valuation()-len(xs)*shift


def direct_arcs():
    """Independent D9 wall and D10 radial Laurent calculations."""
    P = PolynomialRing(QQ,names=tuple("abcdefghz"))
    letters = P.gens()[:-1]
    z = P.gen(8)
    orders = (2,2,6,3,3,3,6,6)
    powers = (2,2,2,1,1,1,1,1)
    centers = (-2,-2,2,-1,-1,-1,1,1)
    xs = [c+(x*z**j)**p for x,j,p,c in zip(letters,orders,powers,centers)]
    f = column(xs,5)
    g = column(xs,6)+column(xs,4)
    # Divide by z^6 to recover the actual potential with x_0=z^-6.
    assert f.degree(z)>=8 and f%z**8==0 and f.coefficient({z:8})!=0
    leading = []
    for x,j in zip(letters,orders):
        v = (f+z**6*g).derivative(x)
        assert v%z**(6+j)==0
        leading.append(v.coefficient({z:6+j}))
    # D_log(t) differs by a unit from each local-coordinate derivative.
    det = matrix(P,[[u.derivative(x) for x in letters] for u in leading]).det()
    assert det
    assert [int(q.total_degree()) for q in leading] == [3,3,1,2,2,2,1,1]
    K = PolynomialRing(QQ,"z").fraction_field()
    t = K.gen()
    values = [c+((i+1)*t**j)**p for i,(j,p,c) in enumerate(zip(orders,powers,centers))]
    assert critical_order([t**-6]+values,6,t)==-29
    # In D10 append one extra pin to the D6 node. Three poles have
    # w_i of order 3 and the target radius grows like z^-3.
    centers = (-2,-2,2,-1,-1,1,1)
    orders = (2,2,6,6,6,6,6)
    values = [c+((i+1)*t**j)**(2 if i<3 else 1)
              for i,(j,c) in enumerate(zip(orders,centers))]
    assert critical_order([j*t**-3 for j in (2,5,11)]+values,7,t)==-64


def check():
    direct_blocks()
    direct_arcs()
    for typ in "BCD":
        for ell in range(1,17):
            check_core(typ,ell)
        for n in range(3,9):
            for k in range(2,n+1-int(typ=="D")):
                result = profile(typ,n,k)
                if k>=n-1:
                    assert result[:2] == terminal(typ,n,k)
    assert profile("D",6,4)==(24128,92544,{(1,False):320,(1,True):480})
    assert profile("D",9,6)==(86438676,505551636,
                               {(1,True):636300,(1,False):286720,(2,False):430080})
    print("Block schemes, core coefficients, Laurent arcs, degree and inertia checks passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile",nargs=3,metavar=("TYPE","N","K"))
    args = parser.parse_args()
    if args.profile:
        typ,n,k = args.profile
        N,branch,cycles = profile(typ,int(n),int(k))
        print("Vector degree",N,"branch degree",branch)
        print("Escaping vector cycles per coordinate wall by (length, doubled on Spin)",cycles)
    else:
        check()
