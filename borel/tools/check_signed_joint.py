"""Exact comparisons used in SIGNED_JOINT_BRANCH.md. Python and SymPy."""

from itertools import permutations, product
from math import prod
import sympy as S


def resonance():
    # A common higher-height competitor in the spin comparison would
    # have ell=2. Eliminate the balanced term in the slope's angular jet.
    m,k,d,J,v,t = S.symbols("m k d J v t")
    C = J/(2*d)
    other = -2*C/(m-1)
    assert S.simplify(d*(2*C+(m-1)*(m-2)*other)+(m-3)*J) == 0
    R = k*t
    D = lambda f:(1-t*t)*S.diff(f,t)/2
    # J = -2(e+R)R'-R''. The differentiated trace is (m-3)J=2eR'.
    equation = (m-3)*(-2*(v+R)*D(R)-D(D(R)))-2*v*D(R)
    assert S.simplify(equation/D(R)+2*(m-2)*v+(m-3)*(2*k-1)*t) == 0
    # The bound uses a convex combination of k and 1/2 as the slope.
    assert S.simplify(k-(m-3)*(2*k-1)/(2*(m-2))-(2*k+m-3)/(2*(m-2))) == 0


def projection():
    a,b,P,Q,z,w = S.symbols("a b P Q z w")
    # Relative first layers P=1 and Q=the standard trace. Derive the
    # log Jacobian directly from a two-term germ with a mixed correction.
    g = 1+P*z+Q*w+7*z*w
    f1 = a*g-z*S.diff(g,z)
    f2 = b*g-w*S.diff(g,w)
    W = a*f2/(b*f1)-1
    det = ((z*S.diff(f1,z)/f1-a)*w*S.diff(W,w)
           -(w*S.diff(f1,w)/f1-b)*z*S.diff(W,z))
    zero = {z:0,w:0}
    assert S.simplify(S.diff(det,z).subs(zero)-b*P/a)==0
    assert S.simplify(S.diff(det,w).subs(zero)-a*Q/b)==0
    j = S.Matrix([[S.diff(f,u).subs(zero) for u in [z,w]] for f in [W,det]])
    assert S.simplify(j.inv()*S.Matrix([1,0])-S.Matrix([
        a*a/(P*(a+b)), -b*b/(Q*(a+b))
    ]))==S.zeros(2,1)


def roots(kind,n):
    for i in range(n):
        for j in range(i+1,n):
            for t in [-1,1]:
                yield [int(l==i)+t*int(l==j) for l in range(n)]
        if kind!="D":
            yield [(1 if kind=="B" else 2)*int(l==i) for l in range(n)]


def alternant_tail(kind,shifted,T):
    # Test the first two projected lowerings directly from every Weyl
    # numerator monomial. The tail uses nonidentity positive letters.
    # T_i are square roots to allow either central order.
    n = len(shifted)
    sums = {(0,0):0,(1,0):0,(0,1):0}
    for p in permutations(range(n)):
        e = (-1)**sum(p[j]>p[i] for i in range(n) for j in range(i))
        for signs in product((-1,1),repeat=n):
            if kind=="D" and prod(signs)!=1:
                continue
            v = tuple(shifted[i]*s for i,s in zip(p,signs))
            dz = shifted[0]-v[0]
            dw = dz+shifted[1]-v[1]
            assert dz>=0 and dw>=0
            if (dz,dw) in sums:
                sums[dz,dw] += e*prod(signs)*prod(u**int(2*l) for u,l in zip(T,v[2:]))
    assert sums[1,0]==sums[0,1]==0
    assert sums[0,0]
    return sums[0,0]


def grade(kind,lam):
    n = len(lam)
    rho = [sum(S.Rational(root[i],2) for root in roots(kind,n)) for i in range(n)]
    E = [u+v for u,v in zip(lam,rho)]
    T = list(map(S.Integer,range(2,n)))
    top = alternant_tail(kind,E,T)
    # Expand denominator, including the tail factor, without a character
    # package. The first layers have degrees (1,0) and (0,1).
    a,b = 0,0
    den = prod(u**int(2*l) for u,l in zip(T,rho[2:]))
    for root in roots(kind,n):
        p,q = root[0],root[0]+root[1]
        term = prod(u**(-2*l) for u,l in zip(T,root[2:]))
        if (p,q)==(0,0):
            den *= 1-term
        elif (p,q)==(1,0):
            a += term
        elif (p,q)==(0,1):
            b += term
    assert a==1
    assert b==sum(u*u+1/(u*u) for u in T)+int(kind=="B")
    assert top/den>0
    spin = lam[0]%1!=0
    # x,y have eta orders -4,-2 respectively, tail orders zero.
    assert bool(int(4*lam[0]+2*lam[1])%2)==spin
    for root in roots(kind,n):
        assert (4*root[0]+2*root[1])%2==0
    for signs in product((-1,1),repeat=n-2):
        s = 2*sum(signs)+int(kind=="B")
        extremal = len(set(signs))==1 and (kind!="B" or signs[0]==1)
        assert (abs(s)==2*(n-2)+int(kind=="B"))==extremal
    return top/den


def main():
    resonance()
    projection()
    half = S.S.Half
    for kind in "BCD":
        grade(kind,[8,6,4,2])
        if kind!="C":
            grade(kind,[a+half for a in [8,6,4,2]])
    grade("D",[7,4,2,0])
    grade("D",[7+half,4+half,2+half,-half])
    # Opposite D5 tail weights are different even at a generic positive
    # specialization, despite agreeing at the identity.
    assert grade("D",[9,7,5,3,1])!=grade("D",[9,7,5,3,-1])
    print("Signed joint branch controls passed.")


if __name__ == "__main__":
    main()
