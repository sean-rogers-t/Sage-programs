"""Exact checks for E6_FULL_VOLUME.md. Python and SymPy with assertions enabled."""
from itertools import combinations, combinations_with_replacement
from math import prod
import sympy as s

X,Y,Z = s.symbols("X Y Z")


def e(a,j):
    return sum(prod(g) for g in combinations(a,j))


def h(a,j):
    return sum(prod(g) for g in combinations_with_replacement(a,j))


def ideal(f,letters):
    if not letters:
        assert f != 0
        return
    G=s.groebner([f]+[s.diff(f,x) for x in letters], *letters, domain=s.QQ)
    assert list(G)==[1]


def spin(a):
    return prod(a)+2*e(a,3)+6*e(a,1)


def B(z):
    return sum(c*e(z,i) for i,c in enumerate([63,7,3,3,7,63]))


def smooth():
    for pins in range(6):
        for p in range(pins+1):
            fixed = [2]*p+[-2]*(pins-p)
            for n in range(6-pins):
                a = fixed+[X]*n+[Y]*(5-pins-n)
                ideal(h(a,3)-7*h(a,1),(X,Y))
            if pins>=2:
                free = (X,Y,Z)[:5-pins]
                ideal(spin(fixed+list(free)),free)
    print("All 56 trace-free cubic profiles and all pinned twice-spin profiles passed.")
    # Independent Cayley identity by multiaffinity at all 32 corners.
    for k in range(6):
        w = [2]*(5-k)+[-2]*k
        # Taking k of the z_i to infinity selects that coefficient.
        assert (-1)**k*spin(w) == 4*[63,7,3,3,7,63][k]
    assert 4**5==4*256
    z = [-3,-3,-s.Rational(1,3),-s.Rational(1,3),X**2]
    assert s.expand(B(z)-128*(1+X**2)/3) == 0
    for k in (0,1,2):
        for sign in (1,-1):
            F=B([X**2]*k+[Y**2]*(5-k))+sign*256*X**k*Y**(5-k)
            G=s.groebner([F,s.diff(F,X),s.diff(F,Y)],X,Y,domain=s.QQ)
            assert G.reduce(Y**2-1)[1] == 0
    print("Twice-spin substitutions and all six no-pin ideal reductions passed.")


def T(j):
    a,b = s.Integer(2),X
    for _ in range(j):
        a,b=b,s.expand(X*b-a)
    return a


def rank_rows(n,exponents,q):
    # Polynomial remainders work for any monic q, even repeated roots.
    return s.Matrix([[s.rem(T(j),q,X).coeff(X,i) for i in range(n)]
                     for j in exponents])


def singular():
    # Differentiate quotient determinants using polynomial remainders before
    # any evaluation of equal vector coordinates.
    for E,letters in [
            ((4,3,1,0),(2,-2,0,0)),
            ((6,5,2,1,0),(2,-2,-1,1,1)),
            ((6,3,2,1,0),(2,2,-1,-1,-1))]:
        for j,x in enumerate(letters):
            if abs(x)==2:
                continue
            q=prod(X-y-(Y if i==j else 0) for i,y in enumerate(letters))
            f=rank_rows(len(E),E,q).det().expand()
            assert f.subs(Y,0)==f.diff(Y).subs(Y,0)==0
    q=X*(X**4-5*X**2+5)
    assert rank_rows(5,(6,5,4,1,0),q).rank()<=3
    # Consecutive N and the degree-drop exception N=10.
    for n in range(7,17):
        q=X*(X**4-5*X**2+Y)
        H=rank_rows(5,(n,5,2,1,0),q)
        p=H[0,3 if n%2 else 4]
        assert not H[0,4 if n%2 else 3]
        assert H[1,:]==(5-Y)*H[3,:]
        if n==10:
            assert H.subs(Y,5).rank()<=3
        else:
            j=n//2
            L=j-2+n%2
            t=L//2
            lead=(-1)**t*(1 if L%2==0 else 5*(t+1)-n)
            assert s.degree(p,Y)==t and p.coeff(Y,t)==lead
    # Check tangent slopes at infinity against direct homogenization.
    w=s.symbols("w")
    for j in range(4,18):
        d=j//2
        G=s.expand(T(j)/X**(j%2))
        F=sum(G.coeff(X,2*k)*X**k for k in range(d+1))
        D=s.cancel((F-F.subs(X,Y))/(X-Y))
        H=s.cancel(w**(d-1)*D.subs({X:X/w,Y:1/w}))
        unit=s.cancel((X**d-1)/(X-1))
        assert s.expand(H.subs(w,0)-unit)==0
        # Multiply by X and simplify mod the nonidentity dth roots.
        assert not s.rem(X*(X-1)*H.diff(X).subs(w,0)-d, unit, X)
        assert not s.rem(X*H.diff(w).subs(w,0)-j, unit, X)
    print("Pinned singular witnesses and Chebyshev rank controls passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    smooth()
    singular()
