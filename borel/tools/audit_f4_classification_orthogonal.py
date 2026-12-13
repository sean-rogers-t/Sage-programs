"""Checks for the perpendicular single-wall calculation in the F4 audit.

Uses exact rational polynomial arithmetic. The finite cutoff comes from
the proved intersection length 25 and the degree obstruction 2a-1.
"""
from itertools import product
from math import gcd
import sympy as S


def small_heights():
    x = S.Symbol("x")
    for chart, coeff, total, retained in (
            ("B3",(2,4,3),5,4), ("C3",(1,2,3),31,8)):
        count = tested = 0
        for d in product(range(1,14), repeat=3):
            h = sum(a*b for a,b in zip(coeff,d))
            if h > 13:
                continue
            count += 1
            a,b,c = [v+1 for v in d]
            if chart == "B3":
                a *= 2
                b *= 2
            old = (c,b+c,a+b+c)
            scale = gcd(gcd(a,b),c)
            if scale == 1:
                # Both bases would be pinned axes.
                continue
            tested += 1
            K = [t//scale for t in old]
            # Shift the third angle by minus the first base angle.
            # Divide det(K,K^3,S) by product(K_i) sin(angle).
            J = S.Poly(sum(
                (K[(i+1)%3]**2-K[(i+2)%3]**2)*S.chebyshevu(v-1,x)/v
                for i,v in enumerate(K)),x,domain=S.QQ)
            assert not J.is_zero
            T = J.gcd(J.diff())
            for sign in (1,-1):
                while T.eval(sign)==0:
                    T = T.exquo(S.Poly(x-sign,x,domain=S.QQ))
            assert T.degree() == 0, (chart,d,old,h,T.factor_list())
        assert (count,tested) == (total,retained)
        print(chart, "weight triples through height 13",count,"gcd checks",tested)


def polars():
    X,Y,T = S.symbols("X Y T")
    t = S.Matrix([X,Y,T])
    a,b,c = S.symbols("a b c")
    for C in [Y*(X**2-Y**2), X*Y*(X+Y)]:
        assert not S.Poly(S.hessian(C,(X,Y)).det(),X,Y).is_zero
        assert S.discriminant((C*(X**2+Y**2)).subs(X,1),Y) != 0
        r = X**2+Y**2
        H = C*(r-10*T**2)
        assert S.expand(S.diff(H,T,2)+20*C)==0
        assert all(S.expand(S.diff(H,T,V)+20*T*S.diff(C,V))==0 for V in (X,Y))
        assert S.expand(t.dot(t.applyfunc(lambda V:S.diff(H,V)))-5*H)==0
        Q = r-10*(a*X+b*Y)**2/c**2
        assert S.factor(S.hessian(Q,(X,Y)).det()-4*(1-10*(a*a+b*b)/c**2))==0

    x,y,z = S.symbols("x y z")
    # Angular absolute coordinate triples and triangle margins.
    for chart, ang in (
            ("B3",(x+y,x+z,y+z)),
            ("C3",(2*x,2*x+2*z+y,2*x+y))):
        margins=[S.expand(sum(ang)-2*u) for u in ang]
        assert margins == ([2*z,2*y,2*x] if chart=="B3"
                           else [2*x+2*y+2*z,-2*z+2*x,2*x+2*z])
    print("Angular polar identities and target margins passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    small_heights()
    polars()
