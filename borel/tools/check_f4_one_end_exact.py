"""Exact arithmetic on the one-missing-end F4 determinant."""
from fractions import Fraction
import sympy as s

if not __debug__:
    raise RuntimeError("Use assertions.")


def zero(e):
    assert s.cancel(e) == 0, e


def curvature():
    t, z, n, a, c = s.symbols("t z n a c")
    b = (4*a+c+n-1)/2
    x = (1-n*z)/(z*z-n*z)
    V = z + 1/z
    # Test cleared edge equality at a root of W.
    weight = (n*z-1)/(z+1) - b + 2*a*(x+2*x**2)/(1+x+x**2)+c*x/(1+x)
    formula = (n+1)/(V+2)-4*a*(V-2*n)/(V**2-3*n*V+3*n**2-1)-c/(V-2*n)
    ratio = s.factor(s.cancel(weight/formula))
    print("Proportionality", ratio)
    zero(ratio-(z*z-1)/(2*z))
    r = Fraction(3,2)
    assert (r**20-1)**2 > 20**2*(r+1)**2*r**19
    assert r > Fraction(21,20)**2
    assert (r-1/r)**2 < Fraction(3,4)
    P = [2,t]
    result = []
    for N in range(2,20):
        P.append(s.expand(t*P[-1]-P[-2]))
        W = s.cancel((P[-1]-2-N*N*(t-2))/(t-2)**2)
        for q,k in s.factor_list(W)[1]:
            if s.degree(q,t) != 2:
                continue
            # Y is (S(x)+S(1/x))/N at an off-unit curvature root.
            Y = s.rem((2+sum(P[1:N]))/s.Integer(N),q,t)
            den = [Y+2,Y-2*N,Y**2-3*N*Y+3*N**2-1]
            assert all(s.rem(u,q,t) != 0 for u in den)
            R = (N+1)*den[1]*den[2]-4*a*den[0]*den[1]**2-c*den[0]*den[2]
            eqs = s.Poly(s.rem(R,q,t),t).all_coeffs()
            sols = s.solve(eqs,(a,c),dict=True)
            assert len(sols)==1
            result.append((N,q,sols[0][a],sols[0][c]))
    assert result == [(4,t**2+4*t+8,s.Rational(-5,8),0),
                      (5,t**2+t+4,s.Rational(-6,5),s.Rational(12,5)),
                      (7,t**2+3*t+4,-1,0)]


def exception(n):
    # Branching from GL3, no alternating determinants or divisions.
    p = 43
    y = 15
    assert (3+2*y+y*y)%p == 0
    def M(n,i,j):
        return sum((n-c)**i*(n+1-a-b)**j*pow(y,n+1-a-b,p)
                   for a in range(1,n+1) for b in (0,1)
                   for c in range(b,a+1))%p
    f = M(n,0,0)
    a = f*M(n,2,0)-M(n,1,0)**2
    b = f*M(n,1,1)-M(n,1,0)*M(n,0,1)
    c = f*M(n,0,2)-M(n,0,1)**2
    g,h = 3+3*y+2*y*y, 2*y+2*y*y
    det = (a*c-b*b)%p
    values = [(f**3*(c*g*g-2*b*g*h+a*h*h)
               -det*((3+2*y*y+y**4)*f-2*i*M(n+4,0,0)))%p for i in (0,1)]
    return f,det,values


def pair():
    # Extract the two leading roots directly in the 3 angular coordinates.
    b,L,h,k,B,C,j,a,t,e = s.symbols("b L h k B C j a t e")
    p,q = s.symbols("p q")
    # After eliminating the normal on the height hyperplane use basis V,W.
    # These are generic symbolic jets of the homogeneous H, not numerical samples.
    H,V,VV = s.symbols("H V VV")
    K = s.Matrix([[VV,a*V],[a*V,(a*a+j)*H]])
    R = s.Matrix([[L*(p+q)*e,b*e],[b*e,k+h*e]])
    # Normalize epsilon^s out, compare t=epsilon^s z and epsilon^(s-1) z.
    det = (t*R-B*C*K).det()
    small = det.subs(e,0)
    large = s.cancel(e*det.subs(t,t/e)).subs(e,0)
    zero(small.subs(t,B*C*(j*H+a*a*(H-V**2/VV))/k))
    zero(large-t*k*(t*L*(p+q)-B*C*VV))
    assert s.degree(small,t)==1 and s.degree(large,t)==2
    for n in range(2,13):
        for shift in (0,1):
            weights = [2*i-(n-shift) for i in range(n-shift+1)]
            assert len(weights)*sum(x*x for x in weights)>sum(weights)**2


def exceptional_limits():
    # Test the A2 log ratios in the special even case M=2.
    for c in range(1,5):
        for shift in (0,1):
            for b in [1-Fraction(4,c),5-Fraction(9,c)]:
                assert 1 != -2*b*shift*Fraction(c+1,c)
    i = s.I
    z = (-1+s.sqrt(3)*i)/2
    zero(s.expand_complex(2*(1+i**2+i**4)/(1+i+i**2)**2)+2)
    r = -z**2  # primitive sixth root
    zero(s.expand_complex(1+r**2+r**4))
    # For n=6, M=3, the shifted A2 character on x(y) has leading
    # order-three coefficient 2j/6 at the sign.
    j = s.symbols("j")
    zero(-(6+2*j)/2*(s.Rational(-2,6)+2/(6+2*j))-2*j/6)


if __name__ == "__main__":
    curvature()
    assert exception(12)==(31,17,[1,21])
    assert exception(24)==(22,18,[19,3])
    pair()
    exceptional_limits()
    print("F4 one-end: curvature, integral conic residues, both scales and sign tests passed.")
