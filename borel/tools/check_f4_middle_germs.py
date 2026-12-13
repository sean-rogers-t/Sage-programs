"""Symbolic checks for F4_MIDDLE_EXACT.md. Run with SymPy."""
import sympy as s
from itertools import product

if not __debug__:
    raise RuntimeError("Use assertions.")


def zero(expr):
    assert s.cancel(expr) == 0, s.factor(expr)


def local():
    z, k, l, p = s.symbols("z k l p")
    A = -l/(1-z)
    H = -l*(l+2)*z/(1-z)**2
    alpha = -(1-z)/(k*z)
    D = -k/(1-z)
    slope = s.cancel((4/z + A*A/H)/A)
    v = s.cancel((-1/z-A*D/H)/(D*slope-1/z))
    zero(v-l*(k-l-2)/(k*(3*l+8)-l*(l+2)))
    # Leading Hessian on the moving attachment zero in the case k divides l.
    M = s.Matrix([[H,A*p],[A*p,p*p*(A*alpha-4/z)]])
    w = s.Matrix([D,-p/z])
    q = s.cancel(z*(w.T*M.inv()*w)[0])
    zero(q-k*(l*l+(2-3*k)*l+4*k*k)/(l*(l*l+(2-3*k)*l-8*k)))
    for K,disc in [(2,80),(3,145)]:
        assert s.discriminant(l*l+(2-3*K)*l-8*K,l) == disc
        for val in (0,2):
            poly = s.Poly(s.cancel(q.subs(k,K)-val).as_numer_denom()[0],l)
            assert all(r <= 0 for r in s.polys.polytools.ground_roots(poly))


def rank_three():
    # Recover the outside root lists of B3 and C3 directly by signed pairs
    # in Euclidean coordinates. z_i = 1/(r_i y^(1/m)).
    for m in (1,2):
        roots = []
        for i in range(3):
            roots.append(tuple(m*int(j == i) for j in range(3)))
            for j in range(i):
                roots.append(tuple(int(l in (i,j)) for l in range(3)))
        assert len(roots) == 6
        assert sorted(sum(a)//m for a in roots) == ([1,1,1,2,2,2] if m==1 else [1]*6)
        a,b,c,y = s.symbols("a b c y")
        r = [a,b,c]
        P,E,R = a+b+c, a*b+a*c+b*c,a*b*c
        def eu(t):
            return sum(t), t[0]*t[1]+t[1]*t[2]+t[0]*t[2], s.prod(t)
        def logco(k):
            total = 0
            for v in roots:
                h = sum(v)//m
                if k%h==0:
                    total += k*h*s.prod(x**(j*(k//h)) for j,x in zip(v,r))
            return total
        if m==1:
            zero(logco(1)-P)
            zero(logco(2)-2*P**2)
            zero(logco(3).subs(c,-a-b)-9*R.subs(c,-a-b))
            zero((logco(4)-16*E**2).subs(c,-a-b))
            continue
        def S(i):
            p,e,_ = eu([x**i for x in r])
            return p*p-e
        for k in (1,2,3):
            zero(logco(k)-k*S(k))
        d = s.Symbol("d")
        U = [1/x+y*x for x in r]
        A,B,C = eu(U)
        shape = s.Poly(s.cancel(R*R*(B**2-A*C+y*(-3*A**2+11*B)+d*y**2)),y)
        L = logco(1)
        zero(shape.nth(0)-L)
        zero(shape.nth(1)-logco(2)-(7*E-2*P**2)*L)
        def red(w):
            return s.rem(s.expand(w),L,c)
        zero(red(logco(2)-4*P*R))
        zero(red(shape.nth(2)-logco(3)-(7*E-2*P**2)*logco(2)
                 +9*P**6-11*P**3*R-(d-42)*R**2))


def threshold():
    C = s.Matrix([[2,-1,0,0],[-1,2,-1,0],[0,-2,2,-1],[0,0,-1,2]])
    for m,l in product([1,2], range(1,7)):
        if m == 1 and l > 1:
            continue
        Cartan = C[:3,:3] if m == 1 else C[1:,1:][::-1,::-1]
        for j in ([l,2*l] if l==m else [l]):
            deg = int(2*(Cartan.inv()*s.Matrix([0,j,0]))[-1])
            assert deg == (4 if m==1 else 2)*j
            assert deg <= 12
            if j==m:
                assert deg == 4


if __name__ == "__main__":
    local()
    rank_three()
    threshold()
    print("F4 middle germs: curvature, contraction, B3 and C3 slow motions, thresholds passed.")
