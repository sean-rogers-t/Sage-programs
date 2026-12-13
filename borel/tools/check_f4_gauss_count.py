"""Logarithmic elimination identities and Gauss degrees from F4_GAUSS_COUNT."""

import sympy as s

T, C, h, x, y, t, a, b = s.symbols("T C h x y t a b")
zero = lambda expr: s.cancel(expr) == 0


def diagonal(f, r):
    return (r**2-4)*s.diff(f, r, 2)+r*s.diff(f, r)


def few_letters():
    a2 = T**2+C**2+1+T*C+T+C
    # Last letter set equal to one; use angular derivatives before setting it.
    eq = (T*(T+C+1+T)-(T+C+2), C*(T+C+1+C)-(T+C+2))
    for q in ((1,1),(1,-s.Rational(3,2)),(-s.Rational(3,2),1),
              (-s.Rational(2,3),-s.Rational(2,3))):
        point = dict(zip((T,C),q))
        assert all(zero(f.subs(point)) for f in eq)
        assert s.Matrix(eq).jacobian([T,C]).det().subs(point) != 0
        assert a2.subs(point) != 0

    assert zero(diagonal(s.log(T), T)-4/T**2)
    assert zero(diagonal(s.log(T**2-1),T)-4*(T**2+2)/(T**2-1)**2)
    diag = diagonal(s.log(T)-h*h*s.log(T**2-1),T)
    assert zero(diag.subs(h,(1-T**2)/(2*T**2))-(3*T**2-2)/T**4)
    c1, c2 = y-1, -1-y
    G = c1/(1+c1*t)+c2/(1+c2*t)
    for g, root in [(G,1/(1-y*y)),(G+2/(1+h*t),(h+1+y*y)/((h+1)*(1-y*y)))]:
        assert zero(g.subs(t,root))
        assert not zero(g.diff(t).subs(t,root))
        assert all(not zero(d.subs(t,root)) for d in (1+c1*t,1+c2*t,1+h*t))
    assert not zero(root-(h+1)/(h+1-y*y))
    r = -(a*x+b*y)/((a+b)*x*y)
    assert zero(a*x/(1+x*r)+b*y/(1+y*r))
    assert zero(a*(1+y*r)/(b*(1+x*r))+y/x)
    print("A2 points, simple and limiting A1 equations passed")


def b2_values():
    P, R = 1+T*C, T+C
    for f, asym, eig in [
        (s.log(P)+h*s.log(R),(h+1)*(5*h+8)/3, (-(h+2)*(5*h+8)/2,(5*h+8)/2)),
        (s.log(P)-h*h*s.log(R),(h+1)*(h+4)/3, (-(h+2)*(h+4)/2,-(h**2-4*h-8)/2)),
    ]:
        at = -(4+h)/(2*(1+h))
        assert zero(diagonal(f,C).subs({C:at,T:2})-asym)
        for sign, want in zip((1,-1), eig):
            expr = diagonal(f,T)+sign*(T*T-4)*s.diff(f,T,C)
            assert zero(s.factor(expr.subs(C,T)).subs(T**2,-h/(2+h))-want)
    p = s.log(P)+h*s.log(R)
    assert zero(p.diff(C).subs({C:at,T:2}))
    assert zero(s.factor(p.diff(C).subs(C,T)/T).subs(T**2,-h/(2+h)))
    print("B2 covering points and both translated Hessian tests passed")


def independent_elimination():
    # Compute the actual polynomial ideal for generic numerical normals
    # in the spin cover. Remove both denominator loci as well as u v=0.
    u, v, z = s.symbols("u v z")
    du, dv = lambda f:u*f.diff(u), lambda f:v*f.diff(v)
    U, V = u+1/u, v+1/v
    for P, Q, weight, expected in [
        (U,U*V,3,2), (U,(U**2-1)*V,3,5), (1+U*V,U+V,s.Rational(3,2),10)
    ]:
        # Numerical rational examples only; the general bounds are in the proof.
        A = weight*P+7*du(P)+11*dv(P)
        B = -Q+7*du(Q)+11*dv(Q)
        equations = [s.cancel(d(A)*B+weight*A*d(B)).as_numer_denom()[0] for d in [du,dv]]
        den = s.cancel(A*B*P*Q).as_numer_denom()[0]
        basis = s.groebner(equations+[1-z*u*v*den],z,u,v,order="grevlex",domain=s.QQ)
        lm = [tuple(p.LM(order=basis.order)) for p in basis.polys]
        assert basis.is_zero_dimensional
        seen = set()
        todo = [(0,0,0)]
        while todo:
            m = todo.pop()
            if m in seen or any(all(a>=b for a,b in zip(m,r)) for r in lm):
                continue
            seen.add(m)
            for j in range(3):
                todo.append(tuple(a+(i==j) for i,a in enumerate(m)))
        count = len(seen)
        assert count == expected*(2 if expected==10 else 4), count
        print("Saturated angular quotient length and original Gauss degree", count, expected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    few_letters()
    b2_values()
    independent_elimination()
