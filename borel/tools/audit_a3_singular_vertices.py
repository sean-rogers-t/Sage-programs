"""Independent local checks for the A3 adjacent and two-end proofs.

Run with python (SymPy) or sage -python. All coefficient tests are exact.
"""
import sympy as S

a, h, x, y, z, t, u, v, X = S.symbols('a h x y z t u v X')


def equal_vertex():
    """Check both rank-one corrections *before* using log Hessians."""
    w, r = X/u, X/v
    for d, l in [(a, (u**2+v**2+w**2+r**2)/2+X),
                 (S.Integer(1), X-((u+v)**2+(w+r)**2)/2)]:
        # Jet of character after monomial removal, reconstructed from
        # complete-symmetric Pieri product using total step grading.
        first = u+v+w+r
        q = X+(u+v)*(w+r)
        if d == a:
            q += u*u+u*v+v*v+w*w+w*r+r*r
        assert S.expand(q-first**2/2-l) == 0
        f = 1+first+q
        V = [u,v,X]

        def D(i,g):
            return V[i]*S.diff(g,V[i])-(d*g if i==2 else 0)
        for sign in [1,-1]:
            sub = {u:t,v:sign*t,X:-t*t}
            H = S.Matrix(3,3,lambda i,j:D(i,D(j,f)).subs(sub).expand())
            h22 = H[2,2].subs(t,0)
            assert h22 == d*d
            c = H[0,1].coeff(t,2)-H[0,2].coeff(t,1)*H[1,2].coeff(t,1)/h22
            expect = 4-(1-2*d)**2/d**2 if d == a else 1
            assert S.cancel(c-sign*expect)==0


def resonance():
    """First derivative of residual scalar at c=a+4.

    Differentiate L from L = (S_a - x^a)/S_a. The value of x^a/S_a
    comes from D log S_a. The second derivative of log L at the edge
    needs only (D log S_a)'=0.
    """
    p = h+a/2
    b,c = a+2,a+3
    T = S.factor(a*(a+2)/(4*h)-h)
    x0 = S.factor((T+1)/(T-1))
    Y = S.factor(1-(a+(1/x0-1)*p)/(a+1))  # x^a/S_a
    L,L1,L2 = [S.factor(e) for e in (1-Y,-Y*(a-p),-Y*(a-p)**2)]
    v0 = S.factor(L1/L)
    v1 = S.factor(L2/L-v0**2)
    assert S.cancel(v0+S.Rational(1,2)+h/(a+2))==0
    P2 = S.factor(-h*(1-T**2)/2)
    K = S.factor(L-Y/x0-L**2/2)
    K1 = S.factor(L1-(Y*(a-p)-Y)/x0-L*L1)
    N,N1 = 1+1/x0,-1/x0
    R = S.factor(-b*L*v1**2/P2+b*S.factor(2*K1-4*K*v0)/L+(c-c*c/b)*S.factor(N1-v0*N))
    # Negative control. The discarded local first-order test is ZERO.
    assert R==0
    # The split-facet test actually used in the proof. Frozen q in
    # the displacement derivative, retaining the full pole contribution.
    q = (p+1)/b
    assert S.cancel(q+v0)==0
    pole = S.factor(q**2+(q-1)**2/x0-L2-2*q*L1-q*q*L)
    assert S.cancel(pole-a*(a-2*h+2)*(a+2*h+2)**2/(4*b*b*(a+2*h)))==0


def adjacent_minus():
    """Direct characteristic determinant at the delicate edge x=-1."""
    # Four-letter numerator via actual alternant, then graph jets.
    for P,Q in [(2,2),(4,2),(4,3),(6,4),(2,5)]:
        U = S.Rational(P-1+2*(Q-1),4)
        A = U+S.Rational(P-1,2)
        # Build Schur by Jacobi-Trudi, two rows.
        h = [S.Integer(1)]+[S.Integer(0)]*(P+Q)
        for letter in (1,x,x*y,x*z):
            for i in range(1,len(h)):
                h[i] = S.expand(h[i]+letter*h[i-1])
        f = S.cancel((h[P+Q-2]*h[Q-1]-h[P+Q-1]*h[Q-2])/x**(Q-1))
        # Truncate in y,z only.
        f = sum(c*y**j*z**k for (j,k),c in S.Poly(f,y,z).terms() if j+k<=3)
        assert f.diff(x).subs({x:-1,y:0,z:0}) == P//2
        V = [x,y,z]
        def D(i,g):
            return V[i]*S.diff(g,V[i])-[A,U,U][i]*g
        H = S.Matrix(3,3,lambda i,j:S.series(D(i,D(j,f)).subs(
            {x:-1+t*u,y:t*y,z:t*z}),t,0,4).removeO().expand())
        # w=f/(P/2) has first jet u under this substitution.
        j = S.Poly(H.det(),t)
        assert all(j.nth(i)==0 for i in range(3))
        B = 1 if Q!=2 else -S.Rational(2,P)
        target = u*u*(y+z)+4*B*u*(y*y+z*z)
        if Q==2:
            target += y*z*(y+z)*S.Rational(2,P)
        if Q==3:
            target -= (9*(y**3+z**3)+y*z*(y+z))*S.Rational(2,P)
        assert S.cancel(j.nth(3)/target).is_Rational and j.nth(3)!=0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    equal_vertex()
    print('Both equal-label vertex jets passed.',flush=True)
    resonance()
    print('Vanishing local derivative and nonvanishing facet coefficient passed.',flush=True)
    adjacent_minus()
    print('Five direct adjacent edge characteristic jets passed.')
