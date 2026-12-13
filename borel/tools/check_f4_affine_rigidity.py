"""Exact algebra for F4_AFFINE_RIGIDITY.md. Run with Python and SymPy."""

import itertools as it

import sympy as q


def same(a, b):
    if isinstance(a, q.MatrixBase):
        assert all(not q.cancel(p) for p in a-b), (a, b)
    else:
        assert not q.cancel(a-b), q.factor(a-b)


def rotation():
    rt = q.sqrt(2)
    r = q.Matrix([[1,1],[1,-1]])/rt
    R = q.diag(r,r)
    same(R**2, q.eye(4))
    E = q.eye(4)
    short = [e for z in E.columnspace() for e in (z,-z)]
    short += [q.Matrix(s)/2 for s in it.product((1,-1),repeat=4)]
    long = [p*E[:,i]+s*E[:,j] for i,j in it.combinations(range(4),2)
            for p,s in it.product((1,-1),repeat=2)]
    assert {tuple((R*t)*rt) for t in short} == {tuple(t) for t in long}
    a,b,h,k = q.symbols("a b h k", positive=True)
    u,v = 2*a,a+b
    th = (u+v)/(u+2*v)
    l = rt*th
    ap,bp,hp,kp = l*R*q.Matrix([a,b,h,k])
    up,vp = 2*ap,ap+bp
    same(q.Matrix([up,vp]),th*q.Matrix([2*v,u]))
    same(up+vp,u+v)
    same(q.Matrix([bp-hp,hp-kp,2*kp,ap-bp-hp-kp]),
         th*q.Matrix([a-b-h-k,2*k,2*(h-k),2*(b-h)]))
    base = q.Matrix([[1,-1],[0,2]]).T/2
    y,w = q.symbols("Y W")
    U,V = base.inv()*r*base*q.Matrix([y*u,y*v*(1+w)])
    same(U/up, y*(1+w)/l)
    same(V/vp/(U/up)-1,-w/(1+w))
    for S,T in it.product((0,1),repeat=2):
        X = h+u/2+v-u*S-v*T
        Y = hp+kp+up*(1-T)+vp*(1-S)
        if not S:
            same(Y,2*th*X)
        elif T:
            same(X.subs(h,a-b),-b)
        else:
            same(X.subs(h,a-b),a)
            same(Y.subs(h,a-b),4*th*a)
    x = q.Symbol("x")
    # Compute E/D^2 in both bases by applying R to the *same* conormal.
    cov = q.Matrix([q.Rational(1,4),q.Rational(2,5)])
    nu = base.T.inv()*q.Matrix([v,-u])

    def curv(ds,vec):
        vals = base.T*vec
        return cov.dot(ds) / sum(cov[i]*ds[i]/vals[i] for i in range(2))**2
    C = curv(q.Matrix([u,v]),nu)
    Cp = curv(q.Matrix([up,vp]),r*nu)
    sub = {a:x/2,b:1-x/2}
    same(C.subs(sub,simultaneous=True),20*(5*x+8)/(5*x-8/x)**2)
    same(Cp.subs(sub,simultaneous=True),
         10*(10+8*x)*(x+2)/((x+1)*(4*x-10/x)**2))
    same(2*(x+1)/(x+2)*(5*x+8)*(4*x-10/x)**2 -
         (10+8*x)*(5*x-8/x)**2,
         -2*(x*x-2)*(4*x*x+9*x+8)*(5*x*x+18*x+10)/(x*x*(x+2)))


def axial():
    z,n,t,m = q.symbols("z n t m")
    U = 1+(n*n-1)*z/6 + t*z**2
    O = z*(1+z)*U.diff(z,2)+(q.Rational(3,2)+2*z)*U.diff(z)-(n*n-1)*U/4
    M = (1+z)*(U+2*z*U.diff(z))**2-n*n*z*U**2-1
    B = (n*n-1)*z**2+(n*n+5)*z+5
    same(q.resultant(O,M,t), z**5*(n*n-1)*(n*n-9)*(n*n-25)*B/144)
    same(q.discriminant(B,z),(n*n-5)**2+20)
    same(m*(4-4*(n*n+5)/(n*n-1)).subs(n,2*m+5),
         -6*m/((m+2)*(m+3)))
    # All m at once: sum sinh((2m+5)s)/sinh s in t and subtract the
    # first two Taylor coefficients. For these sums the factor n is kept.
    y = 2+4*z
    raw = (y**2+y-1-(y+1)*t)/(1-y*t+t**2)
    n1 = 2*t*(1/(1-t)).diff(t)+5/(1-t)
    n2 = 2*t*n1.diff(t)+5*n1
    n3 = 2*t*n2.diff(t)+5*n2
    # U includes 1/n. The coefficients in nU have n(n^2-1)/6 at z.
    g = (1+t)/((1-t)**4*(1-y*t+t*t))
    same(raw-n1-(n3-n1)*z/6,16*z*z*g)
    same(g.diff(z).subs(z,-1)/4,t/((1-t)*(1-t*t)**3))
    # Independent polynomial check of the pin and endpoints.
    b,c,r,u,L = q.symbols("b c r u L")
    initial_U = 5*c*u**4/r+b*u
    same(initial_U.subs(r,-20*c*u**3/b),3*b*u/4)
    same(2*q.Rational(4,5)-2,-q.Rational(2,5))
    same(4*L-(L-1)**2*4/L,8-4/L)
    a = (q.sqrt(3)-1)/2
    same(16*(a+2)**2*(1-a*a),36+24*q.sqrt(3))
    for delta in (-1,1):
        # Evaluate the signed half-root sum on the two torsion components.
        X = q.Symbol("X")
        phi = 2+4+2*delta*(X+1/X)
        for i,j in it.product((1,-1),repeat=2):
            phi += 4*X**((i+j)//2)*delta**((i-j)//2 % 2)
        same(phi,6+8*delta+(4+2*delta)*(X+1/X))


rotation()
axial()
print("F4 affine rigidity: orthogonal exchange, endpoint and curvature identities, "
      "B3 resultant and generating functions, changed pin and axial torsion passed")
