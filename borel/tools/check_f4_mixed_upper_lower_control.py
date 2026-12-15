"""Independent lower string control for F4_MIXED_EDGES §2. Python + SymPy."""
import sympy as S
from check_f4_mixed_upper import orbit


def check(h):
    # Chain order p,i,q,r. Work in the full Weyl group and keep p-deficit zero.
    k = 2//h
    C = S.ImmutableMatrix([[2,-1,0,0],[-1,2,-h,0],[0,-k,2,-1],[0,0,-1,2]])
    _, W = orbit(C)
    n, v, x, z, L, M, Y, t = S.symbols('n v x z L M Y t')
    shifted = S.Matrix([n,v+1,1,1])
    floor = {n:2,v:3}
    roots = set()
    inv = C.inv()
    for w in W:
        A = inv*w*C
        for j in range(4):
            b = tuple(A[:,j])
            if min(b)>=0:
                roots.add(b)
    assert len(roots)==24
    first, second = [], []
    for p, i, q, r in roots:
        if p or q not in (1,2):
            continue
        (first if q==1 else second).append(x**i*z**(q-2*r))
    D1 = sum(first)
    D2 = (D1**2+sum(y**2 for y in first))/2 + sum(second)
    numer=[0,0,0]
    for w in W:
        if min(w[1,:])<0 or min(w[3,:])<0:
            continue
        H = w*shifted
        diff = (inv*(shifted-H)).applyfunc(S.expand)
        p, i, q, r = diff
        if p:
            continue
        assert q.coeff(v)>=0 and q.coeff(n)>=0
        if q.subs(floor)>2:
            continue
        # No hidden changes of x cost for the first two q layers.
        assert i==0 and q in (0,1,2)
        assert H[1]==v+1+h*q
        a = int(H[3]-1)
        # S_{v+hq}(x) becomes S_{hq}(x) since x^v=1 and x != 1.
        numer[q]+=w.det()*sum(x**j for j in range(h*q+1))*sum(z**(a-2*j) for j in range(a+1))
    assert numer[0]==1 and S.cancel(D1+numer[1])==0
    f2 = S.cancel(D2 + D1*numer[1] + numer[2])
    expect = -x*(h-1)*(1+x+x*x)*(z**2+1+z**-2)
    assert S.cancel(f2-expect)==0
    # At z=i the pure angular equation is tested after removing its displacement coefficient.
    dz = lambda f:z*f.diff(z)
    dz2 = lambda f:dz(dz(f))
    T1 = -v*x/(1-x)
    Hxx = -v*(v+2)*x/(1-x)**2
    a = sum(x**j for j in range(h))
    equation = dz2(f2) - (T1*a*dz(z+1/z))**2/Hxx
    assert S.cancel(equation.subs(z,S.I)/(4*x*a*a) -
                    (2*(h-1)*(1+x+x*x)/(a*a)-v/(v+2)))==0
    print("All-label lower-string layer and pole equation pass, h =",h)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for h in (1,2):
        check(h)
