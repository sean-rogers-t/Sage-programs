"""Independent F4 determinant checks. Run sage -python.

Enumerate the full two signed orbit sums in simple coordinates.
For central persistence compute the two-node character by polynomial
division and exclude its moving curvature factor by exact gcd. For the
two scales compare the full Hessian determinant against the one-variable
predictions of the note. No Schur complement is used in forming it.
"""
from functools import lru_cache

from sage.all import (QQ, ZZ, CartanMatrix, RootSystem, CyclotomicField,
                      PolynomialRing, PowerSeriesRing, vector, matrix, prod)

from check_bc_special_end import ratios

C = CartanMatrix("F4")
roots = [tuple(map(ZZ, a.to_vector()))
         for a in RootSystem("F4").root_lattice().positive_roots()]


@lru_cache(None)
def orbit(labels):
    top = C.inverse()*vector(ZZ, labels)
    todo = [(top, 1)]
    seen = {}
    while todo:
        v, sign = todo.pop()
        deficit = tuple(map(ZZ, top-v))
        if deficit in seen:
            assert seen[deficit] == sign
            continue
        seen[deficit] = sign
        for i, d in enumerate(C*v):
            w = vector(QQ, tuple(v))
            w[i] -= d
            todo.append((w, -sign))
    assert len(seen) == 1152
    return tuple(seen.items())


def jets(rows, t, wt, prec):
    R = t[0].parent()
    e = R.gen()
    g, d, H = R.zero(), vector(R,4), matrix(R,4)
    for a, sign in rows:
        deg = sum(i*j for i,j in zip(a,wt))
        if deg >= prec:
            continue
        term = sign*e**deg*prod(x**p for x,p in zip(t,a))
        g += term
        for i, v in enumerate(a):
            d[i] += term*v
            for j,w in enumerate(a):
                H[i,j] += term*(v*w)
    return g.add_bigoh(prec), d, H


def actual(labels, b, t, wt, prec):
    f,d,H = jets(orbit(labels),t,wt,prec)
    g,a,B = jets(orbit((1,1,1,1)),t,wt,prec)
    P = f/g
    D = (d-P*a)/g
    return matrix(4,4,lambda i,j:
                  (H[i,j]-P*B[i,j]-D[i]*a[j]-D[j]*a[i])/g
                  -b[i]*D[j]-b[j]*D[i]+b[i]*b[j]*P).det()


def moving_test(g, x, z, zeta, Ly, Lu, bx, by, bz, bu):
    # Polynomial multiple of log Hessian. Remove the exact binomial
    # and pure z power from the remaining possible curvature factor.
    dx = lambda f: x*f.derivative(x)
    dz = lambda f: z*f.derivative(z)
    a = g*dx(dx(g))-dx(g)**2
    b = g*dx(dz(g))-dx(g)*dz(g)
    c = g*dz(dz(g))-dz(g)**2
    F, rem = (a*c-b*b).quo_rem(g*z*(x-zeta))
    assert not rem
    if F(zeta,0):
        return "unit"
    assert F.derivative(x)(zeta,0)
    k = lambda f: a*dz(f)-b*dx(f)
    M = (g*(by*Lu*k(Ly)+bu*Ly*k(Lu))
         - (g*(bz*a-bx*b)-k(g))*Ly*Lu)
    assert F.gcd(M)(zeta,0)
    return "moving factor excluded by gcd"


def check(delta, P, p, q, h, order):
    # Positional labels in the note's order x,y,z,u.
    I = (1,0,2,3) if delta==2 else (2,3,1,0)
    def usual(v):
        return tuple(v[I.index(i)] for i in range(4))
    labels = usual((P,p,q,h))
    ix,iy,iz,iu = I
    b = C.inverse()*vector(ZZ,[t-1 for t in labels])
    bx,by,bz,bu = (b[i] for i in I)
    K = CyclotomicField(order)
    a = K.gen()
    zeta = a**(-delta)
    m = -C[ix,iz]
    assert zeta**P == zeta**p == zeta**(m*q) == 1 and zeta**(m*h) != 1
    R = PolynomialRing(K,names=("x","z"))
    x,z = R.gens()
    # Check the cancellation even with y free.
    grouped = {}
    for v, sign in orbit(labels):
        if not v[iu]:
            key = (v[iy],v[iz])
            grouped[key] = grouped.get(key,0)+sign*zeta**v[ix]
        else:
            assert v[iu] >= h
    assert not any(grouped.values())
    def face(lab):
        return sum(sign*x**v[ix]*z**v[iz] for v,sign in orbit(lab)
                   if not v[iy] and not v[iu])
    g, rem = face(labels).quo_rem(face((1,1,1,1)))
    assert not rem and not g(zeta,z)
    def layer(i,j):
        return sum(x**v[ix]*z**v[iz] for v in roots if v[i]==1 and not v[j])
    Ly, Lu = layer(iy,iu), layer(iu,iy)
    if delta==2:
        assert Ly == 1+x+x*z+(x+x*x)*z*z
        assert Lu == 1+z+x*z+x*z*z
    else:
        assert Ly(zeta,0) and Lu(zeta,0)
    status = moving_test(g,x,z,zeta,Ly,Lu,bx,by,bz,bu)
    cube_or_sign = (delta==2 and zeta==-1) or (delta==1 and zeta**3==1)
    assert (status != "unit") == cube_or_sign

    # Independent determinant comparison. At z=a/T use one free letter.
    e0 = QQ(delta*P)/2
    E = [e0,e0+q,e0+q+h]
    T,Y,W = map(K,[5,2,3])
    r,H,J,*_ = ratios(delta,E,2,K,a,T)
    S = r*W**h
    dy,dw = Ly(zeta,a/T),T*Lu(zeta,a/T)
    assert dy and dw and J
    B = PowerSeriesRing(K,"eps")
    eps = B.gen()
    def compare(M, slow):
        lead = 2*M*h-(not slow)
        power = M*h-(not slow)
        prec = lead+2
        fast = S*h*h*by**2/(bu**2*dy*Y+by**2*dw*W*int(M==1))
        common = None
        for v in range(5):
            t = (a*(1+v*eps**power)).add_bigoh(prec)
            vals = usual([t**(-delta),B(Y),t/T,B(T*W)])
            wt = usual([0,1,0,M])
            det = actual(labels,b,vals,wt,prec)
            assert det.valuation()>=lead and det.precision_absolute()>lead
            expected = v-S*H/J if slow else v*(v-fast)
            if not expected:
                assert not det[lead]
            else:
                if common is None:
                    common = det[lead]/expected
                assert common and det[lead] == common*expected
        assert common
    compare(1,False)
    compare(1,True)
    compare(3,False)
    print(labels, "center",ix+1,status,"and full motions passed")


def main():
    # Long sign, both pure orders and both constant/nonconstant A.
    check(2,2,2,2,3,4)
    check(2,4,2,4,3,4)
    # Short cube, including constant A.
    check(1,3,3,3,2,3)
    check(1,6,3,3,2,3)
    # Nonzero layers on both sides.
    check(2,3,3,3,2,3)
    check(1,4,4,2,3,4)


if __name__ == "__main__":
    main()
