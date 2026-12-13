"""Independent local checks of BC3_MIDDLE_EDGE.md. Run with sage -python.

Construct actual Hessian jets from signed alternation. All computations
are in characteristic zero. The finite jet tests supplement the proof.
"""
from itertools import permutations, product
from sage.all import QQ, CyclotomicField, PolynomialRing, matrix, prod, gcd, binomial


def resultants():
    R = PolynomialRing(QQ, names=('q','n'))
    q,n = R.gens()
    T = (2*q+3)/(q+2)
    m = ((T-1)**2-T*T*n)/2
    A = m*m+4*m-18/q
    B = m*m+2*m*n*T*T+4*n*T*T-m*(T-1)**2
    res = [R(f.numerator()).resultant(q*n*n-18,n) for f in (A,B)]
    assert gcd(*res).is_unit()
    print('Two-cubic obstruction verified, resultant degrees', [f.degree() for f in res])


def roots(l):
    # positive roots in simple coordinates by converting the vector list
    e = [(1,1,1),(0,1,1),(0,0,1)]  # last entry is scaled by l
    return [(l*a,l*b,c) for a,b,c in e]+[
        (a+s*d,b+s*f,(c+s*g)//l)
        for i,(a,b,c) in enumerate(e) for d,f,g in e[i+1:] for s in (1,-1)]


def jets(l,p,q,r,xi,order):
    R = PolynomialRing(xi.parent(), names=('u','y','z'))
    u,y,z = R.gens()
    cap = order+2
    def cut(f,d=cap):
        return R({k:v for k,v in R(f).dict().items() if sum(k)<=d})
    def power(a):
        return sum(binomial(a,i)*u**i*xi**(a-i) for i in range(min(a,cap)+1))
    k = (2*p+2*q+l*r,2*q+l*r,l*r)
    f = R.zero()
    for perm in permutations(range(3)):
        inv = sum(i>j for h,i in enumerate(perm) for j in perm[h+1:])
        for signs in product((-1,1), repeat=3):
            v = [s*k[i] for i,s in zip(perm,signs)]
            b,a,c = (k[0]-v[0])//2,(sum(k[:2])-sum(v[:2]))//2,(sum(k)-sum(v))//(2*l)
            if b+c<=cap:
                f += (-1)**inv*prod(signs)*power(a)*y**b*z**c
    for b,a,c in roots(l):
        den = 1-power(a)*y**b*z**c
        t = den.constant_coefficient()
        h = 1-den/t
        g = R.one()
        for _ in range(cap):
            g = 1+cut(h*g)
        f = cut(f*g/t)
    ay = QQ(k[0]-4-l)/2
    ai = QQ(k[0]+k[1]-6-2*l)/2
    az = QQ(sum(k)-6-3*l)/(2*l)
    def deriv(f,i):
        return (u+xi,y,z)[i]*f.derivative((u,y,z)[i])-(ai,ay,az)[i]*f
    # Truncate entries BEFORE forming a small determinant.
    M = matrix(R,3,3,lambda i,j: cut(deriv(deriv(f,i),j),order))
    return R, cut(M.det(),order), ay, az


def test_B():
    for p,q,r in product((2,3,4,5),(2,3,4,5,6,8),(2,3,4,5)):
        R,j,a,b = jets(1,p,q,r,QQ(-1),3 if q%2==0 else 2)
        w,y,z = R.gens()
        E = b*b*y+a*a*z
        if q%2:
            tau = 1+QQ(4)/(q*q-1)
            Q = ((w-y-z)*E+(6-4*(p==2)-tau)*b*b*y*y
                 +(2-4*(r==2)-tau)*a*a*z*z+2*tau*a*b*y*z)
        else:
            B = -QQ(2)/q if p==2 else 1
            C = -1-QQ(2)/q if r==2 else 0
            Q = (w*w*E+w*(4*B*b*b*y*y+4*C*a*a*z*z-(b-a)**2*y*z)
                 -QQ(18)/q*((p==3)*b*b*y**3+(r==3)*a*a*z**3))
        assert j and Q and j*Q.lc()==Q*j.lc(),(p,q,r,j,Q)
    print('96 B3 middle-edge initial forms verified')


def test_C():
    xi = CyclotomicField(3).gen()
    for p,q,r in product((2,3),(3,6),(3,4,6,8)):
        R,j,a,b = jets(2,p,q,r,xi,4)
        u,y,z = R.gens()
        # Along y=0 the root x differs from xi by O(z^4), or agrees
        # exactly in the inactive cases. Thus the pure z^3 leading
        # coefficient of j_u tests L at the implicit root as well.
        g = j.derivative(u)(0,0,z)
        assert g and set(tuple(k) for k in g.dict())=={(0,0,3)}
    print('16 C3 primitive cube edge orders verified')


if __name__=='__main__':
    resultants()
    test_B()
    test_C()
