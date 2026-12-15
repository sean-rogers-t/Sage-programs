"""Second analytic proof, plus the regular F4 extension. Run with SageMath."""
from itertools import product
from sage.all import QQ, PolynomialRing, CartanMatrix, matrix, vector
import audit_f4_axis as f4

R = PolynomialRing(QQ,"z")
z = R.gen()


def positive(p, lo, hi):
    """Exact univariate Sturm test."""
    assert p(lo)>0 and p(hi)>0
    seq = [p,p.derivative()]
    while seq[-1]:
        r = -(seq[-2] % seq[-1])
        seq.append(r / abs(r.leading_coefficient()) if r else r)
    def changes(t):
        signs = [q(t)>0 for q in seq if q(t)!=0]
        return sum(x!=y for x,y in zip(signs,signs[1:]))
    assert changes(lo)==changes(hi)


def estimates():
    t = z
    one = QQ.one()
    cap = QQ(108)/100
    for a,b,c,d in [(2875,1465,8132,873),(2814,1358,7139,728)]:
        p = t-a*t**3/6000+b*t**5/12000-c*t**7/504000+d*t**9/362880
        positive(QQ(64)/100-p,0,cap)
    w = z
    P = 2-QQ(192)/100*w+QQ(733)/1000*w*w-QQ(84)/1000*w**3
    Q = 1-QQ(28)/100*w
    top = QQ(156)/100
    assert cap**2*QQ(4)/3<top
    positive(-P.derivative(),0,top)
    positive(Q,0,top)
    # Exact worst coefficients. Check the two upper envelopes, cancelling
    # their common initial terms to avoid roots at zero.
    a = 2-4*w*QQ(96)/200+6*w**2*293/2400-8*w**3*11/720+10*w**4*97/40320
    b = 1-w*QQ(96)/200+w**2*293/2400-w**3*11/720+w**4*97/40320
    positive((P-a)//w**2,0,top)
    positive((Q-b)//w,0,top)
    for i in range(4):
        h = QQ(i+1)/12
        v = ((QQ(15)/16)**2+h-one/12)*t**2
        lhs = t*(P(v)+QQ(103)/100*h*t**2*Q(v))
        positive(QQ(6)/5*(1-h*t**2/2)-lhs,0,cap)
    print("common derivative and height envelopes passed")


def f4_ratios():
    rows = [(1,)*4]+[tuple(1+int(i==j) for j in range(4)) for i in range(4)]
    vals = [f4.source_moments(v,5) for v in rows]
    A = PolynomialRing(QQ,4,"x")
    x = f4.actual(A.gens())
    c = CartanMatrix("F4")
    for j in range(1,6):
        mat = matrix(QQ,[f4.basis(j,f4.actual(r)) for r in rows])
        coeff = mat.solve_right(vector(QQ,[v[j] for v in vals]))
        p = f4.dot(coeff,f4.basis(j,x))
        if j==1:
            variance = p
            continue
        ratios = []
        for direction in c.columns():
            def der(f):
                return sum(h*f.derivative(y) for h,y in zip(direction,A.gens()))
            n = der(p).dict()
            d = (j*(2*j-1)*variance**(j-1)*der(variance)).dict()
            assert min(d.values())>0 and set(n)<=set(d)
            ratios += [n.get(k,0)/v for k,v in d.items()]
        if j==2:
            assert min(ratios)>=QQ(96)/100
        if j==3:
            assert max(ratios)<=QQ(293)/100
        if j==4:
            assert min(ratios)>=11
        if j==5:
            assert max(ratios)<=97
        print("F4",j,min(ratios),max(ratios))


def f4_small():
    count = 0
    for labels in product(range(1,5), repeat=4):
        x = f4.actual(tuple(v+1 for v in labels))
        variance = (f4.dot(x,x)-39)/13
        if variance>=15:
            continue
        count += 1
        b,q,_ = f4.alternant((1,)*4)
        a,p,_ = f4.alternant(tuple(v+1 for v in labels))
        f,rem = p.quo_rem(q)
        assert not rem
        n = a-b
        prev,now = R.zero(),R.one()
        poly = R.zero()
        for k in range(1,n+1):
            poly += 2*k*f[n+k]/f(1)*now
            prev,now = now,2*z*now-prev
        assert poly(1)==variance
        s = (QQ(196)/100)**2/variance
        endpoint = 1-s/2+s*s/24
        positive(QQ(9)/25*variance-(1-z*z)*poly**2,-1,endpoint)
    assert count==10
    print("F4 compact tail passed in all ten small cases")


if __name__=="__main__":
    estimates()
    f4_ratios()
    f4_small()
