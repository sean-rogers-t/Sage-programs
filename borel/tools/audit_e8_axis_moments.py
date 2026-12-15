"""Exact moments of the E8 character restricted to the omega_1 axis."""
from math import factorial, comb
from sage.all import QQ, PolynomialRing, matrix, vector, WeylCharacterRing
import check_e8_weyl_parity as e8


def sample(x, n):
    h, p, _ = e8.alternant(x)
    c = [sum(v*(i-h)**(78+2*j) for i,v in enumerate(p)) for j in range(n+1)]
    return [QQ(c[j])*factorial(78)*factorial(2*j)/(c[0]*factorial(78+2*j))
            for j in range(n+1)]


def basis(j, x):
    q = e8.norm(x)
    out = [q**j]
    if j >= 4:
        out.append(q**(j-4)*sum(e8.dot(a,x)**8 for a in e8.roots))
    if j >= 6:
        out.append(q**(j-6)*sum(e8.dot(a,x)**12 for a in e8.roots))
    return out


def coefficients(n):
    tests = [e8.ones, (2,1,1,1,1,1,1,1), (1,1,1,1,1,1,1,2)]
    values = [sample(x,n) for x in tests]
    coeff = []
    for j in range(n+1):
        a = matrix(QQ,[basis(j,x) for x in tests])
        assert a.rank()==a.ncols()
        coeff.append(a.solve_right(vector(QQ,[b[j] for b in values])))
        print("coeff", 2*j, coeff[-1], flush=True)
    return values[0], coeff


EXACT = [
    (QQ(1), QQ(1)),
    (QQ(74)/25, QQ(372)/125),
    (QQ(3242)/225, QQ(7688)/525),
    (QQ(6540757)/67500, QQ(2849598523)/28471500),
    (QQ(11162267)/13500, QQ(18220145809)/20879100),
    (QQ(258502912771)/30375000, QQ(244283408689862407)/26472743757000),
]
LOOSE = [(1,1), ('2959/1000','2977/1000'), ('1440/100','1465/100'),
         ('9689/100','10010/100'), (826,873)]


def tiny_modules(b, coeff):
    """Verify interpolation independently with actual E8 weight multiplicities."""
    n = len(coeff)-1
    w = WeylCharacterRing("E8", style="coroots")
    axis = w.fundamental_weights()[1]
    # rho denominator product of sinhc factors.
    R = PolynomialRing(QQ, "t")
    t = R.gen()
    den = R.one()
    for root in e8.roots:
        h = QQ(root[0])/2
        den = (den * sum((h*t)**(2*j)/factorial(2*j+1)
                         for j in range(n+1))).truncate(2*n+1)
    assert b == [den[2*j]*factorial(2*j) for j in range(n+1)]
    for i in (1,8):
        char = w(w.fundamental_weights()[i])
        x = tuple(1+int(k==i) for k in range(1,9))
        values = [(a.scalar(axis), v) for a,v in char.weight_multiplicities().items()]
        m = [sum(v*QQ(u)**(2*j) for u,v in values)/char.degree() for j in range(n+1)]
        for j in range(n+1):
            expected = sum(comb(2*j,2*k)*m[k]*b[j-k] for k in range(j+1))
            assert e8.dot(coeff[j], basis(j,x)) == expected
    print("rho product and actual fundamental modules agree", flush=True)


def univariate_check(b, coeff, variables):
    """Avoid high-degree shifts; keep Q and S8/Q^4 separate."""
    q = e8.norm(variables)
    s = basis(4,variables)[1].dict()
    ratios = [s.get(i,0)/v for i,v in (q**4).dict().items()]
    assert (min(ratios),max(ratios)) == (QQ(57)/4, QQ(39)/2)
    R = PolynomialRing(QQ, "z")
    z = R.gen()
    assert min(sum(row) for row in e8.B.rows()) == 29
    for r in (min(ratios),max(ratios)):
        # z=620/(Q-620); divide each term by the corresponding variance power.
        m = []
        for j in range(6):
            c = coeff[j][0] if j<4 else coeff[j][0]+r*coeff[j][1]
            v = c*(62*(1+z))**j
            m.append(v-sum(comb(2*j,2*k)*m[k]*b[j-k]*(z/10)**(j-k)
                           for k in range(j)))
            if j:
                low,hi = map(QQ,LOOSE[j-1])
                cap = QQ(620)/(2480+4*29+2-620)
                for p in (m[j]-low, hi-m[j]):
                    # Bernstein coefficients on [0,cap].
                    assert all(sum(p[l]*cap**l*comb(k,l)/comb(j,l)
                                   for l in range(k+1)) >= 0 for k in range(j+1))
    # At lambda=rho use the univariate product of independent symmetric
    # binary root choices given by the doubled Weyl denominator.
    poly = R.one()
    for root in e8.roots:
        poly *= (1+z**root[0])/2
    assert poly.degree()==92
    for j in range(1,6):
        m = sum(v*(k-46)**(2*j) for k,v in enumerate(poly))/30**j
        low,hi = map(QQ,LOOSE[j-1])
        assert low <= m <= hi
    print("second proof through order 10 passed", flush=True)


def prove(n=6):
    b, coeff = coefficients(n)
    R = PolynomialRing(QQ, names=tuple("y%d"%i for i in range(8)))
    tiny_modules(b, coeff)
    univariate_check(b, coeff, R.gens())
    x = tuple(2+y for y in R.gens())
    m = []
    for j in range(n+1):
        p = e8.dot(coeff[j], basis(j,x))
        m.append(p-sum(comb(2*j,2*k)*m[k]*b[j-k] for k in range(j)))
        if j:
            d = m[1]**j
            assert len(d.dict()) == comb(8+2*j,8)
            assert all(v>0 for v in d.coefficients())
            a = m[j].dict()
            ratios = [a.get(k,0)/v for k,v in d.dict().items()]
            assert (min(ratios),max(ratios)) == EXACT[j-1]
            if j==1:
                assert m[1]==(e8.norm(x)-620)/62
                assert m[1].constant_coefficient()==30
            print("M",2*j,len(ratios),min(ratios),max(ratios),
                  float(min(ratios)),float(max(ratios)),flush=True)
    return m


if __name__ == "__main__":
    prove()
