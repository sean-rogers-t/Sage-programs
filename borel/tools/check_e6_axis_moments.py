"""Sharp E6 self-dual moments on omega_1+omega_6.

Two exact interpolation calculations and a common-denominator certificate.
Run with sage -python and assertions enabled.
"""

from collections import Counter
from fractions import Fraction
from math import comb, factorial

from sage.all import (
    CartanMatrix, PolynomialRing, QQ, RootSystem, WeylCharacterRing,
    WeightedIntegerVectors, matrix, vector,
)


def invariant_dimension(A, variables, degree):
    """Upper bound by imposing the four explicit Weyl symmetries."""
    R = variables[0].parent()
    powers = [tuple(int(x) for x in v)
              for v in WeightedIntegerVectors(degree,[1]*4)]
    idx = {a:i for i,a in enumerate(powers)}
    equations = matrix(QQ,4*len(powers),len(powers),sparse=True)
    b,c,d,e = variables
    for j,op in enumerate([(0,5),(1,),(2,4),(3,)]):
        x = vector([b,c,d,e,d,b])
        for i in op:
            x -= x[i]*A.row(i)
        assert x[0]==x[5] and x[2]==x[4]
        subs = x[:4]
        for k,a in enumerate(powers):
            f = R.one()
            for v,t in zip(subs,a):
                f *= v**t
            f -= R.monomial(*a)
            for p,h in f.dict().items():
                equations[j*len(powers)+k,idx[tuple(p)]] = h
    return len(powers)-equations.rank()


def full_quartic():
    # Polarization requires the quartic on all directions, including those
    # outside the four-dimensional self-dual label space.
    A=CartanMatrix("E6")
    R=PolynomialRing(QQ,6,"v")
    x=vector(R.gens())
    powers=[tuple(map(int,p)) for p in WeightedIntegerVectors(4,[1]*6)]
    pos={p:i for i,p in enumerate(powers)}
    D=matrix(QQ,6*len(powers),len(powers),sparse=True)
    for i in range(6):
        y=x-x[i]*A.row(i)
        for j,p in enumerate(powers):
            f=-R.monomial(*p)
            h=R.one()
            for v,k in zip(y,p):
                h*=v**k
            for q,c in (f+h).dict().items():
                D[i*len(powers)+j,pos[tuple(q)]]=c
    assert D.rank()==len(powers)-1


def denominator_and_rows():
    A = RootSystem("E6").ambient_space()
    roots = list(A.positive_roots())
    simple = A.simple_roots()
    w = A.fundamental_weights()
    axis = w[1]+w[6]
    assert axis.scalar(axis)==4
    n = sum(bool(axis.scalar(r)) for r in roots)
    assert n==24
    orbit = {axis}
    todo = [axis]
    while todo:
        v = todo.pop()
        for r in simple.values():
            u = v-v.scalar(r)*r
            if u not in orbit:
                orbit.add(u)
                todo.append(u)
    assert len(orbit)==270
    angles = []
    for u in orbit:
        perpendicular = [r for r in roots if not r.scalar(u)]
        assert len(perpendicular)==12
        sign = (-1)**sum(int(r.scalar(u)<0) for r in roots)
        angles.append((u,sign,perpendicular))
    R = PolynomialRing(QQ,"t")
    t = R.gen()
    den = R.one()
    for r in roots:
        x = axis.scalar(r)/2
        den = (den*sum((x*t)**(2*j)/factorial(2*j+1) for j in range(6))).truncate(11)
    W = WeylCharacterRing("E6",style="coroots")
    rows = []
    for v in [(1,1,1,1),(1,2,1,1),(2,1,1,1),(1,1,1,2)]:
        dyn = v+(v[2],v[0])
        x = sum(b*w[i+1] for i,b in enumerate(dyn))
        N = Counter()
        for u,sgn,L in angles:
            h = sgn
            for r in L:
                h *= r.scalar(x)
            N[x.scalar(u)] += h
        coeff = [sum(b*a**j for a,b in N.items())/factorial(j) for j in range(n+11)]
        assert all(not h for h in coeff[:n]) and coeff[n]
        values = [factorial(2*j)*coeff[n+2*j]/coeff[n] for j in range(6)]
        # Independent calculation with actual weight multiplicities.
        weights = W(*[int(a-1) for a in dyn]).weight_multiplicities()
        counts = Counter()
        for mu,b in weights.items():
            counts[axis.scalar(mu)] += b
        assert all(counts[-a]==b for a,b in counts.items())
        num = sum(sum(b*a**j for a,b in counts.items())*t**j/factorial(j)
                  for j in range(0,11,2))
        series = den*num/sum(counts.values())
        assert values == [series[2*j]*factorial(2*j) for j in range(6)]
        rows.append((v,values))
    print("All 270-position alternants agree with direct weight multiplicities.")
    return rows,roots,w


def common_ratios():
    rows,roots,w = denominator_and_rows()
    A = CartanMatrix("E6")
    R = PolynomialRing(QQ,names=("b","c","d","e"))
    b,c,d,e = R.gens()
    X = vector([b,c,d,e,d,b])
    Q = X*(A.inverse()*X)
    linears = [sum(X[i]*w[i+1].scalar(r) for i in range(6)) for r in roots]
    angular = {k:sum(l**(2*k) for l in linears) for k in (3,4)}
    shifted = [x+2 for x in R.gens()]
    den = rows[0][1]
    raw = [R.one()]
    for j in range(1,6):
        basis = [Q**j]+[Q**(j-k)*angular[k] for k in (3,4) if k<=j]
        assert invariant_dimension(A,R.gens(),2*j)==len(basis)
        B = matrix(QQ,[[f(*v) for f in basis] for v,_ in rows])
        assert B.rank()==len(basis)
        c = B.solve_right(vector([p[j] for _,p in rows]))
        invariant = sum(a*f for a,f in zip(c,basis))
        m = invariant(*shifted)-sum(comb(2*j,2*k)*raw[k]*den[j-k] for k in range(j))
        raw.append(m)
        if j==1:
            assert m==2*Q(*shifted)/39-4
            assert m.constant_coefficient()==12
        denom = (raw[1]**j).dict()
        assert len(denom)==comb(4+2*j,4) and min(denom.values())>0
        ratios = [m[a]/z for a,z in denom.items()]
        assert m.constant_coefficient()/12**j==min(ratios)
        assert m[(2*j,0,0,0)]/(raw[1]**j)[(2*j,0,0,0)]==max(ratios)
        print(2*j, "invariant",c,"range",min(ratios),max(ratios),flush=True)
    polys = [raw[j]*raw[1]**(5-j) for j in range(6)]
    out = {tuple(p[a]/v for p in polys) for a,v in (raw[1]**5).dict().items()}
    assert len(out)==874
    return out


def bernstein_positive(f,lower,upper,subdivisions=8):
    t=f.parent().gen()
    n=int(f.degree())
    h=(upper-lower)/subdivisions
    for j in range(subdivisions):
        g=f(lower+j*h+h*t)
        for k in range(n+1):
            assert sum(g[i]*comb(k,i)/comb(n,i) for i in range(k+1))>0


def analytic(rows):
    q=lambda s:QQ(Fraction(s))
    R=PolynomialRing(QQ,"t")
    t=R.gen()
    for _,_,a,b,c,d in rows:
        assert 1-a/6+b/120-c/5040>q("0.6102")
        assert a-q("1.06")**2*b/6>0
        assert 1-q("1.06")**2*a/6>0
        der = 1-a*t*t/2+b*t**4/24-c*t**6/720+d*t**8/40320
        f = t-a*t**3/6+b*t**5/120-c*t**7/5040+d*t**9/362880
        bernstein_positive(-der,q("1.06"),q("1.5"))
        bernstein_positive(q("0.60")-f,q("1.5"),q("2"))
    print("Joint Taylor inequalities passed for all 874 coefficient vectors.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    full_quartic()
    analytic(common_ratios())
