"""Reflection case of the second marking genus and packet transfer inputs.

Run sage -python tools/check_weyl_second_genus.py.
The enumeration allows every abstract subsystem and uses an upper
bound on its pointwise stabilizer. Quotient checks compute the actual
line cycles independently of that bound.
"""

from collections import Counter
from math import factorial, isqrt

from sage.all import QQ, ZZ, CartanMatrix, prod, ceil, PolynomialRing

from check_weyl_line_genus import types, count, datum, pos, orbit


def weyl(a):
    n = int(a[1])
    if a[0] == "A":
        return factorial(n+1)
    if a[0] == "D":
        return 2**(n-1)*factorial(n)
    return {6:51840, 7:2903040, 8:696729600}[n]


def aut(a):
    outer = 1 if a in ("A1","E7","E8") else (6 if a=="D4" else 2)
    return weyl(a)*outer


def residual(r, h, d0, rho, target):
    possible = []
    bounds = [max(prod(weyl(a) for a in t) for t in types(j))
              for j in range(r)]
    W = weyl("E"+str(r))
    for t in types(r):
        if not t or t == ("E"+str(r),):
            continue
        b = sum(int(a[1]) for a in t)
        if b == r:
            det = prod(CartanMatrix(a).det() for a in t)
            if det != (9-r)*isqrt(det//(9-r))**2:
                continue
        normalizer = (bounds[r-b]*prod(aut(a) for a in t)
                      *prod(factorial(n) for n in Counter(t).values()))
        d = max(d0, ceil(QQ(W)/normalizer))
        m = sum(count(a) for a in t)
        p = QQ(m)/(r*h)
        if d*((r-4-QQ(m)/h)/2+rho*p*(1-p)) <= 2*target-2:
            possible.append("+".join(t))
    expected = {
        6: ["A1+D4","A1+A5","A2+D4","D4","A5","D5"],
        7: ["A1+D6","D6","E6","A7"],
        8: ["A1+E7","E7","D8"],
    }
    assert sorted(possible)==sorted(expected[r])
    print("E"+str(r),"pointwise bounds",bounds,"remaining",sorted(possible))


def cylinder():
    # Check the shifted-line degree by an independent resultant in
    # small ranks, verifying simple intersections on the test lines.
    R = PolynomialRing(QQ, names=("w","t"))
    w,t = R.gens()
    for q,a,slopes in [
        (1, [1,2,3], [0,1,2]),
        (1, [2,3,4,2], [1,1,1,0]),
        (1, [2,3,4,2], [1,1,0,0]),
        (2, [QQ(3)/2,2,QQ(5)/2,1], [0,1,0,2]),
        (1, [1,1,1,1,1], [0,1,2,2,1]),
    ]:
        B = [3,17,-5,11,29]
        X = [v*(w-s*t)-b for v,s,b in zip(a,slopes,B)]
        p = prod(x**ZZ(q*v) for x,v in zip(X,a))-1
        g = sum(v*v*prod(X[:i]+X[i+1:]) for i,v in enumerate(a))
        f = p.resultant(g,w).univariate_polynomial()
        A = sum(a)
        expected = (len(set(slopes))-1)*A
        for s,n in Counter(slopes).items():
            expected += (n-1)*sum(v for v,h in zip(a,slopes) if h!=s)
        assert f.degree()==q*expected
        assert f.gcd(f.derivative()).degree()==0
    print("clustered, unclustered and fractional cylinder tests passed")


def main():
    cylinder()
    for r,h,d0,rho,target,node in [(6,12,16,QQ(9)/10,4,1),
                                   (7,18,28,QQ(7)/8,6,7),
                                   (8,30,36,QQ(6)/7,49,8)]:
        residual(r,h,d0,rho,target)
        C,s,c = datum(r)
        a = C.inverse().column(node-1)
        lines = set(pos(v) for v in orbit(a,s))
        d = len(lines)
        def step(v, op):
            from sage.all import vector
            return pos(op*vector(QQ,v))
        f = sum(1 for v in lines if step(v,s[0])==v)
        periods = []
        pending = lines.copy()
        while pending:
            v = next(iter(pending))
            n = 0
            while v in pending:
                pending.remove(v)
                n += 1
                v = step(v,c)
            periods.append(n)
        assert 2*target-2==r*(d-f)//2-d-len(periods)
        height = sum(sum(row) for row in C.inverse())
        factor_min = min(sum(row) for row in C.inverse())
        assert factor_min>=8 and height>=78
        b = height+(r-2)*factor_min
        assert b-4>2*r*target-2
        assert 24*(height/4-2)>2*r*target-2
        print("  index",d,"fixed",f,"cycles",dict(Counter(periods)),
              "genus",target,"Weyl height",height)


if __name__ == "__main__":
    main()
