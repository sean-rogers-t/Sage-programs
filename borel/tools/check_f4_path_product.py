"""Normal/arrangement computation of genus inputs, generic F4 short product."""

from collections import Counter
from itertools import combinations,product
from math import gcd,lcm,prod
import sympy as s


def short_positive():
    # Scaled Euclidean coordinates of the simple roots, in rows.
    B=s.Matrix([[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]])
    letters=[tuple(2*int(j==i) for j in range(4)) for i in range(4)]
    letters+=list(product((-1,1),repeat=4))[:8]
    pos=[]
    for v in letters:
        a=s.Matrix([v])*B.inv()
        assert all(z.is_integer for z in a)
        row=tuple(int(z) for z in a)
        pos.append(row if max(row)>0 else tuple(-k for k in row))
        assert min(pos[-1])>=0
    assert len(set(pos))==12
    assert [sum(col) for col in zip(*pos)]==[6,12,18,10]
    return pos


def cross(rows):
    n=len(rows)+1
    A=s.Matrix(rows)
    return tuple((-1)**i*int(A[:,[j for j in range(n) if j!=i]].det()) for i in range(n))


def normalized(v):
    return tuple(t//gcd(*v) for t in v)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def counts(rows):
    n=len(rows[0])
    basis={}
    multiple=1
    for subset in combinations(set(rows),n-1):
        v=cross(subset)
        if any(v):
            a=gcd(*v)
            multiple=lcm(multiple,2*a)
            basis[frozenset(subset)]=normalized(v)
    normals={v for v in basis.values()}|{tuple(-x for x in v) for v in basis.values()}
    # Every rank-(n-1) vertex has a representative on this grid.
    # Count the absolute constant term of the local characteristic
    # polynomial directly by summing over spanning subsets.
    grid=list(product(range(multiple),repeat=n))
    byheight=Counter()
    total=0
    for nu in sorted(normals):
        angular=[row for row in rows if not dot(row,nu)]
        h2=sum(abs(dot(row,nu)) for row in rows)
        assert h2%2==0 and h2>0
        h=h2//2
        subsets=set()
        for B in basis:
            if B.issubset(angular):
                S=set(angular)-B
                for i in range(len(S)+1):
                    for T in combinations(S,i):
                        subsets.add(B.union(T))
        mu=Counter()
        for p in grid:
            J=[row for row in angular if dot(p,row)%multiple==multiple//2]
            if len(J)<n-1:
                continue
            u=sum((-1)**(len(T)-(n-1)) for T in subsets if T.issubset(J))
            if u:
                assert u>0
                mu[len(J)]+=u
        assert all(num%multiple==0 for num in mu.values())
        for key in mu:
            mu[key]//=multiple
        deg=h*sum(mu.values())
        byheight[h,tuple(sorted(mu.items()))]+=1
        total+=deg
    return total,byheight


if __name__=="__main__":
    rows=short_positive()
    d,hist=counts(rows)
    print("Full:",d,hist)
    assert d==1056 and hist==Counter({(3,((3,4),(4,9))):24,(5,((3,1),)):24})
    for i in (0,2):
        pr=[r[:i]+r[i+1:] for r in rows]
        deg,h=counts([r for r in pr if any(r)])
        print("Fixed",i+1,deg,h)
        expected={0:(294,Counter({(5,((3,1),)):12,(6,((2,3),)):8,(3,((4,5),)):6})),
                  2:(138,Counter({(3,((3,2),(4,1))):12,(5,((2,1),)):6}))}
        assert (deg,h)==expected[i]
        # Construct the meridian cycle lengths from the oriented wall.
        h0=3 if i==0 else 5
        wall=next(dict(data) for (height,data) in hist if height==h0)
        lie=[]
        for b,u in wall.items():
            g=gcd(h0,b-1)
            lie.extend([2*h0//g]*(g*u))
        interior=d-sum(lie)
        assert interior>=deg and (interior-deg)%2==0
        lie+=[1]*deg+[2]*((interior-deg)//2)
        assert sum(lie)==d
        assert d-len(lie)==(389 if i==0 else 463)
        print("Lie ramification",Counter(lie),d-len(lie))
    Rinf=sum(num*sum(c for _,c in data)*(h-1) for (h,data),num in hist.items())
    Rfin=sum(num*sum(c*(h-gcd(h,b-1)) for b,c in data) for (h,data),num in hist.items())
    assert (Rinf,Rfin)==(720,288)
    assert 6*d+Rinf+Rfin-2*d==2*2617-2
    assert 6*d+Rinf+24*(389+463)-2*d==2*12697-2
    assert (6*d+48)//2-1==3191 and 6*d//2-1==3167

    for m in range(1,31):
        I=24*(13*(3-gcd(3,m))+(5-gcd(5,m)))
        natural=1-d+(m*(6*d+Rfin)+I)//2
        lie=1-d+(m*(6*d+24*(389+463))+I)//2
        assert natural==3312*m-1055+I//2
        assert lie==13392*m-1055+I//2
        assert (natural<3168*m-1)==(m<=6)
        assert (natural>3168*m-1)==(m>=7)
        assert lie>3192*m-1>3168*m-1
    print("Ordered minimizing-field transition and both Lie sign counts passed")
