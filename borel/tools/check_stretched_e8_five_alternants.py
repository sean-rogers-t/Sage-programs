"""Independent direct Weyl alternant audit of STRETCHED_E8_FIVE.md (1).

No tensor products, quotient coordinates or fundamental weight lists.
The full run visits the whole E7 regular Weyl orbit five times.
"""

import argparse
from collections import defaultdict
from math import factorial
from random import Random

from sage.all import CartanMatrix,CyclotomicField,QQ,identity_matrix,matrix,vector


def omitted_layers():
    # Left Levi cosets are indexed by w^{-1} omega_8. Traverse via right
    # multiplication. Only at the selected low levels fold w(lambda+rho)
    # into the Levi chamber, tracking all signs.
    A = CartanMatrix("E8")
    M = A.inverse()
    n = 8
    origin = vector(QQ,[0]*7+[1])
    top = vector(QQ,[1,1,1,1,2,1,1,1])
    I = identity_matrix(QQ,n)
    reflections = [I-I.column(j).column()*A.row(j).row() for j in range(n)]
    seen = {tuple(origin)}
    todo = [(origin,I,1)]
    layers = []
    while todo:
        v,w,sgn = todo.pop()
        loss = (origin-v)*(M*top)
        if loss<=3:
            b = top*w
            sign = sgn
            while min(b[:7])<0:
                j = list(b[:7]).index(min(b[:7]))
                b -= b[j]*A.row(j)
                sign = -sign
            layers.append((int(loss),sign,tuple(int(t) for t in b[:7])))
        for j,r in enumerate(reflections):
            # r acts on a row weight by right multiplication; w stores
            # the forward action on row weights.
            z = v*r
            if tuple(z) not in seen:
                seen.add(tuple(z))
                todo.append((z,r*w,-sgn))
    assert len(seen)==240
    expected = [(0,1,(1,1,1,1,2,1,1)),(1,-1,(1,1,1,1,2,1,2)),
                (2,1,(1,1,1,1,2,2,1)),(3,-1,(1,1,1,1,3,1,1))]
    assert sorted(layers)==expected
    print("All 240 E8/Levi cosets gave exactly the four claimed layers.",flush=True)
    return expected


def invariant_rows(v):
    a,b,h,d,e,z,w = v
    x=a*a-a*b+b*b
    y=d*d-d*e+e*e
    common=(x,h*h,y)
    return [
        (a*b*(a-b),d*e*(d-e),*(j*z for j in common),*(j*w for j in common),
         z**3,z*z*w,z*w*w,w**3),
        (*common,z*z,z*w,w*w),
        (z,w),
        (1,),
    ]


coefficients = [
    (-36,-36,288,-216,0,72,-108,72,-10656,-9936,-3456,-576),
    (-6,12,-6,720,576,144),
    (-36,-18),
    (1,),
]


def directions(full):
    rng = Random(2727)
    vs=[]
    while len(vs)<(12 if full else 2):
        v = tuple(rng.randrange(-8,9) for _ in range(7))
        a,b,h,d,e,z,w = v
        if not h or any(not (2*u-t)*(2*t-u)*(u+t) for u,t in [(a,b),(d,e)]):
            continue
        vs.append(v)
    if full:
        for j in range(4):
            assert matrix(QQ,[invariant_rows(v)[j] for v in vs]).rank()==len(coefficients[j])
    return vs


def evaluate(top,directions):
    # For each regular weight, reflect the first negative label to obtain
    # its unique chosen parent. Reverse this rule from the dominant root.
    A=CartanMatrix("E7")
    M=A.inverse()
    phase=tuple(int(2*(a+b)) for a,b in zip(M.row(3),M.row(6)))
    rows=[]
    for a,b,h,d,e,z,w in directions:
        simple=(a,h,b,0,d,e,0)
        rows.append(tuple(int(x+2*z*y+2*w*t)
                          for x,y,t in zip(simple,M.row(3),M.row(6))))
    jumps=[[sum(int(x)*y for x,y in zip(A.row(j),r)) for r in rows]
           for j in range(7)]
    pj=[sum(int(x)*y for x,y in zip(A.row(j),phase)) for j in range(7)]
    adj=[[i for i,x in enumerate(row) if x==-1] for row in A]
    counts=[[defaultdict(int) for _ in range(12)] for _ in rows]
    n=0

    def walk(v,p,values,sgn):
        nonlocal n
        n+=1
        for blocks,t in zip(counts,values):
            blocks[p][t]+=sgn
        for j,b in enumerate(v):
            if b<0:
                continue
            u=v.copy()
            u[j]=-b
            for i in adj[j]:
                u[i]+=b
            if all(x>0 for x in u[:j]):
                walk(u,(p-b*pj[j])%12,[x-b*y for x,y in zip(values,jumps[j])],-sgn)

    walk(list(top),sum(a*b for a,b in zip(phase,top))%12,
         [sum(a*b for a,b in zip(r,top)) for r in rows],1)
    assert n==2903040
    K=CyclotomicField(12)
    z=K.gen()
    result=[]
    for blocks in counts:
        out=[]
        for j in range(11):
            val=sum(z**p*sum(c*t**j for t,c in block.items())
                    for p,block in enumerate(blocks))
            out.append(val*z**(3*j)/factorial(j))
        result.append(out)
    return result


def run(full):
    layers=omitted_layers()
    vs=directions(full)
    den=evaluate((1,)*7,vs)
    assert all(not any(d[:7]) and d[7] for d in den)
    for k,sign,weight in layers:
        jets=evaluate(weight,vs)
        for v,d,q in zip(vs,den,jets):
            expected=sum(a*b for a,b in zip(invariant_rows(v)[k],coefficients[k]))
            assert not any(q[:10-k])
            assert sign*q[10-k]==expected*d[7]
        print("Direct E7 alternant through radial layer",k,"passed.",flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser=argparse.ArgumentParser()
    parser.add_argument("--full",action="store_true",
                        help="interpolate every invariant jet coefficient")
    run(parser.parse_args().full)
