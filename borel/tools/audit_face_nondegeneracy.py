"""Independent face and Sp6 degree checks. Run with sage -python."""
import argparse
import ast
import json
from math import gcd
import os
from pathlib import Path
import subprocess
import tempfile

from sage.all import (
    QQ, GF, PolynomialRing, WeylCharacterRing, matrix, prod,
)

HERE = Path(__file__).resolve().parent
P = 32003
TARGET = [137, 2441, 8563]
CASES = [(0,1),(0,3),(1,1),(2,2),(3,3)]


def smooth_A(a,b):
    R = PolynomialRing(QQ,names="z,w,t")
    z,w,t = R.gens()
    m,n = a+b+2,b+1
    f = R(((z**m-1)*(w**n-1)-(w**m-1)*(z**n-1))/((z-w)*(z-1)*(w-1)))
    return R.ideal([f,f.derivative(z),f.derivative(w),z*w*t-1]).is_one()


def cheb(x,n):
    a,b = x.parent()(1),x
    for i in range(n):
        a,b = b,x*b-a
    return a


def smooth_C(a,b):
    # In x=z+z^-1 variables, multiply the derivative by x^2-4 to
    # implement exactly the set-theoretic endpoint condition.
    R = PolynomialRing(QQ,names="x,y")
    x,y = R.gens()
    m,n = a+b+1,b
    f = R((cheb(x,m)*cheb(y,n)-cheb(x,n)*cheb(y,m))/(x-y))
    return R.ideal([f,(x*x-4)*f.derivative(x),(y*y-4)*f.derivative(y)]).is_one()


def rank_two():
    for a in range(6):
        for b in range(6):
            coprime = gcd(a+1,b+1)==1
            assert smooth_A(a,b)==coprime
            assert smooth_C(a,b)==(coprime and a%2==0)
    print("Rank-two tests passed through labels (5,5).",flush=True)


def character(a,k,K):
    # Use the actual weight multiset from a highest weight, bypassing
    # the three-row alternant used in the proof.
    W = WeylCharacterRing(["C",3],style="coroots")
    weights = W(a,k,0).weight_multiplicities()
    R = PolynomialRing(K,names="x,y,z")
    H = R.zero()
    for weight,mult in weights.items():
        e = tuple(int(i) for i in weight.to_vector())
        if min(e)<0:
            continue
        term = R(mult)
        for x,j in zip(R.gens(),e):
            if j:
                term *= cheb(x,j)-(cheb(x,j-2) if j>=2 else 0)
        H += term
    return H


def predicted(a,k):
    # Sum the individual base point types, compare to the simplified expression.
    d = gcd(2,a)
    g = gcd(a+1,k+1)
    m = a+k+2
    v = 8*((a+2*k)**3-3*k**3)
    crossings = 3*(g-1)*(1+m-2*g)
    triples = (g-1)*(g-2)
    lossA = 8*(2*crossings+12*triples)
    assert lossA==48*(g-1)*(a+k-1)
    if g%2==0:
        h = a+2*k
        correction = 8*(3*(1+m-2*g)*(h-2)+3*(g-2)*(2*h-6))
        assert correction==24*((m-3)*(h-2)-2*(g-2))
        lossA += correction
    lossC = 6*(k%2)*(4*k-2)*(a+k if a%2 else a+1)
    degree = v-lossA-lossC
    assert degree%d==0
    return degree


def equations(a,k):
    h = character(a,k,GF(P))
    R = h.parent()
    eq = [(x*x-4)*h.derivative(x)**2-y*y for x,y in zip(R.gens(),TARGET)]
    return R,eq


def path(a,k):
    return HERE/("face_c3_%d_%d.json"%(a,k))


def generate(a,k):
    R,eq = equations(a,k)
    with tempfile.TemporaryDirectory() as tmp:
        src,out = Path(tmp)/"input.ms", Path(tmp)/"output.ms"
        src.write_text(",".join(R.variable_names())+"\n%d\n"%P+",\n".join(map(str,eq))+"\n")
        subprocess.run([os.environ["MS"],"-f",str(src),"-o",str(out),"-t","2"],check=True)
        raw = ast.literal_eval(out.read_text().strip().rstrip(":"))
        print((a,k),raw[1][:5],"predicted",predicted(a,k),flush=True)
        path(a,k).write_text(json.dumps(raw,separators=(",",":"))+"\n")


def replay(a,k):
    S,eq = equations(a,k)
    raw = json.loads(path(a,k).read_text())[1]
    assert raw[3]==["x","y","z","A"] and raw[4][-1]%P
    el,den,nums = raw[-1][-1]
    R = PolynomialRing(GF(P),"s")
    f = R(el[1])
    assert f.degree()==predicted(a,k) and f.gcd(f.derivative())==1
    inv = R(den[1]).inverse_mod(f)
    xs = [(-R(v[0][1])*inv)%f for v in nums]
    assert len(xs)==3 and sum(c*u for c,u in zip(raw[4],xs+[R.gen()]))%f==0
    cache = {(0,0,0): R.one()}

    def mon(e):
        if e not in cache:
            i = next(j for j,v in enumerate(e) if v)
            smaller = e[:i]+(e[i]-1,)+e[i+1:]
            cache[e] = (xs[i]*mon(smaller))%f
        return cache[e]

    def ev(poly):
        return sum(c*mon(tuple(e)) for e,c in poly.dict().items())

    assert all(ev(poly)==0 for poly in eq)
    J = matrix(R,[[ev(poly.derivative(x)) for x in S.gens()] for poly in eq])
    assert f.gcd(J.det())==1
    print("Sp6", (a,k), f.degree(), "distinct simple residues",flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--generate",action="store_true")
    args = p.parse_args()
    rank_two()
    for a,k in CASES:
        if args.generate:
            generate(a,k)
        replay(a,k)
