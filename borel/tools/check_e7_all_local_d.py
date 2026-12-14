"""Equal-height D faces. Integral Weyl orbits and exact projected pencils."""
from itertools import combinations
import sympy as sp
import check_e7_all_local as L

def mixed(S):
    seen = set()
    for B in L.comp(L.I - S):
        pairs = [(i,j) for i in B for j in L.nb[i] & S]
        if len(pairs)!=1:
            return True
        i,j = pairs[0]
        if len(L.nb[i]&B)>1 or j in seen or any(len(L.nb[h]&B)>2 for h in B):
            return True
        seen.add(j)
    return False

def candidates():
    for S in L.subs(L.I,2):
        if not mixed(S):
            continue
        for C in L.subs(L.I,4):
            if C==L.I:
                continue
            active = [K for K in L.comp(C) if K&S]
            if not any(max(len(L.nb[i]&K) for i in K)==3 for K in active):
                continue
            if any(len(K)<=2 for K in active):
                continue
            if not L.pathrows(S,C):
                continue
            assert active == [C]
            yield sorted(S), sorted(C)

def orbit(S):
    zero = tuple(tuple(int(i==j) for j in S) for i in range(1,8))
    path=[zero]
    seen={zero}
    for u in path:
        yield u
        for j,row in enumerate(u):
            if sum(row)<=0:
                continue
            a=list(u)
            a[j]=tuple(-x for x in row)
            for k in L.nb[j+1]:
                a[k-1]=tuple(x+y for x,y in zip(a[k-1],row))
            v=tuple(a)
            if v not in seen:
                seen.add(v)
                path.append(v)

def test(S,C):
    E=sorted(L.I-set(C))
    H=L.A.extract([i-1 for i in E],range(7))
    R=H.extract(range(len(E)),[j-1 for j in S])
    t=sp.Symbol("t")
    answers=set()
    count=0
    for w in orbit(S):
        count+=1
        if any(sum(w[i-1])<0 for i in C):
            continue
        W=sp.Matrix(w)
        B=H*W
        if min(max(row) for row in B.tolist()+(R-B).tolist())<=0:
            continue
        # All pairwise row ratios must agree at the chosen positive labels.
        # A necessary condition is that the equation either vanishes
        # identically as a form, or contains both signs.
        keep=True
        for i,j in combinations(range(len(E)),2):
            X=B[i,:].T*R[j,:]-B[j,:].T*R[i,:]
            Z=X+X.T
            if min(Z)>=0 and max(Z)>0 or max(Z)<=0 and min(Z)<0:
                keep=False
                break
        if not keep:
            continue
        J=B-t*R
        minor=next(f for V in combinations(range(len(E)),len(S))
                   if (f:=J.extract(V,range(len(S))).det()).expand()!=0)
        for c in sp.polys.polytools.ground_roots(sp.Poly(minor,t)):
            if not 0<c<1:
                continue
            K=J.subs(t,c).nullspace()
            assert len(K)<=1
            if not K or not K[0][0]:
                continue
            d=K[0]/K[0][0]
            if min(d)>0:
                moment=(W*d).extract([i-1 for i in C],[0])/c
                answers.add((c,tuple(d),tuple(moment)))
    return count, answers

def main():
    result={}
    code=lambda S:"".join(map(str,S))
    cases=list(candidates())
    assert len(cases)==7
    for S,C in cases:
        n,ans=test(S,C)
        print(code(S),code(C),n,ans,flush=True)
        if ans:
            result[code(S),code(C)]=ans
    assert result=={
        ("17","12345"):{(sp.Rational(1,2),(1,2),(0,2,0,0,4))},
        ("27","12345"):{(sp.Rational(1,3),(1,3),(0,0,0,3,9))},
    }
    t,x,y=sp.symbols("t x y")
    U=1/((1-x*t+t*t)*(1-y*t+t*t))
    assert sp.cancel((x-y)*U.diff(x,y)-U.diff(x)+U.diff(y))==0
    assert sp.cancel((U.diff(x,x)-2*U.diff(x,y)).subs(y,x))==0

if __name__=="__main__":
    main()
