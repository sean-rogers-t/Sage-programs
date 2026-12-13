from check_wall_f4_phase import *
from random import Random


def transition(I,i,j,k,y):
    def cut(b):return b[:k]+b[k+1:]
    data=[]
    for word in [[i],[i,j],[],[j]]:
        b=B(I,word)
        bb=[cut(t) for t in b if any(cut(t))]
        slope=next((t[k] for t in b if not any(cut(t))),0)
        W,g,L=moment(bb,y)
        a=pow(prod(dot(t,y) for t in bb),-1,p)
        if slope:
            M=[[2]+[-u for u in g]]+[[-u]+row for u,row in zip(g,L)]
            a*=slope
        else:
            M=[[0]*4]+[[0]+row for row in L]
        data.append((W,g,L,M,a))
    return data


def checks(i,j,k):
    I=[i,j]
    jets(I,[[],[i],[j],[i,j]],[2,3,5,7])
    (b,c),_=mirror(I,i,j,k)
    # Simple zero of a projected linear form in the ratio of
    # polar vertex coefficients, after canceling proportional forms.
    from math import gcd
    from collections import Counter
    def key(v):
        u=gcd(*v)*(1 if next(t for t in v if t)>0 else -1)
        return tuple(x//u for x in v)
    v=Counter(map(key,b))
    v.subtract(map(key,c))
    assert 1 in map(abs,v.values())
    # For the long chord cubic use the existing arithmetic tests.
    facts=test([b,c],[[0,0,0]],42,limit=900)
    assert {"r","r-1","zero","cube"}<=facts.keys(),facts
    y=[2,3,5]
    data=transition(I,i,j,k,y)
    _,g,H,M,a=data[0]
    _,h,K,N,b=data[1]
    E,F=[S.Matrix(t[2])*t[4] for t in data[2:]]
    n=S.Matrix(g)-S.Matrix(h)
    x=S.Symbol("x")
    D=S.Poly((n.T*(E+x*F).adjugate()*n)[0],x,modulus=p)
    assert D.nth(0) and D.nth(1)
    if i!=1 or j!=2:
        assert all(int(v)%p==0 for v in E+F)
        # At u=1 and with the near term rescaled by (1-v),
        # the cubic in the normal phase is geometrically irreducible.
        found=set()
        for trial in range(100):
            try:data=transition(I,i,j,k,[1,2+trial,9+trial**2])
            except ValueError:continue
            L=[(S.Matrix(t[3])*t[4]) for t in data]
            f=poly((L[0]+L[1]).tolist(),L[2].tolist())
            if f.degree()==3 and f.is_sqf:
                found.add(tuple(sorted(t.degree() for t,e in f.factor_list()[1])))
        assert {(3,),(1,2)}<=found
    print("transition",i,j,k,flush=True)


if __name__=="__main__":
    warnings.simplefilter("ignore",category=DeprecationWarning)
    for i,j,k in [(1,0,2),(2,3,1),(1,2,0)]:
        checks(i,j,k)
