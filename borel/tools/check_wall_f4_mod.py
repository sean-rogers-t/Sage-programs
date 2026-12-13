"""Uniform cubic tests over cyclic subgroups for F4's double bond."""
from math import prod
from random import Random
import sympy as S
import check_wall_field_chord as cc
import check_wall_f4_transition as tt


def run(d,seed=2026,offset=0):
    P=next(q for q in range(2*d+1,1000*d,2*d) if q>offset and S.isprime(q))
    cc.p=tt.p=P
    g=pow(int(S.primitive_root(P)),(P-1)//d,P)
    assert pow(g,d,P)==1 and g!=1
    pairs={(g,pow(g,b,P)) for b in range(d) if b!=1}|{(1,g)}
    good={pair:set() for pair in pairs}
    rng=Random(seed+d)
    for trial in range(1250):
        y=[1,rng.randrange(P),rng.randrange(P)]
        try:data=tt.transition([1,2],1,2,0,y)
        except ValueError:continue
        L=[[[int(x*c)%P for x in row] for row in M] for _,_,_,M,c in data]
        for a,b in list(pairs):
            H=cc.combine(L[0],a,L[1])
            K=cc.combine(L[2],b,L[3])
            c0,c,v,w=[cc.det(cc.combine(H,t,K)) for t in range(4)]
            c3=(w-3*v+3*c-c0)*pow(6,-1,P)%P
            c2=(v-2*c+c0-6*c3)*pow(2,-1,P)%P
            c1=(c-c0-c3-c2)%P
            disc=(18*c3*c2*c1*c0-4*c2**3*c0+c2*c2*c1*c1-4*c3*c1**3-27*c3*c3*c0*c0)%P
            if not c3*disc:continue
            if pow(disc,(P-1)//2,P)==P-1:good[a,b].add(1)
            elif all((((c3*t+c2)*t+c1)*t+c0)%P for t in range(P)):good[a,b].add(2)
            if len(good[a,b])==2:pairs.remove((a,b))
        if not pairs:break
    print(d,P,trial,len(pairs),sorted(pairs)[:6],flush=True)
    return not pairs


if __name__=="__main__":
    orders=[5,7,11,13,17,19,23,29,31,37]
    assert prod(orders)>200*3*5200**2
    for d in orders:
        assert run(d,offset=100)
