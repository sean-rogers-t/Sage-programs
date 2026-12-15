"""Complete four-active simple E sieve, one batch per support."""
import sys
from check_wall_four_active import configs,cases,check
from check_wall_local import prune
from check_wall_four_extend import refine
from check_wall_end_finish import determinant,width


def ends(r,I,w,cand):
    for D in [False,True]:
        order=list(range(r-1,0,-1)) if D else [0]+list(range(2,r))
        def labels(q):return tuple(q[I.index(j)] if j in I else 0 for j in order)
        for p,c in [(1009,(2,3,7,11,17,19,29)),(1013,(41,17,53,5,8,21,47)),
                    (1019,(13,61,19,43,71,97,103)),(1021,(3,13,31,71,11,81,97))]:
            if not cand:return set()
            G=determinant(labels(w),D,p,c[:r-1])
            bits=1
            for g,m in G.factor():
                for _ in range(m):bits|=bits<<int(g.degree())
            cand={q for q in cand if bits>>width(labels(q),D)&1}
    return cand


def run(j):
    r,I,D,K,V=list(configs())[j]
    counts=[0]*5
    for w,rows,cap in cases(r,I,K,V):
        counts[0]+=1
        h=prune(r,I,K,V,w,rows,cap)
        if not h:continue
        counts[1]+=1
        q=check(w,D,K,rows,h)
        if not q:continue
        counts[2]+=1
        q=refine(r,I,K,w,q)
        if not q:continue
        counts[3]+=1
        q=ends(r,I,w,q)
        if q:
            counts[4]+=1
            print('remaining',r,I,w,len(q),sorted(q)[:5],flush=True)
    print('batch',j,counts,flush=True)
    assert not counts[-1]


if __name__=='__main__':
    for j in list(map(int,sys.argv[1:])) or range(15):run(j)
