"""Elementary E6 affine-rigidity and finite group controls. Python 3."""
from itertools import combinations
from collections import Counter
from math import factorial


def root_checks():
    edges = [(0,2),(2,3),(3,4),(4,5),(1,3)]
    nbr = [[j for a,b in edges if i in (a,b) for j in (a,b) if i!=j]
           for i in range(6)]
    identity=tuple(tuple(int(i==j) for j in range(6)) for i in range(6))
    # Reflection by a simple root in simple-root coordinates.
    def step(w,i):
        v=tuple(-w[i][j]+sum(w[a][j] for a in nbr[i]) for j in range(6))
        return w[:i]+(v,)+w[i+1:]
    queue=[identity]
    seen={identity}
    traces=Counter()
    roots=set()
    for w in queue:
        roots.add(tuple(r[0] for r in w))
        tr=sum(w[i][i] for i in range(6))
        sq=sum(w[i][j]*w[j][i] for i in range(6) for j in range(6))
        traces[tr,sq]+=1
        for i in range(6):
            v=step(w,i)
            if v not in seen:
                seen.add(v)
                queue.append(v)
    assert len(queue)==51840 and len(roots)==72
    assert tuple(tuple(-x for x in row) for row in identity) not in seen
    # Conjugation constituents of the affine Lie algebra
    def cha(t,u):
        return (1,t,(t*t-u)//2,(t*t+u)//2-1)
    assert cha(6,6)==(1,6,15,20)
    gram=[[sum(m*cha(t,u)[i]*cha(t,u)[j] for (t,u),m in traces.items())
            for j in range(4)] for i in range(4)]
    assert gram==[[51840*int(i==j) for j in range(4)] for i in range(4)]
    print("Weyl group character norms and orthogonality", gram)
    # Independent check of the 10-pair reflection count per line.
    lines={r for r in roots if next(v for v in r if v)>0}
    def pairing(x,y):
        return sum((2*x[i]-sum(x[k] for k in nbr[i]))*y[i] for i in range(6))
    for r in lines:
        assert pairing(r,r)==2
        assert Counter(abs(pairing(r,a)) for a in lines)=={0:15,1:20,2:1}
        for a in lines:
            if abs(pairing(a,r))!=1:
                continue
            b=tuple(x-pairing(a,r)*y for x,y in zip(a,r))
            assert b in roots
            assert abs(pairing(a,b))==1
            assert tuple(x-pairing(a,b)*y for x,y in zip(a,b)) in (r,tuple(-x for x in r))
    print("36 lines, 10 missing-reflection pairs at each line")


def group_checks():
    # The ratio of class sizes of k disjoint swaps and one
    # swap increases with degree at fixed k. Check the minima.
    for k in range(2,20):
        n=max(7,2*k)
        assert 2*factorial(n-2)>factorial(n-2*k)*2**k*factorial(k)
    # Verify the two elementary label symmetries on all residues.
    for i in range(6):
        c=(1,0,-1,0,1,-1)
        assert c[i]+c[(5,1,4,3,2,0)[i]]==0


if __name__=='__main__':
    root_checks()
    group_checks()
