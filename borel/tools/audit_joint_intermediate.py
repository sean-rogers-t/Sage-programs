"""Enumerate every orbital equivalence for two small models without using block criteria."""
from itertools import permutations,product


def equivalences(X,actions):
    index={x:i for i,x in enumerate(X)}
    perms=[[index[g(x)] for x in X] for g in actions]
    n=len(X)
    assert all(len(set(p))==n for p in perms)
    remaining=set(product(range(n),repeat=2))
    sym=[]
    while remaining:
        i,j=next(iter(remaining))
        orbit={(i,j),(j,i)}
        stack=list(orbit)
        while stack:
            a,b=stack.pop()
            for p in perms:
                q=p[a],p[b]
                if q not in orbit:
                    orbit.add(q)
                    stack.append(q)
        remaining-=orbit
        if i!=j:
            sym.append(orbit)
        else:
            assert len(orbit)==n
    blocks=set()
    for bits in product((0,1),repeat=len(sym)):
        row=[1<<i for i in range(n)]
        for bit,o in zip(bits,sym):
            if bit:
                for i,j in o:
                    row[i]|=1<<j
        if all(row[i]==row[j] for i in range(n) for j in range(n) if (row[i]>>j)&1):
            blocks.add(tuple(X[i] for i in range(n) if row[0]>>i&1))
    return blocks


def joint(extra):
    X=list(product(range(8),repeat=2))
    def g(x,f,c):
        i,b=divmod(x[f],2)
        if c<2:
            cycle=((0,1,2),(0,1,3))[c]
            if i in cycle:
                i=cycle[(cycle.index(i)+1)%3]
        else:
            b^=int(i<2)
        return (2*i+b,x[1]) if not f else (x[0],2*i+b)
    G=[lambda x,f=f,c=c:g(x,f,c) for f,c in product(range(2),range(3))]
    if extra:
        G.append(lambda x:tuple(i^2 if i<4 else i for i in x))
    ans=equivalences(X,G)
    assert len(ans)==10
    assert ((0,0),(1,1)) in ans
    return ans


def nonabelian():
    D=list(permutations(range(3)))
    X=list(product(range(4),D))
    mul=lambda a,b:tuple(a[i] for i in b)
    G=[lambda x,p=p:(p[x[0]],x[1]) for p in ((1,2,0,3),(1,3,2,0))]
    # Two independent transposition generators in opposite positions.
    G.extend(lambda x,b=b:(x[0],mul(x[1],b) if x[0]<2 else x[1])
             for b in ((1,0,2),(0,2,1)))
    ans=equivalences(X,G)
    assert len(ans)==7
    for block in ans:
        if len(block)==len(X):
            continue
        assert all(i==0 for i,b in block)
        assert all((0,mul(a,b)) in block for (_,a),(_,b) in product(block,repeat=2))


if __name__=="__main__":
    assert joint(False)==joint(True)
    nonabelian()
    print("PASS 10 common block systems, including diagonal pairing, and 7 in the nonabelian model")
