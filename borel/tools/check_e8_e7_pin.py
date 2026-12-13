"""Finite root facts for the negative pin of the E7 edge in E8.

Python 3.9+. No representation tables or floating arithmetic.
"""
from itertools import product
from math import prod


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def cartan(n):
    edges = {(0,2),(1,3)} | {(i,i+1) for i in range(2,n-1)}
    return [tuple(2 if i==j else -int((min(i,j),max(i,j)) in edges)
                  for j in range(n)) for i in range(n)]


def basis(n,i):
    return tuple(int(j==i) for j in range(n))


def dual(v,A):
    return tuple(dot(v,a) for a in A)


def positive(A):
    n=len(A)
    seen={basis(n,i) for i in range(n)}
    todo=list(seen)
    while todo:
        b=todo.pop()
        for i,d in enumerate(dual(b,A)):
            if d!=-1:
                continue
            c=tuple(x+int(j==i) for j,x in enumerate(b))
            if c not in seen:
                seen.add(c)
                todo.append(c)
    return sorted(seen,key=sum)


def parity_orbit(q,A):
    seen={q}
    todo=list(seen)
    while todo:
        z=todo.pop()
        for v,a in zip(z,A):
            if v:
                b=tuple((i+j)%2 for i,j in zip(z,a))
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
    return seen


def simple(roots):
    sums={tuple(i+j for i,j in zip(x,y)) for x in roots for y in roots}
    return [x for x in roots if x not in sums]


def is_chain(nodes,A):
    adj={u:[v for v in nodes if dot(u,dual(v,A))==-1] for u in nodes}
    if sorted(map(len,adj.values())) != [1,1]+[2]*(len(nodes)-2):
        return False
    done=set()
    t=[nodes[0]]
    while t:
        u=t.pop()
        done.add(u)
        t.extend(v for v in adj[u] if v not in done)
    return len(done)==len(nodes)


def main():
    A=cartan(7)
    R=positive(A)
    assert len(R)==63 and dual(R[-1],A)==basis(7,0)
    print("E7 highest root",R[-1])
    data=[]
    for u in R:
        vals=[dot(b,dual(u,A)) for b in R]
        ortho=[b for b,v in zip(R,vals) if v==0]
        assert len(ortho)==30
        # X=rho for the nonvanishing tests only.
        data.append((u,(-1)**sum(v<0 for v in vals)*prod(sum(b) for b in ortho)))
    rem=set(product(range(2),repeat=7))
    checks=[]
    while rem:
        q=min(rem)
        O=parity_orbit(q,A)
        assert O<=rem
        rem-=O
        even=[u for u in R if dot(u,q)%2==0]
        n=len(even)
        if n==28:
            J=simple(even)
            assert len(J)==7 and is_chain(J,A)
        if n==36:
            assert q==basis(7,6) and all(b[-1]==0 for b in even)
            assert R[-1][-1]==1
            # 2 omega_7 is in Q and has last coefficient 3.
            assert dual((2,3,4,6,5,4,3),A)==tuple(2*x for x in q)
        values=[sum(c*(-1)**dot(u,q)*sum(u)**j for u,c in data)
                for j in range(1,34,2)]
        j=next(2*k+1 for k,v in enumerate(values) if v)
        if n == 63:
            constant, rem0 = divmod(values[16], prod(sum(u) for u in R))
            assert rem0 == 0 and constant == 70715340 and constant % 11
            # For k>0, v11((33+2k)!/33!) <= (33+2k)/10-3 < k.
            assert 33//11 == 3 and 3+2 < 10
        checks.append((n,len(O),j))
        print("q",q,"roots",n,"orbit",len(O),"first odd derivative",j,
              "at rho",values[(j-1)//2])
    assert sorted(checks)==[(28,36,1),(31,63,1),(36,28,7),(63,1,33)]
    B=cartan(8)
    roots=positive(B)
    theta=roots[-1]
    assert len(roots)==120 and dual(theta,B)==basis(8,7)
    level=[b for b in roots if b[-1]==1]
    assert len(level)==56
    O=parity_orbit(basis(7,6),A)
    assert all(tuple(x%2 for x in dual(b,B)[:7]) in O for b in level)
    print("All 56 first-level E8 roots project to E6-stabilizer parity.")
    # A7 congruence for sum of cubes of integral rescaled coordinates.
    # If T=sum(t_i), sum (8 t_i - T)^3 = 512 S3 - 192 T S2 + 16 T^3.
    assert all((512*k-192*t*j+16*t**3)%32==16
               for j,k in product(range(2),repeat=2) for t in range(1,32,2))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
