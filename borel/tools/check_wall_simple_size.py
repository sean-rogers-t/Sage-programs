"""Supports, retained letter counts and end width rows for E."""
import sympy as s
from check_wall_effective import orbit_test, diagram


def supports(r):
 C=diagram('E'+str(r))
 for M in range(1,2**r-1):
    I=[i for i in range(r) if M>>i&1]
    if not orbit_test(C,set(range(r))-set(I)):continue
    k={}
    for i in I:
        q=[i]
        for u in q:
            q+= [j for j in range(r) if j not in I+q and C[u][j]==-1]
        k[i]=len(q)
    v={i:sum(k[j] for j in I if C[i][j]==-1) for i in I}
    yield I,k,v

def costs(r,I):
 A=s.Matrix(diagram('E'+str(r))).inv()
 return [[int(3*(A[j,i]+A[(5-j if r==6 and j!=1 else j),i])) for i in I] for j in [0,1,r-1]]
