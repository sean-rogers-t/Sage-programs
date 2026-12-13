"""Projected mixed-chord tests for all nonadjacent E pairs."""
from itertools import combinations
import sympy as S
from check_wall_field_chord import p,test
from check_wall_field_pencil import cartan_E
from check_wall_field_two import path,radicals


def path_data(A,i,j):
    q=path(A,i,j)
    alpha=[int(k in q) for k in range(A.rows)]
    words=[q[:0:-1],q[:-1]]
    def project(b):
        return [x-b[i]*t for k,(x,t) in enumerate(zip(b,alpha)) if k!=i]
    B=[]
    for word in words:
        v=[list(b) for b in radicals(A,i,j,word)]
        v.remove(alpha)
        B.append(list(map(project,v)))
    T=A.inv()[:,[i,j]]
    W=[]
    for word in words:
        D=T.copy()
        for k in word:
            D[k,:]-=A[k,:]*D
        W.append(S.Matrix.hstack(*(S.Matrix(project(list(D[:,k]))) for k in range(2))))
    U=(W[0]-W[1]).T.applyfunc(lambda x:int(x.p)*pow(int(x.q),-1,p)%p)
    return B,[[int(x) for x in row] for row in U.tolist()]


if __name__=="__main__":
    import sys
    assert S.isprime(p)
    for r in map(int,sys.argv[1:] or [6,7,8]):
        A=cartan_E(r)
        for i,j in combinations(range(r),2):
            if A[i,j]: continue
            result=test(*path_data(A,i,j),1000*r+100*i+10*j)
            print(r,i+1,j+1,result,flush=True)
            assert len(result)==6

