"""Reproduce exact rank witnesses for two infinite negative return families.

Run via sage -python. The modular tests certify nonzero integer determinants.
The forced zeroes are proved symbolically in B_TENSOR_NEGATIVE_RETURN.md.
"""
from sage.all import ZZ, QQ, GF, matrix, binomial


def block(t):
    p = [1]
    for j in range(t):
        p += [-(v+2*3**j*(1 if v>0 else -1)) for v in p]
    return p


def staircase_cols(size,j):
    # Exponents of the ascending Schur alternant on size letters.
    return list(range(size-j))+list(range(size-j+1,size+j,2))


def labels(x):
    n = len(x)
    return [(v-2*(n-i)+1)//2 for i,v in enumerate(sorted(map(abs,x),reverse=True))]


def base(u):
    t = 2*u+2
    X = block(t)
    N = len(X)
    m = N-u
    n = m+1
    assert all(v%4==1 for v in X)
    assert len(set(map(abs,X)))==N
    assert all(sum(x**j for x in X)==0 for j in range(1,t,2))
    p = 10007
    M = matrix(GF(p),[[pow(x,j,p) for j in range(2*N)] for x in X])
    failures = []
    seen = set()
    for r in range(m+1):
        s = m-r
        j = r-s-1 if r>s else s-r
        seen.add(j)
        E = sorted(list(range(0,2*r,2))+list(range(1,2*s,2)))
        assert E==staircase_cols(m,j)
        if not M[:m,E].det():
            failures.append((r,s,j))
        if u==1:
            rank = matrix(QQ,[[v**k for k in E] for v in X]).rank()
            assert rank==m-(j==u+1)
    assert seen==set(range(n))
    assert failures==[(N//2+1,N//2-u-1,u+1)]
    r,s,j = failures[0]
    assert not (r&s) and binomial(m,r)%2
    print("Base",n,"sole zero square determinant",failures[0])
    if u==1:
        print("Signed entries",X)
        print("Highest vector weight",labels(X))
        assert labels(X)==[25,25,24,24,20,20,19,19,6,6,5,5,1,1,0,0]
    # Upper staircases used only in the induction step.
    assert len(set(v%p for v in X))==N
    for j in range(n,N):
        det = M[:,staircase_cols(N,j)].det()
        print("Full block staircase",j,"alternant mod",p,det)
        assert det
    # The special block collision removes two opposite signs
    # for each choice of the remaining t-3 shifts.
    shifts = [2,6,8]+[100**i for i in range(1,t-2)]
    special = [1]
    for d in shifts:
        special += [-(v+d*(1 if v>0 else -1)) for v in special]
    rest = [v for v in special if -v not in special]
    assert len(rest)==3*N//4 and len(set(map(abs,rest)))==len(rest)
    assert N//4+u+1<n


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for u in (1,3):
        base(u)
