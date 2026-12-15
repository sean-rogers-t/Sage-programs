"""Independent B16 check from the full Weyl character at repeated letters.

Pure Python. All arithmetic is integral. A pinned determinant omits only the
constant confluent Vandermonde among the pins, which cannot affect constancy.
No rank test on signed frequencies is used.
"""
from math import comb


WEIGHT = (25,25,24,24,20,20,19,19,6,6,5,5,1,1,0,0)


def det(M):
    M = [list(row) for row in M]
    den = sign = 1
    for i in range(len(M)-1):
        j = next((j for j in range(i,len(M)) if M[j][i]), None)
        if j is None:
            return 0
        if j != i:
            M[i], M[j] = M[j], M[i]
            sign *= -1
        for j in range(i+1,len(M)):
            for k in range(i+1,len(M)):
                numerator = M[j][k]*M[i][i]-M[j][i]*M[i][k]
                M[j][k], rem = divmod(numerator, den)
                assert rem == 0
        den = M[i][i]
    return sign*M[-1][-1]


def characters(lam):
    n = len(lam)
    indices = [k+n-1-i for i,k in enumerate(lam)]
    pol = [[1],[1,1]]
    while len(pol)<=max(indices):
        v = [0]+pol[-1]
        for i,c in enumerate(pol[-2]):
            v[i] -= c
        pol.append(v)
    polys = [pol[d] for d in indices]
    for r in range(n):
        # Repeated columns divided by their Vandermonde.
        pins = [[sum(p[j]*comb(j,i)*z**(j-i) for j in range(i,len(p)))
                 for p in polys]
                for z,repeat in [(-2,r),(2,n-1-r)] for i in range(repeat)]
        cofactor = [(-1)**i*det([row[:i]+row[i+1:] for row in pins]) for i in range(n)]
        num = [sum(c*p[i] for p,c in zip(polys,cofactor) if i<len(p))
               for i in range(max(indices)+1)]
        for z,repeat in [(-2,r),(2,n-1-r)]:
            for _ in range(repeat):
                for i in range(len(num)-2,-1,-1):
                    num[i] += z*num[i+1]
                assert num.pop(0)==0
        while num and num[-1]==0:
            num.pop()
        yield len(num)-1   # -1 denotes identically zero


if __name__=="__main__":
    assert list(characters((0,)*16))==[0]*16
    degrees = list(characters(WEIGHT))
    assert [r for r,d in enumerate(degrees) if d<=0]==[9]
    assert degrees[9]==-1
    assert sum(comb(15,r) for r,d in enumerate(degrees) if d<=0)==5005
    print("B16 univariate character degrees by number of minus pins:",degrees)
    print("Exactly 5005 constant restrictions, all identically zero.")
