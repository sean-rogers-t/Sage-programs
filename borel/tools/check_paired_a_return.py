"""Sage Python controls for PAIRED_A_ROOT_RETURN.md."""
from sage.all import QQ, ZZ, matrix, PolynomialRing, binomial


def root_end():
    # SL4 exterior square. Put a=x1*x3, t=x3*x4, d=x2*x3,
    # r=x2/x3, b=d/r. a,t,d are coordinates on the effective
    # torus, with a*r*t=1. The potential is the sum of these
    # three letters and their inverses. A,T,D are their log
    # derivatives. Use tangential Y=A+D, U=T, normal eta=A-D.
    R = PolynomialRing(QQ, names=("t", "r", "Y", "U", "u", "Z"))
    t, r, Y, U, u, Z = R.gens()
    # Eliminate d via d=r*(Z-eta)/u, d^2-(Y-A)d-1=0.
    A_num = 1-(r*t)**2
    d_num = r*t*(Z+Y)-2*A_num  # denominator t*u
    f = r*d_num**2-(Y*r*t-A_num)*u*d_num-r*(t*u)**2
    N = f.resultant(t*t-U*t-1, t)
    assert N.degree(Z) == 4 and N(r=0) == 4*u*u
    print("SL4 root reduction retains no finite factor")


def schur_at_signs(exponents, neg):
    # Complete homogeneous functions by elementary generating series.
    n = len(exponents)
    top = [v-exponents[-1]-(n-1-j) for j, v in enumerate(exponents)]
    h = [ZZ(1)]+[ZZ(0)]*(top[0]+n)
    for i in range(n):
        a = -1 if i < neg else 1
        for k in range(1, len(h)):
            h[k] += a*h[k-1]
    return matrix(ZZ, n, n,
                  lambda i,j: h[top[i]-i+j] if top[i]-i+j >= 0 else 0).det()


def pin(a, t):
    h = len(a)
    exponents = list(reversed(a))+[-x for x in a]
    v = schur_at_signs(exponents, 2*t)
    D = matrix(ZZ, [[x**(2*j) for x in a] for j in range(h-t)] +
               [[(-1)**x*x**(2*j) for x in a] for j in range(t)]).det()
    assert bool(v) == bool(D)
    # Also check the squared numerator with normalization by the
    # Weyl denominator on the all-positive pin. Ratio to t=0 removes
    # all weight-dependent constants, including products of entries.
    return v, D


def main():
    root_end()
    count = 0
    for h in (3, 5, 7, 9, 11):
        tests = ([1+3*j for j in range(h)], [2+4*j for j in range(h)],
                 [2+3*j+j//2 for j in range(h)],
                 [2+2*j+int(j >= h//2) for j in range(h)])
        for t in range(1, h//2+1):
            scale = None
            for i,a in enumerate(tests):
                v, D = pin(a, t)
                v0, D0 = pin(a, 0)
                assert v0 and D0
                if i == 0:
                    assert D
                if i == 1:
                    assert not D
                if D:
                    ratio = QQ(v*D0**2)/QQ(v0*D**2)
                    if scale is None:
                        scale = ratio
                    assert ratio == scale
                count += 1
    for m in range(2, 151):
        n = 4*m
        for ell in range(1, n//2):
            size = binomial(n-2, ell)
            if ell == n//2-1:
                size //= 2
            assert size % 2 == (0 if ell % 2 else
                                binomial(n//2-1, ell//2) % 2)
    print(count, "Jacobi-Trudi comparisons and binomial label tests passed")


if __name__ == "__main__":
    main()
