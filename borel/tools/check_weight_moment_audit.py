"""Small independent controls for WEIGHT_MOMENT_AUDIT.md.

Use ordinary integer convolution and rectangular coefficient matrices
instead of forming their positive Grams. These examples are Laurent
potentials, unrelated to any assumed irreducible decomposition.
Run sage -python tools/check_weight_moment_audit.py.
"""

from collections import defaultdict
from sage.all import ZZ, QQ, PolynomialRing, matrix

R = PolynomialRing(QQ, names=("A", "B", "Z"))
A, B, Z = R.gens()


def mul(f, g):
    ans = defaultdict(int)
    for (a, b), c in f.items():
        for (i, j), h in g.items():
            ans[a+i, b+j] += c*h
    return {k: v for k, v in ans.items() if v}


def relation(potential, g, bound):
    dx, dy = [{k: v*k[i] for k, v in potential.items()} for i in range(2)]
    cols = {(0, 0, 0): {(0, 0): 1}}
    for degree in range(1, bound+1):
        for i in range(degree+1):
            for j in range(degree+1-i):
                k = degree-i-j
                if i:
                    f = mul(dx, cols[i-1, j, k])
                elif j:
                    f = mul(dy, cols[i, j-1, k])
                else:
                    f = mul(g, cols[i, j, k-1])
                cols[i, j, k] = f
        rows = sorted(set().union(*cols.values()))
        M = matrix(ZZ, [[f.get(k, 0) for f in cols.values()] for k in rows])
        if M.rank() == M.ncols():
            continue
        kernel = M.right_kernel().basis()
        assert len(kernel) == 1
        ans = sum(a*A**i*B**j*Z**k for a, (i, j, k) in zip(kernel[0], cols))
        assert ans.total_degree() == degree
        return ans
    raise AssertionError("volume bound exceeded")


def ends(f):
    n = f.degree(Z)
    high = f.coefficient({Z: n})
    low = f(Z=0)
    return high*(1/high.lc()), low*(1/low.lc())


def check(case):
    if case in (1, 2):
        p = case
        f = {(p, 1): 1, (p, 0): 2, (p, -1): 1, (-1, 0): 1}
        if p == 2:
            f[1, 0] = 1
        g = {(p, 1): 2, (p, -1): 3, (-1, 0): 5}
        V, d = (4, 3) if p == 1 else (6, 5)
        high = A if p == 1 else R.one()
    else:
        f = {(i, j): 2-abs(j) for i in (-1, 1) for j in (-1, 0, 1)}
        g = {(-1, -1): 2, (-1, 1): 3, (1, -1): 5, (1, 1): 7}
        V, d = 8, 6
        high = A**2
        mono = relation(f, {(1, 0): 1}, V)
        assert mono.degree(Z) == d and ends(mono) == (A, A)
        print("matched opposite finite factors before cancellation")

    pot = relation(f, f, V)
    assert pot.degree(Z) == pot.total_degree() == d
    test = relation(f, g, V)
    assert test.degree(Z) == d and test.total_degree() == V
    assert ends(test)[0] == high
    print("case", case, "V,d,leading coefficient", V, d, high)


if __name__ == "__main__":
    for i in (1, 2, 3):
        check(i)
