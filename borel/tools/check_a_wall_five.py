"""Independent real-face checks from complete homogeneous polynomials.

Work over the integers. Coefficients at the small outside letter
automatically include the changes from the Vandermonde prefactor.
"""
from itertools import product, permutations
from math import prod
import sympy as sp


def mul(a, b):
    # Bivariate quotient Z[d,t]/(d^5,t^2); d = relative line displacement.
    out = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if i+k <= 4 and j+l < 2:
                pair = i+k, j+l
                out[pair] = out.get(pair, 0) + x*y
    return {p: c for p, c in out.items() if c}


def series(t, direction, limit, extra):
    h = [{(0, 0): 1}] + [{} for _ in range(limit)]
    letters = [{(0, 0):x, (1, 0):x*y} for x, y in zip(t, direction)]
    if extra:
        letters.append({(0, 1):1})
    for x in letters:
        for i in range(1, limit+1):
            for p, c in mul(x, h[i-1]).items():
                h[i][p] = h[i].get(p, 0)+c
    return h


def schur(h, labels):
    shape = [sum(labels[i:]) for i in range(len(labels))]
    n = len(shape)
    out = {}
    for perm in permutations(range(n)):
        sign = (-1)**sum(perm[i] > perm[j] for i in range(n) for j in range(i+1, n))
        v = {(0, 0): sign}
        for i, j in enumerate(perm):
            a = shape[i]-i+j
            if a < 0:
                v = {}
                break
            v = mul(v, h[a])
        for p, c in v.items():
            out[p] = out.get(p, 0)+c
    return out


def main():
    ns = 0
    for k in (2, 3):
        t = (1,)*k+(-1,)*(4-k)
        m = k*(4-k)
        directions = [(1, 3, 5, 7), (-1, -2, 3, 1), (5, 0, -1, 0)]
        dirs = [tuple(int(j == i) for j in range(4)) for i in range(4)]
        charts = {v:series(t, v, 18, True) for v in dirs+directions}
        for labels in product((1, 3, 5), repeat=3):
            R = {v:schur(h, labels) for v, h in charts.items()}
            assert all(R[v].get((i, 0), 0) == 0 for v in R for i in range(m))
            ratios = set()
            for v in directions:
                value = prod(v[i]-v[j] for i in range(k) for j in range(k, 4))
                if value:
                    ratios.add(sp.Rational(R[v][m, 0], value))
                else:
                    assert R[v].get((m, 0), 0) == 0
            assert len(ratios) == 1 and 0 not in ratios
            T = R[dirs[0]].get((0, 1), 0)
            gradient = [R[v].get((1, 1), 0) for v in dirs]
            height = sum(i*a for i, a in enumerate(labels, 1))
            assert sum(gradient) == (height-1)*T
            centered = [5*g-height*T for g in gradient]+[(5-height)*T]
            assert sum(centered) == 0
            if k == 2:
                a = centered[0]
                assert not T and a and centered == [a, a, -a, -a, 0]
            else:
                assert height > 5 and T and centered[-1] != 0
                assert centered[0] == centered[1] == centered[2]
            ns += 1
    x, y, z = sp.symbols('x y z')
    assert sp.hessian(x*y*z, [x, y, z]).det() == 2*x*y*z
    # Confluent singular zeros with two odd differences
    count = 0
    for n in range(3, 7):
        for k in range(1, n):
            t = (1,)*k+(-1,)*(n-k)
            vectors = [tuple(int(j == i) for j in range(n)) for i in range(n)]
            vectors.extend(tuple(int(j in (a,b)) for j in range(n))
                           for a in range(n) for b in range(a+1,n))
            H = {v:series(t, v, 3*n, False) for v in vectors}
            for labels in product((0,1,2), repeat=n-1):
                if labels.count(1) != 2:
                    continue
                data = {v:schur(h, labels) for v,h in H.items()}
                if any(F.get((i,0),0) for i in (0,1) for F in data.values()):
                    continue
                def val(i, j):
                    return data[tuple(int(h in (i,j)) for h in range(n))].get((2,0),0)
                A = sp.Matrix([[2*val(i,i) if i==j else val(i,j)-val(i,i)-val(j,j)
                                for j in range(n)] for i in range(n)])
                assert A.rank() == n-1
                count += 1
    assert count
    print("PASS:",ns,"five-letter charts,",count,"two-label Hessians")


if __name__ == '__main__':
    main()
