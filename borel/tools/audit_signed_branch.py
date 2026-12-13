"""A characteristic-zero obstruction to a separate zero-root branch.

Run with sage -python.  Work directly with Weyl alternants and two rows
of their Hessians.  No moment expansions or Schur support tests are used.
"""

from sage.all import QQ, matrix, prod, vector


def columns(kind, t, stop):
    # Monic polynomials for each Weyl column with first and second derivatives.
    p = [(QQ(1), QQ(0), QQ(0)), (t + int(kind == 'B'), QQ(1), QQ(0))]
    for j in range(2, stop + 1):
        c = 1 + int(kind == 'D' and j == 2)
        a, b, e = p[-1]
        f, g, h = p[-2]
        p.append((t*a - c*f, a + t*b - c*g, 2*b + t*e - c*h))
    return p


def jets(kind, x, indices):
    c = [columns(kind, t, max(indices)) for t in x]
    a, b, e = [matrix(QQ, [[p[j][m] for j in indices] for p in c]) for m in range(3)]
    inverse = a.inverse()
    r = b*inverse
    g = r.diagonal()
    v = (e*inverse).diagonal()
    # Gradient and first two Hessian rows of the local log determinant.
    h = matrix(QQ, 2, len(x),
               lambda i, j: int(i == j)*v[i] - r[i, j]*r[j, i])
    return vector(QQ, g), h


def check(kind, height):
    d = 2*height-1
    n = 4*d+1
    x = [QQ(i+3) for i in range(n)]
    lam = list(range(height, 0, -1))+[0]*(n-height)
    gn, hn = jets(kind, x, [n-i-1+l for i, l in enumerate(lam)])
    gd, hd = jets(kind, x, [n-i-1 for i in range(n)])
    g = gn-gd
    # First two Hessian rows of the character, divided by its value.
    h = hn-hd+matrix(QQ, 2, n, lambda i, j: g[i]*g[j])
    residual = g[:2] + h*vector(QQ, [(t*t-4)/t for t in x])
    # For each row use ONLY off-diagonal entries. Polynomial interpolation
    # at 0 gives the contraction with the first moment vector.
    correction = []
    for i in range(2):
        J = range(2, d+2)
        correction.append(sum(h[i,j]*prod(-x[l]/(x[j]-x[l]) for l in J if l != j)
                              for j in J))
    assert matrix(QQ, [residual, correction]).det()
    print(kind, 'height', height, 'rank', n, 'obstruction nonzero', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    for h in (3, 4, 5):
        for group in 'BCD':
            check(group, h)
