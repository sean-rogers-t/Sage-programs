"""Independent raw character controls for A_WALL_TRANSFER.md.

Use interlacing integer rows only, without expanding any alternant
or using the predicted assignment costs to discard weights.
Run with Sage Python or ordinary Python with SymPy.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial

from sympy import Matrix, Rational, zeros


@lru_cache(None)
def weights(shape):
    if len(shape) == 1:
        return {shape: 1}
    all_rows = product(*(range(b, a+1) for a, b in zip(shape, shape[1:])))
    result = Counter()
    total = sum(shape)
    for next_row in all_rows:
        last = total-sum(next_row)
        for nu, mult in weights(next_row).items():
            result[nu+(last,)] += mult
    return result


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def jets(labels, w, signs, direction, cap):
    """All coefficients through cap, multiplied by cap!, weights times n."""
    shape = tuple(sum(labels[i:]) for i in range(len(labels)+1))
    n = len(shape)
    assert len(w) == len(signs) == len(direction) == n
    assert sum(w) == sum(direction) == 0
    assert all(abs(u) == 1 for u in signs[:-1]) and signs[-1] != 0
    assert all(a >= b for a, b in zip(w, w[1:]))
    height = dot(shape, w)
    size = sum(shape)
    result = [([0]*n, [[0]*n for i in range(n)]) for k in range(cap+1)]
    for nu, mult in weights(shape).items():
        loss = height-dot(nu, w)
        assert loss >= 0
        sign = (-1)**sum(d for d, u in zip(nu, signs) if u < 0)
        sign *= abs(signs[-1])**nu[-1]
        coords = [n*d-size for d in nu]
        for k in range(cap-loss+1):
            c = mult*sign*dot(nu, direction)**k*(factorial(cap)//factorial(k))
            G, J = result[k+loss]
            for i, x in enumerate(coords):
                G[i] += c*x
                for j, y in enumerate(coords):
                    J[i][j] += c*x*y
    return [(Matrix(g), Matrix(J)) for g, J in result]


def zero_through(data, last):
    for G, J in data[:last+1]:
        assert not any(G) and not any(J)


def mixed_block(data, N, outside):
    n = len(N)
    zero_through(data, len(data)-2)
    G, J = data[-1]
    assert not any(G)
    assert J.rank() >= 2
    ext = zeros(n, len(outside))
    for i, slot in enumerate(outside):
        ext[slot, i] = 1
    assert not any(ext.T*J*ext)
    assert (J*ext).rank() == 1
    assert (J*ext).row_join(Matrix(N)).rank() == 1
    return J.rank()


def two_exchanges(m):
    """Two exterior slots and m active slots, m=4 or 6."""
    n = m+2
    labels = (0, 1, 1, 1)+(0,)*(n-5)
    N = (0,)+(1,)*(m//2)+(-1,)*(m//2)+(0,)
    scales = [(1, (0,)*n), (2, (0, 2, -2, 1, -1)+(0,)*(n-5))]
    cancellations = []
    for cost, direction in scales:
        w = (cost,)+(0,)*m+(-cost,)
        probes = []
        for s in [1, -1]:
            signs = (1,)+N[1:-1]+(s,)
            data = jets(labels, w, signs, direction, cost)
            zero_through(data, cost-1)
            G, J = data[-1]
            assert G.row_join(Matrix(N)).rank() == 1
            probes.append(G[1])
        # Rightmost base exponent is zero and the first gap is one.
        # Use an affine interpolation only to locate the cancellation.
        # Then rerun the original weight sum at the resulting value.
        s = -Rational(probes[0]+probes[1], probes[0]-probes[1])
        assert s != 0
        signs = (1,)+N[1:-1]+(s,)
        data = jets(labels, w, signs, direction, cost)
        rank = mixed_block(data, N, (0, n-1))
        cancellations.append(s)
        print("m", m, "D", cost, "cancel at", s, "rank", rank)
    assert len(cancellations) == 2 and cancellations[0] == cancellations[1]


def exterior_zero():
    labels = (1, 1, 1, 0, 0)
    w = (1, 1, 1, 1, -2, -2)
    N = (1, 1, -1, -1, 0, 0)
    data = jets(labels, w, N[:4]+(1, -1), (0,)*6, 3)
    rank = mixed_block(data, N, (4, 5))
    print("vanishing exterior character, rank", rank)


def internal_first():
    for m in (4, 6):
        n = m+2
        labels = (0, 1, 1, 1)+(0,)*(n-5)
        signs = (1,)+(1,)*(m//2)+(-1,)*(m//2)+(-1,)
        d = (0, 2, -2, 1, -1)+(0,)*(n-5)
        w = (4,)+(0,)*m+(-4,)
        data = jets(labels, w, signs, d, 3)
        zero_through(data, 1)
        G, J = data[2]
        assert not any(G) and J.rank() >= 2
        assert not any(J[:, 0]) and not any(J[:, n-1])
        assert J*Matrix(d) == 3*n*data[3][0]
        print("m", m, "internal first, rank", J.rank())


if __name__ == "__main__":
    exterior_zero()
    internal_first()
    two_exchanges(4)
    two_exchanges(6)
