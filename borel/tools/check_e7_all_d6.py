"""D6 angular critical degree and visible displacement in E7, node 2."""
from itertools import product, combinations
from math import prod

# Count the pole and horizontal-boundary terms on a general projective line.
c = (-4,) + (1,) * 6


def half_l1(m):
    return (
        sum(
            abs(sum(v * r for v, r in zip(m, eps)))
            for eps in product([-1, 1], repeat=len(m))
        )
        // 2
    )


counts = [half_l1(c[:j] + c[j + 1 :]) for j in range(7)]
assert counts == [60] + [130] * 6
balanced = [
    e for e in product([-1, 1], repeat=7) if sum(v * r for v, r in zip(c, e)) == 0
]
assert len(balanced) == 12
infty = sum(sum(max(0, k * t) for k, t in zip(c, e)) for e in balanced)
base = sum(prod(e[1:]) == -1 for e in product([-1, 1], repeat=7))
assert base == 64 and infty == 60
assert 2 * sum(counts) - base * 3 - infty * 2 == 342 * 4
assert 16 * 5292 + 4 * 342 * 63 == 170856

# Check the first correction directly by decomposing the spin product.
from collections import Counter


def spin(parity):
    return [e for e in product([-1, 1], repeat=6) if prod(e) == parity]


spintensor = Counter(
    tuple((h + k) // 2 for h, k in zip(v, w)) for v in spin(1) for w in spin(-1)
)
vector = [tuple(a * int(i == j) for i in range(6)) for j in range(6) for a in (-1, 1)]


def exterior(d):
    return Counter(tuple(map(sum, zip(*B))) for B in combinations(vector, d))


assert spintensor == exterior(1) + exterior(3) + exterior(5)
p = 1009


def inv(a):
    return pow(a, -1, p)


def dot(a, b):
    return sum(u * v for u, v in zip(a, b)) % p


def example(x):
    if any((a * a - 1) % p == 0 for a in x):
        return
    if any((a * a + 1) % p == 0 for a in x):
        return
    u = [a * inv(x[0]) % p for a in x[1:]]
    if any((a * a - 1) % p == 0 for a in u):
        return
    y = [(a + inv(a)) % p for a in x]
    z = [(a - inv(a)) % p for a in x]
    n = [a * inv(b) % p for a, b in zip(c, z)]
    if dot(n, y):
        return
    dr = -4 * sum(a * b * inv(h) ** 2 for a, b, h in zip(n, y, z)) % p
    s = [(1 + a) * inv(1 - a) % p for a in u]
    L = [(a, h, k) for k, a in enumerate(s, 1) for a, h in ((a, 1), (inv(a), -1))]
    X = 0
    dx = 0
    for i in (1, 3):
        for J in combinations(L, i):
            v = prod(a for a, h, k in J)
            X += v
            dx += v * sum(n[k] * h for a, h, k in J)
    shift = (dx + n[0] * inv(4) * X) % p
    if not dr * shift:
        return

    def f(a):
        # mixed root (alpha, signs)/2
        r = (1, -1, 1, 1, 1, 1, 1)
        l = (2 * a[0] + dot(a[1:], r[1:]) * inv(2)) % p
        return [(a[0] - l * inv(4)) % p] + [
            (a[i] - r[i] * l * inv(2)) % p for i in range(1, 7)
        ]

    Y = f(y)
    N = f([n[0] * inv(8) % p] + n[1:])
    N[0] = N[0] * 8 % p
    M = [[a * a, b * b, (b * d) ** 2] for a, b, d in zip(c, N, Y)]
    a, b, d = M[:3]
    det = sum(a[j] * (b[j - 2] * d[j - 1] - b[j - 1] * d[j - 2]) for j in range(3)) % p
    if not det:
        return
    return dr, shift, det


x = [141, 909, 538, 927, 286, 802, 57]
assert (prod(x[1:]) - x[0] ** 4) % p == 0
assert example(x) == (489, 88, 41)
print(
    "D6 angular branch degree 342; first normal displacement and rotated conormal checked; E7 lower bound 170856"
)
