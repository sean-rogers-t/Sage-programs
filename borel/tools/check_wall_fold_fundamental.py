"""Exact supporting checks for WALL_FOLD_FUNDAMENTAL.md.

Run with Python 3 and SymPy. All algebra is rational or over F_32003.
"""

from itertools import product
from math import prod
import sympy as s


def diagram(n):
    C = 2 * s.eye(n)
    for i, j in [(1, 3), (2, 4)] + [(k, k + 1) for k in range(3, n)]:
        C[i - 1, j - 1] = C[j - 1, i - 1] = -1
    todo = list(s.eye(n).columnspace())
    seen = set()
    while todo:
        b = todo.pop()
        if tuple(b) in seen:
            continue
        seen.add(tuple(b))
        for j, x in enumerate(C * b):
            if x:
                todo.append(b - x * s.eye(n)[:, j])
    assert len(seen) == {6: 72, 7: 126, 8: 240}[n]
    return C, [s.Matrix(b) for b in seen]


def verify_e(n):
    C, roots = diagram(n)
    E = s.eye(n)
    for j in range(n):
        adj = [i for i in range(n) if C[i, j] == -1]
        layer = [b for b in roots if b[j] == 1]
        beta = sum(layer, s.zeros(n, 1)) / len(layer)
        assert C * beta == E[:, j] / C.inv()[j, j] and C.inv()[j, j] > 1
        if len(adj) > 1:
            # Choose any attached chain of length >=2, if present.
            chains = []
            for k in adj:
                prev = j
                cur = k
                d = 1
                while True:
                    ne = [i for i in range(n) if i != prev and C[i, cur] == -1]
                    if not ne:
                        chains.append((d, k))
                        break
                    if len(ne) > 1:
                        break
                    d += 1
                    prev, cur = cur, ne[0]
            d, k = max(chains)
            if d >= 2:
                continue
            # The singleton factors out, leaving an orbit spanning n-2.
            I = [i for i in range(n) if i not in (j, k)]
            pts = {tuple((b - beta)[i] for i in I) for b in layer}
            assert len(pts) * 2 == len(layer)
            assert s.Matrix(list(pts)).rank() == n - 2
            for l, sgn in product(range(n - 2), (1, -1)):
                h = max(sgn * v[l] for v in pts)
                low = min(sgn * v[l] for v in pts)
                face = [v for v in pts if sgn * v[l] == h]
                opposite = [v for v in pts if sgn * v[l] == low]
                if h <= 0 or s.Matrix(face).rank() != n - 2:
                    continue
                if h > -low or (h < -low and len(opposite) == 1):
                    print(
                        "facet witness",
                        n,
                        j + 1,
                        sgn * (I[l] + 1),
                        h,
                        -low,
                        len(face),
                        len(opposite),
                    )
                    break
            else:
                raise AssertionError("no facet witness")
            continue

        if not any(C * b == E[:, j] for b in roots):
            continue
        # Adjoint ray. Check the second-layer obstruction at alpha^vee(i).
        assert C.inv()[j, j] == 2
        assert sum(b[j] == 2 for b in roots) == 1
        i = adj[0]
        pair = lambda b: C.row(i).dot(b)
        eta = [b - beta for b in layer]
        assert max(abs(pair(b)) for b in eta) == 1
        zero = [list(b) for b in eta if pair(b) == 0]
        assert s.Matrix(zero).rank() == n - 2
        N0 = len(zero)
        N1 = sum(pair(b) == 1 for b in eta)
        n1 = sum(b[j] == 0 and pair(b) == 1 for b in roots)
        assert (N0, N1, n1) == {6: (8, 6, 8), 7: (16, 8, 16), 8: (32, 12, 32)}[n]
        assert 4 * n1 != N0 * N1
        print("residual root circle", n, j + 1, "N0,N1,n1", N0, N1, n1)


def spin():
    # Smooth modular critical points from SPIN_MINUSCULE_MONODROMY.
    # Rebuild the Hessian and cubic from the weights independently.
    p = 32003
    iv = lambda a: pow(int(a), -1, p)
    rows = [
        ([22485, 13922, 27576, 24246, 12664], 25892),
        ([22415, 26678, 24896, 24081, 12229, 29399], 18377),
        ([13647, 19336, 4945, 12939, 21331, 1584, 27596], 30632),
    ]
    for z, U in rows:
        n = len(z)
        assert (U * U - prod(z)) % p == 0
        a = prod(x + 1 for x in z) * iv(U) % p
        b = prod(x - 1 for x in z) * iv(U) % p
        u = [(x - 1) * iv(x + 1) % p for x in z]
        c = [(a * x + b * iv(x)) % p for x in u]
        terms = [
            (s.Matrix(e), prod(x for x, k in zip(z, e) if k == 1) * iv(U) % p)
            for e in product((-1, 1), repeat=n)
            if prod(e) == 1
        ]
        grad = sum((w * m for w, m in terms), s.zeros(n, 1))
        assert list((2 * grad) % p) == c
        H = sum((w * w.T * m for w, m in terms), s.zeros(n)) % p
        assert H.det() % p == 0
        v = list(H.adjugate()[:, 0])
        v = [int(w) * iv(sum(x * y for x, y in zip(v, c))) % p for w in v]
        assert sum(int(w.dot(v)) ** 3 * m for w, m in terms) % p != 0
        g = (a - b) * iv(a + b) % p
        h = (1 - 2 * a * sum(x * y for x, y in zip(u, v))) % p
        q = 4 * a * b % p
        D = [(2 * y * g * x - g - h) % p for x, y in zip(c, v)]
        F = s.Matrix(
            [
                [x * x * y * y % p, x * x % p, x * y % p, y * y % p, 1]
                for x, y in zip(c, v)
            ]
        )
        det = F[:5, :].det() % p
        assert det == {5: 6896, 6: 11227, 7: 11621}[n] and all(D) and a * b * g * h % p
        for x, y, w, d in zip(c, v, u, D):
            assert (
                d * (a * w - b * iv(w)) - (2 * y * (x * x - q) - (1 + g * h) * x)
            ) % p == 0
        print("half-spin", n, "feature determinant", det)
    c, v, g, h, q = s.symbols("c v g h q")
    cleared = (2 * v * g * c - g - h) ** 2 * (c * c - q) - (
        2 * v * (c * c - q) - (1 + g * h) * c
    ) ** 2
    reduced = (
        -4 * c**4 * v**2
        + 4 * c**3 * v
        + 4 * (q + q / (1 - g**2)) * c**2 * v**2
        - (1 - h**2) * c**2
        - 4 * q * c * v
        - 4 * q * q * v * v / (1 - g**2)
        - q * (g + h) ** 2 / (1 - g**2)
    )
    assert s.cancel(cleared - (1 - g * g) * reduced) == 0


if __name__ == "__main__":
    for n in (6, 7, 8):
        verify_e(n)
    spin()
