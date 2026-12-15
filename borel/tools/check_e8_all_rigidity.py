"""Root and valuation controls for E8_ALL_RIGIDITY.md.

Run `python -B tools/check_e8_all_rigidity.py`. Requires SymPy.
"""

from itertools import combinations, product
import sympy as sp


def euclidean_check():
    # Doubled vectors. Every member of E8 of norm squared two is on the list.
    roots = set()
    for i, j in combinations(range(8), 2):
        for r, s in product((-2, 2), repeat=2):
            v = [0] * 8
            v[i], v[j] = r, s
            roots.add(tuple(v))
    roots.update(v for v in product((-1, 1), repeat=8) if sum(v) % 4 == 0)
    assert len(roots) == 240
    B = sp.Matrix(
        [[1] + [-1] * 6 + [1], [2, 2] + [0] * 6]
        + [[-2 * int(k == i) + 2 * int(k == i + 1) for k in range(8)] for i in range(6)]
    )
    # alpha_8=e_7-e_6, so exactly six differences e_2-e_1,...,e_7-e_6.
    assert B.shape == (8, 8)
    C = B * B.T / 4
    assert C.det() == 1
    assert max(sum(row) / min(row) for row in C.inv().tolist()) == 23
    R = sp.Matrix(sorted(roots)) * B.inv()
    assert all(x.is_Integer for x in R)
    assert all(min(row) >= 0 or max(row) <= 0 for row in R.tolist())
    highest = sp.Matrix([2, 3, 4, 6, 5, 4, 3, 2])
    assert C * highest == sp.eye(8)[:, 7]
    rootset = {tuple(r) for r in R.tolist()}
    assert tuple(highest) in rootset
    assert all(hi >= max(R[:, i]) for i, hi in enumerate(highest))
    for i in range(8):
        a = highest.copy()
        while True:
            v = C * a
            j = next((j for j in range(8) if j != i and v[j] > 0), None)
            if j is None:
                break
            a[j] -= v[j]
            assert tuple(a) in rootset and min(a) >= 0
        assert v[i] == 1 and a[i] == highest[i] >= 2 and sum(a) > a[i]
    counts = [sum(1 for x in R[:, j] if x == 0) for j in range(8)]
    assert counts == [84, 56, 44, 28, 32, 46, 74, 126], counts
    # Sum over 120 root lines of the fourfold orthogonal projections.
    T = sp.Matrix(sorted(roots))
    assert T.T * T / 4 == 60 * sp.eye(8)
    normal_check(C, [r for r in rootset if min(r) >= 0])
    print("Orthogonal root counts", counts)
    print("Eight off-wall edges and the 60 I averaging identity checked.")


def normal_check(C, positives):
    """Build first-root tensors in uncentered ambient root coordinates."""
    I = range(8)
    A = C.inv()
    sizes = {True: 0, False: 0}
    ratios = set()
    table = [(r, tuple(C * sp.Matrix(r))) for r in positives]
    assert len(table) == 120
    for m in range(2, 9):
        for active in combinations(I, m):
            inactive = sorted(set(I) - set(active))
            selected = [(r, b) for r, b in table if sum(r[i] for i in active) == 1]
            sizes[len(selected) > 8] += 1

            # Dual coordinates at active simples use fundamental coweights.
            # At inactive positions use actual simple coroot pairings. No
            # weight or orbit table for the angular diagram is needed.
            def q(r, b):
                return [r[i] for i in active] + [b[j] for j in inactive]

            rows = [sp.Matrix([q(r, b) for r, b in selected if r[i]]) for i in active]
            moments = [R.T * R / R.rows for R in rows]
            for k, T in enumerate(moments):
                assert T[:m, :] == sp.diag(*[int(l == k) for l in I])[:m, :]
            # Each T is semidefinite. Irrespective of the labels, the
            # contraction sum a_i*T_i is definite iff the sum is.
            assert sum(moments, sp.zeros(8)).det() > 0
            assert all(sum(T[j, j] for T in moments) > 0 for j in range(m, 8))
            if m == 2:
                for j in range(m, 8):
                    u, v = (T[j, j] for T in moments)
                    if not u * v:
                        continue
                    if u == v:
                        i, k = active
                        p, r = (A[i, t] - A[k, t] for t in active)
                        assert p * r >= 0 and p + r != 0
                    else:
                        ratio = max(u / v, v / u)
                        assert not sp.sqrt(ratio).is_Rational
                        ratios.add(ratio)
    assert sizes == {True: 225, False: 22}
    print("First-root normal tests", sizes, "two-parent ratios", sorted(ratios))


def edge_ode():
    # f(exp(2t)) exp(-dt) sinh(t)=sinh((d+1)t).
    # Applying d^2/dt^2 gives a polynomial identity for the log slope.
    x = sp.symbols("x")
    D = lambda f: sp.expand(x * sp.diff(f, x))
    for n in range(1, 12):
        f = sum(x**i for i in range(n + 1))
        g = 2 * D(f) - n * f
        curvature = sp.expand(f * D(D(f)) - D(f) ** 2)
        assert (
            sp.expand(
                (x - 1) * (4 * curvature + g * g - n * (n + 2) * f * f)
                + 2 * (x + 1) * g * f
            )
            == 0
        )
        h = sp.Poly(sp.cancel(curvature / x), x)
        assert h.LC() == h.TC() == 1
        assert f.subs(x, -1) == 0 if n % 2 else 4 * curvature.subs(x, -1) == n * (n + 2)
    print("Edge slope and unit-root controls passed.")


def escape_check():
    # A squarefree-face gradient with genuinely ramified escape.
    # Phi=s^(-2)(x^2+x^(-2)+y^2+y^(-2)-4)+s^2.
    # Near x=y=1 take angular outputs b and c. Then
    # x^2+x^(-2)=sqrt(4+b^2*s^4/4). Use the analogous expression at y.
    s, b, c = sp.symbols("s b c")
    X, Y = [sp.sqrt(4 + q * q * s**4 / 4) for q in (b, c)]
    a = 2 * s * s - 2 * (X + Y - 4) / (s * s)
    a0 = 2 - (b * b + c * c) / 8
    assert sp.simplify(sp.series(a, s, 0, 6).removeO() - a0 * s**2) == 0
    # Block determinant after eliminating the two angular coordinates.
    det = (4 * X / s**2) * (4 * Y / s**2) * s * sp.diff(a, s)
    assert sp.simplify(sp.limit(s**2 * det, s, 0) - 128 * a0) == 0
    print("Ramified escape e=2: inverse Jacobian vanishes to order 2.")


if __name__ == "__main__":
    euclidean_check()
    escape_check()
    edge_ode()
