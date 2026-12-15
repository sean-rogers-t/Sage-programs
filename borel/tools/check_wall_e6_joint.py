"""Controls for independent E6 signs. Run with python -B and SymPy.

Check the facet estimate by the D4 minuscule tensor rule on every
support, including interior ends. Check the two failed plane germs and
the trace constants using actual E6 weights. Symbolically recompute the
transverse coefficients and the two edge cancellation identities.
"""
from collections import Counter
from itertools import product
import sympy as s
from check_wall_det_end_rays import dot, graph, inverses, freudenthal, orbit

C = graph(6)
D = [tuple(r[1:5]) for r in C[1:5]]
den, M = inverses(C)
B = s.Matrix(D).inv()
u = [tuple(int(i == j) for i in range(4)) for j in range(4)]


def facets():
    tested = 0
    for labels in product(range(2), repeat=6):
        mu = labels[1:5]
        if not any(mu):
            continue
        v = [B * s.Matrix(w) for w in orbit(D, mu)]
        for j in range(4):
            h = max(w[j] for w in v)
            top = [list(w) for w in v if w[j] == h]
            if s.Matrix(top).rank() < 4:
                continue
            for outer, i in [(0, 1), (5, 3)]:
                # The terms of the first layer come from the tensor of
                # the highest D4 module with one minuscule triality
                # representation, omitting the top constituent exactly
                # when the end is missing. Which terms occur depends only
                # on support by the minuscule tensor rule, also seen here
                # in the pairings 0,+1,-1 on simple coroots.
                rr = orbit(D, u[i])
                assert len(rr) == 8 and set(sum(rr, ())) == {-1, 0, 1}
                allowed = [
                    r
                    for r in rr
                    if (labels[outer] or r != u[i])
                    and all(a + b >= 0 for a, b in zip(r, mu))
                ]
                bound = B[j, i] - int(not labels[outer] and j == i)
                assert max((B * s.Matrix(r))[j] for r in allowed) >= bound
                if not labels[outer] and j == i:
                    assert dot(M[j + 1], labels) == 2 * dot(M[outer], labels)
                tested += 1
    print("First-layer facet inequalities", tested)


def values(lam):
    weights = freudenthal(C, lam, lambda _: True)
    count, moment = Counter(), Counter()
    tri = lam[0] and not any(lam[1:])
    for w, m in weights.items():
        diff = [a - b for a, b in zip(lam, w)]
        i, j = (dot(M[k], diff) // den for k in (0, 5))
        if tri:
            i -= j
        assert min(i, j) >= 0
        count[i, j] += m
        moment[i, j] += w[2] ** 2 * m
    return count, moment


def exceptional():
    one, exceptional650, middle, adj2 = (
        (1, 0, 0, 0, 0, 0),
        (1, 0, 0, 0, 0, 1),
        (0, 0, 0, 1, 0, 0),
        (0, 2, 0, 0, 0, 0),
    )
    for lam, dim, want in [
        (one, 27, None),
        (exceptional650, 650, s.Rational(1024, 75)),
        (middle, 2925, s.Rational(32768, 77175)),
        (adj2, 2430, s.Rational(7168, 50625)),
    ]:
        vals, mom = values(lam)
        assert sum(vals.values()) == dim
        C0 = s.Integer(vals[0, 0])
        scale = s.Rational(sum(mom.values()), 2)
        b, c = vals[1, 0] / C0, vals[0, 1] / C0
        if want:
            assert C0 * b * b * c * c / scale == want
        if lam == exceptional650:
            assert {j: m for (i, j), m in vals.items() if not i} == {0: 1, 1: 8, 2: 1}
        if lam in (one, exceptional650):
            x, y = s.symbols("x y")
            a = s.Rational(2, 3) if lam == one else 2

            def H(h, k):
                return sum(
                    m * x**i * y**j * (i - a) ** h * (j - a) ** k
                    for (i, j), m in vals.items()
                )

            T = sum(m * x**i * y**j for (i, j), m in mom.items())
            assert s.expand(T).coeff(x, 1).coeff(y, 0) == 4
            assert T.subs({x: 0, y: 0}) == 0
            det = H(2, 0) * H(0, 2) - H(1, 1) ** 2
            q = s.cancel(det / T)
            assert q.is_polynomial(x, y) and q.subs({x: 0, y: 0}) != 0
    print("Two genuinely singular corners and all three trace constants passed")


def plane():
    k, L, eps = s.symbols("k L eps")
    x, y = s.symbols("x y")
    X, Y = eps + k * eps**2, -eps + k * eps**2
    for balanced in (False, True):
        deg = lambda d: (d, 0, 0, 0, 0, d * int(balanced))
        # Verify the relevant jet twice by full weight lowering through
        # degree two, including the two directions of the triangle.
        for d in (2, 3):
            lam = deg(d)
            wt = freudenthal(C, lam, lambda z: z[0] + z[-1] * int(balanced) <= 2)
            f = t = 0
            for w, m in wt.items():
                diff = [a - b for a, b in zip(lam, w)]
                i, j = (dot(M[h], diff) // den for h in (0, 5))
                if not balanced:
                    i -= j
                f += m * x**i * y**j
                t += m * x**i * y**j * w[2] ** 2
            assert (
                f
                == 1 + 8 * (x + y) + 36 * (x * x + y * y) + (64 + 8 * balanced) * x * y
            )
            assert t == 4 * (x + y) + 40 * (x * x + y * y) + (64 + 4 * balanced) * x * y

        def D(z, g):
            return z * g.diff(z) - L * g

        det = D(x, D(x, f)) * D(y, D(y, f)) - D(x, D(y, f)) ** 2
        on = lambda g: s.expand(g.subs({x: X, y: Y})).coeff(eps, 2)
        (k0,) = s.solve(on(det), k)
        assert (
            s.simplify(
                on(t).subs(k, k0) - (128 * ((1 - 1 / (2 * L)) ** 2 - 1) - 4 * balanced)
            )
            == 0
        )
    print("Two transverse second jets passed")


def boundary():
    # At x=0 put u=c x^q. For the deformed pin test evaluate the
    # three Hessian coefficients of t^-L(u^8 V + t^h u) by direct
    # log differentiation, specializing t,u to 1 and V to -1/8
    # (the only ratio that cancels the angular derivative).
    u, t, L, h, V = s.symbols("u t L h V")
    f = u**8 * V + t**h * u
    D = lambda g: L * g - t * g.diff(t)
    H = s.Matrix([[D(D(f)), D(f.diff(u))], [D(f.diff(u)), f.diff(u, 2)]])
    kill = {t: 1, u: 1, V: -s.Rational(1, 8)}
    assert f.diff(u).subs(kill) == 0
    assert s.simplify(H.det().subs(kill) + (7 * L - 8 * h) ** 2 / 8) == 0
    # Solve both first cancellations algebraically with L != h, L>0.
    v = s.solve(H[0, 1].subs({t: 1, u: 1}), V)[0]
    assert (
        s.simplify(H[0, 0].subs({t: 1, u: 1, V: v}) - (L - h) * (7 * L - 8 * h) / 8)
        == 0
    )
    # The pure double-zero determinant and vector edge.
    for f, want in [(u * u, -2 * L**2 * u**2)]:
        assert s.expand(D(D(f)) * f.diff(u, 2) - D(f.diff(u)) ** 2 - want) == 0
    f = u + 8 + 1 / u
    assert (
        s.expand(f * u * (u * f.diff(u)).diff(u) - (u * f.diff(u)) ** 2)
        == 8 * (u + 1 / u) + 4
    )
    print("Parallel double, eightfold and exceptional edge tests passed")


if __name__ == "__main__":
    facets()
    exceptional()
    plane()
    boundary()
