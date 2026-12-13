"""Exact identities supporting F4_TWO_SIGNS.md. Requires Python 3 + SymPy.

The Weyl enumeration acts on symbolic shifted labels via the simple
reflections in the Dynkin basis. The subsequent checks use polynomial
identities. The asymptotic argument itself is in the companion note.
"""
from collections import Counter
from itertools import combinations, product
import sympy as S


def check_zero(expr):
    assert S.expand(expr) == 0, expr


def root_data():
    C = S.Matrix([[2, -1, 0, 0], [-1, 2, -1, 0],
                  [0, -2, 2, -1], [0, 0, -1, 2]])
    inverse = C.inv()
    I = S.eye(4)
    gens = [I-C[:, j]*I[j, :] for j in range(4)]
    found = {tuple(I)}
    queue = [I]
    while queue:
        w = queue.pop()
        for s in gens:
            v = s*w
            if tuple(v) not in found:
                found.add(tuple(v))
                queue.append(v)
    assert len(found) == 1152
    for j in [3, 0]:
        if j == 3:
            E = S.Matrix([[1, 1, S.Rational(1, 2), 0],
                          [0, 1, S.Rational(1, 2), 0],
                          [0, 0, S.Rational(1, 2), 0]])
            step = I[j, :]/2
        else:
            E = S.Matrix([[0, 1, 1, 1], [0, 1, 1, 0], [0, 1, 0, 0]])
            step = I[j, :]
        frame_inv = E.col_join(step).inv()
        patterns = Counter()
        for data in found:
            w = S.Matrix(4, 4, data)
            if any(min(w[i, :]) < 0 for i in range(4) if i != j):
                continue  # left representative positive on every retained row
            coeff = E*w*frame_inv
            assert all(c.is_integer for c in coeff)
            patterns[tuple(sorted(map(abs, coeff[:, 3])))] += 1
            loss = (inverse*(I-w))[j, :]
            if w == I:
                assert not any(loss)
            else:
                assert min(loss) >= 0 and loss[j] >= 1
                assert (loss == I[j, :]) == (w == gens[j])
                if w == gens[j]:
                    assert E*w == E + S.ones(3, 1)*step
        assert patterns == Counter({(0, 0, 0): 2, (0, 0, 2): 6, (1, 1, 1): 16})
        for k in range(2, 5):
            for active in combinations(range(4), k):
                assert sum(inverse[j, i] for i in active) > 1 + int(j in active)
                for i in active:
                    assert inverse[j, i] >= int(i == j)
                    assert sum(inverse[a, i] for a in active) >= inverse[j, i]

    short = {tuple(2*sign*int(i == j) for i in range(4))
             for sign in [-1, 1] for j in range(4)}
    short.update(product([-1, 1], repeat=4))
    long = {a for a in product([-2, 0, 2], repeat=4) if a.count(0) == 2}
    assert len(short) == len(long) == 24
    for axes in [I[:, 1:].T, S.Matrix([[1, -1, 0, 0], [0, 0, 1, 1],
                                        [0, 0, 1, -1]])]:
        for pair in combinations(range(3), 2):
            for roots in (short, long):
                assert sum(all(axes[i, :].dot(rt) == 0 for i in pair)
                           for rt in roots) == 4


def sine_rows():
    # Common column signs of the first two rows have been removed.
    k, l, m = S.symbols("k l m")
    col = S.Matrix([k, l, m])
    ones = S.ones(3, 1)
    tau = S.Matrix([1, 1, -1])
    vec = lambda j: col.applyfunc(lambda e: e**j)
    signs = lambda j: S.Matrix([t*x**j for t, x in zip(tau, col)])
    det = lambda a, b, c: S.Matrix.hstack(a, b, c).det()
    check_zero(det(vec(1), vec(3), signs(1)) + 2*k*l*m*(l**2-k**2))
    check_zero(det(ones, vec(1), signs(0)) + 2*(l-k))
    check_zero(det(ones, vec(1), signs(1)) + 2*m*(l-k))
    check_zero(det(ones, vec(2), signs(0)) + 2*(l**2-k**2))
    check_zero(det(ones, vec(2), signs(1)) + (l-k)*(m+k)*(m+l))

    x, y, a, b, c, d = S.symbols("x y a b c d")
    row = lambda x, a, b: a*ones+b*x*col-a*x*x*vec(2)/2
    for power in (0, 1):
        t = signs(power)
        actual = S.Poly(det(row(x, a, b), row(y, c, d), t), x, y)
        linear = x*actual.coeff_monomial(x) + y*actual.coeff_monomial(y)
        check_zero(linear - (a*d*y-b*c*x)*det(ones, col, t))
        check_zero(actual.as_expr().subs({b: 0, d: 0})
                   - a*c*(x*x-y*y)*det(ones, vec(2), t)/2)

    # Check shifts on a pinned row. Each relative omitted shift vector
    # is in one of three patterns, up to column permutation and negation.
    for pats in [(0, 0, 0), (0, 0, 2), (1, 1, 1)]:
        for i, j in product(range(4), repeat=2):
            if (i-j) % 2:
                continue
            phases = [[S.sin(f*r*S.pi/2) for f in pats] for r in (i, j)]
            slopes = [[S.cos(f*r*S.pi/2) for f in pats] for r in (i, j)]
            v = S.Matrix([phases[h]+slopes[h] for h in (0, 1)])
            assert v.rank() == 1
            assert all(not any(p) for p in phases) or all(not any(p) for p in slopes)
            if i % 2 == 0:
                assert all(not any(p) for p in phases)


def binary_balance():
    x, y, c = S.symbols("x y c")
    Q, D = x*y*(x*x-y*y), x*x-y*y
    mix = S.Matrix([Q, D]).jacobian([x, y])
    check_zero(mix.det() + 2*(x*x-y*y)*(x*x+y*y))
    for L in [1, x, y, x-y, x+y]:
        h = S.cancel(Q/L)
        assert S.hessian(h, [x, y]).det().expand() != 0
    # Linear transformation x+y, x-y and a harmless rescaling of c.
    G = x*y*(x*x-y*y+4*c)
    H = S.hessian(G, [x, y])
    assert H[0, 0] == -H[1, 1] == 6*x*y
    check_zero(H[0, 1]-(3*x*x-3*y*y+4*c))
    check_zero(H.det().expand().subs({x**2: -c, y**2: c})-32*c*c)
    for coord, sq in [(x, 4*c), (y, -4*c)]:
        check_zero(H[0, 1].subs({coord: 0}).subs({x*x: sq, y*y: sq})+8*c)

    a, b, d, z = S.symbols("a b d z")
    h = S.Matrix([[a, b], [b, d]])
    w = S.Matrix([x, y])
    P = (z*h).row_join(h*w).col_join((w.T*h).row_join(S.zeros(1, 1)))
    check_zero(P.det()+z*h.det()*(w.T*h*w)[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    root_data()
    sine_rows()
    binary_balance()
    print("PASS: F4 signed facets, two-row phases, quartic and moving-center identities")
