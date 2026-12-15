"""Independent exact checks for A_STRICT_DEFORM_ANGULAR_REVIEW.

These are finite controls on the projection, determinant, orientation, and
drift calculations. No floating-point arithmetic or external files are used.
"""

from itertools import combinations
from math import factorial

import sympy as sp


def trace_check(delta):
    """Companion multiplication, without selecting a splitting field."""
    x = sp.Symbol("x")
    coeffs = [
        sp.Integer(i + 1) + (i - 1) * x + (2 * i + 1) * x ** (delta - i)
        for i in range(delta)
    ] + [sp.S.One]
    # Test at sufficiently many points to compare all polynomial degrees.
    count = 0
    for a in range(2 * delta + 2):
        s = [c.subs(x, a) for c in coeffs]
        T = sp.zeros(delta)
        for i in range(1, delta):
            T[i, i - 1] = 1
        T[:, -1] = -sp.Matrix(s[:-1])
        powers = [sp.eye(delta)]
        for _ in range(2 * delta - 2):
            powers.append(powers[-1] * T)
        derivative = sum(
            (i * s[i] * powers[i - 1] for i in range(1, delta + 1)),
            sp.zeros(delta),
        )
        if not derivative.det():
            continue
        inv_derivative = derivative.inv()
        tr = [(p * inv_derivative).trace() for p in powers]
        H = sp.Matrix(delta, delta, lambda i, j: tr[i + j])
        proposed_inverse = sp.Matrix(
            delta, delta, lambda i, j: s[i + j + 1] if i + j < delta else 0
        )
        assert H * proposed_inverse == sp.eye(delta)
        count += 1
    assert count >= delta
    return count


def mul(a, b):
    """Polynomial arithmetic modulo X^3,Y^3."""
    c = {}
    for (i, j), v in a.items():
        for (k, l), w in b.items():
            if i + k < 3 and j + l < 3:
                e = (i + k, j + l)
                c[e] = c.get(e, 0) + v * w
    return c


def mixed_pair(letters, frequencies):
    """Expand det through bidegree (2,2), without Cramer's rule."""
    n = len(letters)
    A = sp.Matrix([[z**p for z in letters] for p in frequencies])
    M = sp.diag(*frequencies)
    powers = [A, M * A, M**2 * A]
    initial = A.det()
    assert initial
    count = 0
    for i, j in combinations(range(n), 2):
        shifted = {}
        for a in range(3):
            for b in range(3):
                if a == b == 0:
                    continue
                J = A.copy()
                J[:, i] = powers[a][:, i]
                J[:, j] = powers[b][:, j]
                shifted[a, b] = J.det() / initial / factorial(a) / factorial(b)
        power = {(0, 0): sp.S.One}
        logs = {}
        for a in range(1, 5):
            power = mul(power, shifted)
            for e, f in power.items():
                logs[e] = logs.get(e, 0) + (-1) ** (a - 1) * f / a
        q = -logs[1, 1]
        qi, qj, qij = -2 * logs[2, 1], -2 * logs[1, 2], -4 * logs[2, 2]
        assert q * qij - qi * qj == 2 * q**3
        if list(frequencies) == list(range(n)):
            si, sj = letters[i], letters[j]
            assert q == -si * sj / (si - sj) ** 2
        if q:
            count += 1
    return count


def deletion(length):
    """Read the directional derivative from exponential columns directly."""
    count = 0
    for step in (1, -1):
        B = sp.zeros(length)
        for i in range(length):
            B[i, (i + step) % length] = 2 * i - 3
        base_value = B.det()
        powers = [sp.eye(length), B, B**2]
        for missing in range(length):
            for direction in range(length):
                # The full monomial is squarefree except if a second derivative
                # must land on direction. The Taylor 1/2! cancels there.
                columns = [
                    powers[int(i != missing) + int(i == direction)][:, i]
                    for i in range(length)
                ]
                value = sp.Matrix.hstack(*columns).det()
                expected = base_value * (
                    int(direction == missing) - int(direction == (missing + step) % length)
                )
                assert expected == value
                count += 1
    return count


def drift(letters):
    """Real denominator Hessian and Laplace cancellation by summation."""
    n = len(letters)
    D = sp.zeros(n, 1)
    D1 = sp.zeros(n)
    lap = sp.zeros(n, 1)
    D2 = [sp.zeros(n) for _ in range(n)]
    z = sp.Symbol("z")
    H = (z + 1) / (z - 1)
    H1 = sp.factor(z * sp.diff(H, z))
    H2 = sp.factor(z * sp.diff(H1, z))
    assert not sp.cancel(H2 - 2 * z * (z + 1) / (z - 1) ** 3)
    for i, j in combinations(range(n), 2):
        s = sp.simplify(letters[i] / letters[j])
        v = sp.eye(n)[:, i] - sp.eye(n)[:, j]
        D += sp.radsimp(H.subs(z, s)) * v
        D1 += sp.radsimp(H1.subs(z, s)) * v * v.T
        w = sp.radsimp(H2.subs(z, s)) * v * v.T
        D2[i] += w
        D2[j] -= w
        lap += w.trace() * v
    assert (lap + D1 * D).applyfunc(sp.simplify) == sp.zeros(n, 1)
    return D1, D2


def harmonic_control():
    a = 2 + sp.sqrt(3)
    v = sp.Matrix([1, -1, 0])
    D1, D2 = drift([sp.S.One, a**2, -a])
    assert (D1 * v).applyfunc(sp.simplify) == sp.zeros(3, 1)
    Q = (D2[0] - D2[1]).applyfunc(sp.simplify)
    assert Q.rank() == 2 and Q.trace() == 0
    # Trace cancellation alone does not give a harmonic quartic.
    x = sp.Matrix(sp.symbols("x0:3"))
    x_centered = x - sp.ones(3, 1) * sum(x) / 3
    F = sp.expand(x_centered.dot(x_centered) * x.dot(Q * x) / 24)
    lap = sum(F.diff(t, 2) for t in x)
    assert sp.hessian(lap, x) == Q
    assert sum(lap.diff(t, 2) for t in x) == 0
    assert any(F.diff(x[i], 2).diff(x[j], 2) for i, j in combinations(range(3), 2))


def rank_one_control():
    # epsilon=x^4 and t=1/4. The extra gain for RJR is 1/4 here.
    x = sp.Symbol("x")
    R = sp.zeros(3)
    J = sp.zeros(3)
    R[0, 1] = x
    J[1, 0] = x**3
    J[1, 2], J[2, 1] = x**2, -(x**2)
    assert R**2 == (R + J) ** 3 == sp.zeros(3)
    assert (R * J).trace() == x**4
    assert R * J * R == x**4 * R


if __name__ == "__main__":
    print("trace matrices verified:", sum(trace_check(d) for d in range(2, 8)))
    nonzero = 0
    for raw in ((1, -1, 2, -3, 5), (-4, -1, 3, 5, 6, 8)):
        zs = list(map(sp.Integer, raw))
        drift(zs)
        n = len(zs)
        nonzero += mixed_pair(zs, range(n))
        nonzero += mixed_pair(zs, [i**2 + 2 * i for i in range(n)])
    print("nonzero determinant pair checks:", nonzero)
    print("deletion coefficients verified:", sum(deletion(l) for l in range(4, 9)))
    harmonic_control()
    rank_one_control()
    print("drift, nonharmonic and rank-one controls passed")
