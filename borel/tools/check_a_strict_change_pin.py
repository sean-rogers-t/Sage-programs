"""Independent exact controls for A_STRICT_CHANGE_PIN.md."""

from collections import Counter
from itertools import combinations, permutations, product
from math import factorial

import sympy as s


def log_expansion():
    # Expand each exponential matrix column directly, then take ordinary log derivatives.
    b = s.Matrix(4, 4, s.symbols("b0:16"))
    x = s.symbols("x0:4")
    for variables in [(0, 1), (0, 0, 1), (0, 1, 2), (0, 1, 2, 3)]:
        powers = tuple(variables.count(i) for i in range(4))
        domain = list(product(*(range(p+1) for p in powers)))
        det = {}
        columns = {(i, j): (b**j)[:, i]/factorial(j)
                   for i in range(4) for j in range(powers[i]+1)}
        for a in domain:
            m = s.Matrix.hstack(*(columns[i, j] for i, j in enumerate(a)))
            det[a] = m.det(method="berkowitz")
        del det[0, 0, 0, 0]
        coeff = det.copy()
        result = 0
        for d in range(1, len(variables)+1):
            result += (-1)**(d-1)*coeff.get(powers, 0)/d
            new = {}
            for a, y in coeff.items():
                for c, z in det.items():
                    k = tuple(j+h for j, h in zip(a, c))
                    if k in domain:
                        new[k] = new.get(k, 0) + y*z
            coeff = new
        derivative = result*s.prod(factorial(j) for j in powers)
        if variables == (0, 0, 1):
            expected = -(b[1, 1]-b[0, 0])*b[0, 1]*b[1, 0]
            expected -= sum(b[0, 1]*b[1, k]*b[k, 0] for k in (2, 3))
        else:
            expected = 0
            for perm in permutations(variables[1:]):
                cycle = (variables[0],) + perm
                expected += (-1)**(len(cycle)-1)*s.prod(
                    b[i, j] for i, j in zip(cycle, cycle[1:]+cycle[:1]))
        assert s.expand(derivative-expected) == 0
    print("direct exponential determinant derivatives 01, 001, 012, 0123 passed")


def directed_cycles():
    def edges(vertices):
        return Counter(zip(vertices, vertices[1:]+vertices[:1]))
    tetra = [(0,)+t for t in permutations((1, 2, 3))]
    triangles = [edges(v) for v in permutations(range(4), 3)]
    pairs = [edges(v) for v in combinations(range(4), 2)]
    count = 0
    for first, second in combinations(tetra, 2):
        if first[1:] == second[:0:-1]:
            continue
        full = edges(first)+edges(second)
        assert any(a+b+c == full for a in triangles for b in triangles for c in pairs)
        count += 1
    assert count == 12
    quad = edges((1, 2, 0, 3))
    assert quad+edges((0, 1)) == edges((0, 1, 2))+edges((1, 0, 3))
    assert quad+edges((2, 3)) == edges((0, 3, 2))+edges((1, 2, 3))
    print("all twelve nonreverse two-cycle decompositions and both cuts passed")


def harmonic_test():
    x, y, a = s.symbols("x y a", real=True)
    checks = 0
    for d in range(2, 14):
        f = sum((-1)**j*s.binomial(d+1, 2*j+1)*x**(2*j)*y**(d-2*j)
                for j in range(d//2+1))
        assert s.cancel(f.diff(x, 2)+f.diff(y, 2)+2*f.diff(x)/x) == 0
        assert f.subs(x, 0) == (d+1)*y**d
        if d == 2:
            assert s.hessian(f, (x, y)).det() != 0
            continue
        r = f.diff(y, 2)-a
        for dx, dy in ((0, 1), (1, 0), (2, 1), (2, -1)):
            z = dx*r.diff(x)+dy*r.diff(y)
            if z == 0:
                continue
            assert s.expand(r*z.diff(y)-z*r.diff(y)) != 0
            checks += 1
    print("weighted harmonic forms degrees 2 through 13, nonzero fourth-order tests", checks)


if __name__ == "__main__":
    log_expansion()
    directed_cycles()
    harmonic_test()
