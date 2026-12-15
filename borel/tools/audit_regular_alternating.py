"""Exact checks for the regular alternating and radical arguments (SageMath)."""
from fractions import Fraction as F
from functools import reduce
from itertools import permutations
from math import factorial, gcd, prod

from sage.all import PolynomialRing, QQ, libgap


def labels(costs, cap):
    if not costs:
        yield ()
        return
    for i in range(1, cap // costs[0] + 1):
        for rest in labels(costs[1:], cap - i * costs[0]):
            yield (i,) + rest


def bounds():
    # Endpoints of the inequalities extended by monotonicity in the proof.
    for r in range(4, 8):
        h = F(r * (r + 1) * (r + 2), 12)
        for q in ([1, 2] if r == 7 else [2]):
            t = int(q * (h - 1))
            assert q * factorial(r) * (2 * h / r) ** r < 7 * 2 ** (t - 5)
    for r, h in [(5, 30), (6, 78)]:
        assert factorial(r) * F(2*h, r) ** r < 7 * 2 ** (h - 6)

    survivors = []
    for r in range(4, 7):
        costs = [i * (r + 1 - i) for i in range(1, r+1)]
        assert factorial(r) * F(80**r, prod(costs)) < 7 * 2 ** (
            int(40 * (1 - F(2, sum(costs)))) - 5
        )
        for b in labels(costs, 79):
            if b <= b[::-1]:
                continue
            row = [sum(b[i:]) for i in range(r + 1)]
            if sum(row) % (r+1):
                continue
            a = [sum(row[:j]) - j * (sum(row) // (r+1))
                 for j in range(1, r+1)]
            h = sum(a)
            assert 2*h == sum(u*v for u, v in zip(costs, b))
            t = h - reduce(gcd, a)
            if factorial(r) * F((2*h)**r, prod(costs)) >= 7 * 2 ** (t - 5):
                survivors.append(b)
    assert set(survivors) == {(2,3,1,1), (3,1,2,1), (4,2,1,1), (2,2,1,1,1)}
    print("exact small comparison survivors", survivors)


def local_swap():
    # A primitive angular polynomial. Verify independence even after
    # adding the opposite sign and fourth-root rescalings.
    R = PolynomialRing(QQ, names=("w", "z"))
    w, z = R.gens()
    p = prod((w+i)**a for i, a in zip([0, 1, 3, 9], [4, 6, 5, 3]))
    critical = sum(a * prod(w+j for j in (0, 1, 3, 9) if j != i)
                   for i, a in zip([0, 1, 3, 9], [4, 6, 5, 3]))
    val = critical.resultant(z - p**4, w)
    assert val.degree(z) == 3 and val.subs({z: 0}) != 0
    assert val.gcd(val.derivative(z)).is_constant()
    print("separate nonzero fourth powers at all three stationary points")


def lift_case(name, elements, mul, deck_gens, ab_order):
    """Do not supply pure opposite shifts. Ask GAP for the generated order."""
    n, m = len(elements), 7
    index = {g:i for i, g in enumerate(elements)}
    one = elements[0]
    generators = []
    for j in range(2, m):
        # Each generator acts as (1 2 j+1) with a twist at the first position.
        # All have fixed sheets. Unshifted cycles generate just the stabilizer
        # on the unshifted positions until conjugates are also considered.
        twist = deck_gens[j-2] if j-2 < len(deck_gens) else one
        move = {0:1, 1:j, j:0}
        word = [
            1 + n * move.get(i, i) + index[mul(g, twist) if i == 0 else g]
            for i in range(m) for g in elements
        ]
        assert any(k == x for k, x in enumerate(word, 1))
        generators.append(libgap.PermList(word))
    group = libgap.Group(generators)
    assert bool(group.IsTransitive())
    # The twists already generate the entire abelian total, so the prediction
    # for this test is every shift, together with all even permutations.
    assert int(group.Size()) == n**m * factorial(m)//2
    assert ab_order * int(group.DerivedSubgroup().Size()) == int(group.Size())
    print("generated lift", name, "order", group.Size())


def groups():
    lift_case("cyclic", list(range(5)), lambda x,y:(x+y)%5, [1], 5)
    dihedral = [(a,b) for a in range(12) for b in range(2)]
    def dmul(x, y):
        a,b = x
        c,d = y
        return (a + (-1)**b * c) % 12, (b + d) % 2
    lift_case("dihedral", dihedral, dmul, [(1,0),(0,1)], 4)
    a4 = [p for p in permutations(range(4))
          if sum(x>y for i,x in enumerate(p) for y in p[i+1:]) % 2 == 0]
    lift_case("A4", a4, lambda p,q:tuple(q[x] for x in p),
              [(1,2,0,3), (1,3,2,0)], 3)


def radicals():
    R = PolynomialRing(QQ, names=("x", "h"))
    x, h = R.gens()
    # x=t^2. In the first model h=t^2-t^(-2), f=x+x^(-1)=2x-h
    # and the square of the semi-invariant t+t^(-1) is f+2.
    p = x*x - h*x - 1
    assert (2*x-h)**2 - 4*p == h*h+4
    assert p.resultant(2*x-h+2, x) == -h*h
    # In the second model h=t^4, x has polynomial x^2-h, with sign
    # discriminant 4h. Norm(x) is the translation radicand.
    assert (x*x-h).resultant(x, x) == -h
    print("mixed and Weyl radical controls passed")


if __name__ == "__main__":
    bounds()
    local_swap()
    groups()
    radicals()
