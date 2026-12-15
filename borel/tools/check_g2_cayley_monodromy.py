"""G2 Cayley cover permutations from the Laurent weights over one prime.

Run with sage -python. The two ordered targets are logarithmic derivatives in
coordinates (s,t), with SL3 torus eigenvalues s, t, (s*t)^(-1).
"""

from random import Random
from sage.all import GF, PolynomialRing, is_prime


FIELD = GF(1009)
X_RING = PolynomialRing(FIELD, "s")
Y_RING = PolynomialRing(X_RING, "t")
s = X_RING.gen()
t = Y_RING.gen()


def weights(adjoint):
    triple = [(1, 0), (0, 1), (-1, -1)]
    short = triple + [(-i, -j) for i, j in triple]
    long = [(i-k, j-l) for i, j in triple for k, l in triple if (i, j) != (k, l)]
    return short + long if adjoint else short


def equation(terms, slot, target):
    support = {(i,j): (i,j)[slot] for i,j in terms if (i,j)[slot]}
    support[(0, 0)] = -FIELD(target)
    low_x = min(i for i,j in support)
    low_y = min(j for i,j in support)
    return sum(Y_RING(scale*s**(i-low_x))*t**(j-low_y) for (i,j),scale in support.items())


def cycles(adjoint, target):
    terms = weights(adjoint)
    one = equation(terms, 0, target[0])
    two = equation(terms, 1, target[1])
    eliminant = X_RING(one.resultant(two))
    if not eliminant:
        return None
    while eliminant(0) == 0:
        eliminant = eliminant // s
    expected = 18 if adjoint else 6
    if eliminant.degree() != expected or not eliminant.is_squarefree():
        return None
    lengths = []
    for factor, _ in eliminant.factor():
        # A linear gcd at every primary s-residue checks both directions of
        # elimination. Its nonzero t root yields one actual torus point of
        # the same residue degree and excludes resultant points at infinity.
        field = FIELD.extension(factor, "u") if factor.degree() > 1 else FIELD
        root = field.gen() if factor.degree() > 1 else -factor[0]
        ring = PolynomialRing(field, "w")
        f = ring([poly(root) for poly in one.list()])
        g = ring([poly(root) for poly in two.list()])
        common = f.gcd(g)
        assert common.degree() == 1 and common[0] != 0
        second_coordinate = -common[0]/common[1]
        f_s = ring([poly.derivative()(root) for poly in one.list()])
        g_s = ring([poly.derivative()(root) for poly in two.list()])
        jacobian = f_s*g.derivative() - f.derivative()*g_s
        assert jacobian(second_coordinate) != 0
        lengths.append(factor.degree())
    return sorted(lengths)


def collect(adjoint, targets):
    m = 18 if adjoint else 6
    found = {}
    for target in targets:
        lengths = cycles(adjoint, target)
        if lengths is None:
            continue
        labels = ["odd" if (m-len(lengths)) % 2 else "even"]
        if any(m//2 < p <= m-3 and is_prime(p) for p in lengths):
            labels.append("Jordan prime")
        # For degree six a 5-cycle gives double transitivity and an isolated
        # 2-cycle then gives the entire S6 (Jordan's range is empty).
        if m == 6 and 5 in lengths:
            labels.append("5-cycle")
        if m == 6 and lengths.count(2) == 1 and all(k == 2 or k % 2 for k in lengths):
            labels.append("transposition")
        for label in labels:
            if label not in found:
                found[label] = (target, lengths)
                print("adjoint" if adjoint else "minimal", label, target, lengths, flush=True)
        wanted = {"odd", "even", "Jordan prime"} if adjoint else {"odd", "even", "5-cycle", "transposition"}
        if wanted.issubset(found):
            return
    raise AssertionError(found)


if __name__ == "__main__":
    random = Random(719)
    for adjoint in [False, True]:
        collect(adjoint, [tuple(random.sample(range(1, 500), 2)) for i in range(100)])

