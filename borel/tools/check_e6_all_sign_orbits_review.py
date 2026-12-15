"""Exact finite checks for the sharp E6 sign-degree bound.

Run from borel/ with sage -python tools/check_e6_all_sign_orbits_review.py
Option --witnesses displays all regular angular points used for A4.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd, prod

from sage.all import GF, QQ, PolynomialRing, matrix, vector


def line_orbit(v):
    seen = {v}
    todo = [v]
    for u in todo:
        for row in CARTAN:
            i = row.index(2)
            w = tuple(a-u[i]*b for a, b in zip(u, row))
            if w not in seen:
                seen.add(w)
                todo.append(w)
    top, = [a for a in seen if min(a) >= 0]
    return top, len(seen) // (1 + (tuple(-a for a in v) in seen))


EDGES = ((0, 2), (1, 3), (2, 3), (3, 4), (4, 5))
CARTAN = tuple(tuple(2 if i == j else -int(tuple(sorted((i, j))) in EDGES)
                     for j in range(6)) for i in range(6))
T = (5, 9, 10, 15, 11, 7)


def root_checks():
    inv = 3 * matrix(QQ, CARTAN).inverse()
    assert list(inv[1] + inv[5]) == list(T)
    assert list(inv[1]) == [3, 6, 6, 9, 6, 3]
    assert list(inv[5]) == [2, 3, 4, 6, 5, 4]
    word = (6, 5, 4, 3, 1, 2, 4, 3, 5, 4, 2, 6, 5, 4, 3)
    for d in (1, 2):
        v = vector([0, 1, 0, 0, 0, -d])
        for i in word:
            v -= v[i-1]*vector(CARTAN[i-1])
        assert list(v) == [2-d, 0, d-1, 0, 0, 0]
    assert line_orbit((0, 2, 0, 0, 0, -3)) == ((1, 0, 1, 0, 0, 0), 432)
    for e in range(4):
        assert line_orbit((0, 3+2*e, -2-2*e, 0, 0, 0)) == (
            (1+2*e, 0, 0, 0, 1, 0), 1080)
    assert line_orbit((3, 0, -2, 0, 0, 0)) == ((0, 1, 0, 0, 0, 1), 432)
    assert line_orbit((5, 0, 0, 0, 0, -7))[1] == 270
    assert line_orbit((1, 0, 0, 0, 0, -1))[1] == 27
    assert line_orbit(CARTAN[5])[1] == 36
    print("Weyl word, inverse Cartan rows and normal-line orbit sizes verified.")


@lru_cache(None)
def schur(part):
    """Weight multiplicities by the interlacing recursion, zero parts included."""
    if len(part) == 1:
        return Counter({part: 1})
    result = Counter()
    for lam in product(*(range(b, a+1) for a, b in zip(part, part[1:]))):
        k = sum(part) - sum(lam)
        for exp, count in schur(lam).items():
            result[(*exp, k)] += count
    return result


def layer(part, omitted, k):
    result = Counter()
    for subset in combinations(range(5), k):
        for exp, count in schur(part).items():
            result[tuple(v + (j in subset) for j, v in enumerate(exp))] += count
    if omitted == 0:
        result.subtract(schur(tuple(v+(j < k) for j, v in enumerate(part))))
    assert min(result.values()) >= 0
    return +result


def regular(rows, p):
    """Nonsingularity modulo p using fraction-free row eliminations."""
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j][i] % p), None)
        if pivot is None:
            return False
        rows[i], rows[pivot] = rows[pivot], rows[i]
        for j in range(i+1, len(rows)):
            a, b = rows[i][i], rows[j][i]
            rows[j] = [(u*a-v*b) % p for u, v in zip(rows[j], rows[i])]
    return True


def angular_test(d, p, target_count):
    a, b, c, e, f, g = d
    terms = (a, c, e, f)
    part = tuple(sum(terms[i:]) for i in range(5))
    H = schur(part)
    X = layer(part, b, 3)
    Y = layer(part, g, 4)
    A = 3*(a+2*b+2*c+3*e+2*f+g)
    B = 2*a+3*b+4*c+6*e+5*f+4*g
    common = gcd(A+B, 3)
    den = 3//common
    A //= common
    B //= common
    C, rem = divmod(3*A + 4*B + den*sum(part), 5)
    assert not rem
    assert 432*(A+B)*target_count > 6480 or (
        d == (0, 0, 0, 1, 0, 0) and target_count == 3)
    powers = [[pow(x, i, p) for i in range(max(part)+2)] for x in range(p)]

    def data(t):
        def moments(poly):
            return [(exp, n*prod(powers[x][i] for x, i in zip(t, exp)) % p)
                    for exp, n in poly.items()]
        m = moments(H)
        h = sum(z for _, z in m) % p
        if not h:
            return
        x = sum(z for _, z in moments(X)) % p
        y = sum(z for _, z in moments(Y)) % p
        if not x*y:
            return
        G = tuple(sum(exp[i]*z for exp, z in m)*pow(h, -1, p) % p for i in range(5))
        Hess = [[(sum(exp[i]*exp[j]*z for exp, z in m)-h*G[i]*G[j]) % p
                 for i in range(4)] for j in range(4)]
        if not regular(Hess, p):
            return
        L = pow(x,A,p)*pow(y,B,p)*pow(h,den-A-B,p)*pow(prod(t),-C,p) % p
        return G, L

    target = {}
    for letters in combinations_with_replacement(range(1, p), 4):
        t = (*letters, 1)
        pair = data(t)
        if not pair:
            continue
        G, L = pair
        values, ordered = zip(*sorted(zip(G, t)))
        branches = target.setdefault(values, {})
        branches.setdefault(L, ordered)
        if len(branches) >= target_count:
            for value, solution in branches.items():
                assert value and data(solution) == (values, value)
            return values, branches
    return None


def low_weights(show):
    total = Counter()
    residual = set()
    for d in product(*(range(45//t+1) for t in T)):
        if d[0] < d[5] or not any(d[i] for i in (0, 2, 3, 4, 5)):
            continue
        if d[0] == d[5] and sum(d[1:5]) == 0:
            continue
        u = Fraction(sum(a*b for a, b in zip(T, d)), 3).numerator
        if u > 15:
            continue
        code = "".join(map(str, d))
        if code in {"000010", "100000", "110000", "110001", "120001", "130001"}:
            residual.add(code)
            continue
        wanted = 15//u + 1
        if code == "000100":
            wanted = 3
        for p in (7, 11):
            item = angular_test(d, p, wanted)
            if item:
                total[p, wanted] += 1
                if show:
                    print(code, p, *item)
                break
        else:
            raise AssertionError((code, u, wanted))
    assert sum(total.values()) == 95 and len(residual) == 6
    assert total == {(7, 2): 86, (7, 3): 1, (11, 2): 4, (11, 3): 2, (11, 4): 2}
    print("A4 finite test, 101 tuples. Counts by (prime, lifts):", sorted(total.items()))
    print("Six direct cases:", sorted(residual))


def repeated_letters():
    """Distinct leading units on the regular repeated-letter germs."""
    R = PolynomialRing(QQ, "r")
    r = R.gen()
    for d in (3, 4, 5):
        count = 1
        for m in range(1, 5):
            def h(k):
                return sum(comb(m+j-1, m-1)*r**j for j in range(k+1))
            H = h(d)
            P = H.derivative().monic()
            if m == 1:
                K = r*H
            else:
                K = H*(m*r+comb(m, 2)*r**2)-h(d+1)*(1+m*r)+h(d+2)
            denom = h(d-1)**((4-m)*d)*K**(2*d) % P
            assert P.is_squarefree() and denom.gcd(P).degree() == 0
            num = H**(2*d-1+(4-m)*d)*r**(m*d) % P
            value = num*denom.inverse_mod(P) % P
            rank = matrix(QQ, [[(value**i % P)[j] for j in range(d-1)]
                               for i in range(d-1)]).rank()
            assert rank == d-1
            count += comb(4, m)*rank
        bound = 2*d*(36*count+27)
        print("d omega_2:", d, "angular values", count, "lower bound", bound)
        assert bound > 6480


def d4_fiber():
    """Multiplication matrices on an affine 4-quartic intersection over F_1009."""
    F = GF(1009)
    R = PolynomialRing(F, 4, 'x', order='degrevlex')
    x = R.gens()
    G = (3, 6, 12, 24)
    e1 = sum(x)
    e2 = sum(a*b for a, b in combinations(x, 2))
    e3 = sum(a*b*c for a, b, c in combinations(x, 3))
    e4 = prod(x)
    H = e1**2 - e2 - 5
    K = (e1**2+1)*(e3+4*e1)-e1*(e4+4*e2+16)
    I = R.ideal([(t*t-4)*(e1+t)**2 - (g*H)**2 for t, g in zip(x, G)])
    assert I.dimension() == 0
    basis = I.normal_basis()
    assert len(basis) == 256
    gb = I.groebner_basis()

    def matrix_of(f):
        return matrix(F, [[w.monomial_coefficient(b) for b in basis]
                          for w in [(f*b).reduce(gb) for b in basis]])
    U, V = matrix_of(K**2), matrix_of(H**3)
    assert U.rank() == V.rank() == 256
    P = (U*V.inverse()).charpoly()
    assert P.degree() == 256 and P.gcd(P.derivative()).degree() == 128
    print("2 omega_2: D4 quartic algebra dimension 256, 128 distinct coefficient values.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--witnesses", action="store_true")
    args = parser.parse_args()
    root_checks()
    low_weights(args.witnesses)
    repeated_letters()
    d4_fiber()
