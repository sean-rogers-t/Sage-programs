"""Independent algebra for the three-frequency argument. Use sage -python.

Exact test of polynomial gcd over QQ for small triples and a one-sided
degree-preserving finite-field certificate for a larger range. The proof
in THREE_SINE_RIGIDITY.md is independent of all cutoffs in this script.
"""
from itertools import combinations
from math import gcd
from sage.all import GF, QQ, PolynomialRing


def check_triples(base, limit):
    T = PolynomialRing(base, "T").gen()
    lookup = {}
    for a, b in combinations(range(1, limit+1), 2):
        # Use cross products before any removal of cyclotomic factors.
        P = b*(T**b+1)*(T**a-1) - a*(T**a+1)*(T**b-1)
        assert P.degree() == a+b
        quotient, remainder = P.quo_rem((T-1)**3)
        assert not remainder and quotient(1)
        lookup[a, b] = quotient
    count = 0
    exceptions = []
    for a, b, c in combinations(range(1, limit+1), 3):
        if gcd(gcd(a, b), c) != 1:
            continue
        common = lookup[a, b].gcd(lookup[a, c]).monic()
        expected = T+1 if a*b*c % 2 else 1
        if common != expected:
            exceptions.append((a, b, c))
        count += 1
    if base.characteristic() == 0:
        assert not exceptions
    else:
        # Extra coincidences can appear in reduction. Retest them directly.
        U = PolynomialRing(QQ, "U").gen()
        for a, b, c in exceptions:
            def numerator(k):
                return (k-a)*(U**(k+a)-1) - (k+a)*(U**k-U**a)
            assert numerator(b).gcd(numerator(c)).monic() == (
                (U-1)**3 * ((U+1) if a*b*c % 2 else 1))
    print("base", base, "bound", limit, "primitive triples", count,
          "rational rechecks", len(exceptions))


def identities():
    R = PolynomialRing(QQ, names="m,L,w,r,B")
    m, L, w, r, B = R.gens()
    # Elimination giving the norm argument. w here represents w^m.
    left = (m+L)*w + m-L
    right = (m-L)*w + m+L
    assert (r-L)*left-(r+L)*right == 2*L*(r*(w-1)-m*(w+1))
    assert (m+L)**2-(m-L)**2 == 4*m*L
    # Endpoint comparison after log2(B) <= B/2.
    assert (4-2)*(3*4+4) == 2**5
    ratio_test = 2*(B-2)*(3*B+4) - (B-1)*(3*B+7)
    assert ratio_test(B=B+4) == 3*B**2+16*B+7
    assert 2*(B+4)**2 - (B+5)**2 == B**2+6*B+7


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Sage with assertions enabled")
    identities()
    check_triples(QQ, 50)
    check_triples(GF(1000000007), 128)
