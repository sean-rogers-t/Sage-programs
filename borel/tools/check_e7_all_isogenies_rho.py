"""Exact E7 rho-ray orders at the seven fundamental normals.

The computation uses the Dynkin graph, integer orbits on angular
torsion and deletion-restriction on the tangent arrangements.
It does not use Springer map degrees or solve the inverse equations.
"""

from functools import lru_cache
from itertools import product
from math import gcd, isqrt

V = range(7)
EDGES = {(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3)}
C = tuple(
    tuple(2 * int(i == j) - int(tuple(sorted((i, j))) in EDGES) for j in V) for i in V
)
I = range(6)


def determinant(A):
    if not A:
        return 1
    return sum(
        (-1) ** j * c * determinant(tuple(r[:j] + r[j + 1 :] for r in A[1:]))
        for j, c in enumerate(A[0])
        if c
    )


def positive_roots(A):
    q = [tuple(int(i == j) for i in I) for j in I]
    seen = set(q)
    for v in q:
        for j in I:
            w = list(v)
            w[j] -= sum(x * y for x, y in zip(v, A[j]))
            w = tuple(w)
            if w not in seen:
                q.append(w)
                seen.add(w)
    return tuple(sorted(r for r in seen if min(r) >= 0))


def normrow(r):
    g = gcd(*r)
    if next(x for x in r if x) < 0:
        g = -g
    return tuple(x // g for x in r)


@lru_cache(maxsize=None)
def coefficient(rows, rank):
    if rank == 0:
        return 1
    if len(rows) < rank:
        return 0
    a = rows[-1]
    p = next(i for i, x in enumerate(a) if x)
    restricted = set()
    for r in rows[:-1]:
        b = tuple(a[p] * x - r[p] * y for x, y in zip(r, a))
        b = b[:p] + b[p + 1 :]
        assert any(b)
        restricted.add(normrow(b))
    return coefficient(rows[:-1], rank) + coefficient(
        tuple(sorted(restricted)), rank - 1
    )


def torsion_orbits(A, n):
    # A point of exact order n uses primitive labels v modulo n.
    # Simple reflection i subtracts v_i times Cartan row i.
    adj = [tuple(j for j in I if A[i][j] == -1) for i in I]
    seen = set()
    for v in product(range(n), repeat=6):
        if v in seen or gcd(n, *v) != 1:
            continue
        queue = [v]
        seen.add(v)
        for u in queue:
            for i, a in enumerate(u):
                if a == 0:
                    continue
                w = list(u)
                w[i] = n - a
                for j in adj[i]:
                    w[j] = (w[j] + a) % n
                w = tuple(w)
                if w not in seen:
                    seen.add(w)
                    queue.append(w)
        yield v, len(queue)


def count_at(node):
    J = tuple(i for i in V if i != node)
    A = tuple(tuple(C[i][j] for j in J) for i in J)
    roots = positive_roots(A)
    det = determinant(A)
    assert det >= 3
    max_order = isqrt(64 // det)
    assert max_order <= 4
    angular_index = 1 if node in (1, 4, 6) else 2
    terms = []
    for d in range(1, max_order + 1):
        for v, orbit_length in torsion_orbits(A, 2 * d):
            rows = tuple(
                r for r in roots if sum(x * y for x, y in zip(r, v)) % (2 * d) == d
            )
            if len(rows) < 6:
                continue
            b = coefficient(rows, 6)
            if b:
                terms.append((2 * d, orbit_length, len(rows), b))
    count = angular_index * sum(o * (m - 1) * b for n, o, m, b in terms)
    print(node + 1, det, angular_index, sorted(terms), count, flush=True)
    return count, terms


def direct_A6(k):
    # Independent control: enumerate all edge orientations and retain
    # the acyclic ones with vertex 0 as their unique source.
    edges = [(i, j) for i in range(k) for j in range(k, 7)]
    total = 0
    for bits in product(range(2), repeat=len(edges)):
        sources = [set() for _ in V]
        for e, bit in zip(edges, bits):
            sources[e[bit]].add(e[1 - bit])
        remaining = set(V)
        if [i for i in V if not sources[i]] != [0]:
            continue
        while remaining:
            new = {i for i in remaining if sources[i].isdisjoint(remaining)}
            if not new:
                break
            remaining -= new
        total += not remaining
    return total


def check():
    assert determinant(C) == 2
    odd = {
        bits
        for bits in product(range(2), repeat=7)
        if any(bits)
        and all(sum(x * y for x, y in zip(row, bits)) % 2 == 0 for row in C)
    }
    assert odd == {(0, 1, 0, 0, 1, 0, 1)}
    # The index-two angular cover is needed exactly when the
    # fundamental coweight itself belongs to the coroot lattice.
    for i in V:
        Adiag = tuple(row[:i] + row[i + 1 :] for j, row in enumerate(C) if j != i)
        assert determinant(Adiag) % 2 == int(i in (1, 4, 6))
    data = tuple(count_at(j) for j in V)
    counts = tuple(n for n, _ in data)
    assert counts == (1109654, 50169, 9240, 444, 1545, 47840, 1887669)
    assert tuple(n % 2 for n in counts) == (0, 1, 0, 0, 1, 0, 1)
    assert sorted(data[4][1]) == [(2, 15, 6, 1), (2, 30, 8, 7)]
    assert sorted(data[6][1]) == [
        (2, 27, 16, 597),
        (2, 36, 20, 2201),
        (4, 1080, 9, 15),
        (6, 2160, 6, 1),
    ]
    chambers = [direct_A6(k) for k in (1, 2, 3)]
    assert chambers == [1, 31, 115]
    assert (
        sum(
            orbit * (k * (7 - k) - 1) * ch
            for k, orbit, ch in zip((1, 2, 3), (7, 21, 35), chambers)
        )
        == counts[1]
    )
    print("E7 rho", counts, "direct A6 chambers", chambers)
    print("PASS E7 isogenies rho")


if __name__ == "__main__":
    check()
