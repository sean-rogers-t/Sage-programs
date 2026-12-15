"""Check weighted specialization counts across every pair of block mergers through N=10."""
from fractions import Fraction
from itertools import product
from math import gcd, prod


def partitions(n, bound=None):
    if not n:
        yield ()
        return
    for a in range(min(n, bound or n), 0, -1):
        for rest in partitions(n-a, a):
            yield (a,) + rest


def refinements(coarse):
    return product(*(tuple(partitions(M)) for M in coarse))


def audit(groups):
    M = tuple(map(sum, groups))
    m = [b for group in groups for b in group]
    N = sum(m)
    block_range = [range(b+1) for b in m]
    escaped = 0
    fine_boundary = 0
    allocations = {}
    for signs in product(*block_range):
        counts = []
        index = 0
        for group in groups:
            counts.append(sum(signs[index:index+len(group)]))
            index += len(group)
        if len({Fraction(p, b) for p, b in zip(signs, m)}) == 1:
            fine_boundary += 1
        elif len({Fraction(p, b) for p, b in zip(counts, M)}) == 1:
            escaped += 1
        else:
            coarse = tuple(counts)
            allocations[coarse] = allocations.get(coarse, 0) + 1
    assert fine_boundary == 1+gcd(*m)
    def bpoly(group):
        table = [1]
        for m_i in group:
            nxt = [0]*(len(table)+m_i)
            for j, c in enumerate(table):
                for q in range(m_i+1):
                    nxt[j+q] += c
            table = nxt
        return table
    b = list(map(bpoly,groups))
    g = gcd(*M)
    predicted_escape = sum(prod(t[a*M_i//g] for t,M_i in zip(b,M))
                           for a in range(g+1)) - (1+gcd(*m))
    assert escaped == predicted_escape
    for counts, num in allocations.items():
        assert num == prod(t[p] for p,t in zip(counts,b))
    assert sum(allocations.values()) + escaped == prod(m_i+1 for m_i in m)-gcd(*m)-1
    assert len(allocations) == prod(M_i+1 for M_i in M)-gcd(*M)-1
    return N*escaped


def check_transverse_sl4():
    # Differentiate the original equations at each newly vanishing sign packet.
    c = [3, 3, -3, -3]
    tangent = [1, -1, 2, -2]
    derivatives = []
    for eps in product((1, -1), repeat=4):
        if not (eps[0]+eps[1] == eps[2]+eps[3] == 0):
            continue
        y = [e*a for e,a in zip(eps,c)]
        d = Fraction(sum(e*a for e,a in zip(eps,tangent)),
                     2-2*sum(Fraction(1, a) for a in y))
        assert d != 0
        # For a small root x of X²-cX-D, x'=-D'/c; large roots stay at c.
        leading_det = prod(a if e==1 else -d/a for a,e in zip(c,eps))
        assert leading_det != 0
        derivatives.append(d)
    assert sorted(derivatives) == [-3,-1,1,3]


if __name__ == "__main__":
    cases = 0
    for n in range(3,11):
        for M in partitions(n):
            if len(M) < 2:
                continue
            for groups in refinements(M):
                if all(len(g)==1 for g in groups):
                    continue
                audit(groups)
                cases += 1
    assert audit(((1,1),(1,1))) == 16
    check_transverse_sl4()
    print(f"Checked {cases} labeled block refinements through N=10 and all four local SL4 escape slopes.")

