"""Cauchy-Binet in the leading F4 layers, directly from Dynkin coordinates."""

from itertools import combinations
from functools import reduce
from math import gcd
import sympy as s


def main():
    C = s.Matrix([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -2, 2, -1], [0, 0, -1, 2]])
    R = set(tuple(e) for e in s.eye(4).columnspace())
    pending = list(R)
    while pending:
        v = s.Matrix(pending.pop())
        for i in range(4):
            reflected = tuple(v - (C*v)[i]*s.eye(4)[:,i])
            if reflected not in R:
                R.add(reflected)
                pending.append(reflected)
    assert len(R) == 48
    R = sorted(r for r in R if min(r) >= 0)
    assert len(R) == 24

    def code(S):
        return ''.join(str(i+1) for i in sorted(S))

    def vertices(S, cost):
        first = [s.Matrix(r) for r in R if sum(r[i] for i in S) == 1]
        terms = {}
        for u, v, w in combinations(first,3):
            det = [s.Matrix.hstack(u,v,w,C.inv()[:,i]).det() for i in sorted(S)]
            e = tuple(u+v+w)
            if any(det):
                terms.setdefault(e, []).append(det)
        scores = {e:sum(a*b for a,b in zip(e,cost)) for e in terms}
        ends = sorted(e for e in terms if scores[e] == min(scores.values()))
        assert len(ends) == 2
        # A single sign-definite contribution suffices at each endpoint.
        for e in ends:
            assert any(min(d)>=0 or max(d)<=0 for d in terms[e])
        return s.Matrix(ends[1])-s.Matrix(ends[0])

    checked = set()
    for active, cost, diff in (
        ("12", [3,1,1,1], [1,-1,-1,-1]), ("13", [1,2,2,1], [1,1,-1,-1]),
        ("14", [1,1,1,1], [1,1,-1,-1]), ("23", [1,1,1,1], [1,1,-1,-1]),
        ("123", [2,1,1,1], [1,0,-1,-1]), ("124", [3,1,1,3], [1,0,0,-1]),
        ("1234", [2,1,1,2], [1,0,0,-1]),
    ):
        for r in [1,-1]:
            I = {int(c)-1 if r==1 else 4-int(c) for c in active}
            if code(I) in checked:
                continue
            delta = vertices(I, cost[::r])
            assert delta == r*s.Matrix(diff[::r])
            inactive = sorted(set(range(4))-I)
            if inactive:
                assert reduce(gcd, (abs((C*delta)[j]) for j in inactive)) == 1
                assert all(any(i!=j and abs(delta[i])==1 for i in range(4)) for j in inactive)
            else:
                adj = vertices(I, [2,1,2,1])
                assert abs(s.Matrix.hstack(delta,adj)[2:,:].det()) == 1
            A = s.Matrix([[int(i in I) for i in range(4)]])*C.inv()
            assert all(min(A[i]-C.inv()[j,i] for i in I) >= 0 for j in [0,3])
            assert all(any(A[i]>C.inv()[j,i] for i in I) for j in [0,3])
            print(code(I), tuple(delta), "primitive-height minimum", sum(A[i] for i in I))
            checked.add(code(I))
    assert len(checked) == 11


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
