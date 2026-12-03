"""Verify the E8 complementary-factor criteria and larger-factor triple transfers."""

from collections import Counter
from itertools import combinations

from sympy import Matrix, hessian, symbols

from audit_a2_product_exceptional import inner, positive, opposition
from audit_affine_branching_certificates import cartan
from audit_single_a_branching import roots_in_simple_coordinates


def ordered_chain(matrix, simple):
    neighbors = {r: [t for t in simple if inner(matrix, r, t) == -1] for r in simple}
    ends = sorted(r for r in simple if len(neighbors[r]) == 1)
    assert len(ends) == 2
    result = [ends[0]]
    while result[-1] != ends[1]:
        possible = [v for v in neighbors[result[-1]] if v not in result]
        assert len(possible) == 1
        result.append(possible[0])
    assert len(result) == 4
    return result


def expected_noninternal_weights():
    # Dynkin labels of the five defining weights of SL5.
    vector = [tuple(int(i == j)-int(i == j+1) for j in range(4)) for i in range(5)]
    wedge = [tuple(a+b for a,b in zip(u,v)) for u,v in combinations(vector,2)]
    external = Counter()
    for sign in (1,-1):
        for v in vector:
            for w in wedge:
                external[tuple(sign*x for x in v+w)] += 1
                external[tuple(sign*x for x in w)+tuple(-sign*x for x in v)] += 1
    return external


def check_branch_and_hessian():
    matrix = cartan("E8")
    roots = roots_in_simple_coordinates(matrix)
    basis = [tuple(int(i == j) for i in range(8)) for j in range(8)]
    first = [basis[j] for j in (4,5,6,7)]
    orthogonal = {r for r in roots if all(inner(matrix, r, s) == 0 for s in first)}
    assert len(orthogonal) == 20
    half = {r for r in orthogonal if positive(r)}
    simple = [r for r in half if not any(tuple(a-b for a,b in zip(r,t)) in half for t in half)]
    second = ordered_chain(matrix, simple)
    assert all(basis[i] in orthogonal for i in (0,1,2))
    actual = Counter()
    joint = []
    for r in roots:
        label = tuple(inner(matrix,r,s) for s in first+second)
        joint.append(label)
        if any(label[:4]) and any(label[4:]):
            actual[label] += 1
    expected = expected_noninternal_weights()
    assert len(actual) == 200
    assert actual == expected or Counter({w[:4]+tuple(reversed(w[4:])):v
                                           for w,v in actual.items()}) == expected
    # Rank-many Cartan zero weights and 2*20 internal roots give the two adjoints.
    x1,x2,x3,x4,y1,y2,y3,y4 = variables = symbols("x1 x2 x3 x4 y1 y2 y3 y4")
    character = x1*x4+y1*y4-2+x1*y2+x4*y3+x2*y4+x3*y1
    origin = {v:0 for v in variables}
    assert all(character.diff(v).subs(origin) == 0 for v in variables)
    assert hessian(character, variables).det() == 1
    # Differentiate the Laurent root sum at the ordered fifth roots directly.
    # In fundamental-weight coordinates the phases on each torus are 0,1,3,6.
    phase = (0,1,3,6)*2
    grades = [sum(a*b for a,b in zip(label,phase)) % 5 for label in joint]
    for i in range(8):
        totals = [sum(w[i] for w,k in zip(joint,grades) if k==j) for j in range(5)]
        assert len(set(totals)) == 1  # divisible by the fifth cyclotomic polynomial
    prime, zeta = 11, 3
    assert pow(zeta,5,prime) == 1 and zeta != 1
    second_jet = Matrix(8,8,lambda i,j:
        sum(w[i]*w[j]*pow(zeta,k,prime) for w,k in zip(joint,grades)) % prime)
    det_mod = second_jet.det() % prime
    assert det_mod
    print(f"Verified two adjoints, 200 external weights, quotient Hessian determinant 1, "
          f"and direct torus Hessian determinant {det_mod} modulo {prime}.")


def large_triples(rank):
    matrix = cartan(f"E{rank}")
    result = Counter()
    for size in range(rank):
        for subset in combinations(range(rank), size):
            if any(sum(matrix[i][j] == -1 for j in subset)>2 for i in subset):
                continue
            left = set(subset)
            sizes = []
            while left:
                todo = [left.pop()]
                count = 0
                while todo:
                    i = todo.pop()
                    count += 1
                    new = {j for j in left if matrix[i][j] == -1}
                    left -= new
                    todo.extend(new)
                sizes.append(count)
            if len(sizes) >= 3 and max(sizes) >= 3:
                result[tuple(sorted(sizes,reverse=True))] += 1
    return dict(result)


def check_larger_complements():
    matrix = cartan("E8")
    roots = roots_in_simple_coordinates(matrix)
    basis = [tuple(int(i == j) for i in range(8)) for j in range(8)]
    h5 = [basis[i-1] for i in (1,3,4,5,6)]
    positive_perp = {r for r in roots if positive(r) and all(inner(matrix,r,s) == 0 for s in h5)}
    assert len(positive_perp) == 4  # A2 + A1
    complements = sorted(r for r in positive_perp if not any(
        tuple(a-b for a,b in zip(r,t)) in positive_perp for t in positive_perp))
    pairs = [(r,s) for r,s in combinations(complements,2) if inner(matrix,r,s) == -1]
    assert len(pairs) == 1
    a,b = pairs[0]
    h = (set(complements)-{a,b}).pop()
    grades = [tuple(inner(matrix,r,v) for v in h5+[a,b,h]) for r in roots]
    external = {g for g in grades if min(g)>=0 and any(g[:5]) and any(g[5:])}
    for flip in (False,True):
        prediction = set()
        for j,p,q,w in ((3,0,0,1),(2,1,0,0),(4,0,1,0),(5,1,0,1),(1,0,1,1)):
            prediction.add(tuple(int(i == j) for i in range(1,6))+
                           ((q,p) if flip else (p,q))+(w,))
        if prediction == external:
            break
    else:
        raise AssertionError(f"Unexpected A5 x A2 x A1 branching: {external}")
    seed = frozenset(i-1 for i in (1,3,4,5,6))
    reached, todo = {seed}, [seed]
    while todo:
        sub = todo.pop()
        for j in set(range(8))-sub:
            op = opposition(matrix,sub|{j})
            destination = frozenset(op[i] for i in sub)
            if destination not in reached:
                reached.add(destination)
                todo.append(destination)
    assert reached == {frozenset(int(i)-1 for i in s) for s in ("13456","24567","34567","45678")}
    # Only roots with x3 highest on the A6 factor of the maximal A6+A1 contribute.
    retained = [basis[i-1] for i in (2,4,5,6,7,8)]
    found = [r for r in roots if [inner(matrix,r,s) for s in retained] == [0,0,1,0,0,0]]
    assert len(found) == 1
    assert (found[0][0], found[0][2]) == (1,2)
    assert inner(matrix,found[0],basis[0]) == 0
    print("Verified four A5 transfers, all external dominant weights and the A6+A1 unit.")


if __name__ == "__main__":
    check_branch_and_hessian()
    check_larger_complements()
    assert large_triples(6) == {}
    assert large_triples(7) == {(3,1,1):3,(3,2,1):1}
    assert large_triples(8) == {(3,1,1):10,(4,1,1):4,(3,2,1):4,(4,2,1):1}
    print("All larger-factor triples in the E6, E7 and E8 standard diagrams verified.")
