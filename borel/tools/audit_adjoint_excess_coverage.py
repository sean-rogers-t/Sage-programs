"""Compare the closed diagram rule with the proved families on every exceptional subset.

This checks coverage and the intrinsic E7 embedding distinction. The listed
family answers come from the characteristic-zero proofs, not from this count.
"""

from collections import Counter
from itertools import combinations

from audit_affine_branching_certificates import cartan
from audit_single_a_branching import roots_in_simple_coordinates


def factors(matrix, retained):
    left = set(retained)
    result = []
    while left:
        component = set()
        todo = [left.pop()]
        while todo:
            i = todo.pop()
            component.add(i)
            neighbors = {j for j in left if matrix[i][j] != 0}
            left -= neighbors
            todo.extend(neighbors)
        result.append(component)
    return sorted(result, key=len, reverse=True)


def perpendicular_root_count(matrix, factor, roots):
    return sum(all(sum(a*b for a,b in zip(root,matrix[i]))==0 for i in factor)
               for root in roots)


def e_series_rule(matrix, rank, components, roots, highest):
    for part in components:
        if any(sum(matrix[i][j] < 0 for j in part) > 2 for i in part):
            return None
    longest = len(components[0]) if components else 0
    if longest+1 <= max(highest):
        return 0
    if longest == 5:
        if rank == 6:
            return 2
        if rank == 7 and perpendicular_root_count(matrix,components[0],roots)==6:
            return 1
    return None


def proved_family(rank, retained, components, roots):
    # Use numbers of roots to distinguish type A paths from trivalent components.
    support = [frozenset(i for i,v in enumerate(root) if v) for root in roots]
    if any(sum(s <= part for s in support) != len(part)*(len(part)+1) for part in components):
        return None
    pattern = tuple(map(len,components))
    if not pattern or max(pattern) <= 2:
        return 0
    if len(pattern) == 1:
        singles = {6:{3:None,4:None,5:2},7:{3:0,4:None,5:None,6:None},
                   8:{3:0,4:0,5:0,6:None,7:None}}
        if rank == 7 and retained == {1,3,4,5,6}:  # Bourbaki 24567, zero-based
            return 1
        return singles[rank][pattern[0]]
    if len(pattern) == 2:
        pairs = {
            6:{(3,1):None,(4,1):None},
            7:{(3,1):0,(3,2):0,(4,1):None,(4,2):None,(5,1):1},
            8:{(3,1):0,(3,2):0,(3,3):0,(4,1):0,(4,2):0,(4,3):0,
               (5,1):0,(6,1):None},
        }
        return pairs[rank][pattern]
    triples = {6:set(),7:{(3,1,1),(3,2,1)},
               8:{(3,1,1),(3,2,1),(4,1,1),(4,2,1)}}
    assert pattern in triples[rank]
    return 0


def check():
    for kind in ("G2","F4","E6","E7","E8"):
        rank = int(kind[1:])
        matrix = cartan(kind)
        roots = roots_in_simple_coordinates(matrix)
        positive = [r for r in roots if all(v>=0 for v in r)]
        highest = max(positive,key=sum)
        counts = Counter()
        for size in range(rank):
            for nodes in combinations(range(rank), size):
                retained = set(nodes)
                parts = factors(matrix, retained)
                if kind[0] == "E":
                    answer = e_series_rule(matrix,rank,parts,roots,highest)
                    proved = proved_family(rank,retained,parts,roots)
                else:
                    answer = None if any(len(part)>=3 for part in parts) else 0
                    excluded = ({0,1,2},{1,2,3}) if kind=="F4" else ()
                    proved = None if retained in excluded else 0
                assert answer == proved, (kind,nodes,answer,proved)
                counts[answer] += 1
        assert sum(counts.values()) == 2**rank-1
        print(f"{kind}: highest-root maximum {max(highest)}; "
              f"empty {counts[None]}, excess 0 {counts[0]}, "
              f"excess 1 {counts[1]}, excess 2 {counts[2]}")


if __name__ == "__main__":
    check()
