"""Root and characteristic-zero checks of small-factor exceptional fiber theorems."""

from collections import Counter, deque
from functools import lru_cache
from itertools import combinations

from sympy import Matrix

from audit_a2_product_exceptional import inner, joint_weights, opposition, positive
from audit_affine_branching_certificates import cartan
from audit_single_a_branching import roots_in_simple_coordinates


def small_factor_subsets(matrix):
    rank = len(matrix)
    for size in range(rank):
        for nodes in combinations(range(rank),size):
            if all(sum(matrix[i][j] == -1 for j in nodes) <= 1 for i in nodes):
                yield frozenset(nodes)


def frame_coverage(kind):
    matrix = cartan(kind)
    all_subsets = set(small_factor_subsets(matrix))
    seed = {i-1 for i in ((1,2,3,5,6,8) if kind=='E8' else (1,2,3,5,6))}
    seen = {nodes for nodes in all_subsets if nodes <= seed}
    queue = deque(seen)
    while queue:
        nodes = queue.popleft()
        for i in set(range(len(matrix)))-nodes:
            op = opposition(matrix,nodes|{i})
            target = frozenset(op[j] for j in nodes)
            if target not in seen:
                queue.append(target)
                seen.add(target)
    missed = sorted(''.join(str(i+1) for i in sorted(s)) for s in all_subsets-seen)
    assert missed == (['12357','1257','2357','257'] if kind=='E7' else [])
    return len(all_subsets), missed


def root_morse_test(kind):
    weights, num = joint_weights(kind)
    rank = len(next(iter(weights)))
    trace = -4 if kind=='E7' else -1
    # eta + eta^{-1} = trace. Exact coordinates for every phase eta^k
    # in Z[eta]/(eta^2-trace*eta+1), with eta invertible.
    @lru_cache(maxsize=None)
    def unit(k):
        if k==0:
            return (1,0)
        if k>0:
            a,b=unit(k-1)
            return (-b,a+trace*b)
        a,b=unit(k+1)
        return (trace*a+b,-a)
    phases = [(w,m,unit(sum(w[:2*num]))) for w,m in weights.items()]
    assert all(sum(w[i]*m*v[k] for w,m,v in phases)==0
               for i in range(rank) for k in range(2))
    for prime in (13,37,61,73,97):
        for rt in range(1,prime):
            if (rt*rt-trace*rt+1)%prime:
                continue
            hessian = Matrix(rank,rank,lambda i,j:sum(
                w[i]*w[j]*m*(a+rt*b) for w,m,(a,b) in phases) % prime)
            value = hessian.det() % prime
            if value:
                return prime,rt,value
    raise AssertionError('Every proposed modular determinant witness failed.')


def check_d4_wall():
    matrix = cartan('E7')
    roots=roots_in_simple_coordinates(matrix)
    retained=[tuple(int(j==i) for j in range(7)) for i in (1,4,6)]
    perproots=[r for r in roots if positive(r) and
               all(inner(matrix,r,s)==0 for s in retained)]
    simple=[r for r in perproots if not any(tuple(a-b for a,b in zip(r,v)) in perproots
                                            for v in perproots)]
    d4=Matrix(4,4,lambda i,j:inner(matrix,simple[i],simple[j]))
    assert d4 == Matrix([[2,0,0,-1],[0,2,0,-1],[0,0,2,-1],[-1,-1,-1,2]])
    joint=Counter((tuple(inner(matrix,r,s) for s in retained),
                   tuple(inner(matrix,r,s) for s in simple)) for r in roots)
    found=[]
    for i,j in combinations(range(3),2):
        pair=tuple(int(k==i or k==j) for k in range(3))
        packet=Counter({w:m for (g,w),m in joint.items() if g==pair})
        assert sum(packet.values())==8 and len(packet)==8
        highest=[w for w in packet if min(w)>=0]
        assert len(highest)==1
        found.append(highest[0])
        for s in (-1,1):
            for t in (-1,1):
                signs=tuple(s if k==i else t if k==j else 0 for k in range(3))
                assert Counter({w:m for (g,w),m in joint.items() if g==signs})==packet
    assert set(found)=={(1,0,0,0),(0,1,0,0),(0,0,1,0)}
    assert len(perproots)==12
    # 3 internal A1 root pairs + 24 D4 roots + three tensors of dimension 32.
    assert len(roots)==6+2*len(perproots)+3*4*8


if __name__=='__main__':
    for kind in ('E6','E7','E8'):
        print(kind,'standard small-factor subsets and residual exceptions',frame_coverage(kind))
        print(kind,'exact zero gradient; nonsingular root Hessian (p,eta,det)',root_morse_test(kind))
    check_d4_wall()
    print('E7 residual A1^3 D4 triality packets all verified from 126 roots.')

