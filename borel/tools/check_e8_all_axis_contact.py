"""Critical-value comparison along h=0, over QQ."""
from check_e8_all_competitor import e, h, harmonics, inner
from sage.all import QQ, matrix
from itertools import combinations_with_replacement


def even(j):
    T = harmonics(j) if j <= 38 else []
    V = [p.subs({h: 0}) for p in T if p.subs({h: 0})]
    return V


def odd(j):
    T = harmonics(j) if j <= 38 else []
    return [p.derivative(h).subs({h: 0}) for p in T if p.derivative(h).subs({h: 0})]


def rank(F):
    D = [f.dict() for f in F]
    ms = sorted(set().union(*(set(r) for r in D)))
    M = matrix(QQ, len(ms), len(F), lambda i, j: D[j].get(ms[i], 0))
    return M.rank()


def audit():
    for l in range(4, 40, 2):
        E = even(l)
        O = odd(l)
        assert len(E) + len(O) == len(harmonics(l))
        assert rank([p.subs({e: 0}) for p in E]) == len(E)
        assert rank([p.subs({e: 0}) for p in O]) == len(O)
        assert l <= 32 or not E
        if l >= 12 and O:
            for m in range(l + 2, 40, 2):
                if even(m):
                    assert (m - 1) % (l - 1)
    print("PASS simultaneous restrictions of even and odd terms")


# At Z1=0, f=prod_{j>1} Z_j * J so J depends on the elementary
# symmetric functions a,b,c,d,e of the other five squares.
def obstruction(l, k):
    E = even(l + k)
    T0 = 4 * l - 4
    V = even(T0 + 2 * k)
    C = odd(T0 + k)
    m = 2 + k // (l - 1)
    use = k % (l - 1) == 0
    if not (E or V or C):
        return
    (J,) = odd(l)
    J2 = e * J**2

    def dot(f, g):
        return inner(f, g).subs({h: 0})

    # f^2=J2, so 4 f² |Df|²=|D J2|² and 2 f(Df,DE)=(D J2,DE)
    # G4=e2.  F=t^2k [V − axis*f^(2m)− f²|DE|²]
    #      +t^k s (prod*L−f (D J2,DE))−s² |D J2|²/4
    T = dot(J2, J2)
    L = [-J * dot(J2, u) for u in E] + C
    mat = [p * T for p in V] + ([T * J2**m] if use else [])
    for i, j in combinations_with_replacement(range(len(L)), 2):
        M = e * L[i] * L[j]
        if j < len(E):
            M -= T * J2 * dot(E[i], E[j])
        mat.append(M)
    assert rank(mat) == len(mat)
    print("axis", l, k, "independent", len(mat), flush=True)


if __name__ == "__main__":
    audit()
    for l in (6, 10):
        for k in range(2, 40 - l, 2):
            obstruction(l, k)
    print("PASS axial stationary comparison")
