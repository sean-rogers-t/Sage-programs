"""Search split finite-field E6/E7 adjoint tori for central-lift witnesses.

The logarithmic gradient and its Jacobian use the root list from Weyl
reflections. The search uses NumPy for integral matrix products only.
"""

from itertools import product

import numpy as np


def e_cartan(rank):
    cartan = 2*np.eye(rank, dtype=int)
    for i, j in [(1,3), (2,4), (3,4)] + [(i,i+1) for i in range(4,rank)]:
        cartan[i-1,j-1] = cartan[j-1,i-1] = -1
    return cartan


def e_roots(cartan):
    rank = len(cartan)
    known = set()
    queue = list(map(tuple, np.eye(rank, dtype=int)))
    while queue:
        root = queue.pop()
        if root in known:
            continue
        known.add(root)
        for i, pairing in enumerate(cartan @ root):
            reflected = list(root)
            reflected[i] -= pairing
            if tuple(reflected) not in known:
                queue.append(tuple(reflected))
    assert len(known) == {6: 72, 7: 126}[rank]
    return np.array(sorted(known), dtype=int)


def moddet(entries, prime):
    mat = [[int(v) % prime for v in row] for row in entries]
    out = 1
    for i in range(len(mat)):
        pivot = next((j for j in range(i,len(mat)) if mat[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            mat[i],mat[pivot] = mat[pivot],mat[i]
            out = -out
        out = out*mat[i][i] % prime
        inverse = pow(mat[i][i],-1,prime)
        for j in range(i+1,len(mat)):
            coefficient = mat[j][i]*inverse % prime
            for k in range(i+1,len(mat)):
                mat[j][k] = (mat[j][k]-coefficient*mat[i][k]) % prime
    return out


def search(rank, prime, prime_to_center, generator):
    ell = prime_to_center
    cartan = e_cartan(rank)
    roots = e_roots(cartan)
    kernel = [np.array(v, dtype=int) for v in product(range(ell), repeat=rank)
              if all((cartan @ v) % ell == 0)]
    assert len(kernel) == ell
    character = kernel[1]
    powers = np.array([pow(generator,j,prime) for j in range(prime-1)], dtype=int)
    assert len(set(powers)) == prime-1
    possibilities = np.indices((prime-1,)*rank, dtype=int).reshape(rank, -1).T
    buckets = {}
    for start in range(0,len(possibilities),1024):
        batch = possibilities[start:start+1024]
        values = powers[(batch @ roots.T) % (prime-1)]
        targets = (values @ roots) % prime
        for v, weight_values, h in zip(batch, values, targets):
            key = tuple(map(int,h))
            bucket = buckets.setdefault(key, [])
            if not bucket:
                bucket.append(v.copy())
                continue
            bucket.append(v.copy())
            if len(bucket) < 3:
                continue
            rows = []
            for coordinates in bucket:
                coeffs = powers[(roots @ coordinates) % (prime-1)]
                determinant = moddet(roots.T @ (coeffs[:,None]*roots), prime)
                if determinant:
                    displacement = int(character @ coordinates) % ell
                    rows.append((tuple(map(int,coordinates)), displacement, determinant))
            if len(rows) >= 3 and len({entry[1] for entry in rows}) >= 2:
                first = rows[0]
                second = next(y for y in rows[1:] if y[1] != first[1])
                third = next(y for y in rows if y != first and y != second)
                return key, tuple(map(int,character)), [first,second,third]
            # Keep only simple points; singular entries never become useful.
            buckets[key] = [np.array(entry[0]) for entry in rows]
    return None


if __name__ == "__main__":
    for rank, prime, ell, generator in [(6,7,3,3),(7,5,2,2)]:
        print(rank, prime, search(rank,prime,ell,generator), flush=True)

