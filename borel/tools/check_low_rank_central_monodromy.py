"""Find and verify integral Frobenius witnesses for low-rank central lifts.
Run with standard Python 3. No numerical root finding or polynomial elimination.
"""

from itertools import product


def determinant(values, prime):
    if len(values) == 1:
        return values[0][0] % prime
    return sum((-1)**j * values[0][j]
               * determinant([row[:j] + row[j+1:] for row in values[1:]], prime)
               for j in range(len(values))) % prime


def torus_data(kind, prime, twist, entries):
    # In type C the actual coordinates are z_i=t*u_i, t^2=twist.
    # A nonsquare twist makes Frobenius negate all the z_i simultaneously.
    inverse = [pow(twist*u, -1, prime) for u in entries]
    x = [(u+v) % prime for u, v in zip(entries, inverse)]
    w = [(u-v) % prime for u, v in zip(entries, inverse)]
    if kind == "B":
        assert twist == 1
        factors = [(1 + sum(x) - u) % prime for u in x]
        diagonal = [u*f for u, f in zip(x, factors)]
        split = pow(product_mod(entries, prime), (prime-1)//2, prime) == 1
    else:
        factors = [(sum(x) + u) % prime for u in x]
        diagonal = [twist*(u*f + 2*v*v) for u, v, f in zip(x, w, factors)]
        split = twist == 1
    target = tuple(twist*v*f % prime for v, f in zip(w, factors))
    jacobian = [[diagonal[i] if i == j else twist*w[i]*w[j]
                 for j in range(len(x))] for i in range(len(x))]
    return target, determinant(jacobian, prime), split


def product_mod(entries, prime):
    out = 1
    for value in entries:
        out = out*value % prime
    return out


def find_witness(kind, rank):
    for prime in [11, 13, 17, 19, 23, 29, 31, 37]:
        nonsquare = next(i for i in range(2, prime) if pow(i, (prime-1)//2, prime) != 1)
        buckets = {}
        for twist in ([1] if kind == "B" else [1, nonsquare]):
            for entries in product(range(1, prime), repeat=rank):
                if kind == "C" and entries > tuple(prime-u for u in entries):
                    continue
                target, jacobian, split = torus_data(kind, prime, twist, entries)
                if (not jacobian or 0 in target
                        or len({h*h % prime for h in target}) < rank):
                    continue
                row = (twist, entries, jacobian, split)
                options = buckets.setdefault(target, {})
                options.setdefault(split, [])
                if len(options[split]) < 2:
                    options[split].append(row)
                if len(options) == 2 and sum(map(len, options.values())) >= 3:
                    return prime, target, (options[True]+options[False])[:3]
    raise AssertionError((kind, rank, "No three-point witness found."))


if __name__ == "__main__":
    for kind, rank in [("B", 2), ("B", 3), ("C", 3)]:
        prime, target, points = find_witness(kind, rank)
        print(f"{kind}{rank}: p={prime}, target={target}, witnesses={points}")

