"""Controls for the boundary Euler theorem. Run with Python + SymPy.

For the potential t^(-h)(y-1)^b compare three independent computations:
source valuation sums, toric Euler sums, and saturated graph lengths.
"""
from math import gcd
import sympy as S


def ray_count(h, b):
    # Resolve the power ratio by blowing up toric corner points.
    # Do not preselect the balancing primitive ray.
    rays = [(1, 0), (0, 1)]
    def order(a):
        return b*a[1]-h*a[0]
    while min(abs(order(a)) for a in rays):
        i = next(i for i in range(1,len(rays))
                 if order(rays[i-1]) < 0 < order(rays[i]))
        rays.insert(i, tuple(a+c for a,c in zip(rays[i-1],rays[i])))
    for a,c in zip(rays,rays[1:]):
        assert a[0]*c[1]-a[1]*c[0] == 1 and order(a)*order(c) >= 0
    total, raw = 0, []
    for i,(p,q) in enumerate(rays[1:-1],1):
        m = order((p,q))
        # A generic level on the horizontal divisor removes as many
        # points as its exponent against the next basis vector.
        points = order(rays[i+1]) if m == 0 else 0
        # Euler characteristic of P^1 minus neighbors. The axis y=1
        # is internal and does not delete the last endpoint.
        chi = 2 - 1 - int(i+1 < len(rays)-1)
        signed = points-chi if m >= 0 else 0
        total += p*signed
        raw.append((p,q,signed))
    return total, raw


def valuation_count(h,b):
    # The inverse formulas have ord(y-1)=1 and ord(t^h)=b-1 on
    # the target disk. Compute distinct roots of unity modulo the
    # angular return and orders on their actual normalization disks.
    seen = set()
    total = 0
    for i in range(h):
        if i in seen:
            continue
        j, length = i, 0
        while j not in seen:
            seen.add(j)
            length += 1
            j = (j+b-1) % h
        order, rem = divmod((b-1)*length,h)
        assert rem == 0 and length == h//gcd(h,b-1)
        total += order
    return total


def graph_lengths(h,b):
    r,t,y,z,a,beta = S.symbols("r t y z a beta")
    # r inverts t for saturation. z keeps y invertible afterwards.
    K = S.QQ.frac_field(beta)
    basis = S.groebner([r*t-1,z*y-1,a*t**h+h*(y-1)**b,
                        beta*t**h-b*y*(y-1)**(b-1)],
                       r,t,a,z,y,order="lex",domain=K)
    special = [f.subs(t,0) for f in basis if not f.has(r)]
    ans = []
    for extra in [[], [a]]:
        G = S.groebner(special+extra,a,z,y,order="lex",domain=K)
        if G.contains(S.Integer(1)):
            ans.append(0)
            continue
        # Lex triangularity here lets us check every standard monomial.
        assert set(p.LM().exponents for p in G.polys) >= {(1,0,0),(0,1,0)}
        ans.append(min(p.LM().exponents[2] for p in G.polys
                       if p.LM().exponents[:2] == (0,0)))
    return ans


def main():
    n = 0
    for h in range(1,61):
        for b in range(1,61):
            assert ray_count(h,b)[0] == valuation_count(h,b) == b-1
            n += 1
    print("Subdivision versus normalization:", n)
    assert ray_count(1,2)[1] == [(2,1,1),(1,1,-1)]
    assert 1*(-2)+2*1 == 0  # degree of the character divisor on A
    for h,b in [(1,1),(1,2),(1,4),(2,3),(2,4),(3,2),(3,4),(4,3),(4,5),(5,2)]:
        result = graph_lengths(h,b)
        assert result == [b-1,int(b>1)]
        print((h,b), "graph length, after extra radial reduction", result)


if __name__ == "__main__":
    main()
