"""Independent degree test on a marked D5 line, replay with sage -python.

Regenerate with --generate and MS pointing at msolve.
"""
import argparse
import ast
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import tempfile

from sage.all import GF, PolynomialRing, matrix, vector, prod

K = GF(32003)
BASE = [1739, 10067, 561, 25319, 8073]
SLOPE = [24227, 31707, 431, 17291, 11873]
FILE = Path(__file__).with_name("half_spin_branch_line_d5.json")


def equations():
    R = PolynomialRing(K, ["z%d" % i for i in range(5)] + ["U","V","t"])
    *z, U, V, t = R.gens()
    signs = [s for s in product([1,-1],repeat=5) if prod(s)==1]
    terms = [prod(x for x,j in zip(z,s) if j==1) for s in signs]
    h = vector([sum(s[i]*m for s,m in zip(signs,terms)) for i in range(5)])
    H = matrix(R,5,5,lambda i,j:sum(s[i]*s[j]*m for s,m in zip(signs,terms)))
    eq = [h[i]-U*(BASE[i]+t*SLOPE[i]) for i in range(5)] + [H.det(),U**2-prod(z),V*U-1]
    return R, eq


def generate():
    R, eq = equations()
    with tempfile.TemporaryDirectory() as tmp:
        data = Path(tmp)/"d5.ms"
        out = Path(tmp)/"d5.out"
        data.write_text(",".join(R.variable_names())+"\n32003\n"+",\n".join(map(str,eq))+"\n")
        subprocess.run([os.environ["MS"], "-f", str(data), "-o", str(out), "-t", "2"], check=True)
        raw = ast.literal_eval(out.read_text().strip().rstrip(":"))
        print(raw[1][:5])
        FILE.write_text(json.dumps(raw,separators=(",",":"))+"\n")


def replay():
    raw = json.loads(FILE.read_text())[1]
    assert raw[3] == ["z0","z1","z2","z3","z4","U","V","t","A"]
    el, den, nums = raw[-1][-1]
    R = PolynomialRing(K,"x")
    f = R(el[1])
    assert f.degree()==920 and f.gcd(f.derivative())==1
    inv = R(den[1]).inverse_mod(f)
    *z,U,V,t = [(-R(entry[0][1])*inv)%f for entry in nums]
    assert len(z)==5 and (U*V)%f==1 and (prod(z)-U*U)%f==0
    # Spanning by powers of t proves all 920 line parameters are distinct.
    rows = []
    a = R.one()
    for i in range(920):
        rows.append(a.padded_list(920))
        a = (a*t)%f
    assert matrix(K,rows).rank()==920
    signs = [s for s in product([1,-1],repeat=5) if prod(s)==1]
    terms = [(V*prod(x for x,j in zip(z,s) if j==1))%f for s in signs]
    for i in range(5):
        y = BASE[i]+t*SLOPE[i]
        assert y.gcd(f)==1 and sum(s[i]*m for s,m in zip(signs,terms))==y
    H = [[sum(s[i]*s[j]*m for s,m in zip(signs,terms))
          for j in range(5)] for i in range(5)]

    def det(M):
        if len(M)==1:
            return M[0][0]
        return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in M[1:]])
                   for i,x in enumerate(M[0]))%f

    assert not det(H)
    v = [(-1)**i*det([r[:i]+r[i+1:] for r in H[1:]]) for i in range(5)]
    assert v[0].gcd(f)==1
    assert all(not sum(x*y for x,y in zip(r,v))%f for r in H)
    assert sum(x*y for x,y in zip(SLOPE,v)).gcd(f)==1
    cubic = sum(m*sum(x*y for x,y in zip(s,v))**3 for s,m in zip(signs,terms))
    assert cubic.gcd(f)==1
    print("D5: 920 distinct transverse line parameters with simple folds.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--generate",action="store_true")
    if p.parse_args().generate:
        generate()
    replay()
