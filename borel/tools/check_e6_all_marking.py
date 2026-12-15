"""Check E6_ALL_MARKING.md. Python 3.9+ with GAP, optionally via WSL."""

from itertools import product
import subprocess
import sys

from check_e6_all_lie_review import (
    COEFF, ROOTS, act, pairing, systems, weyl,
)


def recurrences():
    count = 0
    for a, b, r, l in product(range(-2, 3), repeat=4):
        p = [a, b]
        for j in range(7):
            p.append(r*p[-1] + l*p[-2])
        k = a*p[2]-b*b
        if k == 0:
            continue
        assert k*r == a*p[3]-b*p[2]
        assert k*l == p[2]**2-b*p[3]
        assert k*l**4 == p[4]*p[6]-p[5]**2
        assert k*l**6 == p[6]*p[8]-p[7]**2
        assert k*(r**4 + 3*r**2*l + l**2) == a*p[6]-b*p[5]
        assert k*(r**6 + 5*r**4*l + 6*r**2*l**2 + l**3) == a*p[8]-b*p[7]
        count += 1
    assert min(j*(14//j) for j in range(2, 7)) == 10
    print("Recurrence controls:", count, flush=True)


def normalizers(W):
    remaining = systems()
    large = [T for T in remaining if len(T) in (9, 12, 16, 20)]
    low = {S for S in remaining if 1 <= len(S) <= 6}
    n = 0
    while low:
        S = low.pop()
        low.difference_update(act(w, S) for w in W)
        N = [w for w in W if act(w, S) == S]
        assert any(S <= T and all(act(w, T) == T for w in N)
                   for T in large)
        n += 1
    assert n == 9
    print("Low nonempty reflection systems:", n, "orbits passed.", flush=True)


def gap_script(W):
    # The six simple reflections start this breadth-first traversal.
    generators = [[j + 1 for j in w[:72]] for w in W[1:7]]
    gram = [[pairing(a, COEFF[b]) for b in ROOTS] for a in ROOTS]
    return ("gens:=" + str(generators) + ";;\ngram:=" + str(gram) + ";;\n" +
            r"""
groupW:=Group(List(gens,PermList));;
if Size(groupW)<>51840 then Error("wrong group");fi;
refl:=AsList(ConjugacyClass(groupW,GeneratorsOfGroup(groupW)[1]));;
maximal:=MaximalSubgroupClassReps(groupW);;
data:=SortedList(List(maximal,h->[Size(h),Number(refl,t->t in h)]));;
Print("Maximal (order,reflections) = ",data,"\n");
if data<>[[1152,12],[1296,0],[1296,9],[1440,16],[1920,20],[25920,0]]
  then Error("unexpected maximal subgroups");fi;
if not DerivedSubgroup(groupW) in maximal
  then Error("missing derived subgroup");fi;
small:=First(maximal,h->Size(h)=1296 and not ForAny(refl,t->t in h));;
symchars:=function(w)
  local p,z,j;
  p:=List([1..6],j->Sum([1..72],i->gram[i][i^(w^j)])/24);
  z:=[1];
  for j in [1..6] do
    Add(z,Sum([1..j],i->p[i]*z[j+1-i])/j);
  od;
  return z;
end;;
triv:=List([0..6],i->0);; alt:=ShallowCopy(triv);;
for w in Elements(small) do
  v:=symchars(w);
  triv:=triv+v;
  alt:=alt+(-1)^Number([1..36],i->i^w>36)*v;
od;
if triv/1296<>[1,0,1,0,1,1,3] or alt/1296<>[0,0,0,0,0,1,1]
  then Error("character sum mismatch");fi;
Print("Multiplicity check passed ",triv/1296," ",alt/1296,"\n");
QUIT;
""")


if __name__ == "__main__":
    recurrences()
    W = weyl()
    normalizers(W)
    cmd = (["wsl.exe"] if "--wsl" in sys.argv else []) + ["gap", "-q", "-b"]
    proc = subprocess.run(cmd, input=gap_script(W).encode(), capture_output=True)
    if (proc.returncode or b"Multiplicity check passed" not in proc.stdout
            or b"Error," in proc.stderr + proc.stdout):
        sys.stderr.buffer.write(proc.stderr + proc.stdout)
        raise SystemExit("GAP check failed")
    print(proc.stdout.decode().strip())
