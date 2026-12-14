# Independent check of the E8 specialization and marking bounds

The [specialization](E8_ALL_SPECIALIZATION.md) and
[marking](E8_ALL_MARKING.md) implications check out under the
stated geometric inputs. In particular the three displayed
finiteness ranges are strict where indicated. Here is a second
argument for the difficult marking case, using just five
moments. The asymptotic estimate still uses the project
[large-weight theorem](ALL_SUPPORT_SINGLE_FOLD.md) for a
degree-one critical prime outside a fixed finite set. The
explicit bounds do not require it.

## Fields and arithmetic

Work over a number field with the split group, the given
finite list and the path defined over that field. Global
generation and infinitude of the field give a section with
exact pole divisor \(A\), even if its support has no rational
point. Over the algebraic closure the cover of its line and
the normal closure of the map to that line have disjoint
finite branch sets after positioning. Any intersection would
give a cover of the projective line ramified only at infinity,
excluded by Riemann–Hurwitz. In the open of paths with simple
finite crossings and good pole directions the punctured bases
move by isotopy. This transfers the full geometric group.
The arithmetic action lies in the same product, also with the
marking since a split Weyl torsor has constant structure group.
These arguments repeat over any **fixed** finite extension.

On the étale open the action of the absolute Galois group
of \(k(y)\) on the cosets has a fixed point exactly when its
image lies in a conjugate of the subgroup. This gives
\(k(x)=k(y)\), which persists in intermediate covers. For
a closed prime of degree \(d\) upstairs it gives \(d\)
distinct geometric projections. Merely bounding the degree
upstairs would not supply this property.

Translate the Picard torsor by one of the actual primes.
Faltings's theorem applies to the Zariski closure of the chosen
classes, as in [Kadets–Vogt, §2](https://arxiv.org/pdf/2208.01067#page=5).
For distinct classes on one positive-dimensional translate
the infinitely many decompositions of their sum need only be
geometric. The resulting moving linear system is that of the
actual sum of primes. Its nonzero canonical evaluation kernel
is thus defined over \(k\), by base change. No surjectivity of
line bundles onto the rational points of the Picard scheme is
required. A dependence over \(k\) is nonzero at every conjugate
point of a single prime. For a pair of rigid primes it must use
both. Consequently all the interpolating sections in the marking
proof are defined over \(k\), by residue duality and uniqueness.
In particular a rational divisor of degree less than \(d\) cannot
meet either projected prime, when effective.

For the other finiteness input,
[Faber et al., Theorem 4.3 and Remark 4.4](https://websites.umich.edu/zieve/papers/preimage.pdf#page=11)
give the Song–Tucker–Vojta comparison for any nonconstant map
of smooth projective curves over a number field, with equal
residue fields and **strictly** smaller degree than
\(\deg\operatorname{Ram}/(2\deg f)\). For a reflection-free
subgroup the \(240m\) simple crossings each contribute half
the index, giving precisely \(60m\). On each transitive loss
missing an alternating factor, conjugating a pure transposition
by an inertia element moving a letter and taking their product
yields a three-cycle or a double transposition. Two conjugate
double transpositions sharing a transposition and one further
letter yield a three-cycle. The triple blocks occupy less than
a quarter of the pure three-cycles, so inertia moves at least
\(3/16\) of the cosets. The weaker \(1/8\) gives the stated
ramification estimate. If the alternating factors are present
and the Weyl projection is full, commutators give the derived
Weyl subgroup. A missing binary character necessarily uses an
inverse sign and hence sees the nonconical crossings.

## A five-moment check for the 120 root lines

The root and determinant tests in the [marking checker](tools/check_e8_all_marking.py)
pass. Separately listing multisets of simply laced components
of total rank eight and square discriminant gives 16 possible
proper types. For one, two, three, four, five, six and eight
components respectively the smallest \(M-c\) are
\(60,54,78,92,78,90,108\). Only \(E_7+A_1\) gives less
than 60. In rank six and seven with proper span the bounds
are at least \(120-15-11-2=92\) and \(120-42-1-2=75\).

In fact the root-line calculation alone works through
\(54m\le d<62m\). Use the notation \(D,E,S,P_j,q\) of
[the marking proof](E8_ALL_MARKING.md), §3, taking only
\(0\le j\le4\) for a pair of rigid primes. The determinant of
\((P_{i+j})_{0\le i,j\le2}\) is zero. Its simple poles cost
\(2d\), since the matrix of principal coefficients has rank
one, while the twist requires \(156m\). If
\(K=P_0P_2-P_1^2=0\), this gives
\(-P_0(P_3-P_1^3/P_0^2)^2=0\). The interpolating function
\(P_1/P_0\) therefore has pole excess above \(2A\) of
degree at most \((2d-56m)/3\). Two such functions for
fixed \(D\) have difference with poles of degree at most
\(2m+2(2d-56m)/3<d\). Infinitely many partners would force
one function to agree with \(q\) identically, impossible.

For \(K\ne0\) the determinant gives a unique relation
\(P_{j+2}=RP_{j+1}+LP_j\) for \(j=0,1,2\). Taking wedges
of the first, second and third rows of the resulting
two-term recurrence gives
\[
 P_2P_4-P_3^2=K L^2,\qquad P_0P_4-P_1P_3=K(R^2+L).
\]
The left sides are sections of \(S-100A,S-104A\),
respectively. For \(Z=\operatorname{div}(K)+S-108A\)
this bounds poles of \(L^2,R^2+L\) by \(8A+Z,4A+Z\).
Thus \(R,L\) have poles bounded by \(2A+B,4A+B\) with
\(B=\lfloor Z/2\rfloor\) of degree at most \(d-54m\).
This gives \(q^2=Rq+L\) on each prime by taking residues.

For fixed \(D\), two distinct such equations exist because
\(q\) has degree 120 over the base. Their resultant vanishes
on \(D'\), with poles of degree at most
\(8m+6(d-54m)<d\). Thus it vanishes identically. Subtracting
the equations gives a rational root \(r_D\) matching \(q\)
on \(D\). The difference of their linear coefficients is
nonzero there, since otherwise both coefficient differences
vanish by degree. Comparing orders in the monic equation
gives pole excess \(B_D\) above \(2A\) bounded by the first
\(B\).

Choose \(D,E\) with distinct interpolants and suppress the
evaluations on \(E\) by \(q-r_E\) as in §4 of that proof.
The available twist is \(54A-B_E\). If \(Z_1\) denotes
the zero divisor of the resulting section for the constant
polynomial, then
\[
           \deg(Z_1+B_E)
              \le 3(d-54m)<24m=(54-30)m .
\]
For one moving prime the twist is \(56A\) and the bound
is \(d-56m<6m\) whenever the section exists. Hence all
errors in products through degree 30 vanish once their
principal parts cancel. This gives a rational solution of
the eight invariant equations in the degree-120 quotient,
contradicting its generic connectedness. The stronger
root-line range does not raise the bound for arbitrary
markings.

## Growth and the two directions of comparison

For intransitive losses the moving member with distinct
projections remains so after removing fixed points. In the
[ruled surface construction](E6_ALL_PATH_PENCILS.md), §2,
normalization of \(z^e=u t^a\) for a unit \(u\) at a good
pole is smooth on each local branch after taking a unit
root. The ruling coordinate is unchanged. Thus the
comparison applies with multiple poles. Its hypothesis
\(r\le n/3\) implies \(4m(r-r^2/n)<nm\) for surface
instability. The line bound \(7138\) and
\(n\ge328320\) give
\((7138-7138^2/328320)/2>3491\).
For growth one can decrease the constant in
\(r\gg D^7\) uniformly to ensure the same hypothesis
since \(n\gg D^8\).

For transitive losses the two removed leaves can always
avoid a maximal label. In the original lowering coordinates
the blowup chart \(y=xv\) has a simple equation linear
in \(v\) on \(x=0\) after stripping one factor of \(x\).
Thus the six retained letters freely generate the residue
field, with no unbounded index from a change of lattice.
The pole order of the target is the sum of the two heights,
and the residue map is the rank-six angular map up to an
invertible choice of projective coordinates. Its contribution
is \(\gg D_\lambda^7\) to the branch degree counted with
the degree of the critical prime. It is essential here to
identify that same prime in the asymptotic single-fold input.
It contains the lifted first-layer fold by the distinguished
initial, or by irreducibility on rays. Taking the minimum
of the positive ratios over the remaining finite set retains
a uniform constant.

Conversely \(u=\chi_{\rm Ad}\) is a function over \(k\) on
the one-inverse curve. If two generic values coincide, full
symmetric monodromy forces them all to coincide. Descent to
the target would then make \(u\) constant over zero via the
analytic inverse at the identity, contradicted by a nonidentity
torus involution. Separation persists on a general path.
For the invariant-equation count a multidegree contribution
uses the base degree from exactly one of the eight moving
equations. Seven remaining torus degrees are \(O(D)\)
and the last is bounded independently for \(u\). Over a
regular semisimple target there are finitely many orderings
and isolated solutions for a general pencil value. Hence the
\(O(mD^7)\) intersection bound applies. Removing finitely
many values excludes all failures of separation. A rational
pencil value on the good locus fixes each selected inverse
under the Galois group over its projected point, by uniqueness
of that value in the fiber. This yields unchanged residue
fields in the upper-bound direction as well. The constants
are uniform in the list, whereas the open of paths and the
finite exceptional sets may depend on it.
