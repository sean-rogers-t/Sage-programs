# Independent audit of the \(E_6\) adjoint inverse cover

For the full adjoint character, the **ordered effective geometric group is
\(S_{918}\)**. A general point of the closure of the finite critical values
has exactly **one effective fold** and 916 simple inverses. The corresponding
simply connected fiber has three folds and 2748 simple inverses. The map of
the effective torus critical divisor to its image is birational. These are
characteristic-zero deductions over \(\mathbb C\). No assertion of publication
priority or of uniqueness at every branch value is intended.

I replayed the [original checker](tools/check_e6_inverse_monodromy.py),
inspected its [shared verifier](tools/exceptional_inverse_witness.py), and
wrote a [separate check](tools/audit_e6_inverse_arithmetic.py). I found the
certificates sufficient with the mathematical inputs and arguments below.
The group proof needs only seeds 3 and 0. Seed 1 also checks a route
independent of the fold.

## Inputs and the marking

Use the effective torus with character lattice \(Q\), the simply connected
torus with lattice \(P\), and kernel \(\mu_3\) for the isogeny between them.
In fundamental-weight coordinates on \(P\), let \(C\) be the Cartan matrix
and write the ordered target in simple coroot coordinates. The normalized map is
\[
 h(z)=(24C)^{-1}\sum_{\alpha\in\Phi}\alpha z^\alpha .
\]
The fixed linear normalization leaves all the group and local-degree questions
unchanged.

I take the following prior results as inputs, without repeating their entire
proofs in this audit.

* The [generic degree calculation](EXCEPTIONAL_DEGREES.md) gives 918 on
  \(Q\) and 2754 on \(P\).
* The [quotient coordinate identities](E6_GEOMETRY.md) describe the
  simply connected source quotient by the six fundamental characters
  \(\chi_i\), and the target quotient by power sums on the 27 weights in
  degrees \(2,5,6,8,9,12\), with degree two divided by 12. Their pullbacks
  have denominators prime to 32003.
* For uniqueness over the entire generic branch divisor use irreducibility
  of the **effective** critical divisor, proved by the
  [width argument](EXCEPTIONAL_GAUSS_WORK.md) with a
  [separate check](EXCEPTIONAL_GAUSS_AUDIT.md). The single exhibited fold
  and the group argument do not need that input.

Over the characteristic-zero regular Cartan, marking an ordered target
identifies its inverse scheme with the fiber in the simultaneous quotient.
Indeed the regular Cartan is a Weyl torsor over its quotient. Descent for
that torsor recovers every equivariant scheme mapping to it by base change.
In point terms a representative of a source orbit can be moved uniquely
to have image the given ordered target. The scheme statement preserves the
Jacobian test and local lengths. Over a rational ordered target this
identification commutes with Galois and with central translation. A target
specified only by rational *invariants* could have a nontrivial Weyl twist.

We will lift solutions of the **quotient equations** first and use this
identification only in characteristic zero. This avoids any assumption
of good reduction of the full cover, or of global finiteness in the special
fiber.

## What was checked

Run from the borel directory, with assertions enabled.

~~~sh
PYTHONPATH=src sage -python tools/check_e6_inverse_monodromy.py
sage -python tools/audit_e6_inverse_arithmetic.py
~~~

Both commands passed. The tests use the same stored point lists and the
same rational character coefficients. The independent calculation reconstructs
roots and minuscule weights by reflections. It restores the eliminated
\(\chi_4\) by the quadratic equation, substitutes into all six original
equations, and takes the full six by six Jacobian over a polynomial ring
before reduction. It also checks central equivariance, matches the critical
triple directly, and counts Frobenius fixed points by gcd. It uses neither
the original verifier nor a new elimination.

All residues below are modulo 32003. The parameter \(t\) in each stored list
is \(\chi_3\). Let \(f\) be its squarefree monic polynomial, and \(b\) its gcd
with the Jacobian determinant after substitution.

| Seed | Ordered target \(h\) | \(\deg f\) | \(b\) | Effective cycles in simple fibers |
|---|---|---:|---|---|
| 3 | 7797,19419,17833,4273,12122,30013 | 2754 | 1 | 14,313,591 |
| 1 | 4402,18651,27768,26288,25027,2067 | 2754 | 1 | 402,516 |
| 0 | 10041,27794,14904,15211,23892,23516 | 2751 | \(t^3+14605\) | mixed fiber |

Every root and every minuscule weight evaluates nontrivially on each target.
The original elimination solves a linear equation with unit coefficient,
so its smaller Jacobian tests smoothness equivalently. In the shared verifier
the denominator is invertible modulo \(f\), the parameter is recovered as
one coordinate here, and substitution checks genuine distinct solutions.
Thus \(\deg f-\deg b\) is a lower bound for simple points. A degree-three
gcd alone would give neither their missing multiplicities nor a lift of
the singular points.

The central charges of the fundamental characters are
\((1,0,2,0,1,2)\bmod 3\). This vector annihilates the roots and generates
the central grading since \(\det C=3\). In every list \(f(0)\ne0\) and
\(f(t)=g(t^3)\). The reconstructed coordinate polynomials have the
corresponding grading relative to the charge 2 of \(t\). Hence cubing
identifies exactly the triples, and is Frobenius equivariant even though
the nontrivial cube roots of unity lie outside the prime field. To check
the two cycle rows independently, compute
\(\deg\gcd(g,t^{32003^k}-t)\) for every divisor \(k\) of each proposed
length. These counts determine the cycles of those lengths by subtraction
over proper divisors. Their total accounts for all 918 labels.

## Lifting the fold and all accompanying sheets

For seed 0 the simply connected torus point and a logarithmic kernel
vector are respectively
\[
 z=(6189,25333,19220,14454,7863,84),\qquad
 v=(1,5594,11063,21915,31355,8014).
\]
For \(H=\sum_\alpha \alpha\alpha^t z^\alpha\) the rank is five. The
independent check gives
\[
 z_1\partial_{z_1}\det H=26235,\qquad
 \sum_\alpha(\alpha^t v)^3z^\alpha=31785 .
\]
The first quantity comes from tracing the adjugate times the logarithmic
derivative of \(H\). The second detects the derivative of the determinant
in the kernel direction, since the nonzero adjugate is a scalar multiple
of \(vv^t\). Evaluating the fundamental characters of this point using
the 27 weights gives exactly the listed tuple at its value of \(\chi_3\).
The gcd is \(t^3-\chi_3(z)^3\), accounting for its full central orbit.

Keep the last five coordinates at integral unit lifts and Hensel-lift the
first coordinate along \(\det H=0\) by the first nonvanishing derivative.
The lift is algebraic. The rank-five minor and kernel transversality persist,
using the corresponding minor to continue the kernel line. Thus locally
in characteristic zero this is an ordinary fold. In coordinates with
five independent outputs as source parameters, the last output has a
nondegenerate critical point in the remaining variable. The local map is
analytically \((u,s)\mapsto(u,s^2)\). Its restriction to its critical
divisor is immersive and its local fiber length is two.

**Use the image of that lift as the lifted target.** An arbitrary integer
lift of the residue target could leave the branch locus. At this same
lifted target, the 2748 smooth residue tuples lift separately by multivariate
Hensel over finite unramified extensions. These isolated solutions of
algebraic equations with algebraic coefficients are algebraic. Distinct
reductions distinguish the lifts. Since the target stays regular, descent
recovers 2748 simple ordered solutions upstairs. There are also the three
distinct central translates of the characteristic-zero fold. They cannot
coincide with smooth solutions. Passing down the étale central isogeny gives
916 simple points and one fold. Embed the algebraic data in \(\mathbb C\).

The lifted target misses every minuscule hyperplane. By the
[nonproper locus calculation](E6_ADJOINT_NONPROPER_VALUES.md) the affine
map is finite nearby, and flat there since source and target are smooth
of equal dimension. Thus \(916+2=918\) exhausts the fiber. A small local
meridian acts by a **single transposition**. On restricting to the finite
open, the effective critical divisor maps finitely onto its image.
The fiber of this restriction at the selected value has length one by the
fold normal form. For a finite module over the integral image, the generic
rank is at most the special fiber dimension by Nakayama. Irreducibility
of the critical divisor therefore promotes the local certificate to
generic degree one. In particular no second component remains to be tested
for coincident generic critical values.

There is also a local way to dispense with the nonproper locus input for
this argument. Choose disjoint relatively compact source charts for the
916 inverse germs and the fold. A small target ball has all 918 inverses
inside these charts at general values, by the normal forms and the known
generic degree. There can be no point over the ball outside the union of
their closures. Such a point would have an open neighborhood there meeting
the dense inverse image of the open of general values. Choose the charts
strictly inside larger disjoint charts carrying the same normal forms.
Every point above the ball now lies in one of the larger charts, and those
forms already bound the number and multiplicities there. Near the chosen
value the branch is a smooth analytic hypersurface with exactly one fold
at each value on it. This full-dimensional piece meets the algebraic open
of generic degree on the irreducible branch closure. Thus both the
transposition and generic uniqueness follow by saturation of the degree.

## Which group contains the residue permutations?

Let \(A\) be the arithmetic generic permutation group over the **ordered**
rational function field, and \(G\triangleleft A\) its geometric group.
The geometric group is transitive by irreducibility of the effective
torus. Extension of algebraically closed constants from
\(\overline{\mathbb Q}\) to \(\mathbb C\) preserves geometric monodromy,
equivalently the connected components of the finite étale powers.

For seed 3 choose an integral lift of the ordered target in a rational
open where both generic covers are finite étale and the target is regular.
A fixed residue class of integer tuples is Zariski dense. The 2754 simple
tuples lift uniquely by Hensel over unramified extensions, and exhaust
the characteristic-zero simply connected fiber by its degree. Uniqueness
makes reduction equivariant for any chosen lift of residue Frobenius and
compatible with the central triples. Passing to the effective fiber
therefore gives the stated 918-letter permutation. The rational point
induces a section of the arithmetic fundamental group up to choice of path,
so this permutation belongs to \(A\). No claim that it already belongs
to \(G\) is needed.

A power of the seed-3 permutation isolates a 313-cycle since 313 is prime
and coprime to both 14 and 591. In a nontrivial system of equal blocks,
this cycle cannot move blocks. It would have to move at least 313 whole
blocks of size at least two. Its support must then fit in a single block,
so the block size divides 918 and is at least 313. The sole proper
possibility is 459. The original permutation cannot interchange two
blocks because it has odd-length cycles. It cannot preserve them individually
because its 591-cycle fits in neither. This proves arithmetic primitivity.

Conjugate the geometric transposition by **all arithmetic** elements.
Every resulting swap belongs to \(G\) by normality. The connected components
of the graph of these pairs form an arithmetic block system. The graph
has an edge, hence is connected by primitivity. Its swaps generate
\(S_{918}\), giving \(G=A=S_{918}\).

Alternatively the two simple rows, without using the fold, give the same
group conclusion with Jordan's classical prime-cycle theorem. Arithmetic
primitivity and \(313\le918-3\) imply \(A\supseteq A_{918}\). The two
permutations have opposite signs. For the comparison fix the **same**
lift of Frobenius in the absolute Galois group of \(\mathbb Q\) at 32003
and use geometric paths to the two rational lifts. Both specializations
then agree modulo \(G\), since the quotient by geometric monodromy comes
from the constant field. Their ratio is an odd geometric element.
Now \(A=S_{918}\), and its normal subgroup \(G\) containing this odd
element is the full group. Unrelated arithmetic elements of opposite
parity alone would not justify this last step.

## Central lifts and other bases

The [central criterion](LOW_RANK_CENTRAL_LIFT_AUDIT.md) and the
[sheet-product bound](SELF_DUAL_SPRINGER_SHEET_PRODUCT.md) now give the
ordered simply connected group
\[
 \ker\!\left((\mathbb Z/3)^{918}\xrightarrow{\sum}\mathbb Z/3\right)
 \rtimes S_{918}.
\]
There is a second source for the lower bound. The nonproper calculation
gives a meridian fixing every effective label at a general minuscule
hyperplane. Its central vector is nonzero on each of twenty escaping
labels by index-three ramification and zero on the other 898. Subtract
its conjugate by a lift of a swap between the two kinds of label. This
gives a generator of the differences on that pair. Permuting pairs
generates the full sum-zero subgroup. Together with the surjection to
\(S_{918}\) and the total-rotation bound this gives equality, with no
assumption that the lifts of permutations were chosen coherently.

For the simultaneous Weyl quotient the ordered group is contained in the
unmarked one by pullback. The effective group is already maximal. The
total-rotation bound persists since the effective sheet product is the
identity and admits the Weyl-fixed identity lift. Thus both groups stay
unchanged. Over regular semisimple Lie targets equivariance puts each
inverse in the target centralizer torus. Ordering the target and conjugating
identifies the family with the same inverse problem, descended under the
Weyl marking. The extension from the invariant target field to the Lie
target field is regular by geometric integrality of the generic orbit.
Thus the Lie cover has the same two groups. These are generic comparisons
and say nothing about global finiteness on the group.

The [main arithmetic note](E6_ARITHMETIC_MONODROMY.md) also deduces the
projective branch degree using a separate norm computation. The present
audit supplies the generic multiplicity one needed there. It does not
independently recompute the orders of the norm along escaping sheets.
