# Independent review of arbitrary base changes on the highest invariant line

## Statement and checks

Use the notation and general line in the
[highest-line argument](HIGHEST_LINE_PULLBACK.md), including the
Weyl marking. Let \(L\) be the joint splitting field over
\(K=\mathbb C(s)\) and use the full group from the
[invariant line theorem](INVARIANT_LINE_MONODROMY.md).
I find the unrestricted argument valid. The proof below spells
out the valuation and genericity steps, and uses elementary subset
incidence in place of any classification of highly homogeneous
permutation groups. The same reasoning gives a slightly larger
range for the source genus.

Put \(g_0=2,3,3\) in E6, E7, E8 respectively. For a **general
original highest line**, every subfield
\(K\subset F\subseteq L\) of genus at most \(g_0\) is one of

1. \(K\) itself,
2. the minuscule cubic \(K(\sqrt[3]{s-b})\) in E6, when available
   by the total-space rule,
3. the sign quadratic of the **marking**, of genus exactly \(g_0\).

In particular for arbitrary nonconstant rational functions or maps
from smooth genus-one curves, only the indicated cubic can cause
loss. In the full displayed range the marking quadratic is the
one further test, and can occur only at the top genus. For a
base-change field \(K'\), intersect \(K'\) with the splitting
field. By Riemann–Hurwitz the intersection still satisfies the
genus bound. Since \(L/K\) is Galois, the retained permutation
group is exactly the fixing subgroup of the intersection. Both
proper possibilities are detected directly by whether the
corresponding radical is already in \(K'\). They cannot occur
together under this genus hypothesis.

These are deductions using the project theorems above, the
[marking genus computation](WEYL_LINE_GENUS.md), and standard
valuation and algebraic curve theory. Here are the details.

## 1. Which fibers must be controlled

First pass to the geometric generic lower coordinates. This step
matters because the scaling argument changes those coordinates.
It does not assume that one can deform an arbitrary preassigned
complex line and preserve its exceptional specializations.

The relevant properties are constant after shrinking to a nonempty
open in the lower parameters. To see this for the genus tests, take
the splitting curve over the geometric generic lower field.
Use its smooth projective model with Galois action and all quotient
curves, a finite collection. Descend the data to a finite extension
of the parameter field and spread over a finite cover of a smaller
parameter open. One may shrink to smooth proper geometrically
connected families with constant genera. For example spread the
finite maps to the projective parameter line and their group actions,
shrinking so degrees are preserved and actions faithful. Generic
quotients on each fiber are then the indicated quotients by degrees.
On the dense finite étale opens the labeling by inverse sheets and
marking coordinates, and thus the asserted splitting field, spreads
as well by the same finite equations. A proper exceptional closed
set upstairs over this smaller open can be avoided downstairs by
finiteness. Thus a test for **all** subgroups on the geometric generic
line suffices for general numerical constants. Distinguishing the
specified Kummer subfield spreads likewise, or follows directly
from the total and orbit equations on each good line.

The following two numerical inputs of the highest-line argument
are more than sufficient.

* Each packet factor has at least 78 separate branch values with
  inertia odd on that factor, trivial on all other packet factors
  and on the marking, and of zero total. In the cylinder argument
  for this lower bound the degree in the moving direction concerns
  a polynomial **before restricting to a special line**. Even if
  a further factor vanishes identically on that line, the degree
  of the cylinder factor in that direction still bounds the degree
  of the product from below. I checked that the reciprocal equation
  has a root off its poles by positivity of the combined residues,
  and that every such root gives \(q A\) distinct displacements.
  The implicit vertex lift requires only the product constraint,
  since the effective lattice adjoins the single highest weight.
  Reparametrizing by a unit changes the radial first displacement
  freely. These facts justify using the whole cylinder. The minimum
  78 follows already from summing simple-root coefficients of
  the E6 Weyl vector.
* Every nonminuscule Kummer orbit that can contribute gives at
  least 18 distinct finite points, by the last section of the
  marking computation. Much weaker bounds suffice. These orbits
  are disjoint there by genericity. The minuscule cubic alone
  uses just one finite point.

## 2. Marking in a residue field

Write the original line's lower parameters as \(a_j\). Embed the
algebraic closure of their function field into
\(K_t=\overline{k((t))}\), for a sufficiently large algebraically
closed characteristic-zero \(k\), by
\[
                    a_j\longmapsto u_j t^{-j},\qquad
                    s=z t^{-h}.
\]
The \(u_j\) are independent over the original coefficient field
and \(z\) is a new independent variable. Thus the first assignment
is an embedding even before extension to algebraic closures.
Take the base change of the geometric generic splitting field.
Groups and genera are unchanged by this extension of algebraically
closed constants and the invertible parameter scaling.

Use the Gauss valuation in \(z\) above the \(t\)-adic valuation,
and a chosen extension to the splitting field. Write \(D\) for
the decomposition group and \(\pi\) for projection to \(W\).
The marking \(y\) has **good marking field reduction** in the
literal sense that \(ty\) solves the unscaled regular line with
parameters \(u_j,z\), defined over \(k\). The marking subfield
therefore has residue exactly the original \(W\)-extension of
\(k(z)\) for these parameters. Indeed its constant-model copy
over \(k(z)\) has trivial induced valuation (algebraic over a
trivially valued field), giving the full degree already in
residue. In particular the valuation on the marking subfield
is unique and \(\pi(D)=W\) by Galois conjugacy.

Let \(H\) be a subgroup whose fixed field has genus at most
\(g_0\). For every conjugate \(J\) of \(H\), the residue of the
fixed field by \(J\) contains
\[
         (\text{reduced marking field})^{\,\pi(D\cap J)} .        \tag{1}
\]
One direct proof is to lift an element of this invariant field,
approximating simultaneously by zero at all other valuations
in the \(J\)-orbit, and sum the translates over \(J\), dividing
by \(|D\cap J|\). The approximation is the standard weak
approximation theorem for inequivalent rank-one valuations,
applied to a finite orbit. The residue of the sum is the desired
element. This proof does not require trivial inertia for the
**rest** of the splitting field.

The residue cannot contain a function field of genus greater
than \(g_0\). We recall both a general proof for this situation and
an elementary low-genus version.

* Descend the curve and lifts of generators of (1) to a finite
  extension of \(k((t))\). Residues of these finitely many lifts
  already realize the desired copy of (1). Use a regular semistable
  model after further finite extension, with the valuation restricted
  from the chosen one. Here we use
  [semistable reduction of curves](https://stacks.math.columbia.edu/tag/0E8C).
  Resolve the rational function \(z\) as a morphism to the
  projective line by point blowups of the regular surface. The
  center of the valuation cannot be closed since \(z\) has
  transcendental residue. At the resulting component generic
  point the local ring is a discrete valuation ring, hence gives
  precisely this restricted valuation. The residue field is the
  function field of that component. Its genus is at most the
  original genus by the arithmetic genus formula on the nodal
  fiber. Subsequent point blowups add only rational components
  and preserve the older function fields. Apply Riemann–Hurwitz
  to any contained function field.
* For genus at most one, no model theorem is needed. In genus zero
  take a rational coordinate \(x\), and in genus one take a
  Weierstrass equation \(y^2=f(x)\) of degree three, over \(K_t\).
  The valuation restricted to \(K_t(x)\) has transcendence degree
  one in residue since the extension is finite. An affine change
  of \(x\) puts it in Gauss form. Indeed a rational function with
  transcendental residue factors into constants and linear factors.
  Each factor can be scaled to valuation zero (the constant value
  group is divisible and the full group has rational rank one
  here). Some scaled linear factor must then have transcendental
  residue. After this change of coordinate the residue of the
  rational subfield is rational. Divide the Weierstrass right
  side by a constant square to give nonzero reduction, of degree
  at most three. A square reduction splits after henselization,
  which preserves residue. Otherwise the residual quadratic
  accounts for the whole possible residue degree. In either case
  the residue genus is at most one.

By the unique minimum in the marking theorem we deduce
\[
                    W^+\subseteq\pi(D\cap J)
                  \quad\text{for every conjugate }J,             \tag{2}
\]
where \(W^+\) is the kernel of the reflection sign. For genus
below \(g_0\) the projections in fact equal \(W\).

## 3. Packet valuations force high homogeneity

In each packet factor record the effective torus order vector under
the chosen valuation. Keep the vector up to sign for a twisted
inversion pair. This is intrinsic to the packet, since translation
by a central point has order zero and twisted inversion negates
orders. The decomposition group transports these labels by its
Weyl projection, up to using inverse conventions. Indeed once a
marking is chosen, ordered torus entries for an inverse are recovered
from the marked inverse. Transport of the marking applies the
same Weyl element to the letters of every inverse. The chosen
valuation is unchanged by \(D\). Thus the only change of order
frame across packets is precisely the marking action.

We check that there are disjoint equal-sized label sets of size
\(k_*\ge4\), with \(2k_*<p\) for the packet number \(p\) of
that factor. Take a positive multiple \(v\) of any fundamental
coweight, primitive in the effective cocharacter lattice. The
leading face for \(v\) is a facet since every Dynkin label is
positive. Its weights span the whole vector space linearly, since
the supporting height \(l=\langle\lambda,v\rangle\) is positive.
Here \(v\) is at least one times the fundamental coweight because
the effective lattice contains all roots. Already at the Weyl
vector the smallest simple-root coefficient across these types
is eight. Thus \(l\) is an integer at least eight.

The log gradient of the facet potential is dominant and generically
étale. At identity its log Jacobian is positive definite by that
spanning and positivity. The scaled target \(ty\) is generic for
this argument since the unscaled invariant values \(u_j,z\) are
independent. With the fixed trace factor included, a general such
target has at least \(l\) distinct simple inverses for the leading
map, from the free action of \(\mu_l\) by the primitive \(v\).
After substituting \(v(t^{-1/l})\) times a torus unit and multiplying
the outputs by \(t\), implicit lifting gives actual inverses of
order \(-v/l\). This can be done over a henselian extension inside
a valued algebraic closure with the prescribed extended valuation.
All solutions of the inverse problem are represented in the marked
splitting field. Taking effective points has already removed central
translations. Twisted pairs do not identify two lifts with this
same nonzero oriented vector. Thus its label set has size
\(k_*\ge l\), even in the paired case.

The \(W^+\)-orbit of this label is its full Weyl orbit, since its
stabilizer contains simple reflections. Even the orbit of its
unoriented line spans the irreducible reflection space, so there
are at least three different such labels. This proves the size
inequality. Choose an even marking element taking one label to
a different one.

By (2), every conjugate of \(H\) has a packet permutation taking
the first fixed set of size \(k_*\) to the second. Conjugate by
the independent full packet permutations in the original group.
It follows that the projection of \(H\) to this factor can take
any \(k_*\)-set to any disjoint \(k_*\)-set. Therefore it is
transitive on all \(k_*\)-sets. For example two sets differing in
one letter have a common disjoint set since \(2k_*<p\).

In particular this projection is transitive on both three-sets
and four-sets. For a short elementary check let \(U\) be the
inclusion operator sending a basis subset to the sum of all
one-element extensions. With \(D'=U^t\) on successive levels,
\[
              D'U-UD'=(p-2j)I
\]
on \(j\)-sets by direct counting. Thus \(U\) is injective over the
reals below the middle. Comparing dimensions of invariant spaces
gives the assertion. There is no need here to classify
highly transitive permutation groups.

## 4. Coset tests for permutations and translations

Consider any intermediate quotient still contained in the fixed
field, equivalently pass to the image of \(H\) modulo a normal
subgroup of the full group. Its genus is at most \(g_0\) by
Riemann–Hurwitz. In its coset action of degree \(d'\), it is
impossible that at all 78 separate odd values for a single packet
factor inertia fixes at most half the cosets. Indeed the cycle
index (degree minus number of cycles) would be at least \(d'/4\)
at each value, giving
\[
                      2g-2\ge(78/4-2)d'>2g_0-2 .
\]
A convenient sufficient test for the forbidden small fixed
proportion is to find two conjugates of inertia with no common
fixed coset. Their fixed counts must agree.

First work modulo all internal shifts. Consider the intersection
of the image subgroup with a **pure** packet symmetric factor.
It is normalized by that subgroup and hence projected conjugation
is transitive on three-sets and on four-sets as above.

* If the intersection contains one three-cycle it contains every
  three-cycle by conjugation and inversion. Thus it contains the
  pure alternating group. The same conclusion follows from one
  double transposition. In that case every four-set supports one.
  Fix a triple and vary the fourth letter. Among four choices,
  two double transpositions have the same pair inside the triple.
  Their product is a three-cycle.
* Suppose it contains neither. Each separate odd meridian \(\tau\)
  is pure on this factor modulo shifts, with trivial marking.
  Choose a transposition \(b\) moved by conjugation under \(\tau\).
  Then \(b\tau b^{-1}\tau^{-1}\) is a three-cycle or double
  transposition in the pure factor. Thus \(\tau,b\tau b^{-1}\)
  have no common fixed coset, since every conjugate subgroup
  has the same exclusion. This gives the forbidden bound.
* Finally if the intersection is exactly alternating, each of
  the same odd meridians has no fixed coset at all.

Thus all pure packet permutations occur modulo shifts. This argument
does not use a fixed packet of inertia, nor does it assume that
only one transposition occurs.

Now consider the intersection of \(H\) with the full shift kernel.
Each nontrivial shift factor uses \(\mathbb F_2\) or \(\mathbb F_3\)
in its packet coordinates, and the kernel includes every independent
sum-zero module. If one element of the intersection is nonconstant
in a factor, subtract its conjugate by a lift in \(H\) of a pure
transposition there. One obtains a nonzero pure pair difference.
Conjugations and addition give the whole sum-zero module in that
factor, since the coefficient field is prime.

Otherwise the intersection has only constants in this factor,
and likewise for every conjugate of \(H\). For each of its separate
odd meridians \(\tau\), choose a sum-zero shift \(u\) there
with \(u-\tau u\) nonconstant. One may take \(u=e_i-e_j\) with
\(i\) moved and \(j\) outside \(\{i,\tau i,\tau^{-1}i\}\).
The difference is nonzero and supported on at most four letters.
Then \(\tau\) and its conjugate by \(u\) cannot have a common
fixed coset, again impossible. Hence every independent sum-zero
module lies in \(H\).

Work finally modulo the sum-zero modules. Only total shifts,
packet permutations and marking remain, in a direct product.
The same three-cycle argument applies literally. The separate
meridians have zero totals, as do their conjugates. Thus \(H\)
contains all pure packet permutations also in this quotient.

## 5. Finishing the low-genus test

It remains to consider subgroups of the product of the ternary
total space and \(W\). A proper projection to \(W\) already puts
the marking sign field of genus \(g_0\) in the intermediate field,
by the minimum result. Riemann–Hurwitz permits no further proper
extension of that field within the genus bound, since \(g_0\ge2\).
With full projection to \(W\), divide the total space by what
occurs with trivial marking. The induced homomorphism from \(W\)
to this ternary quotient is trivial, since reflections generate.
Hence the only remaining subfields are elementary abelian
ternary extensions.

Each nontrivial cyclic constituent is the cube root of a product
of orbit equations. If a nonminuscule orbit occurs, the separate
simple roots force at least 18 ramified points. Even eight would
give genus at least six by the cubic Riemann–Hurwitz formula.
Thus every remaining class is supported on the minuscule orbit
alone, whose equation on the line has degree one. The earlier
Kummer calculation gives precisely the criterion in the highest-line
theorem for this class to occur. This proves the asserted list.

The extension beyond genus one here relies on the sharp marking
minimum. For curves of genus above the displayed bound one cannot
simply deduce (2) from that minimum. No claim of unchanged
monodromy for such substitutions is made by this argument alone.
