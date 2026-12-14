# Arithmetic specialization for the E6 classification

## 1. The result

Fix a split simply connected E6 over a number field \(k\),
a nonempty finite list of distinct nonzero dominant integral
highest weights, and their irreducible trace-normalized maps.
Use [the group theorem](E6_ALL_CLASSIFICATION.md) on the
actual inverses. Take a smooth projective geometrically
integral curve \(Y/k\), an effective divisor \(A\) of degree
\(m>0\) with \(\mathcal O_Y(A)\) globally generated, and a
general vector \(h\) of sections, written as functions using
that divisor. We treat two spaces of paths.

* In the ordered Cartan use the torus equations. The geometric
  group on the inverse points is \(\Gamma\).
* In the Lie algebra use the actual group inverses, and also
  record their common Weyl marking. The geometric group is
  \(\Gamma\times W\). Forgetting the marking gives \(\Gamma\).

These geometric assertions hold on a nonempty Zariski open
of the given path space by the [path theorem](E6_ALL_PATH_REVIEW.md),
§§1–2. Generality in what follows means on one such open,
possibly smaller, depending on the data and the list.
Write \(k'=k(\mu_3)\) if there are triple packets, \(k'=k\)
otherwise. The full predicted arithmetic group at a parameter
with residue field \(K\) is the stated geometric group, with
one common reversal of all triples added when \(k'\) is not
contained in \(K\). The exceptional sets below need not be
effective.

Write \(p_{\min}\) for the smallest packet degree in the list.
The two degree bounds use the constants
\[
             R_{\rm ord}=(46-2116/p_{\min})/2>21,\qquad
             R_{\rm Lie}=20 .
\]
Use the corresponding \(R\) for each family.

**Theorem (project deduction).** Except at finitely many
closed parameters of degree \(d=[K:k]<Rm\), the only possible
failure of the predicted group is the loss of **one specified
ternary character** of the geometric total space. Loss means
that after adjoining the cube roots of unity the group lies
in its kernel. It occurs precisely when that character
is available and its determinant value is a cube in \(K\).
In this case the specialized group has index three, with
every other permutation allowed by that one additional
constraint in suitable origins. If the field lacks cube roots
of unity this index-three subgroup need not be normal. In
particular, for all lists the full group occurs
up to finitely many exceptions when \(d<18m\). On an ordinary
general line this includes every parameter degree through 17.

Here is the test. In the norm column rule of
[§2 of the classification](E6_ALL_CLASSIFICATION.md), is
there a linear combination of the norm classes with nonzero
order on the 27 minuscule hyperplanes and zero order modulo
three everywhere else? Equivalently, does their common column
lie **outside** the span of the other columns? Use the zero
column if absent. If so the character is available. It is
unique up to inversion. The determinant test is for
\[
  \Delta_{27}(h)=
  \begin{cases}
      \prod_{\mu\in W\omega_1}\mu(h) &\text{on the Cartan},\\
      \det(d\rho_{\omega_1}(h)) &\text{on the Lie algebra}.
  \end{cases}
\]
Only values off the fixed finite exceptional loci are used.
The same conclusions over any fixed finite extension follow
by the same proof. One may also test over the compositum of
\(K\) with a prescribed finite extension, using cubeness
there. Under constant extension degrees of parameters can
only decrease.

**The first degree allowing infinitely many exceptions is \(18m\)
across these families.** At this degree the two families differ. Assume the character is available.

1. On an ordered path there are infinitely many failures in
   this degree, over the original ground field.
2. On a general Lie path there are infinitely many failures
   of relative degree \([E(y):E]=18m\) over some fixed
   finite extension \(E/k\) if and only if there is a geometric
   identity of sections
   \[
        \Delta_{27}(h)=s^3+bc,\qquad
        s,b\in H^0(Y,\mathcal O_Y(9A)),\quad b\ne0,\qquad
        c\in H^0(Y,\mathcal O_Y(18A)).
   \]
   Here the determinant is viewed in degree \(27A\), using
   the vector of sections before division by its pole frame.
   This test always passes on a rational base. It fails for
   the complete hyperplane system on any smooth plane curve
   of degree greater than 27.

For example use the single irreducible representation of
ordinary Dynkin labels \((50,2,5,2,2,2)\). The
[height calculation](E6_HEIGHT_RULE.md) and
[one-orbit theorem](STRETCH_UNIFORM_CONGRUENCE.md) give exactly
this cubic as its total character. Indeed in the height rule
there are fifteen even entries. The two tests have
\((a,H,d)=(93,85,51),(60,52,0)\), giving \(1,0\)
respectively. On a smooth plane curve
of degree 28 with the hyperplane system, the first degree
to test for infinitely many exceptions is 504. There are infinitely many such losses on the
ordered path and at most finitely many on the general Lie
path, even after each fixed extension. Both paths have the
same full geometric group on inverse points.

## 2. Checking all subgroups

Work first over constants containing \(k'\). Use smooth complete
models of the coset covers. A drop of the group gives a point on
a proper coset cover with the same residue field as the parameter.
The converse holds off the deleted finite set by the stabilizer
description of specialization. Passing to intermediate covers
preserves equality of fields. This argument is for a fixed path,
with only finitely many subgroups and degrees to check.

For an intransitive projection on some packet set, pass to the
cover of unordered subsets.

* On ordered paths use the [pencil transfer](E6_ALL_PATH_PENCILS.md),
  §§2–3. Its input is the [line gonality bound](E6_ALL_PENCILS_REVIEW.md)
  of 46. The ruled surface transfers it to the bound
  \(m(46-2116/n)\) for a pencil with distinct projections, where
  \(n\ge p_{\min}\) is the subset degree. Infinitely many
  exceptions would give such a pencil of degree at most \(2d\).
* On Lie paths use the [skew Hessian proof](E6_ALL_SKEW.md)
  with its [independent Hessian argument](E6_ALL_HESSIAN.md).
  Its differential inclusion with twist \(21A\) and a separating
  function of pole divisor bounded by the pullback of \(A\)
  give finiteness in \(d<20m\) by
  [interpolation](E6_ALL_INTERPOLATION.md), §§2–3.

Suppose all packet projections are transitive. If some independent
alternating and sum-zero subgroup is missing, the coset estimate
of [the transitive comparison](E6_ALL_INTERPOLATION.md), §4,
and [the sign bound](E6_ALL_SHARP_AUDIT.md) give ramification
divided by degree at least \(6480m/6=1080m\). On Lie paths one
may count the same divisors, since the nonconical sign divisors
are invariant, and a general point is off the marking
discriminant. The [ramification criterion of Song–Tucker,
Proposition 2.3](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf#page=6)
as used in that comparison suffices whenever this ratio exceeds
\(2d\). This excludes the stated losses outside a finite set.

On Lie paths, a proper projection to the Weyl group is excluded
in \(d<20m\) by [the marking argument](E6_ALL_MARKING.md),
§§1–9, together with the sign argument in §3 below.
Thus in the remaining quotient the subgroup projects onto
the whole marking. The other factors are the elementary abelian
packet signs and the ternary total space. Taking commutators
puts the derived Weyl group in the subgroup. We may therefore
work in an abelian quotient. This step includes correlations
between the marking sign and packet signs.

A binary character vanishing on the subgroup would now need
a nonempty product of packet signs. Its possible twist by the
marking sign leaves at least \(6480m\) nonconical crossings.
A ternary character using any orbit other than the minuscule
one has at least \(216m\) crossings by the
[orbit estimate](HIGHEST_LINE_PULLBACK.md), §2. In each case
the prime cover is totally ramified at those points. This is
again sufficient by the strict ramification criterion. The
remaining ternary characters form a space of dimension at
most one by the column test. This proves the group assertion
up to the one cubic. In particular **no additional loss** can
persist on its exceptional parameters in the indicated range.

For an independent check of the estimates with large margins,
one can dispense with the strict ramification criterion in the
transitive comparisons just made. Infinitely many same-field
primes of degree \(d\) would supply a pencil of degree \(b\le2d\)
with distinct general projections by the [two-divisor argument](E6_ALL_PATH_PENCILS.md),
§3. The resulting map to \(Y\times\mathbb P^1\) is birational
onto its image since projection separates the points of a
general pencil fiber. If the cover has degree \(n\), adjunction
on the product then gives \(g(X)\le n g(Y)+(n-1)(b-1)\).
Riemann–Hurwitz implies total ramification at most
\(2b(n-1)<4dn\). Even the smallest ratio for the three
large-margin exclusions, \(2\cdot216m/3=144m\) for the other
cubic supports, exceeds \(4d\). This shortcut alone does
not give the estimates on pure markings.

## 3. A second argument for the marking sign

In fact the marking sign alone has only finitely many
same-field exceptions in \(d<35m\) on an arbitrary general
Lie path. We give the extension because applying the strict
ramification criterion alone would stop at \(18m\).
For the endpoint \(18m\) and a stronger estimate on rational
bases see also [the independent marking proof](E6_ALL_MARKING.md),
§§10–12.

The cover \(f:X\to Y\) has equation \(w^2=\Delta(h)\)
where \(\Delta\) is the homogeneous degree-72 Lie
discriminant, with \(w\) in \(36A\). The simple branch
and general pole assertions are as in the marking proof.
In the rational frame \(U=1/w\) gives the trace-zero
inclusion
\[
                 U f^*: f^*\omega_Y(36A)\simeq\omega_X .
\]
The ambient double cover is dominated by the group times
a Cartan by conjugation and the product of positive roots.
It consequently has no nonconstant rational map to an
abelian variety, since the big cell is rational.

Here are the precise changes to the [cubic argument](E6_ALL_PATH_PENCILS.md),
§6. Canonical evaluations on a prime with distinct projections
are independent by duality since \(d<36m\). If the assertion
failed densely, the [bounded translate argument](E6_ALL_VARIATION.md),
§2, would give a dominant family of positive-dimensional
subvarieties \(T\) of the Jacobian that are abelian, with
a translate in the degree-\(d\) Abel image. The general
divisor in this family has distinct projections and no fixed
point. The restrictions to \(\operatorname{Lie}T\) of the
displayed differentials separate tangents by independent
evaluations. In the varying case the same symmetric
Kodaira–Spencer pencil in §5 of that proof gives a nonzero
tangent whose functional on \(H^0(\omega_Y(36A))\) is supported
on a fixed degree-\(m\) divisor. The evaluation-preserving
variations lift by keeping the base point and \(w\) fixed
in a regular frame. The moving projected support and the
fixed one are disjoint generically, of combined degree less
than \(36m\). This forces zero by duality.

In the constant case take the dual map \(g:X\to T^\vee\).
For an invariant differential \(\beta\), the contraction
\(W_0=\beta(V_y g)\) with an evaluation-preserving variation
is a section of \(f^*\mathcal O_Y(A)\). Then
\(\operatorname{Tr}(UW_0)=0\) by tracing the differential
inclusion with twist lowered to \(35A\). Thus the two
values of \(W_0\) agree. The centered map
\(2g-\sum_{f}g\) descends to the product of the ambient
double cover with \(Y\), by geometric integrality of the
generic evaluation fibers after coefficient change as in
[the variation proof](E6_ALL_VARIATION.md), §4.
The ambient rational domination makes it factor through \(Y\).
Hence \(2g\) factors through \(Y\) on the general path,
contrary to separation on \(T\) by the trace-zero forms.
This disposes of the sign and completes §2.

## 4. The remaining cubic and the ground field

The [norm computation over the ground field](E6_ALL_ARITHMETIC.md),
§2, identifies the pure minuscule Kummer class up to inversion
with \(\Delta_{27}\) itself. Indeed choose oriented equations
by Weyl transport. On each orbit the sum of the integral
order vectors is zero by Weyl symmetry. Thus rescaling the
orbit equations together contributes no scalar to the norm.
On the quotient the minuscule product is invariant, and any
ambiguity trivialized on the marking would be a ternary
character of the Weyl group, which is generated by involutions.
The Lie version follows by restriction to the Cartan. Clearing
the common denominator of a path contributes a 27th power.

Apply [the residual divisor proof](E6_ALL_PATH_PENCILS.md),
§§5–7, in both cases. The cover \(z^3=\Delta_{27}(h)\)
has only finitely many points of unchanged field in degrees
strictly below \(18m\). For a rational base a separate
[triple-twist proof](E6_ALL_CUBIC.md) gives the same range.
The [criterion at equality](E6_ALL_LIE_REVIEW.md), §5,
gives exactly the section identity in §1. Its sufficiency
uses the degree-\(18m\) pencil and Hilbert irreducibility
after a single fixed extension. For ordered paths the
[nine-factor pencil](E6_ALL_CUBIC.md), §6, works over \(k\).
For the stated failure on high-degree plane curves apply the
[plane obstruction](E6_ALL_PLANE.md), with its
[duality and differential review](E6_ALL_PLANE_REVIEW.md)
and [separate rank calculation](E6_ALL_PLANE_AUDIT.md).

Finally adjoining \(\mu_3\) never increases the degree of a
parameter over the extended constants. A cube test for an
element of \(K\) is unchanged over this extension of degree
at most two. If the group over \(K(\mu_3)\) is maximal
subject to the surviving totals, the arithmetic group over
\(K\) has precisely the extra common reversal when required.
Indeed any representative of that coset negates cyclic
coordinates up to shifts and packet permutations. Changing
origins kills its shift totals since two is invertible modulo
three. The remaining shifts and permutations can be removed
inside the established subgroup. This proves the assertion
also when the surviving subgroup has index three.

The arithmetic inputs include Mordell–Lang, Hilbert
irreducibility and Song–Tucker. The new group comparison,
geometric estimates and endpoint distinction are project
deductions. We have not found an effective list of excluded
parameters or an optimal range above \(18m\) for lists
without this cubic.
