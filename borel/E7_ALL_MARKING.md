# Weyl returns on all E7 torus covers

## 1. Statement

Take the geometric [isogeny problem](E7_ALL_ISOGENIES.md)
with every \(N'\) Weyl stable. On each twisted entry use
\(N=Q^\vee\) and write \(c=\omega_7^\vee\). Choose \(z'\)
by the vector \(c\) modulo the period lattice \(N'\), using
exponentials with factor \(2\pi i\). Its projection to \(T_P\)
is \(z\). Define
\[
   \alpha_w(a)=wa,\qquad
   \alpha_w(j)=\kappa_w j,\qquad
   \kappa_w=wc-c\pmod {N'} .
\]
Omit \(j\) on central entries. These are automorphisms of the
regular deck groups in each packet. The formula is just the
conjugation of deck operations by Weyl transport.

**Theorem (project deduction).** On the simultaneous Weyl
quotient, one can choose origins so that the full group is the
ordered group extended by just the common diagonal image
\((\alpha_{i,w})_i\), acting on packet labels and fixing origins.
The intersection is trivial since a diagonal automorphism fixing
origins and commuting with all left deck translations is the
identity. With the marking itself recorded retain all of \(W\)
in the semidirect product. The quotient statement also holds
over the Lie target by pullback. For full logarithms the same
description holds with \(N'=0\). The choice of origins matters
in this description.

## 2. What must be shown

An unmarked loop induces a Weyl return \(w\) after continuation
on the ordered base, in the convention that its action on deck
labels is \(\alpha_w\). The total central translations vanish
if the central lifts are chosen with product one. The flip
parity in each twisted entry is zero by the
[original theorem](E7_ALL_CLASSIFICATION.md), irrespective
of any further lifts. The remaining possible discrepancy from
the asserted group is the twisted translation total modulo
the ordered space \(B\).

It suffices to control this total on the full double power
covers of the twisted entries. The translation total at any
level is tested in \(N/(2N+N')\). Choose origins compatibly,
for instance via logarithms. The same path then gives the
same total in that quotient. For a loop \(g\) write \(b(g)\)
for the vector of totals on the double covers, before reducing
modulo \(B\). Its values lie in copies of \(U=Q^\vee/2Q^\vee\).
For Weyl return \(w\), composition gives the crossed sum law
with linear part \(w\), since the \(\kappa_w\) correction
multiplies the total of flips, which vanishes. In particular
the class in \(\prod U/B\) is well-defined on \(W\).
Changing origins by shifts with translation sum \(a\) and
flip sum \(\delta\) in one entry changes that entry by
\[
                         (w-1)a+\delta\kappa_w .
 \tag{1}
\]
Here \(\delta\) may be one. Choosing origins is not required
to be a monodromy element.

## 3. A reflection half-turn

Let \(s=s_\alpha\). Around a general point of its reflection
hyperplane take a transverse half-turn followed by \(s\).
We show, on each twisted double cover, that the translation
total of this lift in \(U\) belongs to \(\langle\alpha^\vee\rangle\).
In this paragraph we calculate modulo that line. Reflection
acts trivially on the quotient and \(\kappa_s\) vanishes
there. Thus the individual packet cycles can be used directly,
with origins chosen to suit the disk by (1).

Write \(T_\alpha\) for the coroot torus and \(T_0=T_P/T_\alpha\).
Each inverse has a limit \(a\) on \(T_0\), since an escaping
order vector over the reflection wall is parallel to
\(\alpha^\vee\) by [the residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Reflection does not change this limit. Denote projection by
a bar. The same assertion holds for every square root on
the double cover, now with angular limit \(b\) satisfying
\(b^2=a\). The projected two-torsion is exactly
\(U/\langle\alpha^\vee\rangle\) since the coroot is primitive.

Traverse one packet cycle until its starting packet returns.
If there is no flip, the projected translation is zero by the
unchanged angular limit of the chosen square root. For a flip
one needs \(a^2=\bar z\). This gives a finite set of constant
labels, the same for both members of the limiting pair. The
projected translation in this case is
\[
                          b^2/\bar z'=a/\bar z' .
\]
In fact a return with shift \(d j\) gives limit
\(d\bar z'/b\), which must equal \(b\).
We have \(\bar z\ne1\), since some root pairs to one with
\(\alpha^\vee\) and the coroot torus meets the center trivially.

The perpendicular \(D_6\) Weyl group preserves the multiplicity
of each label among flip cycles, in the sense of invariance
under its action on the set of labels. To see this, work over
the algebraic closure of the generic tangential field, with a
formal transverse parameter. Each perpendicular Weyl element
acts on the tangential parameters and on the source, fixes
the transverse parameter and commutes with \(s\).
Use an extension of the corresponding field automorphism
fixing complex constants and the chosen fractional parameter
powers. Thus it commutes with the half-turn on Puiseux series.
The comparison preserves cycles, flip returns and their lengths.

In the even signed permutations of six letters take the
2-group generated by all even sign changes and three disjoint
transpositions of the letters. It contains \(-1\) in its
commutator subgroup: a flip of the two positions in one
transposition is the commutator of that transposition with a
sign change at its first position and a third position.
Multiply the three commutators. On \(T_0\) this \(-1\)
is inversion, and it has no fixed point among the labels
\(a^2=\bar z\). An orbit of size one or two would have
commutator subgroup acting trivially. Hence each orbit
has size divisible by four. Within it \(a,a^{-1}\) contribute
together \(\bar z^{-1}\) in multiplicative notation. There
are evenly many pairs and constant multiplicity, so the
whole projected total is zero. This also allows simultaneous
escaping and finite branches and arbitrary lengths of cycles.

Transport the small loop to a common base point along an ordered
path. Its change in total is in the coroot line, by (1) applied
to the two choices of origins. This proves the assertion
for one chosen loop over each simple reflection.

## 4. Simultaneous choice of origins

Write the seven totals in a fixed entry as
\(b(g_i)=r_i\alpha_i^\vee\). By (1) their coefficient vector
changes by \(Ca+\delta e_7\bmod2\) in the simple coroot basis.
This matrix has rank seven: \(C\bmod2\) has kernel
\((0,1,0,0,1,0,1)\), pairing to one with \(e_7\).
We can therefore kill all these totals simultaneously in
each entry. No relation is required between choices of origins
in distinct entries. These choices can be lifted to a common
logarithmic labeling. The ordered theorem now removes the
permutations and internal shifts from the seven chosen loops,
leaving the stated automorphisms alone. They generate the entire
Weyl image. The ordered subgroup is the kernel over a retained
marking, proving the theorem.

An unmarked inverse on a group comes from such a torus cover
only for the corresponding group lattices. More generally the
finite set on the Lie open means the pullback of the indicated
quotient cover. Connectedness over the generic conjugacy
orbit is handled as in [the classification](E7_ALL_CLASSIFICATION.md).
