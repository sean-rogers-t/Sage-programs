# The second marking genus and a longer range for base change

Use the [highest invariant line](HIGHEST_LINE_PULLBACK.md)
over complex constants, with a general initial choice of lower
invariants. Keep a finite list of distinct strictly dominant
weights and the independent Weyl marking. The statement about
markings alone does not require any chosen weights.

## Conclusions

Write \(g_0\) for the genus of the marking sign field. Among all
**other** intermediate fields of the Weyl marking cover, excluding
the base, the minimum genus \(g_1\) and the equality cases are

| Type | \(g_0\) | \(g_1\) | Equality subgroup up to conjugation | Index |
|---|---:|---:|---|---:|
| E6 | 2 | 4 | stabilizer of a minuscule line | 27 |
| E7 | 3 | 6 | stabilizer of a minuscule line | 28 |
| E8 | 3 | 49 | stabilizer of a root line | 120 |

Here the equality case concerns the **line**, allowing reversal
of the vector. In E6 the two opposite minuscule orbits therefore
give the same possibility. This note proves the minimum and equality
test for subgroups containing a reflection. The
[reflection-free argument](WEYL_SECOND_ZERO.md) treats the others.
See also the [first minimum and notation](WEYL_LINE_GENUS.md).

For the **full joint splitting field** there are two consequences.

1. Through genus \(g_1\) inclusive, the entire list of intermediate
   fields consists of the base, the marking sign field, the conjugates
   of the equality field in the table, and, in E6 if available,
   the minuscule cubic of the highest-line theorem.
2. More generally, throughout
   \[
           g<r\,g_1
             \quad\text{(respectively }24,\ 42,\ 392\text{)},
   \]
   **only the joint marking and total field can have subfields
   of that genus.** Here \(r\) is rank. This last field has group
   \(W\times B^{\rm rot}\), with the elementary ternary factor
   trivial outside E6. In particular no further packet permutation
   or internal shift restriction occurs under any base change by
   a curve in this range.

As usual take smooth projective genera. For the base-change
interpretation intersect the base-changing field with the joint
splitting field. That intersection has genus at most the genus
of the new curve by Riemann–Hurwitz. Take its fixing subgroup for
the retained action, since the original field is Galois. Thus the
bound in 2 removes the need to test any of the far larger packet
actions, even when there is loss on the marking. The bound in 2
is sufficient. Sharpness of its upper endpoint is not claimed.

The arguments are project deductions. We use the
[previous pullback proof and its review](HIGHEST_LINE_PULLBACK_AUDIT.md),
including the deformation over a valued field and its genericity
conditions. See [the exact tests](tools/check_weyl_second_genus.py).

## 1. A bound for normalizers of reflection subsystems

For \(H<W\) containing a reflection, let \(\Psi\ne\varnothing\)
be its subsystem of reflecting roots. Use notation \(d,m,h,\kappa\)
of the first minimum proof, so
\[
      2g-2=d(r-2-m/h)/2-\kappa,\qquad
      \frac{2g-2}d\ge
       \frac{r-4-m/h}{2}+\delta p(1-p),\qquad p=m/(rh).
\]
Here \(\delta=9/10,7/8,6/7\) respectively. The root-line action
proved \(d\ge16,28,36\) respectively. We can also use
\[
         d\ \ge\
         \frac{|W|}{|\operatorname{Aut}\Psi|\, M_{r-b}},
                  \qquad b=\operatorname{rank}\Psi .
\]
Indeed \(H\) preserves \(\Psi\). The pointwise kernel fixes a
general vector of its span and is contained in the parabolic of
roots perpendicular to the span. Use for \(M_j\) the largest Weyl
group order in simply laced systems of rank at most \(j\). Through
rank seven these are \(1,2,6,24,192,1920,51840,2903040\) starting
at rank zero. Here \(|W|\) for the three ambient types is
\(51840,2903040,696729600\). The automorphism bound uses component
Weyl orders times diagram orders, including permuting equal components.

Apply these two index bounds to the displayed inequality. The only
systems still allowing \(g\le g_1\) are

| Type | Subsystems still to check |
|---|---|
| E6 | \(A_1 D_4,\ A_1 A_5,\ A_2 D_4,\ D_4,\ A_5,\ D_5\) |
| E7 | \(A_1 D_6,\ A_7,\ D_6,\ E_6\) |
| E8 | \(A_1 E_7,\ D_8,\ E_7\) |

This is a small integer calculation. Enumerate all products with
rank at most \(r\), applying just the determinant square-index test
in full rank and omitting the entire ambient system, exactly as
in the first minimum proof. The checker performs the enumeration,
rounding the second index bound up and testing the two inequalities
when the lower bound on \((2g-2)/d\) is positive. A negative lower
bound never excludes a case.

### E6

\(A_1D_4\) cannot occur. Moving a generic vector perpendicular
to that rank-five span to the dominant chamber puts the subsystem
inside a rank-five standard parabolic. The latter determinants
are \(4,6,10,18\). None gives square index for determinant eight.
This also excludes \(A_2D_4\) by containment. For \(D_4\) alone
there is therefore no perpendicular root. We can take the pointwise
bound one, giving \(d\ge51840/1152=45\), which suffices already
in the graph inequality.

For \(A_1 A_5\) or \(A_5\) use the preserved line perpendicular
to \(A_5\). Then \(\kappa/d\le2/9\) by the line estimate of the
first minimum proof. Since \(m\le32\) and \(d\ge16\) this gives
\(2g-2>6\).

For \(D_5\) the field contains the minuscule line field, by the
same first minimum proof, and that field has genus four. Any proper
extension has strictly larger genus.

### E7

For \(D_6\) with or without \(A_1\), use the perpendicular line.
The bound \(\kappa/d\le5/21\) was proved for any preserved line.
Use \(m\le62,\ d\ge28\). For \(A_7\), \(c\) has no fixed coset
since it cannot preserve such a full-rank system. Its automorphisms
lie in \(S_8\times\{\pm1\}\), with no element of order 18. Thus
\(\kappa/d\le1/2\), and \(m=56,\ d\ge28\) suffice.

For \(E_6\) the perpendicular is a minuscule line. Indeed the
rank-six parabolic fixing a vector on it contains \(E_6\), so by
the diagram it is exactly \(E_6\), obtained by omitting node 7.
Negation occurs since \(c^9=-I\). On the 28 lines a reflection
fixes 16 and the Coxeter cycles have lengths \(1,9,9,9\),
giving genus six. The cycle counts are checked directly by
successive simple reflections on the orbit of \(\omega_7\) up to
sign. Hence only the full line stabilizer can attain equality here.

### E8

For \(D_8\), \(d\ge135\), since \(|H|\) divides
\(\gcd(2^8 8!,|W|)=|W|/135\). Neither \(c\) nor \(c^2\)
can preserve that full-rank subsystem. Its automorphisms are
signed permutation matrices in its vector frame. Neither matrix
can have all eigenvalues primitive of order 30 or 15 respectively.
Each signed cycle of length \(l\le8\) gives **all** roots of
\(X^l=1\) or \(X^l=-1\), with \(2l\) never divisible by 15.
Hence \(\kappa/d\le1/3\). With \(m=112\) this gives \(g>49\).

In the other cases the preserved perpendicular to \(E_7\) is a
root line. Indeed it is the fundamental direction for the unique
rank-seven parabolic of type \(E_7\), the direction of the highest
root. A reflection fixes 64 of the 120 lines. The Coxeter cycles
all have length 15 by its primitive spectrum. Thus the line field
has genus 49 and any larger field has greater genus.

These three equality calculations are independently replayed
on the actual line permutations in the checker.

## 2. Counting residue fields over the scaling

Use the simultaneous splitting group \(\mathcal G\) including the
marking, and a subgroup \(H\le\mathcal G\) with intermediate genus
\(g\). As in the pullback review, pass to the geometric generic lower
invariants, embed them by \(a_j=u_j t^{-j}\) with independent
\(u_j\), set \(s=z t^{-h}\), and extend the Gauss valuation in \(z\).
Let \(D\) be the decomposition group. The marking field on reduction
is a full copy of the general marking field. As proved there, at the
coset \(bH\) the residue field of the intermediate contains the
marking quotient by
\[
                    \pi_W(D\cap bHb^{-1}).
\]
Different \(D\)-orbits on \(\mathcal G/H\) give **distinct**
valuations on the intermediate field. This is the decomposition
group description of extensions of a valuation, or follows by
Galois conjugacy above any fixed restriction.

Call an orbit bad if this projection does not contain \(W^+\),
the marking sign kernel. Its residue genus is at least \(g_1\)
by the two marking results. More precisely
\[
                  (\text{number of bad orbits})\,g_1\le g.         \tag{3}
\]
Here the sum version of the genus argument matters. To verify it,
descend the curve to a finite extension of the original discrete
Laurent field. Include simultaneously lifts of generators of all
the needed residue subfields, and enough elements of the intermediate
function field to distinguish all these valuations on restriction.
Only finitely many data occur, with coefficients in the algebraic
closure of the Laurent field. Enlarge the finite extension further
for semistable reduction. As in the
[review](HIGHEST_LINE_PULLBACK_AUDIT.md), on a regular semistable
model resolve the rational map \(z\) by point blowups. Each center
must be a component generic point by the transcendental residue
of \(z\). These component generic points are **distinct**, since
each local discrete valuation ring determines its valuation.
The sum of the genera of all component normalizations is at most
\(g\) by the nodal arithmetic genus formula, unchanged by adding
rational exceptional components and taking proper transforms.
This proves (3) by Riemann–Hurwitz. It suffices to use the finitely
generated subfields in residue just specified.

## 3. Why losing packet homogeneity would cost at least \(r\) bad orbits

Fix one representation in the list and its packet set \(P\). As in
the pullback review, color the packets by their vector of effective
orders, up to overall negation in a twisted pair. The decomposition
group permutes the colors via the Weyl marking. For **each** of the
\(r\) fundamental directions there is an orbit of nonempty colors,
from the corresponding facet of the strict weight polytope. These
\(r\) color orbits are distinct. In E6 we keep the orientation.
In types with sign identification, minus identity already belongs
to the Weyl group. Distinct fundamental dominant rays therefore
stay distinct. Using the sign convention for orders may simultaneously
negate all the rays, which does not affect the assertion.

Let \(U_i\subseteq P\) be the union of all colors in the \(i\)-th
such orbit. These are pairwise disjoint and \(D\)-invariant. Each
is a union of at least three equal-sized parts, of size \(k_i\ge8\)
each. Indeed the orbit of the direction spans the reflection
representation, and positivity and the primitive facet lift give
the size bound in the pullback review. Moreover \(W^+\) is still
transitive on each color orbit since a facet stabilizer contains
a reflection.

Suppose now that the projection of \(H\) is **not** transitive on
four-element subsets of \(P\). Color those subsets by a binary
function \(f\) indicating membership in one such proper orbit.
For a set \(T\) let \(M(T)\) count the four-subsets of color one
in \(T\). Choose two adjacent four-subsets with different colors
and let \(R\) be their five-element union. Such neighbors exist
by the connectivity of changing one letter at a time.

Use arbitrary assignments of pairwise disjoint subsets
\(T_i=b^{-1}U_i\) of the prescribed sizes, possible by full packet
permutations in \(\mathcal G\). The count vector
\[
                          (M(T_i))_{i=1}^r                        \tag{4}
\]
depends only on the double coset \(DbH\), since \(D\) preserves each
\(U_i\) and \(H\) preserves \(f\).

**Every assignment containing \(R\) inside one \(T_i\) gives a
vector (4) attained on a bad double coset.** Otherwise vary \(b\)
by arbitrary internal rearrangements within this \(T_i\) while
keeping all the \(T_j\) fixed. Every resulting double coset would
be good. Fix an even Weyl element sending one color inside \(U_i\)
to a different one in that orbit. Goodness lifts it in
\(D\cap bHb^{-1}\). Hence elements of \(H\) preserving \(T_i\)
can carry any \(k_i\)-subset of it to any other disjoint one.
The connectedness and subset incidence arguments in the pullback
review imply transitivity on four-subsets **inside \(T_i\)**.
This contradicts the two colors in \(R\).

There must now be at least \(r\) different vectors (4) on bad double
cosets. To prove it, suppose there are fewer. Their differences have
a common annihilator of dimension at least two. Pick in it a nonzero
vector \(w\) with \(w_l=0\) and take \(j\) with \(w_j\ne0\).
Choose a third index \(i\) and put \(R\) inside \(T_i\). Redistribute
the letters of \(T_j\cup T_l\) between those two sets in every
possible way, preserving sizes. Since (4) has constant pairing
with \(w\), the count \(M(T_j)\) is constant throughout.
Here \(|T_j|\le|T_l|\) may be arranged by choosing \(l\) of largest
size **before** picking \(w\). Real subset incidence from level four
to level \(|T_j|\) inside \(T_j\cup T_l\) is then injective.
Indeed this is successive inclusion up to constant, injective
through the middle as in the pullback review. Since constant input
already gives a nonzero constant output, \(f\) is constant on all
four-subsets of this union.

But that union could have been chosen arbitrarily of its prescribed
size outside \(R\). Hence \(f\) is constant on all four-subsets
disjoint from \(R\), by including any two in such a union. Now put
\(R\) in each \(T_i\) in turn. This gives \(r\) different vectors
on bad double cosets, since the distinguished entry alone is
strictly between zero and its maximum. This contradiction proves
the count.

By (3), if \(g<r g_1\) then every packet projection of \(H\) is
therefore transitive on four-subsets, and also on three-subsets
by incidence.

## 4. Applying the separate branch values

The three-cycle and shift tests of
[the pullback review](HIGHEST_LINE_PULLBACK_AUDIT.md) now apply,
with a numerical change because of the larger genus bound.

### A stronger branch count

Use the cylinder in §1 of the highest-line argument, with the
notation \(a_i,A,q,L\) there. We claim that its **reduced** equation
has degree in direction \(L\) exactly
\[
 q\left((k-1)A+\sum_I (|I|-1)(A-A_I)\right)
                 \ \ge\ q\big(A+(r-2)\min_i a_i\big).           \tag{5}
\]
Group the indices into \(k\ge2\) clusters \(I\) of equal \(L_i/a_i\),
and set \(A_I=\sum_{i\in I}a_i\). The inequality follows using
\(A-A_I\ge\min_i a_i\), and \(A\ge\min_i a_i\) on the excess
\(k-2\) copies of \(A\).

Write \(X_i=w a_i-u_i\). A polynomial for the cylinder is the
product of \(\prod_i X_i^{q a_i}-1\) over all \(r-1\) roots \(w\)
of the cleared equation
\[
                        \sum_i a_i^2/X_i=0.
\]
The leading coefficient for \(w\) is constant. A root with any
\(X_i=0\) contributes no zero. The product polynomial is nonzero
already at \(u=0\).

This equation is reduced. On every incidence component of the
cylinder the relevant \(w\)-root is simple generically, since
\(\sum_i a_i^3/X_i^2\ne0\) generically. Indeed each component of
the unit solutions in \(X\) dominates the projective reciprocal
hyperplane by its dimension and the finite scaling choices.
On that hyperplane nonvanishing follows already over the reals.
At a simple root the derivative of the corresponding product
constraint in \(u\) is proportional with nonzero scalar to
\((a_i/X_i)\), since its \(w\)-derivative vanishes. Two such roots
giving a general point of any cylinder component must therefore
have proportional \(X\), hence the same \(w\) since \(u\) is
nonradial there. These generic statements are valid downstairs
because the incidence projection is finite and all components
map to hypersurfaces. The one vanishing factor is thus simple
and unique at the general point.

Now put \(u=tL+B\) with generic \(B\) and take \(t\) large. There
are \(k-1\) roots with \(w/t\) limiting away from the poles, counted
with multiplicity. Indeed rescale the cleared equation, combine
the coincident limiting fractions, and use nonzero residues and
nonzero sum. Each gives growth degree \(qA\). For each cluster
there are \(|I|-1\) further roots with \(w-t L_i/a_i\) bounded,
\(i\in I\). Their limits solve the reciprocal equation using just
that cluster and \(B\), away from its individual poles. This follows
by shifting \(w\) as indicated and dividing out the large offsets
from the other clusters. Again use nonzero residues and count with
multiplicity. These roots account for the rest of the degree and
each contributes growth \(q(A-A_I)\). This gives (5).

As in the highest-line proof, (5) bounds from below the number
\(b\) of separate odd branch values per factor on the general
line. In particular \(b\ge110,\, b\ge200,\, b\ge794\) respectively.
For the first and last use the Weyl-vector heights 78 and 620 and
the least simple-root coefficients 8 and 29. The E7 height alone
is \(399/2\).

### Using the bound

Suppose the intermediate field is not already in the marking and
total field. Write \(d'\ge2\) for its degree. If \(d'\ge24\), use
the review's incompatible conjugate tests, measuring fixed proportions
on the **original cosets** throughout. An upper bound on fixed
proportions in a quotient also bounds them upstairs, by equal fibers.
If the pure symmetric group is missing modulo shifts, or an independent
sum-zero module is missing, or the pure symmetric group is missing
after factoring out the sum-zero modules, one of these tests applies.
The separate odd meridians for some factor have fixed proportion at
most one half. Hence
\[
                      2g-2\ \ge\ 24 (b/4-2)>2r g_1-2.
\]

In smaller degree the simple pure alternating group of each factor
must be killed by the coset action by order, since every packet
count is at least 24. Commuting with the shift modules then kills
all independent sum-zero shifts. For instance commute a three-cycle
sending letter \(i\) to \(j\) with \(e_i-e_l\) at a fixed letter
\(l\), to get \(e_j-e_i\). Our intermediate therefore lies in
the field of signs, marking and totals. That field has direct
product group
\(\{\pm1\}^{\text{list}}\times W\times B^{\rm rot}\).
Since the fixing subgroup misses some pure sign, every separate
odd meridian for that entry acts without fixed cosets. Now
\(2g-2\ge (b/2-2)d'\ge b-4>2r g_1-2\).
This is where the stronger branch count is useful.
Together with §3 this proves assertion 2.

## 5. Through the second minimum

In the range where the preceding tests leave only marking and totals,
a proper marking projection puts a marking quotient in the intermediate
field. Through genus \(g_1\) this is either the sign field or one of
the equality cases. By Riemann–Hurwitz none of the equality cases
allows any further extension within this bound.

Only E6 has additional total factors. With full projection to the
marking, the lack of a ternary character on \(W\) leaves just the
Kummer subfield test, as in the review. Every cubic with nonminuscule
support has genus at least 16. Hence through genus four the only
possible nontrivial class alone is the minuscule one.

If the marking projection is the sign kernel \(W^+\) in E6,
there is still no ternary correlation. Indeed \(W^+\) is generated
by products of pairs of simple reflections. For nonadjacent nodes
these products are involutions. For adjacent nodes choose a common
nonneighbor in the E6 diagram and factor through that node into
two such products. Hence the image subgroup splits as \(W^+\)
times a subspace of the total group, by the induced map after
dividing out the attained pure totals. Only adjoining the minuscule
cubic to the marking sign field could still be relevant. But this
degree-three extension of a genus-two field ramifies, since the
linear minuscule zero retains order prime to three on a quadratic
cover. Its genus is therefore greater than four.

This proves the complete list through \(g_1\).
