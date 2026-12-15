# The E8 longer string with two active frontiers

This is the transfer of the
[E7 path calculation](E7_ALL_PATH.md) and
[selection proof](E7_ALL_PENCILS.md) to the mixed E8 supports.
Those proofs are used with the modifications here. A single
boundary vertex for each connected free component is false in
E8. We give a coefficient argument which also handles a terminal
two-letter block beyond a free blue edge. These are project
deductions from the Weyl character formula.

**Claim.** With the [E8 vertex normalization](E8_ALL_VERTEX.md),
let \(A\) be the complementary product, with constant term one.
The restriction of \(A\) to any active edge has **no** nonreal
zero \(\zeta\) with \(\zeta^{d_i+1}=1\).
All other labels are arbitrary positive integers on the support.

## 1. Rooting and the first displacement

Write \(n_i=d_i+1,\ a=C^{-1}d\), with \(C\) the Cartan matrix.
Suppose an edge has such a zero. For this fixed \(\zeta\) a blue
active node satisfies \(\zeta^{n_j}=1\) and the other active
nodes are red. Free means having only active neighbors. The
A2 transfer in [E7 §1](E7_ALL_PATH.md) uses only the simple
face and a choice of one farthest missing letter, and so permits
transfer along any path of free blue vertices, or from one
to a blue neighbor with exactly one inactive neighbor which is
a leaf. As there, handle the nonfree starting nodes first.

With a nonfree starting node \(i\) keep its connected component
\(B\) after deleting the other active vertices. For a free one,
choose \(i\) in its free blue component next to a least-cost
frontier vertex, and take \(B=\{i\}\). The frontier costs
are \(n_j\) if red and \(n_j+1\) if blue, the latter necessarily
nonfree. Call their minimum \(h\). No preference among ties
will be needed. Put \(E=S-\{i\}\), center the exterior masses
\(y_j\) at \(j\in E\) off the residual inactive diagram, and
root the tree at \(B\). Each residual inactive component belongs
to the first active vertex which reaches it. An outgoing component
is private if only this vertex meets it. Angles on a shared
component are introduced only once.

Use \(w=f=t^{-\lambda}\chi_\lambda,\ x_i=\zeta\exp X\).
Write \(X_0=X|_{w=0}\). With exterior letters zero the retained
character has a simple zero at the edge point, so this change
is valid locally. All the assertions of E7 §§2–4 apply unchanged.
We specify their content to make explicit which argument is
being transferred.

* On the retained zero \(X_B\), each noncentral letter in \(B\)
  first appears via its path monomial with coefficient
  \((\zeta-1)/n_i\). The attachment coefficients \(C_l(m)\)
  for a shifted label \(m\) at \(l\in B\) are the three
  expansions of E7 (1). Each is nonzero for nonsingleton
  \(B\), and for \(B=\{i\}\) use
  \(C_i(m)=(\zeta^m-1)/n_i\).
* For the exterior path \(v=v_1,\ldots,v_k=j\) of active
  vertices, let \(U_j\) be the product of \(y_b^{n_b}\) and
  the characters of the \(n_b\)-fold attachment highest weights.
  On a common intervening component replace the product of two
  characters by that product minus its top summand. The first
  term involving \(j\) is \(C_l(n_v)U_j\) for a nonfree
  center or red first vertex. Its cost is the sum of the
  path labels \(n_b\).
* At a free center and blue nonfree first vertex use E7 (4).
  Raise the first exponent to \(n_v+1\) and sum the terms
  corrected at a neighboring inactive node \(u\) by
  \(-\alpha_u\) in the angular highest weight. Omit the
  subtraction on the first shared step when \(u\) also
  neighbors the next active vertex. The coefficient is
  \((1-\zeta)/n_i\) and cost increases by one.

The underlying word proof uses a tree, positive increments of
the shifted deficits in a reduced word, and the fact that a
used exterior row has at least its own shifted label in its
deficit. At budgets \(n_b+1\), an inactive correction can
only be a single earlier neighboring reflection at each such
row. The connected coefficient on the path gives the product
minus the top summand on each shared step. No assertion about
the length of the E7 diagram enters this argument.

## 2. Two possible boundary vertices

Let \(i\) be free and \(v\) a free blue neighbor in its blue
component. Let \(X_h\) be the sum at the immediate minimizing
frontier vertices next to \(i\), as above. There is at least one,
on a different arm from \(v\). We have the same formula as E7 (5):
\[
 [X_0]_{\text{first involving }j}
   =U_j\left(\frac{n_v}{n_i}X_h
    -{\bf1}_{k\ge2,\ v_2\ {\rm red},\ n_{v_2}=h}
                 \frac{\zeta^h-1}{n_i}y_v^h\right),
 \qquad s_j=h+\sum_{\rm path} n_b .
\]
The E7 simplification that \(v_2\) in the second term is free
is unnecessary. Here is the detail.

The paired alternant in the singleton retained component has
the form \(D(x,y)-x^{n_i}D(x^{-1},y')\), where \(y'_b=x y_b\)
on immediate neighbors. At minimum row budgets the logarithmic
difference for this path has multiplier \(x^{n_v}-1\).
The first term comes from differentiating that multiplier on
the moving zero. To see the remaining possibilities, use
the [first red witness argument](E7_ALL_PATH.md), §5, which
bounds the extra mass at \(v\) by at least \(h\) for a witness
on this arm. Equality of the total extra cost requires a red
second vertex at its minimum deficit \(h\). A farther witness
would increase the second deficit as well. A witness outside
the path at this step pays an additional mass and cannot tie.
In the equality case the reflections at \(v_2,v\) in time order
give deficits \(h,n_v+h\) and opposite sign to the single
\(v_2\) reflection. No previous neighboring use at \(v_2\)
is allowed, since its deficit is minimal. Acting at \(v\)
adds to the shifted label at \(v_2\) but has **no neighbor**
in any outgoing angular component there. Thus the angular
highest weight on that component is exactly the ordinary
one for \(v_2\). A later active use at its minimum is
incompatible with an adjacent \(v_2\), or supplies the usual
top summand through a shared component. The connected path
coefficient therefore has precisely the same \(U_j\).
An internal reflection at \(i\) cannot precede \(v\) within
the budget and a later one could commute to a left Levi descent.
An extra displacement on another arm at minimum cost can only
give the first term by substitution, since at the simultaneous
budgets the logarithm splits over arms. This proves the formula
including nonfree \(v_2\).

The terms cannot cancel, because \(X_h\) has no \(y_v\).
They use only earlier variables outside the prescribed \(U_j\).
Thus every arrival has a strictly greater cost than its
predecessors and arrivals at equal cost have disjoint new
coordinates. For a new mass the power is \(n_j\) or \(n_j+1\),
the latter only in the immediate corrected case.

## 3. Applying the pencil argument

Apply [the full shear and preparation calculation](E7_ALL_PENCILS.md),
§§1–2, with \(b=|B|,\ k=8-b\). Its dimension count uses
\(b+1\) weights on the retained face and \(k-1\) exterior
weights. After division by the retained path monomials the
bordered determinant is a unit at the edge, since its value
is proportional to \(W(S_{d_i}-1)^{b-1}\), with the curvature
notation of [the shorter-string proof](E8_ALL_EDGES.md).
The first attachment values are 1 or \(1+\zeta\), hence units.
Separation of retained and residual angular factors at mass
zero implies a positive-degree monic prepared factor in \(w\)
with coefficients formal in the masses, inverting only the
allowed angular factors. For \(k=1\) the leading unit already
excludes the root.

With \(y_j=\epsilon Y_j\), at \(w=\epsilon^{s-1}Z\)
the limiting pencil on the remaining height kernel is
\[
             \det_{\ker a}(Z D_s-M_s),\qquad
 M_s=B_*D^2[X_0]_s,\quad
 D_s=D^2\sum_j L_j Y_j P_j .
\]
Use log derivatives in the remaining directions and the notation
of E7 (2). The mixed-column shear is necessary even though the
coordinate \(w\) is the character. This is the **original**
Hessian subjected to a change of frame, not a Hessian in the
new coordinates. The nonsingular earlier blocks contribute
their full dimensions and the last cost contributes its
dimension minus one, accounting for all \(k-1\) roots.
A putative factor must select a nonempty set of nonzero
roots at some cost, with coefficients polynomial in mass
directions. The proof of this implication and the
[formal audit](E7_ALL_PENCILS_REVIEW.md) depend only on these
orders, the height having a nonzero mass entry and the
disjointness just verified.

Before the last cost use E7 §3 with the
[E8 angular comparison](E8_ALL_ANGLES.md). Scaling later
masses forces a private eigenvector with zero mass component
and zero shared coordinates, which the comparison excludes.
With several final positions and any outgoing angle use E7 §4.
The one-component angular minor has simple spectrum and is
coprime to the mass pencil by the same comparison. Consequently
the Eisenstein argument for two positions or the rank-one
crossings for three or more apply. The constrained trace has
a pole, and specializing each simple component in turn removes
the frozen angular roots by the distinct tensor ratios. This
uses the full corrected angular sum including frozen dimensions.

If all final positions are scalars they are original leaves.
The [scalar proof](E7_ALL_SCALARS.md) now applies. The three
leaves \(1,2,8\) have distinct physical parents. Two direct
terminal leaves must meet distinct vertices of a nonsingleton
\(B\). The only adjacent configurations for (3) there still
use the pair \(1,2\), and twice either inverse Cartan row is
strictly larger than the other. Comparison of coefficients
of an immediate minimizer in \(X_h\) still removes the second
term in §2. This checks the diagram and coefficient hypotheses
of the scalar proof, including the three-way tie at exponent
two. A single final scalar has no root. With one final mass
and angles use the table of [the angular proof](E8_ALL_ANGLES.md)
except for the single two-letter case.

## 4. A last two-letter block beyond a free blue edge

We use [the terminal calculation](E7_ALL_TAILS.md), §§2–4,
and its \(u,v,m,C,C',E,L,g_2,a\) notation in this section.
The arriving node \(j\) has one private leaf. If it is immediate
at a free center and blue, transfer first to the nonfree node
\(j\) by the A2 argument. Thus \(m=n_j\). Even \(m\) has the
first-order pole immediately. For odd \(m\ge3\) the required
comparison, cleared of the leading displacement coefficient, is
\[
 C'-\frac{m+3}{m-1}E
   =CL\left(\frac{4g_2}{L^2}\frac{(m+1)^2-3}{m-1}
                        +\frac{2(m+2)}{a}\right).
 \tag{1}
\]
The quantities \(C,C',E\) are taken at the prescribed earlier
mass degrees. Here \(a=a_j/2\), and \(L,g_2\) are independent
of earlier masses. The argument extracting final-letter degree
\(m+1\) at the next cost uses only \(s\ge3\) and
\(2m>m+1\). In particular eliminating earlier rows cannot
alter this comparison.

When a prior active vertex exists but the path starts through
a free blue neighbor, it is important to use (1) **before**
canceling \(C\). Fix one immediate minimizer on a different
arm. Take the coefficient with its mass to its first effective
power, each preceding active vertex of the path to its own
minimum power, and all other earlier masses absent. Its \(C\)
is nonzero by §2. In \(C'\) or \(E\) the final mass degree is
\(m+1\), so the entire extra unit is at the final row. The
preceding rows are still minimal. No use of the central
reflection is possible by the row-budget argument of E7 §4.
A witness from the same arm would require additional deficit
at \(v\), excluded in this coefficient. Consequently through
the chosen degrees only the substitution of the minimizing
term of \(X_h\) can supply the displacement of the initial
blue multiplier. At the final row its additional unit must
be an outgoing or incoming inactive reflection. The outgoing
one changes the power to \(m+1\) and inserts
\(-uvh_{m-1}\). The incoming one gives the term with
\(-h_{m+1}\) and the changed angular highest weight of
[E7 terminal §3](E7_ALL_TAILS.md). Thus the nonzero multiplier
from the different arm is common, and the **ordinary**
predecessor calculation applies to the selected coefficients.
In particular an adjacent predecessor gives \(C'=C,E=0\),
\(L=1,2g_2=1\). With a shared predecessor let the positive
angular lowering letters go to zero. Then \(C'/C\to1\),
\(L,2g_2\to1\) and \(E/C\ge0\) by the top-summand subtraction.
In both cases (1) is impossible. This argument permits all ties
between the two arms.

Other nonimmediate cases use the same §3 including a corrected
parent, without this extraction. Immediate positions use §4.
The only height test specific to the diagram is at order four,
where (1) would give \(a_j=4(m+2)\) and \(d_i\ge3\).
The only \((i,j)\) are \((6,7),(4,3)\), with respective bounds
\[
 a_7\ge8\cdot3+6(m-1),\qquad
 a_3\ge20\cdot3+14(m-1).
\]
Both are strictly greater than required. This closes the
two-letter case and proves the claim.

## Checks

~~~sh
python -B tools/check_e8_all_path.py
~~~

The [checker](tools/check_e8_all_path.py) reconstructs the 903
rootings, 261 free and 642 nonfree. It finds the four failures
of the single-boundary shortcut and seven possible rooted
triples needing the extra two-letter argument. It checks the
connected path logarithm through length seven and the scalar,
trace and terminal coefficient identities. The infinite-label
arguments above are separate from the finite graph verification.
