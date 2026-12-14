# The critical prime is wide enough for E7 adjunction

## The statement needed for the packet proof

Let \(\lambda=\sum d_i\omega_i\) be dominant integral in E7, with
mixed support \(S=\{i:d_i>0\}\) in the sense of the
[vertex theorem](E7_ALL_VERTEX.md). All the \(d_i\) on \(S\)
are arbitrary positive integers. Put
\[
 P_\lambda=\operatorname{conv}(W\lambda),\qquad
 J=t^{-7\lambda}\det D^2\chi_\lambda=K A.
\]
Work in the Laurent ring over \(\mathbb C\) of the root lattice.
Here \(K\) is the simple prime carrying the residual first-layer
prime \(K_0\) of that theorem. The other factors with their full
multiplicities constitute \(A\). There is no squarefree assumption
on \(A\). Normalize it to be a polynomial with constant term one
in the lowering letters \(x_i=t^{-\alpha_i}\). Write
\(\mathcal N\) for Newton polytope and \(w_u\) for width in
direction \(u\).

**Claim (project deduction).** Every zero of \(A\) on an active
edge, obtained by setting all letters except one active \(x_i\)
to zero, equals \(-1\). For some end node \(b=1,2,7\),
\[
     w_{\omega_b^\vee}\bigl(\mathcal N(K)\bigr)
               \ \ge\ 6 w_{\omega_b^\vee}(P_\lambda).
\]
The width assertion suffices in the [branch proof](E7_ALL_BRANCH.md).
We give the dependencies and their interfaces here since discarding
a multiplicity or allowing an extra angular denominator can change
the conclusion.

## 1. Edge candidates and the retained component

The [vertex proof](E7_ALL_VERTEX.md), including its argument
after lifting to the weight torus, gives the rational normalization
of \(A\), Weyl stability up to Laurent units and the divisibility
of its all-active-zero restriction by the angular product \(A_S\).
In particular the shared-chain mass sums in its table are **all**
taken by \(K\). For the three pointed cases \((13,1),(24,2),(67,7)\)
the corresponding upper bounds are \(1,P_{31}^2P_{567},1\).
These are precisely the one-mass hypotheses in the
[edge proof](E7_ALL_EDGES.md). It removes curvature and the
shorter string. This includes its three failures of the initial
numerical inequality, where a second comparison on the mass
denominator is necessary.

Suppose then that \(A\) has an edge zero \(\zeta\ne-1\).
We have \(\zeta^{d_i+1}=1\), \(\zeta\ne1\).
The [path argument](E7_ALL_PATH.md), §1, first uses an edge
touching the inactive diagram whenever that transfer is justified.
On a free blue component it chooses a point next to a frontier
of minimum corrected cost. This is a rechoice of edge with the
same nonreal zero. It does not replace a given label by a generic
one. Denote by \(B\) the component of the chosen node \(i\) after
deleting the other active nodes. Set \(E=S-\{i\}\). It is
nonempty. On the remaining inactive components center the
exterior active letters as masses \(y_j\), \(j\in E\), retaining
the other letters as angles.

## 2. The obstruction to a factor

Write \(f=t^{-\lambda}\chi_\lambda\). With the exterior masses
zero, the restriction \(f_B\) has a unique simple zero near
the edge point in the \(i\)-direction. At lowest total mass
order the determinant factors as in
[the polynomial selection proof](E7_ALL_PENCILS.md), §1.
After dividing out the path monomials the bordered moment
determinant on \(B\) is a unit at this zero. All the attachment
units there have corner values 1 or \(1+\zeta\). Consequently
the restriction of \(A\) carries a positive power of this branch.
With local variable \(w=f\), formal preparation gives a positive
degree monic factor in \(w\) with coefficients in the exterior
mass series ring. In the residual angles only factors dividing
\(A_S\) can have been inverted. In particular a pole along an
arbitrary mass relation cannot occur in any homogeneous coefficient.

Follow the implicit zero of the **character**. For each exterior
active node its first displacement term, in total mass order,
is given in [the path proof](E7_ALL_PATH.md), formulas (3)–(5).
An inactive component between two successive active nodes
contributes the tensor product less the highest summand, with
the stated correction when an inactive reflection has changed
the first step. Omitting this subtraction would give an incorrect
displacement. The monomials on a path have strictly increasing
costs, with new variables at equal cost in disjoint blocks.

The variable \(w\) is now varied away from zero. At cost \(s\)
the roots at scale \(\epsilon^{s-1}\) for \(y_j=\epsilon Y_j\)
are read from the constrained Hessian pencil in
[§2 of the selection proof](E7_ALL_PENCILS.md).
Here the constraint is the remaining height equation. The
coordinate shear there retains the Hessian of the original
character. That calculation and the degree count account for
all the roots tending to zero and imply that the monic factor
would select a nonempty set of nonzero roots at some cost
with polynomial coefficients in \(Y\) and just the allowed
angular denominators. One may take the first occupied scale.
This is a necessary factor condition. We never identify the
critical divisor with the moving zero of the character.

## 3. Exhausting the costs

* Before the final cost use [§3](E7_ALL_PENCILS.md).
  A later mass remains available for the constraint.
* At the final cost with at least two arrivals and a new angular
  variable use [§4](E7_ALL_PENCILS.md), with the
  [angular moments](E7_ALL_ANGLES.md). This includes ties
  with different shifted labels.
* If all final arrivals are scalars, they are diagram ends.
  The [scalar proof](E7_ALL_SCALARS.md) rules out selection
  also when rational pole residues could cancel. A single
  scalar has no remaining degree of freedom.
* For one final arrival with angles the height constraint
  removes its mass, leaving the list in the
  [terminal proof](E7_ALL_TAILS.md). The
  [chain and tensor](E7_ALL_ANGLES.md),
  [outer](E7_ALL_OUTER.md) and [D5](E7_ALL_BRANCH_SPIN.md)
  arguments exclude the higher dimensional pencils. For one
  A1 angle, the next coefficient in the original mass variables
  is essential. The previous transfer to an edge touching an
  inactive node is used only after proving that case, so no
  cyclic argument enters.

Each case contradicts the required selection. This proves the
edge claim. Finally the [face sieve](E7_ALL_SIEVE.md) applies,
even with slightly weaker edge restrictions. Its finite bounds
are consequences of the **failure** of the desired width
inequality. Thus absence of a surviving assignment proves the
inequality at arbitrary labels. This statement is about one
critical prime. Neither irreducibility of the entire Hessian
nor a single-exchange meridian on the full cover is required.

## 4. Independent controls

See the [vertex reconstruction](E7_ALL_VERTEX_REVIEW.md),
[edge check](E7_ALL_EDGES_REVIEW.md), [word and coefficient
review](E7_ALL_PATH_REVIEW.md), [pencil audit](E7_ALL_PENCILS_REVIEW.md),
[scalar and terminal A1 audit](E7_ALL_SCALARS_REVIEW.md)
and [second sieve](E7_ALL_SIEVE_REVIEW.md).
The respective links distinguish diagram and polynomial checks
from the geometric or formal implications. The Weyl character
formula and elementary root theory are inputs. The factor and
width assertions are deductions in this project.
