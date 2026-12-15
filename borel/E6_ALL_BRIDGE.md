# E6 string propagation along the two free consecutive nodes

This is the small additional reduction for \(i=1\) in the
mixed supports \(134,1346,12346\) and their diagram images.
Here both 1 and 3 have all their neighbors active. Use
the [edge notation](E6_ALL_EDGES.md), the
[vertex theorem](E6_ALL_VERTEX.md) for the complementary
product \(A\), and the [mass and angular tests](E6_ALL_TOUCH.md).
In particular \(A\) has constant term one, and its centered
version is Weyl invariant. Fix a nonreal string root \(\zeta\)
at \(i=1\).

## A shared root

Write \(x,y\) for letters at 1 and 3. If \(\zeta^{P_3}=1\)
then the two-variable normalized character \(f_{13}\) has
an exact factor \(x-\zeta\) by the A2 numerator. It is simple
near \((\zeta,0)\). In the exterior active expansion the
lowest degree in masses is three, with coefficients as in
(2) of the mass and angular tests, using this A2 face.
The term \(G=f_{13}^3\det D^2\log f_{13}\), after stripping
\(y\), has exactly one such factor up to a local unit. Indeed
the pole is confined to the \(xx\) entry, and
\(D_y^2\log f_{13}\) starts at \(y(1+x)\). The other
three powers of the exact factor come from \(f_{13}^3\).
All other mass ratios at this corner are units since they
are either one or \(1+y+xy\) times angular factors. Specialize
the residual angles to general points, or extract a nonzero
mass coefficient and separate off the angular factors as for
(2). Thus every factor of the A2 restriction of \(A\)
which passes through this corner after angular specialization
is the exact binomial. The normalized A2 restriction is
nonzero, since it has constant term one. Centering it gives
Weyl invariance for this parabolic, so \(y-\zeta\) also
divides. This transfers the obstruction to node 3. Only the
implication from 1 to 3 is used.

## An unshared root

Suppose \(\zeta^{P_3}\ne1\). Use \(B=\{1\}\) in the
displacement construction of [§2](E6_ALL_TOUCH.md).
Here no tangential pivot is needed. Scale every other
active mass by \(\epsilon\), leaving the inactive angles
free. The first displacement has coefficient
\((\zeta^{P_3}-1)/P_1\) on the \(P_3\)-th power of the
mass at 3, by the simple path coefficient. It has no angular
factor. On the first scale the only arriving position 3
gives one nonzero root, which cannot be selected. Indeed
keep the residual angles at identity. All first derivatives
of centered characters vanish there, so the mixed-hyperplane
calculation on the centers is the diagonal single-arrival
test in [§3](E6_ALL_TOUCH.md), with a genuine reciprocal
pole from at least one free later mass. The angular block
is generically invertible for nonzero spectral parameter.
The leading coefficient of \(A\) in the preparations stays
nonzero at these angles by the separation argument of
[the edge proof](E6_ALL_EDGES.md). Hence specialization here
does not remove a putative selection.

The next position 4 arrives at cost \(P_3+P_4\), with the
same nonzero earlier coefficient times the \(P_3\)-th power
of the earlier mass. Thereafter exactly the two configurations
of [§4](E6_ALL_TOUCH.md) occur. In 134 there are the two
private chains 2 and 56. In 1346 and 12346 the A1 at 5 is
shared with 6, and 2 is respectively private or active.
The prior mass pivot can make no change to the leading
pencils, by their order calculation. For the first configuration
the only possible complementary angular factor on this support
is on 2, nonzero at identity, as required by the pole test.
In the second configuration the remaining coefficients for
the children are obtained by multiplying those in §4 by the
same nonzero earlier path factor. Thus the same exclusions
apply. There is no selection in the unshared case.

All terms above concern the original irreducible character on
root lowering coordinates after removal of the highest monomial.
The propagation is a deduction from the Weyl numerator and
the characteristic-zero determinant tests. It is conditional
only on the cited inputs and makes no assumption about a
statistical distribution of the labels.
