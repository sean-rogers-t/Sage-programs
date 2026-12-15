# Equal-height projections for A chains in E7

Use the selected moving fold of the mixed-support
[branch proof](E7_ALL_BRANCH.md) and the notation of
[the local comparison](E7_ALL_LOCAL.md). This note connects
the diagram bounds to the Schur obstructions, including
collisions. In combination with §§9–17 there, the
[interior theorem](E7_ALL_LOCAL_INTERIOR.md) and the
[D exclusions](E7_ALL_LOCAL_D.md), it leaves **only greater
exposed height** as a possible competitor to that fold.
This strengthening is separate from the classification.
It concerns mixed supports and the chosen general branch.

## 1. Projection with inactive components removed

Let \(S\) be the support, \(C\) the nodes of cost zero and
\(J\) the union of the components of \(C\) meeting \(S\).
At equal exposed height \(H\), after the vertex and tangent
arguments, the face value is nonzero, the log Hessian zero
and the moment \(\eta/c\), where \(\eta\) is a Weyl conjugate
of \(\lambda\). We take \(0<c\le1\) by simultaneous sign
change as in [the D calculation](E7_ALL_LOCAL_D.md), §1.
All weights on that face differ from \(\lambda\) only by
roots in \(J\). Thus, even on the inactive zero-cost blocks,
\[
             (\eta,\omega_i)=c(\lambda,\omega_i)
                         \qquad(i\notin J).                     \tag{1}
\]
Assume \(\eta\) dominant on \(J\). For \(c=1\) this is the
highest vertex moment, since equality in the exposing direction
requires a point of \(W_C\lambda=W_J\lambda\).

We give exact tests for \(0<c<1\) in
[the projection checker](tools/check_e7_all_local_projection.py).
Use \(G=2\,\mathrm{Cartan}^{-1}\), the ordered positive
labels \(l\), and let \(M\) range over matrices of simultaneous
Weyl translates of the fundamental weight columns of \(S\),
dominant on \(J\). Equation (1) is
\[
    (B-cE)l=0,\qquad
       B=(GM)_{J^c},\quad E=G_{J^c,S}.
\]
The tuple traversal and full-column minor test are those of
[the D review](E7_ALL_LOCAL_D_REVIEW.md). In particular \(c\)
is rational since it is a ratio of projected weight coordinates.
When \(E\) has full column rank the denominator of \(c\)
divides the determinant of any nonsingular maximal square
minor by the rational root theorem. Each positive kernel check
uses all rows. A positive row sum of a tuple has the same sign
for every positive labeling, by the single-sign simple-root
coefficients of each coroot.

## 2. Two labels on the chain with exponents of the second shape

Sections 12–16 of the local comparison reduce the A4 second
shape to the three distinct letter case. For the three
support and zero diagram pairs
\[
                         57@4567,\quad57@14567,\quad157@4567
\]
the active chain \(J\) is always \(4567\). Four different
moment values already force at least four letter values.
To test three sites it suffices to retain matrices with at
most two nonzero rows on \(J\). Indeed each positive Dynkin
entry on the sorted chain is a strict drop of the moment.

For \(S=57\) the two columns of \(E\) are proportional.
Equate each projected ratio to the first by cross multiplication.
This gives two linear equations in the labels, since the
reference rows in \(E\) are proportional. On every surviving
tuple their common kernel contains no positive solution for
\(0<c<1\). For \(S=157\), first require a positive entry in
each row of \(B,E-B\). Cross-multiplying the projected ratios
in pairs gives homogeneous quadratics. Discard any nonzero one
whose coefficients have a single sign. For every remaining
tuple \(\det(B-cE)\) is a nonzero polynomial, so test all
its rational roots strictly between zero and one. No positive
solution survives. This avoids any full-rank assumption on \(E\)
for either support.

Thus at three sites the only case to check is \(c=1\). With
\(a=d_5,\ b=d_7\), the GL moment after a determinant shift
is \((a+b,a+b,b,b,0)\). Hence there are necessarily two
equal pairs and one single, with the pairs aligned with
the equal moments. This is exactly the vertex computation
of §16. The quadratic equations there can also be recovered
by taking the quadratic Casimir on the original module and
then on its tensor product with the vector module. In the
latter use the top Pieri projector with coupling eigenvalues
\(a+b,b-2,-4\). For the diagonal entries of the coupling
squared, the off-diagonal trace summands are
\(x_j(\tau_i-\tau_j)/(x_i-x_j)\), zero at coincident letters
by flatness. Thus the two equations use the *opposite*
numerators \(x_i,x_j\) for the ordinary row product and the
transposed coupling, respectively.

## 3. Single interior labels

It remains to consider the case in which every active
component is an A chain with one interior positive label.
These are rectangular characters. The path budget from §9,
using the simultaneous linear inequalities as in the D
review, leaves 62 support and zero-cost pairs. There is one
active chain and there are at least two positive costs in
each. A direct node means a positive-cost active node or
one adjacent to that chain. By the gap exclusion and the
path property there is a direct node of cost less than one.

The [arrival lemma](E7_ALL_RECTANGLE.md), §4, demands a
stationary zero of its one-step character layer. For an
active direct node this layer after division by units is a
product of elementary-symmetric factors on adjacent blocks.
For an inactive direct node its factor on the active chain is
\(e_j-s_{\mu+(1^j)}/s_\mu\), where \(j\) is the point of
attachment in order along the chain. This follows by the
single outside reflection of the Weyl numerator. At an end
this difference has no stationary zero by the rectangle
theorem, using duality for the opposite end. For a direct
node with no adjacent blocks the divided factor is one.
Thus we need either an interior attachment or more than
one attached block. Every additional block is a chain met
at an end by the diagram check. The one triple attachment
here, at node 4 of \(16@23567\), is removed by (1) or the
rectangular vertex theorem before any two-factor argument.

Of the 62 pairs, 37 have such a direct node. For \(c=1\)
the [rectangular vertex theorem](E7_ALL_RECTANGLE.md), §3,
already excludes the entire family. For \(0<c<1\) the 37
pairs give 28 distinct \((S,J)\). Each \(E\) has full column
rank. The tests of §1 leave 15 of the 37 pairs, each with
just **one** direct node of the indicated exceptional kind,
always inactive. All other direct nodes have cost at least
one. Consequently this one node supplies the entire earliest
layer. If there are two adjacent factors and both have only
smooth zeros, both factors must vanish there. Vary along
a log direction on the extra inactive block that differentiates
its defining factor nontrivially. This kills all higher
weights. Its derivative on the layer has nonzero differential
in an active angular direction, contrary to (6) of the
local comparison, as in §11 there. The same argument shows
that if an extra factor is present at an interior attachment,
the active difference itself must have a stationary zero.

For \(57@3456\) the projection requires equal labels. Then
the sum of the available positive height coefficients is
exactly \(H\). Each cost is at most one by the path test,
so all are one, already excluded. After these tests the
remaining interior arrivals are the following. Moments are
Dynkin labels **in increasing node order on \(J\)** divided
by the positive rectangular label \(d\).

| Pair | Node | Moment possibilities |
|---|---:|---|
| \(47@234,\ 47@2346\) | 5 | \(2,4,6\) |
| \(467@234\) | 5 | \(8,2,10\) |
| \(47@1345\) | 2 | \(3,12,3,3\) |
| \(36@12347\) | 5 | \(2,8,4,0\) or \(0,4,8,0\) |
| \(37@1234,\ 37@12346\) | 5 | \(2,0,0,10\) or \(0,0,0,24\) |
| \(16@24567\) | 3 | \(2,4,2,0,0\) |

The first three rows have all moment positions distinct.
Orient the active chains so the label and attachment are
both at position two, using duality on \(1345\). For the
next two rows use chain order \(1342\). These are the
two-row tests of §17 of the local comparison. The last
row admits a different obstruction.

## 4. The remaining A5 row

For \(16@24567\) the test gives \(\lambda=d(2\omega_1+\omega_6)\)
and \(c=1/2\) in positive orientation. Divide the weights by
\(d\). We obtain
\[
       \eta=(1,1,-4,2,1,0,0)^t,\quad
       l=(6,7,10,14,11,8,4)^t
\]
where \(\eta\) is in Dynkin coordinates and \(l\) is the
**simple-root** column of \(\lambda/d\).
The isolated active 1 has cost one. Node 3 has cost \(4/5\).
By the [finiteness of rectangular flats](E7_ALL_RECTANGLE_REVIEW.md),
the five angular coordinates are constant. Exactly as in
[the two-function proof](E7_ALL_LOCAL_D.md), §4, the moving
source log differential lies along
\(\gamma=10\omega_1^\vee-6\omega_3^\vee\) since it annihilates
\(\eta\). The stationary normal equation in the isolated row
forces \(c x_1\alpha_1(v)=a_1\), restoring \(d\) and the
sign of \(c\) in this equation. The paired contact identity
therefore gives
\[
                       d(\gamma\cdot y)\wedge
                              d(\alpha_1(v))=0.
\]
This is false on the selected branch. In the original frame
take identity angular letters and masses \(36,-64\) on
the 24 first roots, uniform within each parent. Use the
matrices \(J,V\) of the two-function proof. Transporting
back by simple reflections, the tested columns are
\[
                 a=(0,1,0,1,1,1,1)^t,\qquad
                 b=(0,4,-6,0,0,2,4)^t .
\]
The four rows \(l^t,l^tV,a^tV,b^tJ\) have rank four over
\(\mathbb Q\) in the checker. The first two impose the
radial and critical constraints. Thus the last two restrict
independently. Rescaling to every radial component, changing
the transporter and undoing the normalization have the same
invariance as in the D proof. This excludes the last row.

These arguments use the moving normal and the exact character.
They do not show that all critical values of an arbitrary
face gradient are simple. In particular at a **higher** exposed
height the leading character and its gradient can both vanish.
Dividing by the face value there would invalidate the tests.
