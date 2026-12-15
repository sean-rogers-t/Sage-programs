# Audit of the mixed E8 contact and isolated-face arguments

This is an internal second derivation and exact cross-check of
[the tangent exclusion](E8_ALL_CONTACT.md) and the
[plane and strict arrival exclusions](E8_ALL_CONTACT_GAP.md).
It concerns the moving fold chosen in
[the mixed branch proof](E8_ALL_BRANCH.md).
The full inverse group result does not depend on these
further local restrictions.

## Reproduction

From this directory, with assertions enabled, use ordinary
Python 3 with SymPy and NumPy installed.

```sh
python -B tools/check_e8_all_contact.py
python -B tools/check_e8_all_contact_vertex.py
python -B tools/check_e8_all_contact_planes.py
python -B tools/check_e8_all_contact_review.py
python -B tools/check_e8_all_contact_planes_review.py
```

The [first audit](tools/check_e8_all_contact_review.py) takes
integer costs from the search but no selected roots, ties or
sign tables. It constructs the 240 Euclidean roots as signed
pairs and half-integral sign vectors with even parity, recovers
the fundamental weights by duality and checks all first
layers using greedy linear independence. The only dominant
length-four vector that can be a sum of perpendicular roots
is \(\omega_1\), directly from the positive inverse Cartan
matrix and its diagonal. For the early vertex comparison,
components and branching are rebuilt by positive-root support
and root counts. The two routes agree on 159 nonresonant
mixed supports, 63 pole and two zero exclusions, and the
residual support \(78\). They give the same 11 possibilities
with a D component and six with triple cancellation before
the final exclusions.

The [second audit](tools/check_e8_all_contact_planes_review.py)
uses only the recorded cost strings,
independently rebuilds the roots and greedy bases with
reversed tie priority, and tests the actual matrix walks
at each entry through its required order. It checks both
endpoint terms in every leading correction and retains the
individual ordered pairs in the quadratic forms. Direct
walk enumeration gives all 1,623 extra roots and the
coefficient signs required by §4. Separate diagram
reconstruction counts 110 mixed supports with simultaneously
defining attachments and 115 others. The last-arrival check
compares every fundamental row of the inverse Cartan matrix
to twice the sum of the active rows, uniformly for all
positive labels. These checks use characteristic zero.

## Why the tests on a moving linear subspace are valid

At a general leading fold the critical restriction has rank
six on a radial slice and the projective normal has rank six.
If the image of the unit \(u\) has dimension \(d\), the
fixed-unit fiber therefore gives \(6-d\) actual dimensions
in either coordinates. In the tangency test the diagonal
change of coordinates is invertible for nonzero parameter.
The fiber of (4) of the contact proof contains that whole
family, even if dropping the radial equation enlarges it.
At the limiting basepoint the system \(Mv=\lambda\) in the
scaled letters has diagonal nonzero derivative. Consequently
the algebraic graph used in the comparison is locally a
single analytic graph at the point. No component of a
projection at infinity is being included in its place.

The two pole tests can also be checked by taking an arbitrary
Laurent coefficient \(w\) of a curve of solutions in this
limiting subspace. For a nonzero order \(r\), the coefficient
of power \(-r\) in \(\sum A_i w_i/L_i\), with \(w\) the
coefficient at power \(r\), sees exactly the order-\(r\)
group, irrespective of higher or lower groups. This works
both at a zero and at a pole. At \(78\) every pole requires
six entries of the same order, since no other possible
group can occur by itself at maximal pole order and none
is disjoint from this group. The deduction that the
remaining entries are constant uses completeness of the
curve model. If the limiting fiber has dimension at least
two, fixing \(L_1\) gives a nonconstant curve on which no
pole is possible. For dimension one, the two varying
reciprocals and the tied row give three independent
annihilators. This handles any attempted line in the
projected branch, since its prescribed subspace already
has dimension six.

In the remaining five-dimensional possibility both pairs
in the limiting subspace are determined by those two
reciprocals. At fixed \(t\), the six free parameters can
be taken as \(Z_4,\ldots,Z_8,z\) after dividing out the
one common scaling. To check the differentiation in §4,
the lifted scaling is \(t^\nu\) times a unit whose leading
coefficient is constant on those six parameters. Its
logarithmic derivative thus has strictly positive order.
The leading equations for the low coefficient forms read
\[
 \sum_{i=4}^8 dZ_i\wedge\omega_i=0,\qquad
 -\omega_4-\omega_5-\omega_6-\omega_7+\kappa\omega_8=0.
\]
The coefficient of \(dZ_i\wedge dz\) in the first equation
kills the \(dz\)-component of \(\omega_i\). Closedness then
makes its coefficients independent of \(z\) algebraically,
even after finite extension. In the high rows each of
the pair sums is multiplied by a factor with nonzero
\(z\)-derivative, so closedness kills the pair sum itself.
The resulting two directions \(d(Z_i/Z_j)\), together
with \(dZ_8\), have rank three for all three partitions,
checked directly. Thus the first nonzero order selected
on the graph cannot exist. This step requires the actual
forms, not just a fiber satisfying the limiting reciprocal
equations.

## An alternative computation of the plane obstruction

In the notation of §4 of the isolated-face proof, expand
\(M^{-1}\) directly around its diagonal
\(\operatorname{diag}(t^{-r_i} Z_i)\). A nonempty term
of \(Q=\lambda^t M^{-1}\lambda\) is indexed before expanding
\(X\) by a sequence \(i_0,\ldots,i_b\) and extra roots
\(m_1,\ldots,m_b\), with \(b\ge1\). Each consecutive pair
must be a nonzero entry of \(P_{m_l}\). Its order is at
least
\[
                       \sum_{l=0}^b r_{i_l}+
                               \sum_{l=1}^b h_{m_l}.
\]
For any one of those roots the local contribution from the
root and its two neighbors is at least \(q_{m_l}\).
All other steps are strictly positive by assigning each
remaining root its index farther from the selected root.
Thus for length at least two the order exceeds every
\(r_i\) involved. For length one, at equality the only way
to retain a leading correction is \(m=e_i+e_j-e_k\).
The inverse series has a minus sign here. The two ordered
off-diagonal terms contribute
\[
              -2A_iA_j \frac{X^m}{Z_i Z_j}
                \sim -2A_i A_j/Z_k
\]
after removing the power \(t^{r_k}\). The diagonal term
has already supplied \(A_k^2/Z_k\).

To verify that substituting the implicit inverse for \(X\)
cannot introduce dependence on another variable too early,
expand each \(X_i\) around \(Z_i\). A substitution using
root \(m\) costs at least \(h_m+r_i\) and introduces only
variables in its support. The bounds (7) assign each such
new index \(j\) a previous-order lower bound \(d_j\),
strictly exceeding \(r_j\) **for the resulting order**.
This statement iterates, since the current order is
always at least the assigned lower bound. Multiple
substitutions, including expansions of negative powers,
only add positive costs. This recovers (9) without
differentiating the inverse Hessian.

On a hypothetical plane the constant-order tied slopes
must all agree, including the one set to zero. At the first
cost with a nonzero slope, all smaller-cost initial entries
are nonzero constants in the line parameter, so every
coefficient in their inverse powers is a polynomial in that
parameter. The first possible denominators thus have residues
proportional to nonempty sums of \(c_i/Z_i^*\) with indices
outside the tie. Those variables are independent, precluding
the requisite cancellation. This also explains why the
initial critical equation alone would not have sufficed.

## Checking the projection to the two powers

For an isolated top level the common normal equation gives
\(R(v)=-\delta(H-1)/(1+\delta)\). The radial Euler relation
gives \(R\cdot d\log u=-(\delta/h)d(R(p))\). With \(p\)
tangent to the unit image, the corrected vector field on
the projected branch has eigenvalues \(H-1\) and
\(-h/\delta\) on \(A,R\). For a last arrival instead,
(13) leads to \(b/H-1\) and \(b/H\). Only a germ of this
flow is needed. Choosing the parameters generally and
avoiding poles makes it a holomorphic vector field after
a finite cover. The resulting projected curve lies in
the branch algebraically. Its general member lifts
rationally to the critical radial slice by leading
uniqueness on that branch. The two-power conclusion for
the full \(W\) uses both the exact differential of \(U\)
and the cyclic symmetry. A differential bound by itself
would still allow intermediate Laurent powers or a
constant of integration. The scaling multiplies the
radial monomial by one in both situations. In the last
arrival this uses the integrality of \(b\). When \(b=H\)
the projected curve is linear and must be constant, which
forces the excluded fixed hyperplane. Otherwise the two
exponents are consecutive representatives of their residue
class modulo the order of the cyclic action in the indicated
range. This supplies the plane contradicted in §4.

## What a trace at infinity can and cannot detect

Let \(K\to B\) be the generically finite restriction of the
actual critical prime to its branch. In E8 the marked
valuation has a nonzero residue on some wedge of seven
torus logarithmic forms. Indeed it gives six independent
angular directions and a transverse radial direction.
For any other valuation above that one, the residue on
each such wedge is zero. To see this, the residue is the
contraction by the order vector applied to the wedges of
the leading-unit forms. At equal height there are at most
five independent units by §1 of the contact proof, since
competing vertices are excluded. At higher height there
are at most six. If exactly six, the unit image is a
component of the singular locus of the exposed polynomial.
It is then stable under the order vector, so the same
contraction is zero.

The trace therefore detects the marked residue. This alone
does **not** force degree one, even if traces pulled back to
the source are regular everywhere on its torus part. Here
is a comparison model isolating that logical issue. It has
no character or gradient requirement.

In a three-dimensional torus with coordinates \(s,y,z\)
put
\[
 w=s+s^{-2},\qquad q=(y-1)/s,\qquad N=1+wq-q^3,
 \qquad k=z(N+1)-N.
\]
Use the map \((w,q,1+k^2)\). It has a simple fold on
\(K=\{k=0\}\) over the nonconical plane with last coordinate
one. The restriction is generically of degree three.
Indeed \(s^3-ws^2+1=0\), \(y=1+sq\) and \(z=N/(N+1)\).
The degree follows also from the degree-three function \(w\)
of \(s\). On \(N(N+1)\ne0\) every root \(s\) is nonzero
and every \(y\) is a unit, since
\[
                 \prod_{s_i}(1+s_i q)=N .
\]
Thus the correspondence over this open is finite. The whole
torus part of \(K\) lies over it. Traces of torus log wedges
are regular on this open, even at ramification. Directly,
on this surface every two-form from those wedges is a
regular coefficient times \(ds\wedge dq\). Reduce the
coefficient by the monic cubic to degree at most two in
\(s\), with denominators only from \(N,N+1\). For trace,
\(ds/dw=s^2/(3s^2-2ws)\), and summing over roots after
a further reduction just extracts the quadratic coefficient
by polynomial interpolation.

At \(w=\infty\) with \(q\) general the root \(s\sim w\)
has nonzero angular residue \(d\log q\) for
\(d\log s\wedge d\log y\), using \(s\) as log radial variable.
The two remaining roots tend to zero, with both \(y,z\)
tending to one. All such residues vanish there. Nonetheless
\[
 \operatorname{Tr}(d\log s\wedge d\log y)
       =\operatorname{Tr}\frac{ds\wedge dq}{1+sq}
       =\frac{dw\wedge dq}{N},
\]
by differentiating \(\log N\) in \(w\). Its pullback at
\(s=0\), with \(q\) general, has residue \(-2d\log q\).
This causes no contradiction. The toric boundary at
\(s=0\) has initial equation
\((z-1)(y-1)(1-(y-1)^2)=0\) from \(s^3k\). The competing
place lies over the crossing \(y=z=1\), where a residue
can be exceptional. Multiplying this example by identity
coordinates gives the same phenomenon in higher ranks.

To close the E8 problem by this route one would need added
control, for instance a reason specific to the character
critical prime why such exceptional residues cannot occur.
The equations in the contact and strict-arrival arguments
use exactly the gradient and kernel information absent
from this trace example.

## Independent audit of the triple-zero theorem

For [the triple-zero and angular-rank argument](E8_ALL_CONTACT_TRIPLE.md)
use the [extra exact check](tools/check_e8_all_contact_triple.py).

~~~sh
python -B tools/check_e8_all_contact_triple.py
~~~

The script tests the Taylor determinant on columns
\(1,x^m,x^n\) through degree three in log coordinates,
then differentiates the shifted determinant with the
last power changed by one. The cubic coefficient in the
chosen orientation is \(mn(m-n)ab(a+b)/2\). Its matrix
of second derivatives after omitting the constant has
determinant \(-4(a^2+ab+b^2)\). The first shifted
derivative has direction \((x_2-x_3,x_3-x_1,x_1-x_2)\).
All seven standard A2 pairs have 36 positive perpendicular
roots of rank six in the Euclidean model. The 35 proper
connected subdiagrams of size at least two supply 192
checks of a component, an outside attachment and an
internal A2 pair. The orbit of each attached weight
restricts to zero or one of six minuscule weights on
the pair, with some nonzero value.

### A second proof of the path estimate

Normalize all root lengths squared to two and identify
fundamental coweights with weights. Suppose \(w^{-1}\alpha\),
with \(\alpha\) a simple root in \(R\), has a nonzero
coefficient at \(j\) outside the chosen connected block
(\(R\) or \(D\)). Take the path \(i_1,\ldots,i_s=j\)
out of that block. For \(t=i_l\) the coefficients in
\[
                       \omega_t-w^{-1}\omega_t
\]
are nonnegative and at least one at **each** of
\(i_l,\ldots,i_s\). Nonnegativity follows from dominance.
Suppose there were a zero at \(k\) on this suffix. Then
\((\omega_t,w\omega_k)=(\omega_t,\omega_k)\). Move
\(w\omega_k\) to dominance under reflections other than
\(t\). The resulting weight is dominant at \(t\) too,
since the pairing is maximal and reflecting a negative
\(t\)-label would increase it. Thus it is \(\omega_k\).
This writes \(w=uv\), with \(u\) generated away from
\(t\) and \(v\) generated away from \(k\), by the
stabilizer of the fundamental weight. The root
\(u^{-1}\alpha\) cannot cross \(t\), and then
\(v^{-1}u^{-1}\alpha\) cannot reach \(j\) across \(k\).
This proves the coefficient bound.

For the path word, \(\omega_t-w_j^{-1}\omega_t\)
equals the indicated suffix sum for \(t\) on the path
and zero otherwise, by successive reflections. Pair
with the strictly dominant \(\nu\), then sum with the
costs. This yields §2's path bound without reduced
subwords. At equality the images under \(w^{-1}\)
and \(w_j^{-1}\) of all fundamental weights at positive
cost agree, so \(w\in W_Cw_j\) for the zero-cost
system \(C\). This works also with lexicographic costs.

### The two uses of the cubic

In the triple-zero classification the entire Hessian
vanishes. The first variation of the A2 Hessian is
injective. In the E8 application only its contraction
with the varying normal has to vanish. Its projection
can be just a line, but that line is real-defined and
the determinant above has no real projective zero.
Units from the denominator and highest monomial leave
this lowest-order test unchanged. The displaced cubic
has gradient of order at least twice the displacement
order, so the first nondivisible coefficient determines
the leading gradient. Using only the limiting Hessian
would miss this step. No classification of triple loci
of codimension three was used.

### Monomial subtraction and equal height

The second valuation in §5 starts with a pole of any
nonconstant weight ratio. Such a ratio can be taken
as part of the transcendence basis, since it is
transcendental over the algebraically closed constants
and the Laurent coordinates generate the remaining field.
Thus independent value directions need no tropical
realizability assumption. The extra monomial enters at
positive cost \(l\) and supplies a nonzero **value** at
that cost after multiplication by the normalized Weyl
denominator. The first nondivisible orbit supplies a
**derivative**, with zero value at the coset. If the costs
tie, it is the value equation that contradicts the arc.
All earlier groups still have cubic order in the two
fixed-ratio displacements.

At equal height, \(\eta(p)\ne0\) makes the scaling
direction independent from the unit image, so a proposed
five-dimensional image gives exactly the codimension
two needed above. With just two fixed root directions
all remaining variables are free on the saturated
image. This explains why no attached inactive character
can force the first sum to vanish there. The single-node
deletion test and both inverse Cartan inequalities are
checked at the end of the triple script. For the
inherited A2 calculation run

~~~sh
python -B tools/check_e7_all_local_a2.py
~~~

The [A2 checker](tools/check_e7_all_local_a2.py) verifies
the reciprocal determinant identity and the elimination
for coincident letters. The latter gives factors of
degrees \(1,1,1,1,2,10\), tested coefficientwise after
the positive-label shifts. In the distinct case stationarity
requires a vector \(P\) of the reciprocal comparison
as in [the proof](E7_ALL_LOCAL.md), §11, in the sense
\(CP=\mathbf1\), \(\sum P_i=1\) with no zero coordinate.
If any off-diagonal entry is one, the row equation forces
the other off-diagonal entry there to be one too. Applying
reciprocity and repeating gives all ones. Otherwise the
three-cycle product equals one and the matrix has rank
one. Since its image includes the all-ones vector and
its diagonal entries are one, this also gives all ones.
Summing the rescaled exponent matrix now gives
\(3n=m+n+3\), incompatible with two positive labels.
