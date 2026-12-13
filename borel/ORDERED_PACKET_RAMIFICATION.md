# A strict finite ramification bound by comparison with one packet

Here is a second approach to the intransitive case in the
[ordered ramification argument](ORDERED_LOG_RAMIFICATION.md).
It gives
\[
                         R_{\rm fin}> r n                              \tag{1}
\]
in **all three types**, with \(r=6,7,8\) respectively. Combined with
the transitive case there, this gives the inclusive bounded-degree
range \(\lfloor mr/2\rfloor\) for general polynomial paths of degree
\(m\), as well as the general simple-pole paths, using the same
arithmetic argument. The logarithmic differential argument remains
a separate proof of its stated bounds.

Here \(n\) is the degree of the coset action of a proper subgroup of
the joint ordered geometric group for a fixed list of distinct strictly
dominant irreducibles. Ramification is measured on the corresponding
smooth projective curve over a general **ordered** Cartan line.
\(R_{\rm fin}\) counts the finite values only, each point with weight
its index minus one. These are project deductions using the articles
and project results cited in the linked notes. No effectiveness for
the exceptional parameter sets follows.

## 1. Independent check of logarithmic regularity

In particular, the pole argument in the ordered proof also works at
an arbitrary escaping prime over a finite divisor, even in a splitting
field with additional ramification. Here are the valuation details.

Take an invariant exterior form of degree \(k=r\) or \(r-1\) on
one inverse torus. On a common extension of a finite-target prime, each
term is logarithmic by the uniformizer expansion of rational units
times powers. If the corresponding inverse escapes, complete a
primitive radial letter to a basis by angular units in the kernel of
the order. Contract the bounded gradient with the order direction
and multiply by the radial power canceling the most polar monomial
order. The angular face value vanishes because the face height is
positive. Taking the other components gives every angular derivative
zero as well. The face is reduced by the
[simple edge argument](DEGREE_DEFICIT.md). In detail a nonmonomial
repeated factor supplies a positive-dimensional Newton summand. Take
one of its edges and expose by a generic vector in the edge normal
wall. Every other summand has a vertex or a parallel edge exposed.
This gives a repeated factor on a whole edge, whereas the actual
string has simple roots, also after finite torus covers. Thus the
singular-zero equations on the angular torus cut in codimension at
least two, even if the exposed face has dimension smaller than a
facet. A monomial face is impossible.

It follows that the angular residues have transcendence degree
at most \(r-3\). A nonzero residue of a logarithmic wedge would
use \(k-1\) independent angular differentials, impossible since
\(k-1\ge r-2\). Therefore every summand is regular. For descent,
use logarithmic bases at the two valuations with parameters lifting
residue transcendence bases. The downstairs log frame pulls back
to a basis of the upstairs log lattice. Its transverse coefficient
reduces to the nonzero ramification index, and the tangential
parameters are independent by residue separability. This detects
any pole in the logarithmic coefficients. It also detects a nonzero
residue, since residue pullback includes the nonzero ramification
index. This verifies descent to the possibly non-Galois coset
field in characteristic zero. At infinity logarithmicity alone
suffices for that argument.

## 2. One effective cover always has strict finite ramification

Work first with a **single** strictly dominant irreducible, in any
simple type of rank \(r\ge3\), on its effective torus. Use its
original logarithmic gradient \(F\), which differs from the normalized
Springer map by a constant linear transformation. Write \(d\) for its
effective degree. We claim
\[
                         R_{\rm fin}^{\rm eff}> r d .                  \tag{2}
\]

By [the inverse Jacobian estimate](ESCAPE_JACOBIAN_AND_BLOCKS.md)
the interior torus ramification alone is at least \(rd\). Equality
requires both of the following.

* There is no escaping place over any affine prime.
* Every place over general target infinity has angular residues of
  transcendence degree \(r-1\).

For clarity, one can see these necessary conditions just by looking
at the log volume along the general line and varying the tangential
parameters. In an inverse branch at infinity write the target
\(y=\epsilon^{-1}u\) with one coordinate of \(u\) fixed at one.
The target volume has order \(-r\) in target **log** units, using
\(d\epsilon/\epsilon\) and \(du\). The source log volume has
nonnegative log order after passage to a normalization parameter,
and strictly positive log order if the angular residue rank drops.
Indeed its log residue then vanishes by the wedge argument, and
an ordinary regular top form has positive log order. Hence the
ordinary log Jacobian \(J=\det D_{\log} F\) has pole order at
least \(r\) in target units, strictly larger if the rank drops.

At finite escape the source log volume is regular, but we need a
comparison also with high target ramification. By the
[residue identity](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) the
wall is the hyperplane perpendicular to the order vector. Use a
radial letter \(z\), angular letters \(w\), and dual target
coordinates \((x,b)\), so the wall is \(x=0\). With \(x^{1/e}\)
as local normalization parameter the expansions have
\(z=x^a A(b)(1+O(x^{1/e}))\), \(w=w_0(b)(1+O(x^{1/e}))\).
The inverse logarithmic differential is symmetric as the inverse
of the Hessian. Thus
\[
                  \partial_x\log w=\partial_b\log z=O(1),
                  \qquad w=w_0(1+O(x)).
\]
Algebraic coefficients may be differentiated over the tangential
function field by separability. The angular diagonal block
\(\partial_b\log w\) has leading rank at most \(r-3\), by §1.
Eliminating the radial pivot \(a/x+o(1/x)\) adds only \(O(x)\)
to this block. Hence the inverse determinant vanishes to order at
least \(2-1=1\) in target units. Each escape contributes a genuine
pole of \(J\).

Balancing the divisor of \(J\) on the completed inverse curve now
gives the stated conditions. At interior torus points on that
general line the ordinary Jacobian zeros have the local ramification
weights, by the transverse parameter formula and generic separability
along a divisor. Lower-dimensional bad sets and contracted loci
are avoided. Over infinity the weighted sheet count is \(d\),
so the lower bound is \(rd\).

### Why equality is impossible

There is a short check using just the graph from
[the degree deficit](DEGREE_DEFICIT.md). Let \(Y\) be the projective
normalization of the graph of \([1:F]\) from the normal weight-polytope
toric variety. Write \(H\) for the pulled-back polytope bundle and
\(D\) for the pulled-back target hyperplane. Both are globally
generated. As divisors up to linear equivalence,
\[
                          H=D+Z
\]
where \(Z\) is the effective Cartier divisor of the pulled-back base
ideal. Indeed the indicated sections divided by a local target chart
generator give the graph coordinate ratios everywhere, so the common
base ideal becomes locally principal. At a prime of \(Y\) the
coefficient of \(Z\) is the difference of two minima of orders
in a common trivialization, for the indicated subsystem and the
full polytope.

Assume both equality conditions above. At a prime over an affine
target divisor the torus order is zero, hence both minima are zero
in the Laurent trivialization. Over the generic infinity prime the
torus order is nonzero since the target has a pole. The normalized
leading face gradient cannot vanish there. Pairing with the order
gives a nonzero multiple of the angular face value, and this value
is nonzero by full algebraic independence of the angular residues.
Consequently one component of the gradient attains the polytope
minimum, so the coefficient of \(Z\) again vanishes. This argument
requires only the two conditions, including places where the
minimal order or ramification index exceeds one in magnitude.

Thus every component of \(Z\) maps into codimension at least two.
Write \(b:Y\to X\) for the birational map in Stein factorization over
the target. The intermediate \(X\) is normal finite, so these images
also have codimension at least two there. Then
\(b_*\mathcal O_Y(Z)=\mathcal O_X\). A candidate rational function
is regular at every height-one point downstairs, by the absence of
a pole on its strict transform, and normality suffices. Since \(D\)
comes from \(X\), the projection formula now shows that **every**
global section of \(H\) comes from one of \(D\) by multiplying by
the section of \(Z\). Global generation forces \(Z=0\).
In particular this use of the degree deficit can dispense entirely
with the numerical inequalities on mixed degrees.

But there is a base point. Delete an internal node of the Dynkin
tree. Strict dominance gives a facet whose face character is,
up to a monomial, a product of nonconstant Levi characters in
independent components. Choose a torus zero of each of two such
characters. The choices lift through the finite angular lattice
cover. Then the face value and all first derivatives vanish.
The constant section vanishes too in this toric chart since the
height is positive. At every point of \(Y\) above that base point
the pulled-back ideal is proper, contradicting \(Z=0\). This proves
(2). In particular the argument uses a strict weight through an
actual base point. The estimate need not be strict for base-free
systems.

## 3. From one effective cover to packets

For E6 and E8 here, an effective point is one packet. The same holds
in E7 for a root-lattice weight. For faithful E7 the packet field
is the quotient of the effective field by the twisted inversion
\(x\mapsto z/x\). This degree-two cover has no ramification above
a **general finite target divisor**. A fixed place with nonzero
torus orders is impossible, since the involution reverses those
orders. For zero torus orders, ramification would fix the residue
point in the torus, hence give one of a finite set of points
upstairs. Their images cannot dominate a divisor. Equivalently,
on a general line no finite point of the effective inverse curve
is fixed by this involution. This statement does not require
anything about fixed places over special higher-codimension targets.

It follows by restriction to a general line that the effective
finite ramification in the paired case is twice the packet finite
ramification. Thus for the packet count \(p\) in every case
\[
                         R_{\rm fin}^{\rm packet}>r p .                \tag{3}
\]

## 4. Comparing the normalized cycle indices

Here is the permutation estimate needed for arbitrary intransitive
projections. On \(p\) letters suppose a permutation fixes \(f\ge1\)
of them. Then the fixed fraction on \(j\)-subsets, \(1\le j<p\),
is at most \(f/p\).

Prove this by induction, peeling off a cycle of length \(l\ge2\)
and leaving \(m=p-l\ge1\) letters. The identity case is immediate.
A fixed subset must include or exclude the cycle. Except at
\(j=l,m\), every feasible residual subset is nonempty and proper.
By induction the fixed fraction is at most
\[
             \frac f m
             \frac{\binom{j}{l}+\binom{p-j}{l}}{\binom p l}
                       \le\frac f p .
\]
The inequality uses discrete convexity in \(j\), with maximum at
\(1,p-1\). At \(j=l\ne m\), also handling \(j=m\) by complement,
there are at most \(1+(f/m)\binom m l\) fixed subsets. This gives
the same bound since
\[
             \frac m p\binom p l-\binom m l
              =\frac m l\left(\binom{m+l-1}{l-1}
                              -\binom{m-1}{l-1}\right)\ge m .
\]
Indeed for \(m\ge l-1\) use \(l\) Pascal increments, each at
least one, and otherwise the first binomial alone is at least \(l\).
In the remaining case \(j=l=m\) the count is two and
\(\binom{2l}l\ge4l\) for \(l\ge3\), e.g. by induction. For
\(l=2\) the residual two letters must both be fixed, giving the
bound directly.

All powers of this permutation have fixed letters too. Averaging
their fixed fractions gives the fraction of cycles, meaning number
of cycles divided by set size. Therefore the normalized index
(one minus that fraction) is at least as large on the subsets as
on the letters.

For a derangement one can use a weaker uniform estimate instead.
If \(S\) is a random \(j\)-subset, the expected number of its
members moved outside it is \(j(p-j)/(p-1)\). This number is zero
for an invariant subset and at most \(\min(j,p-j)\) otherwise.
Thus more than half the subsets move, and their normalized index
is greater than \(1/4\).

## 5. Applying the comparison

Suppose the subgroup defining a coset cover has intransitive packet
projection in a selected entry. It stabilizes a nonempty proper
subset. Its coset action therefore maps equivariantly onto the
entire orbit of that subset, which is the set of **all** subsets
of its size by the full symmetric packet projection. The fibers
have equal size. Normalized index cannot decrease upon passing
from the subset action up to the coset action, by comparing
fixed fractions of powers.

The only possible affine inertia acting as a derangement on
these packets comes from the distinguished nonconical branch.
Indeed by the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md)
and the simply laced determinant result this accounts for the
interior divisorial branch. The other finite possibilities are
rational linear escape walls. At their general real points there is
a positive unramified inverse by strict convexity, coercivity and
the positive definite Hessian on the real logarithmic torus,
as in the [positive section proof](POSITIVE_CHARACTER_LIFT_THEOREM.md).
This gives a fixed letter for a wall meridian and hence a fixed
packet. Trivial projected inertia causes no problem.

If the distinguished branch gives derangements, its
[degree lower bound](HIGHEST_LINE_PULLBACK.md) alone suffices.
As explained in the ordered proof there are at least \(78h\)
finite points on the general line, with \(h=12,18,30\) respectively.
All components over the same unmarked divisor are Weyl conjugate,
so the derangement property is shared. The coset action then has
normalized finite ramification greater than \(78h/4>r\).

Otherwise compare each normalized index with that on the packets
using §4, and add over all finite values. By (3) the normalized
finite ramification is strictly greater than \(r\). This proves
(1) for intransitive projections. The transitive case uses the
counting argument in [the ordered proof](ORDERED_LOG_RAMIFICATION.md),
where each of the numerical lower bounds already exceeds \(r\).
This establishes the asserted strict finite estimate independently
of any contribution from infinity on the coset curve.
