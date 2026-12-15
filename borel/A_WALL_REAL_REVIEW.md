# Audit of the even wall determinant and its orbital consequence

I checked [the even-edge argument](A_WALL_EVEN_DETERMINANT.md)
and reconstructed the orbital step for a type \(A_{n-1}\) wall
with a single active interval of length at least two, \(n\ge5\).
The orbital step is valid whenever the stated unique reduced
critical-divisor hypothesis holds in this setting. In particular
one need not assume a unique ramified packet over a branch point.
The even-label case has a simplification. **There is no paired
effective inversion in that case.** For completeness §4 checks
the transfer also for genuinely paired intervals of other
parities. These are project deductions, using the trace and
character formulas and the indicated earlier results.

## 1. The edge jet

Let \([a_0,b_0]\) be the active interval. In the standard
letter coordinates the lowering roots on its left and right
are respectively \(e_j-e_{a_0+1}\) for \(j\le a_0\) and
\(e_{b_0}-e_j\) for \(j>b_0\), with ordinary simple roots
in between. If \(\lambda_i\) are the centered coordinates
of the highest weight, its coefficients are \(\lambda_j\)
on the left, \(-\lambda_j\) on the right and the ordinary
partial sums at interior nodes. They are positive and
constant within each group. Differences of lowering roots
recover the missing simples, so this is an integral basis
of the root lattice. Arbitrary choices of the free letter
at a position agree by inactive permutations.

At an active edge of label \(2a\), write \(x\) for its free
letter. For \(S=1+x+\cdots+x^{2a}\), the zeroth, first
and second logarithmic moments at \(-1\) are respectively
\(1,a,a(2a+1)\), so \(D_x^2\log S=H=a(a+1)\).
The sibling ratio \(S_{2a-1}/S\) has ordinary derivative
\(a\) there. The neighbor ratio \(1+x\) has derivative
one. Only those ratios vanish.

Here is why the second derivatives require no additional
numerator terms. In the positive-root sum for a shifted Weyl
deficit, the first use of the simple reflection at a neighbor
has coefficient at least three on that neighbor's ordinary
simple root. The preceding simple reflections do not change
that coefficient and all subsequent root contributions are
nonnegative. This ordinary coefficient is precisely total
degree in the neighbor's lowering letters. Thus through
degree two at that group, only the shifted parabolic numerator
omitting that neighbor contributes. Its inactive factors
cancel their denominator. The remaining denominator roots
using these letters are intervals, with a single letter at
each position. On the face retaining the center and adjacent
positions they give, for each neighbor letter \(y\),
\(1-y\) and \(1-yu\) for each center letter \(u\).
With two neighbors there are also \(1-yxy'\) for opposite
neighbor letters. Their negative logarithms give diagonal
\(1+x^2=2\), zero mixed coefficient within a neighbor
group, coefficient one between sibling and neighbor and
coefficient \(x=-1\) across opposite groups. On the center
chain the complete function of degree \(2a\) gives diagonal
two and mixed coefficient one between siblings since
\(S_{2a-2}(-1)=1\) and the linear terms vanish.

To check the determinant extraction write \(r=n-1\),
\(m\) for the number of vanishing letters, \(u=r-1-m\).
In the bordered determinant of the log Hessian, eliminate
the free entry \(H+O(\epsilon)\). The leading mixed entries
to the \(m\) slots are \(-\epsilon\kappa_jp_j\) because
\(D_x=x\partial_x\) at \(x=-1\). The ordinary block is
\(\epsilon\operatorname{diag}(p_{\rm ord})+O(\epsilon^2)\),
with off-block entries \(O(\epsilon^2)\) to the \(m\) slots.
Its Schur correction to their order-two block is therefore
of order at least three. The bottom corner has order at
least \(-1\) after elimination, so its product with the
full order-two determinant is later than its bordered
minor by at least one. The bottom column retains the
nonzero limiting heights up to sign. Consequently the
initial at degree \(u+2m-2\), after removing the ordinary
directions and then setting them to zero, is
\(H b^t\operatorname{adj}(B)b\) in the lowering basis,
where \(B\) is (1) there. Its \(h^{m-1}\) coefficient
divided by \(H\) is \(E\ne0\). This includes \(m=1\),
using the adjugate of a one-by-one matrix.

The lowest order in transverse variables alone is \(r-2\).
The coefficient omitting a vanishing slot has order exactly
\(m-1\) at \(x=-1\). Since the residual product \(A\)
has nonzero edge restriction \((1+x)^{\ell_i}\), division
at this transverse order forces \(\ell_i\le m-1\).
It bounds the complementary total initial degree by
\(r-2+m-1-\ell_i\), while the pure \(h\) term bounds
the initial degree of \(A\) by \(\ell_i\).
These bounds sum to \(u+2m-2\), forcing equality.
The initial factor of \(A\) is monic in \(h\).
It is therefore coprime to all removed direction variables
and survives with its degree on every specialization used
next. This last fact is needed before setting several of
the directions to zero.

## 2. The shortened determinant

For any listed \(l\), setting \(p_l=0\) zeros row and
column \(l\) of \(B\). Only the cofactor \(b_l^2\det
B_{\widehat l}\) survives. Factoring \(\kappa_jp_j\)
out of each remaining row gives precisely (2) of the
edge proof. The monic factor cannot disappear when
these products are removed.

For a single group with constant \(\kappa\) and
off-diagonal \(q\), the translation \(w=h+q\sum p_j/\kappa\)
gives \(wI+c\operatorname{diag}p+e\mathbf1p^t\),
\(c=(4-2q)/\kappa,\ e=q/\kappa-\kappa/H\).
At \(w=1\) the mixed coefficient between any two slots
differs from the product of the singleton coefficients
by \(-e^2\ne0\), excluding all disjoint multiaffine
factorizations. The only additional homogeneous factor
could be \(w\) itself, possible just at size \(4H\)
for neighbors. This size must not be silently discarded.

For mixed groups, the distinguished diagonal slope at a
single slot has magnitude \(A_j=4/\kappa_j-\kappa_j/H\).
On siblings the equation \(A_j=1\) would require
\(a^2-2a-4=0\), impossible for integral \(a\).
The remaining possible coincidences with other slots
are excluded by the same-sign and opposite-sign entries
of the table. At any pair across groups the discriminant
in the two directions cannot be a square. For opposite
neighbors this reduces to \((5-1/H)^2>(1+1/H)^2\).
For a sibling and neighbor subtract the square criterion
\(a/(a+1)^2\) from
\[
 (4/a-1/(a+1)-1)(4-1/H-1/a).
\]
The result is positive for \(a=1,2,3\). For \(a\ge4\)
the first factor is negative and the second positive.
Thus a common irreducible factor captures the distinguished
roots on all axes. Under a two-variable specialization this
uses the monic irreducible quadratic, since all the remaining
slots give only undistinguished roots on those axes.

Any other monic factor under a deletion still leaving
mixed groups has to be the extra row's linear factor,
by induction from the two-slot calculation. If both groups
repeat, the two choices of deleted group prescribe
incompatible coefficients at a common retained neighbor
slot. If only one repeats, of size \(l\ge2\), deletion
of each repeated slot forces the candidate
\(w+t p_*/\kappa\), with \(t=Q_{j*}\).
At \(p_*=0\), testing \(w=0\) gives nonzero determinant
unless \(c+le=0\) or \(t/\kappa_*=q/\kappa\).
The latter equality means repeated siblings at \(a=1\),
when the whole matrix is the single-group matrix with
\(q=\kappa=1\). At \(c+le=0\) the unshortened mixed
calculation at all directions one has a repeated block
with kernel generated by \(\mathbf1\) and nonzero
couplings in both directions to the last slot. This
makes the whole matrix invertible at the candidate root.
Thus mixed irreducibility does include the case of
\(4H\) indistinguishable adjacent slots.

## 3. Trace pole and the endpoint

With two groups one can delete a direction leaving
a mixed list or a singleton. Hence a positive-degree
monic divisor of \(R\) has degree \(m-1\), and \(R/E\)
would be polynomial. I obtain its next coefficient by
expanding \(\det(hD+B_0)b^t(hD+B_0)^{-1}b\) at infinity,
where \(B_0=B(0,p)\), \(D=\operatorname{diag}(\kappa p)\).
It is
\[
 \operatorname{tr}(D^{-1} B_0)-
             \frac{b^tD^{-1}B_0D^{-1}b}{b^tD^{-1}b}.
\]
On the pole \(b^tD^{-1}b=0\) impose fixed, opposite,
nonzero values of the two partial sums. When a group
repeats, two of its reciprocals can vary at fixed nonzero
sum, giving a nonconstant sum of directions. The coefficient
of that sum in the numerator is a nonzero multiple of
the difference of its two group coefficients as in §3
of the edge proof. A repeated neighbor always works.
For a repeated sibling this difference is \(1/a-1\).
The outstanding case at \(a=1\) with one neighbor gives
\(Q=I+\mathbf1\mathbf1^t\). On the pole the numerator
is \(2\sum b_i^2+(\sum b_i)^2/2>0\).

For singleton groups of heights \(b,c\) I substituted
\(p_2=-\kappa_1c^2p_1/(\kappa_2 b^2)\).
Opposite neighbors yield \(6(b^2+c^2)-(1+1/H)(b+c)^2>0\).
For sibling first, neighbor second, the numerator becomes
\[
 (4/a^2-1/H-1/a)b^2+
 (4-1/H-1/a)c^2+2(1/a-1/H)bc .
\]
It is positive since \(c>b\): in ordinary simple
coefficients the two positions have heights \(2b,c\),
and the positive neighbor label is \(2c-2b\) minus the
nonnegative next height. These exclusions settle all
positions with two groups.

Only an endpoint without siblings has one group. A
single adjacent slot gives \(\ell_i=0\) immediately.
Otherwise the receiving position has two groups and
its own edge degree is zero. On the two-node face of the
residual orbit polytope the vertices in ordinary deficits
are \((0,0),(\ell_i,0),(\ell_i,\ell_i)\). There is only
one monomial of neighbor degree \(\ell_i\). Its coefficient
is one by centered Weyl invariance, with no sign twist
since the identity is not a zero of \(J\). Thus the monic
initial at \(x=-1\) specialized to this one direction has
constant term \((-1)^{\ell_i}\). After first deleting a
different slot the specialized shortened polynomial is
\(h^{m-2}(h+4-1/H)\). A positive monic divisor with the
required constant would have to be \(h-1\), impossible.
This covers \(m-1=4H\) too.

## 4. Orbital transfer, including the paired case

Let \(M=Q+\mathbb Z\lambda\) and \(q=[M:Q]\).
For a self-dual type A weight,
\[
 \sum_{i=1}^{n-1}i d_i=
      \sum_{i<n/2}n d_i+
      \begin{cases}(n/2)d_{n/2}&n\text{ even},\\
                         0&n\text{ odd}.\end{cases}
\]
All-even labels therefore give \(q=1\) whenever the
weight is self-dual. A non-self-dual weight can have
even \(q\) without any effective inversion pairing.
The [deck classification](UNIVERSAL_TORUS_DECK_THEOREM.md)
allows pairing only at self-duality and \(q=2\).
The following argument applies also to that case for
other labels on a single active interval, subject to
the required critical-divisor hypothesis.

### Scalar orbital identities

Work on the effective torus. In the paired case
\(n\) is even, \(r=n-1\) odd, and \(k=r-1\) is even.
Otherwise take \(k=r\). Thus the invariant logarithmic
\(k\)-forms descend through any effective pairing.
Given an orbital on packets, lift the relation to
all effective inverse points. For a marked inverse,
the sum of an invariant log form over related inverses
is rational on the marked torus by Galois descent.
At every divisorial valuation the sum has at worst
logarithmic poles. At a torus prime its mates have
finite target. Any escaping mate has leading angular
coordinates on the singular locus of its proper face
in dimension \(r-1\): the leading face gradient is
zero and pairing with the nonzero supporting velocity
forces the face character to vanish too. The face is
reduced by its geometric edge strings. Thus at most
\(r-3\) independent angular differentials survive.
Since \(k-1\ge r-2\) every residue is zero. Interior
mates give regular forms. The log bounds and vanishing
descend through a common finite extension by the
ramification-index rule in characteristic zero.
The coefficients in the invariant log frame are
Laurent polynomials with no coordinate boundary poles,
hence constants. This is the argument of the
[logarithmic trace proof](BLOCK_LOG_TRACE_THEOREM.md).

The constant action on invariant forms is scalar as
follows. Top degree has dimension one. For the paired
case choose an orthonormal frame for the trace metric.
Write \(H_t\) for the log Hessian. Differentiating
the equal-output equations and taking complementary
minors gives, for some constant matrix \(P\),
\[
    \sum_{s\ {\rm related\ to}\ t} H_s^t/\det H_s
                         = P H_t^t/\det H_t .
\]
The right side is symmetric as a rational identity.
At \(t=1\) its Hessian factor is a nonzero scalar
matrix. Hence \(P\) is symmetric and commutes with
every \(H_t\), so also with every weight projector
\(\mu\mu^t\) by character coefficient comparison.
For a self-dual wall interval neither end node can be
active, since otherwise both ends would be active.
For every active interior \(i\),
\[
  \|\lambda\|^2\ge d_i^2\,i(n-i)/n>d_i^2,\qquad
          (\lambda,s_i\lambda)=\|\lambda\|^2-d_i^2>0.
\]
The first inequality uses positivity of the inverse
type A Cartan matrix and \(n\ge5\). Thus the orbit
\(W\lambda\) is connected by nonorthogonal pairs,
by successive simple reflections in a word read
as successive right multiplications. Commutation
makes their lines eigenspaces with one common
eigenvalue. They span the full space, so \(P\)
is scalar. Division by the number of effective
points per packet now gives the scalar identities
on packets. This proof avoids a general Hessian
generation assumption in the paired case.

### A residue supported on a genuine folded pair

Write the positive lowering heights as \(a_i\),
\(H_0=\sum a_i\), \(A_i=q a_i\), \(L=\sum A_i\).
Here \(H_0>1\). For the all-even wall even a single
active simple coefficient exceeds one by
\(2i(n-i)/n>1\). More generally an active interval
of length at least two contributes at least
\(2(n-1)/n>1\) to the sum of the active simple
coefficients. Take the scaled target of
[the orbital argument](DOUBLE_TRANSITIVITY_THEOREM.md),
\[
  \epsilon^{-H_0}(\lambda+\epsilon c u),
  \qquad u=-\sum_i a_i b_i\beta_i ,
\]
with \(b_i\) general modulo common translation and
the trace multiplier suppressed. For lowering letters
\(x_i=t^{-\beta_i}\) of order one write \(x_i=\epsilon X_i\)
to first order. The radial equation fixes the leading
coefficient of \(t^\lambda\) to one. The remaining
equations and the **effective** lift relation are
\[
      X_i=a_i(z+c b_i),\qquad \prod_i X_i^{A_i}=1.
\]
The integers \(A_i\) need not be relatively prime.
Even for a disconnected product level the all-ones
velocity is transverse since \(L>0\). For the
polynomial \(\prod_i(w+b_i)^{A_i}\) the nonzero
critical points are simple for general \(b\) by
interlacing on distinct real letters. Their values
are pairwise distinct up to sign by differentiating
the log ratio in the free \(b_i\). This derivative
uses \(A_i/(w+b_i)\) at a critical point and is
unchanged by simultaneous translation. Thus a general
nonzero critical level selects one double root of
the whole product equation at a nonzero \(c_*\),
including if the product is a perfect power. This is
a transverse fold since \(z=cw\) extracts the nonzero
factor \(c^L\).

A competing chamber gives nonnegative orders of all
its lowering letters. If its vertex height exceeds
\(H_0\), the same reduced-face dimension bound kills
its log residue. At equality with any order greater
than one, set that variable to zero in the normalized
polynomial gradient. Its projectivization in the
other \(r-1\) lowering variables agrees with the target
chart to first order. The target direction is general,
so this map is dominant and generically finite: a
polynomial relation would force its initial homogeneous
part zero in every direction. Over the generic exceptional
divisor of the blowup at the target direction \([\lambda]\)
the residue fields in that finite extension are algebraic
over the projective direction field. If a retained
coordinate has order \(l/e\), dividing its \(e\)-th
power by the \(l\)-th power of a nonzero chart parameter
proves its leading coefficient is \(c^{l/e}\) times
a function algebraic over the direction parameters.
The omitted coefficient is recovered up to constant
roots and a power of \(c\) by the leading radial equation
and the effective lift relation, since its height is
positive. These residues are unchanged around finite
nonzero \(c_*\). This step needs nonnegative powers
of all lowering variables in the **character**. It
does not require nonnegative powers in the alternating
numerator before cancellation.

At equality with every order at most one they are all
one. Equal Weyl lengths permit just the same or opposite
vertex. The stabilizer of a vertex merely permutes
the lowering letters. For the opposite vertex, present
only at self-duality, inversion changes the leading
radial sign and hence replaces 1 by \((-1)^q\) on the
product level. For \(q=1\) no collision occurs at the
chosen \(c_*\). For \(q=2\) these sheets are precisely
the twisted-inversion mates. Their log forms agree
since \(k\) is even. There is no extra independent
pair to count.

Taking a logarithmic residue contracts with the all-ones
order vector. The resulting forms span all invariant
\((k-1)\)-forms tangent to the product level by the
transversality just checked. At the simple fold choose
one with nonzero contribution from the kernel direction.
Its two inverse expansions have opposite square-root
singular terms. The residue difference after continuation
in the coefficient field is therefore a nonzero multiple
of \(e_P-e_Q\) on packets. The orbital scalar identities
survive extraction and continuation. Each orbital and
its transpose thus preserve that line, so the orthogonal
projector onto it commutes with all orbitals. The
associated transposition preserves every orbital.

The local pair is an actual folded pair. The transverse
linear equations are independent modulo the leading
radial coefficient and leave only \(z\) on the leading
product level. The simple double root with nonzero
\(c\)-derivative persists by implicit elimination at
small nonzero \(\epsilon\), after clearing denominators.
At a nearby regular \(c\) the two simple Puiseux
lifts are precisely the two points of this neighborhood.
A path staying in the disk to the nearby branch avoids
other omitted values on its punctured part and retains
these sheets. No claim that the actual meridian fixes
other packets is needed. Varying \([u]\) and \(\epsilon\)
gives a nonconical branch since the projective target
direction leaves \([\lambda]\) to first order in the
arbitrary direction \([u]\).

### Propagation

Assume now \(J\) is reduced and irreducible. A
general branch point has a finite neighborhood by
[conical escape](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
The ramification index is two at the generic prime by
the simple Jacobian. Connectedness of its smooth open
locus over the smooth general branch transports any
ramification point to any other by a path, and nearby
base paths transport the corresponding unordered pairs
of sheets. The possible twisted inversion has isolated
fixed points, so does not identify the two local sides
in one packet. Thus every exchanged pair of the branch
meridian is an edge of the graph of orbital-preserving
transpositions. The same holds for conjugates.
[Conical inertia](CONICAL_INERTIA_THEOREM.md) gives
transitivity of their generated subgroup using the
étale section at the identity. The graph is connected,
so the whole symmetric group preserves the orbitals,
proving double transitivity. This last conclusion
does not place the individual transpositions in
monodromy.

As a separate check of the alternative adjunction
argument, disconnected graph components give a
Weyl-stable intermediate field strictly above the
target, since transport under the Weyl group permutes
orbitals. The actual folded pair is in one component,
so the intermediate ramification index over the target
at that restriction is one and the source has index
two over the intermediate field. Both first-coordinate
extremal faces of the weight hull have dimension
\(r-1\): deletion of either end leaves a connected
active representation on the remainder. Each face
supports \(r\) linearly independent weights since the
supporting height is nonzero. The squared determinant
sum has positive coefficients there, giving the full
width of \(rP\). This contradicts the strict interior
width bound in [type A adjunction](A_WALL_ADJUNCTION.md).
The first connectivity proof above is independent
of adjunction.


## 5. Separate audit of the fourth-root step

I checked the extension in [the nonreal-edge note](A_WALL_COMPLEX.md)
§§8–9. This section uses that note's local notation and accepts its
reduction to the single immediate red pair with \(n\equiv1\bmod4\),
\(n\ge5,\ \zeta=i,\ M\equiv0\bmod4,\ a=2(n+2)\). Neither this
resonance nor its exclusion is needed for the all-even theorem.

### Terms surviving the earlier block

For a selected analytic factor the last pair supplies exactly one
remaining root with order \(n-1\). Monic preparation of the factor
thus gives a root analytic in the unscaled variables. Write \(p,q\)
for the two directions and \(z\) for all others. I computed the
shear at fixed \(w=f\) by differentiating its implicit inverse \(X\).
Since \(f_j=-B X'_j\), \(f_{Xj}+f_{XX}X'_j=B'_j\), the new
angular and mixed blocks of the unnormalized Hessian, with the
vertex monomial suppressed, are
\[
 -B X''+w vv^t,\qquad B'-(B-\alpha w)v,
 \qquad v=A+\alpha X'.
\]
Here \(B=f_X\). These identities account for the derivative of the
vertex monomial. One cannot treat this as Hessian covariance under
the nonlinear coordinate change. Restrict by the mixed column
as in §8, leaving the pair direction \(r_0\). The inverse pivot
is a unit. Either angular vector in this restriction has \(v\)-value
of positive order. A pair derivative of \(X_0=X|_{w=0}\) costs at
least \(n\) in the pair, while a derivative of the coefficient
of \(w\) costs at least one. Hence every coupling back to the
angular pivot costs \(n\). Against \(r_0\) the two terms of
\[
                   -B_0 X_0''+w(\log B_0)''
\]
suffice through order \(n+3\). The \(w\)-coefficient of the
inverse, \(1/B_0\), gives the negative gradient square canceled
by the restricted outer product. The least discarded order is
\(2n-1\), safely above \(n+3\) even at \(n=5\).

Over the earlier direction field the earlier inverse has no
pair-variable denominators in its Laurent coefficients. Factoring
out the column orders leaves a triangular reduction whose diagonal
blocks involve no pair variables. Its poles in the common scale
cost at most \(n-1\). Thus for truncated \(w\) with pair degree
at least \(n-1\), a correction via two mixed entries has pair
degree at least \(2n\) at the orders in question. Restoring
\(w_j\), \(n-1\le j\le n+2\), changes a mixed or earlier entry at
order \(j+1\) at earliest. The vector change multiplies a block
of positive order. The corresponding correction through one
mixed entry costs \(j+2\) or more, through the earlier inverse
at least \(j+3\). Thus at order \(j+1\) only
\(a^2(1+i)(p+q)w_j\) is new, while all terms already present
have pair degree at least \(n\). Induction proves the pair degree
hypothesis at each stage. This justifies extraction of pure pair
terms in the scalar equation, including when the earlier inverse
has poles of the full order \(n-1\).

### A symmetric parameter for the obstruction

Expansion of the four-letter alternant at its last two columns
uses the pairs of exponents \((1,0),(n+1,0),(n+1,1)\) through
degree \(n+3\). Its normalized numerator is
\[
     1-x^M+(x^{M+n}-1)h_n-(x^{M+n+1}-1)pq h_{n-1},
\]
where the two functions are in \(p,q\). The remaining choices
cost at least \(n+M\). At \(x=i\) the ratio of the latter
coefficients before the minus sign is \(1+i\).
This confirms both terms of (7) after the indicated rescaling
\(P=(1+i)p,\ Q=(1+i)q\).

For an independent way of computing the obstruction, keep the
exact rational denominator \(D(T)=1-T+T^2/2\) and put
\[
 g(T)=-TD'(T)/D(T),\qquad
 \phi(T)=a^2Tg'(T)/(a-g(T))^2 .
\]
Instead of recursively solving for \(Q\) in powers of \(P\),
use \(\phi(P)=z,\ \phi(Q)=-z\). This parametrizes the required
smooth zero branch since \(\phi'(0)=1\). The exact and truncated
versions agree to the necessary order. Lagrange inversion gives
\[
 P=z-\frac{2z^2}a+\frac{3a^2+10}{2a^2}z^3+
                  \frac{2a^3-11a^2-14}{a^3}z^4+O(z^5).
\]
Set \(Y=-Q/P,\ \mathcal D=Y\partial_Y,\ R=(1-Y^{n+1})/(1+Y)\)
and \(u=a-g(Q),\ v=a-g(P)\). After division by \(P^n\),
the numerator contraction equals
\[
 \begin{aligned}
 &u^2\big(n^2-P(n+1)^2\big)R
 -2u(u+v)\big(n-P(n+1)\big)\mathcal D R\\
 &\hspace{10mm}+(u+v)^2(1-P)\mathcal D^2R+P u^2(n+1)^2 .
 \end{aligned}
\]
The last term restores the absent \(j=0\) coefficient of
the second sum. Here \(u,v\) multiply the Hessian after
differentiation. If \(R=\sum b_j(Y-1)^j\), then
\(b_0=0,\ 2b_j=-\binom{n+1}j-b_{j-1}\) for \(j=1,\ldots,5\).
The first two nonconstant coefficients are \(C,2nC/a\) with
\(C=a(n^2-1)(a-2(n+2))\). At resonance the cubic coefficient is
\[
 \frac{(n+1)(24n^5+166n^4+334n^3+109n^2-207n-84)}{3(n+2)}>0.
\]
Thus the obstruction survives even without the earlier variables.
The full determinant cannot regain analyticity through a pivot
correction. The companion controls use interlacing for the
five-letter weight multiplicities. I checked the interval for
the two-letter row and the compressed height \(2(d+e-\mathrm{mean})\),
as well as that total-degree truncation before dividing by the
initial transverse monomial leaves the required root coefficients.
For \((0,43,8,0)\), the common height is \((86+24)/5=22\) and
the shifted labels are \(44,9\), realizing the resonance.

## 6. Local checks and scope

Run [the independent script](tools/check_a_wall_real.py) with

    python -B tools/check_a_wall_real.py

It uses Schur branching to check 608 edge charts and 7,788
ordinary second entries, then full weight moments in 48 signed
direction determinant checks. The shortened single-group
exceptions at \(4H=8,24,48\) and their mixed coupling are
included. Exact critical-level tests include disconnected
product levels and self-dual central-order-two hypotheses
outside the even-label theorem. The all-\(n\) calculation above
is run by the same script. These are local checks. The separate
orbital propagation uses the geometric hypotheses of §4, and
no arbitrary-label classification follows from the fourth-root
exclusion alone.
