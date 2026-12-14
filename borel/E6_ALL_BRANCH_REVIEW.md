# Independent audit of the E6 packet argument

I checked the [width implication](E6_ALL_BRANCH.md) on its stated
45 multiactive supports. I find the implication justified, subject
to the specified determinant and group-theoretic inputs. In particular
the two vertex charts for a self-dual weight give **opposite radial
signs and the same angular target**. The reciprocal-mass specialization
must be applied to a family of pairs, with the second point allowed
to leave the torus. It passes that test.

This is an internal mathematical check. The trace construction is
[Kostant–Michor](https://arxiv.org/abs/math/0109066) and the weight
formula is [Rogers](https://arxiv.org/abs/1701.01538). The finite
doubly transitive list is a published input as specified in the
[configuration argument](REGULAR_ALTERNATING_THEOREM.md). The local
specialization, transfer and numerical bounds here are deductions.
I use the project's [D5 half-spin result](SPIN_MINUSCULE_MONODROMY.md),
[scalar stabilizer](WALL_FOLD_FUNDAMENTAL.md),
[conical inertia](CONICAL_INERTIA_THEOREM.md),
[adjunction](WALL_ADJUNCTION.md) and [E6 oddness](WALL_FOLD_E6_PARITY.md)
as inputs. The [vertex](E6_ALL_VERTEX.md) and [width](E6_ALL_SIEVE.md)
proofs are separate obligations when applying the implication.

## 1. Which labels and signs are selected?

Keep the notation of the main note, with \(D\) on positive deficit
exponents. Write \(R=\epsilon^H t^\lambda\). Then
\[
 \epsilon^H F(t)=R\{\lambda+\epsilon(\lambda U-W_1)+O(\epsilon^2)\},
 \qquad R^q=z^{-q\lambda}.
\]
The positive vertex has \(R(0)=1\). At the opposite vertex put
\(s=t^{-1}\). This is a vertex in the same orbit precisely in the
self-dual case. Here \(2\lambda\in Q\), whence \(q=1\). Since
\(F(s)=-F(t)\), the target for \(s\) has leading term \(-\lambda\)
and complementary term \(+\epsilon Y\). Thus \(R_s(0)=-1\) and
the complementary equation is still \(\bar W_1=Y\). The signs
are \(\eta^g=1,-1\) respectively for \(z^\nu=\eta\). The sign
cannot be absorbed by identifying opposite inverse points. They
have opposite growth. In the order-three case the equation for
\(R\) selects exactly one lift of a root point. Hence the count
is \(t_0 g\) connected slices, each of degree \(m\).

A nonconical prime divisor in \(Y\)-space has radial direction
transverse at a general point. Its product with the simultaneous
scaling parameter therefore dominates \(Y\)-space. This permits
general angular targets in the separation tests **while the
radial level moves**. Scaling both putative inverses changes their
radial levels by the same factor. In particular their ratio stays
constant.

## 2. Defining attachments

For the coordinates in (3) the logarithmic derivative is
\[
 \frac{R_u}{R}=\sum_i\frac{A_i^2}{B_i}
    -\sum_h\frac{(A_h^*)^2}{T_h}
    +\sum_h\Big(\frac{A_h^*}{n_h}\Big)^2
       \sum_l\frac1{r_{hl}}.
\]
A given \(B_i\) can cancel **only once** even when it is the
denominator for several singleton arms. Two distinct arms cannot
share the same parent set of cardinality at least two since the
diagram is a tree. The offsets in the numerators are otherwise
general. This gives the degree in (4).

If a defining sum is zero then all its attached masses vanish.
For general offsets there is just one parent \(i\). A second
vanishing sum at that parent or a further singleton arm there
forces zero angular output on some arm. At the remaining allowed
cancellation,
\[
 r_{hl}=p_i\Big(\prod_{h'\sim i,\ h'\ne h}F_{h'}\Big)x_{hl}.
\]
All these entries are nonzero and the common factor is locally
recovered by taking the \(n_h\)-th root of their product. This
also reconstructs \(p_i\) across \(B_i=0\). The root ambiguity
changes the centered lift only. In the derivative above the two
singular terms cancel. Another arm with \(T\ne0\) gives a
nonconstant sum of reciprocals in independent offsets. If there
is no other arm, vary a remaining active mass. Hence the canceled
point is generically unramified. A zero \(T_h\) with nonzero
defining sum would give zero angular output.

Away from the cancellations, differentiating the critical equation
in a trace-zero offset gives the difference of two inverse squares
up to a nonzero factor. The offsets are distinct. Three or more
entries cannot have equal squares, and equality for two would
require their sum to vanish. This proves generic reducedness.
Projection of the critical hypersurface to the offsets is
generically finite and separable on each dominating component,
so its derivative in \(u\) is generically nonzero. The fold
therefore is simple. Restricting its radial level is transverse
by the scaling direction.

If critical values have constant ratio, their log derivatives
coincide, so \(r_l r_k=r'_l r'_k\) for every pair on the same
arm. At size at least three, differences of these equations
recover each \(r_l\). At size two, unequal arguments require
\(T'_h=-T_h\) simultaneously. The common value of \(u+u'\)
then requires identical parent sets by generality. With a
single shared set there is an unattached active node, using the
tree condition, the multiactive assumption and the maximal
valence three. Vary its independent offset to obtain \(B_i=B'_i\),
again impossible. Offsets may be varied before taking the
translation quotient since translating in the \(A\)-direction
just shifts \(u\).

## 3. Specialization to angular identity

Here balanced 16 is set aside. At angular identity, the covariance
of \(e_k\) on the trace-zero subspace is \(k(n-k)/(n(n-1))\)
times the Euclidean form, by sampling a uniform \(k\)-subset.
This gives the two nonsquare covariance ratios \(3/2,4/3\).
The two D4 covariances agree by triality. For at least three
masses no nonzero constant linear relation holds identically on
\(\sum a_i^2/B_i=0\). In reciprocal coordinates each coordinate
hyperplane can be met away from the others. For two masses the
vectors \(B,a\) are independent. This proves invertibility of the
full second moment at a general such point. Real nonzero masses
on the reciprocal hyperplane give
\(-\sum a_i^3/B_i^2<0\), so the restricted null direction is
transverse. In the notation of (6), \(Z=M_1^{-1}\lambda\)
annihilates \(\lambda\) there and \(Z\cdot W_1=H\).

Suppose two critical inverses over a general nonconical branch
persist. By the initial-component hypothesis the first coordinate
of the family of scaled pairs dominates the component through
this fold. Indeed the branch on a radial slice has dimension
four, and simultaneous scaling moves the slice. The same
argument for the second coordinate allows avoidance of the
zero masses on the generic pair. Tangency gives
\(M'_1 Z\in\mathbb C\lambda\). Pairing with the active indicator
fixes its coefficient to one. This does not require inversion of
\(M'_1\).

**What may escape.** Properly compactifying the second coordinate
and taking a curve through the chosen limiting pair allows
angular poles and finite lifts of its normalization. In particular
one cannot assume that both members initially approach the angular
identity. Differentiating \(U'-U=H\kappa\) and using the constant
radial ratio gives
\[
 H d\kappa=W_1\cdot d\log(y/x)+\kappa\lambda\cdot d\log x.
\]
The first point is a torus unit on this curve. If \(\kappa\) has pole order \(m>0\), the
right side has pole order at most \(\max(1,m)\). The left would have order
\(m+1\). Thus \(\kappa\) is bounded, and the residue forces
\(B\cdot\operatorname{ord}(p')=0\). The radial equation supplies
the independent row \(a\) for two masses. With at least three,
choose the specialization avoiding the countably many nonzero
algebraic-coefficient linear forms. Hence every centered active
letter is a unit. In particular every attached product stays
bounded.

In 15 and 125, for the extra singleton let \(m'\) be its
normalized first moment and \(L=B'_i m'\) its output.
Subtracting \(m'\) times the parent row from the singleton row
of \(M'_1 Z=\lambda\) gives
\((a_i-LZ_h)m'=-B'_i Z_h\). The coefficient tends to \(a_i\)
and \(Z_h\) tends to zero. Thus the extra letter tends to a
sign and its sum stays a unit.

For a main angular pole the sorted valuations have a strict gap
with negative partial sum. If all elementary degrees occur, the
elementary sum at the gap would have a unique pole term. Otherwise
there are at most two contributing parents at highest pole order.
The face sums vanish individually by boundedness. Their angular
gradient contributions sum to zero both directly and with
coefficients \(a_i/B_i\), by the two moment equations, since
all angular entries of \(Z\) tend to zero. These coefficients
are distinct. Each face thus has a stationary torus zero. This
is impossible on a D4 cross-polytope face by affine independence.
For the elementary faces it reduces to a monomial times a
linear sum or \(e_2\) on a tied set. At a zero, homogeneity
recovers the radial derivative. Vanishing of every ordinary
derivative of \(e_2\) would make each tied letter equal to their
sum, impossible for at least two nonzero letters.

**The limit inside the torus.** The active rows now give
\(B'=B\). The two gradient sums with coefficients \(B\) and
\(a\) force separate stationarity after grouping equal attachments,
except for 126. There the three gradients span at most one
dimension. Nonstationary \(e_1,e_3\) give an affine relation
between each \(x_l\) and \(x_l^{-1}\), leaving at most two
values. Varying their ratio with fixed multiplicities makes the
positive product \(\prod P_i^{a_i}\), after clearing denominators,
a nonconstant Laurent sum. Its derivative has finitely many
zeros, all algebraic. A very general \(B\) rules out the resulting
nontrivial linear relations. With a defining or dual factor the
stationary tuple is constant. In D4 the vector gradient forces signs,
and nonzero half-spin forces a common sign. On 13 the remaining
possibility for stationary \(e_2\) is proportional to
\((1,1,1,-2,-2)\). Its normalized modulus
\(5/4^{2/5}\) differs from 10. The constant parent fixes the
modulus of one centered letter and the radial equation fixes
the other, excluding this possibility.

Thus the limiting points coincide in root coordinates. The
radial ratio excludes the opposite sign. For equal sign, the
map restricted to its critical locus near an ordinary fold is
locally an embedding. Hence two distinct critical points cannot
coalesce there over identical outputs. This closes the comparison
on the leading systems.

## 4. Balanced 16 and angular counts

I independently recovered the quotient lattice from the cubic
surface model. Use the negative intersection form on \(H,E_1,
\ldots,E_6\). The chain nodes \(1,3,4,5,6\) have simple roots
\(E_i-E_{i+1}\), and node 2 has \(H-E_1-E_2-E_3\). The
[checker](tools/check_e6_all_branch_review.py) uses the 15
differences, 20 triple classes and \(2H-\sum E_i\). On the
D4 subspace the ordered nodes \(2,3,4,5\) are
\(t-u,r-s,s-t,t+u\) in orthonormal coordinates \(r,s,t,u\).
Double the four projected coordinates after the orthogonal
map \(I-\mathbf1\mathbf1^t/2\), then append
\([\alpha_6]\gamma-[\alpha_1]\gamma\). The matrix has primitive
kernel generator \((2,2,3,4,3,2)\). Its maximal minors have gcd
16. Its image consists of integer vectors of common parity
since it lies in that lattice of index 16. This is \(2P(D_5)\).
The 16 first roots give every sign vector of product \(+1\)
exactly once.

In particular there is no hidden isogeny in the half-spin model.
The cited D5 inputs give degree 148 and scalar branch stabilizer
\(\mu_4\). A homothety \(c\) on the angular target takes the
unit slice to radial level \(c^4\). Equal branch divisors thus
force equal levels, including when both signs are considered.

For the uniform degree lower bound, setting \(B_i=a_i\) makes the
Schur complement the weighted logarithmic Hessian of the angular
characters. The scaling vector then solves \(M_1\ell=\lambda\),
so nonsingular angular stationarity gives étale points of the
zero fiber, \(H_0\) per angular root tuple.

* For the tuple with one exceptional ratio \(s\) we have
  \(e_k=\binom nk D_k s^{-k/n}/n\). Varying two ordinary letters
  inversely verifies the transverse coefficient in §4. At a
  zero of \(\sum b_k k(n-k)/D_k\) the terms in \(1+s\) cancel,
  leaving a positive transverse coefficient. The ratio root
  between adjacent poles is simple by strict decrease. Its
  distinct positions remain distinct modulo scalar letters.
* For 13 the unequal stationary tuple above has logarithmic
  eigenvalues \(3/5,3/5,6/5,-6/5\) on the trace-zero subspace.
  This is checked from \(e_2=((\sum x_i)^2-\sum x_i^2)/2\).
* For 16 the axial derivative factors as
  \[
    \frac{s-1}{s+1}\left(\frac{a(X+2)}{X+6}+\frac b2\right),
    \qquad X=s+s^{-1}.
  \]
  The zero in \((-6,-2)\) is simple and gives two lifts away
  from \(s=\pm1\). The perpendicular scalar is
  \(2a/(X+6)+b/4>0\). The equal-sign ambiguity on D4 identifies
  no different positions of the distinguished letter.

These checks justify \(m\ge4H_0\) on the eight rows.

## 5. What passes to the actual group

The conical inertia input applies on a connected slice with
an étale point above zero. By separation, each nonconical
meridian exchanges just two labels there and fixes the other
slices. Thus the product action is on actual subsets by
continuation of finitely many compact paths through the
perturbation. This leaves the action on all other labels open.

The [log trace](BLOCK_LOG_TRACE_THEOREM.md) used in §5 needs only
top forms. An escaping mate above an interior divisor has finite
output. The vanishing initial face gradient imposes a proper
homogeneous equation on its angular units, killing the residue.
The trace is regular on the torus, logarithmic on a coordinate
compactification and hence constant times its invariant top
form. This applies also to the transpose orbital.

In the scaled target a nonzero residue needs five independent
angular units. At higher pole order or a positive-dimensional
leading face, vanishing or parallelism of the face gradient gives
a proper homogeneous relation. For a vertex with minimum active
cost below one, only first-layer terms enter at that cost.
After moving the valuation into the positive chamber by the
inactive Weyl group, some coordinate is missing unless the total
height is strictly below \(H\). The gradient must then vanish,
since every coordinate of \(\lambda\) is positive. When all
active costs are at least one, equality of heights forces
exactly the selected charts. Thus it is legitimate to discard
the other **residues**.

At a selected fold the two singular pullbacks have opposite
principal parts. Subtracting the continued residue column
exhibits \(e_i-e_j\) as an eigenline for each orbital and its
transpose. Its reflection commutes with every orbital. The
actual two-point neighborhood persists by the simple fold
criterion. The four branch parameters and the scaling parameter
sweep a divisor since the radial direction is transverse.
The actual inertia may move other labels, yet the graph component
containing the chosen pair is fixed by its local generator.
In the tower through the component field, the inertia orbit
of this component has length one. Thus the index two of the
chosen point is entirely over that field. Weyl and central
transport preserve the graph and transfer this to all required
primes. This verifies the precise use of the adjunction bound.
If instead all nonconical ramification is on those primes, their
meridians fix the components and conical inertia suffices.
Connectivity forces two orbitals without any claim that every
edge swap is itself a monodromy element.

## 6. Alternative exclusion of small weights

This avoids the Euclidean ball and the enumeration by label
sum in §6. In the dominant chamber write a point in the orbit
hull as \(\sum u_i\omega_i\). Every orbit point is below
\(\lambda\) in root order. Consequently
\[
 u_i\ge0,\qquad \sum h_i u_i\le\operatorname{ht}(\lambda),
 \qquad h=(8,11,15,21,15,8)
\]
by the column sums of the inverse Cartan matrix. The chamber
simplex has normalized volume \(\operatorname{ht}(\lambda)^6/
\prod h_i\) in the weight lattice. There are 51840 chambers,
and the effective lattice has index \(3/q\). The toric
volume bound gives
\[
 p\le\frac{2q}{385}\operatorname{ht}(\lambda)^6
   \le\frac2{385}g^6\operatorname{ht}(\nu)^6.
\]
The checker constructs the linear bound \(m_*\) from incident
arms, using (4) for defining arms and \(4H_0\) otherwise.
On each active coefficient of all 45 supports it verifies
\(\operatorname{ht}(\nu)\le45m_*/32\). With all active labels
of \(\nu\) initially one, only six supports up to opposition
can have \(m_*<28\). They are 12, 16, 23, 24, 34 and 35.
Increasing labels within this budget and imposing \(\nu\in Q\)
leaves only 16, 24, 35 with both labels one and \(m_*=16,23,24\)
respectively. All are self-dual.

By the cited configuration bound, a doubly transitive group
missing the alternating group here would need
\(p\ge7\cdot2^{t_0g(m_*-1)-5}\). The incompatible strict inequality
\[
   \frac{2}{385}g^6(45m_*/32)^6
   <7\cdot2^{t_0g(m_*-1)-5}
\]
holds at \(g=1\) for \((m_*,t_0)=(16,2),(28,1)\). It persists
by \(17^6<2\cdot16^6\) and \(2^6<2^{15}\) on incrementing
\(m_*\) and \(g\), respectively. Oddness then gives symmetry.

## Reproduction and limits

Run the following from this directory with SymPy installed.

~~~sh
python -B tools/check_e6_all_branch_review.py
~~~

The independent calculation uses no monodromy package or
first-layer code. It checks the balanced lattice, the unequal
stationary tuple, the support tests and the alternative
all-label numerical bounds. The geometric checks in §§1–5
are arguments over \(\mathbb C\). This audit does not establish
the determinant width on its own, separate every possible
full-map critical value, or compute the individual degree \(p\).
