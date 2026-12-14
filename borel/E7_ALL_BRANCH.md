# From a critical width to alternating containment in E7

## Statement

Let \(G\) be the complex simply connected group of type E7,
\(\lambda\ne0\) a dominant integral weight, \(Q\) the root lattice
and \(M=Q+\mathbb Z\lambda\). Use the irreducible representation
and its [trace projection](https://arxiv.org/pdf/math/0109066).
By the [torus formula](https://arxiv.org/pdf/1701.01538), after a
linear change of target the map on the effective torus of lattice
\(M\) is \(F=D\chi_\lambda\), the logarithmic gradient of its
character. Put \(J=\det D^2\chi_\lambda\) and
\(P=\operatorname{conv}(W\lambda)\). We use Bourbaki numbering,
with node 2 adjacent to 4.

The [packet convention](WALL_LIFTS.md) is essential. If
\(q=[M:Q]=1\), use individual effective inverses. Each has two
central lifts to the simply connected torus. If \(q=2\), use the
pairs of effective inverses under \(j(t)=z/t\), where \(z\)
generates the center. Thus in either case \(p\) packets mean \(2p\)
actual points. Work over the **ordered** Cartan. We need the 103
supports outside the seven rays and seventeen simple vertices,
including full support among the latter. Call these 103 supports
mixed. All labels on such a support can vary independently through
the positive integers.

**Width implication, a project deduction.** Suppose at a mixed
support the following hold.

1. The first determinant in (1) below has just one component
   \(K_0\) on the root torus with nonconical divisorial branching
   on the radial slices. It is irreducible there before slicing.
   This condition follows if, after removing factors whose images
   lie in homogeneous hyperplanes in the projected target, the
   first determinant is irreducible. We show below that the
   reciprocal-mass fold exists, so this residual factor occurs.
2. On the full map let \(K\) be the product of distinct critical
   primes carrying \(K_0\), including their Weyl translates and
   all lifts from \(Q\) to \(M\). For some nonzero covector \(u\),
   \[
                  w_u(\mathcal N(K))\ \ge\ 6 w_u(P)
   \]
   with \(w\) denoting width and \(\mathcal N\) the Newton polytope.

Then ordered monodromy contains \(A_p\). The
[packet sign theorem](WALL_FOLD_E7_PARITY.md) and
[lifting argument](WALL_LIFTS.md) give the full symmetric group
on packets and every even-total set of flips on the actual points.
The [vertex calculation](E7_ALL_VERTEX.md) supplies input 1
and the [width sieve](E7_ALL_SIEVE.md) supplies input 2 subject
to its edge hypotheses. In particular no local meridian is
assumed to give a single exchange on the *entire* packet set.
See also the [independent checks](E7_ALL_BRANCH_REVIEW.md).

This adapts the [E6 argument](E6_ALL_BRANCH.md) with several
changes. The reciprocal-mass point works on every mixed support
in E7. There is a new D5 singular face to control even for the
first system. For a faithful representation the degree-seven log
form changes sign under the deck involution, so the proof uses
degree six and deals with contributions from edges.

## 1. Radial slices and angular data

Let \(S\) consist of nodes having positive labels, \(\ell\) be
its indicator as a covector in the simple-root basis,
\(\lambda=\sum a_i\alpha_i\), \(H=\ell(\lambda)\),
\(g=\gcd_i(qa_i)\), \(\nu=q\lambda/g\) primitive in \(Q\),
\(A_i=qa_i/g\) and \(H_0=\sum_{i\in S}A_i\). All \(a_i>0\).
Use \(t^{-\alpha_i}=\epsilon^{\ell_i}x_i\) with a finite power
change of \(\epsilon\) when needed. For root coordinates write
\(x^\gamma=\prod_i x_i^{[\alpha_i]\gamma}\). The
[first-layer formula](WALL_DET_NEWTON.md) gives
\[
 t^{-\lambda}\chi_\lambda=1+\epsilon U+\cdots,\qquad
 U=\sum_{\gamma>0\ {\rm root},\,\ell(\gamma)=1}x^\gamma,\qquad
 W_1=DU,\qquad M_1=D^2U,\qquad
 J_{\rm init}\sim\lambda^t\operatorname{adj}(M_1)\lambda .
 \tag{1}
\]
The last expression is the coefficient at cost six after stripping
\(t^{7\lambda}\), up to a constant. Indeed the leading weight
column supplies one direction in the determinant and the other
six can be taken modulo \(\lambda\). In the Weyl character formula
the shifted numerator after grouping by the inactive Levi first
changes at active cost at least two. The cost-one layer therefore
has exactly the indicated multiplicities.

Use targets \(\epsilon^{-H}(\lambda-\epsilon Y)\) with \(Y\) in
a fixed complement of \(\lambda\), also read as coordinates on
the quotient \(V=\mathfrak t^*/\mathbb C\lambda\). The leading
coefficient of \(t^\lambda\) is one. Its \(q\)-th power is
\(x^{-q\lambda}\), and this one coefficient specifies the effective
lift. Divide the complementary equations by \(\epsilon\).
The leading system is
\[
                    x^\nu=\eta,\qquad \overline W_1=Y,
                    \qquad \eta^g=1.                         \tag{2}
\]
At the opposite vertex use inversion, which negates the target.
The leading coefficient must now be \(-1\). For \(q=1\) add
the slices \(\eta^g=-1\), and for \(q=2\) these opposite points
are just the same packets. Thus there are \(b=2g/q\) slices
of packet labels. Each slice is a translated connected torus,
and its map to \(V\) is the gradient of the restricted \(U\).
Scaling all active letters by \(c\) scales \(x^\nu\) by \(c^{H_0}\)
and \(W_1\) by \(c\). The common slice degree will be denoted by
\(m\). At a general point of any nonconical branch all inverses
remain in the torus by the [log residue argument](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Here nonconical means a target divisor not stable under homotheties.

Project active \(\alpha_i\) orthogonally off the span of the
inactive simple roots, writing \(\beta_i\) for the result. Use
centered active letters \(p_i=x^{\beta_i}\) on a finite monomial
cover. Then \(\lambda=\sum_{i\in S}a_i\beta_i\) and
\[
             U=\sum_{i\in S} B_i,\qquad B_i=p_i P_i,\qquad
             P_i=\prod_{h\sim i} P_{hi}
\]
with \(h\) running over adjacent connected inactive components.
Call \(B_i\) the masses. They are precisely the active components
of \(W_1\) in this frame. At nonzero masses, the masses and all
inactive **root** letters determine the original point, since each
\(B_i\) is \(x_i\) times a polynomial in the inactive root letters.

The attachments \(P_{hi}\) on \(A_{n-1}\) are elementary symmetric
functions \(e_k\) on \(n\) letters of product one. Simultaneously
reversing the chain interchanges \(k\) and \(n-k\). On D use
the vector and one half-spin character, choosing triality on D4
and chirality on D5 as needed. Call a component defining if its
attachments are all \(e_1\) in one choice of orientation.
Each mixed support has at most one other component. Here are all
possibilities for it, with repetitions retained. A string in the
last column denotes a support, not a tuple of positive labels.

| Component | Attachments | Supports |
|---|---|---|
| A2 | \(1,2\) | 47, 147, 247, 347, 1247, 1347, 2347, 12347 |
| A2 | \(1,1,2\) | 125, 236, 1236, 1256, 1257, 2367, 12367, 12567 |
| A3 | \(1,2\) | 15, 36, 136, 156, 157, 367, 1367, 1567 |
| A3 | \(1,1,3\) | 237, 1237 |
| A3 | \(1,2,3\) | 126, 1267 |
| A4 | \(1,2\) | 26, 267 |
| A4 | \(1,3\) | 37, 137 |
| A4 | \(1,2,4\) | 127 |
| A4 | \(2\) | 56, 57, 567 |
| A5 | \(1,2\) | 12 |
| A5 | \(1,3\) | 27 |
| A5 | \(2\) | 13 |
| D4 | vector, half-spin | 16, 167 |
| D5 | vector, half-spin | 17 |
| D5 | half-spin | 67 |

The [checker](tools/check_e7_all_branch.py) constructs the first
layers from the 126 roots, including the product structure on
different components. The table has 43 supports. The other 60
have only defining components.

## 2. A fold whose normal directions span

Put all angular letters at the identity and use very general
nonzero masses on
\[
                       \sum_{i\in S} a_i^2/B_i=0.             \tag{3}
\]
Here \(M_1\) has active diagonal \(B_i\) and no mixed entries.
The angular block is
\(C_B=\sum_i B_i C_i\), \(C_i=D^2\log P_i(1)\).
On each component the \(C_i\) are scalar by Weyl invariance,
positive at each attachment. With at least three masses no
nonzero linear form on the masses vanishes identically on (3),
since one mass at a time can tend to infinity with the others
bounded. Thus \(C_B\) is invertible. With two masses at a
common component the only obstruction is
\((a_i/a_j)^2=c_j/c_i\) for their respective covariance scalars.
In type A these scalars are proportional to \(k(n-k)\), and
in D they are \(1/n\) for the vector and \(1/4\) for the
half-spin in rank \(n\). Every unequal ratio up to inversion
is \(4/3,3/2,8/5,9/5\) or \(5/4\), never a rational square.
For each equal pair the two rows of the inverse Cartan matrix
restricted to the active nodes are weakly ordered and distinct.
This last finite test, included in the checker, gives \(a_i\ne a_j\)
for all positive labels. There is therefore no resonance.

Let \(Z=M_1^{-1}\lambda\). At (3) it is \(a_i/B_i\) in the
active slots and zero elsewhere. Thus it lies in the slice tangent
space and is the unique kernel line of the restricted Hessian.
The derivative of \(\lambda^t M_1^{-1}\lambda\) along \(Z\)
there is \(-\sum_i a_i^3/B_i^2\), generically nonzero as seen
at real masses. This is an ordinary fold. Its normal \(Z\)
satisfies \(W_1\cdot Z=H\ne0\), by \(M_1\ell=W_1\). In particular
it supplies nonconical branching. Scale to any prescribed radial
level. Under assumption 1 the fold lies on \(K_0\) and its
properties hold generically there. Every component of the cut
of \(K_0\) by a nonzero radial level sweeps a dense set of
\(K_0\) under active scaling, by homogeneity and dimension.
This scaling multiplies the normal by a scalar.

In fact the normals of each resulting branch span \(V^*\).
On (3) the active coordinates fill an open of the active
hyperplane \(\sum a_i Z_i=0\). Vary the angular letters near
the identity while maintaining the critical equation by varying
one mass. The derivative of the angular coordinates of \(Z\)
is
\[
                         -C_B^{-1}\sum_i a_i C_i.
\]
Indeed the angular equation after eliminating the active diagonal
is \(\sum_i B_i D^2\log P_i\, Z_{\rm ang}=-\sum_i a_i D\log P_i\).
The displayed derivative is invertible by positive weights. The
normal span follows, including after slicing by the scaling
argument.

## 3. No second critical inverse on the leading systems

We prove uniqueness over a general point of every nonconical
leading branch, even counting all \(b\) slices. Suppose \(x,y\)
are distinct critical points over such a value, primes denoting
data at \(y\). By the first assumption the first point is general
on a slice of \(K_0\). Its normal kills the image differential
at the second point, by separability on the competing critical
component and the rank bound. Therefore
\[
 y^{q\lambda}=\pm x^{q\lambda},\qquad
 W'_1=W_1+\kappa\lambda,\qquad M'_1 Z=\lambda.                \tag{4}
\]
The last equality holds first up to proportionality, with the
constant fixed by pairing with \(\ell\) and using \(W'_1\cdot Z=H\).
Scale both points to allow the first to vary densely on \(K_0\).

Specialize the first point to a very general point of (3) at the
angular identity. Take the closure of a dominant component of
pairs with the second torus compactified. Properness gives a
point over the desired specialization. Use an algebraic curve
through this point generically in the original open and a local
uniformizer on its normalization, with finite base changes for the
centered letters. We impose no boundedness on the second point.

### A differential bound

Since \(U'-U=H\kappa\), differentiation in (4) gives
\[
 H\,d\kappa=W_1\cdot d\log(y/x)
                            +\kappa\,\lambda\cdot d\log x.     \tag{5}
\]
If \(\kappa\) had a pole of order \(d>0\), the left side would
have pole order \(d+1\), and the right side at most \(\max(1,d)\).
Thus all masses \(B'_i\) are bounded. Taking residues yields
\(\sum B_i\operatorname{ord}(p'_i)=0\), with \(B_i\) now the
specialized masses. For at least three active nodes avoid all
nontrivial rational linear relations by the choice on (3).
For two nodes use also \(\sum a_i\operatorname{ord}(p'_i)=0\),
since the mass vector and \(a\) are independent. Every \(p'_i\)
thus has order zero and every \(P'_i\) stays bounded.

### Recovery on the defining components

For a defining component with letters \(u_l\), parents \(I\),
and \(n\) letters put \(T=\sum_{i\in I}B_i\),
\(a_I=\sum_{i\in I}a_i\), \(L_l\) the angular target with
\(\sum L_l=0\), and \(r_l=T/n+L_l\).
Define \(T'\) and \(r'_l\) likewise, with the same \(L_l\).
The angular coordinates \(\xi_l\) of \(Z\) have sum zero.
Grouping terms of \(M'_1 Z=\lambda\) by the defining letter,
as in the [chain identity](ONE_CHAIN_SINGLE_FOLD.md), gives
\[
            r'_l(\xi_l+c')=a_I/n,\qquad
            r_l(\xi_l+c)=a_I/n
\]
for scalars independent of \(l\). Indeed each group has total
weight \(r'_l\), a common factor times \(u'_l\). The weighted
dot product with the part of \(Z\) outside the component is
also a common factor times \(u'_l\). If the first common factor
vanished all \(L_l\) would be zero, impossible at a general point.
The angular projection of the group totals in \(M'_1 Z\) is zero
and their sum is \(a_I\), proving the claim without any division
by the defining character.

Subtracting the reciprocal equations for \(l,k\) shows
\(r'_lr'_k=r_l r_k\) for all distinct \(l,k\), since the \(L_l\)
are generically distinct. Indeed a nonconical branch sweeps a
dense set of target directions by scaling. Thus \(T'=T\) if
\(n\ge3\) and \(T'=\pm T\) if \(n=2\). At (3) every such \(T\)
is nonzero by the covariance test, and \(L\) tends to zero.
The letter ratios \(u'_l/u'_k=r'_l/r'_k\) tend to one, and the
product-one normalization makes every defining factor a unit
at the limit. In particular all separate nondefining attachments,
if present, are bounded by (5).

### Excluding poles on the remaining component

Use determinant-one letters in A and vector letters in D with
square roots for the spin terms. If the valuation is nontrivial,
each attachment has a monomial pole since its centered hull
contains zero in its interior. For at most two attached parents
use the maximum pole order among their monomials. For each
parent contributing at this order its exposed face sum must be
zero by boundedness. Its angular gradients must also vanish
separately. Indeed their sum, including the nonzero limiting
prefactors, is zero by \(W'_1=W_1+\kappa\lambda\). Their sum
weighted by \(a_i/B_i\) is zero by \(M'_1 Z=\lambda\), because
the angular part of \(Z\) tends to zero and no entry of \(M'_1\)
has a worse pole. For two parents those scalars are distinct
at (3). The same reasoning applies at a unique highest pole
among any number of parents.

* In A, a proper face of \(e_k\) for the tabulated \(k,n\)
  is a monomial times an elementary sum on tied letters of
  degree at most two after taking complements if necessary.
  Indeed for \(n\le6\) at most five letters tie in a proper
  face. Neither the linear sum nor the quadratic sum has a
  stationary torus zero. For the latter its partial derivatives
  are the total minus each letter. Homogeneity supplies the
  missing radial derivative at a zero. This excludes poles with
  at most two parents. The three-parent A2 rows contain all
  degrees, and so do the \(1,2,3\) rows in A3. A strict gap in
  sorted pole orders would give a unique exposed term at the
  degree of that gap. For A3 with \(1,1,3\) and A4 with \(1,2,4\)
  the only possible gaps are at 2 and 3 respectively. In A3
  the leading two letters must cancel in \(e_1\), and the last
  two in the reciprocal sum \(e_3\). The two pairs are disjoint.
  The latter angular gradient alone varies under an opposite
  variation of the last two letters, and is nonzero there, a
  contradiction. In A4 the highest three pole orders are all
  \(L>0\), the last two \(-3L/2\). The order \(2L\) of the
  \(e_2\) face is strictly the highest, again impossible.
* In D the vector has simplex proper faces. For the spin
  character expose by the absolute values of the orders, with
  parity adjusted in the signs. If no order is zero, the
  maximizing sign pattern is either unique or differs from the
  preferred signs at just one of the positions of smallest
  absolute order. This is a simplex. With zero orders, one
  obtains a half-spin configuration on the free indices. Up to
  three free indices this too is a simplex. Thus the only
  possible singular zero is on D5 with just one nonzero order.
  If the vector is present, it then has a unique highest term,
  impossible by boundedness.
* On 67 there is only the D5 spin attachment at 6. Its angular
  gradient tends to zero by \(W'_1=W_1+\kappa\lambda\), as
  \(p'_6\) is a unit. The active equation at 6 in \(M'_1 Z\)
  therefore gives \(B'_6\to B_6\ne0\). Yet for a single
  divergent vector letter \(s\), inverting it if necessary,
  the character has the form \(s^{1/2}f+s^{-1/2}h\) with
  \(f,h\) bounded in the remaining letters. Its \(s\) log
  derivative tending to zero implies the entire character tends
  to zero, a contradiction.

### The bounded limit

Now all active equations in (4) give \(B'_i\to B_i\), and every
attachment is nonzero at the limit. For the nondefining component
\(h\), write \(m'_i=(DP'_{hi})/P'_{hi}\) at that limit with \(D\)
in the logarithmic coordinates, taking zero when absent. The
remaining angular equations give
\[
                       \sum B_i m'_i=\sum a_i m'_i=0.          \tag{6}
\]
With one or two distinct attachments these force their gradients
to vanish separately, grouping duplicate characters before taking
the two rows. Independence after grouping follows from (3) and
the nonexistence of identically vanishing linear forms when
there are at least three active nodes.

For three distinct degrees the first and last are the defining
and reciprocal sums on that component. Equation (6) makes all
three gradients proportional. If the first is nonzero, so is
the last, and each reciprocal letter must be the same affine
function of its letter, by the trace-zero projection. Thus there
are exactly two letter values. For each partition into two
values vary their ratio with determinant normalization. The
second equation in (6) requires stationarity on this curve of
\(\prod_i P_{hi}^{a_i}\) after clearing exponent denominators.
This is nonconstant by positivity and different Laurent powers.
There are finitely many such ratios, algebraic over the rational
numbers. By (3), very general masses satisfy none of the resulting
nontrivial algebraic-number linear relations in the first equation
of (6). Thus the defining sum is stationary here too.

A stationary defining sum forces all root letters on its component
to be one. In D with the vector present, its stationary equation
forces vector letters to be signs. The spin sum is half the sum
or difference of the products of \(s_j^{1/2}\pm s_j^{-1/2}\).
Nonvanishing forces all signs equal, again giving trivial root
letters. Two patterns involving just one nondefining character
remain. In these patterns the absolute value of that character is
fixed at its identity value. Indeed every other centered letter
has its original modulus by the masses and defining factors.
The common radial modulus and \(a_i>0\) give the same conclusion
for the last letter.

1. For \(e_2\) on \(n=5,6\) letters, stationarity says
   \(x_j(\sum x_l-x_j)\) is constant. Two unequal values, up to
   a common factor, must be \(1,s\) with multiplicities
   \(d,e\ge2\) and \(s=-(d-1)/(e-1)\). At determinant one
   the absolute value is \(n|s|^{1-2e/n}/2<\binom n2\)
   by these possibilities.
2. For the D5 half-spin choose chirality giving \(P=(A+B)/2\)
   with \(A=\prod(s_j^{1/2}+s_j^{-1/2})\),
   \(B=\prod(s_j^{1/2}-s_j^{-1/2})\). If exactly one product
   vanishes, derivatives at any letter other than its vanishing
   sign force that same sign, so all are equal. If neither
   vanishes, put \(u_j=(s_j-1)/(s_j+1)\), \(v=\prod u_j\).
   Then \(u_j^2=-v\) by stationarity, \(v^3=-1\), \(v\ne-1\).
   Hence \(|P|=16|1+v|^{-3/2}<16\), again impossible.

Thus the second point tends to the first on the root torus.
Opposite radial signs cannot coincide there. The critical
hypersurface of \((x^{q\lambda},\overline W_1)\) maps locally
injectively at the ordinary fold, by the ordinary fold normal
form and the smooth radial coordinate. This excludes distinct
points on the comparing curve and proves uniqueness.

## 4. Slice degree and lower bounds

On each defining component \(h\) write \(I_h\) for the attached
nodes, \(T_h\) for the sum of their masses and
\(A_h^*=\sum_{i\in I_h} A_i\). If all components are defining,
\[
                m=H_0+\sum_h A_h^*-\sum_{i\in I_1} A_i,
       \qquad I_1=\{i\mid I_h=\{i\}\text{ for some }h\}.       \tag{7}
\]
Indeed set \(B_i=c_i+A_i u\) from the active output and
\(r_{hl}=T_h/n_h+Y_{hl}\) as in §3. Use the root-lattice equation
\[
 x^\nu=\prod_i B_i^{A_i}
                   \prod_h \left(T_h^{-A_h^*}
                         \prod_{l=1}^{n_h} r_{hl}^{A_h^*/n_h}
                                \right) =\eta .
\]
Here \(A_h^*/n_h\) is integral by projecting
\(\nu-\sum_{i\in S} A_i\alpha_i\) to the root lattice of that
chain and using the central order of its defining weight.
For generic parameters, the only cancellations occur at singleton
\(I_h\), removing a total exponent \(A_i\) per such parent.
The numerator degree of the resulting rational function is (7)
and exceeds the denominator degree by \(H_0\). Generic levels are
simple and avoid canceled arguments. Indeed simultaneous scaling
of \(u,c_i,Y_{hl}\) scales the function by power \(H_0>0\).
Each such root reconstructs the point by the defining ratios
and masses. The omitted proper closed sets do not contribute
to the generic degree, since the slice is irreducible and the
map dominant, also seen below.

With a nondefining component the lower bound needed is
\[
                              m\ge 4 H_0 .                      \tag{8}
\]
At angular identity or any stationary point with all \(P_i\)
nonzero and \(\sum a_i D^2\log P_i\) invertible for the product
\(\prod P_i^{a_i}\), set \(B_i=a_i\). Then \(W_1=\lambda\)
and \(M_1\) is invertible by the mass diagonal and its angular
Schur complement. Also \(M_1\ell=\lambda\) so that
\(\lambda^t M_1^{-1}\lambda=H\ne0\).
Active scaling gives \(H_0\) distinct étale points above zero
on each slice. The angular identity always works on every
support by positivity. To prove (8) it remains to exhibit at least
three more distinct angular root tuples. Keep all defining
components at identity.

* For two or more distinct elementary degrees on \(n\) letters,
  use one letter \(s\) and \(n-1\) ones, with common determinant
  normalization. Write \(b_k\) for the sum of \(a_i\) at degree
  \(k\), \(D_k=n-k+ks\). The axial derivative is
  \[
             \frac{s-1}{n}\sum_k b_k k(n-k)/D_k.
  \]
  The sum has a simple negative zero between consecutive poles
  by strict decrease. All used characters are nonzero. Symmetry
  kills the perpendicular first derivatives. The Hessian of the
  log on the sum-zero subspace of the other \(n-1\) letters is
  scalar, with value
  \[
       \sum_k b_k k(n-k)\frac{D_k-1-s}{(n-1)(n-2)D_k}
              =\frac{\sum_k b_k k(n-k)}{(n-1)(n-2)}>0.
  \]
  This follows by varying two equal letters inversely and using
  the derivative equation. The axial second derivative is nonzero
  by simplicity. Permuting the distinguished letter gives \(n\)
  distinct root tuples.
* For the single \(e_2\) take \(n-2\) ones and two copies of
  \(-(n-3)\), then normalize. The stationary tuple from §3 has
  nonzero value and nonsingular log Hessian. Indeed on the
  sum-zero variations within either block the unnormalized
  character Hessian scalar is \(s-1\) or \(s-s^2\) respectively,
  \(s=-(n-3)\). The remaining direction is simple by the
  first derivative test \((1-s)(n-3+s)=0\) for the ratio.
  Vary the two distinguished positions.
* For vector and spin together on D of rank \(n=4,5\), give
  the vector letters values \(s,1,\ldots,1\) and use masses
  \(a,b\) respectively. With \(X=s+s^{-1}\) the axial
  derivative is
  \[
        a(s-s^{-1})/(X+2n-2)+b(s-1)/(2(s+1)).
  \]
  Choose \(X=-(4a+(2n-2)b)/(2a+b)\) strictly between
  \(-(2n-2)\) and \(-2\). Both characters are nonzero and
  this derivative has a simple zero. Even sign changes and
  permutations of the last \(n-1\) coordinates kill transverse
  first derivatives and give scalar Hessian there, with value
  \(2a/(X+2n-2)+b/4>0\). The \(n\) positions of \(s\)
  give distinct root tuples.
* For the single D5 half-spin use §3 with \(v\) a primitive
  sixth root. Choose \(u_j^2=-v\) with \(\prod u_j=v\).
  There are sixteen sign choices. They give distinct root
  tuples since changing all vector letters to their negatives
  would invert \(v\). The stationary system in the \(u_j\)'s
  is nonsingular since its logarithmic matrix
  \(2I-\mathbf1\mathbf1^t\) is invertible. The coordinate
  change is étale and the gradient equations differ from
  these by units, proving nonsingularity of the Hessian.

## 5. Permutations and log residues

The [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) applies
to every connected slice using the étale section over zero from
§4. All nonconical meridians and their conjugates generate a
transitive group there. By §3 each is a transposition supported
on just that slice among the chosen slices. Consequently the
simultaneous action on (2) contains \(S_m^b\). Shrinking the common
open does not diminish these projections, by perturbing paths.
Take finitely many compact based paths realizing the product.
The implicit theorem in the scaled coordinates of §1 lifts all
selected sheets along these paths for one common sufficiently
small nonzero \(\epsilon\). The leading radial coefficient can
be eliminated analytically using its \(q\)-th power and the
radial equation. The resulting paths and base point can be
perturbed in the full target to miss further bad loci while
preserving the selected permutations. We have obtained symmetric
actions on \(b\) actual disjoint subsets of \(m\) packets each,
with **no** restriction on the other labels.

We now show double transitivity of the full packet action. Write
\(k=7\) when \(q=1\), \(k=6\) when \(q=2\). For any invariant
logarithmic \(k\)-form on the effective torus, pull it back by
all inverse branches. The column is indexed by packets since
\(j\) fixes degree six forms. Each incidence matrix of an orbit
on ordered pairs of packets acts on this column by a constant
scalar, by the [log trace theorem](BLOCK_LOG_TRACE_THEOREM.md)
and the [orbital argument](DOUBLE_TRANSITIVITY_THEOREM.md), §1.
These steps use no regularity of the weight. In particular every
proper face is reduced by the simple edge strings, and the
invariant-form scalar assertion for degree six uses the connected
Hessian generation in E7. We check the leading residues in this
lower degree explicitly.

Use a common Puiseux field over general \(Y\) for the scaled
target. Take the \(d\epsilon/\epsilon\) residue of the form
column. Write an inverse with valuation \(v\) as
\(t=\epsilon^{-v}(u+\cdots)\). To contribute a nonzero entry
its angular leading units modulo \(v\)-scaling need at least
\(k-1\ge5\) independent logarithmic differentials. A
scaling-invariant constraint of codimension at least two kills
the residue. Let \(h=\max_{\mu}v(\mu)\) over the weights and
\(f\) the exposed face of the character. Necessarily \(h\ge H\).

1. If \(h>H\), \(Df(u)=0\). By homogeneity this is a singular
   zero of a reduced face, giving the required codimension.
2. At \(h=H\) with a vertex, that vertex is \(\pm\lambda\) by
   the leading gradient and Weyl lengths. Orient by inversion
   if necessary. Put \(v\) in the nonnegative chamber by the
   inactive Weyl group. All active costs are positive. If their
   minimum \(s<1\), the order-\(s\) projected correction must
   vanish. It is the gradient modulo \(\lambda\) of the terms
   of \(U\) of cost \(s\). Every nonzero lowering uses an
   active node, and a minimum simple lowering occurs. This
   layer omits a coordinate, since otherwise all active costs
   would be \(s\) and inactive costs zero, giving height \(sH\).
   As every \(a_i>0\), its gradient must vanish before projection
   as well. The layer is reduced. It is linear in the active
   letters and each nonzero coefficient is a face of a product
   of minuscule sums with simple binomial edges. A repeated
   factor would be inactive and would repeat in a coefficient.
   By homogeneity the vanishing gradient again gives codimension
   at least two. If \(s\ge1\), equality of heights forces \(v=\ell\)
   exactly. These are the selected sheets of (2).
3. For equal height on a face of dimension at least two use the
   [face test](ONE_WALL_SINGLE_FOLD.md), also reviewed in
   [the fold audit](WALL_FOLD_AUDIT.md), §1. The
   scaling-invariant equation is \(Df\in\mathbb C^\times\lambda\).
   If \(v(\lambda)=0\), a hypersurface of solutions would give
   \(f=0\) with constant log conormal \(\lambda\), hence the
   monomial \(t^\lambda\) constant there. A binomial factor
   parallel to \(\lambda\) forces an edge of that direction.
   A mixed highest weight cannot be parallel to a root, since
   the dominant E7 root has support 1. If \(v(\lambda)\ne0\)
   put \(\tau=H\lambda/v(\lambda)\). A hypersurface of
   solutions would make \(f/t^\tau\) constant there with
   vanishing gradient on a finite monomial cover. Thus
   \(f-c t^\tau\) would have a repeated factor. This is excluded
   by the unchanged-edge argument of that face test. In brief,
   a repeated factor has constant exposed vertex along the
   network of reduced edges. Changing an old vertex coefficient
   leaves a connected network on the other vertices. A
   nonvertex point in the hull affects at most one edge.
   Deleting a vertex cuts it back to the first steps on its
   incident strings by active height one, and each new vertex
   is linked to an old one by a shortened simple string.
   If a vertex is added or just its coefficient changed, discard
   it in the new edge graph. The graph left is connected and all
   surviving edges are unchanged. Two opposite generic functionals
   can both expose vertices in this graph, impossible for a
   nonpoint repeated summand.
4. For equal height on an edge, set \(E\) to the two-dimensional
   linear span of its exponents. It contains \(\lambda\). The
   [edge argument](WALL_DET_END_ALTERNATING.md), §2, applies
   since §2 here proves normal span. More explicitly the two
   leading equations along \(E\) are invertible on their two
   torus letters. The Jacobian up to units is
   \(S D^2 S-(D S)^2\) for the string \(S=1+\cdots+x^d\).
   At a zero of \(S\) use simplicity. Otherwise \(D\log S\)
   is rational by the leading vector equation, and the
   [rational slope calculation](ONE_WALL_SINGLE_FOLD.md)
   precludes zero curvature. Thus these letters have fixed
   leading coefficients. A nonzero residue requires the five
   complementary leading letters \(w\) algebraically independent.
   Eliminate the two edge coordinates by the implicit theorem,
   clearing powers of \(\epsilon\). In the equations modulo
   \(E\), terms through order one after scaling are independent
   of the target at fixed \(w\). Indeed the eliminated variables
   depend on it only from order one on, and the projection
   modulo \(E\) starts in positive order. The terms below order
   one vanish identically by successive use of independence of
   the leading \(w\). The first equation is therefore
   \(G(w)=Y\bmod E\) up to sign, dominant and generically finite.
   A general point of the selected leading branch projects to
   a general point of this five-dimensional quotient since the
   normals span \(V^*\). Thus these five leading letters are
   regular local inverse functions there. Such residues are
   unchanged around a small meridian. There are only finitely
   many tests since the generic inverse set is finite.

It follows that around a general nonconical leading branch only
the two selected residue entries can change. They do change for
a suitable form. Contraction with \(\ell\), transverse to the
slice, gives all invariant \((k-1)\)-forms there. Choose one
involving the kernel direction at the fold. Its two pullbacks
have opposite nonzero leading singular terms by the square-root
local model. Subtract the continued residue column from the
original. Taking a differential coefficient gives a nonzero
multiple of \(e_i-e_j\) for these two packets. Every orbital
matrix and its transpose therefore preserves this line. The
line projector commutes with each matrix, so swapping only
these two labels preserves all the ordered-pair orbits.

The pair belongs to an actual fold of the prime carrying \(K_0\).
Indeed choose a general patch off the limiting discriminants,
with a common finite power of \(\epsilon\) giving convergent
Puiseux labels as in [the residue comparison](DOUBLE_TRANSITIVITY_THEOREM.md),
§4. The two implicit lifts are the two local branches of a
degree-two neighborhood deforming the leading fold, by implicit
elimination and the simple double root. Travel to the moving
branch inside this neighborhood for small nonzero \(\epsilon\),
avoiding other omitted values on the punctured path. The pair
is preserved even if other points ramify elsewhere over that
same value. The five parameters of the leading branch together
with \(\epsilon\) sweep an actual divisor. In projective target
directions the first transverse term is \(-\epsilon Y\), with
\(Y\) independent of its five tangent directions by
nonconicality. It therefore has full rank six for small nonzero
\(\epsilon\). Simplicity at a general leading point identifies
the prime by taking the initial in (1).

Join packets when their individual swap preserves all orbitals.
The graph is invariant under monodromy and Weyl transport, which
normalizes the group. Its components give a Weyl-stable intermediate
field. At the actual fold just found, local exchange of the two
labels is internal to a component. Hence the index over that
intermediate field is two at the selected source prime. No
assumption is needed on inertia at other source points over the
same target. The same applies to Weyl translates and all isogeny
lifts since the kernel translates multiply the target by scalars
and normalize the ordered action. The twisted pairing has only
isolated fixed points. Were the graph disconnected, its field
would be strictly larger than the target field and
[adjunction](WALL_ADJUNCTION.md) would put a translate of
\(\mathcal N(K)\) strictly inside \(6P\), contrary to assumption
2. Thus the graph is connected, and its swaps generate the
symmetric group **preserving all orbitals**. This proves double
transitivity of the packet action.

## 6. Excluding the other doubly transitive groups

By (7) and (8), \(m\) is bounded below by an explicit linear form
in the active labels of \(\nu\). At every active node \(i\) its
coefficient is at least 10 and at least \(8\|\omega_i\|\),
normalizing roots to squared length two. These are finite tests
of the inverse Cartan matrix in the checker. Thus
\[
                  m\ge20,\qquad m\ge8\|\nu\|.
\]
Here \(\nu\) has at least two positive integral Dynkin labels
since it lies in \(Q\). No enumeration of weights is needed.

The [configuration bound](REGULAR_ALTERNATING_THEOREM.md) uses
the published finite doubly transitive classification in
[Cameron, Chapter 7](https://www.cambridge.org/core/books/abs/permutation-groups/tables/AE6E9C25412917E510F18055816F8E52)
and [Buekenhout et al., Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16).
By §5 we have \(b\) independent symmetric actions on actual
subsets of size \(m\). Thus the isolated exceptions are excluded
by order, and the rank-one actions with solvable stabilizers by
fixing one point of a subset. The remaining affine, projective
and binary symplectic alternatives to alternating containment
require
\[
                        p\ge 7\cdot 2^{b(m-1)-5}.
\]
Indeed the configuration argument forces vector dimension at
least \(b(m-1)\) in the projective realization of those actions.

On the other hand \(q p\) is the effective degree, at most
normalized volume in \(M\) by the
[toric degree bound](FACE_NONDEGENERACY_CLASSIFICATION.md).
The covolume is \(\sqrt2/q\). The orbit hull lies in the
seven-ball of radius \(\|\lambda\|\), so
\[
 p\le\frac{7!\,16\pi^3}{105\sqrt2}\|\lambda\|^7
 < 17000\left(\frac{bm}{16}\right)^7
 < 7\cdot 2^{b(m-1)-5}.
\]
Here \(\lambda=b\nu/2\). For the last inequality check \(m=20\),
\(b=1\), then compare ratios. Increasing \(m\) multiplies the
polynomial side by at most \((21/20)^7<2\), and increasing
\(b\) multiplies it by at most \(2^7<2^{19}\). This proves
alternating containment.

## 7. Reproduction and limits

```sh
python -B tools/check_e7_all_branch.py
```

The finite checks cover the support partition, first-root orbits,
covariance ratios, low-dimensional moment identities, stationary
points and degree inequalities. The geometric arguments, the two
stated determinant inputs and the prior group-theoretic theorems
are separate. The proof controls a branch on the **leading**
systems, and only selected residues on the full map. It does not
prove that every actual nonconical branch has a single packet
exchange.
