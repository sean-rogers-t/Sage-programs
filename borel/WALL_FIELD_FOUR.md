# Four E labels including two diagram ends

**Application.** The criterion in Section 5 is used in the
[E6 completion](WALL_FIELD_E6_COMPLETE.md) to obtain the full
large-weight rule throughout the E6 chamber, still up to an
unspecified finite set.

## Theorem and scope

Choose four nodes containing at least two diagram ends in E6, E7
or E8. Allow arbitrary labels there and fix bounds on all other
Dynkin labels. Outside a finite set the individual and joint
Springer–Cayley monodromy groups on genuine inverse points are as
in the [large E theorem](PRIMITIVITY_SUFFICES_E.md), with all
its deck and norm conventions. This includes highly unequal
growth. It adds **69** possible four-node supports to the usable
directions of the [phase specialization theorem](WALL_FIELD_SPARSE.md).
We give no numerical cutoff and leave the other 51 four-node
supports outside this theorem.

This is a project deduction for review, using the same published
and project inputs as [III](WALL_FIELD_THREE.md) and the
[interior proof](WALL_FIELD_INTERIOR.md), here abbreviated **I**.
The new step uses a ratio of Weyl coefficients. Its leading
second derivative can vanish identically. In those cases an
exponential correction coming from the omitted end suffices
uniformly in the background.

## 1. Reduction to one returning layer

Use the notation, Laurent phase torus and derivative conventions
of III and I. Fix a direction \(\sigma\) with positive labels on
all four nodes and no others, and an arbitrary integral dominant
background \(\lambda\). The finite choices below give two end
nodes \(k,l\) whose omission leaves an active pair \(i,j\).
The path between that pair avoids the two ends. For an adjacent
pair the choice also includes an inactive simple neighbor of
the first node. Use precisely the path, mirror and returning
vertices of III §2.

Now \(W_0\) varies just the two end coordinates \(k,l\). All
path terms have common log-gradient \(c\) there and common log
Hessian columns, since these are active coordinates outside
the path (III §2). Put \(V=\ker c|_{W_0}\). It is generically
a line. The proof of I §§1–4 applies with \(t=2,\ m=1\).
Indeed its hypotheses are the common-column property, projected
root comparisons, the finite pencil and metric tests and positivity
of the two correction labels at \(i,j\). The correction difference
uses only those labels since both Weyl words lie on the path.
We check the hypotheses below, including the rational two-block
identity in precisely the cases where it is used. Thus on this
path the scalar \(\Phi\) and its complementary determinant
quotient \(J\) are each irreducible.

Next expose the face adding just \(k\). At the first positive
power \(e_k\) of \(U^{-\alpha_k}\), the coefficients are indexed
by the path orbit of \(s_k\sigma\), by the shortest-word argument
of I §5. The other end stays omitted. Construct the point of
I §6 where the path determinant has kernel \(V\) along \(\Phi=0\)
and its metric \(G\) on \(V\) vanishes simply in the transverse
coefficient. All tests through the choice of the starting root,
including small-order binomial gcd and ambient denominator tests,
remain in force. We must show that the Hessian coefficient of the
new layer is nonzero on \((n,n)\), where \(n\) spans \(V\).
It suffices to prove nonvanishing generically on the weighted
scalar equation, since the same lift applies.

## 2. End ratios and their derivatives

For each path word \(w\), write \(f=f_{w\sigma}\) and
\(f'=f_{w s_k\sigma}\). Throughout this section a prime denotes
the new coefficient. At the metric point
\[
                D^2 f'(n,n)=f\,D^2(f'/f)(n,n)
\]
because \(Df(n)=D^2 f(n,n)=0\). The same holds for the leading
mirror terms after removing their respective normal powers.
Here the vector in the derivative is held fixed and all phase
variables are held fixed. The identity is valid before taking
the limit toward the torus identity.

### No inactive neighbor

If the unique neighbor of \(k\) lies on the active pair,
\(s_k\) commutes with every inactive reflection. In the alternant
over the inactive stabilizer each exponent changes by the same
vector and the sign reverses. Thus
\[
             f'/f=-x^{-a w\alpha_k},
 \qquad a=\langle\lambda+\rho,\alpha_k^\vee\rangle>0.
\]
On \(W_0\), \(w\alpha_k\) is the \(k\)-coordinate. Therefore
\(D^2 f'(n,n)=a^2 n_k^2 f'\), up to the common square of an input
rescaling if one is used. The check imposes \(n_k\ne0\). This
case increases the label of one path endpoint and keeps pole
status. We can test the new layer just by its scalar coefficients.
In particular **all** individual returning and pole coefficients
needed in the score comparison below are nonzero, even though
the leading uncorrected matrix calculation would give zero.

### An isolated inactive neighbor

Suppose the neighbor \(h_0\) of \(k\) is inactive and forms an
\(A_1\) component of the inactive diagram. Put \(\eta=w\alpha_k\),
\(\beta=w\alpha_{h_0}\). The restriction of \(\eta\) to
\(W_0\) is the \(k\)-coordinate, even when \(h_0\) lies on the
path. Up to signs the root denominator
lists for \(f,f'\) differ by exchanging \(\beta\) and
\(\beta+\eta\), since \(s_k\) fixes the other inactive
components. Equivalently compare the leading alternating
numerators. Take \(y\) on the mirror with all required root
values nonzero and let \(A,A'\) be the mirror coefficients
(residue or regular). After scaling tangent inputs the ratio
has expansion
\[
 \frac{A'}{A}(\exp(\epsilon y))
   =\epsilon^\nu R(y)\big(1-\epsilon a\,\eta(y)
                              +O(\epsilon^2)\big),
 \qquad a=\langle\tau,\alpha_k^\vee\rangle>0 .
\]
Here \(\tau\) is the inactive average of \(\lambda+\rho\).
Indeed the linear correction is the difference \(w s_k\tau-w\tau\),
and \(R\) is the ratio of signed reciprocal projected products,
including the removed normal signs. Up to a nonzero constant
it is \((\beta+\eta)(y)/\beta(y)\), omitting the denominator
if \(\beta\) is the removed normal root up to sign. The power
\(\nu\) accounts for unequal pole orders. In particular \(R\)
is affine on \(W_0\), since \(\beta\) is supported off it. Taking
two derivatives gives
\[
 D_y^2(A'/A)(n,n)
   =\epsilon^\nu\big(-2\epsilon a\,n_k D_yR(n)
                             +O(\epsilon^2)\big).
\]
There is no first-order contribution from moving \(y,n\), since
the leading second derivative vanishes identically on this plane.
This also proves the formula along the tuned metric locus.

Let \(\gamma'\) be the negative sum of divided projected roots
for the new term. Then \(D_yR(n)/R=\gamma'(n)\) in the identity
limit, since the old gradient is common and zero on \(n\).
We test \(n_k\ne0\). Thus, up to a common nonzero correction,
the coefficients to use are the signed new scalars multiplied by
\(\gamma'(n)\). This comparison includes a new pole over an old
regular term. Multiplying by the old scalar in the ratio identity
restores the new scalar's own order in every case.

### Larger inactive component

Here use the unchanged leading test of I §6. The coefficients
are the signed new scalars multiplied by \(L'(n,n)\), where
\(L'\) is the normalized leading tangent Hessian of the new term.

## 3. Which new terms lead

Use the preceding coefficients in the following argument, taking
the leading identity limit **after** the weighted mirror limit.
The returning parameter is rescaled as in I §6 to compare the
different pole orders.

* For adjacent \(i,j\), apply the three cases of I §6 directly.
  If the omitted end neighbors the chosen inactive mirror, both
  returning terms gain a pole and lead. This follows from the
  mirror pairing or the explicit root lists. When neither the
  labels nor the pole pattern change, the old \(z^b\)-coefficient
  comparison after elimination is tested using the corrected
  coefficients. When the first or second label increases use,
  respectively, the distinct returning powers or the unique
  \(z^b\)-coefficient.
* On a longer path, if only an endpoint label increases, the
  old regular vertex and one pole lead. For any number of slots
  the proof is the same as I §6. Slots \(n-1,1\) have the two
  highest scores in that order and \(2,n\) the two lowest.
  For every choice of positive labels the pole score is maximized
  at 12 or \((n-1)n\), since a pole must use slot 1 or \(n\).
  The unique highest regular vertex is \((n-1)2\). Its two gaps
  to those poles were equal to the cost of a regular term. They
  are multiplied by the two respective endpoint label ratios.
  Thus exactly one gap remains equal to the cost. Two nonzero
  terms cannot vanish identically on the old trinomial relation.
  If **no** path label changes then pole status is also unchanged.
  We use the three-coefficient nonproportionality test as in I.
* There is one further possibility. The end neighbors an interior
  path node. In all selected instances this is the **second**
  path node. The new orbit then has a positive second Dynkin
  label along the path in addition to the endpoint labels.
  The highest score is attained at the unique permutation putting
  the largest entry at \(n-1\), the second largest at 1, and
  the lowest at 2. This is the same word used for the old
  returning vertex (the remaining slots are filled in order).
  It now has a pole because slots 1 and \(n\) differ. Consequently
  it alone leads. Its corrected coefficient is tested nonzero.

In every case this proves the required nonvanishing on the weighted
scalar locus. For the longer path any two of the three monomials
in the old relation have nonconstant relative exponent, and the
two differences are independent. For the adjacent relation the
small-order binomial tests ensure that a starting root for the
Schur correction can also be taken on the parametrized component,
exactly as in I §§6,8. Nonzero leading coefficients persist in
the successive lifts. This proves the first-layer test at the
actual point.

## 4. Completion and checks

By I §5 no other factor can meet this path with positive width.
The general transport lemma I §10 proves global irreducibility,
irrespective of which of the two omitted ends was activated.
The simple cubic test lifts as in III §5. For the gradient pairing
we use the four-column version of III §1, comparing each active
simple reflection to the identity. This checks the three phase
polynomial assertions needed for specialization.

As before, the extension to unrestricted relative growth is by
applying specialization inside any remaining affine subspace.
If its recession cone does not span, first descend by bounded
projection as in I §9. Otherwise extremal rays cover every
varying label and use only subsets of these four nodes. For at
most three nodes apply I and its predecessors, and for four
apply the new proof. Recursing on dimension leaves a finite set.
This last argument concerns any fixed bounded background labels.
It gives no uniform numerical bound as that restriction changes.

Run both checks with assertions enabled.

~~~sh
python tools/check_wall_field_four.py
sage -python tools/check_wall_field_four_sage.py
~~~

The [primary script](tools/check_wall_field_four.py) uses zero-based
node indices after the rank and shares the exact tests of I §8
at the prime 257. The [second script](tools/check_wall_field_four_sage.py)
uses ordinary Bourbaki indices and the independent full-pencil
calculation of I at the prime 173. Both enumerate the 12, 22 and
35 eligible supports, checking a specified path and activated end
for each. The proofs of the rational identities in §2 and the
score comparisons in §3 are needed beyond these finite checks.


Both saved-witness replays pass on all 69 supports. In the two ratio
cases the primary script also compares projected root multisets
over the rationals, checking that all uncancelled denominator
lines annihilate \(W_0\) and that the degree in its varying
coordinate is zero or one as claimed.

## 5. A criterion for several omitted nodes

Here is a deduction for subsequent work. It explains how the
exponential calculation could handle a scalar of higher multiplicity.
Keep the other hypotheses of I §5, now with \(\dim V=m\) arbitrary
and with \(G\) of corank one at the chosen smooth scalar point.
In particular \(G\) must be generically invertible near that point
and the path Hessian must have kernel exactly \(V\) there.
Adjoin \(m\) other active nodes to the path face. Suppose that,
on \(V\) at the point, their individual first-layer Hessians are
nonzero multiples of the squares of a dual basis, modulo multiples
of \(G\). Assume also that **all nonempty proper principal minors**
of \(G\), written in the corresponding primal basis, are nonzero.
Then the constant-determinant test of I §5 can be met, so the
path cannot have a separate scalar owner.

Indeed use a common parameter \(T_0\), setting
\[
              U^{-\alpha_i}=b_i T_0^{d/e_i},
 \qquad e_i=\langle\sigma,\alpha_i^\vee\rangle ,
\]
on the adjoined nodes, with nonzero free constants \(b_i\).
Take \(d\) divisible by every \(e_i\) and large enough for the
phase cover of I §5. Any orbit term with positive deficit at
node \(i\) has deficit there at least \(e_i\) by the first use
of \(i\) in a reduced word. Thus mixed layers cost strictly more
than \(d\). At order \(d\) one gets the sum of the individual
layers with independent nonzero multipliers \(b_i^{e_i}\).
The implicit-coordinate proof in I §5 works with this weighted
one-parameter substitution. A multiple of \(G\) in the sum
only translates \(z\).

Choose nonzero \(u_1,\ldots,u_m\) so that
\[
 \sum_{\lvert S\rvert=j} \det G_{S,S}\prod_{i\in S}u_i=0
                    \qquad(1\le j<m).
\]
Such a choice exists over \(\mathbb C\). The \(m-1\) homogeneous
equations have a common projective point by the dimension theorem.
If its support were a proper set \(S\), the equation of degree
\(\lvert S\rvert\) would have just one nonzero term. Hence every
coordinate is nonzero. Scale the individual layers to give
\(\operatorname{diag}(1/u_i)\) modulo \(G\). Expanding
\(\det(\operatorname{diag}(1/u_i)+zG)\) by principal minors now
gives the nonzero constant \(\prod_i 1/u_i\), since \(\det G=0\).
This proves the criterion.

For example, in the exponential case of §2, the full restriction
of a new vertex Hessian to \(V\), divided by its term, is
\[
                   G+a^2(\alpha_k|_V)^2
\]
in unscaled inputs. Indeed the old log gradient vanishes there and
the log Hessian does not change. Thus the corresponding layer has
the required rank-one form modulo \(G\) whenever its scalar sum
is nonzero. This argument does not establish the hypotheses
simultaneously on the outstanding supports. Some have too few
independently adjustable layers of this kind.
