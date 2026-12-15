# Higher-height real faces must vanish through order two

## Statement

Keep the moving comparison and angular notation of
[the equal-height proof](A_WALL_ZERO_VALUE.md). In particular
the marked target and its actual conormal have expansions
\[
 \epsilon^A y=\lambda+\epsilon Y+O(\epsilon^2),\qquad
               v_\epsilon=v+O(\epsilon),
\]
and \(v\) is projectively general in \(\ker\lambda\), with
the definite angular condition (1) of that proof. Here
\(n\ge5,\ r=n-1\), and \(\lambda\) may be strictly dominant
or a type A simple-vertex marking with positive labels
on an interval of length at least two. The
[vertex chart](A_WALL_EVEN_SIGNS.md) uses the simple-vertex
lowering letters in the latter case.

Let \(s\) be a real effective competitor from **any**
irreducible of \(\mathrm{SL}_n\) with trace-normalized
character \(\Phi\), satisfying
\[
            D_{\log}\Phi(s)=y,\qquad
            D_{\log}^2\Phi(s)v_\epsilon=0.
\]
Write \(w=-\operatorname{res}\dot{\log s}\),
\(H=\max_{\nu\in\operatorname{supp}\Phi}\nu(w)\).
Suppose \(H>A\), put \(\delta=H-A\), and use the
**higher** normalization
\[
          g(X)=\epsilon^H\Phi(s\exp X),\qquad J=\nabla^2 g(0).
\]
Write \(g_0\) and \(J_0\) for reductions.

**Theorem, project deduction.** Under these assumptions,
\[
            g_0(0)=0,\qquad \nabla g_0(0)=0,\qquad J_0=0 .
\]
In particular an intersection of two independent smooth
face zeros with other factors nonzero cannot occur.
The theorem does not exclude a zero of multiplicity at
least three. No assumption about the parity of any
Dynkin label of the competitor is used.

The marked vector \(\lambda\) has at most one zero entry
in the ordinary sum-zero coordinates. Indeed the only
possible repeats are on its two extreme plateaus, with
opposite strictly nonzero signs. Thus \(\lambda\) is
not parallel to a root, and no root annihilates the
general \(v\). In the proof only this sparsity restriction,
the real chamber and the given angular properties are
needed on the marked side.

## 1. The two order bounds

The gradient vanishes in reduction since
\(\nabla g(0)=\epsilon^\delta(\lambda+\epsilon Y+\cdots)\).
At a leading unit \(s_0\), \(g_0(X)=f(s_0\exp X)\) for
the \(w\)-exposed face sum \(f\). Pairing with \(w\)
gives \(H g_0(0)=0\), and \(H>0\). All spatial jets of
\(g\) at zero are integral.

Use the angular derivative frame
\(\delta_i\log s=\epsilon^{C_i}u_i\)
of [the angular proof](A_WALL_ZERO_VALUE.md), §1.
The angular rank condition is unchanged. Now
\[
       J\,\epsilon^{C_i} u_i
             =\epsilon^{1+\delta}(\bar\delta_i Y+o(1)).
                                                               \tag{1}
\]
It follows that \(C_i\le1+\delta\). For each positive
order the third derivatives are integral, giving
\(\bar\delta_i J_0=0,\ J_0\bar\delta_i v=0\). Hence
equality is impossible, since it would make
\(\bar\delta_i Y=J_0\bar u_i\) perpendicular to
\(\bar\delta_i v\), contrary to definite curvature.
All the angular residues lie in \(S=\ker J_0\). In
particular \(\operatorname{rank}J_0\le2\).

Suppose that rank is two. Then \(C=\max C_i=0\).
Indeed if \(C>0\), the slow-span proof in §3 of the
same note gives \(\dim S\ge r-1\).
 Its only order
comparison is now \(1+\delta+C_i<1+\delta+C\)
for slower directions, and its commutator calculation
uses no scaling other than the angular orders themselves.
Explicitly, for \(l\) fastest columns, the slow span
has dimension \(r-2-l\), is stable under the fastest
residue derivations, and annihilates every corresponding
\(\bar\delta_aY\) by symmetry in (1). Modulo it, \(v\)
and its \(l\) fastest derivatives are independent in
\(S\) by strict curvature. This proves the dimension
bound.

Therefore in the rank-two case the leading units vary
in dimension exactly \(r-2\) with logarithmic tangent
space \(S\). Moreover
\[
                          S\subseteq\ker\lambda.                 \tag{2}
\]
For the radial column the exact target derivative gives
\(J\dot{\log s}=\epsilon^\delta(-A\lambda+O(\epsilon))\).
Pair with each angular velocity and use (1), symmetry,
and boundedness of \(\dot{\log s}\). Since \(C_i=0\),
the coefficient of order \(\delta\) yields
\(\lambda\cdot\bar u_i=0\), proving (2).

## 2. Projection along the marked weight

Take the irreducible algebraic closure \(D\) of the
leading units over \(\mathbb C\), with dimension \(r-2\)
as just proved. It is in the torus singular locus of \(f\).
Let \(\lambda_*\) be a primitive character in the rational
direction of \(\lambda\) on the effective torus. By (2),
\(s^{\lambda_*}\) is constant on \(D\), since its
differential vanishes generically in characteristic zero.
Thus \(D\) is a divisor in a torus translate
\[
                       {\cal B}=\{s^{\lambda_*}=c_*\}.
\]
The restriction of \(f\) to \({\cal B}\) is nonzero.
Indeed the vertex exponents of the projected Newton
polytope lift uniquely. A vertex lifts to a face in
direction \(\lambda\) or to a point, and the former
is impossible since every edge of a type A weight
polytope is parallel to a root. In particular no
projected vertex coefficient cancels. Here projection
of exponents always means the quotient by
\(\mathbb R\lambda\), with lattice quotient by
\(\mathbb Z\lambda_*\).

The restricted Laurent polynomial must have a repeated
irreducible factor defining \(D\). Indeed all its
differentials vanish on \(D\), and a multiplicity-one
prime has nonzero differential at a generic point
in characteristic zero. Consider any edge direction of
the Newton polytope of this factor. It occurs as an
edge direction of the projected face, with the repeated
factor contributing positive length there. To see this
choose a generic covector exposing this factor edge
in its perpendicular space. All other summands then
contribute points or parallel segments. The resulting
edge polynomial has a repeated nonunit Laurent factor.

Such an edge of the projection can lift only to a
two-dimensional face of the original polytope.
In fact the lift has dimension at most two. In dimension
one it gives the unchanged edge string, after multiplying
by a monomial and substituting a nonconstant Laurent
monomial times a constant. The full string has
multiplicities one, hence is reduced over \(\mathbb C\),
including after this substitution. All projected terms
on that edge come from the lifted face, by exposure.
This proves the assertion.

By the permutation-block description of a type A
weight polytope, every two-dimensional face uses either
three tied slots or two disjoint pairs of tied slots.
Indeed each nonconstant tied block of length \(l\)
has affine dimension \(l-1\), and the dimensions add.
For the lift to project to an edge its direction plane
must contain \(\lambda\). A nonzero vector in the
plane has support on at most four slots. Hence for
\(n\ge6\) there is no such lift.

## 3. The possible four slots when \(n=5\)

For a lift to exist \(\lambda\) must have one zero
entry and two disjoint pairs of opposite nonzero entries.
The corresponding roots within each pair span the
direction plane. If there is only one pairing, every
edge of the repeated prime projects in that single
direction. More generally the same conclusion holds if
only one pairing occurs among the needed lifts. The
prime then has segment polytope, so over \(\mathbb C\)
it defines a translated subtorus in \({\cal B}\) in
a projected root character. Its logarithmic tangent
annihilates that root on \(\ker\lambda\). But
\(v\in S\subseteq\ker\lambda\), and the general \(v\)
does not annihilate any root. This is impossible.

If two pairings occur, \(\lambda\) is a permutation
of \((a,a,-a,-a,0)\). For each pairing the weights
\(w_i\) are equal within both pairs, since their
face is contained in the \(w\)-exposed face of the
competitor. Two different pairings join all four
slots. Thus \(w\) is constant on them, with the fifth
slot isolated since \(H>0\). Up to a Laurent monomial
the face character is a four-letter Schur polynomial.

These four leading letters are distinct and nonzero.
Indeed any ratio equal to one, or even to a fixed
constant, throughout \(D\) would force the corresponding
root to annihilate \(v\) by the tangent-space argument.
The representative letters can all be taken real since
the ratios are real. Use Weyl exponents
\(0=e_1<e_2<e_3<e_4\) after a common shift, and let
\(M=(t_i^{e_j})_{j,i}\) be the alternant matrix.

* If all three gaps are even, the Schur polynomial
  is \(\prod_{i<j}(t_i+t_j)\) times a Schur polynomial
  on the squares, up to a monomial. The latter is
  positive. A vanishing factor gives a ratio \(-1\),
  impossible as above.
* Otherwise the number of even gaps is at most two.
  The matrix has rank at least three. If its left
  kernel had dimension at least two, omitting any
  one exponent would still give a nonzero polynomial
  vanishing at all four real letters. This is impossible
  when the omission preserves an odd gap. Indeed
  Descartes on the two signs gives at most three
  nonzero roots with multiplicities for three terms
  with at least one odd gap. A missing coefficient
  only decreases the bound to at most two.
* At rank three let \(P\) be the polynomial of a
  nonzero left null vector and \(c_i\) the entries
  of a right null vector. The gradient of \(\det M\)
  has entries proportional to \(c_i t_i P'(t_i)\)
  by the adjugate formula. At least two \(c_i\) are
  nonzero since no column is zero. A singular zero
  would require at least two extra root multiplicities.
  This gives at least six nonzero real roots counted
  with multiplicity, whereas four terms with at least
  one odd gap give at most five by Descartes. Again a
  missing coefficient only reduces this bound.

The denominator Vandermonde is a unit here, and the
three independent within-block directions together with
common scaling test the entire gradient, since the
block polynomial vanishes. This excludes the last
possible rank-two case.

## 4. Why rank one cannot occur either

At a real singular zero of the face character, its
log-coordinate Hessian \(J_0\) satisfies
\[
   \operatorname{tr}J_0+
     \sum_{\substack{i<j\ \text{in the same growth block}\\
                      t_i=t_j}}
             (e_i-e_j)^t J_0(e_i-e_j)=0,                        \tag{3}
\]
where now \(e_i\) denotes the ordinary coordinate
vector. Here is a derivation including equal letters.
Use the face as a product of Schur polynomials on
the tied blocks times its common Laurent monomial.
One can take ordinary shifted blocks also on the
full diagonal space, with the determinant-one scalar
shift arranged so that every term has coordinate sum
zero.

Multiply by the product of block Vandermondes centered
by the half-sum shifts. Both that product and the shifted
alternant numerator are eigenfunctions of the Euclidean
log Laplacian, since the exponents in each are related
by within-block permutations. Centering makes the
denominator log derivative twice the gradient of each
pair factor contribute
\[
              \frac{t_i+t_j}{t_i-t_j}(D_i-D_j)f
\]
to the drift in the equation for \(f\), by the product
rule. Equivalently the factor is the difference of
square-root ratios on a local power cover. The
eigenvalue term is proportional to \(f=0\), and all
regular first-order terms vanish. At equality of a
pair, symmetry makes the displayed expression regular.
Substitute \(t_i/t_j=\exp z\) by the log displacement
\(z(e_i-e_j)/2\); the fraction starts with \(2/z\)
and the derivative difference starts with
\(z (e_i-e_j)^t J_0(e_i-e_j)/2\). This gives (3)
even at simultaneous equalities by regularity.
The trace on the full space agrees with that on \(V\)
because the common diagonal is killed.

For a nonzero symmetric rank-one matrix over a real
closed field, the trace is nonzero and every quadratic
value has the same weak sign. Thus (3) excludes rank one.
Together with §§1–3 this gives the theorem.

## Consequences and limits

The rank-two contradiction for \(n\ge6\) uses only the
Newton projection and the angular velocities. The real
alternant count above enters solely for the two-pairing
case in five letters. At a product of two smooth face
zeros on distinct nonconstant blocks, multiplied by a
unit, the Hessian is the symmetrized product of their
independent gradients, of rank two. This proves the
claimed exclusion at such intersections. Zero Hessian
does not imply such a product, and the argument gives
no bound here for more singular individual blocks.

## 5. Shorter proof for a product of two smooth factors

For this particular application only, the Newton projection
and its low-rank exception can both be avoided. After §1
suppose that the face sum is a unit times a product of
two smooth vanishing factors on separate growth blocks.
Then \(D\) of §2 fills a component of their common zero
locus, because that locus is smooth of dimension \(r-2\)
near the generic point. In independent within-block ratios,
with Laurent monomial factors removed, it is locally a
product. The ratios can be taken on a finite torus cover
if needed. Its tangent annihilator is the span of the
two log gradients, supported on independent sum-zero
blocks. Thus (2) forces \(\lambda\) into this span.
At least one projection of \(\lambda\) on these blocks
is nonzero and is parallel to its block gradient. Since
the family fills the component, that block's vanishing
factor has constant logarithmic normal on a whole
component in its own variables.

As in §2 of [the equal-height proof](A_WALL_ZERO_VALUE.md)
this component is binomial. Indeed take a primitive
character in the rational normal direction. Its
differential vanishes along the component, so it is
constant there. The component is the entire corresponding
fiber by dimension. This direction must be an edge
direction of the block polytope, hence a root. This
root kills every vector of \(S\), in particular \(v\),
impossible.

## 6. A confluent check for at most two odd labels

The [two-cluster calculation](A_WALL_TWO_SIGN.md) gives
a finer description. Here is an independent multiplicity
argument sufficient with the theorem above. Work on one
block with \(l\) letters and at most two odd adjacent
differences of its partition. Its Weyl exponents after
a common shift form a list of length \(l\) with at most
two even gaps. Every zero of the block character at real
nonzero letters has multiplicity at most two. If there
is at most one even gap the bound is one, and if all
gaps are odd there are no zeros.

Write \(V(t)=(t^{e_i})_{i=1}^l\) for the column of powers,
and \(V^{[a]}(t)=V^{(a)}(t)/a!\). At distinct nonzero
cluster centers \(t_b\) of multiplicities \(s_b\), the
alternant after within-cluster Vandermonde removal uses
columns \(V^{[a]}(t_b)\), \(0\le a<s_b\). The remaining
denominator is a unit. A single cluster gives an
invertible Wronskian, so assume at least two clusters.
Moving just one letter at \(t_b\) through \(t_b+h\)
retains all but that cluster's last column, replacing
it by
\[
          V^{[s_b-1]}(t_b)+hV^{[s_b]}(t_b)
                           +h^2 V^{[s_b+1]}(t_b)+\cdots .
\]
This follows by ordinary Taylor expansion, subtracting
the other columns and dividing by \(h^{s_b-1}\).
At distinct clusters these replacements can be made
simultaneously.

Descartes on the two signs counts at most \(l-1+d\)
nonzero real roots with multiplicity for a nonzero
polynomial in these powers when there are \(d\le2\)
even gaps. Indeed a gap contributes at most one or two
variations according as it is odd or even. Missing terms
can be reinserted with arbitrary signs without reducing
the count. Also there is a subsystem of \(l-d\) exponents
alternating in parity, obtained by taking one from each
run. Hence any \(l-d\) confluent columns obtained by
shortening clusters at the top are independent.

Suppose the block value is zero. For \(d=0\) this already
contradicts Descartes, so \(1\le d\le2\).
The evaluation matrix has corank at most \(d\). In
corank one, a nontrivial column dependence uses some
cluster's last column. Otherwise deleting two last
columns would leave a dependence. For \(d=1\) it is
already impossible to omit one last column. Let \(P\)
be the polynomial defined by a left null vector.
At the chosen cluster \(P\) has order at least \(s_b\)
and at most \(s_b+d-1\), by Descartes and the other
prescribed roots. Moving the single letter as above,
the first nonzero determinant coefficient then occurs
by degree \(d\), by the rank-one adjugate formula.

In corank two, necessarily \(d=2\). One can bound the
multiplicity without needing the sharper observation
that this corank cannot occur. Delete the top columns
at two distinct clusters. The remaining \(l-2\)
columns are independent. Their span already contains
both deleted columns, and its annihilator is the
two-dimensional left kernel. On this kernel the two
functionals evaluating the next derivatives
\(P^{[s_b]}(t_b)\) at the two chosen clusters are
independent. Otherwise a nonzero polynomial would have
at least \(l+2\) nonzero real roots with multiplicity.
Thus the coefficient of the product of the two letter
increments is nonzero by the column replacement formula.
This gives the same bound.

Returning to a face, ordinary letter multiplicity agrees
with multiplicity in log coordinates. Restricting to the
sum-zero Cartan does not change it, by homogeneity.
The number of even gaps over all its blocks is at most
the number of odd Dynkin labels of the competing weight.
For at most two such labels every nonzero face Laurent
polynomial therefore has multiplicity at most two on
the real torus, since the multiplicities of its block
factors add. This gives an alternative higher-height
exclusion for those inputs.

## 7. Three odd labels in one block

The following gives a further bound, not an exclusion of
higher-height competitors with three odd labels. In one
Schur block with exactly three even exponent gaps, a real
torus zero of multiplicity at least three must have
exactly two distinct letter values. Their ratio belongs
to a finite list determined by the shape. The multiplicity
is at most four.

Use the confluent notation of §6. Now each nonzero
combination of the \(l\) powers has at most \(l+2\)
nonzero real roots, and every list of \(l-3\) confluent
columns shortened at the top is independent. One may
delete an exponent at either end of a run of repeated
parity to reduce the number of even gaps by one.
Deleting two such exponents gives \(l-2\) powers with
one even gap, admitting at most \(l-2\) nonzero real
roots. Therefore the full matrix has corank at most two,
since a left kernel of dimension three would allow both
coefficients to be set to zero.

### Corank one

Let \(c\) be the dependence of columns. At cluster \(b\)
let \(h_b\) count the consecutive last columns whose
coefficients vanish, taking \(h_b=s_b\) if entirely
absent. Write \(p_b\) for the extra multiplicity of
the left-kernel polynomial \(P\) at \(t_b\), beyond
\(s_b\). We have
\[
                    \sum_b h_b\le2,\qquad \sum_b p_b\le2
\]
by column independence and Descartes. At least two
clusters occur in \(c\), since columns at any one
nonzero point are independent.

At every cluster used in \(c\), the order is at most
\(1+h_b+p_b\). To see this, vary the last \(h_b+1\)
letters in that cluster and keep all other letters
fixed. In the quotient by all fixed columns we have
dimension \(h_b+1\), since the unique dependence has
been broken. Put \(j=s_b-1-h_b\).
The column \(V^{[j]}(t_b)\) is zero in the quotient
by that dependence. The next \(h_b\) columns are
independent. The first further column breaking their
span has index \(s_b+p_b\) by the left kernel.
After dividing the varying columns by the individual
powers of their increments of order \(j\), the earliest
nonzero alternant uses powers
\(1,\ldots,h_b,1+h_b+p_b\). Dividing out the varying
Vandermonde subtracts degrees \(0,\ldots,h_b\).
The resulting initial is nonzero since these powers
are distinct. This proves the asserted bound.

Multiplicity at least three thus requires
\(h_b+p_b\ge2\) for each used cluster. The bounds
force exactly two used clusters, no other clusters,
and equality at both. The multiplicity is then three.

### Corank two

Let \(L,R\) be the two-dimensional left and right kernels.
For each cluster define
\[
 d_b\in L^*,\quad d_b(P)=P^{[s_b]}(t_b),\qquad
 r_b\in R^*,\quad r_b(c)=c_{b,s_b-1}.
\]
All \(d_b\) are nonzero. Indeed, deleting one exponent
as above gives a nonzero kernel polynomial in \(l-1\)
powers with two even gaps, hence having exactly the
\(l\) prescribed nonzero real roots with no extras.
If some \(r_b\) vanished, deleting the last column
there would leave rank \(l-3\), contradicting the
\(l-2\)-exponent subsystem with at most \(l-2\) roots
on \(l-1\) prescribed conditions.
Among any three distinct clusters the \(d_b\) span
\(L^*\), by the root bound, and the \(r_b\) span
\(R^*\), by independence on deleting three top columns.

The coefficient of the product of two distinct
single-letter increments in different clusters
\(b,c\) is nonzero if \(r_b,r_c\) and \(d_b,d_c\)
are both independent pairs. Indeed the fixed columns
are then independent, and the two replacements in
the quotient by them are independent too.
Thus each pair must have either proportional \(r\)'s
or proportional \(d\)'s. Each of these relations is
a matching on the clusters by the preceding
independence of every triple. Two matchings cannot
cover the three edges on any three vertices.

There are consequently just two clusters \(x,y\).
Use \(d_{x,1}(P)=P^{[s_x+1]}(x)\) and, where
\(s_x\ge2\), \(r_{x,1}(c)=c_{x,s_x-2}\).
Then \(d_x,d_y,d_{x,1}\) span \(L^*\) by the
root bound, and \(r_x,r_y,r_{x,1}\) span \(R^*\)
by the shortened-column bound.

* If \(r_x,r_y\) are independent, \(d_x,d_y\) are
  proportional. The coefficient with a single moved
  letter in each cluster and orders two at \(x\), one
  at \(y\), is nonzero using \(d_{x,1},d_y\).
* If \(r_x,r_y\) are proportional and \(d_x,d_y\)
  independent, arrange \(s_x\ge2\). Move two \(x\)
  letters by \(u,-u\) and a \(y\)-letter by \(v\).
  The two highest \(x\)-columns change in degree two
  by \(u^2 V^{[s_x]}(x)\) and
  \(u^2 V^{[s_x+1]}(x)\), by Taylor expansion and
  adding and subtracting the two varying columns.
  More explicitly, keep the fixed columns through
  order \(s_x-3\), divide the two moved columns
  by their increments to power \(s_x-2\), and take
  the even and odd parts divided by \(1,u\).
  Only the first correction contributes to \(u^2 v\)
  because \(r_x,r_y\) are proportional. Its contribution
  is nonzero by independence of \(r_{x,1},r_y\)
  and \(d_x,d_y\).
* If both pairs are proportional, take \(s_x\ge2\)
  and vary the same two \(x\)-letters alone.
  The other fixed columns are independent because
  \(r_x,r_{x,1}\) are. Both new degree-two corrections
  give independent columns modulo the fixed ones by
  independence of \(d_x,d_{x,1}\). Hence the degree-four
  coefficient is nonzero.

Finally, homogeneity reduces the two-cluster zero to
a root of the univariate specialization \(f(1^{s_x},z^{s_y})\),
with superscripts denoting repetitions. Its value at
one is positive, giving only finitely many ratios.

The order-four bound is sharp at the level of face
polynomials. With shifted gaps \(2,2,2\) on four
letters the Schur polynomial is \(\prod_{i<j}(t_i+t_j)\).
At \((1,1,-1,-1)\) four factors vanish. This observation
alone makes no claim that such a face is realized by
an actual inverse on the marked branch.
