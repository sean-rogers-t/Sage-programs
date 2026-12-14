# An asymptotic irreducibility theorem for the E6 log Jacobian

## 1. What the extra assertion gives

Keep the simple simply connected complex group E6 and the
[notations for inverse monodromy](E6_ALL_CLASSIFICATION.md).
Let \(n=6+\sum_i d_i\), where \(d_i\) are the six ordinary
Dynkin labels of a nonzero highest weight. Write
\[
       F=D\chi_\lambda,\quad J=\det D^2\chi_\lambda,\quad
       P=\text{weight lattice},\quad M=Q+\mathbb Z\lambda .
\]
Use the effective torus of lattice \(M\). One may divide the map
by the trace scalar as usual. This leaves all assertions unchanged.

**Theorem (project deduction).** Apart from a finite set of highest
weights, the following assertions hold.

* If some \(d_i=0\), the full determinant \(J\) is reduced
  irreducible up to Laurent units.
* For any support the **only** determinant prime giving an affine
  branch hypersurface is the distinguished prime \(K\) of the
  classification. It maps birationally onto its image. At a
  general point of this branch there is a single ordinary fold
  on the effective torus.
* For this branch \(B_\lambda\), with ordinary total degree on
  the ordered Cartan and effective sheet count \(p_\lambda\),
  \[
              6p_\lambda \ \le\ \deg B_\lambda\ \le\ C n^6.
                                                               \tag{1}
  \]
  Thus \(\deg B_\lambda=\Theta(n^6)\). For any fixed finite list
  of distinct weights outside the exceptional set, the degree
  of the reduced **nonconical** ramification of their product
  of packet signs is exactly the sum of these degrees.

The affine branch in the second statement concerns critical values
of points on the torus. Nonproper hyperplanes can give additional
ramification in the normalized finite cover. There is no claim here
that the asymptotic exceptional set is empty. The all-weight group
classification and the [two sign minima](E6_ALL_SHARP_AUDIT.md)
are independent of these exceptions.

Here is the main new step. The mixed-support argument bounds the
Newton polytope of a possible extra factor independently of the
positive labels. That fact alone would leave room for factors
with coefficients depending on the labels. We use the *whole*
Weyl numerator to exclude such a sequence. The proof combines
bounded relations among monomials with a determinant at a
limiting direction in the closed chamber. The latter direction
can have any number of additional zero labels.

## 2. Inputs from the vertex and edge arguments

Assume some \(d_i=0\). On each ray use the earlier
[end](WALL_DET_END_RAYS.md) and
[internal](WALL_DET_INTERNAL_RAYS.md) results. In the other cases
write \(J=K A\) up to units, with the following properties.

1. \(K\) is the simple distinguished prime. The remaining product
   \(A\) can be normalized to constant one in the lowering letters
   \(x_i=t^{-\alpha_i}\). Its polytope is a translate of the Weyl
   orbit polytope of a dominant weight with labels \(\ell_i\).
2. The \(\ell_i\) are uniformly bounded. The simple edge
   polynomial of \(A\) at node \(i\) is \((1+x_i)^{\ell_i}\).
   In particular no such edge vanishes at \(x_i=1\).
3. The full determinant has no binomial prime, even on the
   weight torus.

For simple vertices use [the face test](WALL_FACE_SIEVE.md), §1.
For nonsimple mixed vertices use the
[distinguished factor](E6_ALL_VERTEX.md), the
[active edge conclusions](E6_ALL_CLASSIFICATION.md), §3B, and
the [one-edge multiplicity caps](E6_ALL_SIEVE.md), §2.
Each active multiplicity at \(-1\) is bounded by the sum of
four numbers at most two, independently of the labels. The
inactive cases are bounded by the finite table of angular
powers. We use the actual edge conclusion here, although for
the argument below any uniformly bounded list of edge factors
avoiding \(x_i=1\) would suffice. For property 3 use
[the wall binomial exclusion](WALL_GEOMETRY.md).
The choice of lattice is relevant. Laurent polynomials on
the root torus pull back to the full weight torus, and we
factor the complementary product there. Binomial primes are
excluded on this cover too. The conclusion \(A=1\) descends
to \(M\) and the distinguished prime is simple there.

The strictly dominant case is **different**. With
\(m=\gcd_i(d_i+1)\) it has the known project factorization
\[
                 J=\chi_{(m-1)\rho}^{\,4} K
\]
up to a unit, by [the regular determinant theorem](ADE_REGULAR_DETERMINANT.md).
The removed components are contracted into root lines. We
make no boundedness assertion for this product.

## 3. A bounded relation lemma

Use a fixed lattice of rank \(r\ge2\). Let \(R\) be an irreducible
Laurent hypersurface equation of bounded support up to translation,
with no nontrivial character constant on it. For any minimal linear
dependence over \(\mathbb C\) among at most \(s\) characters
\(t^{u_i}\) on \(R=0\), all differences \(u_i-u_j\) are bounded
by a constant depending only on this support bound, \(r,s\).

Here is a proof. Translate \(R\) to an ordinary polynomial of
degree at most \(d\) with no coordinate factor. In logarithmic
coordinates the derivations
\[
              (D_j R)D_i-(D_iR)D_j
\]
span the tangent space at the generic point. They induce
derivations of its function field with simultaneous constants
\(\mathbb C\), by characteristic zero. Write \(k\le s\)
for the length of the minimal dependence. Form rows by applying
all words in these derivations to the tuple of characters.
Words through length \(k-2\), including the empty word, give
rank \(k-1\) over the function field. Indeed if the ranks stop
increasing earlier the row space is stable under the derivations.
Its reduced row echelon basis must be constant, since each
derivative belongs to the space and has zero pivot entries.
This gives extra constant linear dependencies, impossible.

Choose \(k-1\) independent rows. On extracting \(t^{u_i}\)
from column \(i\), all entries have representatives of degree
at most \((k-2)d\). This follows by the product rule, since
each new derivative costs at most \(d\) regardless of the
exponent vector. The signed maximal minors before extraction
are proportional to the coefficients of the unique dependence.
All are nonzero. Ratios after extraction therefore express
\(t^{u_i-u_j}\) as constants times quotients of polynomials
of degree at most \((k-1)(k-2)d\).

On the normalization of the projective closure of \(R=0\),
let \(H\) be the pullback of the hyperplane class. This is
ample and \(H^{r-1}\le d\). Each order of a coordinate ratio
is bounded by \(d\), and each order of the polynomial quotients
above is bounded by \((k-1)(k-2)d^2\). Indeed homogenize the two
sections to the same degree and intersect their effective zero
divisors with \(H^{r-2}\). Every prime contributes at least one
per unit of multiplicity. The matrix of orders of the \(r\)
coordinate functions has full column rank. Otherwise a nonzero
integral combination would give a character with zero divisor,
hence constant by normality and properness. Choose \(r\)
independent rows. Their integral determinant is nonzero and
their entries are bounded, so Cramer's rule bounds every
difference as claimed. In our application the nonconstant
character hypothesis is exactly the absence of binomial primes.

## 4. The extra factors have a genuine limit on the torus

Suppose \(A\ne1\) along an unbounded sequence of weights.
Pass to a fixed support and fixed labels \(\ell_i\). Its
normalized hull is fixed. We show that all coefficients of
the normalized \(A\) are bounded. This prevents its projective
limit from losing the extreme terms.

Use the [greedy Newton argument](WALL_DET_NEWTON.md).
Choose positive integral costs \(c_i\) for the simple lowering
letters that separate the finitely many possible monomials of
\(A\), with unique shortest paths and a unique most expensive
endpoint in the shortest-path forest. One may choose away from
ties of distinct path vectors. Coincident path vectors cannot
give distinct minimizing paths to different endpoints since
both starts would then be active and the single-node costs
would be smaller. Substitute \(x_i=z^{c_i}\) after stripping
\(t^{6\lambda}\) from \(J\). By Cauchy–Binet its coefficients
are nonnegative. The first exponent \(k_0\) is fixed by the
support. The coefficient there is at least \(c n^2\) for
a fixed \(c>0\) once \(n\) is large. Indeed choose the basis
\(\lambda,\lambda-\beta_i\) for the five shortest path
deficits other than the last one. The omitted endpoint is
a leaf of the forest, so the other five deficits form a
unimodular basis on the remaining coordinates. The determinant
in simple-root coordinates has absolute value \(a_j\) at the
omitted node. All simple-root coordinates of \(\lambda\)
are bounded below by a fixed positive multiple of \(n\) for
large \(n\), by positivity of the inverse Cartan matrix.

The coefficient at any exponent \(k\) is at most
\(C n^2(1+k)^b\) for fixed \(C,b\). Each of the six weight
deficits is bounded in height by \(k\). There are polynomially
many possibilities and their multiplicities have a polynomial
bound by ordered monomials in the fixed list of negative root
vectors. Subtract the first weight in the determinant from
each of the other five to get the asserted bound on its square.
It follows by a geometric series with polynomial coefficients
that the determinant after substitution has no root on
\(0<|z|<\epsilon\) for some uniform \(\epsilon>0\).
The purely algebraic substitution can equivalently be made
on a cover clearing all powers.

The substituted \(A\) has constant one and bounded degree,
with all roots outside that disc. Its coefficients are bounded
by the elementary symmetric functions of the reciprocal roots
in absolute value. The separating costs give the multivariate
bound. Also every vertex coefficient of \(A\) has modulus one,
by Weyl stability up to units and normalization. For example
each reflection acts by a monomial and a scalar of square one.
Hence a subsequential limit \(A_\infty\) has the same orbit
hull and the same simple edges. It has no common factor with
the Weyl denominator \(\Delta\). Indeed a root binomial at
value one would, after a Weyl change, be a simple-root binomial.
On the corresponding simple wall in the dominant cost chamber
the leading face would be divisible by this binomial. That
face is a point or has polynomial \((1+x_i)^{\ell_i}\),
neither of which is divisible. The roots are primitive in
the E6 weight lattice.

This argument also lets us follow an individual prime of \(A\)
on the weight torus. All summand hulls are bounded up to
translation by additivity of widths. Normalize each at its
highest term for a common generic cost. There are boundedly
many nonunit factors, counted with multiplicity, since the
sum of coordinate widths bounds their number. Pass to fixed
hulls with these translations. Each factor has bounded
coefficients by the same univariate substitution, choosing
the costs also separating the translated supports in \(P\)
and clearing denominators. The product of the limits, up to
a fixed monomial, is \(A_\infty\). At least one sequence of
primes \(R_j\) thus has a nonmonomial limit \(R_\infty\),
and each irreducible factor of that limit is coprime to
\(\Delta\). We do not assume that the limit itself is reduced
or remains irreducible.

## 5. A limiting determinant cannot vanish on such a divisor

Write \(L_j=\lambda_j+\rho\), \(n_j\) for the corresponding
size, and \(\nu_j=L_j/n_j\to\nu\) after passage to a subsequence.
In particular \(\nu\ne0\). As in [the degree argument](E6_ALL_GROWTH.md)
expand the cleared determinant
\[
     \Delta^{18} n_j^{-12}J_j
       =\sum_k c_k(\nu_j,1/n_j)\,t^{A_kL_j+b_k}.
\]
The number of uncombined terms is fixed by the Weyl formula.
For each pair of terms arrange by a common subsequence that
their frequency difference is constant or tends to infinity
in norm. The former relation partitions the indices into
clusters.

On \(R_j=0\) the displayed relation splits into a vanishing
sum for each cluster, for all sufficiently large \(j\).
Indeed decompose any linear relation into minimal ones by
successively subtracting a minimal dependence to remove one
nonzero term. By §3 and the uniform degree bound none can
cross clusters once \(j\) is large. Vanishing coefficients
can simply be omitted. This proves divisibility in the full
weight lattice, since \(R_j\) is prime there.

Fix a single \(L_*\) from this sequence. Within a cluster
replace \(L_j\) in every frequency by \(L_*\). This only
translates that partial sum by a single monomial. Its fixed
support now allows passage to the limit. Each limiting
cluster polynomial is divisible by \(R_\infty\). To check
this, quotients of nonzero partial sums have bounded Laurent
support by additivity of upper and lower exponents in each
coordinate. Their coefficients stay bounded, since otherwise
normalizing an unbounded subsequence would give a nonzero
polynomial killed by \(R_\infty\). Zero partial sums present
no problem.

Within any cluster \(A_k\nu\) is constant. Multiply each limiting
term by \(e^{\langle A_k\nu,X\rangle}\) and regroup. A scaled
derivative hitting the denominator has limit zero, so we obtain
the expression
\[
   \Delta^{12}\det\left(
       \sum_{v\in W\nu} B_v(t)e^{\langle v,X\rangle}vv^t
                 \right),\qquad
       B_v=\sum_{w\nu=v}\det(w)t^{w L_*}.                       \tag{2}
\]
This must vanish identically modulo every irreducible nonunit
factor \(R_0\) of \(R_\infty\). It suffices to treat the
exponentials as formal characters in the additive group
generated by the finitely many vectors involved.

Choose a nonzero exponent difference \(\delta\) in \(R_0\).
Every \(B_v\) is nonzero by regularity of \(L_*\), and has
width zero in the direction \(v\), because
\((wL_*,v)=(L_*,\nu)\). Hence
\[
          (v,\delta)\ne0 \ \Longrightarrow\ B_v\ne0\bmod R_0.
\]
The vectors on the left span the ambient space. Here we use
a specific property of E6. Its invariant quartics are multiples
of the norm to the fourth power. For completeness, in the
orthogonal decomposition at a D5 parabolic use coordinates
\((x_1,\ldots,x_5,s)\). A D5 invariant quartic is
\[
       a\sum x_i^4+b|x|^4+c|x|^2s^2+d s^4
\]
by permutations and even sign changes. The remaining simple
reflection has normal \((1,1,1,1,1,\sqrt3)/2\) up to choices
of signs, since the projection onto D5 is a spin weight
and the squared root length is two. Its normal derivative
must vanish at \(\sum x_i+\sqrt3 s=0\).
Setting \(s=0\) first forces \(a=0\). Substituting
\(\sum x_i=-\sqrt3 s\) then gives \(c=2b=2d\).
In particular \(\sum_{v\in W\nu}(v,x)^4\) is a *positive*
multiple of \(|x|^4\) on real vectors. Comparing the quadratic
term along \(x=\delta+t y\) shows
\(\sum_v(v,\delta)^2(v,y)^2>0\) for each nonzero real \(y\).
This proves the span.

Work over the fraction field modulo \(R_0\). Among the surviving
vectors choose a linear functional giving distinct scores, and
take the greedy basis in decreasing score order. This uniquely
maximizes the total score, by the prefix rank argument in the
growth proof. The highest exponential term of the determinant
in (2) has nonzero coefficient, by Cauchy–Binet. The denominator
factor is nonzero modulo \(R_0\) by §4. This contradicts the
required vanishing. It proves the irreducibility assertion.

## 6. Consequences and precise limits

On the walls we now have just the distinguished prime for
all sufficiently large weights. Off the walls the other primes
are contracted by §2. The existing [all-support theorem](ALL_SUPPORT_SINGLE_FOLD.md)
gives a nonconical branch with a single ordinary critical
packet over its general point, outside its own finite
exceptional set. There is no central element acting by
minus one in type E6. Necessarily this branch comes from
\(K\). This proves generic degree one on that prime and
also shows that the only affine divisorial critical values
from the torus are on \(B_\lambda\).

A general ordered line avoids the images of contracted
components and meets \(B_\lambda\) transversely in
\(\deg B_\lambda\) points. At every such point there is one
ordinary fold. Thus \(R_{\rm int}=\deg B_\lambda\) in the
[interior ramification estimate](E6_ALL_ESCAPE_ORDERS.md),
§3, giving the first inequality of (1). For the upper bound
intersect \(J=0\) with the five affine equations for the line
pulled back by the gradient. In a fixed lattice basis all
degrees after clearing monomials are \(O(n)\). There are two
possible effective lattices, a bounded choice. Bézout for
isolated points gives the stated order bound. Now apply
[uniform degree growth](E6_ALL_GROWTH.md). The support of each
individual sign away from cones consists precisely of its
one reduced branch, by the fold and conical escape. Their
prime equations are distinct by [the sign argument](E6_ALL_SIGN_ORBITS.md),
so degrees add for products.

Even **without** using the earlier asymptotic single-fold
theorem, §§2–5 imply the wall irreducibility assertion.
For all sufficiently large weights one then has
\[
       6p_\lambda\ \le\
       [\mathbb C(K):\mathbb C(B_\lambda)]\deg B_\lambda
       \ \le\ C n^6.
\]
This follows by counting all the ordinary ramification
points of the simple prime on a general line. Removing the
mapping-degree factor uses the separate single-fold input.
No effective small exceptional list for either of the two
asymptotic arguments is furnished here.

The proof of §§3–5 also indicates what is portable. Bounded
nonbinomial factors can be tested by the same argument whenever
their limit has a factor prime to the Weyl denominator and
each nonzero limiting orbit has the spanning property used
in §5. The nonbinomial and bounded-edge inputs matter.
The proof gives no analogous conclusion for arbitrary
representations of other types without such inputs.
