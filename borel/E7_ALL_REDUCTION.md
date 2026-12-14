# Varying the highest weights and the characteristic together

## 1. A uniform form of the E7 inverse theorem

Let \(D\ge2\) be integral. Use **all** split simply connected
E7 highest weights with \(0\le d_i\le D\), excluding zero.
Use reductions of the characteristic-zero irreducible trace
maps. One may take integral highest-weight lattices and invert
the trace denominators. Our statements concern these reductions,
with the given formal characters. We do not replace them by
arbitrary modular simple characters. The bases are the ordered
Cartan, the simultaneous Weyl quotient and the Lie algebra.

**Theorem (project deduction).** There is a computable positive
integer \(M_D\) with
\[
                           \log M_D\le D^{O(1)}
\]
such that in every characteristic \(\ell\nmid M_D\) the generic
degrees and geometric and split finite-field arithmetic groups
of the original maps, jointly and with the Weyl marking, are
exactly those in the [characteristic-zero theorem](E7_ALL_CLASSIFICATION.md).
One may exclude a single hypersurface of degree \(D^{O(1)}\)
on the ordered base, Weyl stable, to obtain all the specified
finite étale fibers there. The exponents and constants here are
absolute for this type. No small explicit numerical cutoff for
\(\ell\) is proposed. In particular there are at most polynomially
many excluded primes, although their sizes can be much larger.

Here is a simultaneous limit with **no** dependence on a
Chebotarev constant for the very large labeling cover.
Choose a fixed number of distinct weights in this box, possibly
depending on \(q\). Suppose that
\[
 \operatorname{char}\mathbb F_q\nmid M_D,\qquad
 \log D=o(\log q),\qquad
 \min_i p_i\longrightarrow\infty .
\]
Then as \(q\to\infty\) the numbers of rational inverses for a
uniform target converge jointly in distribution to **twice
independent Poisson variables of mean \(1/2\)**. In particular
the joint probability that all \(s\) chosen maps have a
rational inverse tends to \((1-e^{-1/2})^s\). This holds on
all three bases, also conditional on each Weyl type on the
regular semisimple locus for the latter two. The statement
about the distribution extends to whole targets, as the
excluded set has probability \(o(1)\). We do not estimate
moments of arbitrary positive-dimensional exceptional fibers.

One sufficient condition on prime fields is to take any
\(D=\ell^{o(1)}\) and omit a density-zero set of primes,
independent of the choice of entries in the box. Indeed in a
dyadic interval up to \(X\) use the largest box for that
interval. The number of excluded primes from its integer is
\(X^{o(1)}\), whereas there are order \(X/\log X\) primes
there. Alternatively the unrestricted large-characteristic
condition \(\log\ell>D^C\) suffices for some absolute \(C\).
The packet growth input for replacing \(\min p_i\to\infty\)
by growth of each highest weight is
[the uniform degree estimate](E6_ALL_GROWTH_REVIEW.md).

The crucial economy is to certify a single orbit on **six**
oriented packets, together with discriminants. Directly
spreading all \(2^{p-1}p!\) labelings would not provide the
asserted size bound. The larger isogenies in
[the finite-field note](E7_ALL_FINITE.md) are outside this
quantitative assertion.

## 2. Bounded presentations and the two primitive elements

Call a collection small here if it has \(D^{O(1)}\) members,
degrees and coefficient bit sizes bounded by \(D^{O(1)}\),
in a bounded number of variables per polynomial. Common
denominators are allowed with the same bounds. Keep a product
of nonzero integers whose divisibility will be excluded. A
small number of nonzero coefficients of small polynomials may
always be included. Thus a specified nonzero minor or
discriminant remains nonzero as a polynomial after reduction.
Including any fixed finite number of bad root-system primes,
in particular 2 and the prime divisors of \(|W|\), is harmless.

Here are the elementary bookkeeping facts used below.

* Products and polynomial-size determinants of small data
  remain small at any fixed number of such stages. Clear
  denominators first and bound coefficient sums by products
  and the factorial in the determinant. In fixed dimension the
  number of monomials of polynomial degree is polynomial.
* Primitive integral factors are small too. Substitute powers
  of one variable with places in base one greater than the
  total degree. This keeps all coefficients of each factor
  distinct by exponent. The resulting univariate degree is
  polynomial. The leading coefficient of any integral factor
  divides the integral leading coefficient and all its roots
  have the usual Cauchy bound of the original polynomial.
  Expanding gives polynomial bit size. Gauss's lemma handles
  rational factors. The same degree bound for factors without
  the height assertion holds over every field.
* In the fundamental weight coordinates of \(T\), every entry
  of \(h=F_\lambda(t)\) has Laurent support in a box of side
  \(O(D)\) and small rational coefficients. This follows from
  the orbit hull, Weyl dimension formula with 63 positive roots
  and the fixed size of the trace matrix. Include its determinant
  and the required denominators in the excluded integer.
  The derivative at 1 stays the identity. Thus the map remains
  dominant and generically separable.

Fix one entry and put \(N=2p\le O(D^7)\) by the degree bound.
Choose a **Weyl invariant** Laurent polynomial \(w(t)\) separating
all \(N\) actual generic inverses in characteristic zero.
For a direct construction take linear combinations of the orbit
sums of a fixed finite set of monomials. These separate distinct
orbits. Indeed two disjoint Weyl orbits in the torus have at
most \(2|W|\) points altogether. The coordinate letters separate
points, so products of at most \(2|W|-1\) affine linear factors
interpolate their values. Average over \(W\). This proves
sufficiency of a fixed set. On a generic ordered fiber no
two distinct inverse points are Weyl conjugate by regularity
of \(h\). The union of fewer than \(N^2\) linear conditions on
the coefficients may be avoided by an integer grid of side
\(N^2+1\), by elementary polynomial interpolation.

Use also \(u(t)=\chi_{\rm Ad}(t)\). This is constant on each
pair and separates the generic pairs by
[the zero-fiber argument](E7_ALL_HEIGHT.md), §4. Equivalently
it is not in the base since the inverse through 1 is étale
and the adjoint traces at order-two points above zero are
not all equal. Pair primitivity then gives separation.

For either \(l=w,u\), form the primitive integral relation
\(P_l(h,X)\) of \(X=l(t)\). It has degree \(N,p\), respectively,
in \(X\). To bound its total degree take monomials of degree
at most \(m\) in the eight functions \(F_1,\ldots,F_7,l\).
There are order \(m^8\) of them in a Laurent box with at most
\(O((Dm)^7)\) terms. Taking \(m=C_0D^7\) with a sufficiently
large fixed constant produces a relation. The height-one
kernel is principal, so the first degree giving a relation is
the total degree of its generator. At this degree the kernel
is one dimensional. Coefficients are given by minors of a
small matrix. Exclude one maximal nonzero minor and a nonzero
leading coefficient. The same substitution in the Laurent
domain after reduction over the algebraic closure then has
the same one-dimensional kernel at that degree, so \(P_l\)
is still the primitive relation up to a constant. A factor
of smaller total degree giving a relation would supply more
than one independent relation by multiplication. Keep the
discriminant in \(X\) nonzero as well.

To ensure that \(w\) still generates the entire extension,
repeat the relation construction for \(w+s t_j^{\pm1}\) with
the independent parameter \(s\). Now there are nine functions
including \(s\) with eight variables. The monomials have
at most \(O(m(Dm)^7)\) possible terms. The same bounds hold.
The relation \(P(h,s,X)\) has degree \(N\) in \(X\), since
the perturbed primitive element separates all conjugates.
At \(s=0\) the polynomial is not identically zero by primitivity
and is a nonzero multiple of \(P_w\) over \(\mathbb Q(h)\).
It is therefore separable there. Differentiation gives
\[
          t_j^{\pm1}=-P_s(h,0,w)/P_X(h,0,w).
\]
Preserve the nonzero resultants of the denominators with \(P_w\).
These identities retain **all** torus coordinates after reduction.
Consequently on inverting the indicated leading coefficients,
discriminants and resultants the inverse scheme is the root
scheme of \(P_w\). In detail, the root algebra with monic
equation embeds in the Laurent algebra by generic minimality
and freeness over the localized base. The formulas show
surjectivity on the generators. The \(u\)-roots label its
pairs by degree and the two original involutions, which are
still generically free. Shrink also by the discriminant and
leading coefficient of \(P_u\). The degree-two map to that
finite étale root cover and its free involution then persist
over the open. This follows by étale-local trivialization and
connectedness of the base. Taking the product of all Weyl
translates of the inverted polynomials and the root hyperplanes
maintains polynomial degree.

## 3. A small certificate of irreducibility

For clarity here is the logarithmic derivative test we need,
with proof. Compare the effective irreducibility framework of
[Kaltofen](https://kaltofen.math.ncsu.edu/bibliography/95/Ka95_jcss.pdf).
Let \(R\in\mathbb Z[x_1,\ldots,x_n]\) be absolutely irreducible
over characteristic zero of degree \(d>0\), with \(n\) fixed.
In the coefficients of \(\deg A_i<d\) impose the linear equations
\[
                       d_{\rm ext}\left(\frac{\sum A_i\,dx_i}{R}
                                           \right)=0
\]
by clearing \(R^2\). The solution space in characteristic zero
has dimension one. At the generic smooth point of \(R=0\) use
\(R\) and \(n-1\) other coordinates as étale coordinates. The
double-pole coefficients force all tangential numerators to
vanish modulo \(R\). The simple pole then has residue with
vanishing tangential differential, hence constant over the
algebraically closed constants in characteristic zero. Subtract
this constant times \(dR/R\). All its numerator coefficients
now vanish generically modulo \(R\), thus identically by degree.
Conversely \(dR/R\) is a solution.

Exclude one maximal nonzero minor and degree loss, and primes
\(\ell\le d\). In the reduction any two distinct irreducible
factors over the algebraic closure would give two independent
logarithmic derivatives by taking residues. They have the
required numerator degrees even if other factors are repeated.
Exclude pure powers too by preserving the nonzero discriminant
in a variable of positive degree, together with its leading
coefficient. This proves absolute irreducibility after reduction.
The linear matrix has polynomial dimension in \(d\). This
argument bounds the bad integer for each small absolutely
irreducible polynomial without using a bound on the size of a
Galois closure.

## 4. Retaining the group and all simultaneous signs

Enumerate the generic roots of the monic version of \(P_w\)
as \(w_i\). Form the resolvent with roots
\[
                       \sum_{a=1}^6 c_a w_{i_a}
\]
for **all** \(N^6\) ordered tuples, allowing repetition.
Choose integer \(c_a\) in \([0,N^{12}]\) so that the values
are distinct by the grid argument. This is just the
characteristic polynomial of a sum of six operators on the
sixth tensor power of the one-root algebra, each multiplication
by \(X\) on one factor. Thus it has small coefficients after
clearing denominators. Retain degree and nonzero discriminant.

There is one absolutely irreducible factor over the rational
base of degree
\[
                         N(N-2)\cdots(N-10)
\]
in the resolvent variable. Indeed the characteristic-zero group
is transitive on ordered choices of six distinct pairs and
one member of each, with a spare pair to adjust parity. This
orbit is arithmetically stable as well. Take the primitive
polynomial factor and apply §3. On reduction it still gives
one geometric orbit of that size. A tuple repeating a pair
lies in an orbit of size at most \(N^5\), since the equality
or mate relation at two specified positions is fixed. This
is strictly smaller than the displayed number for the degrees
here, \(N\ge7272\). Thus the orbit is exactly all the oriented
choices from distinct packets.

The induced packet action is six-transitive. By the published
classification of multiply transitive groups it contains
\(A_p\), see [the classification summary, p. 7](https://research-repository.st-andrews.ac.uk/bitstream/handle/10023/10228/Sn_pairs9Jan2016.pdf?isAllowed=y&sequence=1).
To control the signs on packets take the product of the
\(X\)-discriminants of the integral \(P_u\) for **all** weights
in the box. Factor over \(\mathbb Q[h]\) and take the product
of the distinct nonconstant primitive factors. This reduced
product is still squarefree over the algebraic closure. Keep
it so by a single integral change of direction with nonzero
top homogeneous coefficient and preservation of its nonzero
univariate discriminant over the other variables. An integer
grid of polynomial side suffices for the direction. Invert
the contents as well. Every old factor therefore remains
nonconstant and squarefree with no common component between
different factors. By the characteristic-zero sign theorem
every nonempty subproduct of the original discriminants has
some such factor to odd multiplicity. The same holds after
reduction, even geometrically. The leading coefficient of a
degree \(p\) polynomial enters its discriminant to power
\(2p-2\) relative to the monic one, so the square classes
here give precisely the packet signs. This single test covers
all sublists.

On actual points the discriminant of \(P_w\) is a square
over \(\mathbb Q(h)\) by the split arithmetic theorem. Its
polynomial square root is integral by normality of
\(\mathbb Z[h]\). For the monic polynomial the corresponding
rational square root is Weyl invariant, since \(w\) is Weyl
invariant and the unmarked group in characteristic zero has
positive sign on the actual points. These rational identities
survive reduction, including under Weyl return. Thus total
flips are even.

It remains to check that all even flips are present once
the packet action is \(S_p\). If the kernel consisted only of constant
flips, the pointwise stabilizer of six packets would map onto
\(S_{p-6}\) with kernel of size at most two. Its orientation
map on these six slots has abelian image of order at most four,
since modulo the image of the kernel it factors through
the abelianization of \(S_{p-6}\). But all \(2^6\) orientations
occur by the tuple orbit. A nonconstant
kernel vector generates all differences. The joint group
now follows from sign independence and the Goursat argument
of [the main theorem](E7_ALL_CLASSIFICATION.md), §4.
Arithmetic and unmarked actions cannot enlarge it by the
discriminant upper bound. The full Weyl marking is independent
by the ordered kernel. Passage to the Lie target uses the
same regular semisimple diagonalization as in characteristic
zero after excluding fixed bad primes of the split root datum.
All operations and the number of weights were polynomially
bounded in the sense of §2. This proves the first assertion.

## 5. Counting fixed tuples instead of all labelings

Fix nonnegative integers \(k_i<p_i\), with bounded sum, on a
bounded number of distinct entries. Count ordered tuples
choosing \(k_i\) distinct packets and one oriented point in
each, with the chosen points rational. On a good fiber this
count is exactly
\[
                      \prod_i 2^{k_i}(N_i/2)_{k_i},
              \qquad (a)_k=a(a-1)\cdots(a-k+1),
\]
where \(N_i\) now counts rational inverse points on that fiber.
The mate is rational when the point is. The geometric group
is transitive on these choices, so the tuple cover is
geometrically irreducible. Its degree is polynomial in \(D\)
for fixed \(\sum k_i\).

On the ordered base use the previous resolvent construction
over the finite field on all tuples, now taking the tensor
product across the chosen entries and positions. For \(q\)
larger than a fixed power of \(D\), one can choose the
separating coefficients in \(\mathbb F_q\) by the grid bound.
The orbit factor for the indicated tuples has coefficients
over the base field by arithmetic stability. Its primitive
polynomial defines a geometrically irreducible affine
hypersurface of degree \(D^{O_{\sum k_i}(1)}\) in eight variables.
Over the good open where the resolvent leading coefficient
and discriminant are units it identifies with the tuple cover
by distinctness and finite étaleness.

The same works on the ordered Cartan twisted by any \(w_0\in W\).
It is a seven-dimensional vector space over \(\mathbb F_q\)
by linear descent. The root values of the chosen invariant
\(w(t)\) are unchanged under Weyl transport, so the polynomials
over the geometric ordered target in monic form are compatible
with descent. Equivalently choose a linear frame of the twist
over a finite extension and substitute in the polynomials.
A primitive orbit factor stable up to scalar descends after
normalizing one coefficient. Linear substitution does not
increase degrees. The tuple hypersurface over this frame
counts the points fixed by Frobenius with the given Weyl
return.

By the affine hypersurface estimate of Cafure and Matera
as recorded in [Slavov, (1.2) and the discussion following it](https://doi.org/10.4153/S0008439522000625),
the count is \(q^7+O(D^{O_{\sum k_i}(1)}q^{13/2})\).
Removing the additional bad base hypersurfaces costs at most
\(D^{O_{\sum k_i}(1)}q^6\) points on the tuple hypersurface.
Indeed they cut proper intersections of bounded product degree
by Bézout. The elementary affine bound is degree times \(q^r\)
in dimension \(r\), by induction slicing each positive-dimensional
irreducible component by the fibers of a nonconstant coordinate.
The base exceptions also have that bound in dimension six and
at most polynomially many tuple points per good target.
Thus on the original good open the mixed factorial moments of
\(N_i/2\) are
\[
              2^{-\sum k_i}
                      +O(D^{O_{\sum k_i}(1)}q^{-1/2}).          \tag{5}
\]
All constants can be taken uniform in \(w_0\) as \(W\) is fixed.

To see the sampling weights, on the free Cartan open any
rational quotient point of type \([w_0]\) has exactly
\(|C_W(w_0)|\) markings with the chosen return. On the Lie
target the number of rational diagonalizations above a fixed
quotient target depends only on that type. More explicitly
the orbit is a homogeneous space by a connected torus of that
type. Lang's theorem gives its count \(|G(\mathbb F_q)|/
|T_{w_0}(\mathbb F_q)|\), since a representative is obtained
by solving the Lang equation for a normalizer lift and the
centralizer is connected. Equivalently count the markings and
diagonalizers together. Hence (5) applies conditionally in
both problems. The discarded regular targets have negligible
proportion by the same twisted counts, and the nonregular
semisimple complement is contained in a fixed discriminant
hypersurface. The ordered case uses \(w_0=1\).

In the simultaneous limit each fixed multi-index is eventually
allowed and the errors in (5) go to zero. The mixed moments
are those of independent Poisson variables of mean \(1/2\).
Bounded higher moments give tightness and uniform integrability
of each lower moment. These limiting moments determine the
law, for instance by the everywhere finite exponential moments
of that Poisson vector. This proves the distribution assertion.
