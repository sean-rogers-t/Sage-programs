# Sharp order of line gonality for an E7 packet

**Project theorem.** Work over an algebraically closed field of
characteristic zero. For each nonzero dominant E7 weight put
\(D=\max_i d_i\), where \(d_i\) are its Dynkin labels. Write
\(p\) for the packet count on the **ordered** target, and \(C_k\)
for the smooth complete curve of unordered \(k\)-subsets of packets
over a general ordered affine line, \(1\le k<p\). There are constants
depending only on the type such that
\[
  p\asymp D^7,\qquad
  \operatorname{gon}(C_k)\gg D^6\asymp p^{6/7},\qquad
  \operatorname{gon}(C_1)=\operatorname{gon}(C_{p-1})\asymp D^6.
  \tag{1}
\]
The lower constant is independent of the weight, support, central
character and subset size. Thus the exponent is sharp for a bound
uniform in the subset size. The individual asymptotic orders for
\(2\le k\le p-2\) are left open. The constants here are qualitative.
See the [explicit estimate](E7_ALL_GONALITY.md) and
[its review](E7_ALL_GONALITY_REVIEW.md) for numerical bounds.

The proof has two inputs from the project. First, [the monodromy
theorem](E7_ALL_CLASSIFICATION.md) gives \(S_p\) on the ordered
packets. This ensures all subsets can be used on one connected
cover. Second, [the Jacobian growth argument](E6_ALL_GROWTH_REVIEW.md),
§1, applies to every simple type, including the angular Levi groups
below. It gives degree of order \(D^r\) for both \(D_{\log}\chi\)
and \(D_{\log}\log\chi\) in rank \(r\). Here \(D_{\log}\) denotes
the gradient in logarithmic coordinates. The first comparison in
(1) follows since passing to packets costs a bounded factor. All
degree statements are geometric and insensitive to the fixed
invertible linear normalization of the target for a given weight.
One can work over \(\mathbb C\) by descent of the finite data to
a finitely generated field and invariance under extensions of
algebraically closed constants.

## 1. Extending a single small pencil in arbitrary dimension

Let \(\pi:X\to\mathbb P^n\) be a dominant generically finite
morphism of degree \(N\) on a smooth integral projective variety
of dimension \(n\ge2\). Write \(H=\pi^*\mathcal O(1)\). A
nonconstant rational function gives a pencil, with its divisorial
fixed part removed. Its degree here is \(H^{n-1}L\), where \(L\)
is the moving divisor class, equivalently the degree of its
polar divisor against \(H^{n-1}\). It is positive since a general
member meets the open where \(\pi\) is quasi-finite. It does not
change on further birational resolution, by the projection formula.

Let \(C\) be the inverse of a general line. A general flag gives
smooth irreducible inverse linear spaces \(X_j\) of dimensions
\(1\le j\le n\) with \(X_n=X,\ X_1=C\), by successive Bertini
for a base-point-free system of image dimension at least two
at each cut. The use of \(C\) is also valid over the geometric
generic flag. Each \(X_j\) has \(H^j=N\), with notation restricted
to it.

**Extension lemma.** A pencil on \(C\) of degree \(d<N/(2n)\)
extends to a rational pencil on \(X\) of degree
\[
             R\le\frac{d}{1-2(n-1)d/N}<N/2.                  \tag{2}
\]
As a map to a fixed projective line it is unique among extensions
of moving degree strictly below \(N/2\). A change of coordinates of
the initial pencil can of course be made on the extension as well.

Here is the one-step argument. Put \(V=X_j,\ Y=X_{j-1}\subset V\)
with inclusion \(i\), and take a rational pencil on \(Y\) with
sections of a line bundle \(L\), independent and with no fixed
divisor. Set \(a=H^{j-2}L\) on \(Y\), and suppose \(4a<N\).
Define the rank-two sheaf
\[
    E=\bigl(\ker(\mathcal O_V^2\longrightarrow i_*L)\bigr)^\vee .
\]
No surjectivity at the base scheme is needed. That scheme has
codimension at least three in \(V\). Outside it the sheaf is
locally free, with a map \(\mathcal O_V^2\to E\) invertible
off \(Y\). Near \(Y\) outside the base scheme take the sections
to be \((1,u)\) and a local equation \(z\) for \(Y\). The
two columns in a local dual basis are \((z,-u),(0,1)\).
Consequently \(c_1(E)=H\) and \(c_2(E)H^{j-2}=a\).
Indeed the determinant cuts out \(Y\) once, and a general
constant section vanishes on a member of the pencil inside
\(Y\), with the scheme structure from these columns. One may
compute the two Chern numbers on a general surface cut by
\(j-2\) target hyperplanes, which misses the excluded locus.
Every nonzero constant combination has no divisorial zero
since the ratio on \(Y\) is nonconstant.

By [Langer, Theorem 3.13](https://arxiv.org/pdf/2107.03125#page=8),
a torsion-free slope-semistable sheaf for the repeated nef
polarization \(H\) has nonnegative discriminant against
\(H^{j-2}\), since \(H^{j-1}\) is numerically nonzero. Our
discriminant is \(4a-N<0\). Take a saturated destabilizing
rank-one subsheaf. The resulting sequence is
\[
       0\longrightarrow\mathcal O_V(H-A)
         \longrightarrow E\longrightarrow\mathcal I_\Xi(A)
         \longrightarrow0 .
\]
In fact \(E\) is reflexive as a dual on a smooth variety. The
saturated subobject is reflexive by the depth criterion and
therefore a line bundle, and the rank-one torsion-free quotient
embeds in its double dual with cokernel in codimension at least
two. Its second Chern class is the effective codimension-two
cycle of \(\Xi\). The two sections remain independent in the
quotient. A nonzero combination in the subline would have a
divisorial zero since \(H^{j-1}(H-A)>N/2\).
In particular \(A\) is effective. Put \(x=H^{j-1}A\).
The slope inequality, Chern classes and surface Hodge index
on a cut as above give
\[
  0\le x<N/2,\qquad
             x-x^2/N\le x-H^{j-2}A^2\le a.                  \tag{3}
\]
Neither nonzero section can vanish identically along \(Y\)
since \(x<N\). The column relation modulo \(z\) recovers the
given map up to a target change. Removing any fixed divisors
leaves moving degree \(a'\le x\). Since \(a'>0\), (3) gives
\[
            \frac1{a'}\ge\frac1x
              \ge\frac1a-\frac1{N-x}
              \ge\frac1a-\frac2N .
\]
Starting with \(1/d>2n/N\), every step begins with \(1/a>4/N\).
Iterating proves (2).

There is a small point about restricting a chain of rational
maps. At a general point \(y\) of the base line all \(N\)
inverse points are distinct and lie on \(C\) in the finite
étale open of every \(X_j\). An effective divisor on \(X_j\)
containing \(C\) has \(H^{j-1}\)-degree at least \(N\).
To see this, intersect with \(j-1\) general pullbacks of
hyperplanes through \(y\). The system has just those \(N\)
base points on \(X_j\), so the cuts on the divisor are proper
by dimension drop off this finite set. Each point contributes
length at least one. Thus every nonzero pencil section of
degree below \(N\) restricts nontrivially to \(C\).
The equality of maps at a step is an identity of cross-products
on the preceding space, and now restricts to the same identity
on \(C\). This proves actual extension. For two extensions of
degrees below \(N/2\) the cross-product difference has degree
below \(N\) and vanishes on \(C\). The same argument forces
it to vanish identically, proving uniqueness.

### A second check of instability by cutting to surfaces

One can avoid the nef version of the higher-dimensional
discriminant theorem. Choose a very ample \(B\) on \(V\) and a
sufficiently small positive rational \(\epsilon\). For
\(P=H+\epsilon B\) the discriminant is still negative against
\(P^{j-2}\), and \(P^{j-1}H<N+1\). Use a very ample integral
multiple of \(P\). If \(E\) were semistable for it, the
Mehta–Ramanathan restriction theorem, for instance
[Pavel, Theorem 1.1 with \(\ell=1\)](https://ems.press/content/serial-article-files/47632#page=2),
would keep it slope-semistable on a general smooth complete
intersection surface obtained by successively taking sufficiently
high multiples. The surface misses the nonfree locus, and its
discriminant number has the same negative sign. This contradicts
[surface Bogomolov instability, Lazarsfeld, Theorem 4.2](https://arxiv.org/pdf/alg-geom/9408011#page=21).
For \(j=2\) one uses the surface theorem directly.

Take instead the resulting destabilizing sequence for \(P\).
The argument for independent sections uses positive degree of
the subline against \(P^{j-1}\). Now \(A\) is effective, so
\[
       x\le P^{j-1}A<P^{j-1}H/2<(N+1)/2 .
\]
Integrality gives \(x\le N/2\), and the Chern and Hodge
inequalities in (3), still computed with \(H\), exclude
\(x=N/2\). This verifies the precise one-step bound without
a limiting argument for a family of destabilizers.

If \(R_{\min}\) is the least ambient pencil degree and \(d_0\)
the gonality of a general line inverse, we also have
\[
    d_0\le R_{\min},\qquad
    d_0\ \ge\
    \min\left(\frac{N}{2n},
      \frac{R_{\min}}{1+2(n-1)R_{\min}/N}\right).             \tag{4}
\]
For the first inequality the general line misses the image of
the fixed ambient pencil's base scheme, which has codimension
at least two. The intersection number computes the restriction
degree. The second inequality follows by solving (2) when
\(d_0<N/(2n)\). One can make these comparisons after extending
algebraically closed constants. Existence of a rational function
of bounded moving degree after such extension can also be
descended by spreading out that function and its resolved graph,
then specializing on the open of constant intersection numbers
and nonconstant functions. In the application below the ambient
lower bounds hold directly over the extended field.

## 2. Two degree comparisons

**A mixed intersection bound.** Suppose a variety of dimension
\(r\) is rationally parametrized by \(\mathbb P^r\) with
generically finite degree \(m\), and has a generically finite
map to a second \(\mathbb P^r\). Let \(F\) be the degree
of the composite. Suppose the composite is given by forms of
degree at most \(b\) after removal of fixed factors. Any
nonconstant rational function on the variety has moving
degree \(R\) against the second hyperplane satisfying
\[
                      mR\ge \frac{F}{r b}.                     \tag{5}
\]

Here and below take a common smooth resolution of the rational
maps. Denote by \(B,H,L\) respectively the pullbacks of the
first hyperplane, the second hyperplane and a point of the
pencil \(\mathbb P^1\). They are base-point-free. We have
\[
 H^r=F,\quad B^{r-1}H\le b,\quad B^{r-1}L\ge1,\quad
 H^{r-1}L=mR .
\]
The middle assertions are the degrees of the composite and
of a nonconstant rational function on the first projective
space, computed on a general line. The last uses the projection
formula on the resolved graph of the pencil.

For clarity, the reverse mixed intersection estimate needed
here has a direct dimension count. For a general fiber
divisor \(T\) of the pencil, \(L|_T\) is trivial. The restriction
sequence, repeated \(c\) times, gives
\[
  h^0(aH-cL)\ge h^0(aH)-c\,h^0(T,aH|_T).
\]
The two terms on the right before multiplication by \(c\)
have leading terms \(F a^r/r!\) and
\((H^{r-1}L)a^{r-1}/(r-1)!\), by the Hilbert polynomials
of the direct images of the structure sheaves under the
second map. Equivalently the leading cycles are the proper
pushforwards, so contracted components do not contribute.
For any positive rational \(t<F/(rH^{r-1}L)\), set \(c=ta\)
along sufficiently divisible \(a\). This proves effectivity
of a multiple of \(H-tL\). Intersect with \(B^{r-1}\) and
let \(t\) tend up to that bound. This gives
\[
             r(H^{r-1}L)(B^{r-1}H)\ge H^r(B^{r-1}L),
\]
and proves (5).

**A norm comparison.** Let \(U\to V\) be a dominant generically
finite rational map between integral projective \(r\)-folds
over the same projective target, each generically finite over
that target. A nonconstant rational function \(g\) on \(U\)
gives a nonconstant rational function on \(V\) of no larger
moving degree. Indeed for some constant \(a\) the field norm
\(\operatorname{N}_{U/V}(g-a)\) is nonconstant. Otherwise
interpolation gives constant coefficients of the norm polynomial
and makes \(g\) algebraic over the algebraically closed constants.
On normal models finite over the target the pole divisor of
this norm is bounded by the pushforward of the poles of \(g\),
by the valuation formula for the norm with residue degrees.
A constant translation does not change poles. Intersecting
with \(r-1\) target hyperplanes proves the assertion. Passing
to these models is harmless by birational invariance of the
degree.

## 3. The singleton and a check by the marked incidence cover

On the fixed weight torus the coordinate functions of the ordered
map are Laurent polynomials whose exponents have size \(O(D)\)
in a fixed basis, by the Weyl polytope bound. The composite
from the standard torus chart in \(\mathbb P^7\) to the projective
ordered target thus has ordinary homogeneous degree \(O(D)\).
Its generic degree is \(\asymp D^7\). The weight torus
parametrizes the singleton packet variety with degree two.
For a trivial central character it maps to the effective
root torus. For a faithful one it maps to the quotient by
\(j(t)=z/t\), where \(z\) is the nonidentity central element.
Applying (5) gives \(R_{\min,1}\gg D^6\).

Conversely the nonconstant function \(t^\alpha+t^{-\alpha}\)
for a fixed root \(\alpha\) is invariant under both possible
identifications. It gives an ambient pencil of degree \(O(D^6)\).
On the weight torus a general value of this function and
six general target linear equations cut out at most
\(O(1)\,O(D)^6\) isolated points by Bézout. On a resolution
choose a dense open in the torus where the target map is
étale and the pencil is defined. Its complement has dimension
at most six, so the intersection with a general pencil member
has dimension at most five and misses the six general target
cuts. Thus the count bounds the required intersection number.
We have proved
\[
   R_{\min,1}\asymp D^6,\qquad
   R_{\min,1}-O(D^5)\le\operatorname{gon}(C_1)\le R_{\min,1}
\]
by (4) and \(N=p\asymp D^7\).

For a second check on larger subsets, mark one of the \(k\)
members. The resulting incidence cover is connected by \(S_p\),
has degree \(k\) over the subset cover, and maps to the
singleton cover. Pulling any ambient pencil up the first
map multiplies its degree by \(k\). Applying the norm comparison
down the second map proves
\[
           R_{\min,k}\ge R_{\min,1}/\min(k,p-k)
\]
after also using complements. This proves the desired order
of the lower bound whenever the smaller subset size is bounded.
For increasing \(k\) the degree loss here can be large. We remove
it by marking one member **at a divisor**, using the local
decomposition group.

## 4. A residue field inside the subset boundary

It suffices to treat \(1\le k\le p/2\). Use a leaf deletion
retaining some label of size \(D\). For instance choose deletion
2 if possible and deletion 1 otherwise. The remaining six nodes
give a connected simple system of type A6 or D6. The retained
labels are nonzero, and the facet height
\(a_j=(\omega_j,\lambda)\) is \(\asymp D\) by positivity
of the inverse Cartan matrix. Work on the effective lattice
\(M=Q+\mathbb Z\lambda\). Use the primitive order of the
negative normal ray to this facet, with sign chosen so that
the character has a pole. In a character basis consisting of
one transverse coordinate \(u\) and six units \(y\) the order
has expansion
\[
  \chi=u^{-h}\bigl(A(y)+O(u)\bigr),\qquad h\asymp D .
\]
Here \(h\) is the integer height for the primitive order. The
normal multiples relative to the root lattice are bounded by
two. There are only finitely many choices of lattice and
deletion, so the bases can be fixed independently of the labels.

At the toric prime \(u=0\) the residue field is a rational
six-dimensional torus field. In these coordinates the target
direction map to the infinity hyperplane is
\[
                       [-h:D_y\log A],
\]
where the last six coordinates use logarithmic derivatives.
This is the angular facet calculation of
[the degree argument](E6_ALL_GROWTH_REVIEW.md), §2. In detail,
the top weight spaces form the irreducible module with retained
labels. Up to a monomial, \(A\) is its face character with
highest monomial removed. The six angular characters span
\(M\cap\mathbb R Q_I\), a lattice containing the retained
root lattice \(Q_I\) with index at most two. Passing to
this lattice, multiplying by a monomial and changing the
output frame affect the degree by at most bounded factors.
Applying the logarithmic-gradient growth estimate in rank
six proves that this map is dominant with degree
\(f\asymp D^6\). Clearing Laurent denominators in the
coordinates \([-h A:D_y A]\) shows its ordinary homogeneous
degree on a fixed \(\mathbb P^6\) compactification of the
angular chart is \(O(D)\).

Consequently our prime is above generic infinity, with
ramification index \(h\) and residue degree \(f\). These
statements hold in the singleton **packet** field. For trivial
central character the effective torus already gives the packet.
For faithful character twisted inversion exchanges the order
with its negative, a distinct valuation, so both the ramification
and residue degrees of the double cover at this prime are one.

Now extend that valuation to a finite Galois field containing
all the inverse torus coordinates, with group \(G\) over the
ordered target and decomposition group \(J\). Label the
selected singleton \(i\). For every packet \(l\), associate
the order vector of a torus representative, divided by the
order of the pullback of infinity, taken up to sign. This is
well defined since twisted inversion negates the vector and
central translation preserves orders. The group \(J\) preserves
each such label **value**, meaning it sends packet \(l\) to
a packet of the same vector up to sign. In the terminology
of [the pole argument](E7_ALL_GONALITY.md), §4, these values
are colors.

Each Weyl conjugate of the chosen facet gives a color at the
same prolonged place. Indeed the conjugate singleton valuation
can also be prolonged, and all prolongations over generic
infinity are conjugate by \(G\). The color multiset is Weyl
invariant, either by permuting these prolongations or by
applying Weyl transformations to the ordered inverse equations.
The chosen color thus has at least two equally frequent
distinct translates, as also seen from the 288 or 63 lines
of the two possible deletions. There are at least \(p/2\)
packets of other colors.

Choose \(I\) of size \(k\) containing \(i\) and no other
packet of its color. Since \(S_p\) acts on the packets,
this gives an embedding of the desired subset field.
With stabilizers \(G_I,G_i\) in \(G\), we have
\[
                         J\cap G_I\subseteq J\cap G_i .
\]
The point is that the unique member of that color must be
fixed. After completion at the chosen places, the fields
are the fixed fields of these intersections in the common
Galois completion. Thus the completed subset field contains
the completed singleton field. In particular its prime \(E\)
over generic infinity has
\[
             e_E\ge h,\qquad
             \kappa(E)\supseteq K_1
\]
over the infinity direction field, where \(K_1\) denotes
the rational angular field just described. This argument
does not assert a global map from a subset to a singleton.

## 5. A pencil can be constant or varying on that prime

Let \(Z\) be the finite normalization of \(\mathbb P^7\)
in the subset field. Take the normalized graph of a nonconstant
rational pencil \(g\) on \(Z\), with hyperplane pullback \(H\)
and point pullback \(L\). Then \(R=H^6 L\). The strict
transform of \(E\) exists since the rational map to the
proper curve is defined at the generic point of the divisor.
It still has the stated ramification and residue data.

* If \(g\) is constant on \(E\), that member of the pencil
  contains \(E\) with multiplicity at least one. Hence
  \(R\ge H^6 E=[\kappa(E):\kappa(\mathbb P^6)]\ge f\gg D^6\).
* Otherwise its restriction to \(E\) is nonconstant.
  Intersect the pullback of the infinity hyperplane with
  \(H^5L\). All terms are nonnegative by nefness, and hence
  \(R\ge e_E H^5 L E\). The number \(H^5 L E\) is the moving
  degree of the restricted rational function on a normal
  model of \(E\), by projection to its graph. The norm
  comparison for \(\kappa(E)/K_1\) now produces a nonconstant
  rational function on the angular torus of moving degree
  at most \(H^5 L E\), measured with the angular map to
  infinity. By (5) with \(r=6,\ m=1,\ F=f\asymp D^6\)
  and \(b=O(D)\), this degree is \(\gg D^5\).
  Thus \(R\gg D\cdot D^5=D^6\).

Both cases prove the uniform lower bound for the ambient
pencil. Since \(N=\binom pk\ge p\asymp D^7\), (4) implies
(1) for all \(k\). For instance if a hypothetical pencil has
degree below \(N/28\), (2) with \(n=7\) extends it at cost
less than twice its degree. Larger degrees already satisfy
the required order.

## Scope of the argument

The new comparison uses one prime and its **whole angular
field**. Merely knowing that the residue degree is large
would not give the horizontal lower bound, since a restriction
of the pencil could have small degree on a large cover.
The low ordinary degree of the angular parametrization and
(5) exclude this. The proof tolerates other boundary primes,
including those arising from leading cancellations. It uses
no assertion that a face-volume sum equals the full degree.

## 6. Corollary in all simple types

Fix any simple simply connected type of rank \(r\ge2\).
For every nonzero irreducible highest weight, the inverse
curve on a general ordered line has gonality
\(\asymp D^{r-1}\), both on the **actual torus** and on
the following natural packet quotient. First pass to the
effective lattice \(Q+\mathbb Z\lambda\). For a self-dual
character of even central order, also identify \(t\)
with \(z/t\), using the effective central element acting by
minus one. No assertion about the full deck group is needed.

Indeed the generic degrees are \(\asymp D^r\) by the
all-type growth input, and the parametrizing degrees from
the weight torus are bounded by \(2[P:Q]\). The root
function \(t^\alpha+t^{-\alpha}\) descends in every case.
Thus (4), (5) and the Bézout count of §3 with \(r-1\)
linear equations apply directly. In particular the singleton
result requires no monodromy classification.

If the geometric action on unordered \(k\)-subsets of
these packets is transitive, their general ordered line
curve has gonality \(\gg D^{r-1}\), uniformly in \(k\).
To repeat §§4–5 choose a leaf distinct from a chosen
maximal label in the connected Dynkin tree. The retained
simple diagram has rank \(r-1\) and contains that label.
The primitive normal multiple relative to the deletion
coweight is bounded by \([P:Q]\), and its height is
\(\asymp D\) by strict positivity of the inverse Cartan
matrix. The angular field therefore has degree
\(\asymp D^{r-1}\) over infinity with ordinary homogeneous
parametrization degree \(O(D)\). The order vector has at
least two Weyl translates up to sign, since the reflection
representation is irreducible of dimension at least two.
Transitivity now allows the subset with a unique member
of this color. The constant-on-the-prime case gives the
required bound at once, while the varying case gives
\(\gg D^{r-2}\) from (5) times a ramification index
\(\gg D\). The argument includes rank two.

The proof does not by itself establish any additional
transitivity or arithmetic specialization statement.
