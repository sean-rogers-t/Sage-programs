# Independent check of the real cubic obstruction and the strict SL5 conclusion

**Scope and finding.** I checked the [alternant estimates](A_STRICT_PARITY_MULTIPLICITY.md),
the [cubic obstruction](A_STRICT_PARITY_CUBIC.md) and the
[four-letter end](A_STRICT_END_SMOOTHING.md). The local proofs check
out, including the passage through a moving eigenspace and a formal
family of conormals. Combined with the earlier project inputs identified
below, they imply the stated simultaneous result for all strictly dominant
irreducibles of \(\mathrm{SL}_5(\mathbb C)\). The argument determines
parity of the critical count. It allows multiple complex folds over a
general branch point.

This is a proof check in characteristic zero. The map is the log
gradient of each character times its actual inverse trace scalar.
Use the effective character lattice \(Q+\mathbb Z\mu\) for a competing
weight \(\mu\). Real lifts are required only on this effective torus.
The comparisons below use no Puiseux parity hypothesis. I treat
the [marked fold construction](REGULAR_REAL_ODDNESS.md), the earlier
global monodromy theorems and the matroid intersection theorem cited
in the alternant estimates as inputs. I checked their use here.

## 1. Multiplicity and parity

For the alternant quotient on \(l\) real nonzero letters put \(m_c\)
equal to the count of the actual value \(c\). Write \(T_0\) for
the number of parity changes of the ordered row exponents. It counts
the even Dynkin labels. The bound needed here is
\[
 \operatorname{mult}\le
 \left\lfloor\frac12
       \min_{\sum t_c=T_0,\ 0\le t_c\le m_c}
       \sum_c(m_c-t_c)^2\right\rfloor ,
 \qquad t_c\in\mathbb Z .
\]

At \(c\), give \(2m_c\) linear combinations of jets independent
generic coefficients and distinct upper bounds \(0,\ldots,2m_c-1\).
Any subset
here specializes to consecutive jets starting at zero. Any collection
of at most \(l\) of one sign then gives independent columns by
the positive-zero count on monomials, twisting the rows by exponent
parity on the negative side. A monomial shift permits Descartes'
rule with negative exponents. The determinant orientation of maximal
minors on increasing rows is fixed for either untwisted side by
positive confluence. Consequently a nonzero vector of a specialized
one-sign span of dimension \(h\) has upper sign variation at most
\(h-1\), allowing arbitrary signs at zeros. Indeed vanishing on
\(h\) rows is impossible and the alternating dependence on any
\(h+1\) rows precludes an alternating signed subsequence.

For subsets of sizes \(h,k<l\), suppose the specialized two spans
intersect in dimension \(a>0\). Keep \(l-a+1\) positions with
\(\min(T_0,l-a)\) parity changes, starting with an alternating
subsequence and inserting additional positions. Choose a nonzero
intersection vector vanishing at the deleted places. At any retained
zeros assign signs before twisting. On a gap of \(g\) deleted
positions each variation can contribute at least \(g\), choosing
the deleted signs independently. Opposite endpoint parities allow
one extra change for one of the two variations. Each outer deleted
position gives one change on each side. Thus
\[
 h+k-2\ \ge\ 2(a-1)+\min(T_0,l-a).
\]
With the cases \(a=0\) and \(\max(h,k)\ge l\) included, generic
rank is at least \(\min(h+k,l,\lceil(h+k+T_0)/2\rceil)\).

Pair upper bounds \(j,2m_c-1-j\). The all-halves vector, changed to
\(1,0\) in \(T_0\) pairs, remains feasible for both matroids. The
increase on each subset is at most \(T_0/2\), with total \(l\).
The integral decomposition into common independent sets uses only
transversals since each has size at most \(l\). Take one of at most
the average cost, with \(t_c\) changes at the cheapest slots of
cluster \(c\). Expanding the determinant provides a nonzero choice
of actual jet columns. Their determinant occurs as one Taylor
coefficient because each slot has its own log displacement. Subtract
the denominator order \(\sum_c\binom{m_c}{2}\) from the cost.
This gives the displayed bound, also on the torus modulo scaling
by homogeneity. For a product of face blocks the orders add.

For the [primary fast scale](A_STRICT_CYCLES.md) a nonzero residue
term in degree \(K_0\) has coefficient order \(1+b-K_0 b\ge-\sigma\).
A term in degree \(m_*\), the multiplicity on the initial face,
has coefficient order exactly \(-\sigma\). This gives both directions
of \(K_0 b\le1+b+\sigma\le m_*b\).

**Additional check on moving pins.** The distance-sensitive estimate
(3) in the alternant note is independent of the cubic proof. Its
additional hypotheses \(w\cdot\lambda\ne0\) and \(b>1+2p\) matter.
I get the same order bound by the following checks.

* The piecewise linear row and column normalization makes the external
  charge strictly positive and constant in the chosen column block
  for each external row. The unit scalar character then gives normalized
  determinant order \(\sigma+D\).
* A doubled slot gives a confluent derivative, with its added multiple
  canceling. Each second-only column can lower the ordinary product
  order by at most \(p_j\) before its charge \(L\). Differentiation
  removes at most one incident difference, even if differentiating
  a product already differentiated at other slots. Taking the generic
  multiple in every such slot attains this estimate as the coefficient
  of a distinct parameter monomial. This gives formula (6), with
  strict inequality for external rows.
* For an overfull sign choose an internal minimizing \(l\)-minor.
  Cramer's rule gives the full internal lattice using only its columns.
  On those columns the external map from internal coordinates has
  positive order. For fewer columns use any full-size internal row
  minor instead. Hence the truncated elementary orders give the
  required residue vectors with support inside that block. The larger
  sign count truncated at \(l\) is at least half the two counts since
  both lists together have length \(2l\). Doubling the whole list
  of orders before comparison gives the priced inequality (9).
* Separation at the maximizing price forces the unit slot-count
  vector into the convex hull of the minimizing counts. Reduction
  after inversion of a minimizing basis realizes these minimizers
  as ordinary matroid bases. Intersection with the partition matroid
  thus gives the asserted transversal. Here \(L=b-(1+b)/(n-1)\ge p\).
  Each replacement term divided by the original determinant has
  nonnegative order, using \(1+b+(L-b)|I|\ge0\) up to \(n-1\)
  replacements of size at least two, \(L-p\ge0\) for one, and the
  scaled determinant of the common generator for all \(n\).
  Therefore \(\sigma+D\le nL/2+2D\), as claimed.

## 2. Projective contact and the limiting tangent

Use the [real chart](A_STRICT_PARITY.md), with \(r=n-1\),
\(V=\mathbf1^\perp\) and \(K=\lambda^\perp\subset V\).
Write the marked weight as \(\lambda=\sum_i a_i\alpha_i\),
\(A=\sum a_i\), \(b_i=\alpha_i(v)\), so \(\sum a_i b_i=0\).
For a regular projective normal \(v\) set
\(P(v)=\prod_i|b_i|^{a_i/A}\). Up to a fixed nonzero factor,
\(\pi Y=dP\) on \(K\), where \(\pi\) projects onto \(K\).
For \(u'\in K\) one has
\[
 \frac{D^2P(v)[u',u']}{P(v)}
   =-\operatorname{Var}_{a_i/A}
                   \left(\frac{\alpha_i(u')}{b_i}\right).
\]
The nullspace is \(\mathbb Rv\) since the simple roots are a
basis. Thus \(dY\cdot v=0\) by homogeneity and for every nonzero
projective velocity \(\xi\), \(d_\xi Y\cdot d_\xi v\ne0\). In
particular \([\lambda,d_z Y]\) has rank \(r-1\).

For \(s=\epsilon^{-w}(u+o(1))\), let
\(T=\operatorname{im}d_z\log u\), \(t=\dim T\), and
\(g(X)=\epsilon^A\Phi(s\exp X)\).
The radial identity
\[
 (\epsilon\partial_\epsilon-A)g(0)
   =(\lambda+\epsilon Y+\cdots)\cdot(-w+o(1))
\]
gives boundedness and the constant term \(\lambda(w)/A\).
At fixed \(\epsilon\), \(d_zg(0)=(\lambda+\epsilon Y+\cdots)
\cdot d_z\log s\). Taking constant terms gives \(T\subset K\).
Exterior differentiation and division by \(\epsilon\) give
\(\sum_j dY_j\wedge d\log u_j=0\). Thus
\(d_\xi Y\perp T\) along a fixed-\(u\) fiber.

Write \(\psi\) for the initial face including its monomial, and
\(C_m\) for its leading nonzero log Taylor form at the units.
If the competing height exceeds \(A\), its gradient vanishes on
the face and pairing with \(w\) forces its value to vanish. Thus
\(m\ge2\). Differentiating the zero derivatives of order \(m-1\)
shows that \(C_m\) descends to \(V/T\).

For the equal-letter root product \(J_0\) the radial equation gives
\(\operatorname{div}(J_0^2\nabla C_m)=0\). One can also take the
leading eigenfunction equation for the face Weyl numerator.
Its tangent is proportional to \(J_0 C_m\) and harmonic, because
all numerator exponents have equal length. The Vandermonde
\(J_0\) is harmonic by alternation and minimal degree. These
identities give the divergence equation directly. Integration by
parts on the ball gives the claimed orthogonality against lower
degrees. In detail,
\(\mathcal L R=\Delta R+2\nabla\log J_0\cdot\nabla R\)
is polynomial of degree lowered by two for a homogeneous invariant
test, since each normal derivative vanishes on its own reflection
wall. Apply induction to the ball integral of \(J_0^2 C_m\mathcal L R\)
using polar coordinates and average arbitrary tests over the wall
reflections. A repeated real divisor \(D\) would give the forbidden
nonzero integral against \(C_m/D^2\), with one sign everywhere.
Include conjugates to handle complex repeated factors. This proves
squarefreeness, also on \(V/T\), and excludes rank one for \(m=2\).

Work on a constant-rank real parameter patch. Its \(u\)-fibers
have dimension \(r-2-t\) and \(T\) is fixed on each local fiber.
If \(v\notin T\), the map of the fiber into
\(\mathbb P(K/T)\) is immersive. Indeed a kernel vector would have
\(d_\xi v\in T+\mathbb R v\), forcing \(d_\xi v\cdot d_\xi Y=0\).
The source and target dimensions agree, so the image is locally
open. In contrast, the projective singular locus of \(C_m\) on
\(V/T\) has dimension at most \(r-t-3\). Hence
\(DC_m(v)=0\) cannot hold generally in this case. Also
\(C_m(v)=0\) generally would imply \(C_m|_K=0\).

For the other case \(v\in T\) generally, differentiation along
the same fiber forces dimension zero and \(t=r-2\). The monomial
with primitive exponent along \(\lambda\) is constant on the unit
patch. After removing a monomial, the face on that level torus
would vanish to order at least \(m\) along a divisor. To justify
the order, take a general smooth point of the algebraic vanishing
locus of all restricted derivatives through order \(m-1\). Its
dimension is at least \(r-2\) by the immersed patch, and local
differentiation normal to the divisor detects its multiplicity.

The required nonvanishing and multiplicity cap on the level torus
follow by projecting the weight polytope along \(\lambda\).
Every projected vertex has one preimage vertex, since no root
edge is parallel to this regular direction. Over a projected edge
the original face has dimension at most two. A hexagon uses at
most three slots, and a parallelogram at most four. Thus for
\(n\ge5\) the hexagon cannot project to a segment and for
\(n\ge6\) neither can the parallelogram. A projected string has
only simple nonzero roots, also under a monomial substitution
with a nonzero scalar. A collapsed commuting pair gives a product
of two such strings. This bounds the multiplicity of any nonunit
factor by two for \(n=5\) and by one above that. Indeed expose an
edge of that factor's Newton polytope by a general functional in
the relative normal cone. In the Minkowski sum all other exposed
faces are then vertices or parallel segments. A repeated factor
retains its multiplicity on this edge. This excludes \(v\in T\)
for \(m\ge3\) and also for \(m=2\) when \(n\ge6\).

For \(m=2\), the initial Hessian \(H_*\) kills \(v\).
Put \(B_*=\ker H_*\cap K\). Differentiating on the unit patch
gives \(T\subset B_*\), and the map of fixed-unit velocities
\(\xi\mapsto d_\xi v\bmod T\) injects into \(B_*/T\), by the
same strict curvature. Hence \(\dim B_*\ge r-2\). Since rank
one was excluded, \(H_*\) has rank two with
\(\lambda\in\operatorname{im} H_*\). Two simple block zeros
would force each gradient line to be its nonzero block part of
\(\lambda\), so the general \(v\) would annihilate a fixed form
independent of \(\lambda\). For one double block in \(n=5\),
a block with at most two odd labels has only two distinct letter
values at a double zero by §1. Their ratio lies in a finite set,
as the character at ratio one is nonzero. For three odd labels,
factoring out differences of squares gives root factors times a
real unit. Either way the Hessian kernels belong to a finite list
of codimension at least two. This finishes the check at two.

## 3. Checking the cubic factor test in independent letter variables

If \(\lambda\) divides \(C_3\), some single block must contain
the support of \(\lambda\). This follows by extending all tangent
forms to independent logs, where each is invariant under common
translation. Additivity of individual degrees forces a divisor
of a block form to involve only that block. The weight is regular,
the face proper, and there is at most one zero entry. Hence the
only possible block has \(l=n-1\) letters with all entries of
\(\lambda\) distinct and nonzero, and its complement is a singleton.
For \(l=4\) a real zero requires at least two distinct values.
If any label were even, §1 would leave at most three letters in
the minimization, distributable as \(2+1\) or more evenly, giving
order at most two. With all labels odd, the real tangent factors
are roots. Take \(l\ge5\) for the remaining checks.

**Repeated letters.** A triple or two disjoint pairs give at least
four different factor lines by permutations. A fixed nonzero entry
outside the permutation support prevents proportionality. With
just one pair, let \(X,Y\) be its variables, \(a,b\) its weight
entries, \(Z\) the others and \(L\) their linear form. The leading
numerator has the shape
\[
 (X-Y)(aX+bY+L)(bX+aY+L)(c(X+Y)+M(Z)).
\]
For \(c\ne0\) its \(X^4,X^3Y\) coefficients are
\(abc,c(a^2+b^2)\). For \(c=0\) take \(M_i\ne0\).
The \(X^3Z_i,X^2YZ_i\) coefficients are
\(abM_i,(a^2+b^2-ab)M_i\). In either test the first coefficient
ensures a two-dimensional quotient by the other columns, with
nonzero order-zero column of the pair. In the second test fix
the \(i\)-column at its first derivative. The lower degrees force
both jets in the second coefficient to lie on the order-zero
line. This contradicts its nonzero value.

**Distinct letters.** Let \(W_*\) be the span of the constant
columns. Rank deficit three forces a multiaffine cubic, impossible
for a multiple of a linear form involving all variables. For
deficit two write \(C_3=\lambda(X)X^t D X\) with \(D\) symmetric.
Pure cubes are absent, giving zero diagonal. Translation and
harmonicity therefore give \(D\mathbf1=D\lambda=0\). In particular
the usual Euclidean Laplacian can be used on the independent
variables, since common translation and other blocks are inactive.

For \(D_{ij}\ne0\), the two monomials of degrees \(2,1\) in these
variables require that deletion of \(i,j\) leave independent
columns. Equivalently their evaluations on the relation space
are independent. Both first derivatives project nontrivially
modulo \(W_*\), and absence of the quadratic term makes their
images proportional. Any other active index has evaluation
independent from at least one of these. Its first jet therefore
projects into that same line, possibly as zero. No mixed cubic
on three distinct active indices survives. In the matrix
\(R_{ij}=D_{ij}/(\lambda_i\lambda_j)\) this says every active
triangle has sum zero, with all other edges zero. With at least
five active indices, subtracting the triangles with two different
last vertices gives differences summing to zero in all pairs of
at least three indices. All differences and then all edges vanish.
With four indices each row sum is half the sum of the triangles
minus the opposite triangle, hence zero. The two additional row
weights \(\lambda_j,\lambda_j^2\) yield an invertible Vandermonde.
For fewer indices these last two weights alone suffice.

For deficit one, active indices support the unique relation.
Two active indices force opposite letters with even exponent
gaps and thus only real root factors. Otherwise there are at
least three. The first two jets at an active index belong to
\(W_*\) by the missing linear and quadratic terms. Hence on
the active variables the cubic is a sum of pure cubes. It must
vanish if divisible by the full active linear form, by eliminating
one variable there. On inactive variables the relation itself
keeps the determinant zero. Only cross terms of the quadratic
factor could remain. For active \(i\) and inactive \(k\), the
required term \(X_iX_k^2\) would make the first jet at \(i\)
and the untouched columns a basis of \(W_*\). The absent term
\(X_iX_k\) forces the first jet at \(k\) into \(W_*\) as well,
contradicting \(X_i^2 X_k\). This proves the factor exclusion
independently of the more general [generator lemma](A_STRICT_ALTERNATE_ALTERNANT.md).
By §2 it gives \(C_3(v)\ne0\) at general parameters.

## 4. Spectral reduction

Put \(\delta=h-A>0\), \(b=(1+\delta)/2\), \(G=Dg\),
\(H=D^2g(0)\) and \(\dot{}=\epsilon\partial_\epsilon\). Use
\[
 U=[-\epsilon\dot{\log s},\partial_z\log s],\qquad
 HU=\epsilon L,\qquad \bar L=[A\lambda,\partial_zY],
\]
where a bar denotes residue. For the radial column, the term
\(A\epsilon G(0)\) comes from differentiating the scalar
normalization. By §2, \(L\) has a unit maximal minor. Since
\(Hv_\epsilon=0\), its columns give a saturated basis for
\(v_\epsilon^\perp\). Work over a real closed Puiseux extension.
Orthonormal eigenvectors are bounded, and taking residues
preserves orthonormality. One may choose the frames algebraically
on a general angular patch, including for repeated eigenvalues.
The derivations used here preserve lower valuation bounds by
coefficientwise differentiation. Only finitely many coefficients
are needed for each residue or Taylor coefficient.

For an eigenpair \((e_\epsilon,\sigma)\) with
\(\nu\sigma<1-b\), write \(L\xi=e_\epsilon\) integrally and use
the indicated linear combination \(\mathcal E\) of parameter
derivations. Then
\[
 U\xi=(\epsilon/\sigma)e_\epsilon+\gamma v_\epsilon,\qquad
 H\mathcal E v_\epsilon=-D^3g(0)[U\xi,v_\epsilon,-].
\]
The second formula uses only first differentiation of the
conormal equation. Derivatives of the scalar multiply
\(Hv_\epsilon=0\). Pair first with \(v_\epsilon\).
The cubic on \(v_\epsilon^3\) has order exactly \(-\delta\)
by §3 and all coefficients have order at least \(-\delta\).
Hence \(\nu\gamma\ge1-\nu\sigma>b\). Next pair with \(U\xi\).
This gives
\[
 \epsilon\, e_\epsilon\cdot\mathcal E v_\epsilon
                  =o(\epsilon),\qquad 2b-\delta=1 .
\]
The radial derivative contributes zero in the residue of
\(\mathcal E v_\epsilon\). A nonzero angular velocity would
contradict strict projective curvature in §2. Thus
\(\bar e_\epsilon\parallel\lambda\) and at most one such
eigenvalue exists.

**Restricting the cubic.** If this eigenvalue exists, the radial
column implies \(\nu H=-p'\le0\), and
\(\overline{\epsilon^{p'}H}=c\lambda\lambda^t\) with \(c\ne0\).
When \(p'=0\), the radial column gives \(\lambda(w)\ne0\).
Weight homogeneity along \(w\) makes the leading form invariant
by translation along \(w\). Restricting to \(K\) therefore
preserves the nonzero squarefree cubic.

If \(p'>0\), put
\[
 d(X)=\sum_{\alpha>0}
 \frac{s^\alpha e^{\alpha(X)}+1}{s^\alpha e^{\alpha(X)}-1}\alpha,
 \qquad
 \Delta g=\kappa g-d\cdot G,\qquad
 p=\max(0,\max_{\alpha>0}\nu(s^\alpha-1)).
\]
No wall is identically met since the target is regular. The
trace of the leading matrix is nonzero and \(g(0)\) is bounded,
so \(p\ge p'\).

Suppose the cubic uses a pinned root direction \(\alpha\),
\(p_\alpha=\nu(s^\alpha-1)>0\). Reflection invariance gives
a nonzero mixed term on \(\alpha,\alpha,\eta\) for some
\(\eta\perp\alpha\). At the exact wall displacement
\(-\log(s^\alpha)\alpha/\|\alpha\|^2\) the mixed Hessian
vanishes. The linear Taylor term there has order
\(p_\alpha-\delta\) and every subsequent term has larger order.
Thus \(\nu H[\alpha,\eta]=p_\alpha-\delta\), yielding
\(\delta\le p+p'\). If \(p>p'\), the derivative of the radial
equation in direction \(\lambda\) contains, from \(Dd\cdot G\),
the coefficient
\[
 -2\sum_{p_\gamma=p}\frac{\gamma(\lambda)^2}{c_\gamma^2},
 \qquad c_\gamma=\overline{\epsilon^{-p}\log(s^\gamma)}
\]
at order \(-2p\). It is nonzero over the reals. The other
product term has order at least \(-p-p'\), so the third
derivatives require \(\delta\ge2p\), impossible.

Now \(p=p'\) and \(\delta\le2p\). At each maximal wall the
normal gradient vanishes. The quadratic Taylor contribution
has zero residue even at equality since \(C_3(\gamma)=0\)
by reflection. Higher terms are strictly smaller in magnitude.
The residual constant and linear terms give
\(1=c\,c_\gamma\,\gamma(\lambda)/\|\gamma\|^2\).
Substituting in the trace equation would give
\[
 c\left(\|\lambda\|^2+
          2\sum_{p_\gamma=p}
               \frac{\gamma(\lambda)^2}{\|\gamma\|^2}\right)=0 ,
\]
impossible. Thus every pinned direction is inactive. At least
one exists and each is transverse to \(K\), so restriction
again amounts to deleting an inactive variable.

## 5. Moving frames, formal integration and the reciprocal section

Take \(W_\epsilon\) equal to the whole source or the orthogonal
complement of the fast eigenvector, with residue \(W=V\) or
\(K\). Use all columns or the angular columns, respectively.
Write \(d_W=\dim W\), \(C=C_3|_W\) and
\[
 H_0^W=\overline{\epsilon^{b-1}H|_{W_\epsilon}},
 \qquad B(X)=H_0^W X+DC(X).
\]
Identify the varying subspace with \(W\) by an integral orthonormal
frame with fixed residue. The order bound on \(H|_{W_\epsilon}\)
is \(1-b\).

Apply valuation-ring column operations to the selected source
columns, getting \(\epsilon^{\beta_i}u_i\) with independent
residues of \(u_i\). In the one-fast case the fast component
of **each unscaled column** has order \(>b\) by the eigenvalue
equation. The projected right sides after division by \(\epsilon\)
are independent on reduction, since the discarded line has residue
\(\lambda\). Thus \(\beta_i\le b\), \(\bar u_i\in W\) and
\(H_0^W\bar u_i=0\) for \(\beta_i<b\).

Differentiate an entry of the restricted Hessian by the corresponding
combination of parameter derivations. For moving orthonormal frame
vectors \(f_i,f_j\), the frame terms have the form
\((\mathcal E f_i)^t H f_j\) and
\((H f_i)^t\mathcal E f_j\). Both have order at least \(1-b\)
since the Hessian acts on an undifferentiated frame vector. The term
from scalar normalization does as well. Dividing by
\(\epsilon^{\beta_i}\) in the remaining third derivative
contraction gives order at least \(1-b-\beta_i>-\delta\)
when \(\beta_i<b\). Hence these residues annihilate \(C\).
Their complement \(E\) in \(W\) has dimension \(k+1\) for
\(k=\#\{i:\beta_i=b\}\). Both input and output of \(B\)
reduce to \(E\). Squarefreeness of the nonzero cubic gives
\(k\ge1\).

Apply successive Taylor flows of the \(k\) combined derivations
of exponent \(b\), allowing noncommuting derivations and varying
coefficients. Every log displacement coefficient has order at
least \(b\) by the preservation of lower bounds. With one fast
direction the leading coefficients remain in the fixed \(K\),
so the fast component in the initial frame stays \(o(\epsilon^b)\).
The radial ratio changes by \(1+O(\epsilon)\). Keeping the
original scalar normalization adds a multiple of \(\lambda\)
to the first target coefficient, which disappears after \(\pi\).
Taking residues gives a formal \(X(t)\in E\), with
\(B(X(t))\) of differential rank \(k\) by the projected right
sides. The terms beyond the quadratic variation of the gradient
have order at least \(3b-\delta>1\).

In particular the displaced conormal equation is valid on the
whole spatial derivative, including vectors transverse to the
parameter family. For an initial frame vector \(f\in W_\epsilon\)
and a displacement \(\Delta\) of order at least \(b\),
\[
 D^2g(\Delta) f=H f+O(\epsilon^{b-\delta})
                           =O(\epsilon^{1-b})
\]
in the **full target**. This avoids multiplying a divergent fast
component by the error in a moving normal. After scaling by
\(\epsilon^{b-1}\) the displaced normal has residue in \(K\),
so it annihilates \(\pi DB\) on all of \(E\). The image
\(\pi Y+\pi B(X(t))\) lies on the reciprocal sheet with
projection rank at least \(j-1\), \(j=\dim J\), \(J=\pi E\).
Indeed if \(\lambda\notin E\) projection is injective, and
otherwise both the dimension and the rank lose at most one.

### Why the section cannot have a rational support function

Use coordinates \([x]\in\mathbb R^r/\mathbb R\mathbf1\) on
the transverse target from \(\sum_i a_i x_i\alpha_i\), up to
a fixed scalar. The sign pattern \(s_i=\operatorname{sign}b_i\)
contains both signs. The admissible shifts \(u\) with
\(s_i(x_i+u)>0\) form a bounded interval, and on it
\(\sum_i a_i\log|x_i+u|\) has a unique maximizer, determined
by \(\sum_i a_i/(x_i+u)=0\). The nonnegative superlevel set
of the maximum is closed and convex. Bounded \(x\) force
bounded shifts, and the product lower bound prevents approach
to any sign wall. On its boundary the reciprocals after
maximization are the root values of a normal in \(K\).
Conversely \(x_i=P(v)/b_i\) realizes the required maximum zero.
The normal covector in these coordinates is proportional to
\((a_i b_i)_i\), precisely the pairing with \(v\).

The maximized differential is nonzero and the second variation
is \(-\sum_i a_i(\dot x_i+\dot u)^2/(x_i+u)^2\), strictly
negative on the quotient. For \(j\ge2\) a tangent section
would admit no nonzero formal velocity, by the quadratic term.
Thus the affine section is transverse. Its boundary has full
Gauss rank \(j-1\), so the formal family of normals, with an
independent positive rescaling, is dominant. For these normals
\(a\), stationarity of the scalarized quadratic map says
\(D_X(a\cdot B'(X))=0\), where \(B'\) includes the projected
affine offset. This is a linear system in \(X\) with coefficients
homogeneous linear in \(a\). Consistency on the formal family
forces generic consistency by the rank minors. Set free variables
to zero after pivoting to get a rational degree-zero solution.
Any two solutions differ by a Hessian kernel vector, hence have
the same stationary value. The inward support minimum \(p(a)\)
therefore agrees locally with a rational function homogeneous
of degree one. The argument works at a singular linear system
by clearing denominators and inverting the independent formal
normal parameters. The local support function is analytic by
strict curvature.

For completeness, the global contradiction uses the exact recession
cone \(R\) of the section. The polyhedron cut out by the inequalities
\(x_i\ge x_l\) for positive \(i\) and negative \(l\), intersected
with this same affine section, has that cone. Every such direction
in \(J\) can be shifted to satisfy the signs weakly, so moving in
it preserves the product inequality. The converse follows from
containment. The cone is pointed modulo the common shift. At all
nonzero covectors strictly positive on \(R\setminus\{0\}\) the
minimum exists by coercivity and is unique by strict convexity.
The curvature gives analytic dependence, and this domain is
connected for \(j\ge2\). Contact normals are in it since otherwise
a supporting plane contains a full boundary ray. The cleared
rational identity thus holds throughout.

If \(R=0\), antipodal homogeneity would give a zero width for a
set with interior. If \(R\ne0\), take a nonzero boundary covector
\(a_0\) of the dual cone and a generic interior \(a_1\). Along
\(a(t)=(1-t)a_0+t a_1\) the support stays bounded as \(t\downarrow0\)
by the containing pointed polyhedron below and a fixed point above.
Choose \(a_1\) off the rational denominator so its restriction
to the segment is nonzero generically. A bounded subsequence of
minimizers \(y(t)\) would give a supporting boundary ray at \(a_0\).
Thus the minimizers escape and coercivity of \(a_1\) gives
\[
 (p(a(t)))'=\frac{a_1\cdot y(t)-p(a(t))}{1-t}
                       \longrightarrow+\infty.
\]
A bounded rational function of \(t\) has a removable singularity
there, a contradiction.

Finally \(j=1\) requires \(k=1\), \(E\) a plane containing
\(\lambda\), and no fast direction. For a unit \(e\in E\cap K\),
\(C_3(v)\ne0\) forces \(e\cdot v\ne0\), so the line is transverse.
The conormal equation then gives \(D(e\cdot B)=0\) along the
family. A squarefree real binary cubic with only one real line
has a definite quadratic cofactor. Testing against that linear
form contradicts weighted orthogonality in §2. Thus there are
three real lines. For the equivalent form \(xy(x-y)\) the
Hessian determinant of a derivative in any direction \((a,b)\ne0\)
is \(-4(a^2-ab+b^2)\ne0\). The stationary point is unique,
contradicting rank one. This finishes the cubic obstruction.

## 6. The single outside letter for SL5

At multiplicity at least four, §1 forces a four-letter block
with all three internal labels odd. Indeed a block at a zero has
at least two distinct values. A length-three block has order
at most two and a length-two block at most one. A mixed
length-four block has order at most two. With all internal
labels odd the square substitution shows that the order is
exactly the number of opposite pairs. To reach four one
needs two letters at each of two opposite values. Labeling
the four as \(1,1,-1,-1\) uses only common scaling and
permutations. Inversion and duality allow the fifth letter
\(t\) to tend to zero. An all-odd weight is covered by
the [real product argument](REGULAR_REAL_ODDNESS.md), so
take the outside label even.

After shifting the increasing frequencies to \(0,b_1,b_2,b_3,b_4\),
all \(b_i\) are odd and \(b_1=d_{\rm out}+1\). Let \(S_b\)
denote the four-letter alternant quotient with the indicated
frequencies. Multiplying the five-letter quotient by
\(\prod_{i=1}^4(t-x_i)\) gives
\[
   S_{(b_1,b_2,b_3,b_4)}
       -t^{b_1}S_{(0,b_2,b_3,b_4)}+O(t^{b_2}) .
\]
The expansion is exact through the terms shown even at
confluence. The leading quotient is a unit times
the four cross sums between opposite letters. In log
coordinates each such sum is a unit times a difference.
The four differences are indexed by \(K_{2,2}\) and any
three span the dual of the quotient by common translation
since the remaining three edges form a tree.

For the second quotient the positive and negative confluent
columns are \(C_0^+,C_1^+,C_0^-,C_1^-\) of the end note.
The derivative moving both positive letters by a common
log increment replaces \(C_1^+\) by \(C_2^+\), the other
term vanishing by repetition. Set
\(V_b=\prod_{2\le i<j\le4}(b_j-b_i)\). Subtracting \(C_0^+\)
from \(C_0^-\) shows the determinant derivative is
\(2\det[A_0,A_1,A_2]=2V_b\). The denominator after log
confluence is \((1)(-1)(-2)^4=-16\), so the quotient
derivative before the cofactor sign is exactly \(-V_b/8\).
The quotient itself vanishes, so differentiating any unit
or monomial contributes zero to this derivative. Its log
gradient has equal entries within both pairs and is nonzero
even on the quotient by translation. Thus it cannot lie
on the regular marked line. Choosing \(t\) to be a ratio
to the common scale only introduces unit factors with the
same vanishing property.

For the general smoothing test write \(F=\prod_i L_i\) of
degree \(d\ge3\), with the factors spanning the angular dual.
At nonzero residue \(z\), if \(D^2F(z)v=0\) then Euler gives
\(DF(z)v=0\). Away from zeros this contradicts strict negativity
of \(D^2\log|F|\) on the quotient. At a single zero it
contradicts \(L_i(v)\ne0\) for that factor. At two zeros the
Hessian is a nonzero multiple of the symmetric product of the
two forms, again impossible even if proportional. At most two
vanish by the tree condition. For angular order \(s>0\), if
\((d-2)s<\gamma\nu t\), the leading Hessian equation is precisely
the impossible equation just checked. Otherwise
\((d-1)s>\gamma\nu t\), also for \(s=\infty\), and the
leading gradient comes only from the smoothing coefficient.
Derivatives of the boundary power times its vanishing
coefficient do not contribute. The nonparallel gradient
above gives the contradiction with \(\gamma=b_1\).

## 7. From the real exclusion to the group

Here the earlier [critical divisor theorem](ADE_REGULAR_DETERMINANT.md)
and [escape result](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md)
supply a single nonconical branch, with all relevant critical
packets over a general point ordinary folds. Indeed the residual
critical divisor is reduced and irreducible, the marked fold
dominates its image, the removed components map into root lines,
and the divisorial escape set is conical. Generic separability
and symmetry of the log Hessian give the same kernel line
on every dominating critical component. The general chart has
an open real sign chamber and Zariski dense image, so the
odd-count argument can be applied over the real closure of
the angular coefficient field with a positive Puiseux parameter.
Nonreal points occur in pairs there. For \(n=5\) the central
order divides five and there is no twisted-inversion pairing
on the effective torus. An odd number of additional folds
would therefore supply a real competing family.

Mark at height \(A\) at least the competing dominant height
\(A'=\sum_i a'_i\). After moving the competitor into a chamber,
its pole height \(h=\sum a'_i w_i\) is at least \(A\) by
regularity after vertex normalization. Sections 1–6 exclude
\(h>A\). At equality, \(f=v_\epsilon\cdot F/U\) has order
one by the marked pole order \(A-1\) of the numerator.
The kernel equations \(x_i\partial_i f=a'_i f\) and boundedness
of the polynomial derivatives give \(w_i\le1\) for every
simple order. Thus \(A=h\le A'\le A\) and every \(w_i=1\).
The vertex lines agree, and equality of heights fixes the
proportionality after taking the dominant or dual representative.
The implicit vertex solution in root coordinates is unique.
Effective central lifts multiply the gradient by distinct
scalars. Duality preserves the trace scalar by negating the
weight multiset, and inversion changes the gradient sign.
The central minus required for the opposite vertex is
unavailable.

For one entry the marked packet thus gives odd inertia.
For two entries with coincident branches, the other odd
critical count on that branch supplies the same real
comparison, forcing a repetition. Each meridian can be chosen
away from all other branch and escape loci. Its inertia cycles
lift inside disjoint neighborhoods of the limiting inverses,
so their accumulated shifts vanish. Therefore each remaining
sign occurs separately at zero deck totals. The earlier
[joint lifting theorem](REGULAR_LIFT_AND_SIGN.md) and
[one-letter test](A_STRICT_LIFTS.md) then give unrestricted
packet permutations. For clarity, with labels \(d_i\) put
\(g=\gcd(5,\sum i d_i)\), so the deck group of an actual
inverse over an effective one is \(\mu_g\). In the product
of the corresponding wreath products the remaining restriction
is that the joint total shifts belong to the span of the rows
\[
 \left(\operatorname{ord}_L(P(0)/A_P)\bmod g\right)_{\text{entries}},
\]
using the primitive effective polynomial \(P\) of \(x_3^g\)
and its leading coefficient \(A_P\) in each entry. The extra
reflection row gives zero translation, so this description
also applies on the Weyl and Lie bases. The proof does not
assert that all possible deck totals are attained.

## 8. Reproducible finite controls

From this directory run

    python tools/check_a_strict_alternate_cubic_review.py
    python tools/check_a_strict_parity_cubic.py

The [independent checks](tools/check_a_strict_alternate_cubic_review.py)
passed on 9,976 alternants. The search uses ordinary Taylor
minors in increasing total excess above the Vandermonde,
with strictly increasing jet orders within a cluster. Repeated
jet orders there give zero and permutations change only the sign.
The letters are multisets in \(\{-2,-1,1,2\}\) up to simultaneous
negation. Shifted gaps range from 2 through 5 at lengths two
through five and from 2 through 3 at length six. Every search
found a nonzero minor by the parity cap. The exact counts were

| Multiplicity | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 9 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Examples | 8802 | 576 | 324 | 128 | 102 | 4 | 36 | 2 | 2 |

For 256 end configurations the same script independently
uses Jacobi–Trudi for the leading four-letter form, the
\(-V_b/8\) derivative, and the full five-letter expansion.
Here \(b_1\in\{3,5,7,9\}\) and the three internal gaps lie
in \(\{2,4,6,8\}\). The outside letter is the series parameter
and the positive pair moves together. Subtracting the full
leading face after clearing the cross Vandermonde gives first
coefficient \(+V_b/8\) at degree \(b_1+1\) in every test.
The exact projective and quotient curvature tests passed at
\(a=(2,3,3,2)\), \(b=(3,4,-2,-6)\).

The [existing cubic checks](tools/check_a_strict_parity_cubic.py)
also passed, including 430 Jacobi–Trudi configurations and the
coefficient, rank, discriminant and support tests. These finite
checks provide arithmetic controls. The multiplicity theorem,
the moving-frame inequalities and the support obstruction use
the arguments above.

**Remaining scope.** For larger ranks the exclusion through
multiplicity three still applies. The rationality step uses the
linearity of stationarity for a quadratic map. A higher-order
analogue would need a replacement for that step or a separate
local obstruction, as in the one-term smoothing argument.
