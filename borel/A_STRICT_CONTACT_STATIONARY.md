# Stationary divisors in the adjusted angular chart

This project deduction treats the complementary case to the
[quadric argument](A_STRICT_CONTACT_QUADRIC.md). Keep all
the hypotheses and notation of that argument except that now
\[
             C=\rho+q,\qquad p<\rho,\qquad
                      \lambda(\bar e)\ne0.                    \tag{1}
\]
Here \(r=n-1\ge4\), the leading weight \(\lambda\) is strict,
and \(\gamma=\nu g(0)\) may be infinite.

**Theorem.** No such competing family exists. For \(q>0\) or
\(\gamma\ne C\) the proof ends in §4. The remaining
nilpotent determinant case is in §5. The argument concerning
cycle polynomials uses the real harmonic leading form and
the crossing-pair gap property of the
[pinned cycle-factor proof](A_STRICT_CONTACT_CYCLE_FACTOR.md).
It does not require all entries of \(\lambda\) nonzero.

## 1. The stationary hypersurface

Use the \(l\) fastest angular derivations and the joint
adjusted radial derivation \(D_*\) of the quadric proof.
In the notation there the space \(E\) has dimension \(l+2\),
\(W=E\cap K\) has dimension \(l+1\), and the first variation
at order \(q\) is a nonconstant harmonic gradient \(\nabla H\)
on \(E\) with
\[
                 D^2 H(0)\bar e=-A\lambda .
\]
The argument for the order is unchanged: the projected
fast family has rank \(l+1\) on \(E\), so an earlier
nonconstant variation would have harmonic potential with
a repeated factor. Its projection now need not lie in
\(W\). Write \(X=(x,Z)\) in \(E\), using the unit direction
of \(\lambda\) and \(Z\in W\).

Along the projected joint family all \(Z\)-derivatives
of \(H\) vanish, because the first changes in the original
normalization at order \(q\) have radial image. The Hessian
at zero kills the \(l\) independent angular fast residues.
It has rank two, since it is a nonzero trace-zero symmetric
matrix over the real coefficient field in dimension \(l+2\)
with that kernel lower bound. On the orthogonal two-plane
to these residues, use coordinates along \(\lambda\) and
a direction of \(W\). Its matrix is
\[
                         \begin{pmatrix}u&v\\v&-u\end{pmatrix}.
\]
Here \(u\ne0\), since the inverse carries \(\lambda\) to
a multiple of \(\bar e\) having nonzero \(\lambda\)-component.
In particular \(H_{ZZ}(0)\) has rank one.

Over the algebraically closed angular coefficient field
the closure of the formal family is therefore a hypersurface
\(G(x,Z)=0\), irreducible and smooth through the origin.
Indeed its dimension is at least \(l+1\) by rank, and a
nonzero \(Z\)-partial vanishes on it with nonzero \(Z\)-gradient
at zero. Thus \(G\) divides every \(Z\)-partial and has
a nonzero \(Z\)-gradient at zero. In this proof \(G\) denotes
the hypersurface polynomial rather than the character gradient.

The fixed-parameter angular family lies in the level \(x=0\).
Its rank \(l\) fills the component \(G_0(Z)=0\) of the
specialization \(G(0,Z)=0\) through zero. The component
is smooth there. On it \(H(0,Z)\) vanishes along with
its gradient, hence is divisible by \(G_0^2\). This polynomial
is nonzero by the Hessian calculation. Moreover \(G_0\)
cannot be linear. Otherwise \(H_{ZZ}(0,Z)\) has a fixed
one-dimensional image at general points there, since it
kills the tangent space and is nonzero at zero. The surviving
conormal \(D^2H(X)v'=0\) with \(v'\in K\) would kill this
same fixed nonzero direction in \(W\). This contradicts
strict curvature exactly as in the fixed-parameter part
of the quadric proof, since the changing first angular
targets have rank \(l\) in \(\bar Y+W\).

In particular
\[
       d=\deg H\ge4,\qquad e=\deg G\ge2,\qquad e\le d-1 .
\]
Write \(F=H_d\) for the top homogeneous part and \(R=G_e\).
Then \(R\) divides every \(Z\)-derivative of \(F\).
All objects can be pulled back to the full independent letter
space by projection onto \(E\), extending by common translation.
In these coordinates \(R\) divides \(D_\xi F\) for all
\(\xi\in\ker L,\ L=\lambda(X)\).

## 2. The top form

For \(q>0\) and \(\gamma>\rho\) there is already a
contradiction. Normalize the orders by \(q\), putting
\(t=(C-\min(C,\gamma))/q<1\). The denominator has entry
orders at least \((C-p)/q>1\). For \(0<t<1\) the
[quartic proof](A_STRICT_QUARTIC.md) excludes all terms
of degrees at least four, by the rank-one estimate or
by splitting on an active chord. At \(t=0\) its formula (2)
is the only possible quartic. But \(w\in T\), since the
unit \(a_i\) in the radial decomposition have \(C_i\le q<C\)
and \(\rho>0\). Thus \(\partial_w F=0\). As in §3 of
the quartic proof the mixed coefficients of this derivative
force \(w\) to be constant on all letters or the quartic
to vanish. This also excludes the omitted-letter possibility.

If \(q=0,\ \gamma>C\), the original scalar at scale \(C\)
has zero constant term in its leading coefficient, which
is \(L+H\). Along the joint family it vanishes because at
the moved point the central scalar order is still greater
than \(C\). But its derivative at zero in the joint radial
direction is \(\lambda(\bar e)\ne0\), impossible.

For \(q>0,\ \gamma\le\rho\), the
[large-scalar application](A_STRICT_CONTACT_CYCLE_FACTOR.md)
with \(\alpha=q\) expresses \(F\) as the cycle polynomial
of degree \(d\) in the pinned combinatorial theorem there.
For \(q=0,\ \gamma<C\) the order-zero variant in the
same note gives exactly the same conclusion. We will rule
out this cycle case. In particular \(L\nmid F\). Consequently
\(x\nmid R\), since otherwise \(F|_{x=0}\) would have all
its derivatives zero and hence vanish by homogeneity.
Thus \(\deg_Z G=e\).

Two consequences of stationarity will be used repeatedly.

1. For each irreducible homogeneous factor \(U\) of \(R\)
   there is a constant \(b\ne0\) with
   \[
                             U^2\mid F-bL^d .                 \tag{2}
   \]
   On \(U=0\) away from \(L=0\), the differential of \(F\)
   is parallel to \(L\) and Euler's identity gives
   \(dF/F=d\,dL/L\) wherever \(F\ne0\), equivalently the
   differential of \(F/L^d\) is zero also without dividing
   by \(F\). Over the algebraically closed field this ratio
   is constant on the irreducible divisor. The gradient of
   the difference vanishes there too, giving (2).
   The constant cannot be zero by harmonic squarefreeness:
   a complex repeated factor of a real harmonic polynomial
   would yield a real repeated factor by conjugation.
2. When \(e=2\) or \(d=4\), necessarily \(e=2\) and one
   has the stronger assertion
   \[
                             R^2\mid F-bL^d,\qquad b\ne0 .   \tag{3}
   \]
   Indeed \(2\le e\le3\) in those cases. Over the algebraic
   closure of the field in \(x\), \(G\) remains irreducible
   in \(Z\). It was irreducible over the rational function
   field by primitivity. If it split, the geometric factors
   would be transitively conjugate, hence all linear since
   \(e\) is two or three. Specializing at \(x=0\) would then
   give a product of affine linear factors, contrary to
   \(G_0\) above. For the specialization, take a place
   over \(x=0\) and scale each linear factor to have integral
   coefficients and a nonzero reduction. The remaining
   scalar is a unit because \(G(0,Z)\ne0\).
   Therefore \(H(x,Z)\) has a single critical value \(h(x)\)
   on this divisor, rational in \(x\) by irreducibility and
   characteristic zero. All \(Z\)-derivatives vanish there,
   so \(G^2\) divides \(H-h(x)\) over the field in \(x\).
   In particular \(2e\le d\), proving \(e=2\) when \(d=4\).
   To take top degrees without assuming \(h\) polynomial,
   clear its denominator \(D(x)\). Primitivity gives
   polynomial divisibility after clearing. Since \(G\)
   has a degree-\(e\) term purely in \(Z\), the numerator
   of \(h\) has degree at most \(d+\deg D\): otherwise
   the top piece of the cleared difference would be a
   pure power of \(x\) divisible by \(R^2\). At degree
   \(d+\deg D\) cancel the pure power of \(x\) from
   the leading denominator, relatively prime to \(R\).
   This proves (3), with nonzero constant as in (2).

## 3. Stationary exclusion in degree at least five

Set \(z_i=\lambda_i X_i\) at active letters and keep the
possible omitted \(X_h\) as is. Thus \(L=\sum z_i\).
We use that exact supports on a chosen cycle allow only
its gap monomials except for possible reversal of low
adjacent pairs. This includes the support condition for
triples. See the [pinned extension](A_STRICT_CONTACT_CYCLE_FACTOR.md).

Consider two consecutive active vertices \(i,j\) of a
cycle and an active vertex \(k\) of that cycle such that
\(k\) cannot immediately follow \(i\) or \(j\) on any
contributing cycle containing the respective pair. On
the two-letter plane \(i,j\), the derivative \(F_{z_k}\)
is zero. Indeed a surviving derivative would require
that \(k\) have exponent one, hence be the successor of
one of the selected letters. Write \(R_{ij},F_{ij}\)
for the two-letter restrictions. Each factor \(U\)
in (2) restricts to a nonzero multiple of
\((z_i+z_j)^{\deg U}\), by differentiating (2) in
\(z_k\) and restricting. Hence \(R_{ij}\) is proportional
to \((z_i+z_j)^e\). The derivatives of \(F_{ij}\) are
divisible by that power, by subtracting \(F_{z_k}\)
from the two active derivatives. Thus \(F_{ij}\)
is divisible by \((z_i+z_j)^{e+1}\), by homogeneity
and differentiation in the normal coordinate. For
\(e=2\) equation (3) even gives divisibility by
\((z_i+z_j)^4\). In either case the order is at least
four. A binary form supported on at most four monomials
with that order must vanish: set one variable to one
and evaluate the first four logarithmic derivatives
including order zero at \(-1\), a Vandermonde test.
Therefore \(F_{ij}=0\).

Every active vertex on a cycle belongs to such a pair.
For \(d\ge6\) choose an incident active edge and then
a vertex nonadjacent to both endpoints. There are at
least two possible such vertices, so at least one active.
For \(d=5\) without an omitted letter take the one
nonadjacent vertex. With the cycle \(h,1,2,3,4\), use
the pairs \(1,2\) and \(3,4\) with third letters \(4\)
and \(1\) respectively. This kills all active pure
coefficients. It also kills every adjacent low pair
coefficient except possibly the middle pair \(2,3\)
in this last case. If that pair is low, \(1,2\) is
crossing by the matching condition. Thus \(1\) cannot
follow \(2\), and cannot follow \(3\) by nonadjacency.
The same proof with \(k=1\) kills that remaining pair.

On any crossing pair the restriction can now have just
one mixed monomial \(B z_i^a z_j^{d-a}\). Neither axis
is a zero of \(R_{ij}\) away from the origin, by (2)
and vanishing of the pure coefficients. But \(R_{ij}\)
divides the derivative in direction \((1,-1)\), which
for \(B\ne0\) has just one non-axis linear factor of
multiplicity one. This contradicts \(e\ge2\).
All active pair coefficients therefore vanish.

There is still a nonzero monomial involving only active
variables. Indeed if there is an omitted letter, setting
\(X_h=0\) is injective on translation-invariant polynomials.
Take a minimal active monomial support. It has size at
least three, so the restriction is a single monomial
\(M=\text{const}\cdot\prod z_i^{a_i}\) by the gap rule.
But \(M-b(\sum z_i)^d\) on this support is squarefree.
No coordinate or sum factor divides it. On the complementary
torus with nonzero sum the singular locus satisfies
\(a_i/z_i=d/\sum z_i\) for every \(i\), hence has
codimension at least two. This contradicts (2), as \(U\)
restricts to positive degree and cannot vanish identically
there. This proves the exclusion for \(d\ge5\).

## 4. Stationary exclusion in degree four

By (3), after a common scalar change over the algebraic
closure we have
\[
                     F=P^2-L^4 ,
\quad
    P=\sum_i a_i z_i^2+2\sum_{i<j}p_{ij}z_i z_j ,
\]
where \(z_h=X_h\) if omitted and its coefficient in \(L\)
is zero. Here the symbols \(a_i,p_{ij}\) are only quadratic
coefficients. Work on any occurring four-cycle. It has
nonzero squarefree coefficient by support uniqueness.

First suppose all four vertices are active. Label them
\(1,2,3,4\) in order, choosing \(1\to2,3\to4\) crossing,
possible since the low edges form a matching. On opposite
pairs both cubic-linear monomials are absent. Consequently
\[
   a_1=a_3=a,\quad a_2=a_4=b,\qquad
   p_{13}=1/a,\quad p_{24}=1/b,\qquad ab\ne0 .
\]
The missing reversed terms on the indicated crossing
edges give \(p_{12}=p_{34}=1/b\). Write \(u=p_{23}\).
On the consecutive triples \(1,2,3\) and \(2,3,4\)
the only possible doubled letter is the first of each.
Comparing the missing doubled middle and last letters
in the first triple and the doubled middle in the
second gives
\[
      b/a+2u/b=3,\qquad a/b+2u/a=3,\qquad
                      a/b+2u/b=3 .
\]
Thus \(a^2=b^2\) and \(u\ne0\). The last two identities
give \(a=b\), then \(u=a\). The missing squared pair on
\(2,3\) gives \(a^2+2u^2=3\), hence \(a^2=1\).
Rotate by two to obtain \(p_{41}=a\) too. All coefficients
now give \(P=aL^2\) on this support, a contradiction.

For an omitted letter take the cycle \(h,i,j,k\).
Again \(a_i=a_k=a\ne0\) from the opposite active pair.
On both pairs \(h,i\) and \(h,k\) the squared pair
is absent. Therefore \(a_h a+2p_{hi}^2=a_h a+2p_{hk}^2=0\).
If \(a_h\ne0\), both pair entries are nonzero. But at
least one of those pairs is crossing, so one cubic-linear
coefficient on it must vanish, impossible. Thus \(a_h=0\)
and \(p_{hi}=p_{hk}=0\). On \(h,i,j\) the monomial
\(z_h z_i^2 z_j\) is absent, since the doubled letter
must be \(h\). Hence \(a p_{hj}=0\). Now \(P\) and \(L\)
on this support omit \(h\), contradicting the squarefree
coefficient and finishing the cycle case.

The remaining case in this argument is \(q=0,\gamma=C\)
in (1). Then the leading potential plus its constant
and linear terms is a nilpotent determinant. Its top form
has the dense-linear-factor exclusion but has not been
shown here to satisfy the same sparsity as the cycle
polynomials. The separate regime \(C<\rho+q\) has no fast
angular column in this chart.

## 5. The remaining nilpotent determinant case

When \(q=0,\gamma=C\), the initial scalar
\(\Gamma+L+H\) is a determinant of columns \(\exp(X_jB)c_j\)
with \(B\) nilpotent. Its top piece \(F\) has degree \(d\ge4\).
By the final paragraph of
[the order-zero comparison](A_STRICT_CONTACT_CYCLE_FACTOR.md)
it is itself a common-nilpotent determinant and has no
factor \(L\). Thus the argument in §2 supplies the same
\(R\) of degree \(e\ge2\), the divisibilities by \(R\)
for all derivatives tangent to \(L\), and equations
(2)–(3) under their stated degree conditions. We do not
assume \(F\) is a cycle polynomial.

### A fixed multiset of row grades

There are integers \(p_j\) for the slots and \(b_i\)
for the rows such that **every** exponent vector \(\alpha\)
with nonzero coefficient in \(F\) satisfies
\[
                   \{p_j+\alpha_j\}_j=\{b_i\}_i               \tag{4}
\]
as multisets. Furthermore a nonzero exponent \(\alpha_j\)
requires a row in **each** grade \(p_j,\ldots,p_j+\alpha_j\).

Here is the precise additional structure in the
[alternant lattice construction](A_STRICT_ALTERNATE_ALTERNANT.md).
Use the new parameter \(z\) and generator \(z^{-1}B\)
as in the order-zero comparison. The minimizing basis
columns in that construction are \(z^{-h_i}B^{h_i}c_i\).
After the integral shortest-path changes of exponents
\(a_i\), the lattice basis consists of
\(z^{a_i-h_i}B^{h_i}c_i\). Set \(b_i=h_i-a_i\) and
\(p_j=-a_j\). The scaled initial column \(z^{a_j}c_j\)
reduces in rows of grade \(p_j\) only. Indeed its
coefficients on rows of grade \(b_i\) are constant
multiples of \(z^{b_i-p_j}\). The reduction of \(z^{-1}B\)
sends each grade to the next higher grade, by the analogous
one-step calculation in this basis. A nonzero determinant
term therefore uses precisely the multiset (4), and any
nonzero iterated column needs every intervening grade.
This proves both assertions.

In particular after fixing all exponents except two, there
are at most two possible monomials. The two leftover grades
can only be assigned to the two slots in the two possible
orders. We again rescale the active coordinates to \(z_i\)
so that \(L=\sum z_i\). Here \(z_i\) are spatial variables,
unrelated to the auxiliary parameter \(z\) used above.

### No active pair restriction can vanish

For an active set \(J\) write \(F_J,R_J,L_J\) for the
coordinate restrictions. Suppose \(F_J=0\) with \(|J|\ge2\).
Equation (2) on this subspace gives \(R_J\) a nonzero
constant multiple of \(L_J^e\), by factoring \(R\).
Take a further active variable \(z_k\). If the new
restriction is nonzero, let \(a\ge1\) be the smallest
power of \(z_k\) occurring, with coefficient \(P_a\).
In \((\partial_{z_k}-\partial_{z_i})F\) for \(i\in J\)
the first term on the enlarged subspace is
\(a z_k^{a-1}P_a\). This derivative is divisible by \(R\),
so \(L_J^e\mid P_a\). But choose two variables in \(J\)
and take the terms of **least** total degree in all the
other variables in \(P_a\). Each nonzero coefficient
with those other exponents fixed must be divisible by
the sum of the chosen two variables to power \(e\ge2\).
This is impossible for a binary form with at most two
monomials. Thus the enlarged restriction also vanishes.
Iteration contradicts the nonzero restriction to all
active variables, by translation invariance if a letter
is omitted. Consequently \(F_{ij}\ne0\) for every active
pair.

For every third active \(k\) the restriction
\(\partial_{z_k}F|_{ij}\) must likewise be nonzero.
Otherwise (2) after differentiation gives
\(R_{ij}\propto L_{ij}^e\) with nonzero proportionality,
and the two active derivatives of \(F_{ij}\) are divisible
by this power by subtracting \(\partial_{z_k}F\).
Thus \(L_{ij}^{e+1}\mid F_{ij}\), impossible by the
same two-monomial bound.

### Eliminating pure terms

Suppose the pure \(i\) term occurs for an active \(i\).
Put \(y=p_i+d\). On a pair \(i,j\) the possible row grades
are \(y,p_j\) by (4). No other active slot \(j\) can have
\(p_j=y-1\). Indeed then
\[
                 F_{ij}=A z_i^d+B z_i^{d-1}z_j,\qquad A\ne0 .
\]
As the pure \(j\) term is missing, \(R_{ij}\) does not
vanish on the \(j\)-axis away from zero by (2). Yet it
divides
\[
          z_i^{d-2}\big((dA-B)z_i+(d-1)Bz_j\big),
\]
by the tangent derivative, impossible in degree \(e\ge2\).

For any two further active \(j,k\), the already established
nonzero \(\partial_{z_k}F|_{ij}\) requires \(p_k+1\)
to be one of \(y,p_j,p_k\), since the row grades on that
triple are determined by the pure \(i\) term. Thus
\(p_k+1=p_j\). Interchanging \(j,k\) contradicts this.
There are no pure terms at any active letter.

### Mixed terms and the length of a chain

On any active pair there must now be exactly two mixed
terms. A single mixed monomial is impossible by the
tangent derivative argument of §3, since \(R_{ij}\)
has no axis zero by (2). For both assignments of the
two grades to be strictly mixed, the grades are distinct
and each exceeds both initial grades of the slots. Hence
in the signed difference
\[
                 \sum_i [b_i]-\sum_j [p_j]
\]
of the multiplicity lists, the negative part consists
exactly of the two selected initial grades, counted with
multiplicity. This holds for **every** active pair. All
active slots therefore have the same grade \(p\).
The two added grades are \(p+a,p+d-a\), both strictly
greater than \(p\). A third active slot must be able
to contribute exponent one by the preceding derivative
test, so one of the two added grades is \(p+1\). The
other is \(p+d-1\).

By the consecutive-grade assertion an exponent \(d-1\)
needs rows of all grades from \(p\) through \(p+d-1\).
Apart from grades \(p,p+1,p+d-1\), the row list has at
most one remaining grade, coming from a possible omitted
letter. Thus \(d=4\). On the active variables every
monomial now has exponents \(3,1\) on two letters, with
**both** orientations occurring for every pair.

Equation (3) in degree four again gives \(F=P^2-L^4\)
after a common scaling. On active slots use the quadratic
coefficients of §4. The absent pure and squared-pair
terms give \(a_i=\pm1\) and \(a_i a_j+2p_{ij}^2=3\).
Choose a pair with \(a_i=a_j\), possible since there
are at least four active slots. Then \(p_{ij}=-a_i\),
as \(p_{ij}=a_i\) would kill a required cubic-linear
coefficient. Choose another active \(k\). The absent
triple with doubled \(i\) requires
\[
                         a_i p_{jk}+2p_{ij}p_{ik}=3 .
\]
If \(a_k=a_i\) the left side is \(1\), and otherwise
it is an integral multiple of \(\sqrt2\). Either is
impossible. This excludes the nilpotent determinant case.

**Combined conclusion.** Under (1) no competing family
exists, including \(q=0,\gamma=C\). Combined with
[the quadric proof](A_STRICT_CONTACT_QUADRIC.md)
and [the strict comparison](A_STRICT_CONTACT_ADJUSTED.md),
this excludes \(c>1,\ j=0,\ p<\rho,\ C\ge\rho+q\).
The separate strict inequality \(C<\rho+q\) and the
larger pin regimes are not covered here.

## Independent finite controls

Run [the exact checker](tools/check_a_strict_contact_stationary.py)
with Python and SymPy. It checks the coefficient exclusions
of §4 by Gröbner reduction in all ten quadratic coefficients,
using both low-edge matchings and both choices concerning
the omitted letter. It tests (4) on 548 top terms from
18 determinants expanded by exterior multiplication, and
checks the bordered-Hessian leading coefficient and binary
support conditions in the neighboring arguments. These
are finite checks separate from the algebraic proofs.
