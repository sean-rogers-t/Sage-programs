# Escape, exact inertia and branch degrees for signed exterior powers

## What the second calculation proves

Use the simply connected classical groups in the [signed exterior theorem](SIGNED_ALL_EXTERIOR_POWERS.md), in vector rank \(n\ge3\), column \(2\le k\le n\) in B,C and \(2\le k<n\) in D. The type C column is primitive. As there, low-rank D uses the vector coordinates. Work over \(\mathbb C\) and put \(\ell=n-k\).

* On the **ordered** target, the nonproper locus is empty or is the union of all coordinate hyperplanes. We give an exact test, the full cycle lengths over each such generic wall, and their Spin lifts. The finite, nonconical branch remains the irreducible simple-fold image from the exterior theorem.
* For every \(\ell>0\) the following is the sharp uniform upper bound in divisibility order on the order of effective coordinate inertia across these families:
\[
 \boxed{\displaystyle
 \operatorname{lcm}\big(\{1\}\cup
       \{q\ \mathrm{odd}:1\le q\le\ell-1\}
          \cup\{2^a: a\ge1,\ 2^a\le 2\ell/3\}\big).}                \tag{1}
\]
One coordinate wall for \(D_{3\ell},k=2\ell\) attains the entire bound. It has size \(\exp((1+o(1))\ell)\) by the prime number theorem. Also, in **each** of B,C,D a single inertia permutation can contain cycles of every length from \(1\) through any prescribed positive integer simultaneously.
* We determine the total degree of the affine nonconical branch polynomial in all ranks, using asymptotics of the logarithmic Hessian. We also derive a **positive loss formula** for the generic map degree by counting actual escaping inverses of a deformation. This independently recovers the [nearby Euler recursion](SIGNED_COLUMN_RECURSION.md) without its topological specialization argument.

The derivations are project results. Shared inputs are the character and ordinary-node reduction in the linked notes, the [proper-face degree criterion](GENERAL_CAYLEY_DEGREE.md) from Bernstein theory, and, **only for interpreting the critical norm as one branch power**, the single-orbit fold theorem. The proof of the new inverse count can use just the elementary partial fractions and Jacobi gap bound from the earlier notes. No literature priority is claimed.

## Data for all formulas

Use vector torus coordinates \(t_i\), \(x_i=t_i+t_i^{-1}\), and the unscaled map
\[
                  F_i=t_i\partial_{t_i}\Phi .
\]
A common nonzero trace normalization does not change any statement. The vector map has degree \(N\), so the simply connected degree is \(N\) in C and \(2N\) in B,D.

We recall exactly which finite data are needed. The character is
\[
 \Phi=\mathcal L\!\left(\prod_i(X+x_i)\right),
\]
where \(\mathcal L\) is constant term in \(z\) after putting \(X=z+z^{-1}\) and multiplying by \(z^\ell P(z)\), with \(P=1+z,\ 1-z^2,\ 1\) in B,C,D respectively. For a specified set of \(s\) escaping positions take \(1\le s<k\). The remaining \(n-s\) positions carry the character of length \(k-s\) at unchanged deficit. The data are the singular zeros of that residual character grouped as follows.

At each distinct remaining value \(r=-x_i\), use
\[
 (a,\beta)=(2,1)\quad\text{if }r=\pm2,\qquad
 (a,\beta)=(1,2)\quad\text{otherwise}.
\]
Write \(A(X)=\prod(X+x_i)\) over the remaining positions. At \(r\) of multiplicity \(b\), its threshold \(d\) is the first index \(1\le j\le b\) with
\(\mathcal L(A/(X-r)^j)\ne0\), or infinity if none. A block is **active** at finite threshold. All other positions are called passive. Use \(t\) for their number, distinguished from the vector coordinates \(t_i\). The gap \(g\) is given by
\[
          \mathcal L(X^j A)=0\quad(0\le j\le g),\qquad
          \mathcal L(X^{g+1}A)\ne0.
\]

By the [reduction theorem](SIGNED_COLUMN_RECURSION.md) all patterns are obtained as follows.

1. Begin with an ordinary node in some residual rank \(m_0\le n-s\) at this deficit. Thus every block at this stage has threshold \(\beta\) and the logarithmic Hessian is invertible. Write \(G\le\ell-1\) for its gap. These are finite sets, computed without generic target variables by the rational ideals in the reduction theorem.
2. Append \(D=n-s-m_0\le G\) positions. Of these, allow \(c\) copies to join each old block, increasing its size from \(b_0\) to \(b=b_0+c\) and threshold from \(\beta\) to \(d=\beta+c\). The other \(t\) positions vary arbitrarily off the active values, with coincidences allowed. Now \(g=G-D\). These are exactly the active and passive data just defined.
3. In the sums below, count **labelled residual patterns**. That means one occurrence for each actual assignment of the active values and their torus lifts to specific positions, with the remaining \(t\) labels designated passive and their values unspecified. Equivalently, for an ordered count \(C\) of lower nodes as in the reduction theorem, sum over all assignments of the integers \(c\) with weight
\[
       \frac{C(n-s)!}{t!\prod b!\prod_e m_e!}
           \prod_{\rm free}2^b ,
\]
where \(m_e\) counts the original nonpin blocks of size \(e\). The division by the ordering factors applies to the full sum.

In particular there is at least one active block in every pattern. At \(\ell=0\) all pattern lists are empty.

For \(1\le d\le j\) put
\[
 B(j,d)=d\sum_{h=0}^{d-1}(-1)^h\binom jh(d-h)^{j-1}.
\]
Thus \(B(1,1)=1\) and \(B(j,j)=0\) for \(j>1\). This is the normalized volume of the pyramid to the hypersimplex of \(d\)-subsets in \(j\) letters, as in the reduction proof. For every active block compute the positive integer
\[
\begin{split}
 V_j(d,a)&=
 \begin{cases}
    1,&j<d,\\
    \displaystyle\sum_{h=0}^{d-1}\binom jh a^{j-h} B(j-h,d-h),&j\ge d ,
 \end{cases}\\
 Q(b,d,a)&=\sum_{j=0}^b(-1)^{b-j}\binom bj V_j(d,a).
\end{split}                                                       \tag{2}
\]
Over the active blocks put
\[
 m_i=a_i d_i-1,\quad
 Q_*=\prod_i Q(b_i,d_i,a_i),\qquad
 L=\operatorname{lcm}_i m_i,\quad M=\max_i m_i,\quad
 S=\sum_i b_i/m_i.
\]
Here \(m_i\) in this display indexes the actual blocks, separately from the ordering multiplicities above. In particular
\[
                 m_i=1+c_i \quad\text{off pins},\qquad
                 m_i=1+2c_i \quad\text{at pins}.                   \tag{3}
\]

## Results in calculation form

**Map degree.** In sums \(\sum_s^*\) take all labelled residual patterns at a given \(s\). Use \(\sum_s^0\) to keep just those with \(t=0\). Put \(d_\infty=g+1\), and
\(I_s=B(s,\min(s,d_\infty))\). Then
\[
 \boxed{N=2^n\sum_{j=0}^k(-1)^j\binom nj(k-j)^n
     -\sum_{s=1}^{k-1}2^s\binom ns
         \sum_s^* I_s\,2^t t!\ Q_*.}                               \tag{4}
\]
Every loss here is nonnegative.

**Escape and inertia.** The map is nonproper exactly when the list for \(\sum_1^0\) is nonempty. In that case a generic point of **each** ordered coordinate wall has, per pattern in that list,
\[
           \frac{2Q_*}{L}\quad\text{escaping cycles of length }
                         \frac{L}{M}                              \tag{5}
\]
on the vector sheets. The factor two counts both pole orientations. All remaining sheets are fixed by that meridian. On Spin each displayed cycle lifts to two cycles of the same length if \(L\) is even, and one cycle of twice the length if \(L\) is odd. Interior lifts are fixed. To pass instead from vector to the effective torus in C,D for even \(k\), divide the escaping cycle counts by two and keep their lengths. If also reporting permutations on deck **pairs** for odd \(k\) in C,D, again halve counts and retain lengths. These formulas are for the ordered coordinate-wall meridian. A reflection half-turn followed by Weyl return is a different loop.

**Branch degree.** Let \(\Delta\) be a reduced equation of the nonconical branch hypersurface in ordered linear coordinates, and \(b_*=1\) in B or \(2\) in C,D. Then
\[
 \boxed{ b_*\deg\Delta=nN
       +2n\sum_1^0 Q_*(S-1/M)
       +\sum_{s=2}^{k-1}2^s\binom ns
                  \sum_s^0 I_s Q_* S.}                            \tag{6}
\]
This agrees with the [terminal formulas](SIGNED_COLUMN_DEGREES.md), where every active block has \(m_i=1\) and \(Q=1\).

## Two elementary gradient counts

We record the needed inverse degrees, including a nongeneric target that will arise in a perturbation.

### Logarithmic gradient of the ordinary elementary polynomial

For \(1\le d<s\), the equation \(D e_d=h\) on the \(s\)-torus, with \(D\) the logarithmic gradient, has length \(B(s,d)\) for a general target. The same scheme length holds for a **constant nonzero** target \(h=(c,\ldots,c)\).

For the generic count use the degree to level Euler formula in the [degree note](SIGNED_STABLE_DEGREE_LIFTS.md) and the nondegenerate torus Euler formula for \(e_d=1\). Alternatively, to see the count directly by Bernstein, make invertible generic linear combinations of the equations, giving the common Newton pyramid. A positive maximum face of \(e_d\) is a monomial times an elementary polynomial and has no simultaneous logarithmic derivative zero. Faces with maximum zero containing the origin give maps with image lying in a proper linear hyperplane since their exponents are in it. Negative maxima leave only nonzero constants. The map is dominant, also seen from the logarithmic Hessian at all ones, a positive definite sum of exponent outer products.

At a constant nonzero target there is no escape. Indeed take a nonzero weight vector of exponents of growth. A positive maximum on the hypersimplex is excluded as above, and a negative maximum cannot produce the target. At maximum zero every position must occur in a top monomial. If any position occurs in **all** top monomials the common target entry must equal the leading elementary sum. But summing the \(s\) equations then requires \(s c=d c\). If no such position exists, every position is tied at the cutoff, forcing the growth vector to be zero. This excludes any escape by the valuative criterion. The map is finite locally on the target there, since the affine morphism has no point on the projective graph boundary over that target. It is also flat there by smoothness of source and target and equality of dimensions (finite Cohen–Macaulay flatness). This proves the scheme count without assuming simplicity at the constant target.

### Ordinary gradient on one active block

Write
\[
                  H(z)=e_d(z_1^a,\ldots,z_b^a),\quad m=a d-1.
\]
The ordinary gradient on affine space has generic degree \(Q(b,d,a)\). Its generic inverses are simple, all coordinates nonzero. For \(a=1\) we have \(2\le d\le b\). The ordinary Hessian at all ones has zero diagonal and constant nonzero off-diagonal, hence is invertible. For \(a=2\) take \(d\) ones and the rest zero. On the first \(d\) positions the Hessian of the squared product is invertible, and each other position supplies a nonzero diagonal with no coupling. This proves dominance. A generic target avoids images of coordinate hyperplanes.

To count inverses, consider the logarithmic gradient of \(H-v\cdot z\) for general \(v\). Its generic torus degree is the normalized volume of
\[
      \operatorname{conv}(0,e_i^{\rm unit},a{\bf1}_J:\ |J|=d),
\]
where all unit vectors and all \(d\)-subsets are included. Indeed on any face with strictly positive maximum the logarithmic derivatives cannot vanish simultaneously. For an elementary face alone use the earlier argument and for a linear face this is immediate. For a tied linear and elementary maximum let \(h\) positions have highest weight. Then \(h<d\), since \(a d>1\). The top elementary terms contain all \(h\), and their derivatives in the remaining positions already have no common torus zero, again by the elementary argument. Faces through zero cannot contribute for a generic target. Apply Bernstein after generic invertible linear combinations.

This volume in \(j\) positions equals \(V_j(d,a)\), using just the unit simplex for \(j<d\). To see it, decompose into pyramids over facets away from zero. A pure elementary facet gives \(a^j B(j,d)\) (zero contribution in lower dimension). A mixed facet with \(h\) highest positions has the \(h\) corresponding unit vertices and elementary vertices using all those positions. Projecting off the first \(h\) coordinates, the elementary vertices must range over the full \((d-h)\)-subset polytope of the remaining positions. A proper subface gives insufficient dimension. Conversely this face is exposed by equal top weights and one common lower weight chosen to tie the two maxima, and gives a facet exactly when the projected pyramid is full dimensional. Coning to zero and triangulating the projected base gives volume \(a^{j-h} B(j-h,d-h)\), since the \(h\) unit vectors contribute determinant one. This also handles a one-point projected base in dimension one. No pure linear facet occurs for \(j\ge d\), as all weights would have to coincide. This proves (2)'s volume assertion.

Let the logarithmic target tend to zero. No solutions can escape to infinity in **affine** space by the positive-maximum argument, as any growing coordinate gives positive maximum. The limiting equations are \(z_i(\partial_i H-v_i)=0\). On every nonzero coordinate support of size at least \(d\) they give the ordinary gradient in that many variables, with simple generic solutions. Smaller nonempty supports are impossible. At the origin and off the chosen support, the extra diagonal factors of the Jacobian are nonzero by genericity of the unused entries of \(v\). Hence all lifts are simple, and the total length is one plus the sum over supports. Binomial inversion gives \(Q\) as claimed.

## A local estimate common to all three calculations

Analyze Puiseux arcs, allowing an algebraic extension of the residue field of generic parameters. Use positive order for a zero. In any of the calculations where the top face gradient vanishes we must have \(s<k\) escaped positions and a residual singular zero, by the elementary face test in the terminal note. For each escaped position put \(w_i=1/x_i\to0\) and let \(\tau_i=1\) at a pole of \(t_i\) or \(-1\) at a zero. Put
\[
 U=\prod_i w_i,\qquad R=U\Phi
      =\mathcal L\!\left(A(X)\prod_i(1+X w_i)\right).
\]
Here \(A\) varies with the remaining coordinates. The exact escaped equations are
\[
       \tau_i\sqrt{1-4w_i^2}\,(R-w_i R_{w_i})=F_i U                \tag{7}
\]
using the square root near one. In active blocks use coordinates \(z_j\) with \(X+x_j=X-r+z_j^a\) as in the reduction proof. The log vector fields on the unescaped positions are unit multiples of the corresponding ordinary local derivatives.

By partial fractions every monomial of \(R\), with the passive positions treated as parameters, is divisible by at least one of the following pure block monomials.
\[
 \prod_{i\in I} w_i\quad (|I|=d_\infty),\qquad
 \prod_{j\in J} z_j^a\quad (|J|=d\text{ in its active block}).      \tag{8}
\]
Omit the first list when \(d_\infty>s\). Each block has a common nonzero coefficient at these pure monomials. In the first list it is the constant
\(C_\infty=\mathcal L(X^{d_\infty} A)\)
evaluated on the limiting active tuple, independent of the passive positions by (2) and reconstruction. Independence here is along the passive set. Derivatives in the active positions of the coefficient of a pure \(w\) monomial may still enter the finite equations.

Suppose for some positive order \(E\) along the arc
\[
  R,\quad w_i R_{w_i},\quad R_{z_j},\quad
                    \text{all passive derivatives of }R
                      \quad\text{have order at least }E.           \tag{9}
\]
Then **every** monomial in (8) has order at least \(E\). Indeed at a smaller minimal order all its leading log derivatives would have to vanish, and these are a sum on disjoint sets of variables of the elementary face types just considered. Variables identically zero can be omitted in taking that face. Moreover all active threshold monomials have order **strictly greater** than \(E\), since their log derivatives also vanish to that order by the ordinary derivative bounds. Thus the only possible contributions to \(R\) and the escaped equations at order \(E\) are from the first list. Every passive derivative has order strictly greater than \(E\), by constancy of \(C_\infty\).

### Forced scale in each active block

We use the following refinement. Suppose the leading equations at order \(E\) for the ordinary active derivatives prescribe a generic tuple, after allowing the known shifts from the first list in (8). More precisely in each block separate all terms divisible by one of that block's threshold monomials. Terms remaining after this separation and differentiation can contribute only through a linear active factor multiplying a first-list term of order \(E\). Indeed other active blocks have strict inequality and all higher products have higher order. Thus the shift depends just on the passive limits, the fixed active tuple and the leading boundary data. The applications below verify genericity conditional on those data.

All coordinates in the block must have order \(E/m\), where \(m=a d-1\). Their leading coefficients then solve the ordinary gradient equations for the pure block, with its nonzero scalar coefficient. To prove this, write the separated terms as a sum of the threshold monomials times analytic coefficients tending to their common nonzero scalar. Differentiating the coefficients gives only terms of order greater than \(E\). If \(a=2\), no coordinate can vanish identically since its derivative would be zero at the relevant order. If \(a=1\), at least \(d\) entries must be nonzero as series. Otherwise differentiation in a nonzero position gives nothing, or all are zero and \(d\ge2\).

Write \(\lambda_j\) for the orders of the block entries in increasing order, with infinity allowed. Put \(p=\lambda_d\) and \(D_*=a\sum_{j\le d}\lambda_j\). Among the separated derivatives the minimum possible order is \(D_*-p\). Indeed differentiating at a position with \(\lambda_j\le p\) gives minimum \(D_*-\lambda_j\), and outside gives \(D_*-p+(a-1)(\lambda_j-p)\), interpreted directly at zero entries. Some derivative in the cutoff tie achieves \(D_*-p\) by the elementary derivative argument on the tied positions. Thus \(D_*-p=E\). Nonzero prescribed entries exclude every smaller \(\lambda_j\), giving \(m p=E\). After scaling by this common minimum the ordinary homogeneous gradient equations apply, with zeros in any positions of larger order. Such zeros are impossible at a generic ordinary gradient target. This proves the assertion, including blocks with nonisolated special gradient fibers.

Under the indicated scalings, division of the equations by the corresponding order gives regular power series after a common finite base change. This follows term by term from (8). For instance a pure active term has order \(E+E/m\) and an ordinary derivative in that block decreases order by at most \(E/m\). A mixed multiple led by another block retains that block's whole threshold monomial when differentiated here. The leading ordinary gradient solutions are simple by (2)'s proof.

## Bounded outputs, inertia and the finite norm orders

Suppose the outputs stay finite and some position escapes. The function \(\Phi\) stays finite, since \(d\Phi=\sum F_i\,dt_i/t_i\) has at most a simple pole along the arc. The highest exposed weight is positive and its logarithmic derivatives must vanish at the leading point. Use (9) with \(E=\operatorname{ord}U\), justified by (7) and the remaining derivative equations. The first list in (8) therefore requires \(d_\infty\ge s\). At order \(E\) the only possible term is \(C_\infty U\), which cancels in (7). Hence **every escaped output tends to zero**. All passive outputs also tend to zero.

The nonproper locus is a union of divisors. One elementary justification uses the coordinates \(t_i^{\pm1}\), which generate the affine algebra over the target. Finiteness near a target point is equivalent to their integrality over the target local ring. By normality this is equivalent to regularity of all coefficients of their minimal polynomials over the target function field. The failure locus is therefore a union of pole divisors. Equivalently nonproper points are read on the boundary of the projective graph closure, so the arc exclusion above applies. Consequently only coordinate walls can occur, and at the generic point of one such wall \(s=1,\ t=0\) are forced.

Fix the other outputs at independent generic values and write \(u=w_1\) after numbering the wall first. Then \(R=f+u g_1\), where \(f\) is the residual character. The finite equations are
\[
                    D' f+u D'g_1=u\eta'
\]
in the remaining log derivatives. The scale assertion applies with \(E=\operatorname{ord}u\). The shift \(D'g_1\) at the limiting point is fixed and the unit factors in passing to ordinary derivatives are nonzero, so the active target condition is generic. Put \(u=v^L\), scale each active block by \(v^{L/m_i}\) and divide the finite equations by \(u\). The \(Q_*\) leading tuples all lift uniquely and exhaust every escaping inverse by the local estimate.

Along each lift (7) gives the wall coordinate
\[
             \tau_1\sqrt{1-4u^2}\ f/u
              =\text{nonzero constant}\ \cdot v^{L/M}
                        +\text{higher terms}.
\]
Indeed its leading coefficient up to sign is the sum of the pure active terms evaluated at the leading tuple in blocks with maximal \(m_i=M\). This is a nonzero polynomial on the space of independent block coordinates. It cannot vanish on any inverse of a generic ordinary gradient target, since the block map is generically finite dominant. The action changing \(v\) by an \(L\)-th root of unity is free on the leading tuples, since \(\gcd_i(L/m_i)=1\) and all entries are nonzero. Thus each orbit is one geometric place with uniformizer \(v\). More explicitly the arc has \(u\) of order \(L\) and block entries of orders \(L/m_i\), with no common factor. This proves both existence and the full count (5). Interior sheets are simple since the critical divisor has nonconical image, so their vector and Spin inertia is trivial.

The spin double cover adjoins a square root of \(\prod t_i\), of order \(L\) or \(-L\) along this place before taking the square root. This gives exactly the indicated lift rule. The effective central pairing in even size cannot preserve a place, since it negates every finite nonzero residual torus value. The odd pairing reverses the escaped orientation. This proves the quotient assertions in (5).

Finally let \(J=\det dF\) in log coordinates. At fixed \(u\), the finite derivative determinant has order \(-LS\) on each place, by differentiating the scaled equations and using the invertible ordinary Hessians. The remaining log derivative along fixed finite outputs has order \(L/M\) by the wall expansion and \(u=v^L\). Multiplying these determinants gives the full order, a Schur complement calculation in the function field. Therefore the wall pole order of \(\mathrm{Norm}(J)\) is the sum of \(2 Q_*(S-1/M)\) over the indicated patterns.

## Growth at infinity and the branch degree

Now set \(F=H v\) with \(v\) generic and \(H\) going to infinity. If the leading exposed log gradient does not vanish, its growth is exactly \(H\) and \(J\) grows as \(H^n\). Indeed the leading face map must attain a generic target, so it is dominant and has invertible derivative at each contributing inverse by generic smoothness, as in the terminal proof.

Otherwise use the same chart. Here \(E=\operatorname{ord}(H U)>0\), since the maximum exposed growth is \(1/U\) and its leading coefficient in the gradient has vanished. Also \(\Phi/H\) has a finite nonzero limit. This follows by comparing leading differentials in
\(d\Phi=H\sum v_i\,d\log t_i\), since the nonzero integral valuation vector pairs nontrivially with the generic direction. Consequently (9) holds and \(R\) has order exactly \(E\). No passive variables are possible. Put \(d=d_\infty\). The leading terms of \(R\) are the minimum-weight terms of \(C_\infty e_d(w)\).

All escaping orders coincide and \(d<s\). To see this, let \(C_0\ne0\) be the limit of \(R/(HU)\). The cutoff at the \(d\)-th smallest order cannot have a strictly smaller position, which would enter every top term and give zero output there. On the \(h\) positions tied at that minimum, summing (7) after leading normalization gives
\[
                \sum_{\rm tied}\tau_i v_i=(h-d)C_0 .
\]
Thus \(h>d\). Any larger-order position gives \(\tau_i v_i=C_0\), also impossible by genericity. This proves the assertion.

Set \(q=H^{-1/(s-d)}\), \(w_i=q W_i\). The escaped equations at the limit are
\[
   C_\infty\, e_d(W_{\widehat i})=\tau_i v_i\prod_j W_j .
\]
In \(1/W_i\) this is the logarithmic gradient of \(e_{s-d}\) with generic targets scaled by \(C_\infty^{-1}\). Thus it gives \(B(s,s-d)\) simple choices. The finite equations now have scale \(q^d\) and generic shifted block targets, since the finite components of \(v\) are independent and multiplied by the nonzero \(\prod W_i\) after scaling. The local estimate forces block scales \(q^{d/m_i}\). The limiting system is block triangular, with the escaped equations independent of those scaled block variables. Thus all \(B(s,s-d) Q_*\) choices lift uniquely after taking a common root of \(q\). Here the base uniformizer is fixed in a Puiseux field, so this counts sheets directly.

Differentiating the map divided by \(H\) in these scaled coordinates gives an invertible limiting derivative. The escaped changes from log coordinates to \(W_i\) have unit determinant up to an invertible factor, whereas finite positions bring an extra growth \(q^{-d S}\). Hence \(J\) has exponent
\[
                       n+\frac{d}{s-d}S
\]
in \(H\). By symmetry of the hypersimplex slice volumes under coordinate complementation,
\(\frac{d}{s-d} B(s,s-d)=B(s,d)\). These are exactly the additional radial terms of (6).

The rational function \(\mathrm{Norm}(J)\) has as affine divisor the critical image with multiplicity \(b_*\), minus the wall poles computed above. Indeed the irreducible simple-fold theorem supplies the whole finite critical divisor with that many geometric critical points above a general branch point, and all divisorial escapes were included. Comparing its growth along the generic ray gives (6).

## Independent positive degree proof by inverse deformation

Perturb the potential by \(\epsilon h\) for a general Laurent polynomial on the signed capped cube. The degree over the parameter field equals the normalized volume by the generic proper-face test. Work over the algebraic closure of the generic target field and count Puiseux inverses for fixed generic output \(\eta\). Every nonescaping sheet comes from an original inverse and conversely by simple lifting. The unperturbed map is dominant, for instance by its derivative at the identity. Thus it suffices to count the escaping sheets.

Again the leading unperturbed face gradient must vanish, so use (7) with \(R+\epsilon G\), \(G=U h\), regular in the boundary chart. Locally at fixed active values, the restriction of \(G\) to passive positions is general on the full \(t\)-cube. Moreover its ordinary active derivatives there can be prescribed independently as general Laurent polynomials on that cube, together with its value function. Indeed the cap \(k-s\) is at least \(t+1\). Besides pure passive monomials we can multiply each of them by one active torus coordinate minus its fixed value. This gives independent first jets also at pins. There are only finitely many active assignments, so all generic requirements hold simultaneously. In the toric chart, dividing by the \(x_i\) in the escaped positions gives exactly these residual face polynomials at \(w=0\).

### Possible orders

Put \(E=\operatorname{ord}\epsilon,\ A_*=\operatorname{ord}U\). Along an inverse arc use
\[
 d\big((R+\epsilon G)/U\big)=\sum_i\eta_i\,d\log t_i+(G/U)d\epsilon .
\]
The left side has zero residue. The log sum has nonzero residue since the valuation vector is nonzero and \(\eta\) generic. Thus \(E\le A_*\), with \(G\) nonzero at the limiting point if equality holds. The same identity bounds poles and gives \(\operatorname{ord}R\ge E\). Indeed the derivative in a log parameter has order at least \(E-A_*\), so the function itself has that lower bound. Equation (7) and the finite equations now prove (9).

If \(E=A_*\), the first list (8) requires \(d_\infty\ge s\). Its only possible leading term \(C_\infty U\) cancels in all the escaped equations. Thus all the signed escaped targets are equal, forcing \(s=1\).

If \(E<A_*\), the leading passive equations require \(D_{\rm passive}G=0\) on the limiting passive space, since the derivative of \(R\) there is of higher order. Hence \(G\ne0\) there by generic smoothness. Put \(d=d_\infty\). In the escaped equations the order \(E\) must therefore include first-list terms, and \(d<s\). Let \(T\) denote their sum at that order divided by the leading \(\epsilon\), viewed as a homogeneous polynomial of degree \(d\) in the leading \(w\)-coefficients \(W_i\). The equations give
\[
           T-W_i\partial_i T=-G .
\]
Summing proves \(T\ne0\) and \(W_i\partial_i T=dT/s\) at the limiting coefficients. Every position must occur in some but not all leading monomials. For elementary support this forces all orders equal. Thus \(w_i\) have order \(E/d\) and \(s\ge2\). These alternatives also show why a pattern with \(s>1,\ d_\infty\ge s\) contributes nothing.

### Leading solutions and lifting

For \(s=1\), set \(w=\epsilon W\). Writing \(G_0\) for the face restriction at the active tuple, the leading escaped and passive equations are
\[
           G_0=\tau_1\eta_1 W,\qquad D_{\rm passive}G_0=\eta_{\rm passive}W.
\]
They have \(2^t t!\) simple solutions. In fact after eliminating \(W\) they prescribe the logarithmic gradient divided by value of the general cube polynomial \(G_0\). For \(s\ge2\) in the surviving case, put \(w_i=\epsilon^{1/d}W_i\). The passive equations prescribe instead \(D_{\rm passive}G_0=0\), likewise giving \(2^t t!\) simple solutions.

For completeness these two cube counts follow directly from Bernstein. At a proper face, vanishing of the log derivatives, or of the derivatives shifted by a generic vector times the value, forces the face value to be zero by pairing with the exposing normal. This violates generic face smoothness. Use invertible combinations for common support. In the torus the equations are generically transverse since varying the Laurent coefficients controls the full first jet at each point. They avoid \(G_0=0\) by smoothness, and also avoid any prescribed passive coordinate value by the same independent derivative conditions and dimension. At \(t=0\) just use the single point with nonzero generic value.

For \(s\ge2\) the remaining escaped equations are
\[
          C_\infty e_d(W_{\widehat i})=-G_0 .
\]
Summing them shows they are invertible linear combinations of log-gradient equations of \(e_d\) with equal nonzero targets. Thus they contribute scheme length \(B(s,d)\), including multiplicity. For \(s=1\), the already determined \(W\) accounts for \(B(1,1)=1\).

The active equations now satisfy the scale assertion with **generic** shifted targets by independent first jets of \(G\). In detail divide by \(\epsilon\) after putting each block at scale \(\epsilon^{1/m_i}\). There is a prescribed finite target term from \(\eta U/\epsilon\) in the case \(s=1\), zero in the other case. The first-list shifts depend on the original character and the selected passive and escaped solutions. The active derivative of \(G\) still varies freely, independently of all those choices. This gives exactly \(Q_*\) simple block solutions above each leading point. The leading system is triangular, first passive and escaped equations, then these active equations, so the active solutions preserve each local base multiplicity by implicit elimination.

The scaled full equations are regular after common finite base change by the termwise estimate following (9), and there are equally many equations and unknowns. Every leading solution is isolated of the computed length. Its entire length lifts over the parameter. One justification is to complete at that point. The equations and the parameter form a system of parameters in the regular local ambient ring, so are a regular sequence. The quotient by the equations is finite over the complete parameter DVR by the finite special fiber and completeness, and free by absence of parameter torsion. Every lifted point stays in the torus at nonzero parameter since all leading escaped coordinates are nonzero and all other torus coordinates have nonzero finite limits. Over the parameter field the actual inverses are simple by genericity. Conversely the order arguments exhausted them. This proves (4) without any reducedness assumption at the equal-target elementary system.

### Combinatorial audit against the signed Euler formula

The two formulas agree term by term after redistributing the signed contributions. With \(M_{\rm Eu}(b,d,a)\) denoting \(M(b,d,a)\) in the [Euler recursion](SIGNED_COLUMN_RECURSION.md), one has
\[
 Q(b,d,a)=
   \sum_{h=0}^{d-\beta}\binom bh(-1)^{b-h} M_{\rm Eu}(b-h,d-h,a).
                                                                  \tag{10}
\]
Indeed insert its defining binomial sum and group terms by \(j\), the old summation index plus \(h\). The result is the same outer binomial inversion as (2) with inner expression
\[
        \sum_{h=0}^{\min(j,d-\beta)}\binom jh a^{j-h} B(j-h,d-h),
\]
using \(B(0,q)=1\) and zero for \(0<j<q\) in \(B(j,q)\). For \(\beta=1\) this equals \(V_j\). For \(\beta=2\) we have \(a=1\) and the difference \(V_j\) minus this expression is precisely \(\binom j{d-1}\), killed by inversion since \(b\ge d\).

To see the redistribution, expand the passive factor \(P(t,H)\) in the Euler formula. Select the terms counted by the power of \(H\) and assign each such label to one of the active values, with its \(L_r\) possible torus lifts. The remaining passive factor is \(2^t t!\) for the new number of passive labels. Group by the final enlargement of each active block. If \(h\) of its final slots were just reassigned, there are \(\binom bh\) choices, with \(0\le h\le d-\beta\) since the retained size stays fixed. The old signed local factor after removing all torus lift counts is \((-1)^{b-h} M_{\rm Eu}(b-h,d-h,a)\). Equation (10) sums these factors exactly. The gap, total deletions and ordering correction do not change. Thus the signed formula independently recovers the positive losses.

## Sharp order bound and unbounded local ramification

For an odd prime power \(q\) dividing a length \(L/M\) in (5), some block has \(m_i\) divisible by \(q\) with \(m_i<M\). Indeed its prime valuation must exceed that of \(M\). By (3) this block costs at least \((q-1)/2\) appended positions, and the larger block costs at least \(\lceil q/2\rceil\). Hence \(q\le G\le\ell-1\). For \(q\) a positive power of two bigger than one, the first block must be off a pin and costs at least \(q-1\). Thus \(3q/2-1\le\ell-1\). This proves divisibility by (1). The selected vector cycles keep their lengths on passing to the effective quotient. The Spin doubling occurs only for odd \(L\). For \(\ell\ge3\) the bound already contains a factor two, so it holds there too. For \(\ell=1,2\) allow order two on Spin.

Here are explicit ordinary nodes of maximal gap for constructing large cycles. Define \(T_j(X/2)=\cos(j\theta)\), \(U_j(X/2)=\sin((j+1)\theta)/\sin\theta\) with \(X=2\cos\theta\). Use free values equal to all roots of the indicated polynomial, each in two positions. Each listed pin occurs once.

| Type | Free polynomial | Pins | Node rank |
|---|---|---|---:|
| D | \(U_{\ell-1}\) | both | \(2\ell\) |
| B | \(U_\ell+U_{\ell-1}\) | \(2\) | \(2\ell+1\) |
| C | \(T_{\ell+1}\) | none | \(2\ell+2\) |

All roots are simple and avoid the endpoints by the trigonometric formulas. To check the node, peel one copy off each free value in \(A\), leaving the free polynomial times the pins. Multiplying this by the density factor of \(\mathcal L\) gives up to nonzero constant
\[
        (4-X^2)U_{h+\ell}
\]
in every row, where \(h\) is the number of free values. This follows by the sine double-angle identity. Against arcsine measure it kills all degrees below \(h+\ell\) and has nonzero moment there by ordinary sine orthogonality. Hence the node equations hold by interpolation, and the gap is \(\ell-1\). The [Jacobi bad-value bound](SIGNED_COLUMN_DEGREES.md) then permits no bad value at all, proving Hessian invertibility. At \(\ell=1\) the D row has no free values and the same computation applies.

For sharpness take the D row, append \(\ell-1\) positions and use one further escaping position. For odd prime powers \(q\le\ell-1\) make the two pin blocks have \(m_i=q,q+2\). Fill remaining slots singly on distinct free blocks. This costs \(q\) slots before filling and gives cycle length divisible by \(q\). For a power of two \(2\le q\le2\ell/3\), prescribe \(q\) on a free block and \(q+1\) on a pin. Fill as before. This costs \(3q/2-1\) before filling and likewise achieves divisibility. All these patterns occur over the same coordinate wall at \(n=3\ell\), \(k=2\ell\). At \(\ell=1,2\) the D row also attains the Spin order two by filling only at a pin. For the growth assertion in (1), the odd part agrees with that of \(\operatorname{lcm}(1,\ldots,\ell-1)\). The possible discrepancy in the power of two is bounded as \(\ell\) grows.

To realize **every** cycle length from \(1\) through \(E\) simultaneously in each family, take \(E\ge2,\ \ell=2E\). Append \(2E-1\) positions to the appropriate row and use one further escaping position. Thus \(n=6E+\delta,\ k=4E+\delta\) with \(\delta=0,1,2\) in D,B,C respectively. There are at least \(2E-1\) distinct free values. For length one put all additions singly on distinct free values. For any length \(2\le e\le E\), make two free blocks have \(m_i=e,e+1\), costing \(2e-1\) additions. Put the rest singly on unused free values. Then \(L=e(e+1)\), \(M=e+1\), as each additional nontrivial block contributes only two. In all cases \(L\) is even, so exactly the same lengths occur on Spin as well. This is an ordered local ramification statement inside the already determined global permutation groups.

## Independent checks and audit

Run the [inertia checker](tools/check_signed_column_inertia.py) with assertions enabled.

~~~sh
sage -python tools/check_signed_column_inertia.py
sage -python tools/check_signed_column_inertia.py --profile D 9 6
~~~

All checks passed. They include the following.

* Direct rational polynomial ideals verify ordinary block degrees and simple inverses through four free or three pin coordinates. Separate equal-target logarithmic ideals through five coordinates verify the scheme lengths used in deformation. The program also verifies (10) for every block it uses.
* Original exterior coefficient extraction, including polynomial division at repeated roots, independently checks all three maximal-gap families through deficit sixteen. It checks first partials at pins, the free mixed derivatives and the exact moment gap. This avoids the orthogonality proof.
* The positive inverse count agrees with the signed nearby-cycle sum through rank eight in all the indicated columns. On the terminal range the branch degrees recover the earlier formulas. For direct rational critical-line comparisons see the [terminal tests](SIGNED_COLUMN_DEGREES.md). For an independent projective quartic Euler check see the [degree recursion](SIGNED_COLUMN_RECURSION.md).
* In \(D_9,k=6\) the vector degree is \(86438676\) and the branch degree is \(505551636\). Per coordinate wall the escaping vector cycles consist of \(636300\) fixed sheets that double on Spin, \(286720\) fixed sheets that split there, and \(430080\) transpositions that split there. The remaining vector sheets stay in the interior. To check a genuinely ramified calculation directly, use the residual list of values \(r\)
\[
                  (2,2,-2,1,1,1,-1,-1).
\]
The scaling orders of the four blocks in a uniformizer \(z\) are \(2,6,3,6\), with escaped reciprocal \(z^6\). Expanding the actual character over rational polynomial rings verifies leading ordinary gradients of respective degrees \(3,1,2,1\) and a nonzero generic determinant, with escaped output of order two. A separate substitution directly into the full logarithmic Hessian gives order \(-29\), as required by \(L/M-LS\). For radial growth the script checks the full determinant in \(D_{10},k=7\) with three poles of order three, one doubled pin, one single pin and two ordinary double free blocks. The order is \(-64\), including the fractional growth relative to the target radius of order \(-3\). These two direct determinant tests are on explicit Laurent arcs. They test the predicted leading scales independently of summation and do not replace the generic exhaustion argument.

### Proof checks at potential failure points

1. A varying singular tuple can have both active coincidences and passive coincidences. Only values with **infinite** threshold are passive. Uniform vanishing of partial fractions survives any local change of passive positions avoiding the active ones. In particular the coefficient \(C_\infty\) has zero passive derivative even at passive pins. This rules out passive places on a generic finite wall or radial direction. In a perturbation their derivatives can be nonzero at the comparison scale, which is why the term \(2^t t!\) belongs only to (4).
2. A limiting gradient equation could lose a scale if several leading derivatives cancel. Before fixing any scale, (9) tests every tied initial block via the common minimum and the full logarithmic derivative test. After that step the **ordinary** active derivative equations force \(D_*-p=E\) at the cutoff, even when other tied derivatives vanish. Genericity finally excludes the lower-dimensional ordinary gradient images of the coordinate hyperplanes. The same reasoning handles arbitrarily separated orders and zero entries. Using only a balanced leading ansatz would miss this obligation.
3. The required genericity is conditional. In the wall calculation the remaining coordinates of the target are independent after the wall coordinate is fixed. In the radial calculation the shifted block targets use the finite part of the ray, independent of the escaping part. During perturbation the independent active jets of the general face polynomial remain free after solving on the passive space. In that last step an equal-target elementary solution need not be simple. The length and flat-lifting argument counts the whole local algebra.
4. The wall parameter and a chosen root of the reciprocal are different. A common parameter for all block roots is required. Dividing by \(L\) counts places, whereas the wall has order \(L/M\) **per place**. The tests at \(D_9\) distinguish these two operations. In the radial calculation the root of the target parameter is fixed and the norm needs every sheet, so no such division is made.
5. Norm poles at finite points require all geometric places, including infinity over a finite wall. The graph-boundary argument and normal-base integrality proof exclude any hidden nonproper divisor. At a finite interior critical point the ramification length is two but the reduced Jacobian has order one in the source. Its norm contributes the residue degree without an additional factor of two.

The results concern affine **ordered** target branch degree and ordered escape inertia. Equation (6) does not compute a weighted discriminant degree in invariant generators. Nor do the examples assert that a given irreducible of a different highest-weight shape has only coordinate escapes.
