# Spin and individual half-spin inverse groups

## Statement

Let \(\theta_\rho\) be the complex Springer–Cayley map obtained by trace projection for a nontrivial irreducible representation of a simply connected simple group. On the Cartan we may use the logarithmic gradient of its character. All changes of target below are invertible linear normalizations. The **marked group** is geometric monodromy of the inverse cover over the ordered Cartan. The **unmarked group** is that of the simultaneous Weyl quotient. The latter also gives monodromy of the actual group cover over the Lie algebra. Over a regular semisimple target all inverses centralize the target by equivariance, and hence are in its torus. Ordering the Cartan and conjugating identifies the family with the simultaneous quotient problem pulled back to the Lie algebra. The generic conjugacy orbit is geometrically integral, so this last base change preserves the splitting group.

Use additive notation for an abelian group \(D\), put \(C_2=\mathbb Z/2\), and write
\[
 E(D,k)=\ker(D^k\xrightarrow{\sum}D)\rtimes S_k,\qquad
 W(D,k)=D^k\rtimes S_k.
\]
These act on \(k\) copies of the regular \(D\)-set by permuting the copies and translating inside them. In this notation \(W(D,k)\) denotes a wreath product. The effective torus divides the simply connected torus by the kernel of the representation. A pairing of effective inverses can survive even for a faithful representation.

**Theorem (project deduction).** For the spin representation of \(B_n\) the degree is \(2n\). It is faithful. For \(n\ge2\) the marked and unmarked groups are respectively \(E(C_2,n)\) and \(W(C_2,n)\). For \(n=1\) both groups are \(S_2\).

For either half-spin representation of \(D_n,\ n\ge5\), put
\[
 d=2^{n-1}(n^2-3n-2)+4n.
\]
The two target bases give the same groups in the following table.

| Case | Degree on Spin | Effective degree | Group on Spin | Effective group |
|---|---:|---:|---|---|
| \(n\) odd | \(d\) | \(d\) | \(S_d\) | \(S_d\) |
| \(n\) even, \(k=d/4\) | \(d\) | \(d/2\) | \(E(C_2^2,k)\) | \(E(C_2,k)\) |

On the marked Cartan the nonproper locus for either half-spin torus map, \(n\ge5\), is exactly the union of the coordinate hyperplanes. Away from those hyperplanes, a general point of each branch component has one simple fold for odd \(n\). In even rank it has one orbit of four simple folds on Spin, or two on the effective torus. Other inverses there are étale. In rank four triality changes the answer considerably, as detailed below.

[Kostant–Michor](https://arxiv.org/abs/math/0109066), especially §7, give the full spin construction and degree. In even orthogonal dimension their full spin module combines both half-spin characters. The individual degree \(d\) is an earlier [project theorem](HALF_SPIN_RANK_DEGREES.md), used below. The [torus coefficient formula](https://arxiv.org/abs/1701.01538) gives the maps by differentiating weight sums. We use the standard sign description of spin weights. The monodromy and boundary arguments below are deductions in this project. A targeted search for spin generalized Cayley monodromy did not establish a prior classification. No claim of priority is intended.

## A general obstruction from the central character

Suppose \(\rho\) is self-dual with nontrivial central character. On the effective group the center acts by scalars in \(\{\pm1\}\), so let \(z\) act by \(-1\). On the effective torus
\[
 \tau(t)=z\,t^{-1}
\]
preserves the map, since each monomial changes sign under \(z\) and the gradient is odd under inversion. The fixed set \(t^2=z\) is finite. Thus the \(2k\) generic effective inverses fall into \(k\) pairs. In rank at least two the marked group lies in \(E(C_2,k)\).

Here are details of the parity assertion. At a general point of any affine target divisor take a small transverse disk. Inertia cycles of the punctured-disk cover correspond to its Puiseux branches, including branches escaping to infinity. Each such cycle has a well-defined vector of valuations of torus characters. If nonzero, \(\tau\) negates it and moves the cycle. Otherwise every character has a nonzero finite limit, constant along that cycle. A cycle fixed by \(\tau\) would then have limit in its finite fixed set. No such image can fill a target divisor in rank at least two. Thus inertia cycles occur in distinct pairs of equal length, giving even permutations. In affine space the conjugates of general divisorial meridians generate, by perturbing disks bounding loops transverse to the divisors and away from their smaller strata. A permutation of pairs has even sign on the underlying points precisely when its number of internal flips is even. This proves the bound even with ramification at infinity. The same cycle argument works whenever a deck involution is inversion followed by a translation.

### What forgetting the marking can do to parity

For the same self-dual representations in rank at least two, the unmarked effective sign factors through the Weyl action on markings. It is trivial except possibly on short reflections in type B (including rank two under the exceptional isomorphism). Thus outside type B the same even-flip bound holds unmarked. Type B spin below shows the exception is necessary. The [regular deck theorem](IRREDUCIBLE_DECK_THEOREM.md) describes when the pairing occurs among torus automorphisms.

To prove this, use the connected simultaneous cover ordering the target and permuting inverse sheets. Sign vanishes on the kernel of the marking projection by the marked result. For a root reflection \(s=s_\alpha\), take the quotient meridian at the geometric generic point \(y\) of its wall. It acts on Puiseux inverses by a half-turn of a transverse parameter followed by \(s\) in the source. Write \(h\) for this permutation. It sends the valuation vector \(v\) to \(sv\) and commutes with \(\tau\). Only cycles stable under \(\tau\) matter for sign. On such a cycle of length \(2d\), \(\tau=h^d\), since the pairing is free.

If \(v=0\), the torus limit is fixed by \(\tau\) or \(\tau s\). The latter fixed set is empty or a translate of a subgroup of dimension one, from the differential of inversion times reflection. Neither can account for a generic wall point in rank at least three. In rank two the only possibility for the representation is type B with spin central character. For a long reflection the character \(\alpha/2\) belongs to its effective lattice and takes value \(-1\) at \(z\). Applying it rules out \(t s(t)=z\), as required.

If \(v\ne0\), then \(s^dv=-v\), forcing \(d\) odd and \(v\) parallel to the coroot. Project the source to the quotient torus by the one-dimensional coroot subtorus. The projected limit \(p\) exists, is constant around the cycle since \(s\) acts trivially on that quotient, and satisfies \(p^2=\bar z\). Here \(\bar z\) denotes the projection of \(z\). The number of stable cycles with limit \(p\) equals the number with limit \(\bar z p\). Indeed multiplication by \(z\) changes target \(y\) to \(-y\), reverses the sign of the transverse parameter and commutes with both \(s\) and \(\tau\). The two generic counts coincide. More explicitly one may extend target negation on the wall function field to its algebraic closure over \(\mathbb C\), and negate the transverse parameter on Puiseux series using compatible roots of \(-1\). These substitutions commute with the half-turn and fix the constant torsion labels individually. Combining with source translation pairs the two sets of cycles.

The signs therefore cancel unless \(z\) belongs to the coroot subtorus. In that event it evaluates to one on every root by centrality. Hence every root pairs evenly with the primitive cocharacter on that line, and in particular with the coroot. Inspection of the Cartan columns gives just the indicated short-root exception.

## Type B spin

Put \(z_i=e^{\epsilon_i}\), \(U^2=\prod z_i\), where \(U\) is the half-sum weight character. The spin character \(s=U^{-1}\prod(1+z_i)\) has weights generating the full weight lattice by subtraction of sign neighbors. Use \(c_i=2D_i s\) with \(D_i\) the logarithmic derivative in \(z_i\). Then
\[
 c_i=s(z_i-1)/(z_i+1),\quad z_i=(s+c_i)/(s-c_i),\qquad
 Q(p)=\prod(p-c_i^2)-4^n p^{n-1}=0,\quad p=s^2 .
\]
On the generic fiber the denominators and \(s\) are nonzero. The converse follows by recovering \(U=\prod(1+z_i)/s\). The invariant character \(s\) therefore parametrizes all inverses on both bases. The sign of \(s\) pairs precisely the two points exchanged by \(\tau\).

Over unmarked parameters, \(Q\) is a completely general monic degree-\(n\) polynomial. Indeed its coefficients are independent generators of the signed-permutation invariant field, altered by a constant shift of the first coefficient. Over that field the roots \(p_j\) are independent variables modulo permutations. Adjoining all square roots gives the full wreath product, as seen directly from permutations and independent sign changes of the algebraically independent square roots. In rank one the ordered polynomial \(s^2-c_1^2-4\) also has group \(S_2\).

For \(n\ge2\), the marking extension adjoins the roots of \(R(X)=\prod(X-c_i^2)\) and all their square roots. It ramifies in the affine coefficient space only where \(R\) has a multiple or zero root. The general double-root divisor of \(Q\) is different from both loci. For example take \(Q=(X-a)^n\) with \(a\) general nonzero. Then \(R=(X-a)^n+4^n X^{n-1}\) has no zero root, and a multiple root would satisfy \(nX=(n-1)(X-a)\) by logarithmic differentiation. Substitution gives only finitely many exceptional \(a\). The double-root divisor is irreducible by parametrizing a repeated root and the residual monic factor. Generically it has just one double root, nonzero, with transverse inertia swapping two \(p\)-roots. On the square roots inertia exchanges their two pairs with opposite shifts and fixes all other labels.

Consequently the common subfield of the two Galois extensions kills this swap and its conjugates. Their normal closure is \(E(C_2,n)\). Indeed after conjugation a swap is plain. Conjugating further by single flips and multiplying gives all pair differences, while every conjugate has even total flip. Conversely the common subfield contains the quadratic \(\sqrt{\prod p_j}\), since \(\prod p_j=\prod c_i^2\) for \(n\ge2\). Hence the common subfield is exactly this quadratic and the marked group is as claimed. This differs from the [tensor-square situation](B_SPIN_SQUARE_MONODROMY.md), where the pairs come from a central kernel.

## Individual half-spin coordinates and deck maps

Treat the even-sign character. Inverting one \(z_i\) transports the other chirality. Write
\[
 u_i=(z_i-1)/(z_i+1),\quad
 A=U^{-1}\prod(1+z_i),\quad B=U^{-1}\prod(z_i-1),\quad
 p=B/A=\prod u_i .
\]
Here \(U\) is as before. The half-spin character is \(\Phi=(A+B)/2\). The target normalization in the all-rank argument is
\[
 c_i=4D_i\Phi=A u_i+B/u_i,\qquad A^2\prod(1-u_i^2)=4^n .
\]
These rational identities hold on the indicated unit chart. The gradient itself extends to the whole torus by the individual sign terms. The variables \(u_i,A\) recover every source point of this chart.

Weight differences generate the even-sum root lattice. Adjoining the half-sum weight generates the full weight lattice in odd rank, and an index-two sublattice in even rank. In even rank write \(\kappa\) for the resulting central kernel involution and choose \(\tau\) as inversion followed by \(U\mapsto-U\) at fixed vector coordinates. The generated deck group \(D\) is \(C_2^2\). The actions are
\[
 \kappa:(u,A,B)\mapsto(1/u,B,A),\qquad
 \tau:(u,A,B)\mapsto(-u,-A,-B).
\]
Indeed the first sends every \(z_i\) to \(-z_i\) with \(U\) unchanged, while the second sends \(z_i\) to \(1/z_i\) and \(U\) to \(-1/U\). Their product and \(\tau\) have finite fixed loci. All actions commute with \(W(D_n)\). In odd rank take \(D\) trivial. We shall prove ordinary generic ramification consists of one orbit under \(D\).

## The nonproper locus and one fixed sheet on every escape meridian

Use a Puiseux arc whose target remains bounded and whose source leaves the torus. The [nonproper valuation argument](LAURENT_NONPROPER_HYPERPLANES_AUDIT.md) permits testing generic points of divisors this way and guarantees there are no further nonproper components of higher codimension. The exposed face of highest pole must have a vanishing initial moment. Since the height is nonzero this requires a singular zero of the face character. The [half-spin face analysis](HALF_SPIN_RANK_DEGREES.md) has a particularly simple description. A face with such a zero must leave at least four coordinates free and fix the signs on the coordinates tending to zero or infinity. Among the remaining coordinates, at least two \(z_i\) tend to \(-1\) and at least two tend to \(1\). This follows by differentiating the sum of the two parity products. Simplex faces cannot give zero.

Call the two sets \(I,J\), respectively. Near \(I\) use \(a_i=1/u_i\), and near \(J\) use \(b_j=u_j\). Boundedness of the targets gives
\[
 A+B a_i^2=c_i a_i,\qquad A b_j^2+B=c_j b_j.
\]
These hold even on the sign divisors by regular continuation. Their coefficient determinant is a unit, hence \(A,B\to0\). Every coordinate outside \(I\cup J\) has \(u_i\) tending to a finite nonzero value, so its target tends to zero. Thus only coordinate hyperplanes can occur as divisorial escape images. Over a generic point on one of them, exactly one vector coordinate diverges or vanishes and every remaining coordinate tends to a sign. This also proves that in even rank \(D\) acts freely on inertia cycles of escaping sheets. The element \(\kappa\) negates those finite signs and \(\tau,\kappa\tau\) reverse the nonzero valuation.

It matters for monodromy that each coordinate hyperplane actually occurs and has a meridian fixing at least one **individual Spin sheet**. To see this for \(c_n=0\) take \(z_n=t^{-2}\), \(t\to0\), \(|I|=2,\ |J|=n-3=l\). This is a local Spin chart. Choose analytic square roots of the remaining \(z_j\) near their nonzero limits and write \(U=t^{-1}\prod_{j<n}\sqrt{z_j}\). The original \(U,z\) recover \(t\) in this chart. Then
\[
 A=t^{-1}K\prod a_i,\qquad B=t^{-1}L\prod b_j,
\]
where \(K,L\) are analytic units depending on \(a,b,t\). Holding the first \(n-1\) targets general nonzero, solve the displayed tangent equations by the implicit theorem with \(A,B\) as small independent variables. This gives \(a_i=A\) times a unit starting at \(1/c_i\), and \(b_j=B\) times a unit starting at \(1/c_j\). After division by \(A,B\) away from zero the two product equations become
\[
 t=K' A=L' B^{l-1}.
\]
The new units have constant terms \(K(0)/\prod_I c_i,\ L(0)/\prod_J c_j\). Solve analytically for \(t,A\) in terms of \(B\). In particular \(A\) starts with \(L'(0)B^{l-1}/K'(0)\). Since \(u_n=1+O(t^2)\), the last target has
\[
 c_n=A+B+O(t^2)(O(A)+O(B)).
\]
Its derivative in \(B\) at zero equals one for \(l>2\), and is generically nonzero also at \(l=2\) by the free choice of the other targets. This gives an escaping single-valued branch with local parameter \(c_n\). By permutation symmetry every hyperplane occurs. The same escape locus persists on quotienting by a finite central kernel. This argument allows nontrivial cycles among other escaping sheets.

## Generic finite critical points for \(n\ge8\)

The logarithmic Hessian, up to a scalar, is the symmetric matrix with diagonal \(A+B\) and off-diagonal \(Au_i u_j+B/(u_i u_j)\). We need to know that its determinant cuts a reduced divisor, and that distinct generic ramified inverses over the same target differ by the indicated deck maps.

### Two independent polynomial jets

Divide the Hessian by \(A\) on the unit chart. With \(x_i=u_i^2\), \(\bar u=(1/u_i)_i\), the result is
\[
 \operatorname{diag}\left((1-x_i)(x_i-p)/x_i\right)
      +u u^t+p\bar u\bar u^t .
\]
Write \(P(X)=\prod(X-x_i)\), \(P(0)=(-1)^n p^2\), and
\[
 F=\frac{P'(1)}{P(1)}=\sum_i\frac1{1-x_i},\qquad
 L=-\frac{P'(p)}{P(p)}=\sum_i\frac1{x_i-p}.
\]
The rank-two determinant lemma gives the determinant divided by the diagonal product, times \(1-p\), as
\[
 H=(1-n)(1-p)+(1-(n-1)p)F+p(p-n+1)L+p(1-p)F L.
\]
Indeed the two-by-two determinant has diagonal entries \(1-n+(F+p^2L)/(1-p)\), \(1+p(F+L)/(1-p)\) and off-diagonal product \(p(F+pL)^2/(1-p)^2\). The coefficient matrix of the bilinear expression \(H\) has determinant \(-p^2(n-2)^2\).

For any fixed \(p\ne0,1\), the four evaluations \(P(1),P'(1),P(p),P'(p)\) vary independently in the free coefficients, already for \(n\ge5\). Interpolation by polynomials of degree at most four vanishing at zero gives the assertion. Thus away from the denominators the equation has multiplicity one in coefficient space. No entire fiber at fixed \(p\ne0,1\) is critical. Nor is \(P(p)=0\) a hidden component, since clearing \(P(1)P(p)\) gives a bilinear polynomial of rank two, nonzero generically on \(P(p)=0\). The cleared equation differs from the determinant by a unit there. Pullback to the ordered \(u_i\) with \(\prod u_i=p\) and then to the \(A\)-cover is étale when the \(x_i\) are distinct and the chart denominators are units. For fixed \(p\), the root and sign choices are finite and exhaust the coefficient space on this open. The same finite correspondence deals with generic points of \(P(p)=0\).

Here are all exceptional-divisor checks.

* The divisors \(u_i=\pm u_j\), or \(u_i=0\), meet near the point \(u=0\) where the original Hessian is invertible. In the \(u\)-space the determinant divided by \(A^n\) is regular near zero and nonzero there. On the full torus this excludes components with \(z_i=1\). Simultaneously negating all \(z_j\) takes the opposite sign to this one, changing the sign parity character only if \(n\) is odd. The same invertibility applies for either parity since the second product vanishes to order \(n\) at zero. This excludes \(z_i=-1\).
* The values \(x_i=1\) cannot occur for finite nonzero \(z_i\) on this chart. For \(p=1\), choose all \(x_i=\zeta\) a primitive \(n\)-th root of unity with the signs of \(u_i\) giving the prescribed product. Conjugating by a diagonal sign matrix gives diagonal entries 2 and off-diagonal entries \(\zeta+\zeta^{-1}\). Neither eigenvalue vanishes. Indeed \(\zeta+\zeta^{-1}\ne2\), and it cannot equal \(-2/(n-1)\), a rational noninteger, since it is an algebraic integer. This test suffices because \(\prod u_i=1\) is irreducible before the finite \(A\)-cover, and vanishing is independent of the choice of \(A\).

It follows that the actual determinant divisor is reduced and its general point on every component has \(p\ne0,\pm1\), distinct \(x_i\), and nonzero diagonal factors. We need one more exclusion there. For **no** nonempty subset \(I\) does
\[
                   \prod_{i\in I} x_i=p^{|I|}                     \tag{1}
\]
hold identically. For the full set this would force \(p\) constant. Otherwise fix generic \(p\) and write \(r=|I|\). The two product constraints in ordered \(x\)-space prescribe group products \(p^r,p^{2-r}\). The resulting torus is irreducible. Its inverse images under finite sign choices all dominate it. We can test the determinant **after clearing** on this torus, allowing a specialization \(x_i=1\). Give one coordinate value 1, one value \(p\), with all others different from either. Indeed the larger group has at least four slots, enough to assign both values with room to keep its product and avoid all extra coincidences. Choose the smaller group generically with its product. If a singleton is forced to equal \(p\), use that slot for \(p\) instead. A singleton is never forced to equal 1 in the ranks at issue. The surviving mixed jet term is a nonzero multiple of \(P'(1)P'(p)\). This excludes (1) on any critical component.

### Recovering the inverse up to the indicated deck maps

Work over a general point of a branch divisor off the coordinate hyperplanes. The map is finite there by the nonproper analysis. At each ramified inverse, reducedness of the determinant gives ramification index two, since in characteristic zero the Jacobian order at a prime divisor of a finite map of smooth varieties is the index minus one. The critical locus maps separably to the target divisor. Thus the Hessian has corank one, and its kernel is the normal line to that divisor in the given constant coordinates.

Let \(v\) be a nonzero common normal. Put \(P_0=A\sum u_i v_i,\ Q_0=B\sum v_i/u_i\). The kernel equation gives
\[
 v_i=\frac{-P_0 u_i^2-Q_0}{(1-u_i^2)(A u_i-B/u_i)},\qquad
 P_0+Q_0=\sum c_i v_i.
\]
The latter sum cannot vanish. Otherwise \(Q_0=-P_0\), and \(P_0\ne0\) because all diagonal entries of the rank-two decomposition are nonzero. Substitution gives
\[
 1=\sum_i\frac{A u_i^2}{A u_i^2-B},\qquad
 -1=\sum_i\frac B{A u_i^2-B}.
\]
Subtraction would imply \(n=2\). Normalize the common normal by \(P_0+Q_0=1\). All the points \((c_i,v_i)\) now lie on the rational plane curve with parametrization
\[
 c=A u+B/u,\qquad
 v=\frac{-P_0u^2-(1-P_0)}{(1-u^2)(A u-B/u)}.                    \tag{2}
\]
Only three scalars \(A,B,P_0\) are involved.

Two ramified inverses in this fiber give the same curve. If the two irreducible curves differed, the intersection would be finite. All \(c_i\) would be algebraic over the field of their six combined parameters, impossible since the generic branch target has transcendence degree \(n-1>6\). The parameters and targets here are considered over the fixed ground field at a geometric generic point.

The normalization parameter in (2) is birational. Otherwise \(v\) is invariant under \(u\mapsto p/u\), the nontrivial symmetry of the degree-two function \(c\). But \(v\) has poles at \(u=\pm1\), and these are precisely its poles where \(c\) is unramified. The numerator there is \(-1\), and the other possible poles at \(u^2=p\) are over ramification of \(c\). The symmetry cannot preserve \(\{\pm1\}\) since \(p\ne\pm1\). Thus identification of the curves gives an automorphism between their normalized parameter lines. It preserves the pole pair \(\{0,\infty\}\) of \(c\) and the indicated pole pair of \(v\). It must be \(u'=\epsilon u\) or \(u'=\epsilon/u\) for one common sign \(\epsilon\). In the former case comparison of \(c\) gives \((A',B')=\epsilon(A,B)\). In the latter it gives \((A',B')=\epsilon(B,A)\).

This is initially a statement about rational functions. Even at exceptional parameter values on a plane curve there is no extra freedom in the actual inverse tuple. Indeed pull each \(u'_i\) back by the identified automorphism. Equality of \(c_i\) leaves only \(u_i\) or \(p/u_i\). For either proposed automorphism, taking squared products and using \(\prod (u'_i)^2=(p')^2\) shows that a switched subset would satisfy \((\prod_{i\in I}x_i)^2=p^{2|I|}\). More precisely, taking the **unsquared** product gives
\[
                 \prod_{i\in I}x_i=\epsilon^n p^{|I|}.
\]
When \(\epsilon^n=-1\) we must therefore exclude the negative version of (1) as well. The identical jet test works with prescribed products \(-p^r,-p^{2-r}\). Neither a singleton equal to 1 nor a new forced coincidence arises for generic \(p\). The full set again forces constant \(p\). Hence no switching occurs, and the product forces \(\epsilon^n=1\).

Finally inversion of the \(u_i\) replaces \(A^2\prod(1-u_i^2)\) by \((-1)^n\) times itself when \(A\) is replaced by \(\pm B\). In odd rank only the identity remains. In even rank the four possibilities are precisely \(D\). This proves uniqueness of the ramified orbit for every ordinary branch component in the stated range.

## Independent finite route in ranks five, six and seven

The six-parameter dimension argument ends at rank eight. At rank seven equality of dimensions alone gives no contradiction. In the lower ranks we instead show irreducibility of the entire critical divisor and isolate a fold orbit by exhausting the full degree at a lift of one source point. All data here use the prime 32003.

### Critical irreducibility

Use the spin lattice on the **simply connected** torus throughout this test. Write \(s\) for a sign vector with \(\prod s_i=1\), and
\[
 m_s=U^{-1}\prod_{s_i=1}z_i,\qquad
 J_0=\det\sum_s ss^t m_s .
\]
This differs by a nonzero scalar from the logarithmic Jacobian. Restrict along \(e_1+e_2\) by multiplying \(z_1,z_2,U\) by \(Y\). Each monomial has exponent \(-1,0,1\) in \(Y\). Those at either extreme lie in the linear hyperplane with first two coordinates equal. Thus in the Cauchy–Binet expansion of \(J_0\) the section exponents are between \(-(n-1)\) and \(n-1\).

The following starting points give irreducible sections \(Y^{n-1}J_0\) of degree \(2(n-1)\) with nonzero constant term, verified by the script below.

| \(n\) | \(z_1,\dots,z_n\) | \(U\) |
|---|---|---:|
| 5 | 31507, 6519, 17671, 28710, 6402 | 22212 |
| 6 | 23562, 6431, 12447, 15853, 7300, 17818 | 4526 |
| 7 | 8115, 13040, 12812, 30044, 28556, 16271, 6759 | 2641 |

For clarity, apply the [section argument](EXCEPTIONAL_GAUSS_WORK.md) as follows. The Weyl orbit gives all \(e_i\pm e_j\) up to sign. Their rank-one squares span the symmetric square, by taking differences to recover mixed terms and sums to recover diagonal pair sums. Thus two nonunit Laurent factors would both vary along at least one common direction, since otherwise the product of two nonzero exponent-difference forms would vanish on the orbit. Width is additive in products. Each tested section retains the maximum width, hence every factor would retain its width there. This contradicts irreducibility on that section. This proves irreducibility over the prime field. A smooth rational zero, given next, rules out conjugate geometric factors through that point, proving absolute irreducibility. In a hypothetical factorization in characteristic zero one could descend to a number field, rescale primitively at a place above the prime, and reduce. Products of primitive Laurent polynomials are primitive, and width preservation along the orbit keeps every nonunit nonconstant up to Laurent units. This is impossible. The argument excludes repeated factors as well.

### Actual fibers

Use target \(h=\sum s\,m_s=c/2\) in this calculation. The independent cubic test uses a nonzero kernel vector \(v\) of \(\sum ss^tm_s\) and checks \(\sum(s^tv)^3 m_s\ne0\). Rank \(n-1\) and this nonvanishing show that the kernel crosses the determinant transversely by the rank-one adjugate identity. The common factor two in logarithmic coordinates is invertible.

| \(n\) | Fold \(z_1,\ldots,z_n\) | \(U\) | Target \(h\) |
|---|---|---:|---|
| 5 | 22485, 13922, 27576, 24246, 12664 | 25892 | 12664, 19039, 16814, 19283, 5839 |
| 6 | 22415, 26678, 24896, 24081, 12229, 29399 | 18377 | 16746, 2177, 10298, 24941, 698, 8159 |
| 7 | 13647, 19336, 4945, 12939, 21331, 1584, 27596 | 30632 | 9385, 20869, 13227, 28082, 14163, 28515, 11103 |

Lift the **source** on the smooth determinant hypersurface and take its actual target. One may hold all but one lattice coordinate fixed at algebraic lifts and lift a simple root by Hensel. The nonzero rank minor, cubic and target coordinates remain nonzero. The result gives an ordinary fold in characteristic zero, and every translate by \(D\) is another fold. In rank six the translates are distinct since the chosen point has trivial stabilizer.

For each row a univariate list verifies enough **simple** inverses over residue extensions. The equations use the separate product expression
\[
 L=\tfrac12\left(\prod(1+z_i)+\prod(z_i-1)\right),\quad
 2z_i\partial_i L-L=U h_i,\qquad U^2=\prod z_i,\quad VU=1.
\]
The [shared verifier](tools/exceptional_inverse_witness.py) substitutes in every equation modulo a squarefree polynomial, verifies recovery of its parameter, and counts only roots avoiding the Jacobian zero set by a gcd. Thus the checks are lower bounds on the numbers of distinct smooth inverses, independent of the algorithm producing the lists. At the particular lifted target, every such point lifts uniquely. All these points and folds can be taken over algebraic numbers. On passing to \(\mathbb C\) the counts are as follows.

| \(n\) | Simple points lifted | Separate folds | Length used |
|---|---:|---:|---:|
| 5 | 146 | 1 | 148 |
| 6 | 528 | 4 | 536 |
| 7 | 1690 | 1 | 1692 |

The torus map is finite outside the coordinate hyperplanes and thus flat there by smoothness and equality of dimensions. Its degree is exactly the last column by the earlier rank formula. No further sheets can meet these germs. The folds map locally to a single smooth branch since they are translates under \(D\). There is thus exactly one ramified orbit on an analytic open of the branch image. Critical irreducibility proves the same at the generic branch value.

## From ordinary folds to all the half-spin groups

### Marked base

For all \(n\ge5\), let \(k=d/|D|\) be the number of \(D\)-orbits of inverses. These orbits form blocks, and choosing origins in them realizes the monodromy as a subgroup of \(W(D,k)\) since continuation commutes with \(D\). The action on all individual points is transitive by irreducibility. On blocks, meridians off the coordinate hyperplanes act either trivially or as transpositions by the one-orbit result. Let \(N\) be the normal subgroup of the block action generated by these transpositions. The action on its orbits factors through the fundamental group of the complement of just the coordinate hyperplanes. Indeed filling back the other divisors kills their meridians and conjugates, with smaller closed strata immaterial by transversality. The remaining fundamental group is abelian and generated by the coordinate meridians. Each of these fixes a sheet by the explicit escaping germ. Hence it fixes an \(N\)-orbit. In a transitive abelian permutation action an element fixing a point is trivial. All generators act trivially, so there is just one \(N\)-orbit. A transitive subgroup generated by transpositions is \(S_k\). In particular ordinary ramification really occurs. In odd rank this finishes the group calculation.

In even rank every meridian has total translation zero in \(D=C_2^2\). For any cycle of its block permutation, follow inertia until the block returns. The translation accumulated inside this block must vanish. Otherwise a nonidentity deck transformation carries an individual sheet into the same inertia cycle and preserves that cycle. On escaping cycles this was excluded above. An interior cycle has one limiting torus point, whose stabilizer is trivial for a general point of any target divisor, since fixed loci are finite or empty. Summing over cycles gives the assertion.

The ordinary lifted swaps fix every other block pointwise and exchange two blocks with opposite translations. Conjugation supplies one over every pair. Along a spanning tree choose origins successively making these swaps plain. Thus a pure \(S_k\) is present. General meridians and their conjugates generate the group. Each fixes a block **pointwise**, by the explicit escaping sheet for coordinate meridians and by the one-orbit fold for ordinary branch meridians. A fixed individual sheet suffices since the action commutes with \(D\). Cancel the pure permutation of such a generator. The remaining translation has a zero coordinate. Subtract the conjugate swapping that coordinate with another. This gives a pair difference for the entry in that other position. Permuting gives all such differences. The entries of the generating translations must generate \(D\), since otherwise the action on individual points would preserve cosets of a proper subgroup in the chosen coordinates, violating transitivity. Thus the entire sum-zero kernel occurs. Quotienting by the central involution \(\kappa\) gives the full analogous action for \(D/\langle\kappa\rangle\), since a sum-zero tuple lifts to one with sum zero by adjusting its last coordinate.

### Unmarked base

Only even rank needs a check. The quotient group still commutes with \(D\) and contains the marked group by base change along a free marking. Any enlargement would be detected by total translation. This homomorphism vanishes on the marked group, so factors through the Weyl action on markings. It is enough to test root reflections.

At the generic point of a reflection hyperplane there is no escape, and the torus map is étale over it. For the latter statement, the pullback of \(c_i-c_j=0\) is reduced. In the sign sum only opposite signs at these two positions survive. Up to a torus unit the equation factors as \(z_i-z_j\) times the complementary parity polynomial on the other coordinates, squarefree because it is multiaffine. This calculation in the vector torus persists under its étale Spin cover. The map is finite here, so generic separability on every component of the reduced pullback gives unramifiedness. The other root walls follow by Weyl transport.

Local quotient inertia is therefore given by the root reflection acting on the actual wall fiber. On two interchanged blocks the translations sum to zero by involutivity. At a fixed block it acts as a translation by some \(d_0\in D\). A nontrivial such translation would give a point fixed under the reflection composed with \(d_0\). For \(d_0=\kappa\) this is impossible as some untouched vector coordinate would have to equal its negative. For \(\tau\) or \(\kappa\tau\) the fixed locus, if nonempty, is a translate of the kernel of a torus homomorphism with tangent fixed space that of a **negative** reflection, of dimension one. This cannot dominate a wall of dimension \(n-1\). Hence total translation vanishes. The quotient and marked groups agree.

## Small orthogonal ranks

In \(D_3=A_3\), the half-spin representations are the defining \(SL_4\) module and its dual. Both are faithful of degree four and have \(S_4\) on both bases by the [type A trace theorem](SL_TRACE_POLYNOMIAL_MONODROMY.md).

In \(D_4\) triality carries either half-spin representation to the vector representation. In the vector frame \(c_i=z_i-z_i^{-1}\), so each of four independent quadratics admits the interchange \(z_i\mapsto-1/z_i\). On Spin lift it by \(U\mapsto \sqrt{-1}\,U/z_i\), leaving the other vector coordinates fixed. These commuting involutions and the central flip of \(U\) give all \(2^5\) sheets as deck transformations, since each vector point has two lifts. Thus the marked cover is regular with group \(C_2^5\), and its effective quotient has group \(C_2^4\).

On either regular cover forgetting the marking adjoins the Weyl action on its deck group. Indeed the action lies in the normalizer of the regular translations, contains all translations and induces every Weyl automorphism obtained by transport, since the free marked open is connected. The normalizer modulo the translations acts faithfully by automorphisms, giving the indicated semidirect product. Coordinate permutations permute the four interchanges. Inverting a vector coordinate conjugates its lifted interchange to its product with the central flip, as direct substitution in \(U\) shows. Thus the even signed Weyl group acts faithfully on the Spin deck group, and only permutations act effectively after quotienting by the center kernel. The unmarked groups are \(C_2^5\rtimes W(D_4)\) upstairs and \(C_2^4\rtimes S_4\) effectively.

## Checks and limits

The [independent audit](SPIN_MINUSCULE_AUDIT.md) rechecks these arguments, proves irreducibility of the ordinary half-spin branch in all ranks at least five, and determines its degree and the complete inertia cycles on coordinate walls.

The [low-rank checker](tools/check_spin_minuscule.py) verifies the finite input using the [stored parametrizations](tools/spin_minuscule_witnesses/). Run from this directory with assertions enabled.

~~~sh
sage -python tools/check_spin_minuscule.py
~~~

To regenerate the finite lists instead of replaying them, set the environment variable `MS` to an msolve executable and add `--regenerate`. The regenerated lists are checked in memory and the stored files remain unchanged.

The dimension proof is independent of these finite lists and applies to every \(n\ge8\). The lists are only used below that threshold. The parity argument applies broadly to self-dual irreducibles with nontrivial central character. The exact groups require further information on how many folds share a target and how escape acts. In particular the calculations do not imply that every such representation attains the parity bound, as triality in rank four already shows.
