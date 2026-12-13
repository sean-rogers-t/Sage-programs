# Stable type A monodromy for arbitrary pairs of partitions

## The classification

Take **any** two nonempty partitions \(\lambda,\mu\), and put
\[
 h=\lambda_1+\ell(\lambda)-1,\qquad
 l=\mu_1+\ell(\mu)-1,\qquad
 L=h+l,\qquad k=|\lambda|-|\mu| .
\]
For \(n\ge4L+4\), use the irreducible representation of \(SL_n(\mathbb C)\) with dominant weight represented by
\[
 (\lambda_1,\ldots,\lambda_{\ell(\lambda)},0,\ldots,0,
             -\mu_{\ell(\mu)},\ldots,-\mu_1).
\]
It has kernel \(\mu_d\) with \(d=\gcd(n,k)\), including \(d=n\) for \(k=0\). Equivalently its weights generate the character lattice of the effective torus \(T_{\rm eff}=T/\mu_d\), where \(T\) is the determinant-one torus. Indeed their differences generate the root lattice since some root acts nontrivially and all roots are conjugate, and the scalar character is the \(k\)-th power.

**Theorem (project deduction).** Let \(M\) be the geometric degree of the Springer–Cayley map on the effective torus. Its geometric inverse group is \(S_M\). On all \(dM\) simply connected inverse points the group is
\[
 \left\{(c,\sigma)\in(\mathbb Z/d)^M\rtimes S_M:
                         \sum_i c_i\in B\right\},
\]
where \(B\) is the [norm subgroup](GENERAL_ROTATION_FORMULA.md). These groups hold on the ordered Cartan, the simultaneous Weyl quotient and the Lie base. Each nonconical divisorial branch has exactly one simple effective fold above its general value. There is exactly one nonconical irreducible branch component.

Together with the [one-sided theorem](A_STABLE_SCHUR_MONODROMY.md), this treats every fixed pair, allowing an empty side, eventually as \(n\) increases. It includes equal sizes, different sizes and self-dual characters. It does not settle all type A representations at a fixed rank. Nor does it give closed formulas for every degree and norm subgroup. These remain specified by finite algebra. We make no claim of publication priority.

We use [Kostant–Michor](https://arxiv.org/abs/math/0109066), the [torus weight formula](https://arxiv.org/abs/1701.01538), the classical skew Schur expansion for rational \(GL_n\) characters (see [Koike](https://doi.org/10.1016/0001-8708(89)90004-2) and [Albion](https://alco.centre-mersenne.org/item/10.5802/alco.320.pdf)), standard characteristic-zero geometric arguments, and the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). The derivative test extends the [mixed hook argument](A_MIXED_HOOK_MONODROMY.md), using the idea of normalizing a kernel transversely from the [signed argument](SIGNED_ONE_INTERIOR_BOX.md).

## Character polynomials and two generic facts

Use independent moments \(p_j\), \(j\in J=\{-l,\ldots,-1,1,\ldots,h\}\). They specialize to \(\sum_i x_i^j\) in determinant-one torus coordinates \(x_i\). The character is the following polynomial in positive and negative power sums, denoted by \(+\) and \(-\) in the Schur arguments,
\[
 S=S_{\lambda,\mu}
  =\sum_\tau (-1)^{|\tau|}s_{\lambda/\tau}(+)s_{\mu/\tau'}(-).
\]
Here \(\tau'\) is the transpose. The size bound puts us well inside the specialization range \(n\ge\ell(\lambda)+\ell(\mu)\). This notation also allows an empty diagram on either side. Its signed weighted degree, giving \(p_j\) weight \(j\), is \(k\). In ordinary total degree in the moments it has exactly one highest term, a nonzero multiple of
\[
                 p_1^{|\lambda|}p_{-1}^{|\mu|}.
\]
Indeed the empty contraction has that term by the Frobenius formula, while every other contraction lowers the sum of the two sizes. In particular the partials in the two first powers are generically nonzero.

For a nonempty partition \(\lambda\), let \(\bar\lambda\) be the result of deleting its first row and column. The character is linear in \(p_h\), with
\[
             S_h=\partial S/\partial p_h
                  =(-1)^{\ell(\lambda)-1} S_{\bar\lambda,\mu}/h .
\]
To check this apply Jacobi–Trudi to each skew term. Only the upper right entry can contain \(p_h\), and only when the last part of the inner diagram in that determinant is zero. Its coefficient there is \(1/h\) by the complete generating function. Removing that row and column leaves the skew determinant for \(\bar\lambda/\tau\), zero unless the inner diagram fits. The negative extreme behaves symmetrically.

Write
\[
 P(X)=\sum_{j\in J} j S_j X^j,\qquad T_0(X)=XP'(X).
\]
The subscript distinguishes this polynomial from the torus. We need two facts.

1. The two extreme coefficients of \(P\) are squarefree polynomials in the moments, allowing nonzero constants. Indeed every nonzero \(S_{\lambda,\mu}\) is squarefree by induction from the empty character. A repeated nonconstant factor would be independent of the extreme variable of a nonempty side by linearity, so its square would divide the smaller coefficient just computed.
2. At general moments \(T_0\) has full extreme exponents and all its torus roots are simple. For the simplicity assertion induct also allowing pure diagrams. A repeated torus root generically would give a repeated factor in the Laurent polynomial ring over the rational moment field. By Gauss's lemma and characteristic zero we may test repeated factors involving \(X\) in the joint polynomial ring with \(X\) inverted. By linearity such a factor is independent of the chosen extreme moment. Its square therefore divides the corresponding coefficient of \(T_0\), which is the smaller diagram pair's polynomial up to scalar. This contradicts induction whenever that smaller character is nonconstant. The base remaining is a pure hook (possibly a row or column). For a pure positive hook the polynomial \(P\) has fixed leading term of degree \(h\) and **general** coefficients in degrees \(1,\ldots,m\) below it, with all other coefficients zero. Here \(m\) is the larger of its arm and leg lengths. This is the elementary two-factor calculation in the [hook proof](A_HOOK_MONODROMY.md), also explained for rows and columns in the [mixed hook proof](A_MIXED_HOOK_MONODROMY.md). Using only a nonzero linear coefficient below the leading term verifies generic simplicity. The single box and reciprocal cases are immediate.

The moments are genuinely independent on our distinct-coordinate open. For the monic coordinate polynomial \(g=\prod_i(X-x_i)\) with constant \((-1)^n\), the positive moments fix its first \(h\) coefficients after the leading one and the negative moments its first \(l\) after the constant. These triangular equivalences use Newton identities for \(g\) and its reciprocal. The coefficient blocks are disjoint. The remaining coefficients vary freely, and ordering distinct roots is étale.

## A fixed-moment derivative

Up to an invertible target scalar the map on the torus is
\[
 F=\Pi(P(x_i))_i,\qquad \Pi=\text{subtraction of the average}.
\]
Before centering, its log Hessian is
\[
 H=\operatorname{diag}(T_0(x_i))+V C V^t,\qquad
 V_{ij}=x_i^j,\qquad C_{ij}=ij S_{ij}
\]
with moment indices for \(C\). The restriction to sum-zero logarithmic directions gives the symmetric differential on our torus.

Take a general point of a ramification divisor above a nonconical branch divisor. There is no escape above a general such value by the [logarithmic residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). One can work in a finite neighborhood, since the graph closure becomes proper away from boundary images and positive-dimensional fibers cannot persist over a divisor by dimension. The map of the ramification divisor onto the branch is generically separable. Consequently the restricted Hessian there has corank one, its kernel \(v\) spans the target conormal, and \(v\) is transverse to the *reduced* ramification divisor. None of this uses the order of the determinant. The target entries are distinct by nonconicality, so the \(x_i\) are distinct.

Put \(\sigma=V^t v\). Moment variation along the logarithmic vector \(v\) is \(\dot p_j=j\sigma_j\). For the resulting coefficient variation \(\dot P\), the kernel equations become
\[
 v_i T_0(x_i)=A(x_i),\quad A=K-\dot P
 =K-\sum_{j\in J}(C\sigma)_j X^j,\qquad
 nK=k\sum_i v_i F_i.                                 \tag{1}
\]
Here \(K\) is the common value of \(Hv\), and the last equation comes from differentiating \(\sum P(x_i)=kS\). In particular \(K\) may vanish for all points. The argument permits this possibility.

Call a divisor vertical when its moments are nongeneral. Such a divisor fills a general moment fiber up to ordering over a moment hypersurface \(D\), by the free coefficient chart. Thus no coordinate is a root of \(T_0\) there, since \(T_0\equiv0\) would force zero target. At general moments at most one coordinate can be a root of \(T_0\) on a divisor, by independent evaluation conditions. If one is pinned there, the other coordinates are again general subject to these constraints.

Hold the moments and any pinned coordinate fixed. Direct differentiation with the initial kernel held fixed gives
\[
 v^t(\delta H)v
   =-\delta_{\rm roots}\sum_{\rm unpinned\ i} Z(x_i),
             \qquad Z=A^2/T_0 .                        \tag{2}
\]
Indeed the derivative of each summand in the Hessian contraction is
\((v_i^2 T_0'(x_i)-2v_i A'(x_i))\delta x_i\), using both occurrences of \(V\). Substitute (1) on the moving roots, freezing \(A,T_0\) in the root-sum derivative. At corank one (2) measures the derivative of the restricted determinant up to a nonzero factor. In particular it must vanish on all these variations for a vertical or pinned divisor.

**Test.** If it vanishes on all such variations, then \(Z\) is Laurent with exponents confined to \([-l,h]\). To see this, reuse \(g\) for the monic polynomial on the unpinned roots. The polynomial part of \(Z\) has degree at most \(2h+l\), and a denominator is \(X^l(X^lT_0)\). The sum over roots of the proper fraction part is minus its residue sum after multiplication by \(g'/g\,dX\) at the finite poles. There is no contribution at infinity for this part. The roots of \(g\) avoid all poles.

Prescribe the positive moments through order \(2h+l\) on those roots. The first \(h\) are fixed and the higher ones may vary. At each denominator root of multiplicity \(s\), prescribe the nonzero value of \(g\) and the jet of \(g'/g\) through order \(s-1\). These are equivalent to ordinary jets through order \(s\). At zero the value of \(g\) and first \(l\) log-derivative coefficients are fixed, accounting for the product and negative moments. Hermite interpolation makes all the other data independent. Indeed the jet lengths sum to at most \(h+2l+L+1\), since the degree bound for the denominator is \(h+2l\) and its number of distinct roots is at most \(L+1\). The number of available low coefficients including the constant is at least \(n-1-(2h+l)\), which suffices. Varying these jets detects every finite nonzero principal part and any pole beyond order \(l\) at zero. Varying the higher moments detects every polynomial term beyond degree \(h\). This proves the test.

At general moments the test forces \(A\) proportional to \(T_0\). Indeed \(T_0\) has \(L\) simple torus roots and \(A\) must vanish at all of them. The constant \(K\) would then be zero and \(A/T_0\) would be constant. With no pinned coordinate this is impossible since \(v\ne0\) and \(\sum v_i=0\). Thus in the unpinned general-moment case (2) proves simple determinant order.

We address the possible pinned case and vertical divisors next.

## The line in moment space

For \(r\ne0\), write \(U(r)=(r^j)_{j\in J}\) and \(W(r)=(jr^j)_{j\in J}\). In vector identities below identify Laurent polynomials of zero constant coefficient with their coefficient columns. Signed homogeneity gives
\[
                       Cp=kP-T_0.                         \tag{3}
\]

Here is the decisive obstruction. Suppose on an open moment set, or on a smooth open hypersurface, \(r\) is a locally analytic choice of a torus root of \(T_0\) of locally constant multiplicity. The following two properties cannot hold together throughout this open:
\[
 W(r)\text{ is tangent to the moment set},\qquad
 C U(r)=kP/n.                                            \tag{4}
\]
Indeed take a local integral curve of the indicated tangent vector field. Differentiating the coefficients gives \(dP/dt=CU(r)=kP/n\), hence \(dT_0/dt=kT_0/n\). The polynomial \(T_0\) stays a scalar multiple of itself, so its continuously selected root \(r\) stays fixed. The integral curve must therefore be the line \(p+tW(r)\). If \(k\ne0\), the nonzero \(P\) would depend exponentially on \(t\), impossible for polynomial coefficients. If \(k=0\), \(P\) would be constant. But its coefficient \(S_1\) is nonconstant on every such line, by the unique highest ordinary term computed above. Both \(W_1=r\) and \(W_{-1}=-1/r\) are nonzero and \(|\lambda|+|\mu|-1\ge1\). This proves the obstruction.

For a pinned divisor over general moments, say \(x_i=r\), the test gave \(A=cT_0\) with \(c\ne0\). The kernel entries are \(c\) off the pinned coordinate, and \(-(n-1)c\) there. Hence \(\sigma=c(p-nU(r))\). Substitution into (1) using (3) gives the second property in (4). The first is automatic on the full open moment space. This excludes pinned divisors, including when \(k=0\).

For a vertical divisor, suppose first that either extreme coefficient of \(T_0\) vanishes identically along \(D\). The corresponding extreme coefficient of \(A\) must vanish by the exponent bound for \(A^2/T_0\). By (1) the moment derivative of the vanishing extreme coefficient of \(P\) is zero along \(v\). But that coefficient has a simple zero along \(D\) by squarefreeness. The moment map is a submersion in our coefficient chart. Thus \(v\) would be tangent to the reduced ramification divisor, contrary to transversality. This excludes both endpoint losses.

We can now assume both extremes present on \(D\). The test implies \(T_0\) has a repeated torus root, since otherwise \(A/T_0\) would be constant and all \(v_i\) equal. Thus \(D\) is a component of the proper discriminant locus of \(X^lT_0\). This locus is invariant under \(p_j\mapsto t^j p_j\), since \(T_0\) then transforms by scaling \(X\) and multiplying by a common power. The action is connected. Consequently the weighted radial field \((j p_j)_j\) is tangent to \(D\).

Normalize \(v\) so that the derivative of a fixed local defining equation of \(D\) along \(\dot p=(j\sigma_j)_j\) is one. This is possible by the same transversality. We claim that at fixed general \(p\in D\) the rational function \(A/T_0\) now varies only by an additive constant. Compare two such kernels, writing \(E\) for the difference of their \(A\)'s. Their difference of moment velocities is tangent to \(D\), and differentiates \(T_0\) to \(-X E'\). On a smooth open where the root multiplicities are constant, a tangent derivative vanishes to order at least \(s-1\) at a root of multiplicity \(s\). Also \(E\) vanishes there by the test on both kernels. Therefore \(E\) vanishes to order at least \(s\). Applying this to all roots and using the full extreme exponents shows \(E\) is a scalar multiple of \(T_0\), as claimed.

Thus for fixed \(p\) write \(A/T_0=R_0+c\), with \(R_0\) independent of the configuration. This function has a finite nonzero pole \(r\), since both ends are regular and a constant kernel is impossible. At this pole use the highest log-derivative jet entering the sum of \(R_0\) over the roots. Vary that jet only, scaling the variation so that this sum has derivative one. For each \(j\in J\) the derivative of the root sum of \(X^j R_0\) is then \(r^j\), by the top principal part at \(r\). The required variations are available by the preceding interpolation check. The product and moments are fixed, and any sufficiently small such variation remains on the vertical divisor near its general point. Since \(v_i=R_0(x_i)+c\) and \(\sum v_i=0\), this gives
\[
 \delta c=-1/n,\quad \delta\sigma=U(r)-p/n,\quad
 \delta A=-T_0/n,\quad \delta K=0 .
\]
In particular (1) and (3) give \(CU(r)=kP/n\). By normalization the derivative of the chosen equation for \(D\) on the difference of moment velocities vanishes. Hence \(W(r)-(j p_j)_j/n\) is tangent to \(D\), and so is \(W(r)\).

These identities apply on a smooth open of \(D\) with \(r\) chosen analytically. Indeed one can choose a local section of the free coefficient chart, label the roots of \(T_0\) on their constant-multiplicity stratum, and shrink to keep a selected nonzero principal part nonzero. We have obtained precisely the two impossible properties (4). This rules out every contributing vertical divisor.

In summary the general point of every nonconical branch comes from general moments, no pinned coordinates and simple determinant order. The latter gives ordinary folds by separability and finiteness near such a value.

## Matching the inverse points

**Generic critical values of \(P\) are distinct on the ratio parameter torus.** Here \(P\) is a one-variable Laurent polynomial at general moments. To see this, suppose distinct critical points \(r,s\) with \(P(r)=P(s)\) persist over general moments. Label them analytically on an open set. Differentiate the equality with respect to all moments. Stationarity removes the derivatives of \(r,s\), giving
\[
                        C(U(r)-U(s))=0.
\]
Indeed its \(j\)-th coordinate is \(j\) times the derivative difference. Flow locally in direction \(W(r)-W(s)\). The coefficients of \(P\) stay fixed by this identity. Hence its critical points \(r,s\) stay fixed and we again have a straight line in moment space. Both first-coordinate increments \(r-s\) and \(-1/r+1/s\) are nonzero. The highest ordinary term makes \(S_1\) nonconstant on this line, a contradiction.

At general moments \(R=A/T_0\) is nonconstant, since otherwise \(v\) would be constant, and regular at both ends. The rational curve
\[
                         X\longmapsto(P(X),R(X))
\]
is parametrized birationally. Take any pole \(r\) of \(R\). It is simple by the generic simplicity of \(T_0\), and is a torus critical point of \(P\). Its image on the smooth projective normalization has no other parameter above it. Any other preimage would also be a pole of \(R\), giving another critical point with the same \(P\)-value. The simple pole gives local degree one there. Hence the parametrization has degree one.

Every individual coordinate \(x_i\) is transcendental over the moments and the projectively normalized \(A\) at a general point of the relevant ramification divisor. To see this, vary the monic coordinate polynomial \(g\) by a multiple of
\[
                      X^{l+1}(X^l T_0)^2.
\]
This preserves the leading and low coefficients fixing the moments and product. The degree fits by the rank bound. The sums of \(X^j R\) over the roots for \(-l\le j\le h\) are unchanged. Their polynomial parts use only the prescribed positive moments, their poles at zero at most the negative ones, and their jets at the nonzero roots of \(T_0\) are preserved. Thus with the original \(A\), using \(v_i=R(x_i)\) at the varying roots preserves (1) and the sum-zero constraint. Every coordinate moves since the polynomial perturbation is nonzero at that simple root. Locally at a general point we remain on the same determinant component, proving the assertion.

Compare two ramified inverses over a general nonconical branch value. Choose a common conormal \(v\) by (1), normalizing one nonzero coefficient of the first \(A\) to be one. All pairs \((P(x_i),v_i)\) then lie on both rational curves, with the second translated in the first output to account for the differing coordinate averages. The common \(K\) in (1) is determined by the first \(A\). Therefore the two moment and coefficient sets plus the translation cost at most
\[
                       2L+2L+1
\]
parameters. This includes the relative scale of the second normal. If the curves differ, their finite intersections are algebraic over that field, contradicting the target dimension \(n-2>4L+1\) after subtracting the average.

Equality gives a Möbius parameter change preserving the pole set \(\{0,\infty\}\). The change is \(X\mapsto zX\) or \(X\mapsto z/X\), with zero translation since \(P\) has zero constant term. All coordinates match this change by individual transcendence: exceptional inverse parameters for either birational curve form a finite set defined algebraically over its own coefficients, unaffected by translating the image or scaling its second output. The product constraint gives \(z^n=1\), so \(z\) is constant on taking an irreducible comparison component.

In the scaling case homogeneity gives \(z^k=1\) as well. The effective points coincide. The inversion case cannot occur. Indeed it would give equality of the original target with the negative of the dual target times \(z^k\). The parameters are general, and inversion interchanges the positive and negative moments (the pole orders must agree in this case). Equality of the first rational functions therefore gives the polynomial identity
\(P_{\lambda,\mu}=-z^k P_{\mu,\lambda}\).
Coefficient comparison shows that the two characters differ after this scalar by a constant. On the actual \(SL_n\) torus this contradicts linear independence of irreducible characters including the trivial one, unless the pair is self-dual and the scalar one. But self-duality here requires \(\lambda=\mu\) by the long zero interval of the dominant weight, so \(k=0\) and the scalar is minus one.

This proves the single effective fold assertion. As in the [one-sided result](A_STABLE_SCHUR_MONODROMY.md), the identity section makes nonconical meridians transitive even on connected lifts. A nontrivial lift therefore supplies nonconical branch already downstairs, since there is no nonconical escape and the isogeny is étale. Supported swaps give \(S_M\), and matched swaps upstairs give every sum-zero shift. The norm test and [Weyl return lemma](A_HOOK_MONODROMY.md) give the precise group on all bases. Explicitly, take the generic inverse algebra with relations \(\prod x_i=1\) and the prescribed \(n-1\) differences of \(P(x_i)\), evaluating moments on the same coordinates. Its dimension is \(dM\). On the effective invariant part compute norms of a character basis. Their valuation vectors along irreducible target hypersurfaces give cocharacters whose classes modulo the determinant-one cocharacter lattice generate \(B\). Conjugation over regular semisimple Lie targets preserves the quotient group by the geometrically integral generic orbit.

## Irreducibility of the nonconical component

**The roots of \(T_0\) form one orbit over the rational moment field.** Give \(p_j\) positive weight \(|j|\), and give \(X\) weight zero. For \(f=s_\lambda(+)\), \(g=s_\mu(-)\), the highest part of \(T_0\) is
\[
                  X f_1 g + X^{-1} f g_{-1}.
\]
Indeed nonempty contractions drop weight by at least two before differentiation. Both pure Schur functions are squarefree by the earlier induction. Each is coprime to its indicated first partial. A common factor of a squarefree polynomial and its derivative would be independent of that variable, impossible since the leading coefficient in that variable is a nonzero constant. The moment alphabets are disjoint. Thus the binomial is primitive over the polynomial moment ring, and its coefficient ratio up to sign is not a square in the fraction field (take any irreducible factor of \(f\)). It is irreducible as a Laurent polynomial by the quadratic test and Gauss's lemma. Consequently the full \(T_0\) is irreducible as well. If the top part of a factor were a unit it would have weight zero and the factor itself would have to be that unit, since all moment weights are positive. Another application of Gauss's lemma proves the orbit assertion.

Use general moments and the full monic coordinate polynomial, denoted again by \(g\). All \(T_0(x_i)\) are nonzero. On the unpinned locus introduce the \(L\) independent log-derivative values \(g'(r)/g(r)\) at torus roots \(r\) of \(T_0\). These and additional free data give rational coordinates on the unordered coefficient fiber. For clarity this also works over the unsplit moment field. Use remainders of \(g,g'/g\) in the étale algebra modulo \(X^lT_0\), with the first remainder invertible. They prescribe \(g,g'\) there, thus \(g\) modulo \((X^l T_0)^2\). Together with the fixed low terms at zero and the fixed top coefficients, ordinary interpolation leaves affine parameters. Over a splitting field the second remainder splits as the indicated \(L\) values.

As in the [one-sided argument](A_STABLE_SCHUR_MONODROMY.md), eliminate the invertible diagonal block from the linear kernel equations. Explicitly the smaller matrix has variables \(K,\sigma\), and equations
\[
 \sum_i A(x_i)/T_0(x_i)=0,\qquad
 \sigma_j=\sum_i x_i^j A(x_i)/T_0(x_i)\quad(j\in J).
\]
Its determinant measures the restricted Hessian up to a unit by the same two Schur eliminations. The polynomial parts and zero-pole contributions in these sums are fixed by the moments, since numerator products have exponents in \([-2l,2h]\) and \(T_0\) has full extremes. The remaining terms come from the \(L\) log-derivative values. Each changes the matrix by a rank-one term up to a scalar, since the residue depends on the unknowns solely through \(A(r)\). Thus its determinant is affine separately in every one of the split variables. It is nonconstant, by existence of a nonconical component over general moments and the nonzero derivative (2) there.

Any nonconstant factor over the moment field in the unsplit log-derivative coordinates, when expressed in split coordinates, depends on at least one and hence **every** split variable by the orbit assertion. Separate degrees at most one therefore allow just one nonconstant factor. This proves irreducibility over the moment field, without asserting absolute irreducibility over fixed moments. Extra free parameters, nonvanishing and distinct-root opens do not split this irreducible unordered family. The original divisors all dominate the moments, so they occur here.

Finally ordering the roots of \(g\) preserves irreducibility. Use the [two-parameter ordering argument](A_STABLE_SCHUR_MONODROMY.md) with a squarefree admissible \(g_0\) and the variations
\[
 g_0+X^{l+1}(X^lT_0)^2(c+eX).
\]
These preserve all needed coefficients and jets and fit the degree bound. Explicitly two distinct roots recover \(c,e\) uniquely, giving double transitivity on this pencil. At a double root the line \(c+eX\) is tangent to \(-g_0/(X^{l+1}(X^lT_0)^2)\). Its second derivative is generically nonzero, and the derivative of the tangent-line parameters recovers that contact point, giving a unique ordinary tangency and a transposition. This proves full symmetric ordering monodromy. Even over one fixed complex moment specialization and one component of its fiber, such a pencil inside the unordered family suffices. A disconnected ordering cover on a smooth dense open would restrict disconnectedly to the pencil open through a general member, since every finite étale component surjects. Hence there is just one nonconical critical divisor and one nonconical branch component.

This classification does not claim that every conical meridian is simple or that the full group map is finite.

## Internal checks

Run the [mixed-character audit](tools/audit_mixed_schur.py) from this directory.

~~~sh
sage -python tools/audit_mixed_schur.py
~~~

It builds the moment polynomial by skew determinants and finds simple sectional determinant roots modulo \(65537\). It compares the resulting gradients and Hessians with those obtained by differentiating the ordinary Weyl bialternant directly, using its full positive and negative exponent lists. These calculations agree. The kernel cubic and radial pairing are nonzero, so simplicity also gives characteristic-zero witnesses lifting these checks. A univariate resultant independently verifies distinct finite torus critical values for \(P\), and the root velocities test the moment-preserving deformation.

| \(n\) | \(\lambda\) | \(\mu\) | Kernel cubic | \(K\) in the test normalization |
|---|---|---|---:|---:|
| 16 | \(2\) | \(1\) | 16477 | 54507 |
| 20 | \(2\) | \(2\) | 14820 | 0 |
| 28 | \(2,1\) | \(3\) | 35379 | 0 |
| 24 | \(2,2\) | \(2\) | 50609 | 24321 |
| 28 | \(2,2\) | \(2,2\) | 28997 | 0 |

All checks passed. They test identities at ordinary folds, including cases with \(K=0\). The exclusion of vertical divisors and the transitivity and transfer conclusions use the proofs above.

## Alternative recovery argument by separating the two scales

The following internal argument gives another route to birationality. If \(P\) is indecomposable, Lüroth's theorem implies that failure of birationality would force \(R\) to be rational in \(P\). But \(R\) has a pole at a nonzero finite point. There its pole order is at most \(e-1\) if \(P\) has local index \(e\), since \(T_0=XP'\). A pullback pole would have order at least \(e\). We give a separate proof of the required indecomposability below.

We prove this geometrically, over an algebraic closure of the rational moment field. The point of using two independent sets of moments is that a forced common nonzero critical value will be impossible.

**Pure-diagram lemma.** For a nonempty partition \(\nu\), form \(f=s_\nu\) in independent positive moments and its polynomial \(P_f=\sum j f_j X^j\). The normalized polynomial \(P_f/f\) has **no nonzero constant critical value** at general moments. Here a constant means an element of \(\mathbb C\) independent of the parameters. We refer to finite critical points.

To prove this let \(q\) be the largest hook length. Vary \(p_q=t\) with the lower moments general. Write \(f=f_0+t g\) with \(g\) proportional to the Schur function of the smaller diagram. Then
\[
       P_f=P_0+t P_g ,
\]
where \(P_0\) has degree \(q\) and leading coefficient \(qg\ne0\). This accounts for the \(q\)-th term in the power-sum derivative. If \(g\) is constant then \(P_g=0\), and the finitely many critical values divided by \(f\) cannot give a nonzero constant as \(t\) varies. Otherwise put \(q'=\deg P_g\), with \(0<q'<q\). If a nonzero constant critical value occurred identically, follow a critical point as \(t\to\infty\), passing to algebraic series if necessary. A bounded limit gives the same constant critical value for \(P_g/g\), excluded inductively. An unbounded critical point must have leading order \(X\sim c t^{1/(q-q')}\), \(c\ne0\), by balancing the two highest derivative terms. If the respective leading coefficients are \(A,B\), then \(q A c^q+q'B c^{q'}=0\). Hence \(A c^q+B c^{q'}\ne0\). Division by \(f\) leaves growth of order \(t^{q'/(q-q')}\), again impossible. This proves the lemma.

**Laurent decomposition test.** Suppose \(P\) has a nontrivial rational decomposition \(H\circ D\), both degrees greater than one. If \(H\) has two poles, \(D\) is totally ramified over each since \(P\) has just two poles. After changing the intermediate coordinate \(D\) would then be a power of \(X\) up to scalar. This contradicts the nonzero coefficient of \(X\). More than two poles are impossible. Thus we may take \(H\) polynomial of degree \(e>1\) and \(D\) Laurent with poles of orders \(h/e,l/e\).

Scale both sets of moments **outward**, replacing \(p_j\) by \(t^{|j|}p_j\). Write \(S_t,P_t\) for the resulting expressions and let \(f=s_\lambda(+),\,g=s_\mu(-)\) in the original independent moments. Treat \(g\) as a pure positive polynomial in the second alphabet for \(P_g\). Since \(S_t\) has leading term \(t^{|\lambda|+|\mu|}fg\), we have coefficientwise limits as \(t\to\infty\),
\[
 \frac{P_t(tX)}{S_t}\ \longrightarrow\ P_f(X)/f,\qquad
 \frac{P_t(1/(tX))}{S_t}\ \longrightarrow\ -P_g(X)/g .          \tag{5}
\]
Indeed each contraction other than the empty one costs at least two powers of \(t\), and in each chart the terms from the other end also tend to zero.

A generic decomposition would persist in this scaled field. Work in algebraic Puiseux series in \(1/t\) over the algebraic closure of the original moment field, interpreting bounded coefficients by nonnegative valuation. Normalize by affine change of intermediate variable so that
\[
 P_t(X)/S_t=H_t(D_t(X))
\]
has \(H_t\) monic of degree \(e\) with degree-\((e-1)\) coefficient zero. We show both polynomials in (5) inherit one common polynomial outer factor of degree \(e\). This needs control of the intermediate coefficients, since degrees can drop under specialization.

In the first chart \(D_t(tX)\) has a pole of order \(h/e\) at infinity. Its nonnegative powers, including the constant, are precisely the corresponding part of a formal \(e\)-th root of \(P_t(tX)/S_t\) there. Indeed the absent next coefficient of \(H_t\) makes the difference of the chosen root and \(D_t(tX)\) of order \(O(1/D_t(tX))\) at infinity. By (5) the leading Laurent coefficient has nonzero limit and all coefficients are bounded, so the formal root coefficients under consideration are bounded with nonzero leading limit. The second chart gives the same control for nonnegative powers of \(D_t(1/(tX))\). Consequently the negative terms in either chart vanish in the limit, since a degree \(j>0\) coefficient from the other chart acquires the additional factor \(t^{-2j}\). Both limits \(D_+,D_-\) are nonconstant polynomials with the same constant \(c\). Finally the coefficients of \(H_t\) are bounded as well. Evaluate at \(e+1\) nonzero fixed arguments in the first chart with distinct \(D_+\) values and interpolate using the invertible limiting Vandermonde. The limit \(H_0\) remains monic of degree \(e\). We have proved
\[
             P_f/f=H_0(D_+),\qquad -P_g/g=H_0(D_-).
\]

Both pure polynomials vanish simply at zero by their nonzero first coefficients. Hence \(H_0(c)=0,\ H_0'(c)\ne0\). A polynomial of degree \(e>1\) with a simple zero has a nonzero finite critical value. Otherwise every derivative zero would be a root, but the contributions there sum to \(e-\#\{\text{distinct roots}\}<e-1\). Any such nonzero critical value is a critical value of **both** compositions, by surjectivity of the nonconstant polynomial inner factors. This contradicts the pure-diagram lemma. Indeed a common value lies in the intersection of the algebraic closures of the two independent moment fields over \(\mathbb C\), which is \(\mathbb C\) by algebraic independence. For instance a common transcendental element would lower the bound on the transcendence degree of their compositum by at least one. This proves indecomposability.
