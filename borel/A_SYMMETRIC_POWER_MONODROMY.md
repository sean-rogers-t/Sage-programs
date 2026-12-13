# Symmetric powers of the defining representation in type A

Let \(G=SL_n(\mathbb C)\), \(n\ge4\), and let \(\rho=\operatorname{Sym}^k\mathbb C^n\) for **any** \(k\ge1\), or its dual. Set \(d=\gcd(n,k)\), \(r=n/d,\ a=k/d\). The effective torus divides the determinant-one torus \(T\) by \(\mu_d\). A final section treats \(n=3\), with the same groups and degrees and no branch irreducibility claim. Throughout, degrees and monodromy are geometric over \(\mathbb C\).

**Theorem (project deduction).** The torus map is finite flat with effective degree \(m=r k^{n-1}\) and simply connected degree \(dm\). On the ordered Cartan its reduced branch is irreducible of ordinary projective degree \((n-1)m\). There is a single simple fold on the effective torus over a general branch point. The effective inverse group is \(S_m\). On the individual simply connected inverse points the group is
\[
 \ker\left((\mathbb Z/d)^m\xrightarrow{\sum}\mathbb Z/d\right)\rtimes S_m.
\]
These permutation groups persist on the simultaneous Weyl quotient and the Lie base. Dualizing amounts to inverting the source and negating the target.

The starting inputs are the [trace construction](https://arxiv.org/abs/math/0109066), [torus formula](https://arxiv.org/abs/1701.01538), standard projective toric geometry and elementary branched-cover theory. This note gives an argument for the classification. No claim of publication priority is intended. The case \(k=1\) was proved in the [exterior-power note](A_EXTERIOR_GLOBAL.md), so suppose \(k\ge2\).

## Finite maps of a simplex

Let \(h_j(x_1,\ldots,x_q)\) denote the complete homogeneous symmetric function, the sum of all monomials of degree \(j\). Write \(D_i=x_i\partial_i,\ G_i=D_i h_k,\ H_{ij}=D_jG_i\) and use \(\Pi\) for subtraction of the coordinate average. The desired map for \(q=n\) is \(M=\Pi G\) on \(T\), up to an invertible scalar from the trace form. Its weights generate the lattice between root and weight lattices of index \(r\) over the root lattice, by taking differences and using the common central character.

The elementary identities
\[
 \partial_i h_k=h_{k-1}+x_i\partial_i h_{k-1},\qquad
 \sum_i\partial_i h_k=(q+k-1)h_{k-1}
\]
follow by coefficient comparison. All partials cannot vanish simultaneously on the torus, by descending in \(k\). The same holds on every nonzero coordinate stratum, by applying the assertion in fewer variables to the restricted polynomial. Even with repeated variables the hypersurface is smooth away from zero. Indeed restoring the repetitions makes each repeated partial equal to the average over that group, so vanishing after identifying variables implies vanishing before. In at least three variables the unrepeated positive-degree \(h_j\) is irreducible, since two projective hypersurface factors would meet and produce a singular point.

The angular map \([G]\) on \(\mathbb P^{q-1}\) is consequently everywhere defined, finite of degree \(k^{q-1}\) by ampleness. The projective map \([1:M]\) on the normal toric variety for the projected degree-\(k\) simplex in the effective lattice is also everywhere defined. On a proper face, some indices are absent and the others give the angular problem in fewer variables. Projection \(\Pi\) is injective on that coordinate span. The monomial ratios recover the full ratio torus on the active indices. Indeed weight differences there give the full root lattice supported there, already saturated since any weight vanishing at an absent index has integral entries. There are thus no base points, and the map is finite by ampleness. Its affine part is precisely the torus and is flat by smoothness and equal dimensions. Normalized volume gives \(r k^{n-1}\) since the degree-one simplex is unimodular in the root difference lattice. This argument concerns finiteness of the torus map.

One further identity will exclude spurious ramification at root walls,
\[
 G_i-G_j=(x_i-x_j) h_{k-1}(x_1,\ldots,x_q,x_i,x_j).
\]
It follows from the generating series \(\prod_l(1-x_l t)^{-1}\). Both factors are reduced with no common component, using the repeated-variable observation and positivity on the positive diagonal. Passing from free coordinates to determinant one preserves this statement by homogeneity and the étale scaling cover. Thus the finite torus map is unramified over a general root wall point by generic separability on its reduced pullback.

## Controlling the angular determinant without assuming it irreducible

For \(q\ge2\), define
\[
 W_q=\det(\partial_jG_i)=\frac{\det H}{\prod_i x_i},
 \quad h=h_{k-1},\quad U=h_{k-2},\quad C=D h.
\]
All depend on \(q\). In formulas near a coordinate boundary we indicate the number of remaining variables when needed. The polynomial \(W_q\) has no coordinate factor since
\(W_q|_{x_q=0}=h W_{q-1}\) in the other variables, by expansion in the last row. The determinant is nonzero at the positive identity by its spanning sum of outer products. The elementary identities give
\[
 H(1/x_i)_i=(q+k)C+h\mathbf1. \tag{1}
\]

**Angular lemma.** The polynomial \(W_q\) is squarefree and coprime to \(h\). At a general point of every component the logarithmic kernel of \(H\) is a line spanned by a vector \(v\) with \(\sum v_i\ne0\).

For \(q=2\), write \(t=x_1/x_2,\ f=h_k(t,1),\ N=k+1\). A projective target coordinate is
\[
 \phi=t f'/f=\frac{t}{1-t}-\frac{N t^N}{1-t^N}.
\]
Zeros of \(f\) are simple poles, hence unramified. The point \(t=1\) is unramified by positivity. Off those points the angular critical equation is
\[
 f^2=N^2t^k
\]
by differentiating \(\phi\). Euler homogeneity identifies the angular Jacobian with \(W_2\) up to a local unit. If a root were multiple then also \(\phi=k/2\). The same additional equation would follow from a sum-zero kernel by \(H\mathbf1=kG\). But these two equations cannot coincide. The polynomial \(U_k(\cos u)=\sin(Nu)/\sin u=e^{-iku}f(e^{2iu})\) has \(k\) simple roots in \((-1,1)\), hence all stationary polynomial arguments lie strictly there by Rolle. For \(t=e^{2iu}\ne1\), even with complex \(u\), \(\phi=k/2\) requires stationarity of this polynomial since \(\sin u\ne0\). At each stationary argument its absolute value is strictly less than \(N\), by the strict triangle inequality for that sum of phases. Finally at a root of \(h_{k-1}(t,1)\) we have \(t^k=1,\ t\ne1,\ f=1\), excluding criticality. This proves the base case.

Induct from \(q\) to \(q+1\). The displayed restriction is squarefree by induction, so \(W_{q+1}\) is squarefree by homogeneity. To prove coprimality with \(h_{k-1}\) in the enlarged variables it suffices by irreducibility to test near the last coordinate \(s=0\), at a general zero of the old \(h\) with \(H\) invertible and \(U\ne0\). Such a point exists by induction and the degree inequality, or for \(q=2\) by consecutive geometric sums having no common root. At that point (1) gives
\[
 c=C^t H^{-1} C=\frac{q+k-2}{q+k} U,
\]
using \(\sum\partial_i h=(q+k-2)U\). Expand
\(h_k(x,s)=h_k(x)+s h+s^2 U+\cdots\). In the enlarged log Hessian, eliminating the old block gives Schur complement
\(s(h+(4U-c)s+O(s^2))\), with \(c\) evaluated using the varying old coordinates. On \(h_{k-1}(x,s)=0\), solve \(h=-Us+O(s^2)\) by smoothness. After dividing out the coordinate factor, the determinant has nonzero linear term proportional to \(3U-c\). This proves coprimality.

Every enlarged determinant component meets \(s=0\) along a component of \(h W_q=0\), since homogeneous nonconstant factors restrict in full degree. Use the enlarged log Hessian with **last row divided by \(s\)** to test its kernel line there. Its limiting matrix is
\[
 \begin{pmatrix}H&0\\ C^t&h\end{pmatrix}.
\]
Over \(h=0\) with \(H\) invertible the last axis gives the kernel. Over \(W_q=0\) with \(h\ne0\), the old kernel \(v\) extends by the entry \(-C^t v/h=\sum v_i/(q+k)\), by (1). In both cases the limiting kernel line has nonzero coordinate sum. The same open condition holds generically on the component, completing induction.

## The affine critical determinant is irreducible

Take \(n\ge4\) and use the full \(n\) variables. Let \(J=\mathbf1^t\operatorname{adj}(H)\mathbf1\). This is a nonzero homogeneous polynomial, proportional to the determinant on the sum-zero source and projected target. On a coordinate hyperplane it restricts to \((\prod x_l)W_{n-1}\) in the remaining variables, a squarefree product. We prove that one factor of \(J\) must account for all parts of this restriction.

At a general double coordinate zero, write the two small variables \(s,t\), and use \(q=n-2\) old variables \(x_l\). The linear term in \(J\) is \((s+t)h\det H\) with the old notation, by restriction. Each pair is therefore assigned a unique irreducible factor of \(J\). We show that the same factor must receive **every** angular factor on the hyperplane \(s=0\). Indeed there \(W_{n-1}\) restricts at \(t=0\) to \(h W_q\). Each of its homogeneous factors has full positive degree on restriction, hence contains a component of that product there. At a general point of each such component, \(J\) has an irreducible quadratic initial form, as we now verify. A product of two local nonunits would give a reducible initial form. This forces the angular factor and the pair to come from the same global factor.

Expand using
\[
 h_k(x,s,t)=h_k(x)+(s+t)h+(s^2+st+t^2)U+\cdots .
\]

1. On \(h=0\) take a general point with \(U,\det H\ne0\), and \(h\) itself as local coordinate. Eliminate the invertible old block. The last two diagonal entries of the Schur complement through order two are \(s h+(4U-c)s^2+U st\) and its interchange. The off-diagonal is \((U-c)st\), since the mixed columns of the enlarged Hessian start with \(s C,t C\). For \(J\) the adjusted vector in these last two slots is \((1,1)+O(s,t)\). Thus up to \(\det H\) the quadratic initial form is
\[
 (s+t)h+(4U-c)(s^2+t^2)+2cst.
\]
At \(t=-s\) this becomes \((8U-4c)s^2\ne0\) by (1). Hence the form has rank three.

2. At a general point of any component of \(W_q=0\), use \(w=\det H\) as local coordinate and \(h\ne0\). Eliminate the last block instead, first taking \(s,t\ne0\). Its matrix \(B\) has diagonal \(sh+O(s(s,t)),th+O(t(s,t))\) and off-diagonal divisible by \(st\). Denote the mixed columns by \(P\), the varying top block by \(H_*\), and set \(A=H_*-PB^{-1}P^t,\ b=\mathbf1-PB^{-1}\mathbf1\). These extend regularly, since \(P\) has columns divisible by \(s,t\) respectively. In particular
\[
 \det A=w+\gamma(s+t)+O(2),\qquad b=\mathbf1-2C/h+O(1)
\]
by symmetry, with \(O(j)\) denoting terms of order at least \(j\). The adjugate block identity is
\[
 J=\det A \,(\mathbf1^t\operatorname{adj}(B)\mathbf1)
       +\det B \,(b^t\operatorname{adj}(A)b).
\]
Its quadratic part has \(w\)-coefficient \(h(s+t)\). At \(t=-s\) it equals \(-s^2 h^2 b_0^t\operatorname{adj}(H)b_0\) with \(b_0=\mathbf1-2C/h\). This is nonzero because the adjugate is proportional to \(vv^t\) with nonzero multiplier, and (1) gives
\(v^t b_0=(1+2/(q+k))\sum v_i\ne0\).
Again the initial form has rank three.

Now every pair involving \(s\) has the factor receiving the angular part on \(s=0\), so all those pairs have the same factor. It accounts also for every remaining coordinate factor on that hyperplane. By homogeneity no other factor exists.

This irreducibility persists on \(T\). On the projective hypersurface \(J=0\) the product of the coordinates in a nonzero-coordinate affine chart has a simple zero at the generic point of a component given by one coordinate zero and \(W_{n-1}=0\) with all other coordinates nonzero. Indeed the restriction is reduced there, so the projective hypersurface is smooth with the missing coordinate a parameter. Taking an \(n\)-th root of the product to restore determinant one is irreducible by Eisenstein and étale over the ratio torus. This proves reduced irreducibility on \(T\) and hence on its effective quotient. Finiteness and simple Jacobian order in characteristic zero give an ordinary fold at the generic critical point.

## Separating all angular inverses by one function

For \(1\le q\le n-2\), use the angular problem in \(q\) variables and put \(b=(n-q)a\). The rational function
\[
 L_q(x)=\frac{(\prod_l x_l)^a h_k(x)^{\,b-r}}{h_{k-1}(x)^b}
\]
is scale invariant since \(na=kr\). Its values at **all** inverses of a general angular target are distinct and nonzero.

To prove this induct from \(q=1\), when there is one point. Use the normalized target coordinates \(y_i=G_i/(k h_k)\). At a general point of \(y_q=0\), one group of inverses has \(x_q=0\), the angular problem in \(q-1\) variables. These inverses are unramified, since \(G_q/x_q\) restricts to \(h_{k-1}\), generically nonzero there. No other coordinate can vanish over that target. All other limiting inverses lie in the torus, and \(h_k\ne0\) everywhere above this chosen target by the chart. Thus \(L_q\) is either nonzero or has a pole at those other inverses. On the first group,
\[
 (L_q/y_q^a)|_{x_q=0}=k^a L_{q-1}.
\]
The leading nonzero coefficients are distinct by induction. At nearby general targets each point in this first group has a value distinct from every other point, by finiteness and this separation. This one singleton suffices. Indeed the source is irreducible, so the partition of a general fiber by equality of a rational function has a common block size, the degree over the field obtained by adjoining the function. Equivalently geometric monodromy acts transitively and preserves the partition. This proves the assertion.

## Isolating a single effective fold

This part also works when \(n=3\). Compactify the target, writing its points at infinity as angular classes of nonzero sum-zero vectors \(c\). Choose a general point of the hyperplane \(c_i=c_j\) there. The only ridge (face of codimension two) reaching it is the one omitting \(i,j\). Smaller faces are excluded by dimension, or simply by having additional equal absent coordinates. On this ridge the angular problem is exactly \([G]\) for the other \(q=n-2\) coordinates, with its full ratio torus. Take the general point so these inverses are unramified and separated by \(L_q\).

The open facets cannot give competing folds near this limit. In such a facet the indicated target equation pulls back either to the displayed difference identity or to \(G_l=0\) for a surviving coordinate \(l\). The latter on the torus is the zero of \(h_{k-1}\) with one repeated variable, thus reduced as well. By finiteness the angular map is unramified at all open-facet inverses of a general point of this hyperplane. A toric chart at the open facet is smooth, with one primitive transverse parameter. The radial output is a positive power of that parameter times a unit by the facet valuation. Keeping angular coordinates fixed, its derivative is nonzero off the boundary near the chosen limit.

Near the open ridge write \(t_l=U_0 x_l\) on the surviving indices with one \(x_l=1\), and \(t_i=U_0 s,\ t_j=U_0 t\), where \(s,t\) are small. Set \(X=\prod_l x_l\). Then
\[
 U_0^n=(stX)^{-1},\qquad M=U_0^k P(x,s,t),\quad P=\Pi G(x,s,t).
\]
These ratios tend to the stated values along every inverse approaching the given ridge point, since each is a ratio of simplex monomials with nonzero denominator on the ridge. Conversely with \(st\ne0\) they describe all nearby choices once \(U_0\) is taken, and determining \(U_0^k\) determines the effective point uniquely. The simplex coordinates then approach the indicated ridge point as \(s,t\to0\). In the normal toric compactification this also follows using all lattice monomials of its ample bundle. Those outside the ridge have positive rational powers of at least one small coordinate and nonnegative powers of both in their ratios to a fixed ridge monomial, by membership in the simplex. This argument avoids assuming a smooth ridge chart.

Choose a target linear form \(\lambda\) whose restriction to projected ridge columns is the coordinate sum **before** projection. This exists by injectivity there, and \(\lambda(P(x,0,0))=k h_k(x)\). With \(c=P/\lambda(P)\) and affine output \(M=c/\tau\), set \(\delta=c_i-c_j\). The radial equation and the first angular difference are
\[
 \tau^r=\frac{(stX)^a}{\lambda(P)^r},\qquad
 \delta=A(s-t)+O(2),\qquad A=\frac{h_{k-1}(x)}{k h_k(x)}\ne0.
\]
Keep fixed the other angular coordinates. By the ridge angular derivative these determine \(x\) analytically from \(s,t\), separately near each inverse. The above coefficients use its limiting \(x\).

On \(st\ne0\) we may differentiate the radial equation logarithmically. The determinant in \(s,t\) for \(\delta,\log\tau\), multiplied by \(st\), has nonzero linear term proportional to \(s+t\). It cuts out one smooth graph transverse to \(\delta=0\). Thus the critical graph has
\[
 s=\delta/(2A)+O(\delta^2),\quad t=-\delta/(2A)+O(\delta^2),
 \qquad
 \lim_{\delta\to0}\frac{\tau^r}{\delta^{2a}}
     =\frac{(-1)^a k^{\,2a-r}}{4^a}L_q(x).
\]
Its determinant zero stays simple with \(\delta\) fixed, giving a fold. The limits distinguish all ridge inverses. For a fixed small nonzero \(\delta\) on one graph the \(r\) choices of \(\tau\) are distinct and each selects a unique effective point. There is no claim that those choices are single-valued around zero. Properness and the preceding exhaustion of the limiting fiber show that none of these folds has a competing critical point over its target. Varying \(\delta\) and the remaining angular coordinates gives an open set in the branch. By irreducibility this proves generic uniqueness for \(n\ge4\).

## Degrees and groups

The affine determinant extends as a section of \((n-1)L\), where \(L\) is the simplex line bundle on the effective compactification. On each facet the projected vertices span the target linearly and its sum of outer products at the positive identity is nonsingular, so there is no boundary component. Pushing forward the divisor therefore gives degree \((n-1)m\). The generic uniqueness result identifies this with the reduced branch degree.

Meridians and their conjugates generate monodromy by filling loops with transverse disks in affine space. Each is a single swap on effective points. Transitivity from irreducibility makes the effective group symmetric. The lifted calculation is exactly the supported-swap argument in the [exterior-power proof](A_EXTERIOR_GLOBAL.md). Each meridian exchanges two blocks with opposite shifts, since the central isogeny is étale and the map is finite. A spanning tree makes pure permutations available. Removing them gives pair differences generating all sum-zero shifts by transitivity on the lifts. The same ordered lift formula works for any connected torus isogeny with its finite abelian kernel in place of \(\mathbb Z/d\).

For the simply connected lift a Weyl return cannot change the total shift. Indeed the product of all effective inverse points is constant since every character and its inverse have regular norms by finiteness. It is Weyl fixed and hence central. For the latter assertion, lift it to a determinant-one tuple and use a coordinate unchanged by each simple exchange to see that exchange fixes the lift itself. Choose any one simply connected lift per effective point. Their product is therefore central and fixed throughout marked continuation by discreteness. Weyl return also fixes it. Thus the total shift is still zero, and the Weyl action on central shifts is trivial. Finally regular semisimple targets force inverses into their centralizer tori. Conjugation identifies the resulting generic inverse problem with base change from the simultaneous quotient along the adjoint quotient. The geometrically integral generic orbit preserves the permutation group.

## A separate proof in rank two

For \(n=3,\ k\ge2\) the degree, monodromy, generic single fold on **every** branch component, and total reduced branch degree \(2m\) follow as well. We do not claim irreducibility of the branch here. The ridge proof above isolates single folds near all ridge limits. The affine determinant \(J\) is reduced already by restriction to one coordinate plane, which gives the product of its two coordinates and the squarefree \(W_2\). At infinity it suffices to treat its open edge limits and distinguish these from all other critical limits.

Keep the binary notation \(N=k+1,\ f=h_k(t,1),\ y=\phi(t)\). At an angular critical point let \(A=t/(1-t),\ B=N t^N/(1-t^N)\). Then \(A-B=y\), and differentiating gives \(A(1+A)=B(N+B)\). Thus
\[
 A=\frac{y(y-N)}{2y-k}.
\]
The denominator is nonzero by the binary proof. In particular \(y\) recovers \(t\), and neither \(y=0\) nor \(y=k\) occurs since these would give \(A=0,-1\), respectively. Put \(p=y/(k-y)\), the ratio of the two angular coordinates on this edge. Substitution in \(t=A/(1+A)\) and \(t^N=B/(N+B)\) gives
\[
 t=\frac{p(N+p)}{1+Np},\qquad
 p^k(N+p)^{k+2}=(1+Np)^{k+2}.
\]
Here \(1+Np\ne0\) since the formula for \(A\) would otherwise give \(A=-1\). Thus \(p\) is an algebraic unit by the monic polynomial with constant term \(-1\). Every algebraic conjugate is likewise a genuine critical ratio, since it comes from a conjugate of the algebraic critical point.

We claim each genuine critical ratio satisfies
\[
 |p|<1/2\quad\text{or}\quad |p|>2.
\]
There are no critical points on the unit circle by the strict triangle inequality applied to \(f^2=N^2t^k\) away from one. Reciprocation takes \(y\) to \(k-y\), so suppose \(R=|t|<1\). For \(k=2\) the roots of \(W_2(t,1)\) are \(-2\pm\sqrt3\), giving the bound directly. For \(k\ge3\) write \(t=R e^{i\theta}\) with \(|\theta|\le\pi\). The critical equation requires
\(\sum_{j=-k/2}^{k/2} R^j e^{ij\theta}=\pm N\), stepping by ones. At \(\theta=0\) its value is strictly greater than \(N\). For \(0<|\theta|\le 2\pi/k\), pairing opposite powers makes all nonzero imaginary parts of the paired sums have the same sign, with at least one strict. Thus \(|\theta|>2\pi/k\), giving
\[
 |1-t|/R\ge 2\sin(\pi/k).
\]
Using \(|1-t^N|=N R^{k/2}|1-t|\le2\) we get
\[
 R^{k/2+1}\le\frac{2}{2N\sin(\pi/k)},\qquad
 \frac{|y|}{k}\le\frac{1+R^{k/2}}{2k\sin(\pi/k)}<\frac13 .
\]
For the last inequality, \(2k\sin(\pi/k)\ge3\sqrt3\) and
\(R^{k/2}\le(2/(3\sqrt3))^{3/5}<0.57\). This proves the claim.

Consider an edge missing index \(i\), with ratio \(p=(c_j-c_i)/(c_l-c_i)\). These angular critical values are distinct on this edge by recovery of \(t\), and avoid the ridges because \(p\ne0,1,\infty\). If the same projected value came from a critical point of the edge missing \(j\), its corresponding ratio there would be
\((c_i-c_j)/(c_l-c_j)=p/(p-1)\). The other edge reduces to this ordering by reciprocating \(p\). A conjugate of \(p\) must have modulus greater than two, since \(p\) is a unit and every conjugate obeys the dichotomy. For that conjugate the modulus of \(p/(p-1)\) is strictly between \(2/3\) and two, impossible. Therefore the edge critical limits are all separated across edges as well.

Finally, let \(s\) be the missing coordinate in the ratio chart with other coordinates \(t,1\). At the edge limit \(J|_{s=0}=t W_2\) has a simple zero. Hence \(J=0\) determines \(t\) analytically from \(s\). The first derivative of the angular output along this graph is nonzero. Indeed variation of \(t\) contributes zero projectively by criticality. The two unnormalized coordinate differences above vary in the \(s\)-direction by the vector \(C-h\mathbf1\), using the old binary variables. A normal \(v\) to the angular vector spans the logarithmic kernel, since \(H\mathbf1=kG\) and \(H\) has rank one. Pairing gives
\[
 v^t(C-h\mathbf1)=-\left(1+\frac1{k+2}\right)h\sum v_i\ne0
\]
by (1) and the angular lemma. Thus the angular value alone recovers \(s\) on this local graph. At \(s\ne0\) the affine output then recovers the common scale up to the effective kernel. Other critical neighborhoods cannot compete by the separated limits and properness. To see why these limits are exhaustive, any sequence of affine critical points approaching an open edge has ratio coordinates tending to its edge coordinates and \(s\to0\). Homogeneity forces the limiting \(J\) to vanish there. Every affine critical component has projective closure meeting infinity by finiteness. Consequently every component gives a single effective fold generically, and two components cannot have the same general branch value. The earlier degree and group proofs now apply without a branch irreducibility hypothesis.

## Independent exact checks

Run the [line and edge audit](tools/audit_symmetric_power_monodromy.py) from this directory.

~~~sh
sage -python tools/audit_symmetric_power_monodromy.py
~~~

The script reconstructs the weights by the Weyl character ring and forms the Jacobian directly on determinant-one directions. In the chart \(x_n=1\), set the projected output differences \(F_i=G_i-G_n\) proportional to an explicit direction with first coefficient one, and impose the Jacobian equation. On this critical ratio algebra compute multiplication by
\[
 F_1^r/(\prod x_i)^a .
\]
Its possible values are precisely the \(r\)-th powers of the corresponding affine line parameters after restoring determinant one. In the cases below its characteristic polynomial has full degree \((n-1)k^{n-1}\), nonzero constant term and no repeated root. All tested values therefore supply distinct affine branch points. The line cannot be contained in the branch because the origin is excluded by invertibility of \(F_1\). Thus these computations independently reach the entire degree upper bound from the toric critical pushforward, forcing reduced branch of that degree and one effective simple fold per general branch component.

| \(n\) | \(k\) | Distinct affine critical values on the line |
|---|---|---|
| 3 | 2, 3, 4, 5 | 24, 18, 96, 150 |
| 4 | 2, 3 | 48, 324 |
| 5 | 2 | 320 |

A separate elimination takes the discriminant of the actual binary angular pullback and checks its transformed gcd, bypassing the modulus estimate. It confirms separation within and across edges through \(k=20\). All checks passed. The arbitrary-rank and arbitrary-exponent claims use the preceding proofs.
