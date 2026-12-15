# Geometric monodromy of the effective adjoint Springer–Cayley map in type A

Let \(n\ge2\). Quotient the diagonal torus of \(SL_n\) by its scalar center, equivalently use \((\mathbb C^\times)^n/\mathbb C^\times\). On this effective torus write the adjoint Springer–Cayley map in rescaled target coordinates as
\[
 c_i=\sum_j(u_i/u_j-u_j/u_i),\qquad \sum_i c_i=0 .
\]
Its [generic degree](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md) is \(d=2^n-2\). The **geometric monodromy is the full symmetric group \(S_d\)**. The base here is the labeled trace-zero target space over \(\mathbb C\). In every rank the generic inertia along each divisorial branch of the effective function-field cover is one transposition. This stronger claim accounts for the compactification of the original torus map as well as its ordinary critical values.

The scalar reduction and prior generic root count in the related complexified Kuramoto problem are published. Coss, Hauenstein, Hong and Molzahn study rank-one couplings, including the uniform equations. Their Corollary 4.4 gives the generic root count modulo phase shifts as \(2^n-2\). Below the degree is checked directly with the uniform couplings fixed and only the frequencies varying. A targeted search for geometric monodromy of the fixed uniform all-to-all equations located enumerative and numerical homotopy papers but did not establish a previously published all-rank determination of this covering group. Special graph or generic edge-parameter Galois groups concern different parameter spaces. [Coss–Hauenstein–Hong–Molzahn](https://arxiv.org/pdf/1705.06568) · [Mehta–Daleo–Dörfler–Hauenstein](https://arxiv.org/abs/1412.0666) · [Kostant–Michor](https://arxiv.org/abs/math/0109066)

## A finite model and its boundary

Take \(A=\sum u_i,\ B=\sum u_i^{-1},\ P=AB\). Set \(x_i=Bu_i,\ y_i=2x_i-c_i\). The equations become
\[
 y_i^2=c_i^2+4P,\qquad \sum y_i=2P.                           \tag{1}
\]
At \(P\ne0\) the converse is unique modulo common scaling: \(x_i=(c_i+y_i)/2\) is nonzero, \(\sum x_i=P,\ \sum1/x_i=1\), and \([x_1:\cdots:x_n]\) is the effective source point. Thus the residual component is irreducible. Eliminating \(P=\sum y_i/2\) gives \(n\) monic quadrics with pairwise coprime leading terms \(y_i^2\). The full model is finite flat of degree \(2^n\) over \(C=\{\sum c_i=0\}\), including the two tautological sections \(P=0,\ y=\pm c\). Use the normalization of the closure of its \(P\ne0\) locus for the covering. There are no points at \(P=\infty\) in this finite model.

We first treat \(n\ge3\). Over a generic codimension-one target point the following charts do not contribute effective ramification.

* If exactly one \(y_j=0\), the vertical tangent equations force \(dP=0,\ dy_i=0\) for \(i\ne j\), then \(dy_j=0\) by the sum. Finiteness and flatness give étaleness of the full model at the point. Two or more zero \(y_i\) with \(P\ne0\) force an equality \(c_i^2=c_j^2\) and \(P=-c_i^2/4\). Along a ray \(c=t a\) in this hyperplane, the \(y_k\) are each \(t\) times one of finitely many constants, while \(2P=-t^2a_i^2/2\). Thus the locus misses the generic point of that hyperplane. Two vanishing \(c_i\) have codimension at least two.
* At \(P=0\) with all \(c_i\ne0\), solve locally for all \(y_i\) with \(y_i(0)=\epsilon_i c_i\). Write \(F=2P-\sum y_i\). For a mixed sign choice the target must lie on \(\sum\epsilon_i c_i=0\). Here \(F_P=2-2\sum1/(\epsilon_i c_i)\ne0\) generically by rescaling the frequencies along the hyperplane. The sheet extends unramified, with \(P\) vanishing transversely along that hyperplane.
* On a uniform sign branch \(F\) is divisible by \(P\) identically. The residual equation \(F/P=0\) can meet \(P=0\) only on \(\sum1/(\epsilon c_i)=1\). Its derivative in \(P\) there is \(2\sum1/(\epsilon c_i)^3\), generically nonzero. Indeed this hypersurface is parametrized by projectivized directions \(a\in C\) with nonzero coordinates and nonzero reciprocal sum, using the unique nonzero scaling that enforces the displayed equation. The cubic reciprocal sum is nonzero generically, as seen by letting just one \(a_i\) tend to zero. Thus the residual sheet again extends unramified. If precisely one \(c_j=0\) and \(P=0\), the one-zero tangent argument above already applies.

## Ordinary branch normals and their uniqueness for \(n\ge5\)

On the remaining chart \(P\prod y_i\ne0\), take the étale square-root cover of the variables \((c,P)\) and the single equation \(F=0\). Its critical points over \(C\) satisfy \(F_P=0\), equivalently \(\sum1/y_i=1\). Put \(s_i=c_i/y_i\). At such a point
\[
 \sum_i s_i c_i=\sum y_i-4P\sum 1/y_i=-2P\ne0.                \tag{2}
\]
The \(s_i\) therefore do not all coincide, since \(\sum c_i=0\). The differential \(d_cF=-\sum_i s_i\,dc_i\) is nonzero and the source is smooth. At a generic ramification point above a branch hypersurface the class of \(s\) modulo the constant vector is its normal covector. Indeed the smooth generic part of the ramification component maps separably and generically finitely to the branch component; its tangent maps onto the tangent of the latter.

In particular **the radial direction is transverse to each such branch at its generic point**, by (2). No homogeneous hypersurface in \(c\), including any \(c_i=0\) or \(c_i=\pm c_j\), can be a branch component. Hence at a generic branch value all \(c_i\) are nonzero with pairwise distinct squares. There the \(s_i\) also have pairwise distinct squares, by \(s_i^2=c_i^2/(c_i^2+4P)\). This conclusion does not require an irreducibility assertion for the critical divisor or its image.

The differential \(d_cF_P=2\sum_i (c_i/y_i^3)dc_i\) has coefficients proportional to \(s_i-s_i^3\). If four or more \(s_i\) are distinct, these coefficients and those of \(d_cF\) are independent modulo constants: dependence would give a polynomial of degree at most three vanishing at four distinct numbers with nonzero cubic coefficient. Therefore \(F,F_P\) have independent differentials. In particular the ramification divisor is reduced at the generic point. The local relative Jacobian on \(F=0\) is \(F_P\) up to a unit, since the square-root cover is étale. In characteristic zero its vanishing order is the ramification index minus one at a smooth generic point of the branch, by taking a transverse parameter there. The generic index is consequently two.

To exclude a second ramified point over the same generic branch value suppose its data are \(P',y'_i,s'_i\). Both normal covectors describe the same smooth hypersurface, so \(s'_i=a+b s_i\) for constants \(a,b\) at this geometric value with \(b\ne0\). Put \(\lambda=P'/P\ne0\). The common target coordinates give
\[
 (a+b s_i)^2[\lambda+(1-\lambda)s_i^2]-s_i^2=0 .
\]
For \(n\ge5\) this polynomial of degree at most four has at least five distinct roots. It vanishes identically. Its constant term requires \(a=0\), then the leading coefficients give \(\lambda=1,\ b^2=1\). The sign \(b=-1\) would replace every \(y_i\) by \(-y_i\) at the same nonzero \(P\), contradicting \(\sum y_i=2P\). This proves uniqueness, hence the generic permutation at the branch is one transposition.

## The two small ranks where the quartic argument is insufficient

For \(n=3,4\) restrict to rays \(c_i=t a_i\) with \(\sum a_i=0\), all \(a_i\ne0\), pairwise distinct \(a_i^2\), and no extra zero signed sum. The compact source curve is the smooth completion of
\[
 v_i^2=a_i^2+4u,\qquad t=(\sum v_i)/(2u).
\]
Indeed \(P=t^2u,\ y_i=t v_i\) gives (1) on a dense open. The curve is connected because the \(n\) square classes in \(\mathbb C(u)\) have distinct simple finite branch places. Its degree over the \(u\)-line is \(2^n\), ramified to order two at those \(n\) finite places and infinity. Thus its genus is \(1+2^{n-2}(n-3)\). Its map to the \(t\)-line has \(2^n-2\) simple poles at the mixed-sign points above \(u=0\); there are no others. The total ramification degree is
\[
 (n+1)2^{n-1}-4 .
\]
For even \(n\), at infinity write \(u=q^{-2}\). The sign vectors modulo simultaneous negation index the points there. A balanced vector gives \(t\) of order three provided \(\sum\epsilon_i a_i^2\ne0\), generically true on such directions. For \(n=4\) this contributes six to the ramification degree above \(t=0\).

There is a short exact computation over \(\mathbb Q\) for the remaining ramification. Form the signed norm \(\prod_\epsilon(2ut-\sum\epsilon_i\sqrt{a_i^2+4u})\), divide by \(u^2\) (the uniform signs at zero) and take its discriminant in \(u\). The polynomial models the curve birationally: the conjugates of \(\sum v_i\) over \(\mathbb C(u)\) are all distinct by independence of the square classes. The leading coefficient in \(u\) of the resulting polynomial is a nonzero scalar times \(t^{2^n}\), so no extraneous leading-coefficient zero occurs for \(t\ne0\). Every simple nonzero root of the discriminant gives precisely one ramification of index two; a coincident projection of two unramified branches contributes at least two to the discriminant valuation. Equivalently use the usual discriminant-index formula for the normalization of a finite algebra on the open \(t\ne0\).

| \(n\) | Exact direction | Simple nonzero discriminant roots | Forced contribution at zero | Total by Riemann–Hurwitz |
|---|---|---:|---:|---:|
| 3 | \((1,2,-3)\) | 12 | 0 | 12 |
| 4 | \((1,3,7,-11)\) | 30 | 6 | 36 |

The [reproducible Sage certificate](tools/check_sl_effective_monodromy.py) uses iterated quadratic norms, exact discriminants, and rational factorization. Each simple nonzero root persists under a small change of direction. These lower bounds therefore hold for generic directions (equivalently use squarefree factorization over the direction function field or constructibility). The Riemann–Hurwitz upper bound, together with the even-rank contribution at zero, leaves no other ramification at nonzero \(t\). Every branch component in \(C\) has transverse radial direction at its generic point, by (2) and the preceding boundary checks, and so dominates projective direction space. A generic ray meets every component away from the origin and its singular or intersection loci. Hence every divisorial inertia on the original target is a single transposition also for \(n=3,4\). At \(n=2\) the connected degree-two effective cover is given in ratio coordinate \(r\) by \(r-r^{-1}\); its simple branch inertia and monodromy \(S_2\) are immediate.

## From inertia to monodromy

For a finite normalization over the affine hyperplane \(C\simeq\mathbb A^{n-1}\), the fundamental group of the complement of its branch divisor is normally generated by small meridians about smooth generic points of its components. One proof contracts a loop in the simply connected full base and perturbs its spanning disk to meet the divisors transversely, away from complex codimension-two strata. By the preceding proof all resulting conjugates act by transpositions. The residual cover is connected, so its monodromy is transitive. A transitive group generated by transpositions is symmetric, since the edges swapped by the generators form a connected graph.

## Valuations for the determinant cover

The [determinant-one proof](SL_ADJOINT_CENTRAL_MONODROMY.md) uses these valuations to compute the full lifted group. The [asymptotic proof](SL_ADJOINT_MONODROMY_ASYMPTOTIC.md) independently obtains the effective symmetric group by exhibiting a connected graph of transpositions.

To return to \(SL_n\), the \(n\) lifts of a generic effective sheet are given by \(B^n=\prod_i x_i\), \(x_i=(c_i+y_i)/2\). The chart computation exhausts its additional divisorial inertia. At \(P\ne0\) all \(x_i\) are units. On a generic mixed-sign hyperplane with nonzero coordinates, write \(I=\{i:y_i=-c_i\}\). Exactly the complementary two sign sheets can meet that hyperplane: any other signed hyperplane agreeing on \(C\) must select the same subset or its complement. The allowed sizes satisfy \(2\le |I|\le n-2\). Each negative-sign \(x_i\) has a simple zero in \(P\), while every positive-sign one is a unit. The two determinant valuations are \(|I|\) and \(n-|I|\), hence the inertia is a pair of opposite cyclic shifts. On a uniform sign sheet at a reciprocal divisor the valuations are zero or a multiple of \(n\). The one-zero-coordinate generic point of \(P=0\) is étale there and belongs only to a tautological section. Thus the determinant cover introduces no further divisorial inertia. These facts allow the full torus monodromy to be computed with the cyclic labels retained.
