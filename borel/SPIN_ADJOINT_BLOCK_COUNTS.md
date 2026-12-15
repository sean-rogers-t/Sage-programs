# Generic adjoint Springer–Cayley fibers of Spin groups by block data

Work over \(\mathbb C\), in \(G=\operatorname{Spin}_{2n+1}\) or \(\operatorname{Spin}_{2n}\), the latter with \(n\ge4\). Fix a proper Levi, whose orthogonal matrix image is \(\prod GL_{b_i}\times SO_r\), with \(r=2m+1\) or \(2m\). An \(SO_2\) factor in even type is included as one more singleton \(GL_1\). Choose a generic semisimple target with this centralizer. Its nonzero target blocks are labeled and have independent scaled target values \(L_i\). This note counts regular conjugacy classes by a closed rule in the integers \(b_i,m\), then gives closed counts for all classes, their dimensions, and a one-variable reconstruction of the actual spectra. A class is taken up to conjugation by the actual Spin Levi. The two terminal-parabolic embeddings in even type with the same matrix block sizes are carried into one another by an automorphism of the group; the count applies to both.

## The closed regular count

In each block choose \(b_i\) **different** letters from \(\{U,V,+,-\}\); there are no choices if \(b_i>4\). Let \(a\) be the total number of \(U,V\) selected. Put \(e_i=\mathbf1_{+\text{ selected}}-\mathbf1_{-\text{ selected}}\), \(e=\sum_i e_i\).

The residual profiles \((P,M,j)\) in this table give the dimensions of the \(+1,-1\) residual eigenspaces and the multiplicity of the remaining reciprocal eigenvalue pair. Add the rows for the indicated residual rank. The last column already accounts for the covering from Spin.

| Type | Residual rank \(m\) | \((P,M,j)\) | Weight |
|---|---:|---|---:|
| B | 0 | \((1,0,0)\) | 2 |
| B | 1 | \((1,2,0)\) | 1 |
| B | 1 | \((1,0,1)\) | 2 |
| B | 2 | \((1,2,1)\) | 1 |
| D | 0 | \((0,0,0)\) | 2 |
| D | 2 | \((2,2,0)\) | 1 |
| D | 2 | \((2,0,1),(0,2,1)\) | 2 each |
| D | 3 | \((2,2,1)\) | 1 |

All other residual ranks have zero regular classes. For each row sum the following integer over the letter choices, then multiply the sum by the weight:
\[
 \begin{array}{c|r}
 a\ne1-j&1\\
 a=1-j,\quad P-M+2e\ne0&0\\
 a=1-j,\quad P-M+2e=0,\quad j=0&-1\\
 a=1-j,\quad P-M+2e=0,\quad j=1,\quad \text{some }e_i\ne0&-2\\
 a=1-j,\quad P-M+2e=0,\quad j=1,\quad \text{every }e_i=0&-3.
 \end{array}                                                    \tag{1}
\]
The negative entries are contributions from branches at infinity. In odd type \(P-M\) is odd, so they never occur. More explicitly put \(Q=\prod_i\binom4{b_i}\) and \(B(x)=\prod_i[z^{b_i}] (1+xz)^2(1+z)^2\), taking each \(z\)-coefficient before multiplication. Then each B row contributes its weight times \(Q-[x^{1-j}]B(x)\). Formula (1) also admits dynamic programming in the integers \(a,e\) and the flag recording whether every \(e_i=0\).

For the torus, odd type gives \(2(4^n-n2^n)\), agreeing with the [independent toric calculation](BC_MIXTURE_DEGREES.md) in the simply connected lattice. Even type gives
\[
 \deg\theta_{\mathrm{Ad},\operatorname{Spin}_{2n}}
 =2\left(4^n-n2^n-\mathbf1_{n\ {\rm odd}}\,2n\binom{n-1}{(n-1)/2}\right),
\]
where the binomial term is used only for odd \(n\). Here \(a=1\) occurs in \(n2^n\) choices and also \(e=0\) is possible only when \(n-1\) is even. Continuing this torus calculation to \(D_3=A_3\) gives 56, the [independent \(SL_4\) degree](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md). The mapping degree compares to the torus by the published [Kostant–Michor reduction](https://arxiv.org/abs/math/0109066).

## Proof from a scalar trace equation

Use \(T=\operatorname{tr}g\) on the matrix group. The defining-matrix identity in the [classical proof](CLASSICAL_ADJOINT_FIBERS.md) gives on each nonzero target block the monic equation
\[
 p(u)=u^4-Tu^3+L_i u^2+Tu-1=0.
\]
The paired dual block is determined. Each eigenvalue \(u\) contributes \(x=u+1/u\) to the total trace. The zero-target block satisfies \((g^2-1)(g^2-Tg+1)=0\). Thus off \(T=\pm2\), its trace is \(P-M+jT\), \(P+M+2j=r\), \(M\) even. A regular GL block is cyclic and selects distinct eigenvalues when its discriminant is nonzero. The regular residual choices follow by requiring the centralizer to have residual rank \(m\). The table is the earlier residual classification with the covering weight calculated below.

Fix the independent \(L_i\) and consider the finite cover of the affine \(T\)-line obtained by choosing an unordered \(b_i\)-subset of the quartic roots in each block. Its generic sheets are well defined even if the cover is disconnected. On its normalization the scalar function
\[
 F=(1-j)T-(P-M)-\sum_i\sum_{u\ {\rm selected}}(u+u^{-1})
                                                               \tag{2}
\]
has no finite pole, since each \(u\) is integral with integral inverse. No component has \(F\) identically zero, as shown in the finiteness argument below. Every finite zero gives the indicated regular spectral data. For a generic target no finite zero lies above a GL discriminant, by the argument below. At \(T=\pm2\) all GL contributions must select uniform multiplicities across four roots, hence every regular block selects all four. Let \(w=\sum_i b_i/4\ge1\). Relative to the colliding sign the required final multiplicities would obey \(q-p=4w-2\). In B this contradicts parity. In D the opposite sign multiplicity \(q\le2\), forcing \(w=1,q=2,p=0\) and an absorbed \(SO_2\). Hence every retained zero lies in the étale region for both GL and residual roots.

At such a zero of multiplicity greater than one, the base change \(T=T_0+\epsilon,\ \epsilon^2=0\), preserves (2). Lift the selected eigenvalues, their reciprocal pairs and the fixed residual signs to diagonal matrices over the dual numbers. This gives a deformation at fixed target with infinitesimal trace 1. The preceding generic-smoothness and zero-excess theorem on the actual regular group fiber rules this out: its tangent space is precisely the tangent to the Levi conjugacy orbit, on which the trace is constant. Finite étale lifting to Spin preserves the argument. Thus zero multiplicities count geometric spectra exactly.

At \(T=\infty\) the four roots have unramified Laurent expansions with one large root, one small root and one root near each sign, labeled \(U,V,+,-\). This follows by Hensel lifting in \(1/T\) after scaling the first two roots by \(T,T^{-1}\), respectively. The rational identity \(L_i=(T-x)(u-u^{-1})\) gives \(x_U=T-L_i/T+O(T^{-2})\), \(x_V=T+L_i/T+O(T^{-2})\). At the sign \(\eta\), using \(x=\eta\sqrt{4+(u-u^{-1})^2}\) gives
\[
 x_\eta=2\eta+\eta L_i^2/(4T^2)+L_i^2/T^3+O(T^{-4}).
\]
An infinite sheet of (2) has a simple pole when \(a\ne1-j\), and order zero when its linear term vanishes but its constant term survives. If both vanish with \(j=0\), exactly one of \(U,V\) was selected, giving a simple zero. If \(j=1\), only sign roots were selected. Their quadratic coefficient is proportional to \(\sum e_i L_i^2\). Its vanishing forces all \(e_i=0\). The cubic coefficient then has a nonzero sum of positive integer multiples of \(L_i^2\), since the Levi is proper. These are exactly the orders in (1). On each complete normalized component the divisor of (2) has degree zero, so the negative of the sum of its orders at infinity equals the number of finite zeros.

## Closed counts for the entire generic fiber

Apply (1) with each GL block choosing **weak multiplicities** \((\nu_U,\nu_V,\nu_+,\nu_-)\) of total \(b_i\). Now \(a=\sum_i(\nu_U+\nu_V)\) and \(e_i=\nu_+-\nu_-\). Use every residual triple \((P,M,j)\) with \(P+M+2j=r,\ M\) even and \(P\equiv r\bmod2\). Its weight is 1 if both \(P,M>0\), 2 if precisely one is positive, 4 if both vanish and \(r>0\), and 2 for \(r=0\). The sum of weighted (1) gives the full count in B. In D it gives the count before identifying the two persistent collision spectra described below. The same rule can be restricted to prescribed unordered GL multiplicities, to count by profile. All branches at infinity used for (1) have the same orders with the weak multiplicities. If \(j\ge2\), every choice contributes 1.

In B the full count simplifies to
\[
 \frac{(m+1)(m+4)}2\,W-(m+2)[x]H(x)
 -\mathbf1_{m\ge1}(m+1)[x^0]H(x),
\quad
 W=\prod_i\binom{b_i+3}{3},\quad
 H(x)=\prod_i\sum_{k=0}^{b_i}(k+1)(b_i-k+1)x^k .
\]
Indeed \(P=2p+1,M=2q,\ p+q+j=m\), and the Spin weight is \(1+\mathbf1_{q=0}\). At fixed \(j\) the weights sum to \(m-j+2\). Only \(j=0,1\) can lose a pole. All the resulting B orbits are semisimple and smooth, including the nonregular ones.

For D there is no correction unless all \(4\mid b_i\) and \(2k=m+1-2\sum_i b_i/4\) is a nonnegative **even** integer. In that case the colliding residual sign space has dimension \(2k\); that of the opposite sign is strictly positive. At each of \(T=\pm2\), the formal choices \(0\le j\le k\) give Spin weight 1 for \(j<k\), and 2 for \(j=k\), a nominal \(k+2\). On the other hand the actual allowed orthogonal Jordan partitions of the colliding \(2k\)-space contribute weight 1 for each partition with an odd part and 2 for the all-two partition, including the empty partition. The all-two partition occurs exactly if \(k\) is even. If
\[
 O(k)=\#\{(a,b,c)\in\mathbb Z_{\ge0}^3:a+2b+3c=2k,\ b\ \text{even}\},
\]
the correction to the nominal full D count is therefore
\[
             2\big(O(k)+\mathbf1_{2\mid k}-(k+2)\big).
\]
If only semisimple classes are wanted the correction is zero at \(k=0\), and \(-2(k+1)\) for \(k>0\). The geometric packet procedure below returns the same counts and the individual source centralizers. These formulas concern geometric orbits; the full collision scheme can have nilpotents even when \(k=1\) and every allowed orbit is semisimple.

### Why the finite trace branches count with multiplicity one before collision identifications

Work on the ordered quartic cover, étale where its roots differ. Write the trace equation in the sign convention
\[
 (j-1)T+P-M+\sum_{i,a}\nu_{ia}x_{ia}=0.
\]
Call a block uniform if all four \(\nu_{ia}\) are equal. At any nonzero *constant* \(T\), dominance and the fixed-trace lemma below force all blocks uniform. The derivative \(j-1+2\sum b_i/4\) is then nonzero. This includes the formal, still tagged branches at the two collision parameters.

If \(T=0\) identically on a dominant branch, roots pair as \(\pm u,\pm\mathrm i/u\); passage to \(L_i=\infty\) forces equal multiplicities on each opposite pair, say \(a_i,a_i,b_i',b_i'\). At \(T=0\), the two values \(x^2\) are \(2\pm\sqrt{4+L_i^2}\). Implicit differentiation of \((T-x)^2(x^2-4)=L_i^2\) gives the block derivative \(a_i+b_i'+2(b_i'-a_i)/\sqrt{4+L_i^2}\) up to interchange of the two labels. Independence of the \(L_i\) makes the full derivative nonzero unless each \(a_i=b_i'\), which is again the uniform case.

Suppose \(T\) varies and a multiple component dominates the target. A multiple divisor on the étale root cover has zero derivatives in \(T\) and every \(L_i\) there. Holding \(T\) fixed, each nonuniform block has nonconstant trace as a function of \(L_i\). Characteristic zero makes the vanishing of its \(L_i\)-derivative a nontrivial algebraic relation between \(L_i\) and \(T\). Two independent targets could not both be algebraic over \(\mathbb C(T)\), so precisely one block can be nonuniform. In that block write the equation
\[
 C T+2D+\sum_{a=1}^4n_a x_a=0,\quad
 C=j-1+2\sum_{\rm other} b_i/4,\qquad 2D=P-M .
\]
For \(C>0\) the [symplectic single-block argument](SP_ADJOINT_BLOCK_COUNTS.md) applies verbatim even for half-integral \(D\). Here are the changes that establish the result for \(C=0,-1\) as well.

On a varying curve at least one pair product \(v=u_1u_2\) varies, since fixing all pair products fixes all four roots. Its complement is \(-1/v\) and also varies. At a place above \(v=1\) take \(q^2=v,\ q\to1,\ y=(v-1)/(v+1)\) and write the roots as \(q e^a,q e^{-a},q^{-1}e^b,-q^{-1}e^{-b}\). These are algebraic multiplicative coordinates. The ordered-root equations give \(\sinh b=-y\cosh a\). After division by \(q+q^{-1}\) the trace equation is
\[
 (A_0+A_2y^2)\cosh a+\delta y\sinh a+\gamma\cosh b+D\sqrt{1-y^2}=0 ,
\]
where \(A_0=C+n_1+n_2,\ A_2=C+n_3+n_4,\delta=n_1-n_2,\gamma=n_3-n_4\). If \(A_0\ne0\), \(\cosh a\) cannot have a pole there, by division by \(\cosh a\) and \(\cosh^2 b=1+y^2\cosh^2a\). The point is on a smooth surface chart in \(y,e^a\), since \(e^b=\xi=\pm1\). If \(\sinh a\ne0\) the trace equation has nonzero \(a\)-derivative. Otherwise write \(\eta=\cosh a=\pm1\). The quadratic tangent cone discriminant computed in the cited argument is
\[
 \delta^2-A_0\big[A_0+2(A_2+\eta\gamma\xi)\big].
\]
When nonzero, the two tangent lines exclude a multiple curve component. This analysis at the boundary is used only to test a component which varies in \(v\).

For \(C=0\) and at least three positive multiplicities, any varying pair partition can be oriented to put two positive multiplicities first. The discriminant is \(-4n_1n_2-4A_0 n_h<0\) for \(h=3\) or 4, and \(A_0>0\). If at most two multiplicities are positive, put these first. On the noncollision locus the two \(x_1,x_2\) are local coordinates. Indeed \(u_1,u_2\) determine \(T=(u_1+u_2)(1+v^2)/(v(v+1))\), the complementary pair being determined étale-locally by its sum and product. Here \(v=\pm1\) would force a root \(\pm1\) and \(L=0\), and \(v^2=-1\) forces \(T=0\). Also \(u_i\mapsto x_i\) is étale since \(u_i\ne\pm1\). The remaining linear equation in \(x_1,x_2\) has nonzero derivative.

For \(C=-1\), put \(S=n_1+n_2\). The discriminant is \(1\bmod4\): \(\delta^2\equiv S^2\bmod4\) and the other product is \((S-1)(S-3+4n_h)\). On a varying partition, at least one side has \(A_0\ne0\) unless both sums are 1, which forces total block size two. For a two-block with one multiplicity two the equation is \(-T+2x+2D=0\) in local coordinates \(T,u\). With two unit multiplicities put \(v\) for their pair product. The selected \(x\)-sum is \(T(v+1)^2/(1+v^2)\), so the trace equation is \(2Tv/(1+v^2)+2D=0\). The coordinates \(T,v\) determine each pair of roots étale-locally from its sum and product; the coefficient of \(T\) is a unit. In both cases the divisor is smooth.

These arguments leave only reduced finite trace solutions on every formal branch over the generic target. Where the residual roots are distinct, the matrix equations over any test algebra define spectral projectors, giving a smooth space of orthogonal decompositions of the prescribed ranks over the finite étale trace solutions. This proves actual smoothness there even for nonregular classes. When residual signs collide, restore the original polynomial instead of using projectors on colliding eigenvalues.

## Distinct spectra on all nonzero target blocks

The following facts work for arbitrary GL multiplicities. Fix \(T\ne0\), and let \(L_i\) be independent. As \(L_i\to\infty\), two large roots and two small roots have \(x\) with leading coefficients \(\pm\mathrm i,\pm1\) times \(\sqrt{L_i}\). An integer-weighted sum of the four \(x\)'s that is constant in \(L_i\) must use equal multiplicities in each of the two pairs. If the two resulting multiplicities differ, the sum of the \(x\)'s for one pair would be constant, since the sum for all four is \(2T\). The two-root spectral lemma in the [classical proof](CLASSICAL_ADJOINT_FIBERS.md) excludes this for every nonzero \(T\). This argument works over the algebraic closure of \(\mathbb C(T)\) as well as at fixed \(T\in\mathbb C^*\).

No nonzero block has a multiple root at any solution for a generic target. Suppose block \(i\) does. A repeated root \(u\) satisfies \(T=2x-4/x\), \(x=u+u^{-1}\), by differentiating the rational function \(L_i=-u^2+Tu-T/u+u^{-2}\). Values \(x=0\) never yield a repeated root. Since \(L_i\) is transcendental, \(u\) and \(T\) are transcendental. Each other \(L_j\) is independent over the algebraic closure of \(\mathbb C(u)\). Differentiate the trace equation separately in these \(L_j\). Each block then has constant trace contribution over that field and equal multiplicities \(w_j\) on all four roots. The remaining two roots \(v,v'\) in block \(i\) have product \(-u^{-2}\) and discriminant \(8(u^4+1)/(u^2(u^2+1)^2)\), nonsquare in \(\mathbb C(u)\). Their \(x\)'s differ, because their product is not identically 1. The residual trace and all other equal-multiplicity contributions lie in \(\mathbb C(u)\), so \(v,v'\) have equal multiplicity \(b\). If \(p\) denotes the total multiplicity of \(u\), this block contributes \((p-2b)x+2bT\), regardless of its Jordan form. Consequently
\[
 (1-2\sum_{j\ne i}w_j-2b-j_0)T=(p-2b)x+P-M
\]
where \(j_0\) is the residual reciprocal multiplicity. Comparing \(1/x,x,1\) gives \(p=2b\) and \(1=2\sum w_j+2b+j_0\), impossible because \(p+2b>0\). This argument is independent of the possibility that more than one block initially appeared to have a discriminant.

If \(T\) were transcendental over the full field of target coordinates, independence of all \(L_i\) over \(\mathbb C(T)\) would instead force every GL block to use the same multiplicity \(w_i\) at all four roots. The trace identity would have slope \(1-2\sum w_i-j_0\ne0\), since there is a nonempty GL block. Thus every spectral profile has finitely many possible traces. The conclusions at the generic point hold on a common dense open by finite type and constructibility.

## All classes, including nonregular ones

Here is a one-variable procedure valid for any block sizes. Work over \(k=\mathbb C(L_1,\ldots,L_s)\), or \(\mathbb Q(L_1,\ldots,L_s)\) with geometric points. For each triple \(P+M+2j=r,\ M\) even, form the polynomial in \(T\)
\[
 D_{P,M,j}(T)=
 \prod_{\boldsymbol{\nu}}
 \left((1-j)T-(P-M)-
 \sum_i\sum_{a=1}^4\nu_{ia}(u_{ia}+u_{ia}^{-1})\right),
 \qquad \nu_{ia}\ge0,\quad \sum_a\nu_{ia}=b_i .
\]
The \(u_{ia}\) are the four roots of the displayed quartic. The product ranges over all weak compositions independently in each block. Symmetry and integrality make it a polynomial over \(k\), and finiteness above shows it is nonzero. The product can be formed one block at a time by taking the resultant that adds one spectral sum. For example if \(P(Z),Q(Z)\) encode the two lists of sums, the next list is encoded by \(\mathrm{Res}_Y(P(Y),Q(Z-Y))\) for monic inputs. Take the distinct roots of \(D\) away from \(T=\pm2\). At each, enumerate multiplicities on its actual four separate roots and retain exactly those satisfying (2) with those multiplicities. Only \(T\) is de-duplicated: distinct spectral assignments sharing the same \(T\) are counted separately. This gives every unlifted unoriented packet with specified profile. In particular possible repeated trace roots or special \(T=0\) sign symmetries introduce no overcount.

At \(T=2\eta,\ \eta=\pm1\), no GL discriminant occurs and the fixed-\(T\) trace lemma forces \(b_i=4w_i\) and equal multiplicities \(w_i\) in each block. Put \(w=\sum w_i\). B has no such packet: the residual trace is odd and the required value even. In D the residual dimensions of the \(\eta,-\eta\) eigenspaces are
\[
 p=m+1-2w,\qquad q=m-1+2w .
\]
They must both be nonnegative even integers. The \(-\eta\) space is semisimple. On the \(\eta\) space take all partitions of \(p\) with parts at most three and every even part occurring an even number of times. The polynomial residual equation has precisely the indicated root multiplicities, hence every such orthogonal Jordan form is realized and none other occurs. These packets are added exactly once at each sign. A nonsemisimple solution exists on a generic target precisely in D when every \(b_i\) is divisible by four, \(m\) is odd and \(m\ge2w+3\). The first possible nontrivial partitions are \((3,1^{p-3})\) and \((2,2,1^{p-4})\) at \(p\ge4\). All nonzero target blocks are semisimple throughout.

## Orthogonal orientation, Spin lifts and dimensions

Each above packet gives one orbit in the full orthogonal residual group, with two signed Jordan partitions \(\lambda_\pm\), possibly empty. Off the collision values these are \((1^P),(1^M)\). Let \(h_\pm=1\) if \(\lambda_\pm\) contains an odd part, and zero otherwise. A determinant-reversing centralizer on the signed summand exists precisely when \(h_\pm=1\): in the orthogonal Jordan decomposition the orthogonal multiplicity spaces belong to the odd block lengths. A reflection on one of those spaces has determinant \(-1\) on the full summand. Even lengths give symplectic multiplicity spaces and determinant \(+1\). A nonsign reciprocal pair has connected centralizer \(GL_j\).

If \(r>0\), an unoriented residual packet hence gives two \(SO_r\)-classes when both \(h_\pm=0\), and one otherwise. In \(r=0\) there is just one matrix class. Each such matrix class has two preimages in the Spin Levi up to conjugacy unless *both* \(h_+\) and \(h_-\) equal 1, in which case there is one. To see the latter assertion, a conjugating element interchanging the two lifts must project to a centralizer of the original matrix in the matrix Levi. The unique unipotent lift is fixed by every lift centralizing the base unipotent. The commutator with the semisimple lift is the sign \(\det(a|_{V_-})\) on the \(-1\) eigenspace. In the Clifford algebra the lift of \(-I\) on this even-dimensional summand is its volume element, transformed by that determinant. The other nonsign reciprocal factors have connected general linear centralizers and give trivial commutator. The total determinant condition permits the sign \(-1\) exactly if both signed summands admit a reversing centralizer. All these elements lie in the residual matrix factor of the target Levi and lift to its inverse image. Scalar double-cover multiplication therefore cannot be used blindly. These rules give the weights in the regular table.

For arbitrary packets the dimension of the class is \(\dim K\) minus
\[
 \sum_{i,a}\nu_{ia}^2+j^2+
 \frac12\sum_{\eta=\pm}
 \left(\sum_h ((\lambda_\eta)'_h)^2-
             \#\{\text{odd parts of }\lambda_\eta\}\right).
\]
At collision take \(j=0\). The odd parts are counted with multiplicity. Dimensions and orbit existence use the classical orthogonal nilpotent classification and centralizer formula. [Orthogonal parity and orientation](https://link.springer.com/article/10.1007/s00031-022-09722-y) · [Centralizer formulas, equations (7)–(8)](https://arxiv.org/abs/0812.1571)

## Independent checks and scope

Fourteen regular and five unrestricted residual-profile determinants were evaluated over the integers, using a different finite calculation. Take the companion matrix of the quartic for each spectral trace variable. Its additive action on an exterior power gives the regular spectral sums, and the corresponding symmetric power gives all sums. A Kronecker sum combines the blocks. Exact determinant evaluation and finite differences recover the degree of the trace norm without local expansions. This tests the pole count, including both quadratic and cubic vanishings at infinity. Two full-fiber equalities under the triality automorphism in type D4 also passed. Both maximal Levis related by triality with derived A3 have 54 total classes. In rank two the complete matrix counts for the two maximal Levis of Spin5 are 12 and 10, agreeing under root-length identification with the independent symplectic formulas. [Sage checker](tools/audit_spin_adjoint_block_counts.py) · [Independent all-rank toric degree proof in D](D_ADJOINT_TORUS_DEGENERATION.md) · [Symplectic theorem](SP_ADJOINT_BLOCK_COUNTS.md)

Away from the residual sign collision the generic fiber is smooth even at nonregular classes. At the sign collision Jordan partitions determine geometric points and the [scheme normal form](CLASSICAL_ADJOINT_RESIDUAL_COLLISION.md) determines the actual transverse scheme. The univariate trace procedure keeps shared trace values whenever the sets of eigenvalue multiplicities differ. Literature priority and external review remain unverified.
