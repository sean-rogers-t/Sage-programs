# One critical divisor on both internal F4 rays

**Theorem.** For \(\lambda=d\omega_i\), \(i=2,3\) in Bourbaki F4, \(d\ge1\), let \(\Phi=\chi_\lambda,\ F=D\Phi\), where \(D\) denotes logarithmic derivative. Then \(J=\det D^2\Phi\) is reduced irreducible on the torus. In particular [the Jacobian block criterion](ESCAPE_JACOBIAN_AND_BLOCKS.md) gives primitivity of the actual ordered inverse action of the [Springer–Cayley map](https://arxiv.org/abs/math/0109066), using [Rogers's formula](https://arxiv.org/abs/1701.01538).

This project deduction combines [the E internal-ray determinant method](WALL_DET_INTERNAL_RAYS.md) and [its edge pencils](WALL_DET_INTERNAL_EDGE.md) with a second-layer smoothing test as on [the F4 end rays](WALL_FOLD_F4_END.md). The double bond changes one edge pencil and introduces an extra sign test. The standard representation inputs are highest weight theory and the Weyl character formula. For \(d=1\) we already have [reduced irreducibility](F4_FUNDAMENTAL_MONODROMY.md) from a full-width specialization and smooth point. Take \(d\ge2\) throughout.

## 1. The first layer and smoothing

Name \(p\) the adjacent end of the same length as \(i\), \(q\) the neighbor across the double bond, and \(r\) its adjacent end. Let
\[
 h=-\langle\alpha_q,\alpha_i^\vee\rangle,\quad
 k=-\langle\alpha_i,\alpha_q^\vee\rangle,\quad
 a=[\lambda]_i,\quad b=[\lambda]_p,\quad e=[\lambda]_q
\]
where brackets are **simple-root** coordinates.
\[
 \begin{array}{c|ccccc}
 i&h&k&a&b&e\\\hline
 2&1&2&6d&3d&8d\\
 3&2&1&6d&3d&4d
 \end{array}
\]
On a finite cover split the radial variable \(s=t^{-\lambda/a}\) from the inactive weight-torus coordinates \(w\) for A1 and \(X,Y,Z\) for A2 with \(XYZ=1\), choosing the vector representation on the end \(q\). Write \(h_j\) for a complete symmetric polynomial and
\[
   A=w+w^{-1},\quad B=h_k(X,Y,Z),\quad P=AB.
\]
Then
\[
 \Phi=s^{-a}(1+sP+s^2 Q+O(s^3)),\qquad
 Q=\operatorname{Sym}^2P+
 \begin{cases}
 h_2(X^{-1},Y^{-1},Z^{-1})&i=2,\\
 (A^2-1)h_1(X^{-1},Y^{-1},Z^{-1})&i=3.
 \end{cases}                                                     \tag{1}
\]
Indeed the centered grade-one roots give \(P\), and the grade-two roots give the second summand. This follows by direct enumeration of the 24 positive roots. In the Weyl expansion the first nontrivial shifted numerator term has active grade \(d+1\), by the first reflection of a minimal left Levi coset representative. This gives (1).

After the highest monomial is removed and the radial entry is eliminated, the angular Schur complement divided by \(s\) is
\[
 D^2P+s\left[D^2Q-((a-1)/a)^2 DP(DP)^t\right]+O(s^2).
 \tag{2}
\]
Thus the first active determinant initial is up to monomials and a constant
\[
 \begin{split}
 \det D^2P &= A(A^2 L+4R),\\
 H&=D^2B,\quad g=DB,\quad R=g^t\operatorname{adj}(H)g,\quad
 L=B\det H-R ,
 \end{split}                                                       \tag{3}
\]
by bordering on the A1 entry. In \(H,g\) we use the two logs \(X,Y\), setting \(Z=(XY)^{-1}\). Every factor of (3) descends to the inactive root torus up to a monomial. Write \(K_0=A^2 L+4R\).

The factor \(K_0\) is irreducible on that root torus. Indeed \(L\) and \(B\det H\) are coprime in the A2 weight Laurent ring by direct gcd. Also \(B\det H\) has a simple factor at a zero of \(B\). One quick check for the latter assertion specializes \(X=2\) and tests that the resulting numerator of \(B\) is squarefree of positive degree away from zero and coprime to the specialized numerator of \(\det H\). After coordinate monomials are removed, these gcd tests for \(k=1,2\) are included in the verifier below. They imply primitivity and nonsquare discriminant in the A2 field, since multiplication by \(w^2\) gives a quadratic in \(w^2\) with discriminant \(16B(\det H)R\). This suffices even using the larger A2 weight ring in place of its root ring.

In fact the factor \(A\), irreducible up to a monomial on the A1 root torus, joins \(K_0\) in a **single simple global factor**. Here are the smoothing details. Set \(w=\sqrt{-1}\), \(X=2\), and take \(Y\ne0\) with \(R=0\). Then \(A=K_0=0\). With \(n=(g_2,-g_1)\), we may ensure \(n^t D^2 Q\,n\ne0\), evaluating only in the A2 directions. Indeed at \(A=0\)
\[
 Q=
 \begin{cases}
 -h_2(X^2,Y^2,Z^2)+h_2(X^{-1},Y^{-1},Z^{-1})&i=2,\\
 -h_2(X,Y,Z)&i=3 .
 \end{cases}
\]
For either expression, after taking the derivatives and setting \(X=2\), the numerator of the test is coprime to the numerator of \(R\) away from zero. The latter has degree ten or four respectively with nonzero constant. These are again small direct Laurent tests in the verifier. At such a point \(g\ne0\) and \(D^2P\) has rank two, with kernel \((0,n)\), since its only nonzero entries couple the A1 direction to \(g\). This kernel pairs trivially with \(DP\). Thus (2) has determinant with nonzero radial derivative. If \(A,K_0\) came from distinct factors, their product would have zero derivative there. As always one removes each factor's least radial monomial first. This proves the claim. Denote the simple global factor by \(K\).

## 2. Propagating this factor and identifying possible active roots

Only \(K\) carries a nonmonomial initial at the active valuation, so it is preserved up to units by the inactive Weyl group. Every other factor maximizes at a single vertex throughout the open dominant chamber. Indeed all dominant valuations of positive active cost refine this initial. By [the Newton support formula](WALL_DET_NEWTON.md), raising the active cost by any positive amount raises every distance by that same amount since \(i\) is the only active node. Hence the support function is additive on the sum of these valuation vectors.

Use \(x=t^{-\alpha_i}\), set \(S=1+\cdots+x^d,\ T=S-1,\ M=1+\cdots+x^{h-1}\), and
\[
 \partial=x\,d/dx,\qquad W=S\partial^2 S-(\partial S)^2.
\]
Give \(x\) zero cost, the \(q,r\) letters strictly positive costs, and the \(p\) letter their sum. Write \(z_l=t^{-\alpha_l}\). The two farthest paths are tied. The wall initial is, up to units,
\[
         W T^2 M\left([\lambda]_r^2 z_p+[\lambda]_p^2 M z_qz_r\right).
 \tag{4}
\]
Indeed choose two edge weights, one weight on the \(q\)-path and one on either farthest path in Cauchy–Binet, as in the [E end proof](WALL_DET_END_RAYS.md). The squared determinant gives the squared edge separation and the squared omitted coefficient. These choices exhaust the lowest cost by the path basis of the Newton formula. On the transverse deficits \(p,q,qr\) the respective coefficients in the normalized character are \(T,MT,MT\) by (5) below. The parenthesized factor in (4) is Laurent irreducible and occurs once, by linearity with one unit coefficient. Perturbing to small positive active cost preserves its binomial initial. Thus \(K\) carries it. Active reflection fixes the wall valuation and preserves this unique non-edge factor up to units, so \(s_iK=K\).

Let \(C\) be the normalized product of all remaining factors, with constant term one in the lowering letters. As in the E proof, it has a Weyl-stable orbit hull after centering. This follows from invariance up to units and uniqueness of the maximizing vertex on each open chamber. The inactive Weyl group fixes the highest vertex since \(C\) has monomial initial on the entire first layer. Thus its highest weight is \(l\omega_i\) with \(l\ge0\) integral by edge differences. The centered polynomial is actually invariant, by evaluation at one where \(J\ne0\). If nonconstant, the edge polynomial \(C_0(x)\) has positive degree \(l\). It divides (4) up to units and so its roots belong to \(WTM=0\).

## 3. The first two layers around the active edge

Use \(u=z_p\), and \(v\) the \(q\) lowering letter centered perpendicular to \(r\), so \(z_q=vz,\ z_r=z^{-2}\). Then \(t^\lambda=x^{-a}u^{-b}v^{-e}\). Put \(P_0=z+z^{-1}\), \(P_2=z^2+1+z^{-2}\). We have
\[
 \begin{split}
 C&=C_0(x)+C_p(x)u+C_q(x)vP_0+O((u,v)^2),\\
 f=t^{-\lambda}\Phi&=S+T(u+MvP_0)+V_2+O((u,v)^3),\\
 V_2\big|_{x=\zeta}
       &=-\zeta\left(u^2+(h-1)S_2(\zeta) v^2 P_2\right)
       \qquad (\zeta^d=1,\ \zeta\ne1),
 \quad S_2(x)=1+x+x^2.
 \end{split}                                                       \tag{5}
\]
The linear expansion for \(C\) follows by \(r\)-symmetry, since a \(q\)-lowering projects to a single fundamental label on \(r\), while \(p,i\) project to zero.

For clarity the following are all ingredients of the character calculation. Use \(S_j=1+\cdots+x^j\). Relative to the Levi on \(i,r\), the neighboring grade-one roots give
\[
             (1+x)u+S_h vP_0.
\]
The roots of grade two give
\[
 xM uvP_0+
 \begin{cases}
   x v^2 P_2 & h=1,\\
   x^2 v^2 & h=2 .
 \end{cases}
\]
Add the symmetric square of grade one to obtain the inverse denominator through second order. The Levi numerator divided by the Levi denominator is
\[
 S-uS_{d+1}-vS_{d+h}P_0
       +uvS_{d+1+h}P_0+v^2 S_{d+2h}
\]
to that order. As in the end proof only lengths at most two in minimal coset representatives can contribute. The contributing nonempty words are \(s_p,s_q,s_p s_q,s_q s_r\). Multiplication gives (5) using \(S_{d+j}(\zeta)=S_j(\zeta)\). In particular the pure \(v^2\) coefficient at a nontrivial string root **vanishes** at node 2.

## 4. Curvature roots

A nonzero root \(\xi\) of \(W\) is simple and off the unit circle by the geometric-sum identity in [the E end proof](WALL_DET_END_RAYS.md). Write \(p_0=\partial\log S,\ L_0=T/S\). Then the decisive scalar is
\[
       \Delta=p_0-a+b\,\partial\log L_0+
                             e\,\partial\log(L_0M).
\]
It is nonzero. Indeed put \(n=d+1,\ t_0=S(\xi)/n\). As in [the F4 end proof](WALL_FOLD_F4_END.md) we have
\[
 t_0^2=\xi^d,\quad
 \xi=\frac{1-nt_0}{t_0^2-nt_0},\quad
 p_0=\frac{nt_0-1}{t_0+1},\quad
 \partial\log L_0=\frac1{t_0+1}.
\]
For \(h=1\) this gives
\[
              \Delta=(d+2-11d)(1/2-1/(t_0+1))\ne0.
\]
For \(h=2\) the extra log derivative contributes \(4d\,\xi/(1+\xi)\). Substituting the formulas shows vanishing would imply
\[
                    t_0+t_0^{-1}=\frac{6d^2-2}{5d-1}.
\]
But \(W/x\) is monic integral with constant one, so \(\xi\) and hence \(t_0\) are algebraic units. The rational expression must be integral, forcing \(5d-1\) to divide 44. For \(d\ge2\) this leaves only \(d=9\). There \(W/x\) is coprime to \(S^2-110S+100\), checked by Euclidean division. This proves nonvanishing.

Now suppose \(C_0(\xi)=0\). It is simple by (4). Scale \(u,v\) by a common parameter \(\tau\). The root continues as \(\xi\exp(\tau s_1+O(\tau^2))\) with \(s_1\) polynomial linear in \(u,v\) by (5). The first variation of the determinant forbids this. Specifically use the computation of §2 of [the E internal edge argument](WALL_DET_INTERNAL_EDGE.md), allowing two distinct coefficients \(L_0,L_0M\) in the linear layer. In the log Hessian of \(\log f\) plus the outer square of \(D\log\Phi\), subtract the two respective logarithmic \(x\)-slopes times the \(u,v\) rows from the \(x\) row, with the same column operation. This removes order-one cross entries of the log Hessian by homogeneity in each term. Its remaining \(x,x\) coefficient at order one is
\[
 s_1\partial^3\log S
       +u L_0 \partial^2\log L_0
       +v P_0 L_0 M\partial^2\log(L_0 M).
\]
The other block starts with \(H_1=D^2[L_0(u+MvP_0)]\) in the three logs \(u,v,z\). The vector in the outer square tends to \((\Delta,-b,-e,0)\). Expanding the determinant to first possible order therefore sets the displayed \(x,x\) coefficient equal to
\[
                    -\Delta^2/(B_0^t H_1^{-1}B_0),\qquad
                       B_0=(b,e,0)^t.
\]
The denominator here is a sum of nonzero multiples of \(1/u\) and \(1/v\) over the angular field. This is immediate from the two independent blocks, using \(P_0^2-(z-z^{-1})^2=4\). Thus the right side has a torus pole, impossible.

## 5. Nontrivial lower string roots away from the extra sign

Take \(\zeta^d=1,\ \zeta\ne1,\ M(\zeta)\ne0\). Absorb \(M(\zeta)\) in \(v\). Put
\[
 U=u+v P_0,\qquad V=u^2+\delta v^2 P_2,\qquad c=d/(d+2),\qquad
    \delta=(h-1)S_2(\zeta)/M(\zeta)^2.
\]
By the same order calculation as §3 of [the E internal edge argument](WALL_DET_INTERNAL_EDGE.md), a root of \(C_0\) at \(\zeta\) would give a positive-degree monic factor in \(t\) of the determinant
\[
     \left.\left[tD^2U-D^2V+c(DU)(DU)^t\right]\right|_{\ker B_0^t}.
 \tag{6}
\]
Its coefficients are Laurent in \(z\) and polynomial in \(u,v\). Its root sum is linear in \(u,vP_0\) with constant coefficients.

Indeed scale \(u,v\) by \(\tau\). In the same log Hessian plus outer square, *before* row operations, the \(x\) direction and a direction pairing to one with \(B_0\) give an invertible block. At \(x=\zeta\) its determinant is \(h_0=\partial^2\log S\) and its inverse first diagonal entry \(1/h_0\) at order zero. The other two directions at generic \(x\) start at order one, with determinant divisible by \(T^2\) and vanishing to order exactly two at \(\zeta\) since the restriction of \(D^2U\) is generically invertible. Substitute \(x=\zeta\exp(\tau t\zeta/(\partial T)(\zeta))\). The restricted block starts at order two with \(\zeta(tD^2U-D^2V)\) by (5). Its coupling at order one is only to \(x\), by \((\partial T) DU\), since terms involving \(\partial M\) vanish with \(T\). Using \((\partial T)^2/h_0=-c\zeta\), the Schur complement gives (6). After removing \(\tau^2\) in the determinant, the total order in \(x-\zeta,\tau\) equals two, also the order on the section \(\tau=0\). By additivity this equality holds for \(C\), yielding its initial as a factor of the pencil. Its leading coefficient is constant from \(C_0\), and its next coefficient comes from the first line of (5), proving the requirements.

Set \(z=1\), preserving degree. Write \(R_0=e/b\) and use directions \((-R_0,1,0),(0,0,1)\). The roots are
\[
 \frac{4R_0^2 u^2+12\delta v^2-c(-R_0u+2v)^2}{R_0^2u+2v},
                     \qquad 4\delta v .
\]
The first has a pole at \(u=-2v/R_0^2\) since
\[
           4+3\delta R_0^2-c(1+R_0)^2\ne0
\]
for both nodes. At node 2 we have \((\delta,R_0)=(0,8/3)\) and \(1/2\le c<1\). At node 3 we have \(R_0=4/3\) and
\[
   \delta=1-\frac1{2+\zeta+\zeta^{-1}}.
\]
A zero in the test would give \(36+48\delta=49c\), making \(\delta\) rational. The algebraic integer \(\zeta+\zeta^{-1}\) would then be integral and strictly between \(-2\) and \(2\), hence \(\delta\in\{0,1/2,2/3\}\). The last two values require \(c>1\), while the first gives \(d=72/13\). Thus a monic factor can select only the second root. By degree preservation and the root-sum constraint its sole root on the full pencil must be \(2\delta vP_0\).

When \(\delta=0\), (6) at zero has determinant \(-4R_0^2 u^2 c v^2(z-z^{-1})^2\ne0\). When \(\delta\ne0\), set \(u=0\) and put \(x_+=vz,\ x_-=v/z\). The determinant at the proposed root becomes
\[
                  4 x_+x_- \delta(c-2\delta)(x_+-x_-)^2\ne0.
\]
Indeed equality \(c=2\delta\) would require a nonzero rational \(\delta\), impossible by the same list and \(c<1\). Thus neither possibility occurs.

## 6. The sign at the short internal node

Only \(i=3\) requires this last step. We have shown \(C_0=(1+x)^l\). From (4), \(l\le1\) when \(d\) is odd, \(l\le3\) when \(d\) is even. Keep the active node and \(p\) together, an A2 face. For three homogeneous letters whose successive ratios are the lowering letters \(x,u\), use \(H_j=h_j\) and \(E_j=e_j\).

The restriction of \(C\) to the face, homogenized, is symmetric of degree \(l\). Indeed its centered orbit hull restricts to the triangle of highest weight \(l\) times the vector weight at the active end. The coefficients are symmetric under its A2 Weyl group. Normalize the highest coefficient to one. Its restriction to two letters \(a_1,a_2\) is \((a_1+a_2)^l\). Thus it must be \(E_1^l\) for \(l=1,2\), and \(E_1^3+\gamma E_3\) for \(l=3\).

It divides up to monomials the product
\[
     G\,N,\qquad
     G=H_d^3\det D_{\rm ang}^2\log H_d,\qquad
     N=H_d H_2-H_{d+2}
\]
on the ratio torus. Here \(G\) can be computed with letters \(1,x,y\), \(y=xu\), using the \(x,y\) logs. Indeed give \(q,r\) positive costs. The determinant needs three affinely independent weights on the A2 face and one weight of transverse deficit \(q\), since the \(qr\)-path is strictly costlier. Cauchy–Binet gives the bordered face determinant \(G\) and the first coefficient at \(q\). For this coefficient the inverse denominator contributes \(H_dH_2\), since lowering at the long \(q\) gives the A2 double vector highest weight. The shifted \(s_q\) term subtracts \(H_{d+2}\). These terms follow also directly by retaining the roots at \(q\)-grade one with no \(r\)-deficit. The face of \(C\) is the one asserted since \(C\) already has an orbit hull.

For \(d\ge3\) neither factor is divisible by \(E_1\). Modulo \(E_1\), the recurrence of complete symmetric polynomials gives \(N=-E_3 H_{d-1}\) (the sign is immaterial). This is nonzero for \(d\ge3\), since the generating series is \(1/(1+E_2 t^2-E_3 t^3)\) and every integer at least two is generated by two and three. For \(d=2\) this argument fails since \(H_1=E_1\). We treat that special value separately below.

For \(G\), remove the common factor \(y\). At \(y=0\) this gives \(W S_{d-1}(x)\) by expansion in \(y\), since \(H_d=S+y S_{d-1}+O(y^2)\). At \(x=-1\) it is nonzero for odd \(d\). For \(d=2m\) set \(x=-1-y\). Using
\[
 S(-1)=1,\quad (\partial S)(-1)=m,\quad W(-1)=m(m+1),\quad
 S_{d-1}(-1)=0,\quad S_{d-1}'(-1)=m,\quad S_{d-2}(-1)=1,
\]
the coefficient of \(y^2\) in \(G\) becomes
\[
                        m(m+1)(4-m)-m^2\ne0.
\]
This excludes \(E_1\) for \(G\).

For \(l=3,\ \gamma\ne0\) the candidate is irreducible locally at \(x=-1,y=0\), since its derivative in \(y\) there is \(-\gamma\). It must divide one of \(G/y,N\) locally, since it is coprime to coordinate monomials there. But then its order three on \(y=0\) would exceed either available order. The order for \(G/y\) is at most one as computed above. For \(N\) the two-letter restriction is \(T M\) and gives at most two. Thus when \(d\ge3\) every positive \(l\) is excluded.

### The exceptional test at \(d=2,\ i=3\)

Now \(N=E_1(E_1H_2-H_3-E_3)\) by the same recurrence. Its multiplicity at \(E_1=0\) is exactly one since the second factor becomes \(-2E_3\). Thus only \(l=1\) remains possible.

Keep the B2 nodes \(i=3,q=2\), giving the \(r=1\) letter smaller positive cost than the \(p=4\) letter. The B2 face of \(C\) would then be the normalized spin character. Indeed the active highest weight on this face is minuscule, leaving only the four extremal monomials in the root coset. With letters \(x=t^{-\alpha_3},y=t^{-\alpha_2}\) this is \((1+x)(1+xy)\).

Compute the determinant initial as for the A2 face above, now using as transverse term the coefficient \(L_r\) of one \(r\)-letter and no \(p\)-letter. The normalized face character is
\[
        f_0=1+x+x^2+xy+2x^2y+x^3y+x^2 y^2+x^3 y^2+x^4 y^2 .
\]
At \(x=-1\) its bordered determinant \(f_0^3\det D^2\log f_0\) is \(8y^2(y^2-y+1)\). Also \(L_r(-1,y)=y^2\). For example expand the highest weight \(2\omega_3\) on the B3 subdiagram \(1,2,3\), the exterior cube of its vector representation. Keep terms of deficit one on node 1 to obtain
\[
 L_r=x^5y^3+2x^4y^3+2x^4y^2+x^3y^3+3x^3y^2+x^3y+
                      2x^2y^2+2x^2y+xy.
\]
Thus the required face factor \(1+x\) is impossible.

This completes the determinant proof.

## Checks

Run `sage -python tools/check_wall_fold_f4_inner.py` for the [exact tests](tools/check_wall_fold_f4_inner.py), including the two-layer computations, the extra sign, the scalar test at \(d=9\) and the residual branch calculations used in [the permutation argument](WALL_FOLD_F4_INNER_SYMMETRIC.md).
