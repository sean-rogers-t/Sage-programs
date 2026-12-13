# The \(D_6,D_7\) spin boundaries in two \(E_8\) stretches

## Result

The [stretched exceptional theorem](STRETCHED_EXCEPTIONAL_SEPARATION.md) holds also for \(E_8\) at \(i=2,3\), all \(m\ge2\). For the possible \(E_7\) face use the [cubic proof](STRETCHED_E8_CUBICS.md) at node 2 and the empty singular quotient at node 3. Among the signed subdiagrams, \(D_7\) and \(D_6\) half-spin faces can have three or more pins of **each** sign and hence zero Hessian. We exclude competitors at all such points below. The other proper faces are covered by the previous results.

This is a project deduction. There are two issues beyond the [single-facet cubic argument](STRETCHED_CUBIC_SEPARATION.md). Three pins can coexist with **four** of the opposite sign. Also, the growth vector of a competing arc can kill the regular limiting target weight. Thus boundedness of the log gradient cannot be assumed.

## Conventions and coefficients

Keep the [vertex](STRETCHED_VERTEX_SEPARATION.md) and [Hessian](STRETCHED_HESSIAN_SEPARATION.md) notation. In the competing chamber \(v\to v_0\), a general vector annihilated by the real regular limiting weight \(\lambda\). Write \(\Phi=B R\), where \(R\) is the powered input divided by a radial monomial and possibly by an analytic unit. Write
\[
 U=D R,\quad T=D\log B,\quad
 Y=U+RT,\qquad
 U'v+U T^t v+T Y^t v+R T'v=0 .                                    \tag{1}
\]
All size statements refer to a positive Puiseux parameter with complex coefficients. Normalize a scalar \(K\) so \(Y/K\to\lambda\). Thus \(Y^t v=o(K)\), and \(R=O(K)\). Indeed differentiate \(\Phi\) along the arc using the log parameter derivative. Its derivative is the pairing of \(F\) with the source log velocity tending to minus the real growth vector \(w\). Since the target has a pole of order \(A>0\), \(\Phi\) has pole order at most \(A\) and \(R/K\to\lambda(w)/A\). This includes the possibility \(R=0\). If \(\lambda(w)\ne0\) the [triple-pin proof](STRETCHED_CUBIC_SEPARATION.md) calls this bounded log gradient, with actual limit a **real** nonzero multiple of \(\lambda\).

Use orthogonal signed vector log coordinates on the face. Orthogonal radial variables can equivalently be replaced by any independent radial monomial coordinates. In pin blocks we sometimes use \(x_i=\tanh(z_i/2)\) in the centered powered log displacements \(z_i\), absorbing the common nonzero scale into the frame. Then the factors \(\sinh(z_i/2),\cosh(z_i/2)\), up to common units, are \(x_i,1\). The root walls within a block are still \(x_i\pm x_j=0\), even in these analytic coordinates. Here \(D\) means the ordinary differential in these displacement coordinates, and \(v,Y,\lambda\) transform as vector and covectors. In the last equation (1) this adds an error \(O(K\|x\|)\) in the pin rows, from the second derivative of the coordinate change, which vanishes at the origin. Other rows have no such error. It will be negligible in every use. Equivalently these are coordinate expansions of the original log equations.

Here are the required input terms. Write \(u\) for the first powered radial variable, measuring the coefficient of omitted simple root 1. At \(D_6\) also use \(s\) measuring that of omitted root 8. Use independent radial variables, so that at each level coefficients are honest characters or sums thereof in the remaining vector torus on a finite cover. In particular the radial **directions** for log differentiation are proportional to the corresponding fundamental coweights. At \(D_6\) the \(s\)-direction is a root line. At \(D_7\) the radial line is the standard eighth vector coordinate, with the seven finite coordinates the other vector positions in the \(E_8\) root model.

* At \(D_7\), with at least three pins of each sign, write \(t=z+z^{-1}\) in the seventh position, including \(t=\pm2\) for four pins of one sign. The coefficient of \(u\) at the center is \(5\) at node 2 and \(10t\) at node 3, up to the same local units used to normalize the character.
* At \(D_6\) with three pins of each sign, the coefficient at \((u,s)=(1,0)\) in **exponent notation** is nonzero at node 3. At node 2 the angular constant term is \(u s\) times a unit. Its first \(u\)-coefficient before setting the pin displacements to zero has no linear terms and starts at angular degree at least two when \(s=0\).

For the first fact, the \(D_7\) leading term is half-spin, and the level-one Weyl denominator supplies a spin factor from the outside coefficient-one roots. That term vanishes at the pins. The alternating numerator subtracts the character at the sum of the marked spin weight and the spin neighbor of the omitted node. For node 2 this is exterior six, of value \(-5\) by taking the sixth coefficient of
\((1-Z^2)^6(1+tZ+Z^2)\).
For node 3 it is half of exterior seven at this point, since the two halves agree whenever a pin annihilates the signed difference product. This gives \(-10t\). The \(u s\) coefficient for node 2 follows also by passing the seventh position to infinity and removing its highest power. At \(s=0\), the node-2 angular constant vanishes at **every** \(u\)-level. An exact weight check for this last assertion and both leading-level assertions is specified below. Linear terms vanish by the separate even signed symmetries. Choices of central lifts only rescale coefficients at fixed level.

In both ranks arrange
\[
                  R=A_1+A_2+J,\qquad
          A_j=b_j\prod_{i\in j} x_i,\qquad J=u\,Q .
\]
Here \(j=1,2\) indexes the two pin blocks, of sizes \(a_j\). This follows directly from the half-power products and absorption of the common cosh factors. In \(D_7\), \(b_j\) are nonzero constants or units depending only on the remaining unpinned position. In \(D_6\) they are units in \(s\), since this is the same \(D_7\) product with one position going to infinity. The function \(Q\) is analytic, even-signed invariant within each block, so its first block derivatives are \(O(\|x\|)\). This symmetry is preserved by the unit normalization. All string zeros are within blocks, on the pair root lines. In fact opposite signs cannot be joined and there is at most one nonpin. Units and radial monomials remaining in \(B\) have bounded log derivatives of every fixed order in these frames. The pin-normalizing units have zero first angular derivatives at the center.

## The \(D_7\) facet

Write \(h=\max |x_i|\to0\). Let \(p_j\) count vanishing strings in block \(j\). Write \(W_j\) for the Euler vector of its displacements, with entries \(x_i\) on the block. Pair the first equation of (1) with it, obtaining
\[
      a_j A_j+p_j R=O(Kh+|u| h^2).                                 \tag{2}
\]
This uses \(W_j^t T=p_j+O(h)\).

We first prove \(u=O(K)\). When \(Q\) is a unit, substitute (2) into \(R=A_1+A_2+uQ\). This gives the bound. At the possible simple zero of \(Q\) at the limiting position (\(t=0\), node 3), the unused log derivative has bounded \(T\) and a unit derivative of \(Q\). Its equation gives \(u=O(K+|A_1|+|A_2|)\), hence the same bound by (2). In particular
\[
           (1+p_1/a_1+p_2/a_2)R=uQ+o(K),\qquad A_j=O(K).            \tag{3}
\]

### Excluding radial orthogonality

Suppose \(R=o(K)\), so the limiting \(\lambda\) has zero radial coordinate. All seven finite coordinates of \(\lambda\) are nonzero since a second zero would kill a root. From (3), \(uQ=o(K)\) and both \(A_j=o(K)\). If a position is unused and \(Q\) is a unit, the corresponding component of \(Y\) is then \(o(K)\), impossible.

Write \(T_v=T^t v\). If \(Q\) is a unit we have
\[
                             u T_v=o(K)                             \tag{4}
\]
by the radial row of (1), since \(U_u\) in log radial coordinates is \(u\) times a unit, all its derivatives are \(O(u)\), and the radial rows of \(T,T'\) are bounded. In the simple-zero case the unused coordinate has \(U_{\rm unused}/K\to\lambda_{\rm unused}\ne0\), and the first equation forces \(u\) comparable to \(K\). The unused row of (1) gives \(T_v=O(1)\). Indeed the derivatives there involving block products are \(O(K)\) in that row provided the individual first derivatives of \(A_j\) are \(O(K)\). These need a check when vanishing strings are present. We supply a combined Euler estimate below that avoids assuming that individual bound.

For this purpose first pair the kernel equation with each \(W_j\). Write \(V_j\) for the block of the actual normal \(v\), and \(T_j\) for the block of \(T\). By Euler homogeneity,
\[
       a_j R T_j^t V_j
          =(a_j-1)Y_j^t V_j+(a_j A_j+W_j^t D J) T_v+o(K).           \tag{5}
\]
Indeed \(W_j^t U'v\) is \((a_j-1)\) times the block directional derivative of \(A_j\), up to \(O(|u|h+|A_j|)\), including the unit-coefficient variations in unused directions. Further \(W_j^t T'v=-T_j^t V_j+O(1)\) and \(W_j^t T\) is bounded. This proves (5) retaining the entire possibly large multiplier.

In the simple-zero case put \(d_j=\partial_{\rm unused}\log b_j\), bounded. The unused row has
\[
      U_{\rm unused}T_v
       =-\sum_j d_j\big(Y_j^t V_j-R T_j^t V_j\big)+O(K).
\]
This uses only bounded remaining coefficients and \(A_j,u=O(K)\). By (5) the right side is \(O(K)+o(K)T_v\). This proves \(T_v=O(1)\) unconditionally here. Summing (5) divided by \(a_j\) now gives
\(\sum_j (1-1/a_j)\lambda_j^t v_{0,j}=0\).
Both sizes are three. This is impossible by generality, since the unused component of \(\lambda\) is nonzero.

With no unused position, \(Q\) is a unit and the two sizes are three and four. Sum (5) divided by \(a_j\) again. The multipliers on the two sides combine to
\((R-A_1-A_2)T_v=uQ T_v=o(K)\)
by (4), also absorbing the \(D J\) errors. The same extra relation follows. The two coefficients are now distinct, so this too is impossible. This proves \(\lambda(w)\ne0\) over the whole facet.

### Bounded logarithmic gradient, with strings

Now \(R\) is comparable to \(K\), and (3) makes \(Q\) a unit and \(u\) comparable as well. By the radial row of (1), \(T_v=O(1)\). The seven finite components of \(v_0\) are jointly general. We use any triple block. First suppose that block has vanishing strings. Put \(h\) temporarily equal to its own maximum displacement, and \(\delta\) to its **own** deepest string scale. The block of \(U\) starts with the gradient of the nonzero multiple \(b_j C(x)\) of \(C=x_1x_2x_3\), with error \(O(Kh)\). The corresponding rows of \(U'\) start with its Hessian, with errors \(O(K+h^2)\), including the other columns. The reflection argument in the [cubic proof](STRETCHED_CUBIC_SEPARATION.md) gives
\[
                |R|\lesssim (h+|K|)\delta^2,\qquad
                |K|\lesssim h\delta^2 .
\]
This uses only the block in question since all singular denominators there are internal.

If \(K=o(h\delta^2)\), put \(X=\lim x/h\). Then \(\nabla C(X)=0\) by the target equation, so \(X\ne0\) is on a coordinate axis. Dividing the block kernel equation by \(h\) gives \(\nabla^2 C(X)v_{0,j}=0\), impossible. Here \(U_j T_v\) is harmless since \(T_v\) is bounded, and \(T_jY^t v=O(K/\delta)\).

If \(K\asymp h\delta^2\) and \(\delta=o(h)\), project onto the deepest span as in the tighter-wall argument of the cubic proof. The two equations give
\[
        H_E y+L=0,\qquad (H_E+L')v_{0,E}=0.
\]
The possible cross term is absent because \(\delta T_v\to0\). The zero-right-hand-side arrangement lemma again gives invertibility and a contradiction.

Finally if \(\delta\asymp h\), rescale by \((R/b_j)^{1/3}\). The limiting equations on this block are
\[
        \nabla C(X)+L=0,\qquad
                 (\nabla^2 C(X)+L')v_{0,j}=0 .
\]
Identify \(D_3\) with \(A_3\). Its invariant cubic is proportional to the trace-zero sum of cubes (by permutation invariance and uniqueness in that degree). Its vanishing strings form a complete multipartite graph, as in the [node-seven argument](STRETCHED_E8_SEVEN.md). That lemma gives finitely many stationary positions. The kernel matrix sends \(X\) to \(-3L\ne0\), impossible for general \(v_{0,j}\). This handles a triple block with strings even if an opposite quartic block is on a different scale.

### A triple block without strings

Use a triple block without strings when the preceding argument is unavailable. Its \(T_j\) and \(T'_j\) are bounded. If \(U_j/R\) has nonzero limiting vector \(d\), then \(K=O(h^2)\) using that block's \(h\) and \(U_j=\nabla(b_j C)+O(K h)\). Hence
\[
        \nabla C(X)\in\mathbb C d,\qquad
                   \nabla^2 C(X)v_{0,j}=0,\qquad X=\lim x/h\ne0 .
\]
In fact the second equation alone is impossible. The Hessian of this cubic at a general \(v_{0,j}\) is invertible and cubic symmetry exchanges \(X\) and \(v_{0,j}\). Thus only **nonvanishing** of \(d\) is needed.

With all positions pinned, that nonvanishing follows by reality and compactness as before, from \(g=U/R+T\). Suppose instead that one unused variable \(z\) survives and both triples have no vanishing strings, the only remaining case. We check that both limits cannot vanish simultaneously.

Now (2) gives \(A_j=o(K)\), and \(R\sim uQ\). In the unused coordinate the leading \(g\) entry is the log derivative of the product of the limiting angular unit in \(B\) with \(Q(0,z,0)\), evaluated at \(z\). This is a nonconstant rational log derivative on a finite covering torus. Indeed among finite strings there is one joining the unused position to a pin. Its centered string has a nonzero finite zero as a function of the lifted unused position. All factors are Laurent polynomials up to monomials and nonzero constants, including the first inward coefficient. More explicitly any normalization of \(Q\) by a unit here cancels against the corresponding change of \(B\). Thus their angular product has such a zero and cannot be a monomial. The radial log entry of \(g\) has fixed limit determined by the single power \(u\) and the removed radial monomial. It fixes the nonzero proportionality to \(\lambda\). Hence there are only finitely many unused limits.

If both \(U_j/R\to0\), take the unused row of
\[
                           (D g)v=-g(g^t v)
\]
in the original log frame. Its right side tends to zero. On the left, derivatives of the block products in this row contribute zero in the limit even after division by \(R\), since \(A_j=o(K)\) and their pin derivatives are \(o(K)\) by the assumed vanishing. Thus the limiting row is the corresponding row of the log Hessian of the unit product just used, with zero radial component. It is chosen from finitely many possibilities. It must annihilate \(\lambda^\perp\), forcing the entire row to be zero because \(\lambda\) has nonzero radial component.

This is impossible by a mixed derivative with a pin. The inward coefficient is reflection-invariant in each pin block, so its mixed derivative is zero there. Take an **unpowered** pin lift \(\xi\ne\pm1\), possible since otherwise two of the three lifts in a block coincide and give a vanishing string. Write \(Z\) for the unused unpowered position. The mixed derivative of the centered string product comes solely from the two joining roots. The powered terms in the pin first derivative cancel since the powered pin is its own reciprocal. Up to nonzero scalar and an irrelevant constant, the unpowered terms in that derivative give
\[
           \frac{\xi-\xi^{-1}}{\xi+\xi^{-1}-Z-Z^{-1}} .
\]
Its log derivative in \(Z\) is nonzero since \(Z\ne\pm1\) and the denominator cannot vanish at distinct powered positions. This contradiction finishes the facet.

## The two-radial \(D_6\) face

If \(\lambda(w)\ne0\), apply the [triple-pin proof](STRETCHED_CUBIC_SEPARATION.md) directly to the two triples. Its estimates allow several radial variables because all log derivatives of analytic radial coefficients remain bounded and their radial log derivatives tend to zero. The two uses of codimension one there hold. We have the required real limit of \(F/\Phi\). Also \(\lambda\) is outside the angular span because the \(s\)-direction is a root line. Thus the entire joint projection of \(v_0\) is general.

Suppose then \(R=o(K)\). The limiting entries \(\lambda_s,\lambda_u\) are both nonzero. Indeed \(\lambda_s\ne0\) by regularity, and their positive growth combination vanishes. Write \(h=\max |x_i|\) across both triples. The estimates (2) still hold with \(a_1=a_2=3\).

At node 3, \(Q\) is a unit. As before (2) forces \(u=O(K)\), then \(A_j=o(K)\) and \(u=o(K)\). The radial equations cannot give the required nonzero entries.

At node 2 we give more detail because cancellation of the radial leading term cannot initially be excluded. Put
\[
                           H=\max(h,|u|).
\]
The exact constant-term divisibility and pin symmetry give
\[
  R=A_1+A_2+u s\,(\text{unit})+O(|u|h^2),
                  \qquad A_j=O(h^3).
\]
Consequently \(|us|=O(H^3)+o(|K|)\). The same bound holds for the two radial entries of \(U\) since the log derivatives preserve these analytic order estimates. The radial entries of \(T\) are bounded. As \(\lambda_s\ne0\), we get
\[
                    K=O(H^3),\qquad us=O(H^3).                     \tag{6}
\]

Consider each triple separately, now using the **same** scale \(H\). Its expansion has form (3) of the cubic proof, with \(a_j'\), the coefficient of its scalar quadratic term, of size \(O(|u|)\). The pure cubic terms have nonzero fixed limits \(b_j^*\) multiplying \(C=x_1x_2x_3\). Define
\[
 X_j=\lim x_j/H,\qquad \kappa_j=\lim a_j'/(b_j^* H),\qquad
 P_j=\kappa_j X_j+\nabla C(X_j),\qquad
 M_j=b_j^*(\kappa_j I+\nabla^2 C(X_j)).
\]
Here \(x_j\) denotes the entire triple. The block limits of \(U/H^2\) are \(b_j^*P_j\), and
\[
             U'/H\longrightarrow M=\operatorname{diag}(M_1,M_2,0).
\]
The cross derivatives of the \(A_j\) involving \(s\) have the stated vanishing because \(b_j\) is a unit depending only on \(s\). For \(uQ\) use pin symmetry and (6). At least one \(M_j\) is nonzero. If \(h=o(H)\), use the nonzero scalar quadratic coefficient of the first \(u\)-layer at the center, verified below. If \(P_j=0\), a nonzero \(M_j\) has only finitely many possible projective values, by the elementary cubic equations in the [triple-pin proof](STRETCHED_CUBIC_SEPARATION.md). In particular when both \(P_j\) vanish the equation \(M v_0=0\) is impossible for general \(v_0\). With no vanishing strings these are exactly the consequences of (1) and (6).

With vanishing strings take deepest scale \(\delta\le O(H)\), span \(E\), leading logarithmic sum \(L\), derivative \(L'\), and denominator vector \(y\) as in the preceding proofs. Reflection integration gives \(U_E=O(H\delta)\) uniformly because the corresponding Hessians are \(O(H)\) on displacements of order \(O(\delta)\). When \(\delta=o(H)\) it gives more precisely
\[
        U_E=H\delta\, M_E y+o(H\delta),                              \tag{7}
\]
with \(M_E\) acting by scalars on the deepest root components. This uses exact even-signed invariance centered on those walls and the Hessian limit, unchanged on displacements \(o(H)\). From the target equation
\[
                      R/\delta=O(H\delta+|K|).
\]

**If \(|K|\gg H\delta\)** in the sense of divergent ratio, \(Y_E\) leads with \(R L/\delta\). Thus \(L\) is proportional to a nonzero real vector on \(E\). Project the kernel equation onto \(E\) and divide by \(R/\delta^2\), of size \(|K|/\delta\). The \(U'\) and \(U_E T^t v\) terms disappear by the two bounds above. The term with \(Y^t v\) is negligible. We get \(L'v_{0,E}=0\), contradicting the real arrangement lemma.

**If \(|K|\asymp H\delta\)**, then \(\delta=o(H)\) by (6). If \(R=o(H\delta^2)\), (7) shows that every scalar on \(E\) is nonzero by regularity of \(\lambda\). The projected kernel equation now gives \(M_E(I+yL^t)v_{0,E}=0\), impossible since \(L^t y>0\).

Otherwise absorb a nonzero factor into \(\delta\) so \(R/(H\delta^2)\to1\). We obtain
\[
 Y/(H\delta)\to b\lambda,\qquad M_E y+L=b\lambda_E,\qquad
                   (M+L'+(b\lambda-L)L^t)v_0=0,
\]
with \(b\ne0\). These are exactly the final limiting equations of the [Hessian criterion](STRETCHED_HESSIAN_SEPARATION.md), now with the rescaled matrix \(M\). For clarity, a zero scalar on a root component is impossible since there \(L\) would be proportional to a real vector and \(L'\) would kill the projected normal. The radial rows force \(L^t v_0=0\) because \(\lambda_s\ne0\). As in the [stronger rank proof](STRETCHED_E8_CUBICS.md), normalize each component's scalar separately. The finite exceptional set lemma applied to its first matrix forces that matrix to vanish entirely, giving \(L=b\lambda_E/2\). Its pairing with \(v_0\) cannot vanish by generality of the full angular projection. No weighted trace hypothesis on \(M\) is needed.

**If \(|K|=o(H\delta)\)**, we have \(R=O(H\delta^2)\). If this last bound is little-oh then \(U=o(H\delta)\), so \(P_1=P_2=0\) in the block notation above and the kernel equation gives the already excluded \(M v_0=0\).

If \(R\asymp H\delta^2\) in size and \(\delta=o(H)\), normalize \(R/(H\delta^2)\to1\) as before. Equation (7) and the projection of the kernel equation give
\[
           M_E y+L=0,\qquad
             (M_E+L')v_{0,E}=L L^t v_0 .
\]
Pairing with \(y\) gives \(L^t v_0=0\), and again the zero-right-hand-side arrangement lemma gives a contradiction.

Finally suppose \(|R|\asymp H\delta^2,\ \delta\asymp H\). Use the [coupled cubic stationary calculation](STRETCHED_CUBIC_SEPARATION.md) on each participating triple, with its scale \((R/b_j^*)^{1/3}\). The limiting equations are precisely (5) there. Indeed \(Y=O(H^3)\) by (6), so its occurrence in both the target and kernel equations disappears after the indicated scalings, even though \(Y/R\) was never assumed bounded in this case. The mixed terms still use every participating block. That calculation allows arbitrary scalar quadratic coefficients at the scale and uses the joint generality of the two normal projections. It excludes this case as well.

This proves the required separation at both marks.

## Exact checks

~~~sh
sage -python tools/check_stretched_e8_spin.py
~~~

Run with assertions enabled. The checker expands the two full \(E_8\) fundamental characters in the weight lattice, records each weight's omitted-root losses and evaluates the \(D_6\) constant and one pin-direction quadratic derivative at those levels. It also tests the full \(D_7\) first inward coefficient with the seventh position left free. The representative has three negative pins on the first three coordinate positions and three positive ones on the next three. At \(D_6\) all choices differ by signed Weyl permutations and central phase, which preserves levelwise nonvanishing. For the same reason the \(D_7\) checks only require one representative of each assignment up to permutation and the choice of lift. At each \(D_6\) level the central class is fixed because all weight differences there are in the \(D_6\) root lattice.
