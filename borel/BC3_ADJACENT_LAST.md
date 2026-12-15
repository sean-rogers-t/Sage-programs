# The last two nodes in B3 and C3

## Result

Take the irreducible with Dynkin labels \((0,b,c)\), both \(b,c>0\). Write \(l=1\) in B and \(l=2\) in C. Put
\[
       K=lc/2,\quad L=b+K,\quad U=(2L+K)/l,\quad
       q=b+1,\quad r=c+1,\quad h=2/l .
\]
The orthogonal highest weight is \((L,L,K)\). The torus Springer–Cayley critical determinant is reduced irreducible even on the simply connected torus after removing the contracted short-root binomials \(1+t_i^{-1}\) in B with even \(r\). In every other case no factors are removed. There is one interior branch surface, nonconical, with one general fold orbit under the effective deck group. Consequently all the [regular rank-three group conclusions](RANK_THREE_REGULAR_MONODROMY.md) apply to these weights, with the [signed degree and polar counts](BC3_REGULAR_DEGREES.md). This is a deduction for the fixed irreducible, using the [torus trace formula](https://arxiv.org/abs/1701.01538), the Weyl alternant, and the local computations linked below.

The three edge directions at the vertex are \(e_1-e_3,e_2-e_3,l e_3\). Indeed its normal cone is the union of the two chambers exchanged by swapping the first entries. These roots form a root-lattice basis, the first lowerings have coefficient one, and the highest weight has coefficients \(L,L,U\). Use variables \(t_i=t^{e_i}\) where needed on a vector chart or finite cover. Put \(f=\Phi/t^\lambda,\ j=J/t^{3\lambda}\) for the normalized character and logarithmic Hessian determinant of \(\Phi\).

## Fold separation

Use the [regular signed vertex proof](BC3_REGULAR_SEPARATION.md) in this basis. The selected direction has three nonzero entries and is not parallel to any root. The equations for an equal-height vertex competitor are unchanged in this basis. Thus they give exactly one lift or the paired orbit as in that proof. If the competing height is greater than \(2L+U\), a proper face must have a singular zero. Only the axis and diagonal facets are present, since a two-coordinate normal with equal nonzero entries exposes only an edge. The diagonal A2 proof still applies, since it requires a real nonroot target direction and positive shifted gaps. In the B2 or C2 axis calculation the projection of the competing kernel can still be chosen generally in the full angular plane because the leading target has nonzero radial component.

There is one necessary change for an angular triple with a lower numerator of linear order before division by a denominator line. The leading target could now itself be fixed by an angular reflection. Use the following order argument instead. As in that proof, let \(u\) denote the order of the first lower radial coefficient and \(p\) the smallest angular displacement order. Only \(p\ge u\) remains. Use \(s=1/t_1\) radially. After division by the angular line the first lower numerator has nonzero value at the angular point. It has radial gap \(k_1-k_2=1\), in the notation of that proof. Hence \(u=\operatorname{ord}s\). Its exponent in the original character is \(L-1>0\). All terms of the scaled gradient through orders **strictly below \(2u\)** come from that one radial layer. The leading angular cubic contributes only at order at least \(2p\), and all subsequent radial gaps are at least two from the top. Denominator units preserve this assertion, as their multiplication into the leading cubic and its first derivatives cannot lower angular order. The radial entry has exact scaled order \(u\), so the target pole gives \((L-1)u=2L+U\), in particular \(u>1\).

The directional function obtained by pairing the full gradient with the chosen moving kernel has pole order \(2L+U-1\). Its radial derivative in the torus variables is zero by the kernel condition. But through the indicated orders this derivative equals the directional function multiplied by the same nonzero exponent \(L-1\), impossible since \(u+1<2u\). This excludes the remaining possibility. Notice that this reasoning also allows an angular point fixed by the reflection for the entire radial arc.

## Reduction of determinant factors to edges

The vertex argument of [the adjacent A3 proof](A3_ADJACENT_MONODROMY.md) applies unchanged. There is one distinguished global factor, shared across adjacent vertex charts. Its multiplicity is one. Any further factor has a unique minimizing exponent in every vertex cone, and its edge roots must divide both transverse first coefficients of \(j\). The winding argument gives irreducibility on isogenies once irreducibility is proved on the root torus. Use the [local identities](A3_REGULAR_DETERMINANT.md), in particular (2) and (3). We recall that for an edge variable \(x\), transverse variables \(y,z\), and
\[
 f=S_d(x)(1+yL_y+zL_z)+O((y,z)^2),\qquad S_d=1+x+\cdots+x^d ,
\]
the linear term of \(j\) is
\[
           W S_d(a_z^2 L_y y+a_y^2 L_z z),\qquad
 W=S_d^2 D_x^2\log S_d,\qquad D_x=x\partial_x .
\]
At a nonzero root of \(W\) all the angular functions used below are units. The irreducible quadratic initial test applies if
\(\Delta=D_x\log S_d-a_x+\sum_{i=y,z}a_iD_x\log L_i\ne0\).
Here \(a_i\) are the vertex coefficients in the corresponding edge basis.

## Either of the two exchanged edges

Take \(x=t_3/t_1,\ y=t_3/t_2,\ z=t_3^{-l}\). Then \(a_x=a_y=L,\ a_z=U,\ d=b\),
\[
             L_y=S_{b-1}/S_b,\qquad L_z=S_l .
\]
At \(z=0\) the character is the A2 symmetric power \(h_b(1,x,y)\) in the complete symmetric notation. The layer linear in \(z\) is the product of this polynomial with \(h_l(1,x,y)\). Indeed in the Weyl alternant any shifted numerator term outside the A2 Levi costs at least \(r\ge2\) in this radial direction. The roots of first radial order supply precisely the indicated one-row character from the denominator.

### No edge roots at the string critical points

At \(W=0\) put \(H=D_x\log S_b-b/2,\ t=(x+1)/(x-1),\ B=b(b+2)/4\). By the [string identities](A3_ADJACENT_MONODROMY.md),
\[
       H(H+t)=B,\qquad
       \Delta=H(1-L/(b+2))+U(D_x\log S_l-l/2).
\]
For \(L\le b+2\) the real-part signs already exclude zero. For \(L>b+2\) in B use \(D_x\log S_1-1/2=1/(2t)\). Vanishing would force \(Ht=U(b+2)/(2(L-b-2))>(b+2)/2\). Thus \(H^2\) would be real, and \(H\) real since its real part is nonzero. This makes \(x\) real negative by positivity of the string variance on the positive axis. But then \(|t|<1,\ Ht<B,\ H^2<B\), impossible.

In C the last centered derivative is \(4t/(3t^2+1)\). Vanishing would force \(Y=Ht\) to satisfy
\[
  3Y^2-\left(1+\frac{4U(b+2)}{L-b-2}\right)Y+B=0 .
\]
The two roots are positive real by the discriminant and \(U>L\). Thus again \(H,t\) are real and \(x<0\). The same holds for **every algebraic conjugate**. We recall why this gives only two small possibilities. Off the unit circle \(D_x^2\log S_b=0\) is
\[
      x/(1-x)^2=(b+1)^2 x^{b+1}/(1-x^{b+1})^2.
\]
Negative solutions require \(b\) even, and writing \(x=-\exp(2s)\) gives
\(\cosh((b+1)s)=(b+1)\cosh s\). The ratio is strictly increasing for \(s>0\), by log differentiation. Thus negative solutions form just one reciprocal pair. Since \(W/x\) is monic integral with constant one, \(x+x^{-1}\) must be a rational integer at most \(-3\). The boundary \(-3\) occurs at \(b=4\), as follows by the fifth multiple-angle identity. For larger \(b\) the absolute value of the negative sum is strictly smaller than three, since at that fixed positive \(s\), \(\cosh(Ns)/N\) increases for \(N\ge5\) by differentiation. For \(b=2\) the sum is \(-4\). In these two small cases \(|t|=1/\sqrt5,1/\sqrt3\) respectively. But then \(|H(3t^2+1)/(4t)|<b+2\) by \(|H|<\sqrt B\), contradicting the necessary value \(U(b+2)/(L-b-2)\).

### Shared zero of the two transverse coefficients

The only other possible edge root is \(\xi\) of order \(l+1\), with that order dividing \(b\). Indeed adjacent strings have disjoint zeros. Now \(S_b(\xi)=1\). Write \(w=\log(x/\xi)\). The degree-two part of \(\log(f/S_b)\) is
\[
       w(R_y y+R_z z)+H_y y^2+H_z z^2+H_y yz
\]
where
\[
 R_y=-b/(1-\xi),\quad R_z=-(l+1)/(1-\xi),\quad
 H_y=-1/\xi,\qquad
 H_z=[c=1]\begin{cases}-1&B,\\ \xi^2&C.\end{cases}
\]
For the mixed and \(y\) terms use the two A2 layers above. For \(z^2\) use the rank-two face at \(y=0\). In B the root \(xz^2\) cancels the pure second denominator contribution. In C the three factors linear in \(z\) multiply to \(1-z^3\). A shifted last label two supplies the numerator correction \(-(1-\xi^{b+1+2l})/(1-\xi^{b+1})\). These give exactly the stated coefficients.

Eliminating the central pivot \(d=-b(b+2)\xi/(1-\xi)^2\), the initial quadratic determinant up to scalar is primitive linear in \(w\) provided the following is nonzero at \(z=-U^2 R_y/(L^2 R_z),\ y=1\):
\[
           4H_y U^2+4H_z L^2 z^2+H_y(U-L)^2 z
                    -(U R_y-L R_z z)^2/d .
\]
Indeed this is the contraction with \((U,-L)\) after the pivot correction as in A3. Direct substitution, clearing nonzero factors, reduces the tests respectively to
\[
\begin{array}{ll}
 B,\ c=1&16b^5+58b^4+85b^3+28b^2-16b-8,\\
 B,\ c>1& b^4+12b^3-16b^2+(2b^3+20b^2-16b)c+(b^2+8b-4)c^2,\\
 C,\ c=1&16b^5+80b^4+132b^3-141b^2-489b-288,\\
 C,\ c>1&(b^2+29b-96)c^2+24b(b-8)c-96b^2.
\end{array}
\]
The first three are positive in range. In the last \(3\mid b\). At three it is negative. For \(b\ge24\) it is negative at \(c=2,3\) and positive at every \(c\ge4\). For \(b=6,9,12,15,18,21\) its discriminant is not a square (or test the two roots directly). This proves irreducibility of the local initial quadratic and excludes the shared root.

## The single remaining edge

Use \(x=t_3^{-l},y=t_3/t_1,z=t_3/t_2\). Here \(a_x=U,\ a_y=a_z=L\) and \(S=S_c,\ L_y=L_z=C_0=1+\cdots+x^h\). The off-circle test is immediate by centered real-part signs and \(2U-2h L=c\). The only possible edge roots are nontrivial \(r\)-th roots and zeros of \(C_0\).

We give the needed expansion facts. Write \(h_j=h_j(y,z)\). After canceling the top-pair Vandermonde the normalized numerator begins
\[
 1-x^r-(1-x^{r+hq})h_q+(1-x^{r+h(q+1)})yz h_{q-1}+\cdots .
\]
Indeed the three largest shifted vector entries are \(k_1=k_2+1,\ k_2=q+lr/2,\ k_3=lr/2\). Expand the alternating signed determinant by the entries assigned to the first two rows. Assigning \(k_1,k_2\), then \(k_1,k_3\), then \(k_2,k_3\) gives these three terms. Changing the smallest assigned positive entry \(k_3\) to its negative costs \(lr\) further degrees. A sign change in the first pair \(k_1,k_2\) costs at least \(2q+lr\). The remaining denominator besides \(1-x\) is
\[
      (1-x^h yz)\prod_{s=y,z}\left[
      \prod_{i=0}^h(1-x^i s)\ \cdot
      \begin{cases}1&B,\\1-x s^2&C.\end{cases}\right].
\]
If \(S(\xi)=0\) but \(\xi^h=1\), every numerator term vanishes on \(x=\xi\) by pairing the final sign. This occurs only at \(-1\) in B. **Remove this global binomial once** in testing edge roots. In B with even \(r\), the determinant includes the product of the transported short-root factors \(1+t_i^{-1}\), since on each such character zero the log Hessian has rank at most two. The reduced irreducibility assertion applies to the residual determinant after this removal. These components map into root lines and do not change the group. The product has constant term one after vertex normalization and transforms up to units. No other edge in the previous tests lies along a short root.

### String zeros with \(C_0\ne0\)

Take a remaining \(r\)-th root \(\xi\ne1\). Use \(w=f/S'(\xi)\), \(x=\xi\exp X(w,y,z)\) and \(j=B_0+wL_0+w^2 R_0\) as in the [single-edge A3 test](A3_ADJACENT_MONODROMY.md). Write \(X_0=X(0,y,z)\). Its first terms, up to scale, are
\[
 \begin{cases}
 h_q-d yz h_{q-1}+O_{q+2},\
 d=(1-\xi^{h(q+1)})/(1-\xi^{hq}), &\xi^{hq}\ne1,\\
 yz h_{q-1}+O_{q+3}, &\xi^{hq}=1 .
 \end{cases}
\]
In the second case a sign-changed term in the first correction vanishes at \(x=\xi\) as well, since \(\xi^r=\xi^{hq}=1\). The error bounds also follow from \(lr>2\) here (when \(l=1,r=2\) the global root has already been removed). Denote these cases by active and inactive. Put \(m=q\) or \(q+1\) respectively, the initial degree of \(X_0\), and \(k=q\) or \(q-1\), the index of its initial complete symmetric polynomial.

The leading term of \(B_0\) is a nonzero multiple of the result of applying \((D_y-D_z)^2\) to that initial term. For even \(m\) this excludes an extra graph just as in A3, by evaluating at \(z=-y\), since \(L_0\) has linear part proportional to \(y+z\). For odd \(m\) use the degree-\((m+1)\) graph test there. In this situation \(q\ge3\) (inactive \(q=2\) is possible in B at a primitive fourth root, treated separately below). At \(w=0\), the log of \(\mathcal D=x\partial_x f\) has linear term \(C_0(y+z)\) and pure quadratic coefficients \(V\), where
\[
  T=2V/C_0^2=
   \begin{cases}(2\operatorname{Re}\xi-1)/(2\operatorname{Re}\xi+1)&B,\\1&C.\end{cases}
\]
The mixed quadratic term drops out of the contraction because \(a_y=a_z\). Thus with \(K_0=k^2+2k-2\) the same graph calculation requires
\[
 \begin{cases}
     d/C_0=2(K_0 T+(K_0-m)/L)/(m-1)&\text{active},\\
     T=(m-K_0)/(L K_0)&\text{inactive}.
 \end{cases}                                                     \tag{1}
\]
For inactive \(m\ge5\) the right side is rational in \((-1,0)\), impossible. Indeed the only rational real parts of roots of unity are \(0,\pm1/2,\pm1\), and none gives this interval. In active C choose the standard primitive conjugate \(e^{2\pi i/N}\). The left side lies in \([0,1]\) by the sine ratio as in A3. The right side exceeds one.

In active B take \(\theta=2\pi/N\). The left side is
\(\sin((q+1)\theta)/((1+2\cos\theta)\sin(q\theta))\).
For \(N\ge7\) it has absolute value at most one by
\(|\cot(q\theta)|\le\cot(\pi/N)\).
But \(T>1/10\), making the right side greater than one even at \(m=3\). At \(N=4\) the left side is zero while \(T=-1\) and \(L>1\). At five choose instead \(\theta=4\pi/5\), giving \(T>4\) and absolute left side less than three. At six, \(T=0\) and the left side is zero or \(1/2\) for active odd \(q\). Equality at \(1/2\) forces \(L=4(m+2)\), impossible since \(6\mid r\) makes \(L\) half-integral.

In the deferred inactive B case \(q=2,\ \xi^2=-1\), one has \(m=3,\ k=1\). The pure quadratic coefficients of \(\log\mathcal D\) acquire the additional term \(-(1+4/r)\) by differentiating the numerator pair. Thus replace \(T\) by
\[
       T=-1+2(1+4/r)=1+8/r
\]
since \(C_0^2=-1\). The inactive condition in (1) would require \(T=2/L\), impossible because \(L=1+(r-1)/2>2\). This excludes every remaining root with \(C_0\ne0\).

### Vanishing first layer with the string a unit

Now \(\xi\) has order \(h+1\). First suppose \(r\) is not divisible by that order. Then \(S\) is a unit, and the central pivot of its log Hessian is
\(d=(1-r^2)\xi/(1-\xi)^2\).
The logarithm of \(f/S\) begins with
\[
    -\frac{h+1}{1-\xi}\log(x/\xi)(y+z)
       +B_0'(y^2+z^2)+\text{a multiple of }yz,
\qquad B_0'=-[q=2]\frac{1-\xi^{r+2h}}{1-\xi^r}.
\]
The denominator contributes zero to the pure quadratic terms by the displayed product. Eliminating the central pivot gives an irreducible quadratic initial unless
\[
             2B_0'=(h+1)^2/((1-r^2)\xi).
\]
This is the evaluation at \(z=-y\), exactly as for the single A3 edge with its string a unit. In C the two sides are nonpositive and positive respectively. In B multiply by \(\xi\). The left becomes zero or two, the right negative. This excludes these roots.

## The remaining double edge test via a cube

It remains to consider order \(h+1\) dividing \(r\). The common linear edge coefficients vanish to order **two** at \(\xi\). These are the only remaining candidate roots, namely both primitive cube roots in B or minus one in C. Use \(w,X_0,L_0,B_0,R_0\) as in the string test. The same leading \(X_0\) terms hold, active when \(\xi^{hq}\ne1\). In particular \(B_0\) starts with \((D_y-D_z)^2\) applied to \(h_q\) or to \(yz h_{q-1}\), times a nonzero scalar. Write \(E=y+z\). The coefficient of \(w^2\) starts with a nonzero multiple of \(E\). The coefficient \(L_0\) has no linear term. For \(q\ge3\) it also has no quadratic term. Indeed the log of \(\mathcal D\) has at most a mixed quadratic, killed by the contraction, and \(X_0\) has order at least three.

For \(q=2\) in B the initial \(B_0\) is a nonzero multiple of \(y^2+z^2\). A simple graph root is impossible even by degree. A double extra factor must have complementary factor with first part proportional to \(E\), by the linear edge term, contradicting nondivisibility of \(B_0\) by \(E\) at that degree. For \(q=2\) in C the cubic initial up to scalar has the shape
\[
             w^2 E+B' w(y^2+z^2)+K' yz E
\]
with \(B'\ne0,\ K'\ne0\). In fact \(B'=4(-(1+2/r))<0\) in coordinates \(w=f/S'(-1)\), and \(K'=1/S'(-1)>0\). Use the same derivative computation as the last A3 edge, with zero pure quadratic denominator contribution here. The initial excludes a double factor since \(E\) does not divide the \(w\) coefficient. A linear root must be \(tE\), with \(t^2+B't=0,\ 2t^2+K'=0\), impossible.

Assume \(q\ge3\). We use global symmetry to avoid undecided tangent cancellations. Let \(P\) be the product of **all** hypothetical extra factors. It is Weyl invariant up to Laurent units since the distinguished factor is unique. Each vertex has one minimizing exponent of \(P\), and adjacent minima agree across the exchanged edges by the tests already proved. Thus they depend only on the three signs, since all permutations in an octant are connected by these exchanges. The hull is therefore an axis-parallel cube after translation, unless \(P\) is a unit. To see this directly, across a change of a single sign the two minima differ only along that axis, and Weyl symmetry makes all widths equal. The possible roots on the remaining edge give width \(2e\) in vector coordinates, \(e=1\) or two. Indeed the B pair have equal multiplicities by inversion, and in C one step is twice a vector step. Center the cube by a vector monomial. The remaining symmetry multipliers are constants, necessarily one by evaluation at the identity, where \(J\ne0\). Thus \(P\) is a symmetric polynomial of degree \(e\) in each of the three variables
\[
       V_i=t_i+t_i^{-1}-d,\qquad d=-1\ (B),\quad d=0\ (C).
\]
The top coefficient in any two variables is the \(e\)-th power of the third, normalizing by the common leading constant. This follows from the edge roots and widths. In particular as one variable tends to infinity the leading face is a symmetric polynomial in the other two, say \(V,Z\), with top coefficient \(Z^e\) in \(V\) and conversely.

### Width four

For \(e=2\) the face polynomial is
\[
                    V^2 Z^2+\alpha VZ+\beta(V+Z)+\gamma .
\]
Take the chart \(y=0\), so \(V=V_2\) is large and \(Z=V_3\) vanishes simply at the angular root. The restriction \(j(0,z)\) here means the **full** edge-chart determinant evaluated at \(y=0\), still depending on \(x\). It is divisible by \(z\) and after division has a zero of exact multiplicity two in \(x\) at \(z=0\). Up to a unit its two small roots thus come entirely from the displayed face polynomial normalized by \(V^2\).

For active \(q\) evaluation at the fixed \(x=\xi\) gives exact order \(q-1\) after dividing by \(z\). Indeed \(w=O(z^q)\) and the leading term of \(B_0\) there is a nonzero multiple of \(z^q\), by the identities above. The face polynomial at \(Z=0\), divided by \(V^2\), can have finite positive order only one or two. Hence only \(q=3\) remains possible and is treated below.

For inactive \(q\) the numerator has an exact binomial zero on this face because \(\xi^{hq}=\xi^r=1\). Hence \(w=0\) identically at \(x=\xi,y=0\), and \(B_0(0,z)=0\) by its local identity (the log Hessian of \(X_0\) vanishes there). Thus \(\beta=\gamma=0\). On this axis the order of \(L_0(0,z)\) is precisely \(s=\min(q,s_0)\), with \(s_0=3\) in B and four in C. Indeed in \(\log\mathcal D\) the first pure term has coefficient
\[
                    [s=s_0]-(1+hq/r)[s=q]\ne0
\]
by the denominator \(1-z^{s_0}\) and numerator derivative. The contraction preserves this order. Therefore the other small root moves to order exactly \(s-1\ge2\). But \(VZ(VZ+\alpha)\) gives motion of order one or another fixed root. This excludes width four in the inactive case.

### Width two

For \(e=1\) symmetry forces
\[
                   P=V_1V_2V_3+\alpha\sum V_i+\beta.
\]
Its local graph has no linear term in \(w\). Indeed if \(m>3\) the full initial is \(w^2 E\). If \(m=3\) the only remaining case is active C with \(q=3\), whose initial up to scale is \(E(w^2+d'(9y^2-8yz+9z^2))\) with \(d'\ne0\), excluding any linear graph. Thus \(\alpha=0\), since the linear displacement of \(Z\) from this polynomial is proportional to \(\alpha(y+z)\), and \(w\) differs to first order only by a nonzero scalar. In the active case this already contradicts the nonzero evaluation at fixed \(\xi\) on the face above.

In the inactive case \(m=q+1\). If \(\beta=0\), setting \(x=\xi\) gives \(w=O_m\), so \(B_0\) still supplies a nonzero initial and \(P\) cannot divide. Otherwise on this graph \(w\) begins with a nonzero multiple of \(yz\). At \(m=4\) the degree-four \(B_0\) cannot cancel. At \(m=5\) (inactive C with \(q=4\)) the monomial \(y^4z\) in \(B_0\) cannot cancel with \(w^2 E\) and there is no pure cubic in \(L_0\). If \(m>5\), the degree-five part could vanish only if the degree-three term of \(L_0\) were a nonzero multiple of \(yz E\). In B its pure cubic coefficient is nonzero by the preceding axis calculation. In C it is zero throughout degree three. Indeed the only log term below degree four is the mixed quadratic and its contraction is proportional to the square of the difference of the two moving coefficients, vanishing to higher order. Terms coming from \(X_0\) start later. This excludes width two.

### The active C face with \(q=3\)

Here \(r\) is even. Only width four could remain. The order-two product forces \(\beta=0,\gamma\ne0\). The cubic initial above has two opposite linear slopes on \(y=0\), so their sum is zero and \(\alpha=0\). Thus the face would contain both curves \(VZ=d_0\) and \(VZ=-d_0\) for some nonzero \(d_0\).

Here is an exact test on the whole face. Use the C2 character \(f_0\) on that facet, before vertex normalization. Its contribution to the leading determinant vanishes off \(f_0=0\) precisely when the angular Hessian of \(\log f_0\) is singular, by eliminating the nonzero radial height entry. With \(U_j(2\cos t)=\sin((j+1)t)/\sin t\) one has
\[
       f_0=\frac{U_{r+2}(V)U_{r-1}(Z)-U_{r-1}(V)U_{r+2}(Z)}{V-Z}.
\]
Set \(z=1/V\) **only in this paragraph**, \(g=2(-1)^{r/2-1}z^{r+1} f_0\), \(D=z\partial_z\). Compute \(g^4\det D_{\rm torus}^2\log f_0\) by differentiating before putting \(Z=d_0 z\). The leading \(g\) is \(r d_0 z\ne0\) in this sense. The coefficient at \(z^4\) is \(4d_0 r^3(r d_0^2-18)\). At \(d_0^2=18/r\) the even part in \(d_0\) of the coefficient at \(z^6\) is
\[
 -\tfrac13 r^2\left(-84\cdot18^2-192\cdot18r+768\cdot18-432\right)\ne0.
\]
These two coefficients rule out simultaneous vanishing. The [symbolic check](tools/audit_bc3_adjacent_last.py) reproduces the Taylor calculation and other arithmetic in this proof. This eliminates the final candidate factor.
