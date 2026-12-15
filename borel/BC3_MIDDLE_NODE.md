# The middle fundamental ray in \(B_3,C_3\)

## Theorem

Take \(G=\operatorname{Spin}_7\) or \(\operatorname{Sp}_6\) over \(\mathbb C\). For every \(k\ge1\) take the irreducible with highest weight \(k\omega_2=k(e_1+e_2)\). Use the [Springer–Cayley map](https://arxiv.org/abs/math/0109066), written \(F=D\Phi\) in log torus coordinates up to the [trace scalar](https://arxiv.org/abs/1701.01538). The center kernel has order two.

* The effective geometric group is the full symmetric group \(S_p\), with \(p\) the effective degree. Upstairs on the \(2p\) inverse sheets take every permutation of \(p\) pairs and every even-total choice of flips. These groups hold on the ordered, unmarked and Lie bases.
* In B, \(p=40k^3\), and the reduced nonconical branch polynomial in ordered linear coordinates has total degree \(120k^3\).
* In C write \(N=2p\). Then
\[
 N=40k^3-6(4k-2)[k\text{ odd}],\qquad
 2\deg\Delta=
 \begin{cases}
      3N,&k\text{ even},\\
      3N+12(4k-2),&k\ge3\text{ odd},\\
      96,&k=1 .
 \end{cases}
\]
* There is one nonconical branch, with a single simple fold generically on the effective torus. All the torus maps here are finite except C at \(k=1\), even though C has degree losses for every odd \(k\).

The \(k=1\) case follows from the [signed exterior theorem](SIGNED_ALL_EXTERIOR_POWERS.md) and [terminal degree calculation](SIGNED_COLUMN_DEGREES.md), so take \(k\ge2\) below. The proof is a project deduction, using standard Weyl character theory and the linked prior results. We make no priority claim.

## Vertices, edges and facets

Use vector torus coordinates \(t_1,t_2,t_3\), reinstating the spin double cover in B and taking the central quotient for the effective torus in C. Put
\[
          h=1\text{ in B},\qquad h=2\text{ in C},\qquad \delta=2-h.
\]
The vector-coordinate weight hull is the signed capped cube
\(\max|u_i|\le k,\ \sum |u_i|\le2k\), with normalized volume \(40k^3\). Its twelve vertices are signed pairs, its square facets fix one signed coordinate at \(k\), and its triangular facets fix the sum in a signed frame at \(2k\).

At \(k(e_1+e_2)\) put
\[
 x=t_1^{-1},\qquad y=t_2^{-1},\qquad z=t_3,\qquad
 t=z+z^{-1},\qquad s=z-z^{-1}.
\]
Write \(f=(xy)^k\Phi\). The expansion is
\[
 \begin{aligned}
 f&=1+A(x+y)+B(x^2+y^2)+Cxy+O_3(x,y),\\
 A&=t+\delta,\quad B=tA,\quad C=A^2+1 .
 \end{aligned}                                                     \tag{1}
\]
Indeed remove the \(e_1-e_2\) and last-coordinate Weyl factors by their Levi alternation. To degrees below \(k+1\) the result is the reciprocal of
\[
       (1-x^h)(1-y^h)(1-xy)
            (1-tx+x^2)(1-ty+y^2).                                 \tag{2}
\]
In the alternating numerator every other contribution costs at least the shifted middle label \(k+1\) in total \(x,y\) degree. This follows by the usual simple-reflection telescoping of shifted weight deficits, or by sorting the three signed entries of \(\lambda+\rho\). Expansion gives (1).

On a triangle the face character up to monomial is the ordinary complete symmetric \(h_k\) in the three reciprocal variables, homogeneous of degree \(k\). On a square the residual character is the rank-two vector row of length \(k\) in the same signed type. Both assertions follow by the exposed Levi rule. Every edge has the simple string \(1+x+\cdots+x^k\) up to monomial in its ratio coordinate. We record more edge data.

### An edge chart

In this subsection rename coordinates
\[
              X=t_3/t_2,\quad Y=t_3/t_1,\quad w=1/t_3,\quad
                   V=w^h .
\]
The normalized character \(f=\Phi/(t_1t_2)^k\) is polynomial in \(X,Y,w\) by the weight inequalities, even in \(w\) for C. Put
\[
 S=\sum_{j=0}^k X^j,\quad T=\sum_{j=0}^{k-1}X^j,\quad
 T_2=\sum_{j=0}^{k-2}X^j,\qquad
 L=X\text{ in B},\quad L=X(1+X)\text{ in C}.
\]
Through degree two in \(Y,V\),
\[
 \begin{aligned}
 f={}&S+T Y+L T V+T_2Y^2+(1+X)(L/X)T\,YV+R V^2+\cdots,\\
 R={}&X(1+X)T\text{ in B},\qquad
 R=X^2(1+X+X^2)T_2\text{ in C}.
 \end{aligned}                                                     \tag{3}
\]
For verification let \(P_j=t_2^{-j}\chi^{(2)}_{j e_1}(t_2,t_3)\) be the normalized rank-two rows. Their generating series is
\[
      \sum_j P_j u^j
       =\frac{1+\delta u Xw}
         {(1-u)(1-uX)(1-uXw^2)(1-uX^2w^2)} .
\]
Setting \(Y=0\) gives \(P_k\). Setting \(w=0\) gives the triangular series. The coefficient of \(Y\) is
\[
                \frac{P_1 P_k-P_{k+1}}{X}.
\]
Indeed expand in the reciprocal of the large first vector coordinate. To first order the Weyl denominator supplies the residual vector character from its roots involving that coordinate (including the short root in B). The numerator correction comes solely from exchanging the first two shifted entries, whose gap is one. It gives the next residual row with minus sign. Changing to \(Y\) gives the indicated \(1/X\) normalization. This proves (3). The equivalent calculation before normalization will also determine the C degree loss.

## The critical divisor is reduced and irreducible on the vector torus

Write \(J=\det D^2\Phi\) and \(j=(xy)^{3k}J\) in vertex coordinates, using the same vertex monomial normalization in the edge chart. These are Laurent polynomials. The normalized determinant uses log derivative operators shifted by the exponents of the removed monomial, twice in each matrix entry. It is nonzero since the derivative at the identity has full rank.

### One factor follows all the edges

In the first chart the lowest degree of \(j\) in \(x,y\) is two, with form
\[
           k^2\big[t(t+\delta)(x+y)^2-(t^2-4)(x-y)^2\big].         \tag{4}
\]
Indeed use \(D_x,D_x-D_y,D_z\), with determinant change of magnitude one, and (1). The first diagonal starts with \(k^2\), and the complementary block starts with the angular Hessian of \(A(x+y)\).

In B this quadratic is irreducible over \(\mathbb C(z)\), since \(t(t+1)\) is not a square there while \(t^2-4\) is. In C it splits. The two directions still belong to one factor. At \(z=i\), \(t\) is a local coordinate. Write \(q=(x+y)/2,\ d=x-y\). Give \(q,t\) weight one and \(d\) weight two. The initial form of \(j\) is
\[
       4k^2d^2+4q^2t\big(k^2 t-(4k^2+8k-2)q\big).                \tag{5}
\]
It is irreducible by the simple \(t\)-factor in its constant term as a quadratic in \(d\). A direct coefficient certificate for (5) is in the checker below. Only degrees through three of \(f\) in \(x,y\) enter, since the constant matrix has rank one and determinant terms use at least two nonconstant entries. For \(k\ge3\) substitute the cubic truncation from (2) with symbolic \(k\) in the shifted Hessian. Use \(D_z=s\partial_t,\ D_z^2=(t^2-4)\partial_t^2+t\partial_t\). For \(k=2\) use the full determinant. This proves (5), including the possibly interfering cubic correction at \(k=2\).

Normalize every Laurent factor to have individual minima zero in \(x,y\), possible for their product \(j\) by (4). Thus there is just one simple factor generically vanishing at \(x=y=0\). In C two such factors would both vanish at the point in (5), which is impossible. In either type every other factor restricts there to a monomial in \(z\) up to scalar. Indeed the coefficients in (4) have no common nonzero root in \(z\).

At either end \(z=\infty,0\), using the edge chart and sign symmetry, the normalized \(j\) has minimum zero in all three chart coordinates. For example at \(w=0\) the coefficient of \(XY\) from (4) is nonzero at \(w=0\) after substituting \(x=Yw,\ y=Xw,\ z=1/w\). Normalize factors again. Along \(X=Y=0\) every other factor still restricts to a monomial in \(w\). It must be a nonzero constant, since the factor of order two in \(X,Y\) already takes the full order and the indicated \(XY\) coefficient is nonzero at zero. Exactly the distinguished factor then vanishes generically along the edge \(Y=w=0\), where the determinant vanishes since the weight columns span only a plane. Switching endpoints of this edge sends
\((X,Y,w)\) to \((1/X,Y/X,Xw)\).
Thus the individual \(Y,w\) minima are unchanged, so the identified factor is shared by the vertex at the other end. By connectivity it is a single global Laurent factor.

Every additional nonmonomial factor would have a nonzero root on some edge. To see this, its original Laurent support has a simultaneous minimizing exponent in each of these three-coordinate charts, by the nonzero constant term after normalization. Between the two charts at the **same** vertex with the signs of \(z\) reversed, this exponent agrees, by the unique monomial at \(x=y=0\). Across an edge both minimizing exponents survive the edge test, since they realize the same minima in \(Y,w\). If they differ there is a nonzero edge root. Otherwise a common exponent realizes all the minima, forcing the support to be a singleton by also using opposite signs.

### Excluding every extra edge root

Use \(D=X\partial_X,\ W=S D^2 S-(D S)^2\). The shifted log exponents in \((X,Y,w)\) are \((k,k,2k)\). The linear part of \(j\) in \(Y,V\) equals
\[
                   k^2 W T(4Y+h^2 L V).                           \tag{6}
\]
It follows from (3) by expanding in the last two directions. A nonzero edge root of an additional factor would have to be a root of \(W T\). These roots are simple and disjoint. The roots of \(T\) lie on the unit circle. For \(W\) use the [string calculation](BC3_LAST_NODE.md), giving simplicity and excluding the unit circle.

At a root \(X_0\) it suffices to show the coefficient of \(V^2\) along
\(Y=-h^2 L(X_0)V/4\) is nonzero. Indeed give \(X-X_0,Y\) weight \(h\) and \(w\) weight one. Then the resulting initial form is linear in \(X-X_0\), with coefficient a scalar times \(4Y+h^2 L(X_0)w^h\). The tested nonvanishing makes this linear polynomial primitive and irreducible. It rules out any second factor meeting the edge there. This reasoning in \(w\) itself avoids any splitting issue after squaring.

Use the frame \(D,D_Y,N=2D_Y-D_w\), with shifts \(k,k,0\). At the edge the first block is
\[
       A_0=\begin{pmatrix}
          (D-k)^2 S&-k(D-k) S\\
          -k(D-k)S&k^2S
       \end{pmatrix},\qquad \det A_0=k^2 W .
\]
On the test line the last diagonal has zero linear coefficient. Put
\(b=h^2 L/4,\ c=h+h^2/2\), evaluated at the root. By (3) the leading off-block column divided by \(V\) is
\[
         B=\binom{-(D-k)(2bT+hL T)}
                         {-2bT+kc L T}.
\]
Hold \(b\) constant when differentiating here.

At \(T=0\) one has \(X^k=1,\ S=1,\ T_2=-1/X\) and
\[
                    (DT)^2/W=-k/((k+2)X).
\]
The Schur complement coefficient at \(V^2\) becomes
\[
            16b^2 T_2+4h^2 R-c^2 L^2(DT)^2/W.
\]
In B it is \(X(-1+9k/(4(k+2)))\ne0\). In C it is
\[
          16X\left(-(1+X+X^2)-\frac{2}{k+2}(1+X)^2\right).
\]
A zero would force \(X+X^{-1}=-(k+6)/(k+4)\), impossible for a rational algebraic integer.

At \(W=0\), \(A_0\) has rank one with its last diagonal nonzero. The coefficient in the full determinant can vanish only if \(B\) is in the image of \(A_0\). This gives
\[
       -D\log T-\frac{2}{2+h}D\log L
            +\left(1-\frac{h}{k(2+h)}\right)D\log S
            +\frac{h}{2+h}=0 .                                    \tag{7}
\]
To check it put \(X=e^{2v},\ p=k+1\). At a nonzero root of \(W\) one has \(\sinh(pv)=\eta p\sinh v,\ \eta=\pm1\), with \(v\) neither real modulo \(i\pi\) nor purely imaginary. Put \(c_0=\cosh v,\ d_0=\eta\cosh(pv)\), and
\[
 f_1=(pc_0-d_0)(d_0-c_0),\qquad
 f_2=p(c_0^2-1)-c_0d_0+1 .
\]
Using \(T/S=e^{-v}\sinh(kv)/\sinh(pv)\) in (7) gives respectively
\[
 f_1+3(p-1)f_2=0,\qquad
 c_0(f_1+2(p-1)f_2)+(p-1)(c_0^2-1)(pc_0-d_0)=0.
\]
The resultants against \(d_0^2=p^2(c_0^2-1)+1\) are
\[
 -4(c_0^2-1)(p-2)^2(p-1)^2,\qquad
 -(c_0^2-1)(p-1)^2\big(p^2-1-8(p-2)c_0^2\big).
\]
Since \(p\ge3\), either would require \(c_0^2\) real positive. This would put \(v\) in one of the excluded sets. All edge roots are excluded, proving irreducibility and reducedness.

## The singular faces

Triangles are smooth by the complete-row theorem in the [face classification](FACE_NONDEGENERACY_CLASSIFICATION.md). There too the rank-two B rows and even C rows have smooth zeros. For odd C we need the actual singularities. With \(X=u+u^{-1},\ Y=v+v^{-1}\) the residual row is
\[
      f_k=\frac{U_{k+1}(X)-U_{k+1}(Y)}{X-Y},\qquad
      U_j(2\cos\theta)=\frac{\sin((j+1)\theta)}{\sin\theta}.
\]
This is the rank-two Weyl determinant with monic \(U_j\). Here \(U_{k+1}\) is even, with simple interior derivative roots by Rolle. At those roots its value squared is
\[
       \frac{(k+2)^2}{1+((k+2)^2-1)\sin^2\theta}.
\]
It determines \(X^2\) and never equals the squared endpoint value. Thus distinct coincident critical values on the original tori arise just at the two opposite endpoints and at opposite nonzero derivative roots. The diagonal divided difference cannot give a singularity, since a zero there comes from a simple derivative root with unramified coordinates. Every listed zero is a node, by the two nonzero pure second derivatives and zero mixed derivative. The count per square facet on the vector torus is
\(Z=2+4(k-1)=4k-2\).

## A fold at the vertex

Return to (1). Prescribe a projective log normal represented by
\[
 v=(1+\epsilon/(2k),-1+\epsilon/(2k),c),\qquad K=k/(2k-1)
\]
with general \(c\). Write \(g=(xy)^k v\cdot F\). Use \(D\) for log differentiation with the indicated variable or direction. The kernel equations are
\(D_xg=D_yg=k g,\ D_zg=0\).
At \(x=\epsilon X,\ y=\epsilon Y\) one has
\[
       g/\epsilon=1-(A-cs)X+(A+cs)Y+O(\epsilon).
\]
Away from \(H=A^2-c^2s^2=0\), the first two limiting equations are nonsingular linear equations with solution
\[
         X=K/(A-cs),\qquad Y=-K/(A+cs),\qquad
                  g/\epsilon\longrightarrow -1/(2k-1).
\]
Eliminate them by stationarity of \((XY)^{-k}g/\epsilon\). Its stationary value in \(X,Y\) at the limit is a nonzero multiple of \(H^k\). Thus the remaining equation at the limit is
\[
                    D_z H=2s((1-c^2)t+\delta)=0.
\]
Choose \(t=-\delta/(1-c^2)\), giving simple roots with \(s\ne0\). Each solution lifts uniquely. Now \(F\) has pole order \(2k\) with direction \(\lambda\), and \(v\cdot F\) pole order \(2k-1\). This will distinguish our nonconical branch.

For clarity we verify the fold condition. The coefficient at order one in \((xy)^kD_v^3\Phi\) is
\[
       -(X-Y)(A+3c^2t)+(X+Y)(3c+c^3)s .
\]
It is nonzero generically, witnessed in B by \(t=1,c^2=2\), and in C by \(t=0,c=2\). In the shifted log Hessian take the minor in directions \(D_x,D_x-D_y\). The first diagonal starts at \(k^2\), the mixed entry has zero constant, and in B the second diagonal has nonzero linear coefficient \((X+Y)A\) generically.

In C we need the next order. Here \(X=Y=-K/(cs)\). Write \(t=t_1\epsilon+\cdots\) and denote the second coefficients of \(x,y\) by \(p,q\). The order-two kernel equations from (1), after the first-order solution, give
\[
 p+q=0,\qquad p-q=\frac{2t_1 X}{cs},\qquad
 2ct_1 X-s(p-q)+\frac{sX}{K}+6cs^2 X^2=0.
\]
Consequently \(t_1=sc(3K-1/(2K))/(c^2-1)\ne0\). The second diagonal is \(2t_1 X\epsilon^2+O(\epsilon^3)\), and the mixed entry is \(O(\epsilon^2)\). This proves rank two also here. The checker below verifies these jet tests independently at one normal for symbolic \(k\).

The nonzero cubic along the kernel gives a simple fold. Varying the normal fills a dense subset of the critical divisor, since at corank one the normal is recovered and its projective parameters are independent. Hence there is just one divisorial branch. Its general points avoid escape by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md), since a nonzero normal pairing excludes a conical image. At any competing critical point over such a general point the same kernel equation holds by log Hessian symmetry and characteristic-zero separability on the divisor.

## All competing inverses

We may follow other critical points over this branch in Puiseux series as \(\epsilon\) goes to zero with general \(c\). Use signed permutations for their growth frames, keeping track of the original leading target direction \(a=e_1+e_2\) and general limiting normal \(v_0=(1,-1,c)\) in \(a^\perp\).

The maximum weight growth height is at least \(2k\). Strict inequality would give a zero of the leading face gradient, hence a singular face zero by positive radial homogeneity. This is possible only at the nodes above. There the limiting normalized Hessian has invertible two-dimensional angular block and just the radial kernel, impossible for general \(v_0\). Thus height is \(2k\). In each chart \(g\), the support pairing divided by its leading vertex monomial, has exact order one.

* **Square facet.** Just one coordinate escapes with pole or zero order two. Its log derivative on \(g\) has order at least two in the inverse-pole chart, since the monomial of growth \(2k\) was removed. The kernel equations require it equal \(k g\), impossible.
* **Triangle.** All three positions have equal absolute growth. Orient the triangle in its positive frame. If \(a\) pairs to zero with that radial vector, the triangular character must vanish. The target is a signed difference, so its missing coordinate derivative vanishes too. Only finitely many angular points are possible. Normalize one supported reciprocal variable to one. Then the monic \(h_k\) in the missing variable has a multiple root, which cuts out finitely many values of the remaining variable since specializing it to zero gives a simple string. At each candidate the leading Hessian cannot kill general \(v_0\). Indeed the radial direction itself is in \(a^\perp\) and maps to a nonzero multiple of the leading target by homogeneity.

  Otherwise the direction is parallel to a vertex. Divide by that vertex monomial and take the two corresponding reciprocal ratios \(u,w\), with the third normalized to one. The residual triangle polynomial is
  \[
    h_k(u,w,1)=\frac{S_{k+1}(u)-S_{k+1}(w)}{u-w},
        \qquad S_j(X)=1+\cdots+X^j .
  \]
  Its angular derivatives must vanish and its angular Hessian must kill the angular projection of \(v_0\), with both entries nonzero. Indeed the subtracted vertex direction kills \(v_0\), and \(v_0\) projects generically to the angular plane by radial nonorthogonality. For distinct \(u,w\) the mixed derivative is zero at stationarity. Thus both pure second derivatives must vanish, so the secant line agrees with \(S_{k+1}\) through second derivative at both ends. Multiplying the difference by \(X-1\) would give \(X^{k+2}\) plus a quadratic with two distinct nonzero triple roots. Its second derivative would force their \(k\)-th powers equal, and then its first derivative forces the points equal. At \(u=w\), stationarity says \(S_{k+1}''=0\), which implies \(S_{k+1}'''\ne0\) by differentiating the string identity three times. The divided difference then has invertible Hessian.
* **Edge.** The only signed pairs in the span of its two endpoint directions are their parallels and the parallel to their difference. For the difference, the nonzero radial height forces the edge string \(S\) to vanish. For a parallel endpoint, divide by that endpoint monomial. Then \(D S=0,\ S\ne0\). In either case \(W=S D^2 S-(D S)^2\ne0\), by simplicity of the string and of its derivative roots (differentiate the string identity). Thus the edge Hessian has full rank on the endpoint span. Its kernel cannot contain general \(v_0\).
* **Vertex.** The leading target forces the original vertex or its opposite. Inverting allows the same kernel test at the original vertex, with target sign reversed. If the remaining third coordinate escapes, orient it to grow, changing at most the sign of \(c\). In the chart of (3), \(X,Y,w\to0\). The kernel equations for \(X,Y\) require their log derivatives of \(g\) to equal \(k g\), of order one. Their linear coefficients are nonzero for general \(c\) since \(f=1+X+Y+\cdots\) and all extra terms involve \(X\) or \(Y\). Thus \(X,Y\) each have order one. This contradicts height \(k(\operatorname{ord} X+\operatorname{ord} Y+2\operatorname{ord} w)=2k\).

  With the third coordinate finite nonzero, (1) gives orders at most one for \(x,y\) by the same derivative equations. Their sum is two, so both have order one. In the limiting kernel equations each of \(A\pm cs\) must be nonzero since \(g/\epsilon\) has nonzero limit. Hence the previous stationary analysis applies. The alternatives \(t=\pm2\) cannot match the leading target even up to sign. Indeed \(XY=-K^2/H\), and \(H\) for our choice is nonconstant in \(c\), whereas those two values are constant. At the chosen \(t\) both possible signs of \(s\) have the very same leading scalar, excluding the opposite vertex.

In C the two signs are related exactly by center translation, by uniqueness since it negates \(z\) and \(x,y\). In B compare the next coefficient in the support pairing. With the common prefactor \((XY)^{-k}\epsilon^{1-2k}\) using limiting \(X,Y\), the coefficient at first order in parentheses is
\[
  (1-1/(2k))A(X+Y)+(-2B+csB')X^2+(2B+csB')Y^2+csC'XY
\]
where primes differentiate in \(t\). The displacements contribute zero by leading stationarity in all three variables. This coefficient negates when \(s\) reverses and \(X,Y\) go to \(-Y,-X\). It is nonzero at \(t=1,c^2=2\) for all \(k\ge2\), as checked over a cyclotomic field below. This proves one fold on the effective torus.

## Degrees and groups

With smooth proper faces, finiteness and vector degree \(40k^3\) follow from the face theorem. For odd C, \(k\ge3\), take a square facet with reciprocal escaping position \(u\), and set
\[
 R=u^k\Phi=f_k+u g_1+\cdots,\qquad
                    g_1=f_1 f_k-f_{k+1}.
\]
This is the unnormalized first-order calculation of (3). At every node \(g_1\ne0\). At the endpoints this is immediate from the odd \(U_{k+2}\). At opposite nonzero derivative roots use the recurrence and
\[
 (X^2-4)U_{k+1}'=(k+1)XU_{k+1}-2(k+2)U_k.
\]
They give \(U_{k+2}(X)/X\ne0\) since \(U_{k+1}\ne0\).

For bounded targets \(\eta\), the angular and radial equations are
\[
 D_{\rm ang}R=u^k\eta_{\rm ang},\qquad
             -kR+uR_u=u^k\eta_0
\]
using the reciprocal orientation on the last output. The angular equations force node displacement \(O(u)\) and then the radial left side starts with \((1-k)u g_1\), impossible. This rules out all bounded escape by the face argument. The maps are proper by the valuative criterion, hence finite by affineness. Perturb the character by a general Laurent polynomial on the same hull, so all proper faces become smooth. For a general target any loss of the full perturbed count can occur only at those same original nodes. The displayed equations there have invertible full Jacobian in ordinary boundary and angular coordinates, and perturbation moves the radial equation off zero at the moving angular solution on \(u=0\) by a general face value. Thus each node loses one inverse. The six squares give the degree stated.

Take now a generic ray of outputs \(L b\) as \(L\to\infty\). When the face gradient is nonzero it realizes a generic target direction. The radial scaling supplies arbitrary nonzero size, so only facets can do so, and their scaled gradients are generically étale in all variables. Equivalently normalize the radial coordinate by its leading power of \(L\) and use separability of the dominant leading map. This gives growth \(L^3\) for the log Jacobian. When the face gradient vanishes we are at one of the C nodes, and \(A=u^k L\to0\). Node displacement is \(O(u+A)\) and
\[
               A b_0=(1-k)u g_1+O((u+A)^2).
\]
Thus \(u\) has size \(q=L^{-1/(k-1)}\). Put \(u=qW\), and write angular log displacement as \(qZ'\). The scaled map \(F/L\) has leading radial coordinate \((1-k)g_1 W^{1-k}\), while its angular part is affine invertible in \(Z'\) at fixed nonzero \(W\) by the node Hessian. All \(k-1\) solutions lift uniquely. Their log Jacobians grow as \(L^3 q^{-2}\), from rescaling the two angular derivatives. This adds two to the growth exponent per node.

By finiteness the vector-coordinate Jacobian norm is polynomial and supported just on the one reduced branch. Its exponent there is one in B and two in C by the separated simple folds and the effective degrees. Comparing generic growth gives exactly the stated branch degrees.

Apply the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). It gives every effective permutation and all even-total flips upstairs. Central pairs commute with all continuation. In the finite situation the fold meridians already force zero ordered total. To include Weyl return, the torus product of the effective inverses is constant because norms of units under the finite map are units, and is Weyl-fixed. In C this forces identity by the Cartan column gcds on the adjoint torus. In B every vector component is also one by the following test. Specialize to a general coordinate zero wall, off the nonconical branch. Its sign reflection pairs reciprocal entries. For the possible fixed minus signs, restrict the two remaining outputs at a fixed \(-1\) in that position. The first output vanishes identically there by reflection. The two-dimensional restricted map is inversion-odd, so the number over a general target is even by the [inversion parity lemma](SIGNED_STABLE_DEGREE_LIFTS.md), including zero if nondominant. Thus in both cases the effective product has Weyl-fixed lifts. Multiplying one lift from each pair detects total parity, which remains zero. Regular semisimple conjugation gives the same unmarked group on the Lie base.

## Checks

~~~sh
sage -python tools/check_bc3_middle_node.py
sage -python tools/check_bc3_middle_node.py --full
~~~

Run in this directory with assertions enabled. Besides the symbolic tests indicated in the proof the script compares the vertex, corner and edge identities with full Weyl determinants for \(2\le k\le5\), checking irreducibility in the rational trace-coordinate ring in those examples. It also computes direct inverse lengths in vector coordinates at target \((3,5,17)\) by squared trace equations. All target entries are nonzero, so each trace solution recovers exactly one vector inverse with the prescribed outputs. Both double columns give 320. The slower full option also checks 1020 for the C triple column, including the predicted degree loss. These tests passed. The proof of Laurent irreducibility over \(\mathbb C\) and the generic degree use the arguments above.
