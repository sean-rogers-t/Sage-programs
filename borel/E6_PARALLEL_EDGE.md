# The edge parallel to the target in the E6 proof

This is the missing boundary argument for the [fixed plane proof](E6_SIGNED_SESSION.md). We give it separately because treating the radial target as comparable to the angular target here would lose an entire family of non-self-dual representations. Everything below is a deduction over characteristic zero. We use the [D5 edge lemma](E6_AXIS_SESSION.md).

## Orders forced by the original fold

Write \(l_i>0\) for the Dynkin labels, \(a=(\lambda,\omega_1)\), \(b=(\lambda,\omega_6)\), with squared root length two. The projected vertices in the basis of projected end roots are the \(A_2\) orbit of \((a,b)\). One is parallel to a polygon edge only for \(a=b=L\), by the reflection formulas and strict dominance. Then \(L\) is integral since the E6 inverse Cartan matrix gives
\[
 3(a-b)=2(l_1-l_6)+l_3-l_5,\qquad
 a+b=2(l_1+l_6+l_2+2l_4)+3(l_3+l_5).
\]
The coefficients of the two end roots detect the class modulo the root lattice. In this balanced case there is no extra effective central lift. We can interchange ends to discuss either kind of edge, and use Weyl symmetry to put the edge at growth in the first end coordinate.

Use a radial variable \(x\) tending to zero, the inverse of the growing letter, and an angular coordinate \(u\) given by the log of the other letter divided by its nonzero limit. Set \(s=-\log x\), so \(\partial_s=-x\partial_x\). Use conjugate linear coordinates on covectors, writing the two gradient entries as \(P_s,P_u\) for the restricted character
\[
                       P=x^{-L}p(x,u).
\]
All the calculations are local, so a nonzero complex or negative real letter presents no problem. Here \(p\) is analytic. In the following \(\operatorname{ord}\) denotes Puiseux order in \(x\), with zero of order infinity.

On the original vertex branch both simple chart variables have order one in the parameter \(\epsilon\), the gradient has pole order \(2L\), and its projective direction varies at first order. The conormal also varies at first order, by its choice \(v_0+\epsilon v_1\). Thus on a putative competing arc with the same gradient and kernel normal, writing \(r=\operatorname{ord}\epsilon\), \(d=2Lr\), we must have
\[
 \operatorname{ord}P_u=-d,\qquad \operatorname{ord}P_s=-d+r,\qquad
 D^2 P\,(1,\eta)^t=0,\quad \operatorname{ord}\eta=r .
 \tag{1}
\]
Here \(D^2P\) is in the \(s,u\) frame. Indeed the leading target is angular and the limiting conormal radial. Both changes of direction are unaffected by constant changes of frame. The competing height is strictly larger than the original height, so \(0<r<1/2\). In particular \(d>r\). Also \(p(0,0)=p_u(0,0)=0\) by (1). Write \(m\) for the order at zero of \(p(0,u)\).

## A small multiplicity lemma

By the Weyl expansion there is an analytic unit \(V\) such that
\[
                   p=V(x,u)u^m+O(x^2).
\]
Indeed the first lower Weyl numerator level is separated by the shifted omitted label \(l_1+1\ge2\). The denominator after the chamber monomial is a unit here, with the identity D4 factors already canceled. The remainder means analytic divisibility, so angular differentiation preserves the estimate.

Suppose \(2\le m\le3\). Put \(q=\operatorname{ord}u\). If \(q\le r\), we have \(mq<2\). The displayed monomial with coefficient \(V(0,0)\) gives the leading log Hessian determinant
\[
             -mL^2 x^{-2L}V(0,0)^2 u^{2m-2}.
\]
This contradicts (1). Hence \(q>r\). Differentiating along the arc by \(x\,d/dx\), with a dot denoting that derivative, gives
\[
 \dot P=-P_s+\dot u\,P_u,\qquad
 \dot P_u=(\eta+\dot u) P_{uu}.
\]
The first right side has negative order \(-d+r\), and the second left side has order \(-d\). Consequently
\[
 \operatorname{ord}p=L-d+r,\quad
 \operatorname{ord}p_u=L-d,\quad
 \operatorname{ord}p_{uu}=L-d-r.
 \tag{2}
\]
For \(m=2\) the last order is zero. But \(p_u\) vanishes at the origin and has order strictly greater than \(r\) along the arc, contradicting (2).

For \(m=3\), solve \(p_{uu}=0\) analytically for \(u=u_0(x)\) near zero. Write \(w=u-u_0(x)\), so \(Q=\operatorname{ord}w>r\). This order is finite by (2). Then
\[
             p=A(x)+B(x)w+w^3 C(x,w),\qquad C(0,0)\ne0 .
\]
Thus \(Q=L-d-r\). Equation (2) forces \(\operatorname{ord}B=Q+r\), since \(2Q>Q+r\). It then forces \(\operatorname{ord}A=Q+2r\), since both other terms have strictly larger order. These are integers whose difference is \(r\), impossible. This argument works for any analytic edge satisfying the indicated small multiplicity and gap conditions.

## The eightfold zero

By the D5 lemma the only remaining real possibility is the negative pin with \(m=8\), where all five retained ordinary labels are odd. If the omitted label too is odd, the Weyl product at doubled arguments gives \(p=u^8 V\) with \(V\) a unit in the **whole** chart. Indeed eight roots project onto the angular simple root, and the residual doubled character is positive on the real edge after removal of its monomial. An arc identically on the pin has zero gradient. On any other such arc the monomial Hessian calculation above works without an order restriction.

Otherwise \(h=l_1+1\) is odd and at least three. We have \(L>h\), already by the first inverse Cartan row. Also \(L\) is **even**. For instance
\[
               3L=4l_1+3l_2+5l_3+6l_4+4l_5+2l_6
\]
is even. By the first two cosets in the D5 lemma the exact form needed here is
\[
     p=U(x,u)u^8+x^h V(x,u)u+O(x^{h+1}),
                    \qquad U_0 V_0\ne0 ,
 \tag{3}
\]
where subscripts zero denote values at the origin. Let \(q=\operatorname{ord}u\), allowing infinity.

* If \(7q<h\), the scaled angular and mixed Hessian entries have orders \(6q,7q\) respectively, with nonzero coefficients from the first term. Thus (1) forces \(q=r<1\). Now \(8q<h+1\), so even the radial entry is led by the first term and we obtain the same nonzero determinant as above. The initial use of the two angular derivatives matters when \(h\) is large.
* If \(7q>h\), \(x^L P_{su}\) has order \(h\) and leading coefficient \((L-h)V_0\). By (1), \(x^L P_{ss}\) must have order \(h+r\), and \(x^L P_{uu}\) order \(h-r\). For \(q\ge1\) the radial entry has order at least \(h+1\), impossible. For \(q<1\) the radial entry has order \(h+q\), with nonzero coefficient from the second term. Hence \(q=r\). The angular entry has order \(h-q<h\), which by (3) is possible only when \(6q=h-q\), again impossible.
* Suppose \(7q=h\). The angular Hessian entry after scaling by \(x^L\) has order \(6q\). The mixed entry has order at least \(h\). Thus \(r\ge q\) by (1). Since \(r<1/2\), this forces \(h=3,\ q=3/7\).

In the last case let \(c\ne0\) be the leading coefficient of \(u\), and write \(Z=U_0c^7/V_0,\ b_0=L-h\). At the predicted orders \(h+q,h,h-q\) the three scaled entries \(ss,su,uu\) have coefficients
\[
 V_0 c(L^2Z+b_0^2),\qquad
 V_0(8LZ+b_0),\qquad
 (V_0/c)56Z .
\]
These follow by differentiating at fixed coordinates before restricting to the arc. If \(r>q\), both of the first two coefficients must vanish by (1), requiring \(7L=8h\). This is impossible for integral \(L\) and \(h=3\). Hence \(r=q\).

The leading determinant condition reads
\[
  56Z(L^2 Z+b_0^2)-(8LZ+b_0)^2=0 .
\]
Cancellation in the angular gradient at order \(h-L\) would require \(8Z+1=0\), where the left side equals \(-(7L-8h)^2/8\). Thus \(d=L-h\). But
\[
          \frac{L-3}{2L}=r=\frac37
\]
would give \(L=21\), contradicting evenness. This finishes the parallel exclusion. It treats the resonant equality of two leading terms and does not assume a generic choice of labels.
