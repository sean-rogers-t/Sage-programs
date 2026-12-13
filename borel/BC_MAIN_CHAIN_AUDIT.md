# Checking the unrestricted B,C main-chain argument

This audit concerns the implication in [the main-chain note](BC_MAIN_CHAIN_UNRESTRICTED.md). In particular the hypothesis about persistence of the special edge copies must still be supplied when that edge has positive degree. I checked the changes to the [earlier proof](BC_EDGE_GCD_DETERMINANT.md), with a separate calculation of the additional C root directly in the original Hessian coordinates. The earlier vertex, winding, path-order and single-bond results are inputs here. Everything about the new scale below is a deduction in characteristic zero.

## Independence from the terminal gcd

In terminal rank two use vector letters \(T_1,T_2\), \(x=T_2/T_1,\ z=T_2^{-\delta}\), \(\delta=1,2\) respectively. Under the persistence hypothesis the face product contains \(S(z)S(x^\delta z)\) by exchanging the letters. The factors taken together have polygon the centered signed orbit of \(d\delta(e_1+e_2)/2\), with the usual monomial normalization, \(d=\deg S\). This follows directly by multiplying the two interval polynomials. Reciprocity, guaranteed on the edge by reflection, gives the required symmetry under inversion followed by exchange. Thus the quotient polygon and its \(z\)-degree reversal are exactly the old ones with terminal degree zero. At \(z=0\) the removed product has nonzero constant value, and all the tests near that edge are unchanged.

The terminal label being compatible merely adds a leaf to the blue component. It creates no new red frontier. In the old delayed-cost bound, the relevant divisibility at a long node of C comes from the even long-node coefficients of short coroots, independently of the gcd. With blue terminal, the penultimate C center chosen at the frontier necessarily has an immediate incompatible left neighbor. For noncube order \(d\ge4\) dividing the terminal label \(t\), the only additional phase check in a nonfinal tie would require \(t=2\). In the last tie the ratio has to be rational and negative, so the primitive-conjugate magnitude test forces \(d=4,6\), and both give positive sign when \(d\mid t\). The case \(d\mid 2t,\ d\nmid t\) is already covered by the earlier numerical inequalities, all of which use only those divisibilities and the ordinary height formulas. In B an added blue terminal still gives central Cartan magnitude one at the main center, as required in the old two-arm test.

For the genuine sign at the C penultimate node, all displacement terms of degree two vanish, including on the long end because of its doubled exponent. The linear-motion argument uses only that there is just one vanishing layer. Positive degrees everywhere on the C main chain would make the sign nongenuine. For B the corresponding possibility forces the terminal label odd, giving exactly the old reversal and sign test on the divided face. I found no additional dependence on the terminal gcd in the imported main-chain steps.

## Counting the extra cube root without the moving Hessian frame

Use the notation \(P,t,h,\zeta,x,y_j,z\) of the main-chain note. Put \(e=\epsilon^{1/3}\), so \(y_j=e^3Y_j\) and \(z=eZ\). Write \(D\) for the vector of logarithmic derivatives in the original variables. After removing the common character monomial the Hessian matrix is
\[
 H=D^2 f-a(Df)^t-(Df)a^t+f aa^t .
\]
The vector \(a\) comprises **all** root coordinates of the highest weight. Below \(a'\) omits its \(x\)-coordinate. Put \(E(x)=f(x,0,0)=(1-x^P)/(1-x)\), \(B_*=D_xE(\zeta)=-P/(1-\zeta)\). Take \(x=x(w,y,z)\) from \(f=w\). All the derivatives of \(f\) in this audit are taken **before** the substitution.

First let \(w\) be fixed and small, and write \(x_0=x(w,0,0)\). Two absent angular variables make the corresponding two rows proportional, so determinant support must use all but at most one angular variable. This continues to hold after substitution. Minimum cost \(e^{3(r-3)+1}\) therefore requires squarefree \(z\) times the left variables except one, say \(j\). To extract that coefficient set \(y_j=0\). Subtract \(a_l/a_j\) times direction \(j\) from each other direction \(l\), including \(x\), on both sides of the matrix. Then the principal block at \(x,j\) has determinant
\[
 a_j^2\{f D_x^2 f-(D_x f)^2\}.
\]
Its coupling to the other directions vanishes at the edge. The complementary block is simply the corresponding \(D_kD_l f\), whose linear terms are diagonal \(E(x)L_k(x)y_k\), including \(E(x)L(x)z\) with \(L=1+x+x^2\). Thus the limit after dividing by the minimum power is exactly
\[
 [E D_x^2E-(D_xE)^2]\,(x_0)\ w^{r-2}L(x_0)Z
 \sum_{j\ {\rm left}}a_j^2
       \prod_{k\ {\rm left},\,k\ne j}L_k(x_0)Y_k.
\]
Substitution affects only the edge value of the coefficient because all terms at the least cost have already been counted. The first bracket is a unit and the sum is nonzero at zero for general directions. The simple zero in \(L(x_0)\) gives exactly \(r-1\) roots by preparation.

## Where the extra root goes

The short-coroot pairings on the terminal C2 face are multiples of three. Hence \(f(\zeta,0,z)=0\), and we can write \(f(x,0,z)=E(x)C(x,z)\) near the edge. At \(\zeta\), \(C\) is the ratio of log \(x\)-derivatives. Through degree three its denominator after edge normalization is \(1-z^3\), since the positive terminal arguments are \(z,xz,x^2z\). The numerator through this order is
\(1-\mathbf1_{t=3}(1+2t/P)z^3\) by the first two signed-permutation pairs. Hence
\[
 C(\zeta,z)=1+c z^3+O(z^4),\qquad
 c=1\ (t>3),\quad c=-6/P\ (t=3).
\]
The coefficient of \(z\) for general \(x\) is \(L(x)\). All terms with a left variable in \(f(\zeta,y,z)\) have weight at least six in \(e\). Indeed every numerator term with such support uses an exponent at least two, while the restriction without that support vanishes at the cube. The terms linear in any left variable in \(f(x,y,z)\) therefore vanish at \(x=\zeta\) for every \(z\). At \(z=0\) they are \(E(x)L_j(x)y_j\).

Now take \(w=e^2V\). Then \(x=\zeta\exp(e^2V/B_*+O(e^3))\). Differentiating the preceding expansions gives
\[
 D_{\rm ang} f=O(e^5),\quad D_xD_{\rm ang}f=O(e^3),\qquad
 D^2_{\rm ang}f=e^5V\,\operatorname{diag}(d)+O(e^6)
\]
with
\[
 d_j=L_j(\zeta)Y_j,\qquad d_r=9c Z^3+\zeta L'(\zeta)VZ/B_*.
\]
For example the coefficient of \(z^2\) in \(C\) vanishes at the cube, so its contribution to \(f\) costs at least six. The \(z\) term of \(D_x f\) is \(O(e^3)\) since its coefficient vanishes there. Mixed terms with a left variable cost at least six in \(f\).

Take any fixed angular complement to the height hyperplane \((a')^\perp\). Together with \(x\) it gives an invertible two-by-two block, since the limiting mixed vector is \(-B_*a'\). Its couplings to the height hyperplane are \(O(e^3)\). Therefore the Schur correction there is \(O(e^6)\), and the leading block is simply the restricted diagonal above. In the original coordinates the exact determinant limit is
\[
 \lim e^{-5(r-2)}\det H
   =-B_*^2V^{r-2}\prod_{j\ {\rm left}}d_j
          \left(a_r^2+d_r\sum_{j\ {\rm left}}a_j^2/d_j\right).
\]
This proves the extra nonzero simple root. Its \(Z^{-1}\) coefficient is nonzero over the field of left directions alone. Thus any prepared analytic divisor selecting this root already has a pole in its earliest trace coefficient, even if every later root is selected too. This argument does not use the optional step establishing exact persistence of the main cube copies on the two-node face.


## Remaining scales and exhaustion

I also checked the later scales in the moving frame of the proof. One direct way to verify the delicate coefficient at the joining node is to truncate the C3 numerator on shifted signed letters \((h+P+t,P+t,t)\). Keep left powers through \(h\) and terminal powers through \(t\). The first letter must be one of the first two positive ones and only the last can change sign. The two remaining letters can appear in either order. Writing \(u=y_{r-2}^h,v=z^t\), this gives exactly
\[
  1-x^P-u(1-x^{P+h})-v(1-x^{P+2t})
       +uv(1-x^{P+h+2t}).
\]
Implicit differentiation of the zero at \(x=\zeta\) gives
\[
 [u]\log(x/\zeta)=(\zeta^h-1)/P=b,\qquad
 [uv]\log(x/\zeta)=(2t/P)b .
\]
For \(w=\epsilon^{s-1}V\), the correction \(O(w\epsilon^{1/3})\) in the angular matrix multiplying \(w\) costs strictly more than \(\epsilon\) for every arrival \(s\ge2\). In the zero-level Hessian every term meeting position \(j\) costs at least its arrival. A simultaneous left and terminal term at their common arrival is impossible because the left path would already exhaust the cost before adding the terminal power. Thus an earlier pivot inverse has pole order below \(s\), and both connecting entries to uneliminated positions have order at least \(s\). Schur correction to the latter block has order above \(s\), while its correction involving one mixed column is of strictly positive order. This gives the restricted pencil used in the main proof. Equivalently, in the unmodified implicit tangent basis its extra rank-one term is \(w vv^t\), \(v=a'+a_x\nabla X\). Subtracting a suitable multiple of the mixed direction by congruence exchanges that term for the outer terms displayed in the main proof.

For a nonfinal arrival write \(u_j=a_j^2/D_j\), \(c_j=M_j/D_j\) for arriving positions and \(U\) for the sum of later \(u_j\). Up to scalar the nonzero-root equation in \(V\) is
\[
 U\prod_j(V-c_j)+
   \sum_j u_j V\prod_{k\ne j}(V-c_k)=0 .
\]
In a tie \(U\) is an independent rational coordinate from a later left variable. The two coefficients in this linear expression in \(U\) are coprime since the nonzero \(c_j\)'s are distinct. Its trace has a pole at \(U=-\sum u_j\) unless \(\sum u_j c_j=0\). The only matching powers possible on the two independent variables are \(P_j=2\) and \(t=6\). At these powers both coefficients have the same phase, since the later left layer equals one and the terminal layer coefficient is real. For one arrival the same pole follows directly. Even when the only later position is terminal, fixing the remaining directions and varying \(Z\) realizes the pole since \(D_r\) is a nonzero multiple of \(Z^3\) and the single earlier left arrival is independent of \(Z\). Thus no nonfinal selection can survive as the first selected scale.

A final tie can cancel only with no extra intermediate left variable, hence in C4, and only if \(P_1=t/3=g\). The equality
\[
 (3a_1/a_4)^{2g-2}=6g/P
\]
would require \(g\) odd and at least three. Summing the four dominant vector coordinates gives \(a_4=(13g+2h+3P-10)/2\), \(a_1=4g+h+P-4\). The inequality \(a_4/a_1\le7/4\) reduces to \(2g+3h+P\ge8\). Thus the left side already exceeds \(2g\) at three and grows faster thereafter, whereas \(P\ge3\). The pole persists.

These counts give one root on the extra scale, one per nonfinal arriving position and one less than the number of last positions on the final scale, in total \(r-1\). Simplicity at general directions and preparation therefore account for every small root. For a hypothetical analytic selected divisor, clear powers by \(e=\epsilon^{1/3}\), take its monic prepared equation and rescale by the first nonzero root size among its selected roots. Coefficients of the limiting equation are polynomials in the directions by analyticity before rescaling. Dropping roots at zero then gives a rational subset with polynomial trace at that first scale. The poles just checked exclude it.

I found no gap in the weighted exclusion. This audit verifies that step and its use in the main-chain implication. It supplies no separate proof of the persistence hypothesis on the special edge.

