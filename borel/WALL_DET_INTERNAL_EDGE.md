# Removing active edge factors on the internal E rays

This proves the active-label step of [the internal-ray determinant theorem](WALL_DET_INTERNAL_RAYS.md), using §§1–3 of that note. Write \(x=t^{-\alpha_i}\) at the active node. We have a putative extra factor \(H_*\) whose orbit hull can have nonzero Dynkin labels only at \(i\) and its neighbors \(j\). We must show that \(H_*\) restricted to the active edge has no nonzero root, hence that its label at \(i\) is zero. The result is a project deduction. The [finite input checker](tools/check_wall_det_internal.py) verifies the listed diagram and discriminant tests.

## 1. First and second layers on the active edge

Retain the notation \(S=1+x+\cdots+x^d\), \(T=S-1\), \(\partial=x\,d/dx\), \(W=S\partial^2S-(\partial S)^2\). By the edge initial in the [end-ray argument](WALL_DET_END_RAYS.md), the only candidates are the nonzero roots of \(W\) or \(T\).

Deleting all neighbors and the active node leaves, on each arm \(j\), a residual diagram, possibly empty. Let \(\nu_j\) be the sum of the fundamental weights on that diagram at the attachments to \(j\). Set \(P_j=\chi_{\nu_j}, Q_j=\chi_{2\nu_j}\), both one for an empty residual diagram. These symbols in this note refer to the **smaller residual diagram**. Each \(P_j\) is minuscule, possibly on a product. Use the centered letters \(u_j=t^{-(\alpha_j+\nu_j)}\) and the residual torus variables, independently with \(x\) on a finite monomial cover. Put \(U=\sum_j u_j P_j\). Write
\[
 a=\langle\lambda,\omega_i^\vee\rangle,\qquad
 b_j=\langle\lambda,\omega_j^\vee\rangle,\qquad
 \sum b_j=2a-d.
\]
The highest monomial is \(x^{-a}\prod_j u_j^{-b_j}\) by orthogonality.

First the extra polynomial has expansion
\[
       H_*=H_0(x)+\sum_j H_j(x) u_j P_j+O(u^2).                 \tag{1}
\]
Indeed its centered version is Weyl invariant and its highest weight has zero projection to the smaller diagrams. At linear order in \(u_j\), all projected weights lie below \(\nu_j\) in root order, so invariance and minimality of a minuscule weight in its coset imply (1).

Now put \(f=t^{-\lambda}\Phi\). We have
\[
 f=S+T U+V_2+O(u^3),\qquad
 V_2(\zeta)=-\zeta\sum_j u_j^2 Q_j\quad
                 (\zeta^d=1,\ \zeta\ne1),                       \tag{2}
\]
where \(V_2\) denotes the quadratic layer. The linear term follows from the edge path and minuscule property. For a single arm the [second-layer calculation](WALL_DET_END_RAYS.md) applies verbatim to the retained diagram consisting of that arm and \(i\). The necessary identities are these. Roots of grade one at \(j\) give \((1+x)P_j\), and roots of grade two give \(x(\operatorname{Sym}^2 P_j-Q_j)\), omitting the indicated \(u_j\)-powers. Also \(\bigwedge^2 P_j\) is the sum of the characters of highest weights \(2\nu_j-\alpha_l\) for the residual attachments \(l\) to \(j\). The checker verifies all three by direct multiset comparison. For two different arms \(j,k\), roots using each neighbor once and no others give \(xP_jP_k\), also checked there. The Weyl numerator through total neighboring grade two uses only length at most two among minimal coset representatives for the retained Levi (the isolated \(i\) and the residual diagrams). Indeed every prefix root in a reduced word lies outside that Levi and contributes positive grade. In mixed grade only \(s_j s_k=s_k s_j\) contributes from length two. At \(x=\zeta\), the total mixed coefficient after stripping \(P_jP_k\) is thus
\[
              ((1+x)^2+x)-2(1+x)^2+(1+x+x^2)=0.
\]
Here the first term is from the denominator, the second from the two length-one terms, and the last uses the shifted highest label \(d+2\) at \(i\) after subtracting \(\alpha_j+\alpha_k\). This proves (2).

## 2. The curvature roots

As in the [end-ray calculation](WALL_DET_END_RAYS.md) set
\[
 p=\partial\log S,\qquad L=T/S,\qquad h_0=\partial p.
\]
Near a nonzero root \(\xi\) of \(W\), simple and off the unit circle, \(S,T\) are units. Here and below substitute \(u_j=\delta v_j\) with independent directions \(v_j\), and write \(U=\sum v_jP_j\) after stripping the parameter. In the rest of this note \(D\) takes log derivatives in the \(v_j\)'s and all residual letters, unless an \(x\)-direction is explicitly included. Use \(b\) for the covector with entries \(b_j\) on the \(v_j\)'s and zero elsewhere.

If \(H_0(\xi)=0\), it is a simple root by the edge initial. Its continuation \(x=\xi\exp(\delta z+O(\delta^2))\) requires \(z\) linear in the \(v_jP_j\) by (1). But the determinant equation at first order gives
\[
 z\partial h_0+L(\partial^2\log L)U
      +\frac{L\Delta^2}{b^t(D^2 U)^{-1}b}=0,\qquad
       \Delta=p-a+(2a-d)\partial\log L                         \tag{3}
\]
at \(x=\xi\). For detail form the log Hessian of \(f\) in all directions, plus the outer square of the log derivative of \(\Phi\), which together give the matrix of interest up to a unit. In the Hessian subtract \(\partial\log L\) times the sum of the \(v\)-rows from the \(x\)-row, with matching column operation. This removes the order-one couplings by homogeneity. The order-one blocks of the Hessian become the first two terms of (3) together and \(L D^2 U\). The vector in the outer square tends to \((\Delta,-b)\). The rank-one determinant coefficient gives (3).

Here \(\Delta\ne0\) by the scalar estimate in §4 of the end-ray proof, since \(a/d>2\) at every internal node, ruling out \(2a-d=d+2\) for \(d\ge2\). For \(d=1\) there is no nonzero curvature root. Also
\[
                  b^t(D^2 U)^{-1}b=\sum_j c_j/v_j
\]
with all \(c_j\) nonzero rational functions of the residual variables. Indeed \(D^2U\) splits over the arms and each block at positive letters is positive definite since the exponents of \(v_jP_j\) span its space. The reciprocal has a pole in the direction torus since there are at least two arms. This contradicts linearity. The curvature roots are excluded.

## 3. The lower string pencil

A nonzero root \(\zeta\) of \(T\) requires \(d\ge2\). Write \(c=d/(d+2)\), so \(1/2\le c<1\). A root of \(H_0\) at \(\zeta\) would give a positive-degree monic factor in \(z\) of
\[
 E(z)=\det_{\ker b}\left[
        zD^2U-D^2\left(\sum_j v_j^2Q_j\right)+c(DU)(DU)^t
                        \right] .                               \tag{4}
\]
Its coefficients would be Laurent polynomials in the residual letters and polynomial in the \(v_j\)'s. Its root sum would be a constant linear combination of the \(v_jP_j\).

To check the implication take the same matrix as in §2. Near \(\zeta\) its order in \(\delta\) as a determinant is \(r-2\), with coefficient proportional to
\[
                       h_0 L^{r-2}\det_{\ker b}D^2U .
\]
Indeed the \(x\) direction and any center direction pairing to one with \(b\) give an invertible two-by-two block at order zero, of determinant \(h_0\). In its inverse the first diagonal entry tends to \(1/h_0\). The complement \(\ker b\) starts at order one through \(L D^2 U\). The coefficient has order \(r-2\) at \(\zeta\). Now substitute
\(x=\zeta\exp(\delta z\zeta/\partial T(\zeta))\).
The cross column to \(x\) from \(\ker b\) begins in order one with \((\partial T)DU\), restricted to this kernel. The cross column to the other pivot has order at least two. The vector in the outer square restricts to order at least two. Hence the Schur complement has order-two matrix exactly that in (4) times \(\zeta\), by (2) and
\[
                      (\partial T)^2/h_0=-c\zeta .
\]
Its determinant gives exact full order \(2(r-2)\) since (4) has nonzero leading term. Divide the original determinant by \(\delta^{r-2}\). Its total order in \(x-\zeta,\delta\) now equals its order on \(\delta=0\), namely \(r-2\). The same equality holds in each factor by additivity. In particular \(H_*\), having order zero in \(\delta\) alone, supplies its homogeneous initial as a factor of (4) by the substitution. The leading coefficient in \(z\) is a nonzero constant from \(H_0\), and (1) gives the required root sum. This verifies the implication over the function field, hence also divisibility in the stated coefficient ring by monic division.

We now prove that (4) has **no** such factor. The tests are made on specializations where (4) retains its full degree generically, so monic divisibility survives.


## 4. The center part of the pencil

Set every residual letter to one. Use independent masses \(m_j=v_j P_j(1)\), and constants
\[
                  k_j=4 Q_j(1)/P_j(1)^2,\qquad
                  r_j=b_j/a .
\]
The first derivatives of all residual characters vanish at the identity. Thus (4) splits into a center block and scalar angular blocks, one for each irreducible component of the residual diagrams. The center block, in the log mass directions \(t\), is
\[
    \left.\left[\operatorname{diag}(z m_j-k_j m_j^2)
                              +c\,m m^t\right]\right|_{b^t t=0}. \tag{5}
\]
The diagram data give \(k_j r_j\ge2\) in all cases and \(\sum r_j=2-d/a<2\). An angular scalar root has the form \(\ell_j m_j\), with a possible different \(\ell_j\) for each simple component. In a direction \(e\) of that component,
\[
             \ell_j=\frac{D_e^2 Q_j(1)}{P_j(1)D_e^2 P_j(1)} .
\]

**The roots of (5) cannot enter a monic factor.** For generic masses its leading coefficient is proportional to \(\sum b_j^2\prod_{l\ne j}m_l\). At a general torus zero of this coefficient the leading matrix has corank one, with kernel \(t_j=b_j/m_j\). The degree-one-lower coefficient of the determinant is nonzero there by the adjugate test, since
\[
               \sum k_j b_j^2-c\big(\sum b_j\big)^2>0 .
\]
Indeed after dividing by \(a^2\) the first sum is at least \(2\sum r_j>(\sum r_j)^2\). Thus the center root sum has a pole.

For two arms (5) has just one root. For three it is irreducible as a quadratic over the mass field. To check this, set \(m_3=0\) and solve the restriction for \(t_3\). Up to units the resulting determinant is
\[
         (z-(k_1-c)m_1)(z-(k_2-c)m_2)-c^2 m_1m_2.              \tag{6}
\]
All three-arm entries have \(k_j>2\). The discriminant
\[
       ((k_1-c)m_1-(k_2-c)m_2)^2+4c^2m_1m_2
\]
is nonsquare, since \((k_1-c)(k_2-c)>c^2>0\). There was no leading degree loss in this test, and a square rational polynomial is a polynomial square over the complex field, so it proves the claim. Irreducibility and the pole preclude selecting any center root in a monic polynomial factor of the full pencil. Indeed all conjugate center roots would be selected, hence integral over the polynomial mass ring, contradicting the pole.

## 5. An angular direction cannot be selected in isolation

Choose any arm \(j\) with nonempty residual diagram. If that diagram has two components, it gives a tensor of two defining representations of sizes 2 and \(M\ge3\). Use the size-\(M\) component. In all cases vary one cocharacter in the chosen component, as specified below, keeping the others at the identity. Its stabilizing Weyl group acts irreducibly on its perpendicular directions in that component when present. For clarity we use **fixed mass coordinates** \(m_j=v_jP_j(1)\) throughout, retaining the identity value in this definition.

By this symmetry the pencil splits along the specialization. The one varying line, called the parallel direction, joins the center block to give a block of dimension \(h\). All remaining blocks are scalar. At identity a proposed monic factor can select at most one root of the joined block, since all the center roots are excluded. More precisely work over the rational function field in the masses and the one line parameter (allow a finite power to clear exponents). Remove any selected scalar roots, which are explicit rational functions. At the parameter identity the leading matrix of the joined pencil is invertible over the mass field. Hence its monic factors have regular coefficients there by integrality. No center root at identity can be selected. The joined block can therefore contribute only a rational root specializing to \(\ell_j m_j\).

We exclude that root by a simple crossing. Write \(\ell=\ell_j\), \(v\) now for a trial center kernel vector in the log mass directions, and take \(m_j=1\) when locating the crossing. We require a point in mass space where

1. the leading matrix of the joined block is invertible, and \(z=\ell\) is a simple center root varying to first order with a mass other than \(m_j\);
2. the first derivative along the residual line of the coupling between the parallel direction and this center kernel is nonzero.

With \(\tau\) the local log line parameter, the coupling derivative at \(z=\ell\) is, up to a nonzero factor,
\[
                         -\ell v_j+c\sum_l m_l v_l.              \tag{7}
\]
Indeed the first derivatives of \(P_j,Q_j\) vanish at identity, and their second derivatives have the indicated ratio. The first term of (4) contributes \(\ell v_j\), the second \(-2\ell v_j\), and the rank-one term gives the rest, with common factor \(D_e^2P_j(1)/P_j(1)\).

Here is why these tests suffice. At the crossing eliminate the noncolliding complement analytically. On the two kernel vectors the \(z\) derivative is diagonal with nonzero entries, by the two simple root tests within their blocks. A mass variation \(s\) as in condition 1 moves only the center diagonal root to first order. The off-diagonal entry has first term a nonzero multiple of \(\tau\). Thus the quadratic initial equation in the displacement of \(z\) has discriminant
\[
                        (a_1s+a_2\tau)^2+a_3\tau^2,
                        \qquad a_1 a_3\ne0.
\]
It has no linear analytic root, since this binary quadratic is nonsquare. A rational selected root would extend analytically near the crossing by integrality and normality, as the leading determinant is a unit there. Its value specializes to this crossing by the rational identity at \(\tau=0\). The first Taylor terms would then give the impossible linear root. This argument takes place entirely in the joined block. Scalar blocks can be ignored even if some become singular or have the same eigenvalue at that point.

### Two arms

Call the varying arm 1. Set \(m_2=y\). The test for \(\ell\) to be a center root is
\[
      k_1 r_2^2+k_2 r_1^2 y^2-c(r_2-r_1y)^2
                        -\ell(r_2^2+r_1^2y)=0.                  \tag{8}
\]
The leading determinant cannot vanish at a solution by the pole calculation. This quadratic has two distinct roots for every allowed \(c\). The finite verification is given just below. Since (7) with \(v=(r_2,-r_1)\) excludes at most one of them, the required crossing exists. Simplicity in \(y\) gives first-order motion.

Here are the possible triples \((r_j,k_j,\ell)\). Use a dash when the arm has no residual component. For a tensor the last entry is only for the chosen larger component. The checker obtains these from the actual orbits, taking a simple coroot for the derivative ratio.

| Residual character | Triple |
|---|---|
| trivial | \((1/2,4,-)\) |
| defining in size \(M\ge2\) | \((M/(M+1),\,2+2/M,\,1+2/M)\) |
| tensor in sizes \(2,M\), \(M=3,4,5\) | \((2M/(M+2),\,3(M+1)/(2M),\,3(M+2)/(4M))\) |
| exterior square in size five | \((5/4,2,7/6)\) |
| half-spin in D5 | \((4/3,63/32,35/32)\) |

For reproducibility the discriminant of (8) is linear in \(c\). The complete list of its possible zeros over the two-arm diagram placements is
\[
 \frac37,\quad\frac{21}{32},\quad\frac{137}{153},\quad
 \frac{12}{17},\quad\frac{3983}{4512},\quad
 \frac{695}{1104},\quad\frac{4005}{5056},\quad
 \frac{386}{435},\quad\frac{791}{1128}.
\]
None is \(d/(d+2)\) for an integer \(d\ge2\). This arithmetic is tested by recovering \(d=2c/(1-c)\).

### Three arms

Again use the varying arm first, so \(\ell=k_1-1>1\). Set \(m_3=0\) and use (6) at \(m_1=1\). The equation for \(y=m_2\) to give a crossing is
\[
                     (c-1)\ell+(k_2-c(1+k_2))y=0.
\]
The other two arms have distinct \(k\)'s whenever the first has residual directions. We can therefore choose the second to give a nonzero coefficient. The solution is real and nonzero. The leading matrix is invertible. The center roots there are distinct. For positive \(y\) the discriminant above is positive. For negative \(y\) their product is negative. The crossing moves to first order with \(y\). The center kernel has \(v_1\ne0\), \(c y v_2=(1-c)v_1\) by (6)'s matrix. Thus (7) equals \((1-\ell)v_1\ne0\). This completes the joined-block exclusion.


## 6. The remaining perpendicular roots

On our specialization all the remaining angular roots from the chosen arm are scalar. Each is
\[
                       v_j \frac{D_f^2 Q_j}{D_f^2 P_j}
\]
for a perpendicular test direction \(f\) in the relevant component. Indeed the first derivatives there vanish by symmetry. A pole at any finite nonzero value of the line parameter precludes selection in a monic Laurent factor, by integrality. When a perpendicular scalar is polynomial we also use the root-sum restriction from §3.

* For a defining \(P_j\) in size \(M\), take the line singling out the first vector letter. With parameter \(y\) this gives \(P_j=y^{-1/M}(y+M-1)\), \(Q_j=h_2\) on the same letters. Any perpendicular quotient is \(y^{-1/M}(y+M+1)\), using a coroot on the remaining letters. It is nonproportional to \(P_j\). There is no perpendicular direction if \(M=2\).
* For a tensor in sizes \(2,M\), take this line in the larger factor. The preceding nonproportionality remains after multiplication by constants. On the size-two factor the derivative quotient is proportional, after removing \(y^{-1/M}\), to \(h_2(y,1,\ldots,1)/(y+M-1)\). It has a pole, since at zero sum the complete quadratic equals half the sum of squares.
* For the exterior square in dimension five and half-spin in D5, use the exact lines and perpendicular tests of §5 of [the end-ray proof](WALL_DET_END_RAYS.md). In both cases the perpendicular quotient has a pole. The numerical remainders there are \(14\) and \(26/9\) respectively. The lines single out one vector letter for the exterior square, or follow the highest spin coweight for half-spin. Every line used here has irreducible perpendicular reflection representation in the chosen component whenever its dimension is positive.

The only potential survivors from this arm would therefore be copies of a single scalar nonproportional to \(P_j\). Roots from other arms are multiples of their **own** masses. Hence no positive number of copies is compatible with the coefficient of \(v_j\) in the required root sum. Returning to the identity of the varying line, no angular root of arm \(j\) can occur in the purported factor there. The other arms have independent masses so cannot account for any of these roots at identity. Repeat for each arm with residual directions. This leaves no root at all, a contradiction.

This excludes every lower string root and proves that the extra product has active label zero. The [main argument](WALL_DET_INTERNAL_RAYS.md) then removes all neighboring labels.

