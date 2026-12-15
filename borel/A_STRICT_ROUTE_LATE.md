# An angular proof for scalar order at or above the pin order

This project deduction shortens the
[large scalar-order comparison](A_STRICT_DEFORM_TIE.md).
It uses the additional displacement bound of the actual
[adjusted chart](A_STRICT_CONTACT_ADJUSTED.md).
The proof needs no classification of the nonzero entries
of the numerator matrix and no estimate on a fourth jet.

## Statement

Use the real [marked chart](A_STRICT_PARITY.md) for strictly
dominant \(\mathrm{SL}_n\), \(n\ge7\), with marked height
\(A=A_\lambda\ge A_\mu\) and competing monomial height \(H>A\).
Write
\[
 g(X)=\epsilon^A\Phi_\mu(s\exp X),\qquad G=\nabla g,\qquad
 G(0)=\lambda+\epsilon Y+O(\epsilon^2),\qquad
 d=\dot{\log s},\quad \dot{\ }=\epsilon\partial_\epsilon,
                         \quad w=-\bar d .
\]
A bar denotes residue. We use centered logarithmic coordinates,
allowing all \(n\) entries by common-translation invariance.
The growth \(w\) is nonconstant. Let \(p>0\) be the largest
pin order and \(\gamma=\nu g(0)\ge p\), allowing infinity.
Suppose
\[
 \begin{split}
 J&=\epsilon^p D^2g(0),\qquad T=\epsilon^{2p} D^3g(0)
                                      \quad\text{are integral},\\
 \bar J&=k\lambda\lambda^t,\qquad
 \bar T_{ijl}=\lambda_i\lambda_j b_l+
                   \lambda_i b_j\lambda_l+b_i\lambda_j\lambda_l .
 \end{split}                                                   \tag{1}
\]
If \(\gamma=p\le1\), assume also that \(G(\epsilon^C X)\)
is coefficientwise bounded for some \(p<C<2\).
This last condition holds in the adjusted application since
\(p<C<1+\rho\le1+p\) and the [first variation bound](A_STRICT_SECOND_EARLY.md)
applies. For \(\gamma>p\) or \(p>1\) no extra displacement
hypothesis is needed.

**Conclusion.** These hypotheses are impossible.

## 1. Weighted velocities

Put \(S=\lambda\cdot\lambda\). Write \(D\) for the negative
pin Laplacian, the residue Hessian of the log denominator
alternant at displacement scale \(p\). It has off-diagonal
entries \(1/(z_i-z_j)^2\) within a maximal pin cluster,
where \(z_i-z_j\) is the leading scaled log difference.
The entries between clusters vanish and the row sums are zero.
A cluster of size one is allowed. The scalar radial Weyl
equation and its first derivative give, exactly as in (2) of the
[pin coefficient calculation](A_STRICT_DEFORM_TIE.md),
\[
 b=a\lambda-2D\lambda/S,\qquad
              3a=k^2+4\lambda^tD\lambda/S^2 .                 \tag{2}
\]
Indeed if \(d^0\) is the corresponding log denominator gradient
in residue, the trace at the center gives
\(kS+2d^0\cdot\lambda=0\), and the differentiated trace gives
\(Sb+2(\lambda\cdot b)\lambda+2k(d^0\cdot\lambda)\lambda+
2D\lambda=0\). In particular
\[
 b=b_*\lambda \quad\Longrightarrow\quad
 -D\lambda=\kappa\lambda,\qquad 3b_*=k^2+2\kappa/S>k^2 ,
                                                               \tag{3}
\]
since \(-\lambda^tD\lambda>0\) by the positive pin and
distinct real entries.

We use the following consequence of the
[weighted identities](A_STRICT_DEFORM_PIN.md) and
[recentered proof](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md), §5.
Let \(V\) be a linear combination of the radial and angular
derivations with integral coefficients, and let
\(\ell=V\log\epsilon\). Suppose some \(0\le r<p\) and
a common scalar \(a_0\) make the diagonal weight
\[
          F=\epsilon^{-r}\operatorname{diag}
                            (V\log s_i-a_0)
\]
integral. Then the residue entries \(f_i\) of \(F\)
are constant on the active slots \(\lambda_i\ne0\).

Here are the checks for the possibly scaled or mixed derivation.
If \(\gamma=p\) work at the original center with \(\eta=0\).
Otherwise take \(0<\eta<\min(1,p-r,\gamma-p)\) and shift
the center by a generic constant vector times
\(\epsilon^{p+\eta}\). In the shifted case
\(G(\epsilon^p X)\) is bounded in every degree by the
[three-derivative theorem](A_STRICT_DEFORM_MEETING.md).
At the chosen center \(s'\), use scale \(b_0=p+\eta\).
The new scalar \(g'(0)=\epsilon^A\Phi_\mu(s')\)
has order \(b_0\), since in the shifted case the leading
term is the nonzero linear evaluation. Replacing \(s\) by
\(s'\) in \(F\) leaves its residue unchanged, since the
change before division is \(O(\epsilon^{b_0})\).
These residues are constant on each maximal pin cluster
because \(r<p\) and \(V\) preserves orders.

Put
\[
   J_0(X)=\epsilon^{-b_0}(g'(\epsilon^{b_0}X)-g'(0)),
                  \qquad u=\epsilon^{b_0}/g'(0)
\]
where \(g'\) denotes the scalar with center \(s'\).
For \(\pi\) the projection to \(K=\lambda^\perp\)
in the centered space, at \(X=0\) we have
\[
 \nabla J_0=\lambda+o(1),\quad
 \pi\nabla J_0=o(\epsilon^\eta),\qquad
 J_0''=\epsilon^\eta(k\lambda\lambda^t+o(1)),\qquad
 J_0'''=\epsilon^{2\eta}(\bar T+o(1)).
\]
In the shifted case each gradient degree \(i\) gains
\(i\eta\) in order from the bounded expansion at scale \(p\).
The first correction in degree one is parallel to \(\lambda\),
and \(G(0)-\lambda=O(\epsilon)\), proving the projected
bound. The denominator determinant ratio \(D_R\) at this
scale has log gradient of order at least \(\eta\)
and log Hessian \(\epsilon^{2\eta}(D+o(1))\).

In either evaluation matrix \(B\) at this center and scale,
using \(F\) at \(s'\), differentiation gives
\[
        R=B[B,F]=\epsilon^{b_0-r}(VB-b_0\ell B).
\]
Indeed \(B=\epsilon^{b_0}E^{-1}\operatorname{diag}(M_i)E\)
in the column convention. All diagonal entries and opposite
pair products are integral by the log derivatives of the
reference and of the ratio \(1+uJ_0\).
For weights \(F,F^2\) the relevant diagonals are those of
\(BR\) and \(BRF+R(BF-FB)+BFR\). Each has order at least
\(b_0-r>2\eta\) by the entrywise gain in \(R\) and pair
integrality. For identity weight the diagonal expression
vanishes exactly.

Hence for \(F_1=I,F,F^2\), held fixed during spatial
differentiation, the gradient at zero of
\[
   \frac{\Delta_{F_1}J_0+
             2\langle F_1\nabla\log D_R,\nabla J_0\rangle}
                     {1+uJ_0}
\]
is \(o(\epsilon^{2\eta})\) by the same weighted identities,
where \(\Delta_{F_1}\) weights the pure second derivatives
by the diagonal of \(F_1\). In its projection to \(K\) the
differentiated denominator costs strictly more than \(2\eta\)
by the projected gradient estimate. The term involving \(J_0''\)
has leading part parallel to \(\lambda\). For
\(g_i^*=1,f_i,f_i^2\), taking coefficients gives
\[
       \pi\left\{\left(\sum_i g_i^*\lambda_i^2\right)b+
                 2\operatorname{diag}(g_i^*)D\lambda\right\}=0 .
\]
The diagonal commutes with \(D\) by constancy within clusters.
The vector in braces has sum zero. Subtract the identity-weight
equation times the weighted mean \(m=\sum_i g_i^*\lambda_i^2/S\).
Then \((g_i^*-m)(D\lambda)_i\) is proportional to \(\lambda_i\).
The proportionality constant vanishes. Indeed summing against
\(\lambda_i\) on each cluster gives opposite weak signs
for clusters on either side of the mean, each with positive
active mass. If all active weights agree this is immediate.
Thus at a slot with \((D\lambda)_i\ne0\), both \(f_i\)
and \(f_i^2\) equal their respective weighted means. Zero
real variance proves the claimed constancy on active slots.

## 2. Fixing one ratio

Applying §1 to \(V=\dot{\ }\), \(r=0\), isolates a single
omitted slot \(o\), with \(\lambda_o=0\). Indeed all active
growths are equal, \(w\) is nonconstant and at most one
weight entry vanishes. Fix an active index \(j\). Set
\(\Delta=\bar d_o-\bar d_j\ne0\). The coordinate \(Y_o\)
is nonconstant by the strict curvature of the first marked
angular sheet, since \(\lambda_o=0\). Choose an angular
derivative \(\partial\) with \(\partial Y_o\ne0\).
Define
\[
       V=\partial+\ell\dot{\ },\qquad
       \ell=-\frac{\partial\log(s_o/s_j)}
                        {\dot{\log}(s_o/s_j)},\qquad c_0=\bar\ell .
\]
Then \(V\log s=O(\epsilon^p)\) in centered coordinates.
Otherwise take the minimum order \(r<p\) of its differences,
subtract the common value at \(j\), and apply §1. The fixed
ratio implies the omitted entry in the normalized weight is
also zero, contradicting the choice of \(r\).

Write \(Z=\operatorname{res}\epsilon^{-p}V\log s\) and
\(L=\lambda\cdot Z\). Let \(\Gamma=[\epsilon^p]g(0)\),
zero if \(\gamma>p\). Applying \(V\) to the scalar,
gradient and Hessian at the center gives
\[
 \begin{split}
    L&=\partial\Gamma+(p-A)c_0\Gamma,\\
    kL&=-A c_0,\\
    \bar T[Z,\cdot,\cdot]&=
               (\partial k-(p+A)c_0 k)\lambda\lambda^t .
 \end{split}                                                   \tag{4}
\]
For the last two equations the exact expressions are
\(\epsilon^{-p}J(V\log s)=VG(0)-A\ell G(0)\)
and \(\epsilon^{-p}T[V\log s]=VJ-(p+A)\ell J\).
The dot derivative of an integral series has zero residue.
If \(c_0\ne0\) then \(kL\ne0\), so the mixed term
\(L(\lambda b^t+b\lambda^t)\) in the contraction forces
\(b=b_*\lambda\). In particular (3) applies.

We will also use the mixed radial-angular scalar identity
\[
        A\partial g(0)=
        \dot G(0)\cdot\partial\log s-\partial G(0)\cdot d .
\]
It follows by differentiating the scalar and using symmetry.
Modulo common translation the residue of \(\partial\log s\)
is supported on \(o\) with entry \(-c_0\Delta\) by the
fixed-ratio conclusion. Writing \(\Gamma_1=[\epsilon]g(0)\)
gives
\[
            A\partial\Gamma_1
                   =-\Delta(c_0 Y_o+\partial Y_o).             \tag{5}
\]

If \(\gamma>p\), the first two equations of (4) give
\(L=c_0=0\). Thus \(\gamma\le1\) by (5). If \(\gamma=p>1\),
equation (5) instead forces \(c_0\ne0\). Now (3) implies
that the \(\lambda_i\) sum to zero on every maximal pin
cluster by the zero column sums of \(D\). Within each
cluster the entries of \(d\) agree modulo order \(p\).
Consequently \(\lambda\cdot d=O(\epsilon^p)\). But
\[
               G(0)\cdot d=(\dot{\ }-A)g(0)
\]
would then have nonzero order-one coefficient
\(\Delta Y_o\) on the left alone. This excludes \(p>1\).

## 3. The height comparison

We have \(p\le\gamma\le1\). If \(\gamma>p\), use the full
gradient bound at scale \(p\) of §1. Otherwise use the
displacement order \(C\) in the statement. Write \(B_*\)
for this chosen scale, so \(0<B_*<2\).
For the isolated slot take
\(\mu_*=\mu_1\) if its growth is higher and \(\mu_*=\mu_n\)
otherwise. Thus \(H=-\Delta\mu_*\). Let \(m_0=1\) or
\(n-1\) be the number of slots on the high side.
The [stronger exchange bound](A_STRICT_DEFORM_BLOCK.md),
§1, gives
\[
              |\Delta|\ge n/2,\qquad
              (1+d_{m_0}^\mu)|\Delta|\ge2n ,
\]
using only the heights and strict labels. Indeed reverse the
labels if necessary to put the isolated slot first.
The bound on \(|\Delta|\) from \(A_\mu/\mu_1\) is \(n/2\)
times the weighted average of the indices \(i\) with weights
\((n-i)d_i^\mu\). If \(d_1^\mu\le2\) this average is at
least two, since \(\sum_{i\ge3}(i-2)(n-i)=\binom{n-1}3>
2(n-1)\) for \(n\ge7\). For \(d_1^\mu\ge3\) the average
is at least one, which suffices.

The [minor exchange](A_STRICT_DEFORM_HEIGHT.md), §1, now
puts every other term in the numerator split at least
\(2n-(n-2)B_*>4\) orders above the ordered product.
The denominator logarithmic derivative has error of order
at least \(|\Delta|>1\) from the cross factors. Consequently
\[
     G_o(\epsilon^{B_*}X)-\mu_*g(\epsilon^{B_*}X)=o(\epsilon)
\]
coefficientwise. Indeed the generic ratio has this error
order, and the scalar multiplying it is bounded by the
assumed gradient bound and integration. Specializing the
difference to zero is therefore legitimate, even if the
leading scalar polynomial vanishes there. We get
\[
                    \gamma=1,\qquad Y_o=\mu_*\Gamma_1 .       \tag{6}
\]
If \(\gamma>p\), then \(c_0=0\), and (5)–(6) imply
\(A=H\) by \(\partial Y_o\ne0\). This is impossible.

Finally let \(\gamma=p=1\), so \(\Gamma=\Gamma_1\).
By (5)–(6) and \(H>A\), with \(D_*=H-A>0\), we have
\[
      c_0=-\frac{D_*}{H}\frac{\partial\Gamma}{\Gamma}\ne0,
       \qquad L=\frac{A(D_*+1)}{H}\partial\Gamma,
       \qquad k=\frac{D_*}{(D_*+1)\Gamma}.
\]
The last two expressions follow from (4). The heights
are constant on the angular parameter field, so
\(\partial k=-k\partial\Gamma/\Gamma\). By (3)–(4),
\[
      3b_*=\frac{\partial k-(1+A)c_0 k}{L}
            = k^2\left(1-\frac1{D_*}\right)<k^2 .
\]
This contradicts (3) and finishes the proof.

The only input about the displacement \(C\) in the last
argument is needed on the tie \(\gamma=p\le1\).
The [unit radial proof](A_STRICT_ROUTE_UNIT.md) treats its
own comparison using independence of the angular residues.
No derivative of a specialized ratio was taken here.
