# Cubic polar test on the E8 highest-root ray

These are further project deductions for the
[degree rule](E8_ALL_D7_LENGTHS.md). They sharpen the local
norm test before any Puiseux lifting. The proof also determines
the entire Jacobian algebra of the singular orthogonal
one-row characters, in every rank. Work in characteristic
zero, using the angular lift of the degree rule.

Let \(P\) be any of the singular face zeros there, put
\(N=m+6\), and take
\[
 T_N=BQ+R,\qquad B=\prod_{i=1}^7(X-x_i),\qquad
 R(P)=c_0+\sum_{j=1}^5 c_jT_j.
\]
Write \(A=\prod_i(t_i^{1/2}+t_i^{-1/2})\),
\(D=\prod_i(t_i^{1/2}-t_i^{-1/2})\), and define
\[
\begin{split}
 2N^2 C_2={}&(N+1)c_1-3(N-3)c_3-(N^2-25)c_5,\\
 24N^3 C_3={}&(A-D)\big((N+1)(4N+17)c_1-27(N-3)c_3\\
              &\hspace{42mm}-(N-5)(23N-35)c_5\big)\\
             &+(A+D)\big(8(N+1)(N+2)c_2-16(N^2-16)c_4\big).
\end{split}                                                     \tag{1}
\]
Use the spin convention of §4 of the degree rule. In particular
\(A,D\) are evaluated at \(P\).

**Theorem.** If \(C_2=0\), every local polar value has order
at least three, with coefficient \(C_3\) at order three. Thus
\(d_P\ge3\mu\), with equality exactly when \(C_3\ne0\).
In the equality case \(e_P=0\). If \(C_2\ne0\) the earlier rule
is \(d_P=2\mu,\ e_P=0\). Here \(m\ge2\), automatic at a singular
zero of this D7 character. In particular fractional orders
strictly between two and three never occur. The
[one-frequency families](E8_ALL_D7_LENGTHS_FAMILIES.md)
use this test even when the angular Hessian has a kernel.

A Taylor computation on one arc alone could not exclude smaller
fractional orders on the other polar branches. The essential
point is the identity of ideals in §1 and the removal of the
**whole** nonconstant second layer using that identity.

## 1. The Jacobian algebra is the product of its initial blocks

This section holds for the character \(f=f_m\) of
[the Dn trace lemma](E8_ALL_D7_ZEROS.md), with \(N=m+n-1\).
Use completed local rings at a singular zero. For a block of
trace \(u\) with multiplicity \(s_u\), write
\(r=r_u=\operatorname{ord}_u Q(P)\).
At free traces take \(y_i=x_i-u\), and at a pin take local
coordinates \(y_i\) with \(y_i^2=x_i-u\). Put
\(\xi_i=x_i-u\) in both cases. Let \(h_j\) be the complete
symmetric polynomials in the increments of the block.

**Block identity.** The angular Jacobian ideal \(\mathcal J_f\)
is generated, separately for each block, by the derivatives
in its \(y_i\) of \(h_{r+1}\). In particular
\[
              R=R(P)\pmod{\mathcal J_f},\qquad
              f\in\mathcal J_f.                                \tag{2}
\]
These are scheme identities. A unit change of local coordinates
in the pin directions, including the choice of square roots,
does not change the assertion.

**Proof.** Denote the proposed block ideal by \(I\). Write
\(H_i=\sum_{j=0}^r h_j\xi_i^{r-j}\). The generators of \(I\)
are \(H_i\) on a free block and \(2y_iH_i\) on a pinned
block. Contraction gives \(\sum \xi_i^k H_i=0\bmod I\) for
all \(k\ge1\). The Newton identities then give
\(h_{r+1}=h_{r+2}=\cdots=0\bmod I\) successively. Indeed in
the identity for \((r+k)h_{r+k}\), the sum with indices of
\(h_j\) at most \(r\) is that contraction; the rest vanishes
by induction. Consequently in the quotient by \(I\)
\[
   (X-u)^{s_u+r}
       =\prod_{x_i(P)=u}(X-x_i)
                 \sum_{j=0}^r h_j(X-u)^{r-j}.
\]
This follows by multiplying the complete-symmetric generating
series, now finite, by its denominator. The polynomial
\(T_N-R(P)=B(P)Q(P)\) is a multiple of the left side in every
block, hence is divisible by \(B\) in the quotient and the
remainder there is \(R(P)\). Its quotient evaluated at \(x_i\)
is a multiple of \(H_i\). Thus every derivative
\((\partial x_i/\partial y_i)Q(x_i)\) belongs to \(I\).
The initial forms of these derivatives are nonzero multiples
of precisely the proposed generators, by the weighted residue
calculation of §1 of the degree rule, unchanged for \(n\)
variables. The initial block ideals have finite colength
there. This proves equality, either by length or by lifting
the initials successively in the complete ring. Finally \(f\)
is a coefficient of the remainder, zero at \(P\). This proves
(2).

## 2. An identity before specializing to a critical point

Now use seven letters. We reserve \(R,Q,B\) for the polynomials
at **variable** letters and \(q_i=Q(x_i)\). Set
\[
 \begin{split}
 v(X)&=\alpha+\beta X
      =\tfrac{A(2-X)+D(2+X)}{4N},\qquad
 c=(N+6)\beta,\\
 b_i&=t_i-t_i^{-1},\qquad
 V=\sum_i \frac{v(x_i)}{b_i}\,t_i\partial_{t_i},\qquad
 Z=V+c,\\
 J&=(X^2-4)R''+XR'-N^2R,\qquad
 h=\tfrac{J(-2)-J(2)}{4N^2}.
 \end{split}
\]
The vector field \(V\) is regular, including at pins. Let
\([T_2]\) denote the coefficient of \(T_2\) in the basis
\(1,T_1,T_2,\ldots\). We use the scaled D7 numerator
\(F=f+sF_1+s^2F_2+\cdots\) of (6) of the degree rule.
There \(F_1=Zf\), and
\[
  F_2=[T_2]\left(\tfrac12(XR+(X^2-4)R'/N)
           +\tfrac1{2N}\sum_i (x_i^2-4)q_i B_i
                         \pmod B\right),\qquad
           B_i=B/(X-x_i).                                      \tag{3}
\]
For (3) use \(2T_{N+1}=XT_N+(X^2-4)T_N'/N\), noting that
\(T_N'\equiv R'+\sum_i q_i B_i\bmod B\).

The second derivative has the following exact expansion.
Define
\[
 \begin{split}
 P_0(X)&=\sum_{p=\pm2}
   \left(B'(p)\tfrac{X+p}{2p}
      -\tfrac{pX}{4}\tfrac{B(X)-B(p)}{X-p}\right),\\
 \Theta(X)&=\frac{P_0(X)+2N^2\alpha\beta}{X^2-4},\\
 \psi(X)&=(2N+7/2)\beta v(X)
                +\tfrac{X^2-4}{2N^2}\Theta(X).
 \end{split}
\]
Here \(\Theta\) is a polynomial of degree at most four.
At \(p=\pm2\) we have \(P_0(p)=(B(p)-B(-p))/(2p)\);
also \(B(-2)=-A^2,\ B(2)=-D^2\). Then
\[
 Z^2 f=h+(N+6)(V\beta+2N\beta^2) f+\sum_i\psi(x_i)q_i.         \tag{4}
\]
In particular the last sum belongs to \(\mathcal J_f\), since
\(\psi(x_i)/b_i\) is regular.

Here are details to verify (4). Put
\(\langle L\rangle=[X^{-1}]\,(L/B)\) at infinity, \(T=T_N\).
Moving all letters by \(v(x_i)\) and making the same affine
change in \(X\) gives
\[
 Z\langle L\rangle=\langle VL+v\,\partial_X L+N\beta L\rangle
\]
where \(V\) acts on coefficients. The change of the seven
denominator factors and the residue differential gives
\(-6\beta\), before adding \(c\). Hence
\[
 Z^2 f=\big\langle v^2T''+(Vv+(2N+1)\beta v)T'
                    +(NV\beta+N^2\beta^2)T\big\rangle .
\]
Use
\[
 v^2 T''=\left(\beta^2-\sum_{p=\pm2}
       \frac{p B(p)}{8N^2(X-p)}\right)(N^2T-XT').
\]
The two identities needed in taking the residue are, for any
affine \(w\),
\[
\begin{split}
 \langle w T'\rangle&=6w'f+\sum_i w(x_i)q_i,\\
 B(p)\left\langle\frac{N^2T-XT'}{X-p}\right\rangle
       &=J(p)+\sum_i x_i q_i B_i(p).
\end{split}
\]
The second follows by taking the polynomial part of
\((N^2T-XT')/B\) at \(p\), since \(N^2T(p)-pT'(p)=0\).
The remainder at \(p\) is \(-J(p)-\sum x_i q_i B_i(p)\).
Finally differentiating \(v(p)^2=-B(p)/N^2\) gives
\(V(v(p))=\tfrac72\beta v(p)+B'(p)/(2N^2)\).
Interpolate this last expression at the two pins for \(Vv\).
Substitution in the residue gives (4). These identities are
polynomial after the indicated cancellations, so no separation
of the letters, or separation from pins, is required.

The formal operator \(e^{-sZ}\) acts by an angular change
of variables and a unit \(1+O(s)\), as is seen by integrating
the vector field and the scalar \(c\) along its flow. Therefore
it preserves the local polar orders in the degree rule. Its
effect on \(F\) is
\[
   f+s^2 G_2+s^3 G_3+O(s^4),\qquad
   G_2=F_2-\tfrac12Z^2f,\quad
   G_3=F_3-ZF_2+\tfrac13 Z^3f .
\]
By (2), (3) and (4), \(G_2\equiv C_2\bmod\mathcal J_f\).
A second angular translation of order \(s^2\) kills the
difference \(G_2-C_2\) identically at that order, without
affecting \(G_3\). When \(C_2=0\), differentiating a critical
value on any polar branch now gives
\(3s^2G_3(P)+o(s^2)\), because its angular derivatives vanish.
It remains to evaluate \(G_3(P)\).

## 3. The third coefficient

From now on evaluate at \(P\). Then \(\deg R\le5\),
\(V R=0\) because \(\partial R/\partial x_i=q_iB_i\)
and \(v(x_i)q_i=0\). Use
\[
       J/B=\sum_u a_u/(X-u),\qquad \sum_u a_u=0
\]
from §4 of the degree rule. The derivative of (3) gives
\[
 ZF_2=cF_2-\tfrac1{2N}[T_2]\,(vJ).
\]
Indeed \(V((x_i^2-4)q_i)\) is zero at pins. On a free
block of multiplicity \(s_u\), its value is
\((u^2-4)(s_u+1)Q'(u)v(u)\), by the Hessian blocks. Summing
the corresponding terms gives
\(-\sum_u a_u v(u) B/(X-u)=-vJ\). All terms before taking
\([T_2]\) have degree at most six at \(P\), both for the
original value and for this derivative.

By (4) we have
\[
 \begin{split}
 Z^3 f&=c h+\operatorname{Hess}(f)
                  \big(V,(\psi(x_i)/b_i)_i\big)\\
       &=(3N+19/2)\beta h
                  +\tfrac1{N^2}[X^{-1}]\frac{XvJ}{(X^2-4)^2}.
 \end{split}                                                     \tag{5}
\]
In the first line use \(Vh=0\) and the vanishing of all
angular derivatives of \(f\). In the second line the
\((2N+7/2)\beta V\) part pairs to \((2N+7/2)\beta h\).
The remaining part pairs to
\[
   -\tfrac1{2N^2}\sum_u a_u v(u)\Theta(u)
        =-\tfrac1{2N^2}[X^{-1}]vJ\Theta/B.
\]
It vanishes blockwise at pins. In this residue only the term
\(-2XB/(X^2-4)^2\) of \(\Theta\) contributes. The rest is
\(O(1/X)\) at infinity, while \(vJ/B=O(1/X)\).

For \(\sigma=1,-1\) write
\(U_j^\sigma=U_j-\sigma U_{j-1}\) using the second-kind
polynomials of the degree rule, and \(M_1=A, M_{-1}=D\).
The third angular row of doubled frequencies is
\[
         (2N+3,13,11,9,5,3,1)
\]
with sign minus. The first three positive-cost rows are
forced by the omitted node, its neighbor and that neighbor's
only further neighbor, in that order. Equivalently use the
short height enumeration in the checker. Moving the largest
frequency to the missing index takes three swaps. Consequently
\[
    F_3=\tfrac14\sum_{\sigma=\pm1} M_\sigma
       [U_3^\sigma]\left((X-\sigma)R
                            +(X^2-\sigma X-2)R'/N\right).       \tag{6}
\]
The bracket uses the basis \(U_0^\sigma,U_1^\sigma,\ldots\).
To obtain (6) use \(U_N=(T_N+XT_N'/N)/2\),
\(U_{N-1}=T_N'/N\). There is no correction from differentiating
the remainder at pinned letters. The multiplier
\(M_\sigma(X^2-\sigma X-2)\) vanishes there after evaluating
\(X=x_i\), and \(q_i=0\) at the other letters.

Now substitute (5), (6) and \(ZF_2\) in \(G_3(P)\).
The coefficient of \(c_0\) is zero. For the odd indices
\(1,3,5\) respectively the coefficients after removing the
factor \((A-D)/(24N^3)\) are
\[
  (N+1)(4N+17),\qquad -27(N-3),\qquad -(N-5)(23N-35).
\]
For the even indices \(2,4\), after removing
\((A+D)/(24N^3)\), they are
\(8(N+1)(N+2),-16(N^2-16)\). This is exactly (1).
The [checker](tools/check_e8_all_d7_lengths_jets.py) verifies
the polynomial simplification with \(N\) indeterminate. It
also compares (3) and (4) against a separate Taylor evaluation
at ordinary, colliding and pinned points, including points off
the zero level. The cubic of the four-root family at \(m=6\)
reduces to \(4(A+D)/27\), with an additional independent
root-sum check.

~~~sh
sage -python tools/check_e8_all_d7_lengths_jets.py
~~~

No three-jet criterion alone determines the orders when both
tests vanish. The constant-remainder order twelve in the degree
rule, and the pinned fourth-order terms in the one-frequency
calculation, illustrate the difference.
