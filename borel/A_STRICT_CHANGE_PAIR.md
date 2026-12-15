# A pairwise differential identity for the type A comparison

This project deduction uses the actual Weyl numerator and
denominator at a moving point. It applies to every pair of
letters individually. It shortens the single large pin
argument and gives conditions even when the maximum pin
occurs on several roots.

## Exact identity

Use independent log variables \(X_1,\ldots,X_n\) with the
usual extension from sum-zero displacements. Let \(D(X)\)
be a nonzero determinant whose column \(j\) depends only
on \(X_j\), over a differential field of characteristic zero.
Take two distinct indices \(i,j\) and put
\[
                 P=-\partial_i\partial_j\log D .
\]
This notation only uses logarithmic derivatives. Then
\[
          P\,\partial_i\partial_j P
                  -(\partial_i P)(\partial_j P)=2P^3 .
                                                        \tag{1}
\]
In fact when \(P\ne0\), Cramer's rule gives \(P=R_{ij}R_{ji}/D^2\),
where \(R_{ij}\) is the determinant replacing column \(i\) by
the derivative of column \(j\). To see the sign, differentiate
the \(i\)-th diagonal entry of the inverse evaluation matrix
times its derivative-column matrix with respect to \(X_j\).
The derivative of the inverse supplies the negative product
of the two off-diagonal entries, while column \(i\) stays
fixed. The numerator \(R_{ij}\) is independent of \(X_i\),
and \(R_{ji}\) is independent of \(X_j\). Therefore
\(\partial_i\partial_j\log P=-2\partial_i\partial_j\log D=2P\).
Equation (1) is automatic when \(P=0\). This proof also works
without a common exponential generator.

## First-order consequence

In the real [type A comparison](A_STRICT_SECOND_SESSION.md),
take \(D,D^0\) to be the two Weyl alternants at displacement
\(\epsilon^b X\) with \(b\ge p\), the largest pin order.
Take \(b>0\). At the generic \(X\) the order of the
off-diagonal symmetric-gauge reference entry is \(u_{ij}\)
as in [the pinned calculation](A_STRICT_PINNED_CYCLES.md).
Write \(P^0=-\partial_{ij}\log D^0\), so
\[
      P^0=\epsilon^{2u_{ij}} a_{ij}
                            +o(\epsilon^{2u_{ij}}).
\]
For \(u_{ij}>0\) the nonzero \(a_{ij}\) is independent of
\(X\), by the denominator formula. For \(u_{ij}=0\), put
\(z=X_i-X_j+\operatorname{res}\epsilon^{-b}\log(s_i/s_j)\).
Then \(a_{ij}=-1/z^2\). The only such pairs are maximal pins
when \(b=p\).

Suppose the mixed derivative of the scalar log ratio gives
\[
       P-P^0=-\epsilon^\delta F_{ij}+o(\epsilon^\delta),
                       \qquad \delta>0 ,
                                                        \tag{2}
\]
where \(F_{ij}=\partial_i\partial_j F\) for a polynomial
\(F\) in the displacement. In particular this holds with
\(\delta=b-\gamma\) when the scaled gradient is bounded
and the central scalar order \(\gamma<b\), using
\(F=\operatorname{res}\epsilon^{-b}
(g(\epsilon^b X)-g(0))/\Gamma\) with the central scalar
coefficient \(\Gamma\ne0\). The following alternatives
all hold as polynomial identities.
\[
\begin{array}{ll}
 2u_{ij}>\delta :&
      F_{ij}F_{iijj}=F_{iij}F_{ijj},\\
 2u_{ij}=\delta :&
      (F_{ij}-a_{ij})F_{iijj}=F_{iij}F_{ijj},\\
 0<2u_{ij}<\delta :& F_{iijj}=0,\\
 u_{ij}=0 :& zF_{iijj}=2(F_{iij}-F_{ijj}).
\end{array}                                               \tag{3}
\]
For the first two lines use (1) at order \(2\delta\),
where the cubic term is strictly later. This reasoning
does not require the coefficient of \(P\) at \(\delta\)
to be nonzero. For the other two lines subtract the
logarithmic forms of (1) for \(P,P^0\), which now have
the same nonzero leading coefficient. One gets
\[
            \partial_{ij}\log(P/P^0)=2(P-P^0).
\]
The left side at order \(\delta-2u_{ij}\) equals
\(-\partial_{ij}(F_{ij}/a_{ij})\). For a positive
\(u_{ij}\) the right side is later. For \(u_{ij}=0\)
the equality reads \(\partial_{ij}(z^2 F_{ij})=-2F_{ij}\),
as asserted. All coefficient comparisons commute with
spatial differentiation since the valuations are taken
at the generic independent \(X\).

## A shorter proof for the isolated pin

Use §1 of [the single-pin proof](A_STRICT_CHANGE_PIN.md)
with \(B=p>C,\ \gamma<p\). Let \(F\) be its rescaled
initial polynomial. It depends on \(x,y\), with \(x\) the
coordinate normal to the pin, and has degree \(d_F\ge3\)
with a nonzero \(y^{d_F}\) coefficient. The one-letter
bound in §3 of that proof supplies a pair of nonpin indices
\(i,j\) projecting to nonzero multiples \(c_i,c_j\)
of the \(y\) direction with \(2u_{ij}\ge p-\gamma\).
The first two lines of (3) now imply
\[
             R\,R_{yy}=(R_y)^2,\qquad
                 R=F_{yy}-a
\]
for a constant \(a\), possibly zero. But \(R\) has positive
degree \(d_F-2\) in \(y\), impossible by comparing the
highest coefficients. This avoids every orientation choice
and the fourth-cycle valuation comparison.

## A bound using only one pair

In the same setting **without** the crossing requirement,
the third line of (3) gives \(F_{yyyy}=0\) on such a nonpin
pair. Therefore either every active nonpin pair is strictly
low and the scalar has degree at most three, or the crossing
test already gives degree at most two. The one-letter
bound is only needed to exclude a remaining cubic with
all active nonpin letters in one low clique.
