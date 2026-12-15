# A uniform bound from three derivatives at the pin

This project deduction concerns the real moving alternants of
[strict type A](A_STRICT_SECOND_SESSION.md). It strengthens
the first-meeting estimate in
[the transverse cubic calculation](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md),
§5. In particular one need not know a bounded angular
scale a priori. The key new point is balancing the two factors
of a rank-one matrix at a letter with a small linear term.

## 1. Statement

Use an ordered real Puiseux field, and a finite extension
when gauging matrices. Write
\[
  g(X)=\epsilon^A\Phi_\mu(s\exp X),\qquad G=\nabla g ,
               \qquad w=-\operatorname{res}\dot{\log s},
            \qquad \dot{\ }=\epsilon\partial_\epsilon .
\]
Here \(\Phi_\mu\) is a nonzero constant multiple of the Weyl
character with centered exponents, and common translation of
the independent variables \(X_i\) leaves \(g\) unchanged.
All letters \(s_i\) are distinct. Suppose

* \(w\) is nonconstant and \(G(0)=\lambda+o(1)\), where at
  most one coordinate of \(\lambda\) vanishes,
* the maximal positive order of \(s_i/s_j-1\), \(i\ne j\),
  is \(p>0\), and \(\gamma=\nu g(0)>p\), allowing infinity,
* \(\epsilon^p D^2g(0)\) and \(\epsilon^{2p}D^3g(0)\)
  have bounded entries.

Use \(n\ge5\), as in the
[pinned cycle argument](A_STRICT_PINNED_CYCLES.md).

**Conclusion.** The entire polynomial series
\(G(\epsilon^p X)\) is coefficientwise bounded. No upper
bound on \(p\), no estimate of a fourth derivative and no
specified order of \(G(0)-\lambda\) are required.

## 2. Selecting the scale

Suppose some homogeneous piece of positive degree \(i\)
of \(G(\epsilon^p X)\) has order \(a_i<0\). Necessarily
\(i\ge3\). Put
\[
        \eta=\max_{i\ge3}\frac{-a_i}{i-1}>0,\qquad
        b=p+\eta,\qquad \tau=\epsilon^\eta,\qquad c=b/\eta>1 .
\]
The maximum is attained, since the character is a finite
exponential sum and \(a_i\ge ip-O(1)\). At displacement
\(\epsilon^b\), the positive degrees of the gradient all
have orders at least one in \(\tau\), and some degree at
least three has order one. Hence
\[
     G_b(X):=G(\epsilon^b X)
                   =G(0)+\tau\nabla H(X)+o(\tau),
                 \qquad d=\deg H\ge4 ,
\]
where \(H\) has zero linear and constant terms. In this
formula the entire constant \(G(0)\) is retained. It
might have corrections of orders below one in these units.

The highest homogeneous part \(H_d\) is invariant in
direction \(w\). Indeed set \(w_\epsilon=-\dot{\log s}\).
The chain rule at fixed \(X\) gives
\[
   \partial_{w_\epsilon}G_b
       =\epsilon^b\big(A G_b+b(D_XG_b)X-\dot G_b\big)
       =O(\tau^c).
\]
Thus \(\partial_w\nabla H=0\), which gives the assertion.

If \(\gamma\ge b\), translate \(X\) by a generic
constant \(X_0\). Otherwise take \(X_0=0\).
The order in \(\epsilon\) of the scalar at this new
center is \(\min(\gamma,b)\), since its leading
nonconstant contribution is \(\epsilon^b\lambda\cdot X_0\).
The maximal pins and highest part \(H_d\) are unchanged.
Hence the ratio
\[
 Q(X)=\frac{g(\epsilon^b(X_0+X))}{g(\epsilon^b X_0)}
       =1+\tau^t l\cdot X+O(\tau^{1+t})_{\ge2},\qquad
     t=\frac{b-\min(\gamma,b)}{\eta}\in[0,1)
                                                        \tag{1}
\]
has a nonzero term of degree \(d\) proportional to
\(H_d\) at order \(1+t\). The subscript indicates the error
has only degrees at least two. We have \(\sum l_i=0\)
and \(\bar l\) proportional to \(\lambda\) with nonzero
proportionality factor. Bars denote residue.

## 3. The first three mixed coefficients

Write \(B=\epsilon^b E^{-1}\operatorname{diag}(\mu+\rho)E\)
in the numerator evaluation basis \(E\) at the new center,
and \(B^0\) for the denominator counterpart. The Weyl formula
gives \(Q=W_B/W_{B^0}\), with
\[
                    W_B(X)=\det[\exp(X_j B)e_j]_j .
\]
Each degree \(j\) of \(W_{B^0}\) has order at least \(j\)
in \(\tau\), by the centered Vandermonde formula and
\(b-p=\eta\). Consequently the degree \(d\ge4\) term
at order \(1+t\) is identical for \(Q\) and \(W_B\).
In this and the next two sections **measure orders in
\(\tau\)**.

Use \(P_{ij}=B_{ij}B_{ji}\) and
\(V_{ijk}=B_{ij}B_{jk}B_{ki}\) on distinct indices.
The first three squarefree log coefficients of (1) give
\[
 \begin{split}
       B_{ii}&=\tau^t l_i+O(\tau),\\
       P_{ij}&=\tau^{2t}l_i l_j+O(\tau^{1+t}),\\
       V_{ijk}+V_{ikj}&=2\tau^{3t}l_i l_j l_k+O(\tau^{1+t}).
 \end{split}                                                   \tag{2}
\]
The log signs here follow by taking one derivative in
each of the columns, giving the corresponding principal
minors before taking the logarithm. Let an index be active
if its \(l_i\) is a unit. There is at most one other index,
denoted \(o\) if present.

For \(1/2\le t<1\) these relations give the earlier chord
argument directly. Each pair costs at least \(2t\), with
equality between active slots. Each triangle costs at
least \(1+t\) by its sum in (2), its product with its
reverse and \(3t\ge1+t\). Each simple cycle of length
at least four has a chord between active vertices.
Splitting on it gives cost at least \(2(1+t)-2t>1+t\)
by induction. A product of shorter cycles of total length
at least four costs more than \(1+t\), using the triangle
bound, the loop bound \(t\), and \(4t>1+t\).
All exponential determinant terms are products of closed
walks of total length their degree, by expanding the
entries of the powers of \(B\) along the permutation.
This contradicts (1).

## 4. A balanced rank-one approximation

Assume \(0\le t<1/2\). We show that in a diagonal gauge
\[
        B=R+J,\qquad R=\tau^t u m^t,\qquad
          m^t u=0,\quad J=O(\tau^{1/2}),                       \tag{3}
\]
where \(u,m\) are integral, \(\bar u\) is the indicator of
the active slots and \(\bar m=\bar l\). The superscript
\(t\) on vectors means transpose. A diagonal conjugation
does not change \(W_B\).

If present let \(r=\operatorname{ord}_\tau l_o>0\),
allowing infinity. Form a set \(I\) containing all active
indices. Include \(o\) precisely when \(r<1-2t\).
For \(i\in I\) put
\[
      \alpha_i=\operatorname{ord}_\tau l_i,\qquad
       u_i=\tau^{\alpha_i/2},\qquad
       m_i=\tau^{-\alpha_i/2}l_i .
\]
At most one \(\alpha_i\) is positive. For three distinct
indices in \(I\), put \(s=\alpha_i+\alpha_j+\alpha_k\).
Normalize each direction \(V_{ijk}\) by
\(\tau^{3t}l_i l_j l_k\). The sum of the two normalized
values is \(2+O(\tau^{1-2t-s})\). Their product is
\(1+O(\tau^{1-t-s})\) by the pair estimate.
Therefore both values are
\[
                        1+O(\tau^{(1-2t-s)/2}) .             \tag{4}
\]
Indeed the product after subtracting one from each has
order at least \(1-2t-s>0\), as does the sum after
this subtraction.

Choose an active base \(a\) and gauge to make
\(B_{aj}=\tau^t u_a m_j\) for all \(j\in I\setminus\{a\}\).
The reverse entries have relative error of order at least
\(1-t-\alpha_j\) by the pairs. Recovering any other
off-diagonal entry \(B_{ij}\) from \(V_{aij}\) therefore
gives relative error of order at least
\((1-2t-\alpha_i-\alpha_j)/2\) by (4). Its absolute
error has order at least
\[
       t+(\alpha_i+\alpha_j)/2+
                   (1-2t-\alpha_i-\alpha_j)/2=1/2 .
\]
This is where the two factors at \(o\) each having
order \(r/2\) matters. Diagonal errors satisfy (3)
directly. If \(I\) is the entire set, then
\(m^t u=\sum l_i=0\) and we are done.

Otherwise \(r\ge1-2t\). The pairs through \(o\) have
order at least one, and triangles through \(o\) have
order at least \(1+t\) by (2) and their reverse products.
Dividing by an active edge, of order \(t\), gives
\(\operatorname{ord}_\tau(B_{io}B_{oj})\ge1\) for all
active \(i,j\), including the equal-index case by the pairs.
The row and column at \(o\) may thus both be given orders
at least \(1/2\) by diagonal scaling, with diagonal
entry already satisfying the bound since \(t+r\ge1-t\).
Put \(u_o=m_o=0\) and add \(l_o\) to the base entry
\(m_a\). This makes \(m^t u=0\) and changes the displayed
approximation by order at least \(t+r\ge1-t>1/2\).
This proves (3).

## 5. The determinant at the threshold

We recall the last steps of the
[quartic argument](A_STRICT_QUARTIC.md), to check that
the balancing in (3) is sufficient. The eigenvalues of
\(B\) have order at least \(c>1\), so
\(\operatorname{tr}(RJ)=O(\tau)\) by expanding the
trace of the square and using \(R^2=0\). In particular
\(RJR=\operatorname{tr}(RJ)R\).

Expand each power of \(B\) in the determinant as words in
\(R,J\), including empty words. Two consecutive \(R\)'s
give zero, and two columns beginning on the left with
\(R\) are proportional. Thus at most one more \(R\)
than the number of \(J\)'s can occur. In degrees at least
four we need at least two \(J\)'s, while three or more
cost at least \(3/2>1+t\). With exactly two \(J\)'s the
cost is at least \(1+2t\), already sufficient when \(t>0\).

Take \(t=0\). The only possible higher degree is five,
with three \(R\)'s. If two occur in one column, a subword
\(RJR\) is necessary, gaining at least \(1/2\) in order.
Indeed an \(RJ^2R\) in one column with the remaining
\(R\) elsewhere gives two proportional columns. With
three different columns the two \(JR\) columns are
proportional. Thus \(d=4\) is required.

Write \(u_*=\bar u,\ l_*=\bar m,\ M=\operatorname{res}
(\tau^{-1/2}J)\). The traces of the square and cube give
\[
                     l_*^t M u_*=l_*^t M^2 u_*=0 .
\]
The cubic at order \(1/2\) is zero by (1) and the
denominator bounds. Only two \(R\)'s and one \(J\)
can contribute to it, since three \(R\)'s give zero
identically. The \(X_i^2 X_j\) coefficient for active
\(i,j\) is
\[
   (l_*)_i(l_*)_j\big((Mu_*)_i-(Mu_*)_j\big)/2.
\]
In fact only \(JR\) paired with \(R\) survives.
Thus \(Mu_*\) is constant on the active set.

The quartic at order one uses two \(R\)'s and two
\(J\)'s. Hence it uses only \(u_*,l_*,M\). If \(o\)
is present use \(Y_i=X_i-X_o\) and the section \(X_o=0\),
so one only needs active rows of the selected columns.
Otherwise use \(Y_i=X_i\). Words with both \(R\)'s
in one column vanish at this order by the trace identities.
With one \(R\) in each of two columns, only \(J^2R\)
paired with \(R\) can contribute, by the constancy just
proved. Thus \(H_4\) is proportional to
\[
       \sum_{i,j\ {\rm active}} (l_*)_i(l_*)_j
               \big(v_i-v_j\big)Y_i^3Y_j ,
                   \qquad v=M^2u_* .
\]
With no omitted letter \(Mu_*\) is proportional to \(u_*\),
so \(v\) is constant. With \(o\) present the derivative
along \(w\) vanishes by §2. Comparing coefficients of
\(Y_i^2Y_j\) gives
\[
                    (w_i-w_o)(v_i-v_j)=0
                         \quad(i\ne j\text{ active}).
\]
Since \(w\) is nonconstant, this again forces \(v\)
constant on the active set. Thus the required quartic is
zero, a contradiction proving the conclusion.

In particular the large-scalar-order isolation and
[height comparison](A_STRICT_DEFORM_TIE.md) use only
the first three scaled derivatives in the stated moving
chart, also when the scalar vanishes identically.
The [exact checks](tools/check_a_strict_deform_meeting.py)
test both sides of the balancing threshold and the
quartic calculation from the original determinant.
