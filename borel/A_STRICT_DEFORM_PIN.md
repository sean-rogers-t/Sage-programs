# Weighted second derivatives from the moving alternant

This is a project deduction for the early angular case in the
effective-torus comparison of trace-normalized character gradients
for strictly dominant \(\mathrm{SL}_n\) in characteristic zero.
It uses the real moving family from the
[program guide](A_STRICT_GUIDE.md).
The main observation is local to the first three derivatives
of an alternant ratio. No bound on the full scaled evaluation
matrix, or choice of its limiting diagonal gauge, is needed.

**Theorem.** In the setup of
[the pin-scale test](A_STRICT_ALTERNATE_CHORDS.md), §4,
assume \(c=1,\ j=0,\ \lambda\cdot w=0,\ a<C\) and
\(0<q_0\le p\). Then \(w\) must be constant on all
indices with \(\lambda_i\ne0\). In particular this case
is impossible when all entries of \(\lambda\) are nonzero.
With a zero entry the only remaining growth pattern isolates
that one letter from all the others.

We give the differential calculation in a form that can
also be used for other velocity columns.

## 1. A weighted identity before reduction

Use centered exponents \(M_i\) of the numerator and set
\[
      E=(s_j^{M_i})_{ij},\quad H=\epsilon^p\operatorname{diag}(M_i),
      \quad B=E^{-1}HE,\quad
      D(X)=\det[\exp(X_jB)e_j]_j .
\]
Use \(E^0,H^0,B^0,D^0\) for the denominator. These matrices
are defined since the central scalar is nonzero. The \(e_j\)
are coordinate vectors. The independent coordinates \(X_j\)
are allowed by common-translation invariance of the centered
alternants. Fractional powers are taken after a finite
extension. All valuation inequalities concern the original
Puiseux orders.

For a diagonal matrix \(F=\operatorname{diag}(f_i)\)
held fixed during \(X\)-differentiation put
\(\Delta_F=\sum_i f_i\partial_{X_i}^2\). Direct calculation
gives the vector identity
\[
    \nabla\left(\frac{\Delta_F D}{D}\right)(0)
        =\operatorname{diag}\big(B^3 F-B^2 F B\big).
    \tag{1}
\]
Here \(\operatorname{diag}\) on the right takes the diagonal
as a vector. Indeed each column differentiated twice gives
the corresponding diagonal entry of \(B(X)^2\), with the
evaluation basis moved to \(X\). Its derivative in \(X_j\)
is given at zero by differentiating the matrix
\[
      \partial_j(B(X)^2)|_0=B^3 e_j e_j^t-B e_j e_j^t B^2 .
\]
Taking the trace after multiplication by \(F\) proves (1).

Take the radial derivation \(\dot{\ }=\epsilon\partial_\epsilon\)
and \(W=-\operatorname{diag}(\dot{\log s_j})\). Because
\(\dot E=-\epsilon^{-p}HEW\),
\[
          R:=B^2 W-B W B=\epsilon^p(p B-\dot B).
    \tag{2}
\]
In particular \(\nu R_{ij}\ge p+\nu B_{ij}\), including
zero entries. The matrices on the right of (1) for
\(F=W,W^2\) respectively are
\[
                      BR,\qquad
              BRW+R(BW-WB)+BWR.
    \tag{3}
\]
The diagonal of each expression has order at least \(p\)
if the diagonal entries of \(B\) and the pair products
\(B_{ij}B_{ji}\) are integral, since \(W\) is integral.
This proves a bound for the weighted derivatives even if
some individual off-diagonal entry has a pole. For \(F=I\)
the expression in (1) is zero without any hypotheses.

## 2. Application to the scalar jet

Write \(L=\lambda\cdot X,\ S=\|\lambda\|^2\). By (3)
of the [pin-scale test](A_STRICT_ALTERNATE_CHORDS.md)
there is a scalar \(h\) and a vector \(b\) such that
\[
 \frac{D(X)}{D^0(X)}=1+u\,J(X),\qquad u=\frac{\epsilon^p}{g(0)},
 \qquad
 \overline{J(X)}=L+\frac h2 L^2+\frac12 L^2(b\cdot X)
                    \quad\text{through degree three}.
    \tag{4}
\]
Only the indicated jet is asserted integral for \(J\).
Crucially \(0\le \nu u=p-q_0<p\).
The diagonal of \(B^0\) and the pair products of \(B^0\)
are integral by the denominator formula at maximal pin scale.
The first derivative of a log alternant at \(0\) equals
the corresponding diagonal of its generator matrix, and
the mixed second log derivative on \(i\ne j\) is
\(-B_{ij}B_{ji}\). Thus (4) gives integrality of precisely
the entries and products needed in (3) for \(B\) as well.

Write \(d,D_0\) for the residue gradient and Hessian of
\(\log D^0\) at \(0\). The off-diagonal \(D_{0,ij}\)
is \(1/z_{ij}^2>0\) within each nonsingleton maximal pin
cluster, where \(z_{ij}\) is the leading scaled difference
of its two logarithmic letters. It is zero between clusters,
and the row sums are zero, by the Vandermonde product.
Consequently \(D_0\) is negative semidefinite, with
\(D_0\lambda\ne0\) since \(p>0\) and the \(\lambda_i\)
are pairwise distinct.

For \(F=I,W,W^2\), write \(f_i\) for its diagonal
**in residue**. These entries are constant within each
maximal pin cluster. Equations (1)–(3), also applied to
\(B^0\), show that
\[
   \frac1u\nabla\left(\frac{\Delta_F D}{D}
                   -\frac{\Delta_F D^0}{D^0}\right)(0)
\]
has zero residue. In the scalar quotient this is the
gradient at zero of
\[
    \frac{\Delta_F J+
       2\langle F\nabla\log D^0,\nabla J\rangle}{1+uJ}.
\]
Put \(S_f=\sum_i f_i\lambda_i^2,\ B_f=\sum_i f_i\lambda_i b_i\),
\(c_f=\sum_i f_i d_i\lambda_i\). Taking the indicated
gradient using (4) gives
\[
 S_f b+
   \big(2B_f+2h c_f-\bar u(h S_f+2c_f)\big)\lambda
              +2\operatorname{diag}(f_i)D_0\lambda=0 .
    \tag{5}
\]
In this formula \(D_0\) commutes with \(\operatorname{diag}(f_i)\)
because of the cluster condition. In particular there is
no need to infer vanishing of a weighted trace of \(B^2\)
itself. It is only the **gradient** of the weighted trace
that we have controlled.

## 3. Variance and the signs of the pin Laplacian

Let \(m_f=S_f/S\). Subtract \(m_f\) times (5) for \(I\)
from (5) for \(F\). The \(b\) term cancels and we get
\[
          (f_i-m_f)(D_0\lambda)_i=\gamma_f\lambda_i
                           \qquad\text{for every }i
    \tag{6}
\]
with one scalar \(\gamma_f\). For \(F=W\), take \(f_i=w_i\).
On a maximal pin cluster \(J_0\), denote the common value by
\(w_{J_0}\). Multiplying (6) by \(\lambda_i\) and summing
on this cluster gives
\[
     -(w_{J_0}-m_w)
        \sum_{i<j\ \mathrm{in}\ J_0}D_{0,ij}(\lambda_i-\lambda_j)^2
          =\gamma_w\sum_{i\in J_0}\lambda_i^2.
\]
Hence \(\gamma_w=0\). Indeed if \(w\) varies on the active
indices, there are active clusters on opposite sides of
the weighted mean, giving opposite weak inequalities.
If it does not vary, any active cluster gives zero.
The same argument applies to \(w^2\), giving
\(\gamma_{w^2}=0\).

At any index with \((D_0\lambda)_i\ne0\), equation (6)
now gives \(w_i=m_w\) and \(w_i^2=m_{w^2}\). Thus
\[
                 \sum_j\lambda_j^2(w_j-m_w)^2=0 .
\]
This proves constancy on the active set over the real
coefficient field. The nonzero growth vector has sum zero,
so it cannot be constant everywhere. The theorem follows.

## 4. A further restriction when one entry is omitted

The same proof works for any valuation-preserving angular
derivation \(\partial\) at fixed \(\epsilon\) with
\(\nu(\partial\log s)=b_*<q_0\).
Set \(W=-\epsilon^{-b_*}\operatorname{diag}(\partial\log s)\).
Then \(R=-\epsilon^{p-b_*}\partial B\) in (2).
The order bound \(p-b_*>\nu u\) suffices in (3), and
\(W\) still has constant residue entries on each maximal
pin cluster since \(p>b_*\). Thus every such angular
velocity also has constant residue on the active set.

If exactly one entry is omitted, all sum-zero vectors
constant on the active set form a line. This line is
already spanned by \(w\), and the normalized angular
residues are independent of \(w\) in this chart.
Consequently **every angular order is at least \(q_0\)**.
In particular the full residue of the tied active letters,
up to common scaling, is independent of all angular
parameters. This last assertion follows by applying
the coordinate derivations to the ratios in characteristic
zero. It does not by itself exclude the isolated letter.

The [independent controls](tools/check_a_strict_deform_pin.py)
differentiate exponential-column determinants and compare
the weighted jets with direct formal series. They also
test the valuation reduction on a moving Puiseux matrix
with an unbounded entry. The valuation proof and the
real variance argument above are uniform.
