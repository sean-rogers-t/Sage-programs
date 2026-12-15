# Transferring a velocity between distinct limiting residues

These deductions continue the
[fixed-ratio proof](A_STRICT_CHANGE_VELOCITY.md) and
[threshold comparison](A_STRICT_CHANGE_THRESHOLD.md)
with their notation and hypotheses, \(k\ne0,\ \gamma=1<p\).
We prove
\[
                          r\ge (2p+1)/3 .
\]

It remains to consider
\[
        t=p-r,\qquad D_*/3<t<D_*/2,\qquad D_*=p-1.
\]
The mechanism for eliminating a possible exceptional
pair changes. The cancellation is no longer at the
velocity order, so differentiation at its first coefficient
does not yield the square relation of the threshold proof.
Instead we use an individual column of the
[pin transfer argument](A_STRICT_SECOND_FINAL_PIN.md).

## 1. A pairwise estimate for the weighted errors

As before write \(F\) for the diagonal normalized velocity,
and \(f_i\) for its centered residues. The first weighted
estimate (2) in the fixed-ratio proof needs no change.
The paired terms
\[
        B_{ij}R_{ji}-B^0_{ij}R^0_{ji},\qquad
             R=B[B,F]=\epsilon^t(VB-p(V\log\epsilon)B)
\]
each have order at least \(D_*\), not just their sum.
Indeed expand the left side by the commutator definition.
The differences involve only diagonal entries, pairs
and oriented triangles, all agreeing with reference
modulo order \(D_*\) by §3 of the fixed-ratio proof.
That triangle argument uses only the three-jet bounds
and the vanishing through the isolated slot, and works
before any assertion about the weighted errors.

Consequently terms with \(f_i=f_j\) disappear when taking
the difference of the second error and twice \(F_i\)
times the first. When \(f_i\ne f_j\) the pair cost is
at least \(2t\), since \(d_{ij}\ge t\), or at least
\(D_*\) through the isolated slot. Hence the displayed
terms have order strictly above \(D_*\) by \(3t>D_*\).

This proves (3) of the fixed-ratio proof. In particular
on each maximal pin cluster \(C\) there are constants
\(f_C,\ \kappa_C,\ m_C=a+2\kappa_C/S\) with
\[
         f_i=f_C,\quad (D\lambda)_i=-\kappa_C\lambda_i,
         \quad b_i=m_C\lambda_i\quad (i\in C).
\]
The nonsingleton clusters have zero coefficient sum and
\(\kappa_C>0\). The value \(m_C\) is determined by \(f_C\).

## 2. A single crossing column

Let \(C\) be a nonsingleton maximal pin cluster and \(j\)
an active slot in a different limiting residue group with
\(f_j\ne f_C\). Then \(C\) is a pair. For either \(i\in C\)
and the other index \(l\), we have
\[
       (2m_C+m_j)\lambda_i/k=-2d_i^0,\qquad
            \kappa_C=2(d_i^0)^2,\qquad d_i^0=1/(z_i-z_l),    \tag{1}
\]
where \(z_i\) are the maximal pin offsets.
In particular \(2m_C+m_j\ne0\), also forced directly
by the two opposite signs in \(C\).

To verify this use the transpose interpolation gauge
of the pin transfer argument, so that on \(C\)
\[
 A_{ii}=d_i^0,\qquad A_{il}=R_l/(R_i(z_l-z_i)),
           \quad R_i=\prod_{l\in C,\ l\ne i}(z_i-z_l)
\]
in residue. The orders of \(B_{ij}\) are common for
\(i\in C\), since the orientations of triangles
involving \(j\) and two slots in \(C\) both cost
exactly \(D_*\). Write \(X_i\) for their nonzero leading
coefficients. Consider
\[
      \sum_l (F_j-F_l)B_{il}B_{lj}/B_{ij}
                     =\epsilon^t (V\log B_{ij}-p V\log\epsilon).
\]

Apply the identity before conjugating, estimating the
right side by positive order. The ratios on the left
do not change under conjugation. Terms \(l\in C\) give
\((f_j-f_C)(A X)_i/X_i\) in residue. The cluster of \(j\)
contributes zero because the ratios are bounded and
the velocity differences disappear. The isolated slot
also contributes zero.

Every remaining slot \(l\) gives a constant in residue
as \(i\) varies over \(C\). Indeed, divide \(V_{ilj}\)
by \(P_{ij}\). The two orientations have product order
strictly greater than \(2D_*\), since one of \(i,l\)
and \(j,l\) crosses residue groups and the other has
positive pair order. Their sum divided by \(u\) has
residue \(\lambda_i\lambda_j\lambda_l(m_C+m_j+m_l)\).
If it vanishes the claim follows. Otherwise one
orientation costs \(D_*\) and the other costs more.
Which one survives is independent of \(i\). If \(l\)
is in a different residue group from \(C\), use the
common orders on the \(l\) column and \(j\) row as
above. Otherwise use the spectator gauge of \(j\),
where \(B_{ji}=B_{jl}=1\) and the whole group is
integral. The surviving orientation corresponds to
the unique unit direction between \(i,l\), and
opposite choices for two slots of \(C\) would give
a directed triangle of units with both opposite
sum and product of positive order, impossible.
Thus the residue of the ratio is always zero or always
\(-\lambda_l(m_C+m_j+m_l)/k\), as claimed.

Consequently \(AX\) is a multiple of \(X\), hence
zero by nilpotence. Thus \(X_i\) is proportional
to \(1/R_i\). For \(i,l\in C\) distinct, substituting
this in the triangle sum through \(j\) gives
\[
       \frac1{\lambda_l}-\frac1{\lambda_i}
                =\frac{2m_C+m_j}{k}(z_i-z_l).
\]

Translate the offsets to make \(\lambda_i=c/z_i\).
As in the pin transfer argument,
\(\sum 1/z_i=0\) and
\(\kappa_C=1/z_i^2-d_i^0/z_i\). Multiplying by \(z_i^2\)
and summing gives
\(\binom{|C|}{2}=|C|-\kappa_C\sum z_i^2<|C|\).
This proves the size assertion and then (1).

## 3. Complementary cancellations

Repeat §§1–2 of the threshold comparison up to and
including (3) there. Those steps use the cancellation
location \((p+1)/2\), without identifying it with \(r\).
They use \(m_i\) constant on each pin, the reality
condition and the spectator matrices. Suppose (1) of
that proof fails. To summarize, there is a maximal
pin pair \(C=\{a_1,a_2\}\), with \(M=m_C\), a slot
\(x\) and a slot \(y\) in the same residue group \(I\)
with \(m_x=m_y=N\ne M\), and every active slot outside
\(I\) has the same \(m_h=B\), where
\[
                M+N+B=0.
\]
The quantities \(H=2M+N,\ J=M+2N\) satisfy \(J\ne0\)
by the repeated derivative calculation there. Each
surviving \(V_{a_1xl}/u\) has residue
\(\lambda_{a_1}\lambda_x\lambda_l J\), the surviving
set includes \(y\), and all its \(m_l\) equal \(N\).
We have \(B\ne M\) since \(J=M+2N\ne0\) and the
repeated derivative at \(a_1\) precludes \(H=0\).
Indeed the surviving \(\lambda_l\) are all of the
same sign by the pair cancellation against \(a_2\),
so their sum is nonzero. Likewise \(B\ne N\) since
\(J=N-B\).

If an external \(h\) belongs to a nonsingleton cluster,
apply (1) to that cluster first with spectator \(a_1\)
and then with \(x\). Both have different velocity from
\(h\) because their \(m\) values differ from \(B\).
This forces \(M=N\), impossible.

Thus \(B=a\), the common value on singleton slots.
The slots with \(m=N\) belong to nonsingleton clusters
in \(I\), all with the same \(\kappa_X>0\).
Fix any external \(h\) and apply (1) to \(C\) and
each of these clusters with spectator \(h\).
For the two kinds of cluster the factors in (1) are
\(2M+B=M-N\) and \(2N+B=N-M\) respectively.
Hence every slot with \(m=N\) has the same absolute
coefficient, so by distinctness they form the sole
pair \(\{x,y\}\), with \(\lambda_y=-\lambda_x\).
Moreover
\[
                \frac{\lambda_x^2}{\lambda_{a_1}^2}
                              =\frac{\kappa_X}{\kappa_C}.
\]
But now the repeated derivative at \(a_1\) gives
\[
        J\lambda_y=-H\lambda_{a_1},\qquad
        \frac{\lambda_x}{\lambda_{a_1}}=\frac{H}{J}
             =\frac{M-a}{N-a}=\frac{\kappa_C}{\kappa_X}.
\]
The two equalities force \(\kappa_C=\kappa_X\),
contrary to \(M\ne N\).
This proves (1) of the threshold argument.

## 4. Completing the error estimate

Section 3 of that argument now gives the full closed
walk comparison through each maximal pin and hence
(4) of the fixed-ratio proof. In the graph argument
there, \(b_*=r-1=D_*-t\) and
\(2U\le b'\le b_*<2D_*/3\). Thus
\(D_*-3U>b'-2U\), as required.

Also \(U<t\), so every child belongs to a single
velocity class. The same Laplacian argument and
variance contradiction prove the asserted bound.
No conclusion at \(3t=D_*\) follows from these strict
estimates alone.
