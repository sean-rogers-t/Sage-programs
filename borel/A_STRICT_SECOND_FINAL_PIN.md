# A resolved last scale for an isolated letter

This is a project deduction within the
[second strict type A comparison](A_STRICT_SECOND_SESSION.md).
Use the hypotheses and notation of the
[first active velocity proof](A_STRICT_SECOND_LARGE.md),
in particular \(0<\gamma<p\), the three-jet condition
(1) there and growth isolated at the slot \(o\) with
\(\lambda_o=0\).

**Theorem.** The first nonzero active radial velocity
difference has order strictly below \(p\).

In other words the final configuration in which each pair
of active letters has either distinct limiting residues or
contact exactly \(p\) is excluded provided no earlier
corrections to those ratios occur. The angular parameter
dependence of the target at the isolated slot is essential
in the proof. We give the matrix argument also for the
resonant case where the leading pairs through the isolated
slot could vanish.

## 1. What a motion at fixed isolated ratio would require

Suppose all active differences of \(d=\dot{\log s}\) are
\(O(\epsilon^p)\). Then necessarily \(\gamma=1<p\)
and
\[
                 (1-A)\Gamma=\Delta Y_o
\]
by (6) of the first active velocity proof.

For any original fixed-parameter angular derivative
\(\partial\), the velocity on active slots is constant
in residue. Indeed subtract a multiple of \(\dot{\ }\)
to kill the difference between \(o\) and one fixed
active slot. The modified derivation preserves orders,
so the [weighted proof](A_STRICT_DEFORM_PIN.md)
applies at order zero. More explicitly the generator
\(B\) at scale \(p\) with velocity \(V\) satisfies
\[
 B[B,V]=\epsilon^p(\partial' B-p(\partial'\log\epsilon)B)
\]
for this modified derivation \(\partial'\).
The diagonal and pair products are integral, so the
trace-gradient errors for \(V,V^2\) have order at least
\(p>\nu u=p-1\). The two-weight variance argument forces
constancy on active slots, hence the claim also for
\(\partial\) before modification.

Therefore by the radial hypothesis each active ratio is
a constant up to order \(p\), including independence of
the angular parameters in its leading coefficient.
Write
\[
       \partial'=\partial-\eta\dot{\ }
\]
for the modified derivation and choose \(\partial\)
with \(\partial Y_o\ne0\), possible by strict curvature.
The identity \(A\partial g(0)=\dot G\cdot\partial\log s
-(\partial G)\cdot d\) gives
\[
        A\partial\Gamma=\Delta\bar\eta\,Y_o-\Delta\partial Y_o,
             \qquad \partial\Gamma=\Delta\bar\eta\,Y_o\ne0 .
\]
In particular \(\eta\) is a unit. In sum-zero coordinates
\(V=\partial'\log s=O(\epsilon^p)\) by the preceding
ratio calculation and choice of \(\eta\). Put
\(v_*=\operatorname{res}\epsilon^{-p} V\).
Differentiating \(G,J\) gives
\[
       k\lambda(\lambda\cdot v_*)=A\bar\eta\lambda,\qquad
          \bar T[v_*,\cdot,\cdot]\in\langle\lambda\lambda^t\rangle .
\]
For the second statement use
\(\partial'J=-(A+p)\eta J+\epsilon^{-p} T[V,\cdot,\cdot]\).
Thus \(k\ne0,\ \lambda\cdot v_*\ne0\), and \(b\) is
parallel to \(\lambda\). Write \(b=b_*\lambda\).

With \(D\) the pin log denominator Hessian, (2) of the
first active velocity proof gives
\[
      -D\lambda=\kappa\lambda,\qquad
      3b_*=k^2+2\kappa/S,\qquad
      \tau=3 b_*/k\ne0,\quad S=\lambda\cdot\lambda,\quad\kappa>0 .
\]
Each active pin cluster has zero coefficient sum, so has
at least two slots. There are at least two such clusters
since otherwise the exposed face cannot vanish
(all leading character terms have the same phase).
Different clusters have distinct limiting residues by
the radial hypothesis.

## 2. Transfer between two pin clusters

We prove that the last conditions on the jets and clusters
are already impossible. This step needs only that
\(P_{ij}/u\to-k\lambda_i\lambda_j\) across active clusters
with the same derivative asymptotics as for distinct residues,
and that pairs through \(o\) are \(o(u)\). These hold by
(3) there since \(u\) has order \(p-1\). For every active
triple the sum of opposite products divided by \(u\)
tends to \(3b_*\lambda_i\lambda_j\lambda_l\).
On a triple meeting two clusters both products have
order at least \(p-1\) by their product and sum.
For a pair \(i,j\) in different active clusters, a triangle
through \(o\) is \(o(u)\) in each orientation, since its
sum is \(o(u)\) by \(b_o=0\) and its product has order
greater than \(2(p-1)\).

Within each cluster \(I\) of size \(m\), use offsets
\(y_i\) and \(R_i=\prod_{l\in I,\ l\ne i}(y_i-y_l)\).
After a diagonal gauge the internal block reduces to
the transpose of the interpolation differentiation matrix
\[
     (A_I)_{ii}=d_i^0,\qquad
     (A_I)_{ij}=\frac{R_j}{R_i(y_j-y_i)} .
\]
Indeed the internal pairs have order zero, and so do
internal triangle products by their sum and product.
Gauging a star to order zero therefore makes the whole
block integral. Pair products agree with the reference
in residue. Each internal triangle agrees up to sign.
No signs can be reversed, by the shortest interval
argument of the [chord proof](A_STRICT_ALTERNATE_CHORDS.md).
In detail \(\partial_i P_{ij}\) agrees with its reference
in residue by (1), (3) of the first active velocity proof,
so the directed triangle sums through each edge agree.
On the shortest edge belonging to any reversed triangle,
all its reversed third vertices are outside the edge
interval, hence give like signs by the displayed Cauchy
formula. The reference matrix itself follows by Lagrange
interpolation on the cluster, or the denominator formula.
Agreement of pair and triangle products gives equality
after diagonal gauge by matching a star.
Here columns of the evaluation matrix are the letter
values. Thus \(A_I\) is the transpose of differentiation
on interpolated value vectors. Its kernel is the line
spanned by \((1/R_i)_i\), since the leading coefficient
functional on degree below \(m\) has those weights and
the image of differentiation is exactly degree below
\(m-1\). It is nilpotent.

Fix different active clusters \(I,J_0\). All entries
\(B_{ij},\ i\in I,\ j\in J_0\), now have one order
\(e_{IJ_0}\). For example exchange \(i\) with another
index in \(I\). The internal entry has order zero, and
both orientations across this triple have order exactly
\(p-1\) by their product. Division by the crossing pair
proves the assertion. Write \(X\) for the matrix of their
nonzero leading coefficients, indexed by \(I,J_0\).
Every entry is nonzero, though \(X\) need not be invertible.

The derivative of \(P_{ij}\) in the pin-scaled variable
\(X_j\) (distinct from the matrix \(X\)) gives
\[
   (B^2)_{ij}/B_{ij}-2B_{jj}
       =\partial_j P_{ij}/P_{ij}\ \longrightarrow\ \tau\lambda_j.
\]
For a third cluster each term \(B_{il}B_{lj}/B_{ij}\)
has the same order there. It equals a triangle divided by
the \(i,j\) pair. The opposite triangle products together
have order \(3(p-1)\) and sum of order \(p-1\), so these
terms all reduce to zero or all reduce to \(-\tau\lambda_l\).
Their sum therefore reduces to zero. The term through
\(o\) vanishes in residue as well. Consequently
\[
           A_I X=X C_{J_0},\qquad
       C_{J_0}=\operatorname{diag}(2d_j^0+\tau\lambda_j)-A_{J_0}.
                                                               \tag{2}
\]
In particular the column space of \(X\) is invariant
under \(A_I\).

## 3. Bounding the column space

Fix any column \(j\). Set \(r_i=1/(R_i X_{ij})\) on \(I\).
For \(i,l\in I,\ i\ne l\), the sum of the two oriented
products on \(i,l,j\), divided by \(u\), gives
\[
     \frac{r_i}{r_l\lambda_l}-\frac{r_l}{r_i\lambda_i}
                       =\tau (y_i-y_l).
\]
Indeed the return crossing entry is given by its pair
product, and the internal entry by \(A_I\).
Since \(\tau\ne0\), the span of the two vectors
\(r_i,\ 1/(\lambda_i r_i)\) equals the span of
\(\mathbf1,y\), by comparing column spaces of the
skew matrices. Both vectors are affine in \(y\).

If \(m\ge3\), the values \(1/\lambda_i\) on the cluster
determine a unique polynomial of degree at most two.
The two affine factors just found multiply to that
polynomial. They are linearly independent, and their
order is prescribed up to reciprocal scaling. Indeed
exchanging the factors would reverse the nonzero
alternating determinant above. This applies also when
one factor is constant. Thus all columns of \(X\) are
proportional. By (2) each is therefore in the kernel
of the nilpotent \(A_I\), making \(r_i\) constant.
Consequently \(1/\lambda_i\) is affine in \(y_i\),
necessarily nonconstant. Translate the offsets so
\(\lambda_i=c/y_i\) with \(c\ne0\). Then
\(\sum_{i\in I}1/y_i=0\), and division of the eigenvalue
equation by \(\lambda_i\) gives
\[
   \kappa=-\sum_{j\ne i}\frac1{y_j(y_i-y_j)}
          =\frac1{y_i^2}-\frac{d_i^0}{y_i}.
\]
Summing after multiplication by \(y_i^2\) gives the
contradiction
\(\binom m2=\sum_i d_i^0 y_i=m-\kappa\sum_i y_i^2<m\).

Thus all active clusters have size two. On a pair write
the entries of \(\lambda\) as \((a,-a)\) and put
\(d=1/(y_1-y_2)\) in local numbering. Its matrix is
\[
       A_I=\begin{pmatrix}d&d\\-d&-d\end{pmatrix},
                 \qquad \kappa=2d^2.
\]
For any two clusters, if \(X\) has rank one its columns
are multiples of \((1/R_i)_i\), and the affine factor identity on \(I\)
gives \(\tau a=-2d\). If \(X\) has rank two, (2) forces
\(C_{J_0}\) nilpotent. Its determinant on the second
pair, using that pair's \(a,d\), gives
\((d+\tau a)^2=d^2\), so again \(\tau a=-2d\)
there. All pairs satisfying this equation have the same
absolute coefficient by the common \(\kappa\), so at
most one pair can satisfy it. But any two clusters
include such a pair, impossible with at least three
clusters since \(n-1\ge6\). This proves the theorem.

## 4. Only one angular velocity at fixed isolated ratio is needed

The transfer excludes \(k\ne0,\ b\parallel\lambda\) under
the initial hypotheses \(0<\gamma<p\) **without assuming
that the active radial shifts are late**. Here are the changes.
We still have the zero sums on every pin cluster and at
least two distinct limiting active residues. Use clusters
\(I,J_0\) from different limiting residues in §2. Every
cluster has such a partner. Internal signs are unchanged,
since an external triangle through an internal pair has
positive order in both orientations, by the pair bounds
and vanishing of its sum.

In (2) consider a third cluster \(C\). If its limiting
residue is different from both chosen residues the previous
argument works. Suppose instead it agrees with that of
\(I\). Fix \(j\in J_0\) and normalize \(B_{ij}=1\)
by diagonal gauge on all indices \(i\) with the limiting
residue of \(I\). In this group every entry after gauging
is integral. Indeed a triangle through \(j\) and two such
indices has both orientations of order at least \(p-\gamma\)
by its product and sum, and the pair to \(j\) has exactly
that order. For \(i\in I,\ l\in C\), the two corresponding
triangle products have sum of order \(p-\gamma\) with
nonzero leading coefficient, and product of strictly greater
order than \(2(p-\gamma)\) since \(P_{il}=o(1)\).
Exactly one of the gauged \(B_{il},B_{li}\) is a unit.
This orientation cannot change with \(l\) in \(C\).
Indeed every internal entry on \(C\) is a unit, so a
change would give a unit directed triangle whose reverse
has positive order, impossible by (3) of the first
active velocity proof.
Thus \(B_{il}B_{lj}/B_{ij}\) has residues all zero
or all \(-\tau\lambda_l\). They still sum to zero.
The case of agreement with \(J_0\) follows in the
transposed gauge (normalize entries from \(i\) to
that group). This proves (2) in all cases needed here.

Every cluster therefore has size two. For two clusters
with different residues the matrices of crossing
coefficients in opposite directions have the same rank.
Indeed the reverse matrix is the transpose of the
entrywise reciprocal, up to invertible row and column
scalings, and these operations preserve rank in size two.
Thus the two directions in §3 give \(\tau a=-2d\)
on **both** clusters, whether the rank is one or two.
This is impossible by distinctness of the weight entries.

Consequently when \(\gamma=1<p,\ \Delta Y_o=(1-A)\Gamma\),
it suffices to exhibit one angular derivative with
\(\partial Y_o\ne0\) for which the modified velocity
\(\partial'\log s\) in §1 is \(O(\epsilon^p)\). The
order-zero constancy used there follows from the same
weighted test without a radial order hypothesis, since
the active growth is common. The higher radial hypothesis
in §1 was used to supply this one velocity estimate.
