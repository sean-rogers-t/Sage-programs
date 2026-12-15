# Independent checks for the isolated-letter argument

This note concerns the
[first active velocity proof](A_STRICT_SECOND_LARGE.md)
in the real three-jet regime \(0<\gamma<p\).
The [exact control](tools/check_a_strict_route_moment.py)
checks eight commutator contractions used in
[the velocity moment](A_STRICT_ROUTE_MOMENT.md), eight
interpolation blocks and 240 ordered mixed triples.
The proof checks below apply to arbitrary cluster sizes.

## 1. Transfer at the last pin

I checked [the last pin argument](A_STRICT_SECOND_FINAL_PIN.md)
including its §4 extension. The matrix orientation matters.
An earlier version of the transfer differentiated on
value vectors in the wrong direction. The corrected version
uses the transpose and the following additional argument.

With \(E\) having columns at the letters, the coefficient
of column \(i\) in the derivative of column \(j\) is
the derivative of the \(i\)-th cardinal polynomial at
\(y_j\). For \(R_i=\prod_{l\ne i}(y_i-y_l)\) this is
\(R_j/[R_i(y_j-y_i)]\) off the diagonal. The limiting
reference matrix at the pin is gauge equivalent to this
matrix \(A\), by the centered Vandermonde formula.
The sign argument for each internal triangle is valid.
Indeed in the derivative of a fixed pair, both orientations
of any external triangle vanish in residue by the zero sum
and zero product in residue. Internal triangle signs are
paired by the fixed product. On a shortest interval where
any reversal occurs, the third vertex lies outside that
interval and the corresponding oriented reference terms
have one sign. Thus the sum in that derivative precludes
all reversals. This justifies using the same \(A\) for
the numerator after diagonal conjugation.

For \(i,l\) in one cluster and \(j\) in a different residue,
the return entries in the cross block are determined to
leading order by the pair product \(-uk\lambda_i\lambda_j\).
Consequently, if \(X_i,X_l\) are the forward leading
coefficients for column \(j\), the mixed triangle sum
divided by \(u\) reduces to
\[
  -k\lambda_j\left(\lambda_i A_{il}X_l/X_i
             +\lambda_l A_{li}X_i/X_l\right)
   =\frac{k\lambda_i\lambda_l\lambda_j}{y_i-y_l}
       \left(\frac{r_i}{r_l\lambda_l}-\frac{r_l}{r_i\lambda_i}\right),
   \qquad r_i=\frac{1}{R_i X_i}.
\]
Thus the skew equation has right hand side
\(+\tau(y_i-y_l)\) with \(\tau=3b_*/k\). In particular
a rank-one cross matrix makes all \(r_i\) equal because
the transfer identity makes its column space invariant
under the nilpotent \(A\) whose kernel is spanned by
\((1/R_i)_i\).

For size \(m\ge3\) the rank-one conclusion follows from
the two affine factors in the skew equation. Their product
interpolates \(1/\lambda_i\) uniquely in degree at most two
and the skew sign fixes their order. Hence after translation
\(\lambda_i=c/y_i\) with \(c\ne0\). The cluster sum gives
\(\sum_i 1/y_i=0\). Substituting into the pin eigenvector
equation gives
\[
          \kappa y_i^2=1-y_i\sum_{j\ne i}\frac1{y_i-y_j},
           \qquad \kappa>0 .
\]
Its sum has left side positive, right side
\(m-\binom m2\le0\), impossible. In size two
the rank-one case gives \(\tau a=-2d\) directly from
the skew equation. For rank two the matrix
\(\operatorname{diag}(2d_i^0+\tau\lambda_i)-A\)
on the other cluster has determinant
\(d^2-(d+\tau a)^2\), giving the same condition there.
Taking the reverse block preserves rank in size two
by its scaled reciprocal form, so both clusters have
\(\tau a=-2d\) and the same \(|a|\) by
\(\kappa=2d^2\). This violates distinctness.

For the §4 extension the normalization with entries toward
\(j\) all equal to one in the first residue group gives
integrality there by closing triangles through \(j\).
For \(i,l\) in different pin clusters in that group,
the two orientations through \(j\) have sum of order
\(p-\gamma\) and product of order strictly greater than
\(2(p-\gamma)\). Exactly one normalized edge is a unit.
A change of this orientation as \(l\) varies within its
pin cluster gives a directed triangle of units whose
reverse has positive order, impossible. Thus the third
cluster contributions to the transfer identity still
sum to zero. The same check applies with edges reversed.

Finally, in §1 the two derivative identities at the resonant
order follow respectively from the symmetry of \(DG\)
and differentiation of
\((1-A)\Gamma=\Delta Y_o\). They give
\(\partial\Gamma=\Delta\bar\eta Y_o\ne0\).
The modified velocity of order at least \(p\) therefore
forces \(k\ne0\) by the order-zero gradient derivative.
Its contracted third tensor is a multiple of
\(\lambda\lambda^t\), implying \(b\parallel\lambda\)
since the velocity pairs nontrivially with \(\lambda\).
These are precisely the assumptions of the transfer above.

## 2. Acyclicity

I checked [the isolated-slot block proof](A_STRICT_DEFORM_BLOCK.md)
including its two alternative endings. The gap bound
\(2n\) follows for small first label from
\(\binom{n-1}3>2(n-1)\), with dual orientation as needed.
At \(C<2n/(n-2)\) the derivative equations in (4)
together with \(Y_o=\mu_*\Gamma\) force \(H=A-1\),
impossible. Thus \(C>2\).

In the augmented case \(a<\alpha\), coefficient
divisibility through \(2\delta\) and the affine Laplacian
exclude potential degree four through that order, giving
\(\nu R\ge-\delta\). Also \(\eta=a-\delta>0\),
\(p-\eta=C-a>\rho>1\), and \(a+1-\alpha\ge2\delta\)
implies \(1\ge2\delta-\eta\), hence \(D_*\ge\delta-\eta\).
When \(a=\alpha\), cluster sums already give \(L_*=0\).
In the tangent-normal case \(2\delta\le m<1\)
gives the fourth derivative bound by degree induction
and \(D_*\ge1-\delta>\delta\).

If two distinct negative-cost four-cycles on a fixed
support both minimize, an edge of the second absent from
the first closes along the first in length two or three.
The remaining balanced edges have total length at most
six and no loops, so decompose into at most one four-cycle
and proper cycles. This contradicts minimality because
proper cycles have nonnegative cost. Thus any negative
minimum is visible in the squarefree log derivative.
A directed four-cycle of the graph would cost at most
\(-4\eta\) on the active indices, strictly below
\(\min(0,D_*-\delta)\). Longer minimal cycles would
have vanishing \(t_i+t_j\) on all chords, forcing all
\(t_i=0\) by the connected, nonbipartite chord graph.

This proves acyclicity, contradicting
[the velocity moment](A_STRICT_ROUTE_MOMENT.md) if
\(L_*\ne0\). In §5 the recurrence for \(S_i t_i\)
makes consecutive nonzero values unequal and permits
opposite consecutive nonzero values only at block ends.
This verifies the unique intermediate path at the final
slot of the nonzero suffix. In the small-Hessian alternative
the four-cycle argument through \(o\) works since the
union has two occurrences of \(o\), so at least one
proper cycle in its decomposition goes through \(o\)
and has cost at least \(p\).
