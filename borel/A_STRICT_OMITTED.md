# The omitted coordinate at an earlier pin

This project deduction extends the [early pin argument](A_STRICT_ALTERNATE_PINS.md)
to a zero vector-letter entry of the marked weight. It uses
the same hypotheses \(c=1,\ j=0,\ \lambda\cdot w=0,\ q_0>p\).
Write \(h\) for the index where \(\lambda_h=0\) and call the
others active.

**Theorem.** For \(n\ge7\) no such real competitor occurs.
There is no parity condition on the ramification. We do not
need \(n=6\) here, since that group already has the
[two-singleton proof](A_STRICT_CONTACT.md). This note is a
local exclusion, not a proof for arbitrary positive angular
rank or zero radial pairing.

## 1. What is needed from the alternant

Keep the notation of the early pin proof. The pure angular
scale is \(C<1\), \(a\) the first nonconstant gradient order,
\(\delta=C-p,\ \eta=1-C\) and
\[
        m=\min(C,2\delta,a+\eta),\quad
        V(X)=\epsilon^{-C}(g(\epsilon^C X)-g(0))
                                      -\lambda X .
\]
Order \(a=C\) has already been excluded by
[the quartic argument](A_STRICT_QUARTIC.md).
For \(a<C\) the differential calculations of §1 of the
early pin proof apply unchanged. In particular
\[
             0<p<C,\quad \delta\le a\le2\delta,\qquad
                    m/2\le\delta\le m .
\]
The terms below \(m\) in \(V\) are scalar multiples of
\((\lambda X)^2\). Its term at \(m\) is divisible by
\(\lambda X\): along the augmented angular family in that
proof the projected displacement covers \(K=\ker\lambda\),
the normal displacement is \(O(\epsilon^{\min(\eta,q_0)})\),
and the gradient along it is \(O(\epsilon^C)\).
For the potential itself one needs vanishing to order
strictly above \(m\). Indeed on this family the **transverse**
gradient of \(V\) has order at least one (the radial change
of normalization affects only the leading \(\lambda\) at
orders below one). Pair the gradient with parameter
derivatives of the displacement. Its normal part has
order at least \(C\), and the normal displacement derivative
has positive order. Thus the value has order strictly above
\(m\) by integration from zero. Evaluating instead at zero
normal displacement does not change the coefficient at
\(m\): for the lower quadratic terms use
\(a+2\min(\eta,q_0)>m\), from \(a+q_0>C\) and
\(m\le a+\eta\).

Our two tasks are to show that this term has degree at most
three, and to exclude \(2\delta<\min(C,a+\eta)\). Thereafter
§4 of the early pin proof applies directly, since it uses
only the differential and degree bounds and the real
reciprocal sheet with its strictly positive simple-root
coefficients.

## 2. A bounded perturbation including the omitted row

Put \(t=C-\min(q_0,C)\). First suppose \(t\ge m/2\), so
\(m/2\le t<\delta\le m\). Work with ratios of the numerator
and denominator alternants, at scale \(C\). The diagonal entries
of the numerator evaluation matrix have orders at least \(t\),
and its active pair costs are \(2t\) by the second derivative
of the log, since the denominator costs at least \(2\delta\)
and the scaled scalar ratio is constant plus linear to
order \(t+\delta>2t\). All other pairs cost at least \(2t\).
The opposite triangle sums have order at least \(t+m\)
by the third derivative of the log. Indeed \(3t\ge t+m\),
\(2t+\delta\ge t+m\), and degrees at least three
in the scalar ratio cost at least \(t+m\).
The triangle products paired with their reverses cost
at least \(6t\), so each costs at least \(t+m\).
Splitting any longer cycle on an active chord gives cost
strictly greater than \(t+m\), since \(2t<t+m\).
The same is true of every product of more than one cycle
of total length at least four, since \(4t>t+m\).
This gives the desired degree bound by expanding the
two alternants in closed walks.

Now assume \(t<m/2\) and put
\[
        b=C-m/2\ge p,\quad
        u=\epsilon^{-b}g(0),\quad H_0=\nu u=m/2-t>0 .
\]
If \(q_0\ge C\) translate the center by \(\epsilon^C X_0\)
with \(X_0\) general to make its scalar order \(C\).
All data below are then taken at this new center. The
highest terms at order \(m\) are unchanged, and the
gradient at the center is \(\lambda+O(\epsilon^{m/2})\),
with its \(h\)-coordinate of order at least \(m\).
These facts follow by translating the lower quadratic
terms and using \(m\le C<1\). In the case \(m=2\delta\)
the reduced derivatives of degrees one, two and three at
scale \(b=p\) are unchanged whenever the term at \(m\)
has degree at most three. In the strict inequality case
of §3 that last degree bound follows already from the
repeated factor and the Laplacian, as in §1 of the early
pin proof.

Use
\[
 B=\epsilon^b E^{-1}\operatorname{diag}(M_i)E,\qquad
 R=U\lambda^t,\quad U_i=1\ (i\ne h),\quad U_h=0 ,
\]
with \(E_{ij}=s_j^{M_i}\) and the shifted centered
exponents as in the [interpolation calculation](A_STRICT_PINNED_CYCLES.md).
After a diagonal change of basis,
\[
                         B=u^{-1}R+J,\qquad J=O(1).
 \tag{1}
\]
Here are details. The scalar \(\epsilon^{-b}g(\epsilon^b X)\)
is integral through degree three: the quadratic and cubic
orders are at least \(a-m/2,\ m-2(m/2)=0\).
The denominator ratio is integral since \(b\ge p\).
Consequently the scaled numerator \(u W_B\) is integral
through the same degrees. Its first derivatives are
\(\lambda_i+O(u)\). The proof of (4) in the early pin
note therefore gives (1) on the active submatrix by using
only active principal minors: the normalized pair products
in \(uB\) equal \(1+O(u)\), and the triangle sum minus
two is the sum of the three pair errors modulo \(u^2\).
The product gives that both normalized triangle products
are \(1+O(u)\). Thus we may gauge each active entry in
\(uB\) to be \(\lambda_j+O(u)\).

The \(h\)-diagonal is bounded. For pairs involving \(h\)
use the second log derivative. In the scaled scalar its
first derivative at \(h\) has order at least \(m\), and
the mixed second derivative has order at least \(m/2\)
since all earlier terms were multiples of \((\lambda X)^2\)
up to linear and constant terms. Hence every pair product
through \(h\) is bounded, using \(2H_0\le m\) and the
integral denominator. The third log derivative on a triple
containing \(h\) has order at least \(-H_0\), by these
same estimates and the integral third derivatives.
The sum of the two directed triangle products therefore
has this bound, and their product has order at least
\(-2H_0\). Removing the active edge of order \(-H_0\)
shows every product \(B_{ih}B_{hj}\) is bounded. Balancing
the last row and column gives (1).

Let \(M=\operatorname{res}J\) and \(v=MU\). The trace of
\(B^2\) and \(B^3\) gives
\(\lambda^tMU=\lambda^t M^2U=0\), since \(R^2=0\).
Furthermore \((JU)_i-(JU)_j=O(u)\) for active indices.
Indeed the derivative of \(uW_B\) on \(i,i,j\) has
leading expression
\(\lambda_i\lambda_j((JU)_i-(JU)_j)/u+O(1)\) and is
bounded. In particular \(v\) is constant on the active set.

Return to the numerator ratio at scale \(C\), whose matrix
is \(\epsilon^{m/2}B\). Its rank-one part has order \(t\)
and its error has order at least \(m/2\). In degrees at
least four a determinant term needs at least two errors
if nonzero. For \(t>0\) the cost then exceeds \(t+m\).
For \(t=0\) the argument of [the quartic calculation](A_STRICT_QUARTIC.md),
§2, with order unit \(m\), gives that the only possible
term in degrees at least four at order \(m\) is proportional to
\[
          (\lambda X)\sum d_i X_i^3
                       -(d\cdot X)\sum\lambda_i X_i^3,
        \qquad d_i=\lambda_i (M^2 U)_i,\qquad X_h=0 .
 \tag{2}
\]
This uses constancy of \(v\) on the active set.
The denominator does not affect these terms, as its
degree-\(j\) coefficients cost at least \(jm/2\) and
the scalar ratio has degree-two coefficients of order
at least \(t+m/2\), with higher ones of order at least
\(t+m\). Since (2) must be divisible by \(\lambda X\),
it vanishes by the same two-letter test. This proves
the degree bound.

## 3. Three jets with a missing index

It remains to exclude \(m=2\delta<\min(C,a+\eta)\).
Then \(b=p\) and \(0\le t<\delta=m/2\), so use (1).
Write \(L=\lambda X\). At scale \(p\), the first three
positive degrees of the scaled scalar in residue are
\[
              L+\tfrac12 H L^2+\tfrac12 L^2 L_1(X)
 \tag{3}
\]
by the repeated factor at order \(m\), with \(H\) allowed
to vanish. Let \(d_0,D_0\) be the first and second log
derivatives of the reduced denominator ratio, and
\(b'_i=(d_0)_i+H\lambda_i/2\). Thus the scaled numerator
\(u W_B\), multiplied by \(\exp(-b'\cdot X)\), has
the following first three degrees in residue:
\[
               L+\tfrac12 L\big(X^tD_0 X+L L_2(X)\big)
 \tag{4}
\]
for a linear form \(L_2\). No higher coefficients at
scale \(p\) are being assumed integral.

We may replace \(1/u\) in (1) by \(1/u+\gamma\) with
\(\gamma\) bounded, subtracting \(\gamma R\) from \(J\).
This keeps the definitions of \(v\) and of \(M^2U\)
unchanged in residue because \(\lambda^tMU=0\).
We can arrange that \(\operatorname{res}J_{ii}=b'_i\)
on the active set. To see this, if the center has moved,
the leading change of the gradient at order \(\delta\)
is parallel to \(\lambda\) by the pure quadratic below
\(m\). Without translation the change has order at least
one. The diagonal from the denominator already reduces to
\(d_0\). This proves the assertion, and the same diagonal
choice holds at \(h\), since \(b'_h=(d_0)_h\).

The active submatrix of \(M\) now has form
\(\operatorname{diag}(b'_i)+U_0\Lambda\), where
\(\Lambda=\operatorname{diag}(\lambda_i)\) on active
indices and \(U_0\) is skew, by the zero mixed quadratic
coefficients of (4). Put
\[
        A_i=M_{ih},\qquad B_i=M_{hi},\qquad
        \beta=\sum_i B_i,\qquad v_i=v_*\quad(i\ne h).
\]
Every index in these expressions other than \(h\) is active.

First we show that \(h\) has no pin of maximal order.
The derivatives of (4) at \(i,i,h\) and at distinct
\(i,j,h\) give, writing \(c_h\) for the coefficient of
\(X_h\) in \(L_2\),
\[
 \begin{aligned}
    2(D_0)_{ih}/\lambda_i+c_h
             &=-\beta A_i/\lambda_i ,\\
    (D_0)_{ih}/\lambda_i+(D_0)_{jh}/\lambda_j+c_h
             &=(A_j-A_i)(B_i/\lambda_i-B_j/\lambda_j).
 \end{aligned}                                                \tag{5}
\]
For the first formula the \(h\)-component of
\((B-b'_i I)^2 e_i\) is \(\beta\lambda_i/u+o(1/u)\),
and its active diagonal entry is \(o(1/u)\) by the zero
quadratic term at \(i\). The translated \(h\)-column
has bounded entries. For the second formula expand the
three-by-three principal minor with diagonal shifts \(b'\);
only the last row at \(i,j\) contributes in residue.

We will also need the active divided differences. Define
\(f_i=B_i/\lambda_i\) and write \(L_2=\sum_{i\ne h}
c_i\lambda_i X_i+c_h X_h\). For some scalars \(r_i\),
\[
 (\lambda_i-\lambda_j)
    \left(\frac{2(D_0)_{ij}}{\lambda_i\lambda_j}+c_i+c_j\right)
       =r_i-r_j+A_i f_j-A_j f_i .
 \tag{6}
\]
To check the correction, take the derivative on \(i,i,j\).
In the determinant use \(B-b'_i I\) twice in column \(i\)
and \(B-b'_j I\) once in column \(j\). Its limiting value
divided by \(\lambda_j\) is the residue of
\[
          ((B-b'_i I)^2)_{ii}-((B-b'_i I)^2)_{ji}.
\]
Indeed each of the two entries individually is \(o(1/u)\)
by the pure quadratic formula at \(i\) and constancy of
\(v\) on the active rows, and their difference is bounded.
Write the bounded difference of \((JU)_i,(JU)_j\)
after dividing by \(u\) in residue as \(z_i-z_j\),
by fixing a reference index. Expansion of the last display
gives
\[
        \lambda_i(m_{ii}-m_{ij}+z_i-z_j)+(A_i-A_j)B_i ,
 \quad
 m_{ij}=(U_0\Lambda U_0)_{ij}+(b'_i-b'_j)(U_0)_{ij}.
\]
Here \(m\) is symmetric. Indeed the \(R J\) contribution
is identical in both rows, \(J R\) gives the difference
in \(z\), and \(J^2\) uses the active submatrix and one
extra product through \(h\). After dividing once more by
\(\lambda_i\), compare with (4), which gives
\(\lambda_i(\gamma_i+2(D_0)_{ij}/(\lambda_i\lambda_j)
+c_i+c_j)\) for a scalar \(\gamma_i\) independent of \(j\).
Subtract the swapped formula, absorbing single-index
terms into \(r_i\), to get (6).

One useful additional restriction is
\[
 c_i=c_*-\frac{2(D_0\lambda)_i}
                      {\lambda_i\|\lambda\|^2},\qquad
 c_h=-\frac{2(D_0\lambda)_h}{\|\lambda\|^2}.
 \tag{7}
\]
In fact \(L_2-L_1\) is a multiple of \(L\) by the
exponential cancellation in (4). The linear term of the
scaled radial Laplace equation for (3) is
\[
 \|\lambda\|^2\nabla L_1+
       2(\lambda\cdot\nabla L_1)\lambda
       +2H(d_0\cdot\lambda)\lambda+2D_0\lambda=0 .
\]
Only the first three positive degrees enter this calculation.

### Elimination of the correction through \(h\)

If \(\beta=0\), the first identity in (5) forces
\(c_h=0\) and \((D_0)_{ih}=0\) for every active \(i\),
since the off-diagonal entries of \(D_0\) are nonnegative
and both signs occur. The second then gives
\((A_i-A_j)(f_i-f_j)=0\) for all pairs. Either \(A\)
or \(f\) is constant, by comparing points in different
level sets. Thus the correction in (6) can be absorbed
into the \(r_i\).

If \(\beta\ne0\), (5) gives for distinct indices
\[
    2(A_i-A_j)(f_i-f_j)=\beta(A_i/\lambda_i+A_j/\lambda_j).
\]
The left minus right matrix, including the diagonal,
has rank at most four (column space in the span of
\({\bf1},A,f,(2A_i f_i-\beta A_i/\lambda_i)_i\)).
Being diagonal, this implies that at most four \(A_i\)
are nonzero. Since there are at least six active indices,
some \(A_j=0\). If all vanish we again have no correction
or maximal pin through \(h\) by (5). Otherwise every zero
index has the same \(f_j=f_*\), and the nonzero indices
have \(f_i=f_*+\beta/(2\lambda_i)\). Using
\(\sum_i\lambda_i f_i=\beta\) shows there are exactly two
such indices, say \(a_1,a_2\). Also
\(\sum_i\lambda_i A_i=0\), from
\(\lambda^t M^2 U=0\) and \(\beta\ne0\).
On subtracting \(f_*\) from \(f\), which changes only
the \(r_i\), the correction in (6) is supported on this
one pair.

Group the letters into maximal pin clusters at order \(p\),
including singletons. The off-diagonal entries of \(D_0\)
are positive within a cluster and zero otherwise.
If \(c_h\ne0\), all but the two distinguished indices
are in the cluster of \(h\) by (5). The growth \(w\) is
constant on that cluster. Since \(w\ne0\) in the sum-zero
space and \(\lambda\cdot w=0\), both distinguished indices
must be outside: a lone outside active index would have
the same growth as the others. But then
\(\beta A_i=-c_h\lambda_i\) at both by (5), contradicting
\(\sum\lambda_i A_i=0\).

Thus \(c_h=0\), and the cluster of \(h\) consists of exactly
\(h,a_1,a_2\) by (5). If at least two other clusters occur,
every triple of active letters in distinct clusters gives
collinearity of the points \((\lambda_i,c_i)\) by summing
(6). All such points then lie on one line. Summing with
a pair from any outside cluster and a third index outside
that cluster shows that the pair entry in \(D_0\) must
be zero. Therefore every outside letter is a singleton.
By (7) all these singleton \(c_i\)'s equal \(c_*\).
Collinearity makes all \(c_i=c_*\), forcing
\(D_0\lambda=0\) by (7). This is impossible because
\(-\lambda^tD_0\lambda\) is a nonempty sum of strict
positive multiples of squared differences.

If just one other cluster occurs, it has at least four
letters. For any two clusters of size at least two,
the cross relations in (6) without correction imply that
the \(c_i\) in the two clusters are affine in \(\lambda_i\)
with a common slope, by taking a rectangular difference.
In either cluster without internal correction this implies
that \(2(D_0)_{ij}/(\lambda_i\lambda_j)\) is constant
on distinct pairs, equal to the opposite intercept minus
the local intercept, by subtracting two cross identities.
This is impossible on four or more letters. Indeed all
pair signs would have to be positive, as some two have
like sign. Writing the cluster pin coordinates as \(z_i\)
gives
\[
            |z_i-z_j|=\frac{c}{\sqrt{|\lambda_i\lambda_j|}}
\]
for one positive constant \(c\). On four ordered real
points the products of distances in the three complementary
pairings cannot all be equal: the crossing product is
the sum of the other two. This excludes the remaining
nontrivial correction case.

### The active clusters without a correction

We are left with (6) without its last two terms, and
\(h\) in a singleton cluster. There must be a nonsingleton
active cluster since \(p>0\). Three or more active clusters
are impossible by the same collinearity argument. Just one
active cluster would give a proper face with all active
letters equal in residue up to their common growth and
the omitted letter at a different growth. Its character
cannot vanish there, by the dimension of the block
representation. Thus there are exactly two active clusters.
If both have size at least two the cross argument above
excludes every cluster of size at least four. With at
least six active letters only two triples remain, which
would both have positive constants
\(2(D_0)_{ij}/(\lambda_i\lambda_j)\), impossible for
opposite intercept differences.

Finally suppose one active cluster has size \(n-2\), the
other size one. For any \(i\) in the large cluster restrict
to \(X_i\) alone at scale \(b=p\). The scaled numerator
of (4) **before** multiplication by the exponential has
bounded coefficients in degrees zero, one and two. In
this single variable it is a sum of \(n\) exponentials
with frequencies \(\epsilon^p M_j\). Its reduction is
a polynomial of degree at most \(n-1\) after normalizing
by the minimum coefficient order. Indeed the differential
equation with these roots expresses every later derivative
in terms of the preceding \(n\) with positive-order
coefficients, and the orders tend to infinity. The
numerator has \(n-3\) distinct nonzero roots in residue
from collision with all other letters of the same cluster,
by alternation at the actual displacements
\(\epsilon^{-p}\log(s_j/s_i)\). If a negative order occurred
there would also be a triple zero at zero, impossible.
Consequently the unnormalized numerator is integral and
its reduction divisible by the reduction of the denominator
ratio, of degree \(n-3\) with exactly those roots.
The reduced scalar has degree at most two. By (3)
\(L_1\) therefore has zero coefficient on every letter
of that cluster. Its coefficient at \(h\) is also zero by
(7), and \(\sum_i (L_1)_i=0\) by translation invariance.
Thus \(L_1=0\). The linear equation in (7) then implies
\(D_0\lambda\) is parallel to \(\lambda\). The singleton
active letter forces the multiple to be zero, again
impossible by the negative sum of squares. This proves
the theorem.

Separate exact controls appear in the
[omitted-slot checker](tools/check_a_strict_omitted.py).
