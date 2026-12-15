# Effective dimension of the fast cycle polynomial

This is an independent audit and a refinement of the
[fast cycle calculation](A_STRICT_CYCLES.md) for the
[strict type A question](A_STRICT_SESSION.md). The statements
are project deductions over characteristic zero, with the ordered
valuations and matrix assumptions of the fast calculation.

## Check of the determinant argument

Take its cost \(d>0\). One can derive the cycle assertion by
choosing the least length of any failure, and then a
minimum-cost directed Hamiltonian cycle of cost \(c\le d\)
on its support. Two distinct minimizers have an arrow of the
second which skips at least one vertex of the first. That arrow
followed by the return path in the first gives a shorter simple
cycle. The balanced remainder splits into cycles. Each shorter
cycle costs at least \(d\), and there can be at most one
Hamiltonian cycle in that decomposition. If there is one,
there are at least two shorter cycles as well. Otherwise there
are at least three shorter cycles. Both contradict total cost
\(2c\). A proper product in the determinant has cost greater
than \(d\), using two loops for the smallest all-loop case.
So the unique minimizing term survives, and the minor hypothesis
forces \(c=d\). This includes the length-two initialization.

In the matrix exponential expansion the convention of using
the \(j\)th column of \(\exp(X_j B)\) accounts for lengths
ending at \(j\). Following the permutation row along the path
to each chosen column closes the walks. A closed walk of length
at least two and cost at most \(d\) must be one simple cycle,
since each piece in its decomposition costs strictly more
than \(d/2\). This gives the indicated \(Z_C\) with the sign
of a permutation cycle on its selected vertices. It also
verifies the trace computation independently:
\(\tau^{-d}\operatorname{tr} B^k\) reduces to \(k\) times the
sum of the coefficients of length-\(k\) cycles, and is zero
for \(k\ge2\) by the eigenvalue bound.

The scale hypotheses in the cited proof suffice. The radial
equation bounds the trace of the spatial Jacobian after rescaling
by order at least \(b-p>e\), since the centered gradient is
bounded. Its transverse rows have order at least \(e\), and
symmetry gives the same estimate for the radial row away from
the radial column. The trace gives the remaining entry. The
orders of terms from the log Weyl denominator are at least
\(j(b-p)\) for \(j\ge1\). Thus \(2(b-p)>e+b\) gives both
strict bounds used for the numerator. Moreover
\(b>(e+b)/2\) for the eigenvalues including a possible zero.
These arguments do not justify dropping \(w\cdot\lambda\ne0\)
or relaxing the strict comparisons.

## A stronger degree bound

Write
\[
       H=\sum_C c_C Z_C,\qquad
       V_H=\{u:\partial_u H=0\},\qquad E_H=V_H^\perp,
\]
including all the minimum cycles of cost \(d\) with their
nonzero residual products. The effective dimension means
\(n-\dim V_H\). The polynomial is invariant by common translation.

**Theorem.** If the maximum length \(k\ge3\) is attained by
at least two cycles, then
\[
                         \deg H\le\dim E_H .
 \tag{1}
\]
The trace property implies the required multiplicity of the
maximum. If the maximum is two the same conclusion holds over
a formally real field by the trace property, since a nonzero
real symmetric matrix of trace zero has rank at least two.
We do not use that last assertion for complex matrices.

To see this, first note that the nonzero squarefree coefficient
on the support of each cycle cannot cancel with any other
cycle. Thus the maximal occurring length \(k\) is the degree.
There is an exact deletion identity for \(i\in C\):
\[
           \partial_i Z_C
                  = Z_{C\setminus\{\operatorname{pred}(i)\}}
                       -Z_{C\setminus\{i\}} .
 \tag{2}
\]
Use the induced cyclic order, and read a singleton as \(X_j\).
If the predecessor was unselected, differentiation removes one
arrow from the gap ending at \(i\), giving the first term with
\(i\) selected in the shorter cycle. If both were selected, it
removes the degree-one letter \(i\), giving the negative of the
second term with the predecessor selected. The terms in the
two shorter cycles in which the designated letter is unselected
are identical and cancel. This also works directly in length two.
In particular the coefficient following deletion of \(i\) in
\(\partial_u Z_C\) is \(u_{\operatorname{succ}(i)}-u_i\).

Here is the needed compatibility of different cycles. If two
minimum cycles share distinct vertices \(a,b\), swap their
directed paths from \(a\) to \(b\). The two resulting nonempty
closed walks have total cost \(2d\). Each costs at least \(d\),
and neither can have a repeated vertex apart from closure,
since then splitting there would cost at least \(2d\) on
that walk alone. Both walks are minimum cycles. The two
original paths therefore had equal cost and contained the
same common vertices between \(a\) and \(b\). In particular
the cyclic order on all common vertices agrees.

Fix a length-\(k\) minimum cycle \(C\). Let \(I_i\) consist
of the possible vertices \(j\) in a length-\(k\) minimum cycle
on \((C\setminus\{i\})\cup\{j\}\), including \(j=i\).
Every replacement occurs in the very same gap of the common
cyclic order as \(i\). Indeed if the two extra vertices lay
in distinct gaps, a path swap would give a minimum cycle
of length \(k+1\). Moreover the \(I_i\) are disjoint.
Otherwise an outside vertex could replace two different
vertices of \(C\). The two replacement cycles then have
\(k-1\) vertices in common, so their two distinct vertices
would have to occur in the same gap. This is impossible:
the common outside vertex occurs immediately **before**
that gap in one cyclic order only if it is the predecessor
of the other replaced vertex, and similarly in the reverse
order. More directly, insert the outside vertex once at
each of the two slots in two separate copies of \(C\).
If the slots are nonadjacent, the common cyclic orders
disagree. If adjacent, the unique vertices are on opposite
sides of the outside vertex, in different gaps since \(k\ge3\).

Use the squarefree coefficient on \(C\setminus\{i\}\)
in \(\partial_u H\), of degree \(k-1\). By (2) its vanishing
requires the vector
\[
  \Omega_i=\sum_{j\in I_i} c_{C-i+j}
                         (e_j-e_{\operatorname{succ}_C(i)})
\]
to annihilate \(u\). Thus \(\Omega_i\in E_H\). These \(k\)
vectors have rank at least \(k-1\), since the coefficient
of \(e_i\) in \(\Omega_i\) is nonzero and only the preceding
vector can have another contribution there. A dependence is
therefore determined by its coefficient at a single position.
If a replacement is possible, its outside coordinate appears
in just one vector, forcing that coefficient and then all
coefficients of any dependence to vanish. If no replacement
is possible, the span is the space of sum-zero vectors on \(C\).
A second length-\(k\) cycle has a vertex \(j\) outside \(C\)
by support uniqueness. Its own \(\Omega_j\) has a nonzero
entry there, extending the rank to at least \(k\).
This proves (1).

Only the directions killing the maximal **homogeneous part**
were used. The bound thus applies also to its effective dimension.

## Why effective dimension cannot simply be transferred

At a fast **primary** scale let \(E_H\) refer to the whole
primary polynomial before the secondary anisotropic change.
The same bound, for a Newton profile arising as in the final
section of [the cycle note](A_STRICT_CYCLES.md), is
\[
                        m+\deg\Sigma+1\le \dim E_H .
 \tag{3}
\]
In particular if this dimension were at most \(1+\operatorname{rank}P\)
for the limiting tangential map, the profile would be impossible.
Indeed all of its nonconstant coordinate polynomials are products
of primes of \(\Sigma\), so their differential rank is at most
the number of primes and hence at most \(\deg\Sigma\).

Here is a counterexample to that proposed dimension transfer **for
the cycle hypotheses alone**. It satisfies the prescribed spectrum as
well as the minor and trace tests. It does not construct an actual
character arc.

Take \(n=9\), marked simple-root coefficients
\[
                   a=(6,10,12,13,13,12,10,6).
\]
The Dynkin labels are \((2,2,1,1,1,1,2,2)\), so this is strictly
dominant. For the endpoint pair \(1,8\) the normal \(v\) can be
taken as \(e_1+e_9\) modulo common translation. Both exponents
at simple indices \(3,6\) in the reciprocal graph are one.
Use the seven symbols \(A_\pm,X_\pm,Y_\pm,Z\) and another
letter \(W\), ordered so that
\[
        A_\pm=(1,2),\quad X_\pm=(3,4),\quad Z=5,\qquad
                   Y_\pm=(6,7),\quad W=8.
\]
The ninth letter is isolated. In formulas on the log-displacement
space we reuse these names for the corresponding coordinates and
put \(X=X_+-X_-\), \(Y=Y_+-Y_-\).
Fix \(0<\rho<1\) rational. Work first over the field of
\(\delta\)-Puiseux coefficients with primary parameter \(\epsilon\).
Take primary scale \(b>1\) and \(d=b+1\). Give the matrix the
following off-diagonal entries, counting signs as \(\pm1\):
\[
\begin{array}{ll}
 A_\alpha\to X_\beta:\ \beta,&
 X_\beta\to Y_\gamma:\ \gamma,\\
 Y_\gamma\to X_\beta:\ -\beta\epsilon^d,&
 Y_\gamma\to Z:\ -2\delta^{1+2\rho},\\
 Z\to W:\ 1,& W\to A_\alpha:\ \alpha\epsilon^d,\\
 A_\alpha\to W:\ 2\delta^{1+\rho}.&
\end{array}
\]
All other entries initially vanish. For the three pairs change
to their even and odd basis vectors. The even vectors are killed,
and the span of the even vectors together with \(Z,W\) contains
the image. Inside that span \(W\) maps to \(Z\) plus an even
vector, and \(Z\) maps to an even vector. Hence the ordering
\[
                 \text{even vectors},Z,W,\text{odd vectors},9
\]
makes the matrix strictly upper triangular. Add to its diagonal
**in this basis** any prescribed \(\epsilon^b M_i\), for instance
the shifted weights of a strict input. This sets the spectrum
exactly. In the original basis it only adds loops and internal
pair entries of primary order at least \(b>d/2\). An internal
pair cycle costs at least \(2b>d\), and any closed walk using
arrows between slots already costs at least \(d\) on those
arrows alone. Thus no new contribution at cost \(d\) is possible.
All principal minors satisfy the requisite bounds.

The primary polynomial is
\[
 H=XY
  +2\delta^{1+\rho}\sum_{\alpha}\alpha Z_{(A_\alpha,W)}
  -2\delta^{1+2\rho}
      \sum_{\alpha,\beta,\gamma}\alpha\beta\gamma
                Z_{(A_\alpha,X_\beta,Y_\gamma,Z,W)} .
 \tag{4}
\]
These are all minimum cycles. Their sums of coefficients vanish
at each length. The limiting polynomial without widening the
normal direction is \(XY\). The primary degree, however, is five.

In the last sum every surviving monomial must involve the
chosen \(X_\beta\) and \(Y_\gamma\), by cancellation of the
two choices for an omitted slot. Thus the degree in \(A_+\)
is at most three. Formula (2) applied three times gives
\[
  \partial_{A_+}^3 Z_{(A_+,X_\beta,Y_\gamma,Z,W)}
             =Z_{(A_+,X_\beta)}-Z_{(X_\beta,Y_\gamma)} .
\]
Summing with the signs \(\beta\gamma\) gives \(XY\).
Consequently at \(A_+\) displaced by \(\delta^{-\rho}t\)
and all transverse coordinates bounded, the normal derivative
\(\delta^{-1}D_v H\) reduces to
\[
                            2t-t^2XY .
\]
The ninth coordinate still does nothing. Derivatives in fixed
transverse directions have limit those of \(XY\), since the
additional potential terms after substitution have order at
least \(1-\rho>0\).

Center the two pair differences at \(-1,-1\) and the widened
variable at \(1\), writing the new differences as \(X,Y\) again
and the new widened variable as \(t\). Modulo the prescribed
constant output translations, the two varying tangential
coordinates, in the signs of the marked chart, are
\(P_3=1-Y,\ P_6=1-X\). The others can be held at one in
this model. The centered normal profile is
\[
          Q=2(1+t)-(1+t)^2(1-X)(1-Y).
\]
Thus \(Q_t=0\) gives the actual reciprocal expression
\(Q=1/(P_3P_6)\) in this **polynomial model**.
It has \(m=2,\deg\Sigma=2\) and tangential rank two, yet the
primary polynomial has degree five. In particular (3) cannot
be used with the limiting rank plus one in place of the
primary dimension.

The example retains further necessary conditions. All the
cycles annihilate the direction constant on positions one
through eight and adjusted to have sum zero by its ninth entry.
This direction has nonzero pairing with \(\lambda\). Also all
power sums of ordinary derivative orders at least two kill
(4). Indeed for \(2\le j<k\), applying \(\partial_i^j\) to a
single \(Z_C\) of degree \(k\) gives the difference between
deleting the \(j\) preceding vertices and deleting the \(j\)
consecutive vertices ending at \(i\). This follows from (2),
since the term deleting \(i\) is killed by the next derivative.
Summing over \(i\) telescopes. At \(j=k\) the sum is \(k\)
and cancels by the trace identity.

The abstract matrix above need not be the conjugate of
\(\operatorname{diag}(M_i)\) by columns of a **single
generalized Vandermonde matrix** \(E_{ij}=s_j^{M_i}\). Nor
does the model prescribe all higher corrections to the target
and stationary equations. In particular it does not contradict
the [first-correction obstruction](A_STRICT_PARITY_CORRECTION.md).
It shows why a proof using only the minimum-cycle list and its
differential identities will need additional input.

Run [the exact checks](tools/check_a_strict_parity_cycles.py)
with Python and SymPy. They verify (2) through length seven,
the full power-sum identities for (4), and the anisotropic
stationary profile. In this example the effective dimension of
the highest homogeneous part is exactly five, so (1) is sharp.
Four independent rational checks compute truncated matrix
exponentials and use Jacobi's determinant formula at primary
orders \(b=2,d=3\), with \(\rho=1/3\). These finite controls
are distinct from the general proof.
