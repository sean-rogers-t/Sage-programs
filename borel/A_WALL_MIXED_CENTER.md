# Even central labels without a parity condition on their neighbors

Use a type A genuine wall with the positive labels forming
an interval of at least two positions, \(n\ge5\).
Use \(A,\ell_i\) of the [real edge proof](A_WALL_EVEN_DETERMINANT.md).
The [nonreal calculation](A_WALL_COMPLEX.md), including its
fourth-root argument, gives the edge restrictions
\((1+x_i)^{\ell_i}\) for arbitrary positive active labels.

**Theorem, project deduction.** At every active position
with positive even label, \(\ell_i=0\), whatever the labels
elsewhere. In particular the [odd-center proof](A_WALL_ODD.md)
now applies when the active interval has both parities.

## 1. The single change to the pencil

Keep the notation of §§1–3 of the real edge proof. The
center has label \(2a\), \(H=a(a+1)\). A neighbor is called
low here if it has label one and high if it has label at least
two. In its group of letters, the second derivative block
of \(Q\) has constant diagonal \(t\) and constant off-diagonal
\(q\), as follows. The slope is \(\kappa\).

| Group | \(t\) | \(q\) | \(\kappa\) |
| --- | ---: | ---: | ---: |
| Siblings | 2 | 1 | \(a\) |
| High neighbor | 2 | 0 | 1 |
| Low neighbor | 0 | \(-1\) | 1 |

The cross entry is still \(1\) from a sibling to a
neighbor and \(-1\) between opposite neighbors. All the
orders, the monic factor and the deletion rule (1)–(2)
of that proof hold with this change.

Here is a derivation. At a low neighbor the first
shifted numerator correction has degree two in that
group. For a single letter \(y\) the A2 numerator gives
\[
           -\frac{1-x^{2a+3}}{1-x^{2a+1}}y^2
\]
in the regular logarithm after the standard denominator
terms. With more than one letter, let \(y\) denote the
list of them. The same coefficient multiplies \(h_2(y)\).
Indeed on this path face take the variables \(1,x,xy_l\)
up to permutation and common scaling. The partition
is \((2a+1,1,0,\ldots)\). In the numerator expansion
by the first two rows of variables the two largest
shifted exponents give the constant term after the
edge character and the internal Vandermondes are removed.
The only exchange costing two moves the second largest
exponent into the last block and takes its largest one
back. The Vandermonde quotient there is \(h_2\).
Its common scale \(x^2\) is canceled by the reduction of
the lower of the first two exponents. This gives exactly
the displayed coefficient. At \(-1\) this subtracts
\(h_2(y)\), giving the low row of the table. No
cross terms change because that correction already
uses both degrees at the low position.

We show first that every even center with a sibling
has zero degree. This makes the proof for remaining
endpoints independent of the odd-center proof.

## 2. Centers with siblings

Only a low neighbor needs a new argument.
Retain \(x\) and one sibling \(y\). The resulting
two-letter face of \(A\), homogenized to degree
\(l=\ell_i\), is a symmetric polynomial in \(1,x,y\).
This follows by restricting the orbit hull to this
chain of two consecutive roots with labels \(l,0\)
and using the Weyl action. Its order at
\([1:-1:0]\) is at least \(l\) by the monic initial
of §1 of the real edge proof. Thus the face must be
\((1+x+y)^l\).
Indeed a homogeneous form of degree \(l\) vanishing to
order \(l\) there is independent of the direction
\((1,-1,0)\) by expanding in coordinates through
that point. Symmetry makes it independent of every
difference, and the vertex coefficient is one. This
is also the multiplicity argument in the odd-center
proof.

If \(l>0\), specializing the monic factor on the
sibling axis therefore gives the sole slope \(-1\).
Delete one neighbor letter in (1), keeping this sibling.
In (2) of the real edge proof the slope of its own
slot is \(-4/a+1/(a+1)\ne-1\) for integral \(a\).
If the neighbor has just one letter, the others on this
axis have slope \(-1/a\). Thus for \(a>1\) this
already gives a contradiction. For \(a=1\), deletion
of this single neighbor leaves the irreducible sibling
pencil, requiring the distinguished slope as well,
again impossible.

Suppose there are at least two low neighbor letters.
After deleting one, the mixed determinant (2) is
irreducible. To verify this repeat the axis proof
in §2 of the real edge proof with the following data.
The low distinguished slope \(1/H\) differs from
every other slope on its axis. The two-coordinate
nonsquare test reduces to the nonzero difference
\[
       (4/a-1/(a+1)-1)(-1/H-1/a)
                     -a/(a+1)^2=-8/(a^2(a+1)).
\]
Hence the same factor must take all distinguished
roots. A remaining factor would have to be linear
on deletion from a repeated group, by induction.
With both groups repeated the mixed and within-group
coefficients at a low letter differ. With just one
group repeated, the only way its same-group input
\(q/\kappa\) can equal the cross input from the
singleton is repeated siblings with \(a=1\).
For clarity, when setting that singleton direction
to zero the remaining pure determinant has the
single-group formula with
\(c=2(t-q)/\kappa,\ e=q/\kappa-\kappa/H\).
The pure low determinant has \(c=2,\ e=-1-1/H\);
\(c+le\ne0\) for all positive integral sizes \(l\).
Thus the irreducibility and restriction arguments
apply in every size used here. In the equality case
just identified, all off-diagonal entries are one.
The forced linear factor would set
\(h=-\sum p_j\). At that value (2) becomes
\[
    \det\left(\operatorname{diag}(2,\ldots,2,-2)
                   +\tfrac12\mathbf1\mathbf1^t\right)
                               \prod_j p_j\ne0
\]
as a polynomial, by the rank-one formula.
This proves irreducibility after the deletion.
The distinguished slope on the sibling axis
is required again, completing the exclusion.

## 3. Centers with no siblings

A single neighbor group occurs only at an endpoint.
If high and multiple, the neighbor itself has siblings
and just one external letter in the entire diagram.
If it has even label, §2 gives its edge degree zero.
If it has odd label, omit that unique external letter
in the edge formula at the neighbor. The string has
a simple root at \(-1\), so its curvature numerator
is nonzero and all sibling shorter strings are units.
That edge degree again vanishes, independently of the
odd-center proof. Thus the endpoint argument of §4
of the real edge proof applies for high neighbors.
If the single neighbor is low, its
unrestricted determinant (2) after deleting one letter
is irreducible in every positive size by §2. When
\(m=1\) the edge bound already gives zero.

Consider two neighbor groups with at least one low.
For both low use the single-group determinant just
proved, irrespective of differing heights.
For a low and a high group we claim there is
always one deletion giving an irreducible (2).
Delete a singleton if present, leaving a pure
group, unless that would give eight high letters
when \(H=2\), or generally \(4H\) high letters.

Here is a proof addressing the exceptional pure sizes
and the mixed cases. For any low-high list the two
distinguished axis roots always belong to the same
factor in (2). At one low and one high direction the
test reduces to
\[
          (1-1/H)(5-1/H)-(1+1/H)^2=4-8/H .
\]
This is positive except for \(H=2\). In that case
the two-coordinate polynomial actually factors as
\[
   (h-p_{\rm low}-p_{\rm high})
       (h-p_{\rm low}/2+7p_{\rm high}/2).
\]
But the two distinguished roots are both in the second
factor, and distinct from every other axis root.
Thus we still get the same-factor conclusion.

We show that every mixed low-high list of size at
least three gives irreducible (2).
When there is a single high letter, every off-diagonal
entry is \(-1\). Set \(w=h-\sum p_i\). The polynomial
becomes the determinant of
\[
       w I+(\operatorname{diag}(c_i)-\tau\mathbf1\mathbf1^t)
                                           \operatorname{diag}(p),
       \qquad c_i=2\text{ low},\quad c_i=6\text{ high},
            \quad \tau=1+1/H.
\]
The multiaffine test of §2 of the real edge proof
applies since the coefficient difference on any pair
is \(\tau^2\) up to sign, and \(1-\tau\sum1/c_i\ne0\).

Now take just one low letter and two high letters.
A factor missing all distinguished roots would restrict
when the low variable is set to zero to the sole omitted
linear factor \(h-p_1-p_2\) on the high variables, by
irreducibility on two high letters. On setting a high
variable to zero, the slope in the remaining high
variable forces the exceptional \(H=2\) factor just
displayed. Hence the candidate is \(h-\sum p_i\).
Putting the three directions at one and \(h=3\)
gives the nonzero determinant of
\[
      \tfrac12
      \begin{pmatrix}
          1&-3&-3\\-3&11&-1\\-3&-1&11
      \end{pmatrix}
\]
by direct substitution into (2), in low-first order.

For larger mixed lists with at least two high letters
remove a letter of a repeated group. The mixed list
remaining is irreducible by induction. A factor
missing all distinguished roots must therefore be
linear and must specialize to the omitted linear
factor. With both groups repeated, the coefficient
of a retained high variable is zero on deleting
another high and \(-1\) on deleting a low, impossible.
With a single low and repeated highs the forced
root is \(h=p_{\rm low}\). At this value the high
block is
\((4I-\mathbf1\mathbf1^t/H)\operatorname{diag}(p_{\rm high})\).
If nonsingular, setting the low variable to zero leaves
a nonzero determinant since the additional diagonal
is \(-\sum_{\rm high}p_i\). At size \(4H\), set all
directions to one. The high block has kernel the
constant line and both couplings to the low letter
are nonzero on it. This finishes the induction.

Thus there is always a deletion with irreducible
unrestricted determinant. If only one low letter and
\(4H\) high letters occur, delete a high. If both
groups are repeated the shortened mixed list also
has size at least three. The remaining cases use
the pure deletion above or size one. Therefore
\(\ell_i>0\) forces \(\ell_i=m-1\), and the
whole \(R/E\) of the real edge proof must be polynomial.

## 4. Testing the leading coefficient

Take \(m\ge3\). We give a useful stronger pole
test. For a real choice of directions with one
negative entry, all others positive and
\(\sum b_i^2/p_i=0\), the form
\(D=\operatorname{diag}(p)\) restricted to \(b^\perp\)
is positive semidefinite of corank one. Its null
direction is \(z_i=b_i/p_i\). This follows by
Cauchy–Schwarz after eliminating the negative
coordinate. The determinant of \(hD+B(0,p)\)
on that hyperplane must vanish identically in \(h\),
since the leading coefficient does. Hence
\(B(0,p)z\parallel b\). Indeed the leading remaining
coefficient first gives zero on the null diagonal.
In a basis completing this vector with the identity
form, the next coefficient gives minus the squared
norm of the null-to-complement column.

Consequently all linear forms
\[
   (Qp)_i+\frac{p_i}{b_i}\left((Qb)_i-\sum_j b_j/H\right)
\]
are identical as polynomials. For detail, they agree
on the indicated reciprocal locus. No nonzero linear
form can vanish there. Set \(1/p_j>0\) independently
for \(j<m\), solve for \(1/p_m\), then let one
of those independent reciprocals tend to zero while
the others stay fixed. This forces each coefficient
before the last to vanish, hence the last too.

The coefficient of \(p_j\) at any other index is
\(Q_{ij}\), so these must be constant away from
the diagonal in each column. Thus with at least
one low letter there cannot be two or more high
letters. With all low or just one high, the common
off-diagonal is \(-1\), giving
\[
           2(t_i+1)b_i=\tau\sum b_j \quad\text{for all }i.
\]
Summing after dividing by \(2(t_i+1)\) would give
\(1=\tau\sum 1/(2(t_i+1))\), impossible since two
low letters already give one before multiplication
by \(\tau>1\).

Finally let \(m=2\), with heights \(b,c\), the
first low. For both low the pole numerator in §3
of the real edge proof is
\[
        2(b^2+c^2)-\tau(b+c)^2.
\]
Its vanishing would give \(H(b-c)^2=(b+c)^2\),
impossible for rational positive heights since
\(H=a(a+1)\) is strictly between consecutive squares.
With the second high the numerator is
\(2b^2+6c^2-\tau(b+c)^2\). This is bounded below
by \((b-3c)^2/2\). Equality at zero would require
\(b=3c\). The center simple coefficient \(d\)
satisfies \(b+c<2d\), while the high neighbor
equation gives \(d<2c\), a contradiction.
This proves the theorem.

The axis factorization at \(H=2\) illustrates why
the nonsquare proof for high neighbors cannot be used
unchanged. What matters is that the two distinguished
slopes are in the **same** factor, even at the extra
factorization.
