# Six letters. Resolving the first sextic contact

## Theorem

For \(\mathrm{SL}_6(\mathbb C)\), part B of
[the interval theorem](A_WALL_INTERVAL_GUIDE.md) holds
for **all** consecutive supports of length at least two,
including mixed lists. In particular the finite test for
packet signs can be omitted in this size. Use the same
trace normalization, simply connected and effective
lattices, and three bases as in that theorem.

This is a project deduction. Only a genuine wall with
four odd labels is new. Its support has length four,
with the remaining zero at one end. We prove the
greater-height exclusion for such a competitor when
the marking is either strict or has four positive labels
on one interval. The marking then has at most one pair
of repeated entries. A real competitor over its general
moving fold has the actual target and kernel equations of
[the rank proof](A_WALL_RANK_TWO.md).

The [face reduction](A_WALL_SIX_REDUCE.md) leaves the
five-letter block in two opposite clusters of sizes
three and two. Write \(W\) for its internal space modulo
translation. Subtract the mean of the two-letter cluster
from all five log increments, writing the result as
\((x_1,x_2,x_3,t,-t)\). With these coordinates on \(W\)
the unexchanged block and first exchanged block start,
up to nonzero scalar factors, with
\[
 F=\prod_{i=1}^3(x_i^2-t^2),\qquad G=e_2(x_1,x_2,x_3)+t^2.
\]
See [the tangent calculation](A_WALL_SIX_TANGENT.md).
The other variable is the exterior ratio. The Hessian
of \(G\) is invertible. The conormal \(v\) avoids every
root wall, so its projection to \(W\) is nonzero.

## 1. The two scales must tie

Normalize the competing potential by its height \(H>A\).
Let the contact orders of the six opposite pairs be
\(p_1\ge\cdots\ge p_6=b>0\). These are the orders of
\(x_i\pm t\) on the actual internal displacement. Since
these forms span \(W^*\), the displacement has order
\(b\), with a nonzero leading vector \(Z\). Put
\(T=p_3+p_4+p_5+p_6\). At most two orders can be
infinite by the angular rank argument of
[the product proof](A_WALL_PRODUCTS.md). The Hessian
of the unexchanged term first occurs at \(T\) and cannot
kill the normal there. The first exchange of cost \(D\)
has a nonzero Hessian at \(D\) supported on \(W\).
Indeed its gradient at the exact clusters vanishes,
and its quadratic is \(G\) times a unit. Every other
exchange has strictly larger cost since there is only
one exterior letter. **Thus \(D=T\)** by the kernel
equation. The deeper case \(p_2>b\) is excluded in
the tangent calculation. In that case the first gradient
comes from \(dG(Z)\), and cancellation in the Hessian
would force too many deeper roots to vanish on \(Z\).

It remains that \(p_2=b\), so \(D=4b\). This includes
a possible unique contact of arbitrarily large or
infinite order. Each changed minor has one exceptional
parity among five exponents and vanishes through order
one at the clusters, by the same expansion giving \(G\).
Thus a later exchanged term cannot affect either the
order-\(5b\) gradient or the order-\(4b\) Hessian.
Derivatives of the common unit introduce no terms
there. Write
\[
                      V=F+cG,\qquad c\ne0 .
\]
Up to the same nonzero scalar, these coefficients are
\(dV(Z),D^2V(Z)\) on \(W\), extended by zero. The
scalar and \(c\) can initially depend on the angular
point. All third derivatives have order at least \(3b\).

By the critical point calculation in the tangent proof,
at a nonzero critical point \(D^2V\) is invertible. This
is incompatible with the kernel equation. Hence
\[
        \delta=H-A=5b,\qquad dV(Z)\parallel\lambda .
\]
In particular the exterior entry of \(\lambda\) is
zero. Its covector on \(W\) has first three components
all nonzero, since there is at most one zero slot.
The rank calculation there gives
\(\operatorname{rank}D^2V(Z)\ge2\). The only
possible real rank-one configuration with nonzero
first three gradient entries would make them all
equal. The marking forbids such a triple.

## 2. Why the dimension bound applies to the actual family

Write \(J\) for the normalized Hessian, \(L=1+\delta\)
and \(C\) for the largest order in the angular frame.
There are three angular columns with independent residues
in the five-dimensional space. At least two dimensions
survive projection onto \(W\). The internal velocities
have order at least \(b\) since the ratios defining the
two clusters are fixed. Thus \(C\ge b\).
If \(C>b\), the order of \(J\) is
\(4b<C+3b\). The [early matrix argument](A_WALL_TRANSFER.md),
§1, using \(3b\) as the lower bound on the order of
third derivatives, forces rank one. More explicitly,
\(2C+3b\le L\) by the paired conormal derivative.
The leading matrix kills the angular residues and
the normal, and is constant in the fastest directions.
Differentiating the normal supplies the remaining
directions needed by that argument. This is impossible.

Consequently \(C=b\). The surviving projections of
the angular residues are derivatives of \(Z\), since
a slower column projects to zero. Thus \(Z\) varies
in dimension at least two over the constants.

We must account for possible variation of \(c\) before
applying a constant-coefficient result. Write \(\rho\)
for the initial unit of the exterior letter divided by
the common internal scale, after putting that letter
at the small end by inversion if needed. On a power
cover the leading scalar of \(F\) is
\(a_0|\rho|^{-H/D}\) and \(c=c_0\rho\), for fixed
nonzero \(a_0,c_0\), absorbing the fixed sign and power-cover
choice into these constants. Indeed the exterior gap is one,
so the ratio has order \(D\). There is only one free
leading ratio. Homogeneity and the determinant-one
condition fix the remaining scale up to finite choice,
and an adjacent exchange increases the exterior exponent
by one. This also follows from the first two powers
in the exterior expansion.

Put \(h=|c|^{1/4}\), \(Z'=Z/h,\ \sigma=\operatorname{sign}c\).
Then the actual target equation gives
\[
     \lambda=a_0|\rho|^{-H/D} h^5\, d(F+\sigma G)(Z').
\]
The exponent of \(|\rho|\) on the right outside the
differential is
\[
              -H/D+5/4=-A/D\ne0
\]
since \(H=A+5b\) and \(D=4b\). Hence \(\rho\) is
algebraic over the coordinates of \(Z'\), and so is
\(Z\). Thus \(Z'\) also varies in dimension at least
two. The [gradient dimension bound](A_WALL_SIX_DIMENSION.md)
gives at most one, a contradiction.

## 3. Return to the group

Mark a four-odd wall input against itself. If its count
of critical packets on the nonconical branch were even,
a second real packet would remain by conjugation.
Greater height has just been excluded. At equal height
[the vertex proof](A_WALL_EQUAL.md) forces the marked
packet. Thus the count is odd. Separate two such inputs
by the same argument, using the competitor's oddness.
Against a strict input mark the strict one and use the
four-odd wall as competitor. Against any input with at
most three odd labels use §4 of [the three-odd proof](A_WALL_THREE.md).
This separates all retained nonconical branches. The
meridian and lift argument of the interval guide proves
the theorem.

The six-letter restriction is substantive here. Additional
exterior variables could change both the first exchange
and the angular dimension lost on projecting to the
active block. The proof uses precisely one exterior
variable at the sextic contact.

## Independent checks

The reduction computes the exchanged quadratic by
confluent moments. The tangent proof obtains the same
form by expanding along a single exceptional exponent.
The [symbolic test](tools/check_a_wall_six.py) independently
checks the divided difference, both families of nonzero
critical Hessians and the surviving coefficient at infinity.
In the opposite-sign chart the third equation cancels at
order two, while the Euler contraction retains coefficient
\(-1/2\). Both facts are necessary. The test checks the
polynomial identities. The rank argument, dimension
comparison and transfer back to the actual moving family
are mathematical deductions.

For a further independent normalization test, the same script
evaluates the uncentered staircase character \(s_{(4,3,2,1)}\)
on
\[
 (1+u x_1,1+u x_2,1+u x_3,-1-ut,-1+ut,\rho u^4).
\]
Via elementary functions and the dual Jacobi–Trudi determinant
it gives, through order six, exactly
\[
                 u^6(-16F+2\rho G).
\]
The test uses the 210 nonnegative integer quadruples of sum
at most six and \(\rho=0,1\). These 420 evaluations prove
the displayed polynomial identity since the terms through
degree six are affine in \(\rho\) and of degree at most
six in the four other variables. Products of falling
factorials indexed by the same simplex give a triangular
evaluation matrix with nonzero diagonal. The test at zero
exterior letter is a polynomial evaluation. This control
does not assume that the displayed paths solve the inverse
equations. The proofs for arbitrary odd labels use the
two independent initial form derivations above.
