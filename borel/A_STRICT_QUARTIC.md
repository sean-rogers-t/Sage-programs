# A quartic identity at a regular normal, including one omitted letter

This is a project deduction for the [second angular contact](A_STRICT_ALTERNATE_FOLD.md).
Write \(n\) for the number of vector letters and \(m\) for
the number of nonzero entries of the marked weight \(\lambda\).
All \(\lambda_i\) are distinct, so \(m=n\) or \(m=n-1\).
Use the full velocity notation \(c,j\), angular scale \(C\),
pin order \(p\), and growing letter vector \(w\) of that proof.

**Theorem.** Assume \(c=1,\ j=0,\ \lambda\cdot w=0\).
For every \(n\ge5\) this is impossible if \(p=0\), including
the exceptional case of a zero entry. There is no denominator
parity hypothesis.

We also prove a pinned version. Suppose the first nonconstant
variation of the full gradient at scale \(C\) has order \(C\).
Then this is impossible if \(q_0=\nu g(0)>p\).
The quartic obstruction at \(q_0\ge C\) works with an arbitrary
real perturbation, without the strict half-order improvement
from the [odd-denominator test](A_STRICT_PINNED_CYCLES_REVIEW.md).
We will specify where a nonzero pin can still enter.

## 1. Reduction to the quartic

Write \(G=Dg\) as in the second angular proof. For \(p=0\)
the variation hypothesis is automatic. The unpinned order
calculation in [the angular argument](A_STRICT_ALTERNATE_JETS.md)
uses no nonzero-coordinate assumption until its final application
of the three-jet lemma. In detail the angular residues of orders
less than \(C\), together with \(w\), have codimension \(l+1\),
where \(l\) counts fastest angular columns. A lower-order variation
would give a gradient on this complement, by slow and radial
differentiation. Its potential would be harmonic by the unpinned
radial equation, and stationary along the projected rank \(l\)
family. After subtracting a constant it would have a repeated
factor, impossible for a nonconstant real harmonic polynomial
as in [the primary proof](A_STRICT_ALTERNATE.md).

Use the order hypothesis from now on. The radial differentiation
and scalar equations give \(0<C<1,\ q_0>0\). A moving pin
satisfies \(p\le C/2\) by the differentiated radial equation
as in (1) of the [cycle proof](A_STRICT_PINNED_CYCLES.md),
using \(C\) in place of one both for the order and the scale.
The scaled potential after removal of its constant and
prescribed linear term satisfies
\[
 \epsilon^{-2C}\big(g(\epsilon^C X)-g(0)
                       -\epsilon^C\lambda\cdot X\big)
                       =H(X)+o(1).
\]
By the second angular proof,
\[
                      \lambda(X)\mid H,\qquad \deg H\ge4 .
 \tag{1}
\]
Here \(\lambda(X)=\sum\lambda_iX_i\). All polynomials are
extended from the sum-zero space by invariance under adding
a common scalar to the letters.

Put \(\tau=\epsilon^C,\ a=\min(q_0/C,1),\ t=1-a,\ D=1+t\),
now measuring orders in \(\tau\). The interpolation argument
of §§2 and 6 of the cycle proof applies to the scalar ratio
at this scale. If needed at \(t=0\), first translate \(X\)
by an arbitrary fixed general vector, so the scalar order
there is exactly \(a\). This leaves the leading gradient,
variation estimates and top homogeneous part intact.
The normalized scalar ratio has form
\[
              1+\tau^t l\cdot X+O(\tau^D),\qquad
                \bar l\propto\lambda,\quad \bar l\ne0 ,
\]
where the remainder has degree at least two. Any omitted
coordinate has \(l_i=O(\tau)\) as the original first-order
error was \(O(\epsilon)\) and \(C<1\). The denominator
in the interpolation formula has entries of order at
least \(1/2\) in its own gauge.

When \(0<t<1/2\) the last section of the cycle proof
gives \(\deg H\le3\), already a contradiction. For
\(1/2\le t<1\) assume \(q_0>p\). Every pair of active
indices has actual pair cost **exactly** \(2t<D\), by
the log derivative of the ratio since the denominator pair
orders are at least \(2(1-p/C)>2t\). Every triangle costs
at least \(D\), by the bound on its two orientations and
their product, since all pair costs are at least \(2t\)
and \(3t\ge D\). Every cycle of length at least four has
a chord with both indices active and therefore costs more
than \(D\) by splitting along this chord and inducting from
triangles. Any term of degree at least four coming from more
than one cycle also has cost greater than \(D\), using costs
at least \(t,2t,D\) for loops, pairs and triangles and
\(4t>D\). These estimates also hold for the denominator
in degrees at least four. The ratio therefore has no terms
of degree four or higher at order \(D\). This contradicts
(1). It remains to analyze \(t=0\).

## 2. The first perturbation already restricts the second

We give the argument more generally in the notation of
[the rank-one estimate](A_STRICT_PINNED_CYCLES.md), §6,
with \(t=0\), order variable \(\tau\), and \(D=1\).
Assume the matrix of the numerator is \(B=R+J\) with
\(R^2=0,\ \bar R=u l^t\) of rank one and
\(\nu J\ge1/2\), in the gauge constructed there. From here
\(l\) denotes its residue, proportional to \(\lambda\),
and \(u\) has ones on the active entries of \(l\), zero
if there is an omitted index \(h\). Set
\[
              M=\operatorname{res}(\tau^{-1/2}J),\qquad v=Mu.
\]
The trace identities at powers two and three, with eigenvalues
of order at least one, give
\[
             l^tMu=l^t M^2u=0.
\]
Indeed in the trace of the cube every word with two \(R\)'s
vanishes by cycling, and the three words with one \(R\)
give the same trace.

Write \(W_B=\det[\exp(X_jB)e_j]_j\).
**The cubic term at order \(1/2\) vanishes.** This follows
by multiplying the scalar ratio through by its denominator.
The latter has degree-\(j\) coefficients of orders at least
\(j/2\), while the ratio is constant plus linear modulo
order one.

Compute that cubic using \(u l^t+sM\) in place of \(B\)
and taking the coefficient of \(s\). This replacement is
legitimate since terms with only \(R\)'s vanish identically.
In a single column the only possibly surviving word is
\(\bar R M\bar R=0\). In three distinct columns there
are two proportional initial \(R\)'s. In two columns only
\(M\bar R\) in the quadratic column and \(\bar R\) in
the linear column can survive. Hence the coefficient at
\(X_i^2 X_j\) is
\[
                        l_i l_j(v_i-v_j)/2
\]
for active \(i,j\). It follows that **\(v\) is constant
on the active set**. This uses no estimate strict at
order \(1/2\).

The quartic at order one similarly uses two \(R\)'s and
two \(J\)'s, so is the \(s^2\)-coefficient for this same
replacement. With fewer \(J\)'s there cannot be a nonzero
term, by rank one and \(R^2=0\). If \(h\) occurs, use
\(X_h=0\), equivalently \(Y_i=X_i-X_h\) elsewhere. This
is allowed by common translation invariance of \(W_B\)
since the frequencies are centered. If all entries are
active put \(Y_i=X_i\).

Restrict the columns to the active rows and indices since
the omitted column is a unit vector. Every word with both
\(\bar R\)'s in a single column vanishes by the trace identities.
With one in each of two columns, both columns project into
the line of \(u\) unless one word begins with \(M^2\).
Here we used constancy of \(v\) on the active rows.
Only \(M^2\bar R\) paired with \(\bar R\) remains.
Thus with \(d_i=l_i(M^2u)_i\) the quartic is
\[
      H_4^*=\frac16\left(
         \sum_i l_i Y_i\sum_j d_jY_j^3
              -\sum_i d_i Y_i\sum_j l_j Y_j^3\right).
 \tag{2}
\]
No denominator term can affect the ratio in this degree
at order one, by the bounds on the ratio and denominator
above. The \(H_4\) in §1 is therefore proportional to (2)
by the original nonzero scalar residue. With no omitted
coordinate \(M^2u\) is already proportional to \(u\),
so the quartic vanishes.

In the application (1) the sum \(\sum l_i Y_i\) divides
(2). It does not divide \(\sum l_i Y_i^3\), by using
just two active coefficients with distinct absolute values
on their weighted sum-zero line. Such a pair exists since
there are at least four distinct nonzero entries. Therefore
\(d\) is proportional to \(l\), and the quartic vanishes
again. Since terms of higher degree have already been
excluded in §6 of the cycle proof, this proves the theorem.

[Exact checks](tools/check_a_strict_quartic.py) interpolate
the original determinant after truncating each exponential
at degree four. These cover 18 cubic and nine quartic
comparisons, including nonzero quartics before the final
divisibility test.

## 3. A consequence for positive angular rank

In the [full velocity argument](A_STRICT_ALTERNATE_RADIAL.md)
for \(j>0\), write \(c\) for the full scale again. Then
\[
                         \nu g(0)\le c-1/2 .
\]
Indeed the degree lower bound \(\deg P\ge3\) already
excludes \(0<t=c-\min(c,\nu g(0))<1/2\). At \(t=0\)
use §2 with the original order variable \(\epsilon\)
and the numerator matrix at scale \(c\ge1\). Formula (2)
holds without parity hypotheses. This time no divisibility
by \(\lambda\) is assumed. Instead \(\partial_w H_4^*=0\):
differentiate the degree-three part of the scaled gradient
in direction \(-\dot{\log s}\), where the dot denotes
\(\epsilon\partial_\epsilon\). By the chain rule this
has order at least \(1+c\), since the preceding degree-two
part has order at least one. Thus \(\partial_w\nabla H_4^*=0\)
and homogeneity gives the assertion. If an omitted coordinate
occurs compare coefficients of \(Y_iY_j^2\) for distinct
active \(i,j\), obtaining
\[
                      (l_i d_j-d_i l_j)(w_j-w_h)=0 .
\]
Unless \(d\) is proportional to \(l\), for every \(j\)
there is an \(i\) making the first factor nonzero. This
would make \(w\) constant, impossible for a nonzero sum-zero
growth vector. So again there is no quartic, contradicting
the degree bound.

This last argument upgrades the odd-denominator result
without requiring odd denominators. The second angular
case still requires control at pins when the first variation
has order less than \(C\) or the central scalar order does
not exceed \(p\).
