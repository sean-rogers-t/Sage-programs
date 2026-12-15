# Angular solutions for an arbitrary interval of labels

Work over \(\mathbb C\) for the actual trace-normalized
Springer–Cayley map of \(\mathrm{SL}_n\) on the effective
torus, using the notation of the
[even wall size proof](A_WALL_SIZE.md), in particular
\(Q\subset M=Q+\mathbb Z\lambda\), \(q=[M:Q]\).
Allow **any** positive Dynkin labels on the same interval
of length \(2\le s\le n-2\), with \(n\ge5\).
All results are project deductions.

**Conditional theorem.** If the geometric inverse group
on the \(p\) packets over the ordered Cartan is doubly transitive, then
it contains \(A_p\). The local permutation actions below
are unconditional.

Use \(f=2\) only for a self-dual weight with \(q=1\), and
\(f=1\) in every other case. For self-duality with \(q=2\)
there is a twisted inversion identifying opposite charts,
by the [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md).
Pass to packets by taking just one chart and dividing
the degree bound (10) in the size proof by two in this
case. No two points on the chosen list are then identified,
since twisted inversion reverses the scale order.

Both actions (1) and (2) there hold unchanged with this
convention. In (4) there a positive gap still puts the
first exchange in order at least two. The angular argument
applies also to \(k=1\), when it gives one point. We can
apply the bounds at either end by reversing and dualizing,
since the dual map is the original one composed with
inversion and negated.

## 1. A hook in the last block

Suppose the last positive label is \(k=1\) and put
\(d=l_{j-1}\ge1,\ L=d+1\), with \(j=n-b\). We shall
use
\[
                  P(y)=s_{(L,1)}(y)=h_1 h_L-h_{L+1}
\]
in \(w\ge3\) variables. In \(h_i\) all letters are used
unless indicated. Define
\[
        B=\frac{h_1 h_d}{P},\qquad
        C=h_1-\frac{s_{(L+1,1)}}P.
\]
The angular coordinates are \(Y_i=y_i\partial_i P/P\)
of sum \(L+1\). We claim that a general angular target
admits at least \(2^{w-1}-1\) regular torus inverses
with \(P,h_1,B,C\) all nonzero. They can be chosen with
distinct values, even up to sign, of
\[
      (\prod_i y_i)^v P^{-q} B^{-e} C_*^{-u_*},               \tag{1}
\]
whenever \(C_*\) is \(h_1\) or \(C\), \(u_*,e\ge0\)
are integers and (1) has degree zero. There is no need
to assume the angular map finite on a compactification.

The key identity is
\[
       \partial_i P=(h_1-y_i)h_d(y,y_i) .                     \tag{2}
\]
Here the last argument means one more copy of \(y_i\).
Indeed \(\partial_i h_s=h_{s-1}(y,y_i)\) by the
generating series, and \(\partial_i h_{s+1}=h_s+y_i\partial_i h_s\).
Set the first letter to 1. For each nonempty subset
of the other letters set its \(m\) letters equal to
\(z\) and the remaining letters to zero. Take
\[
   \phi_c(z)=h_d(1,z^c)=
         \sum_{i=0}^d\binom{c+i-1}{i}z^i,\qquad
                            \phi_{m+1}(z)=0 .
\]
In argument lists \(z^c\) denotes \(c\) equal letters.
The roots are simple, nonzero and different from one since
\[
 (1-z)\phi_c'=c\phi_c-(c+d)\binom{c+d-1}{d}z^d .
\]
There is at most one negative real root since the derivative
has the same nonzero sign at every such root. For \(d\ge2\)
choose any nonreal root, and for \(d=1\) take
\(-1/(m+1)\). This ensures \(1+m z\) and
\(1+(m-1)z\) are nonzero.

At such a root,
\[
 \begin{split}
 H:=h_d(y)&=\binom{m+d}{d}z^{d+1},\\
 h_{d+1}(y)&=\frac{m+d+1}{d+1}H,\qquad
 h_{d+2}(y)=\left(1+\frac{m z}{d+2}\right)h_{d+1}(y),\\
 h_{d+3}(y)&=\left(1+\frac{m z}{d+2}
                  +\frac{m(m+d+2)z^2}{(d+2)(d+3)}\right)h_{d+1}(y).
 \end{split}
\]
These follow by subtracting \(z\phi_{m+1}\) from
\(\phi_{m+1}\) and appending the successive last terms
of the series for \(h_i(1,z^m)\). In particular
\(P=m z(m+d+1)H/(d+2)\ne0\), and
\[
  \frac{PC}{h_{d+1}}=-\frac{m z}{d+2}
          +\left(\frac{m^2d}{d+2}+
                    \frac{m(m+d+2)}{(d+2)(d+3)}\right)z^2\ne0 .
\]
The only possible nonzero root of the latter expression
would be positive.

By (2) the nonfirst targets all vanish. The derivative
on the retained \(m\) letters is
\[
     \frac{z(1+(m-1)z)}{P}\frac{\phi_{m+1}'(z)}{m+1}
                         (I+\mathbf1\mathbf1^t).
\]
Indeed differentiating the repeated-letter polynomial
counts the diagonal slot twice. Each zero letter has
only its own derivative in its target row, equal to
\(B\ne0\). Thus every displayed solution is regular.
In perturbing the nonfirst targets freely, expression
(1) on its inverse branch is a unit times
\(\prod_{i\text{ missing}}Y_i^v\). The supports distinguish
these germs, also after squaring. On a nearby general
target the displayed values are therefore all nonzero
and pairwise distinct up to sign.

## 2. Permutations from the hook

Assume \(b\ge2\). If \(j\ge3\), take \(A\) to be the
first \(j-2\) slots, the next \(w=b+1\) slots for
\(P(y)\), and the final slot alone. Write
\[
 R_*=q S_{j-2},\qquad
 G_*=\begin{cases}
        \gcd(u,v)&s\le3,\\
        \gcd(R_*,v)&s\ge4 .
     \end{cases}
\]
Then there is an action of type
\[
       \left( (R_*+v)/G_*,\quad f G_*(2^b-1)\right).           \tag{3}
\]
For \(j=2\) there is instead an action of type
\[
       \left(2,\quad f v (2^{b-1}-1)\right).                  \tag{4}
\]

To see (3) use the three scales of the size proof,
replacing \(h_k\) by \(P\) and \(U\) by \(R_*\).
The coefficient of the first correction from the
last slot is \(B\) by (2) at that zero slot.
For the other gap the correction is
\((\sum_{i\in A}x_i^{-1})C_*\) with \(C_*=h_1\)
if \(s\ge3\). In fact the label at that cut is
then positive. When \(s=2\) it is zero and \(C_*=C\).
Indeed \(\psi=(\prod_{i\in A}x_i)^L\) in this case.
In the numerator of the Weyl quotient there is now
exactly one exchange of exponent sets costing one,
swapping the last of the first set with the first of
the second set. Within the first block it gives
\(\psi\sum_{i\in A} x_i^{-1}\), the Schur polynomial
of the rectangle with its last row shortened by one.
Within the second it gives \(s_{(L+1,1)}\) at the
zero final slot. The exchange has negative sign.
The denominator still gives the correction
\((\sum x_i^{-1})h_1\) before this subtraction.

For \(s\ge4\) the first block is nonconstant in
highest-weight differences, so use its positive
solution and the normal equation (7) of the size
proof. For \(s\le3\) it is a rectangle and
\(R_*=|A|u\). Use separate normals at each of its
letters as in (8) there. In either case the dependence
of the product equation on the angular solution is
the **reciprocal** of (1) with \(e=v,\ u_*=R_*\).
Indeed \(R_*=(b+2)v-q(L+1)\) by the sum of the
partition entries. The angular inverse is regular by §1,
and the nonzero normal coefficients allow the same
invertible change to the variables in (9) of the size
proof. Separation in §1 and the polynomial and loop
argument there prove (3).

For (4) take the first \(w=n-2=b\) slots for \(P\),
and the last two separately, with letters
\((y,\epsilon T,\epsilon Z)\). Fix one \(y_i=1\).
Take \(R_0\) for the leading character term and put
\(\Lambda=\epsilon^{-2v/q}\). The equations are
\[
 \begin{split}
 (R_0/\Lambda)^q (TZ)^v&=(\prod y_i)^{-v}P^q,\\
 \chi_\lambda/R_0&=1+\epsilon B(T+Z)+O(\epsilon^2).
 \end{split}
\]
The two final slots of the leading vector in the log
gradient divided by \(R_0\) are both \(-v/q\). Use
one slot to fix \(R_0/\Lambda\) to leading order,
the traceless first-block differences for the angular
variables, and the final difference divided by \(\epsilon\)
as the normal coordinate. For variables \(TB,ZB\)
this gives their difference and the product equation
with exponents \(v,v\). The angular factor is the
reciprocal of (1) with \(e=2v,\ u_*=0\), which is
homogeneous of degree zero by \(q(L+1)=nv\).
Thus the same argument gives (4). This last
construction works for a more general partition on the
first \(n-2\) letters whenever regular angular points
are provided, with \(B\) the ratio of its extra-letter
linear coefficient to its character.

## 3. Reduction to 26 weights

For \(n\ge24\) follow §§6–7 of the size proof, using also
the [pair bound](A_WALL_CONFIGURATION.md) with exponent
\(T=m\) for \(m\ge16\) pairs. We may take \(b\ge a\).
When \(b\ge n/3\) and \(k\ge2\), the original long-tail
proof works without parity by taking the floor in \(T\)
if necessary. Its estimate before rounding exceeds
\(r\log_2(n\ell)\) by at least \(b\ell\ge8\).

When \(b\ge n/3\) and \(k=1,\ j\ge3\), use (3).
The size of its sets is at least two. The number
of sets is at least \(2^b-1\), so even the weaker
exponent at half the product of the number with
the size less one suffices. Indeed
\(R_*\ge b v(j-2)/j\ge b v/3\) by concavity, so
\[
             T\ge(2^b-1)b\ell/6-1 .
\]
Use \(2^b-1\ge18b,\ n\le3b\), and
\(\log_2(n\ell)\le b\ell\) as before. If \(j=2\),
then \(n=b+2\) and \(b\ge22\). In (4) we have
\(T\ge(2^{b-1}-1)\ell\) and
\(2^{b-1}-1\ge b(b+2)\), also sufficient.

If \(b<n/3\), the bracket in (11) of the size
proof is valid with only half the binomial term.
At \(\ell=1\) it is still increasing in \(s\).
Use \(s\ge(n+5)/3\) since \(3b\le n-1\).
This gives a lower bound of
\[
    n^3/324+7n^2/54+49n/108-95/162>21n^2/100
\]
by division by \(n^2\) and differentiation on \(n\ge24\).
Multiplication by \((r-1)/r\ge22/23\) still gives
more than \(r\log_2 n+3\). The proof for increasing
\(\ell\) is unchanged.

For \(5\le n\le23\), repeat the size proof enumeration
with the same stopping test (12), starting with ones
instead of twos and incrementing by one. It gives
\(1\,148\,033\) lists. Use the tests there, the pair
test above, and both orientations of the original and
hook blocks when available. In particular every larger
symmetric set can supply any smaller symmetric set.
The [exact checker](tools/check_a_wall_size_more.py)
gives precisely the following residual input lists,
up to duality.

| \(n\) | \(a\) | \(b\) | Active labels |
| ---: | ---: | ---: | --- |
| 5 | 1 | 2 | \((1,3,1),(2,1,2),(2,2,3),(3,2,1),(4,1,3),(5,1,1)\) |
| 5 | 1 | 3 | \((1,2),(3,1),(8,1)\) |
| 5 | 2 | 2 | \((1,1)\) |
| 6 | 1 | 2 | \((1,1,1,3),(1,2,1,1),(1,3,1,2),(2,1,2,2),(3,1,1,1)\) |
| 6 | 1 | 3 | \((1,1,1),(1,4,1),(3,3,1)\) |
| 6 | 1 | 4 | \((1,1),(4,1),(10,1)\) |
| 7 | 1 | 3 | \((1,1,1,2),(2,1,2,1)\) |
| 7 | 1 | 5 | \((5,1)\) |
| 7 | 2 | 4 | \((2,1)\) |
| 7 | 3 | 3 | \((1,1)\) |

## 4. Full angular separation on the two omitted slots

In (4) one can use **all** regular angular points in the
generic fiber of \(P=s_{(L,1)}\). The same is true of
\(s_{(3,2)}\) when \(n=5,\ w=3\), the other case below.
More precisely let \(P_w=s_{(L,K)}\) on \(w\) letters
and \(B_w\) be its extra-letter derivative divided by
\(P_w\), so \(B_w=B\) from §1 for \(K=1\).
Set \(q(L+K)=nv\). For \(2\le w\le n-2\) the values of
\[
        D_w=(\prod_i y_i)^v P_w^{-q}B_w^{-(n-w)v}              \tag{5}
\]
are distinct, even up to sign, on all inverses of a
general angular target. We use \(K=1,\ L\ge2\) in every
such dimension or \(K=2,\ L=3,\ n=5\). The angular map
of \(P_w\) is dominant and generically finite since its
log Hessian on the positive ratios is a positive definite
covariance, as in §3 of the size proof.

Here is a proof that allows projective base points.
At \(w\ge3\) take \(y_1=1\) and \(Y_w=\eta\) tending
to zero, with \(Y_i,\ 2\le i<w\) independent
indeterminates, and use Puiseux series over their
algebraically closed coefficient field. Every inverse
satisfies
\[
       \nu P_w=\sum_{2\le i<w}Y_i\nu y_i ,
\]
by differentiating the log along \(\eta\) and taking
constant terms of logarithmic derivatives with respect
to this parameter. Thus \(P_w,y_2,\ldots,y_{w-1}\)
are units. The last letter cannot have negative order.
Indeed the coefficient of \(y_w^L\) is
\(h_K(y_1,\ldots,y_{w-1})\), by branching or by
the alternant. That coefficient and all its log
derivatives would have to vanish at the remaining units,
because \(P_w\) and every \(Y_iP_w\) are bounded.
This is impossible by the symmetric-power argument.

If the last letter is a unit, (5) cannot vanish in
the limit, since \(B_w\) is bounded. If the last
letter tends to zero, the reductions are exactly
the \((w-1)\)-letter angular inverses. They lift
uniquely since the transverse derivative is
\(B_{w-1}\ne0\) there. Indeed the extra-letter
coefficient is nonzero by branching, so is nonzero
at all generic inverses. On these branches
\[
                      D_w/\eta^v\ \longrightarrow\ D_{w-1}.
\]
Hence if the lower-dimensional values are distinct up
to sign, at least one generic value of \(D_w^2\) is
a singleton. The irreducibility argument of §2 of the
size proof gives the result on the entire generic fiber.

On two letters \(1,t\) the character is
\(t^K h_{L-K}(1,t)\). For \((3,2)\) the angular
problem has degree one. For \(K=1\) we have
\(B_2=(1+t)/t\) and the exponent of \(t\) in (5)
at zero is \((n-1)v-q>0\), by \(nv=q(L+1)\).
At angular target \(Y_2=1\) the inverse \(t=0\)
is unramified and no other inverse gives value zero
in (5). Indeed \(t=\infty\) maps to \(L\) and all
other nonzero finite points with that target have
\(P_2\ne0\) by squarefreeness of the geometric
string. This proves the induction.

For \(j=2,\ k=1\) the number of pairs may now be taken
to be at least
\[
                   v\max(1,d-1)(2^{b-1}-1).                   \tag{6}
\]
Indeed every nonreal root in §1 works. There are at
least \(d-1\), and for \(d=1\) the negative root works.
Their continued points are distinct even if their
supports agree at the limit, and (5) separates their
values at a general target. In the residual table this
settles \((a,b)=(1,n-2)\) with labels
\((8,1),(4,1),(10,1),(5,1)\) for \(n=5,6,6,7\),
respectively, by the independent-pair bound.

## 5. The remaining cases with \(j=2\)

For \(n=5\), labels \((1,2),(3,1)\) give respectively
\(P_3=s_{(3,2)},s_{(4,1)}\) of degree five. In both
cases the angular map has degree 13, so (5) gives
13 independent pairs with \(v=1\), enough since
\(p\le625<7\cdot2^{13-5}\).

Here is the plane computation. Use two general linear
combinations of the three log derivatives to calculate
the degree by Bézout. Each coordinate vertex has base
multiplicity \(K^2\). Near \((1,0,0)\) the initial is
\(h_K(y_2,y_3)\) and two general combinations give
relatively prime degree-\(K\) initial forms by the
symmetric-power formula. Thus the intersection
multiplicity there is \(K^2\), for example by blowing
up once. There are no base points with exactly one
zero coordinate by squarefreeness of \(h_{L-K}(1,t)\)
at its nonzero roots. On the torus the base points
are singular zeros.

* For \(s_{(4,1)}\) the exponents in the alternant
  are \(6,2,0\). Taking the Vandermonde in the squares
  gives \(\prod_{i<j}(y_i+y_j)\sum_i y_i^2\).
  There are three ordinary line intersections and
  six transverse line-conic intersections in the torus.
  Each node contributes one, since its two first
  derivatives have independent linear terms. The
  resulting degree is \(25-3-9=13\).
* For \(s_{(3,2)}\) the exponents are \(5,3,0\).
  With \(M(t)=(1,t^3,t^5)^t\), any two evaluation
  columns at distinct nonzero letters are independent.
  At a singular zero with distinct letters their common
  plane must also contain each \(M'(t)\). This would
  give three distinct nonzero roots of
  \(3a t^2+5b t^4\) for some \((a,b)\ne(0,0)\).
  If just two letters coincide, use
  \(M(x),M'(x),M(y)\). Their determinant vanishes, but
  moving the repeated letter differentiates it to
  \(\det(M(x),M''(x),M(y))\ne0\) by independence of
  \(M(x),M(y)\) and the nonzero Wronskian at \(x\).
  The confluent denominator is a unit. All three equal
  is impossible by homogeneity and positivity at ones.
  The degree is \(25-3\cdot4=13\).

For \(n=6\), labels \((1,1)\) give
\(P_4=(h_1^3-\sum y_i^3)/3\). Set the first letter
to one, take a nonempty subset of the other three,
and give its letters signs \(\epsilon_i\). Put
\(M=\sum\epsilon_i,\ h=1/(1-M)\), excluding
\(M=0,1,2\). Set those letters to \(h\epsilon_i\)
and all other nonfirst letters to zero. Then \(h_1=h\),
\(P_4=(h^2-1)/3\ne0\), and all nonfirst targets
are zero. Each zero slot has its nonzero transverse
derivative \(h^2/P_4\). On the retained slots the
ordinary gradient derivative matrix is
\(2h(\mathbf1\mathbf1^t-\operatorname{diag}\epsilon_i)\),
invertible since \(M\ne1\). The angular derivative
differs there by invertible row scalings. This gives
\(3+3+5=11\) regular solutions according to subset
size, hence eleven independent pairs by (5).
Here \(p\le486\). In the pair proof the affine degree
is at least \(2^{10}\) and the projective degree
at least \(2^{11}-1\) over a prime field, still larger
over an extension. The symplectic degree is at least
\(2^4(2^5-1)=496\) by \(2e+1\ge11\).
Thus the sharper direct comparison excludes all these
cases, with the other types excluded by the same
pair argument.

## 6. The \(\mathrm{SL}_5\) weight \((0,1,1,0)\)

Here \(\lambda=(1,1,0,-1,-1)\) in centered coordinates
and \(M=Q\). We claim the effective degree is **170**.
The packets are singletons. The polytope is
\([-1,1]^5\cap\{\sum t_i=0\}\), since a vertex has four
coordinates at bounds and thus the remaining coordinate
is zero. The normal projective toric variety is smooth.
At any vertex the four signed coordinate normals omit
the zero slot and form a basis modulo the all-ones vector.
Using the first four coordinates and translating to
\([0,2]^5\) of sum five, inclusion-exclusion in the
simplex gives normalized volume
\[
                   5^4-5\cdot3^4+10=230 .
\]

Use the [base ideal description](FACE_NONDEGENERACY_CLASSIFICATION.md).
Every proper face is specified by fixing one or more
slots at signs \(+1,-1\). The facet characters up to
monomials are \(s_{(2,1)}\) in four variables or its
reciprocal-variable version. There are no singular zeros
in the open facet since
\(\partial_i s_{(2,1)}=h_1^2-y_i^2\) would require
four signs summing to one. Fixing two equal signs
gives a simplex character with smooth zero set. On
edges and vertices there are no singular zeros.
Fixing two opposite signs gives \(s_{(2,1)}\) on
three variables, a product of the three pair sums.
There are three nodes on its torus. Thus all base
points are these \(5\cdot4\cdot3=60\) points.

For clarity check their scheme structure. Use ratio
coordinates setting a free slot to one. Let \(x\)
be the reciprocal of the letter at the positive slot,
\(y\) the letter at the negative slot, and write
\(G=xy\chi_\lambda\) in this chart. The section
system is \(xy\), the two free log derivatives of \(G\),
and \(xG_x-G,\ yG_y-G\). At each node the free angular
Hessian is nonsingular. Also \(G_y\ne0\), since at
\(x=0\) the facet character after the monomial shift
is \(s_{(2,1)}\) including slot \(y\), with extra
derivative \(h_1^2\) on the three nonzero letters.
Their values are signs with sum \(1\) or \(-1\)
after normalization. By inversion \(G_x\ne0\) as well.
Consequently the two latter sections have independent
linear terms proportional to \(y,x\), and all four
gradient sections span the cotangent space. Each point
is a simple base point and removes one from the degree.
Equivalently one blowup at each point frees the system,
and its fourth intersection number drops by one there.
This proves the stated degree.

It excludes affine and symplectic types, since 170
is not a prime power and is not divisible by four.
For projective degree 170 the field order divides
169, so only the projective line over 169 is possible.
The local \(S_4^2\) from the vertex precludes this,
as fixing two of the first set still gives \(S_4\)
on the second. The two-point stabilizer is metacyclic.
This excludes the unitary, Ree and Suzuki types as
well, and the isolated actions have other degrees by
the [configuration list](A_WALL_CONFIGURATION.md).

## 7. A ternary first block

Take \(a=1,\ j=3\) or \(4\), with \(b\ge2\).
The first three slots have positive labels \(l_1,l_2\)
between them. Put \(L=l_1+l_2,\ K=l_2\),
\(P=s_{(L,K)}(x_1,x_2,x_3)\), \(V=\prod x_i\) and
\(A=\sum x_i^{-1}\). We compute the degree \(N\)
of this angular map and show that **all \(N\) points**
can be used with the remaining block.

### Ternary degree

Write
\[
    m=\gcd(l_1+1,l_2+1),\qquad
    \alpha=(L+2)/m-2,\qquad \beta=(K+1)/m-1 .
\]
Then
\[
 N=(L+K)^2-3K^2-
       (m-1)\big(4(m-2)+3+3m\alpha\big).                      \tag{7}
\]
The plane computation of §5 applies with total degree
\(L+K\). To count the torus singularities, factor
the alternant quotient as
\[
      P=\prod_{i<j}\frac{x_i^m-x_j^m}{x_i-x_j}
                  \ s_{(\alpha,\beta)}(x_1^m,x_2^m,x_3^m).
\]
The second factor is smooth at its torus zeros. In fact
its two positive shifted exponents are coprime. The
argument for \((3,2)\) in §5 gives this after the
étale power substitution, with the following refinement.
For coprime exponents \(c>e>0\) write
\(M(t)=(1,t^e,t^c)^t\). Distinct nonzero evaluation
columns are independent in pairs. A plane through
three distinct columns and all their derivatives would
require three nonzero double roots of
\(a+b t^e+c' t^c\). At such a double root
\(b t^e,c't^c\) are fixed nonzero constants by the
two linear equations. Coprimality leaves only one
possible point. With a repeated letter the Wronskian
proof applies unchanged. In particular the restriction
\(s_{(\alpha,\beta)}(1,1,t)\) has only simple nonzero
roots. Indeed at a repeated pair the derivative in the
pair direction is nonzero at a root, so homogeneity
also gives a nonzero derivative in the final letter.
This restriction has degree \(\alpha\) and nonzero
constant term by branching.

There are \(3(m-1)\) lines from the first factor.
For two different index pairs to give vanishing line
equations the three \(m\)-th powers must agree.
With first letter one, the three letters can be all
distinct in \((m-1)(m-2)\) ways, giving ordinary triple
points. Exactly two equal gives \(3(m-1)\) double
points. The second factor avoids these by positivity
at ones. On each line it gives \(m\alpha\) further
transverse intersections by the preceding restriction.
The base multiplicity at an ordinary \(t\)-fold point
is \((t-1)^2\). In local coordinates the two independent
derivatives of the squarefree initial binary form have
no common projective zero, giving this intersection
number. Together with the three coordinate vertices
of multiplicity \(K^2\) this proves (7).

### Separation of the first block

The reciprocal of its contribution to the normal product
is
\[
           E=V^{-q\lambda_3}P^{-q}A^{-q S_3}.                \tag{8}
\]
All values of **every positive power** of (8) are
distinct on the generic angular fiber. To see this,
use \(x_1=1\) and specialize the last angular coordinate
of \(P\) to zero as in §4. Again \(P,x_2\) are units
and \(x_3\) cannot tend to infinity by the smooth leading
coefficient \(h_K(1,x_2)\). If \(x_3\) stays a unit,
(8) cannot tend to zero. Otherwise put \(t=x_2\).
The derivative of the last target in \(x_3\) at zero
is \((1+t)/t\), the extra-letter ratio of the two-row
partition on the first two slots. For instance the
first exchange across the cut costs at least two since
\(K>0\). After division by the last angular coordinate
to exponent \(q S_2>0\), the limit of (8) becomes
\[
   t^{-q\lambda_3}(t^K h_{l_1}(1,t))^{-q}
               ((1+t)/t)^{-q S_2}
     = t^{q\lambda_1} h_{l_1}(1,t)^{-q}(1+t)^{-q S_2}.
\]
The binary target at \(t=0\) is \(K\), with nonzero
derivative there. This is the only inverse with limiting
value zero, since the target at infinity is \(L\).
The singleton proof of §4 now gives the assertion for
any positive power.

### Disjoint sets

If \(j=3\), take the remaining \(b\) letters to be
\(\epsilon T_i\), individually. The same construction
as in (4) works with \(b\) normals. The first correction
is \(\epsilon A\sum_i T_i\) because the positive label
at the cut ensures the first numerator exchange has
order at least two. The monomial scale along these
letters is \(\epsilon^{-bv/q}\). Take \(b-1\) independent
differences, giving the differences of the \(A T_i\),
and the product equation has exponent \(v\) on each.
Its angular factor is \(E^{-1}\) since \(qS_3=bv\).
There is one set for each phase and angular inverse,
giving type
\[
                           (b,\ f v N).
\]

If \(j=4\), take (7) in the size proof with **every**
angular point in the first block. Its leading Schur
character is \(V^{\lambda_3+v/q}P\), so its constant
there is \(E^{-1}\) up to fixed factors. The hypotheses
on the angular derivative and \(A\ne0\) hold at every
point of a general target. The last symmetric-power
block is unchanged. Fix its target first. The finitely
many ratios to avoid in the first block can all be
avoided, including signs. Indeed a constant ratio
between two distinct generic conjugates of \(E\)
would be a root of unity, by iterating a Galois element
carrying one to the other. This contradicts separation
of all powers. Consequently the two choices give the
full product of their counts in the simultaneous
construction. With \(U=qS_3\) and \(G_0=\gcd(U,v)\)
the type is
\[
            \left((U+v)/G_0,\quad f G_0 N k^{b-1}\right).
\]
As in the size proof the sets are seen on actual
packet labels by lifting the limiting loops.

## 8. Final comparisons

Here are the types supplied by §7 for the indicated rows
of §3, in table order. In the \((6,1,3)\) row omit the
first entry \((1,1,1)\).

| \((n,a,b)\) | \(N\) | Resulting types |
| --- | --- | --- |
| \((5,1,2)\) | \(13,13,10,37,33,31\) | \((2,26),(2,26),(2,30),(2,74),(2,99),(2,62)\) |
| \((6,1,2)\) | \(3,13,13,13,13\) | \((3,27),(7,13),(10,26),(10,26),(7,13)\) |
| \((6,1,3)\) | \(33,21\) | \((3,66),(3,42)\) |
| \((7,1,3)\) | \(3,13\) | \((4,24),(9,13)\) |

Each suffices by direct comparison with the same volume
bound used in §3.

Three remaining inputs use the hook (3). They have the
following data, with \(N_*\) a lower bound on the number
of its angular solutions.

| \((n,a,b)\) | Labels | \(L\) | \(w\) | \(N_*\) | Type | Upper bound for \(p\) |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| \((6,1,3)\) | \((1,1,1)\) | 2 | 4 | 11 | \((3,11)\) | 7776 |
| \((7,2,4)\) | \((2,1)\) | 3 | 5 | 30 | \((3,30)\) | 117649 |
| \((7,3,3)\) | \((1,1)\) | 2 | 4 | 11 | \((3,22)\) | 46080 |

For \(L=2\) the count is the sign computation of §5.
For \(L=3\) take both roots for each support in §1,
since both roots of that quadratic are nonreal.
To justify separation on the **whole** hook fiber, apply
the induction in §4 to (1), starting with
\(e=v,\ u_*=R_*\). At each drop of a letter increase
\(e\) by \(v\), leaving \(C_*\) unchanged on the shorter
alphabet. The same proof works since \(C_*\) is bounded
at any tuple of units with \(P\) a unit. On two letters
\(1,t\) the factor \(C_*\) is either \(1+t\) or
\[
             C=\frac{t h_{L-2}(1,t)}{h_{L-1}(1,t)}.
\]
In the first row the exponent of \(t\) at zero in (1)
is \((b+1)v-q>0\). In the last two rows it is
\((b+1)v-q-R_*=qL-v>0\). These are the only adjustments
to the singleton argument in §4. This proves the enhanced
counts also when a particular extra solution at the
special target has \(C_*=0\).

The last two rows suffice by the numerical exponent
test. For eleven triples use the configuration dimension
table. The binary homogeneous dimension is at least 22,
the odd prime dimension at least 12, and that over a
proper extension at least 11. In particular even the
odd affine degree is at least \(3^{11}\), and the other
bounds also exceed 7776. The remaining families are
excluded by the same stabilizer and divisibility arguments.

**Conclusion.** For every interval of positive labels
as specified at the outset, double transitivity on
packet labels over the ordered base implies containment of \(A_p\).
No excluded small inputs remain in this implication.
It also applies if double transitivity is first
established on the same packets after passage to the
Weyl quotient, with conclusion then on that enlarged
base group. Determinant irreducibility, double transitivity
itself, the existence of an odd packet permutation and
the computation of the full lifted group are separate
issues. For the all-even intervals the needed double
transitivity is in the [determinant theorem](A_WALL_EVEN_DETERMINANT.md).

## 9. Checks

Run the [exact checker](tools/check_a_wall_size_more.py)
with Python and SymPy from this directory.

~~~sh
python -B tools/check_a_wall_size_more.py
~~~

It carries out the integer enumeration and the final
comparisons, including the sharper degree tests.
For a separate check on the ternary degree, it forms
the bivariate character by Jacobi–Trudi in the chart
\(x_1=1\) modulo 65537. It eliminates the last coordinate
at each of two targets \((31,83),(101,141)\) for the
nonfirst angular entries. On deleting the common gcd
of the two resultants, both remaining polynomials are
squarefree of the degree in (7) in all eleven tested
label pairs. This is an independent computation for
these examples. The characteristic-zero degree proof
uses Bézout and the singularity analysis, with no
inference from reduction alone.

The sign points of §5 are checked by direct differentiation.
For §6 the checker uses
\(s_{(2,2,1)}=e_3e_2-e_4e_1\) on the five letters
\((1/x,1,t,u,y)\). Clearing the common monomial
denominator in the four actual gradient components
gives a nonsingular Jacobian at all three nodes in
this chart.
