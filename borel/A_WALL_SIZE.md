# A second local permutation action on type A walls

Work over \(\mathbb C\) with \(G=\mathrm{SL}_n\),
\(r=n-1\ge4\), and a dominant highest weight \(\lambda\)
whose positive Dynkin labels are even and form a single
interval of length \(2\le s\le n-2\). Use the actual
trace-normalized Springer map on the effective torus of
character lattice \(M=Q+\mathbb Z\lambda\), with \(Q\) the
root lattice. In the proof use \(F=D_{\log}\chi_\lambda\)
in place of this map by a constant target rescaling.
All assertions below are project deductions.

**Theorem.** On the ordered target, the inverse group on
the \(p\) deck orbits contains \(A_p\). The same holds on
passing to the common Weyl quotient and Lie base.
Use the [even wall determinant theorem](A_WALL_EVEN_DETERMINANT.md)
for double transitivity and the
[configuration bounds](A_WALL_CONFIGURATION.md)
for the finite group inputs. The proof addresses individual
weights and leaves the sign question separate.

The vertex sets in the
[regular alternating theorem](REGULAR_ALTERNATING_THEOREM.md)
still occur here, with a different height. Their size
alone can be small compared with the volume bound. For
example, for even \(n\ge6\) the weight
\((n-3,1,-1,\ldots,-1)\) has height \(2n-5\) on its two
active positions. Its polytope translated by the
all-ones vector is the simplex of nonnegative coordinates
summing to \(n\) truncated by each coordinate being at most
\(n-2\). Indeed its vertices are the permutations of
\((n-2,2,0,\ldots,0)\). The normalized volume is
\(n^{n-1}-n\,2^{n-1}\). We use another limiting equation
whose independently permuted sets grow exponentially with
the length of a tail.

## 1. Notation and vertex sets

Write the centered weight in decreasing order, allowing
ties. Let \(a,b\) be the sizes of its top and bottom
plateaus. By duality assume \(b\ge a\), so \(b\ge2\).
The active interval runs from position \(a\) to
\(j=n-b=a+s-1\). Put
\[
 \begin{gathered}
   q=[M:Q],\quad u=q\lambda_1,\quad v=-q\lambda_n,\quad
   S_i=\sum_{h\le i}\lambda_h,\quad H=\sum_{i=a}^j S_i,\\
   g=\gcd(q\lambda_1,\ldots,q\lambda_n),\qquad
   f=\begin{cases}2&\lambda\text{ self-dual},\\1&\text{otherwise}.\end{cases}
 \end{gathered}
\]
Here \(q\) is the least positive integer clearing the centered
coordinates. A self-dual weight with even labels has integral
centered coordinates by antisymmetry, so \(q=1\) in that
case. Thus no twisted inversion pairing occurs, and on the
effective torus the packet labels are individual points by
[the deck calculation](UNIVERSAL_TORUS_DECK_THEOREM.md).

By an action of type \((d,m)\) we mean that some subgroup
preserves \(m\) disjoint subsets each of size \(d\) and
induces the full product \(S_d^m\) on them. The first
available type is
\[
                 d=qH/g,\qquad m=fg .                         \tag{1}
\]
Indeed use the [simple vertex basis](SIMPLE_VERTEX_SINGLE_FOLD.md)
as in §5 of the even wall determinant proof. The coefficients
of \(\lambda\) in this basis are positive, distributed
equally on the letters of each active position, and sum
to \(H\). Their gcd after multiplication by \(q\) is \(g\)
because this is a basis of \(Q\). The primitive weight
\(q\lambda/g\) therefore has positive integral coefficients
on all \(r\) letters, so \(d\ge r\). The vertex equation
and loop construction of the regular alternating theorem
give (1). The opposite vertex contributes the second set
of phases when \(f=2\).

## 2. A block of symmetric-power letters

Use \(k=\lambda_j-\lambda_{j+1}\ge2\). Split the slots into
\[
       A=\{1,\ldots,j-1\},\qquad B=\{j,\ldots,n-1\},
                       \qquad \{n\}.
\]
The middle block has \(b\) slots. Define
\[
                    U=qS_{j-1}=(b+1)v-qk>0.
\]
Put
\[
       G_0=\begin{cases}
           \gcd(U,v)&s\ge3,\\
           \gcd(u,v)&s=2 .
              \end{cases}
\]
For \(s=2\) we have \(U=a u\). The **second action** has type
\[
           d'=(U+v)/G_0,\qquad m'=f G_0 k^{b-1}.             \tag{2}
\]
In particular \(d'\ge3\). Indeed concavity of the partial
sums from \(S_0=0\) to \(S_j=bv/q\) gives
\(U\ge b v(j-1)/j\). This exceeds \(v\) for \(j\ge3\)
or \(b\ge3\), and these exhaust the possibilities.

We first verify separation of the \(k^{b-1}\) angular
solutions in (2). Let \(h_t(y)\) denote the complete
homogeneous symmetric polynomial of degree \(t\) on the
\(b\) letters \(y_i\) of \(B\). The angular map on
\(\mathbb P^{b-1}\) is
\[
  [D_i h_k]_i,\quad D_i=y_i\partial_{y_i},\qquad
          Y_i=\frac{D_i h_k}{k h_k}
                 \quad\text{when }\sum_iY_i=1.
\]
This is the finite morphism of degree \(k^{b-1}\) in
[the symmetric power proof](A_SYMMETRIC_POWER_MONODROMY.md).
Indeed the ordinary partials cannot vanish simultaneously
on the nonzero letters, by descending in \(k\) using
\(\sum_i\partial_i h_k=(b+k-1)h_{k-1}\) and
\(\partial_i h_k=h_{k-1}+y_i\partial_i h_{k-1}\).
Setting any other letters to zero gives the same argument
in fewer variables. Thus there are no projective base points,
and the pullback of a hyperplane is \(\mathcal O(k)\).

On the entire inverse of a general angular target the values
of the following homogeneous function are nonzero, finite,
and distinct even up to sign:
\[
        L_B(y)=
        \frac{(\prod_i y_i)^v h_k(y)^{v-q}}
             {h_{k-1}(y)^v h_1(y)^U}.                          \tag{3}
\]
Homogeneity follows from \(U=(b+1)v-qk\). Use the separating
induction of the symmetric power proof on \(L_B^2\).
More generally any degree-zero expression
\((\prod y_i)^e h_k^c/(h_{k-1}^{d_0}h_1^{d_1})\)
works for integral \(e>0,\ c\) arbitrary and \(d_0,d_1\ge0\).
At a general target \(Y_b=0\), the inverses with \(y_b=0\)
are the lower-dimensional angular problem, unramified also
in the extra coordinate since \(D_b h_k/y_b=h_{k-1}\)
on it. At these points dividing the expression by \(Y_b^e\)
and restricting gives \(k^e\) times the expression in one
fewer variable with \(c,d_0\) increased by \(e\).
The induction starts in one variable. Every other inverse
has all its letters and \(h_k\) nonzero and thus cannot
have limiting value zero. Finiteness now gives singleton
values among inverses near this target, by unramified lifting
and the distinct leading coefficients. Equality of the
function partitions a generic fiber into equal-size blocks
by transitivity, so all blocks are singletons. This proves (3).

## 3. The two small gaps

Use the partition \(\mu_i=\lambda_i+v/q\), and let
\(\psi(x)\) be the Schur character of the partition
\((\mu_i)_{i\in A}\) in the variables of \(A\).
Take ratio coordinates in the three groups given by
\[
                   (x_i,\ t y_l,\ t z),\quad i\in A,\ l\in B ,
\]
with one \(x_i=1\) and one \(y_l=1\). Use common scaling to
determinant one, or specify the value of the leading term
\(R_0\) with the following \(q\)-th power. Put
\(X=\prod_{i\in A}x_i,\ Y=\prod_{l\in B}y_l\).
Near \(t=z=0\) with other variables general, the expansions are
\[
 \begin{split}
 R_0^q&=t^{-U}z^{-v}(XY)^{-v}\psi(x)^q h_k(y)^q,\\
 \chi_\lambda&=R_0\left(1+t C_A h_1(y)+z B_0(y)
                                        +O((t,z)^2)\right),\\
 C_A&=\sum_{i\in A}x_i^{-1},\qquad B_0=h_{k-1}/h_k .            \tag{4}
 \end{split}
\]
Here \(\psi,h_k,B_0,h_1\) are nonzero at the chosen
points. We require \(C_A\ne0\) only when \(s\ge3\).
The face Schur polynomial before centering is
\(t^k\psi(x)h_k(y)\), since the final \(b+1\) entries of
\(\mu\) are \(k,0,\ldots,0\). Centering divides by
\((XY t^{b+1}z)^{v/q}\). All exponents in the character
relative to the face have nonnegative degrees in \(t,z\)
by dominance. The \(z\)-linear term at \(t=0\) is the first
extra-variable term of \(h_k(y,z)\).

For the \(t\)-linear term first use the Weyl quotient in
the two blocks \(A\) and its complement. In the numerator
any permutation exchanging exponents across this cut costs
at least \(\mu_{j-1}-\mu_j+1\ge3\) extra powers of \(t\),
by the gap in the shifted exponents. The block-preserving
part divided by the internal denominators gives the product
of characters. The remaining inverse denominator consists
of factors \((1-t y_l/x_i)^{-1}\) and
\((1-t z/x_i)^{-1}\). Thus at \(z=0\) we obtain exactly
\(C_A h_1\) in (4). This argument with \(z\) generic first
is a polynomial identity after taking each \(t\) coefficient,
so it also applies at \(z=0\) and with repeated ratios.

The choice of one \(q\)-th root in (4) gives exactly one
effective point for nonzero \(t,z\). Indeed the ratio
coordinates give the point on the torus with character
lattice \(Q\), and \(R_0\) is its \(\lambda\)-monomial
times a nonzero rational function of the ratios. The
only further relation needed on the torus of \(M\) is its
displayed \(q\)-th power.

Write \(F/R_0\) for the centered log gradient divided by
the leading term. Its leading vector is
\[
 W_0(x,y)=
 \left(\left(D_i\log\psi-\frac vq\right)_{i\in A},
       \left(D_l\log h_k-\frac vq\right)_{l\in B},
             -\frac vq\right).                              \tag{5}
\]
Log derivatives here are taken in the ordinary homogeneous
letters before fixing a ratio representative. In particular
the entries on \(A\) sum to \(U/q\).

Fix the general angular \(B\) target of §2, taking all its
inverses. If \(s\ge3\), choose one positive general \(x\)
and keep its leading \(A\) target fixed. The angular
differential of \(D\log\psi\) on ratios there is invertible.
Indeed its log Jacobian is the covariance of the weights
with positive probabilities, and the orbit of its
nonconstant highest tuple spans affinely the hyperplane
of the prescribed sum. If \(s=2\), \(\psi\) is a monomial
and (5) has every entry on \(A\) equal to \(u/q\).
These choices give a single leading target \(W_0\).

## 4. Normal coordinates and the covering polynomial

Take \(t=\epsilon T,\ z=\epsilon Z\), and set
\(\Lambda=\epsilon^{-(U+v)/q}\) for small positive
\(\epsilon\). Let \(R=R_0/\Lambda\), so
\[
               R^q T^U Z^v=(XY)^{-v}\psi^q h_k^q .           \tag{6}
\]
Seek inverses of \(\Lambda(W_0+\epsilon W_1)\) with
\(W_1\) depending linearly on one parameter. In the self-dual
case also solve with the negative of this target and invert
the source. This works because \(F(t_0^{-1})=-F(t_0)\)
for a self-dual character. Write \(\sigma=1\) in the
first chart and \(\sigma=-1\) in the additional chart.
The leading value of \(R\) is \(\sigma\) by (5).

First suppose \(s\ge3\). Use the transverse linear functional
\[
                  N(W)=\frac qU\sum_{i\in A}W_i+\frac qv W_n .
\]
It kills (5) for every angular input. Use all traceless
components within \(A,B\) and the last slot for the other
target coordinates. These are independent together with
\(N\). After dividing the \(N\) equation by \(\epsilon\),
the limiting normalized system for \(F/\Lambda\) becomes
\[
        N(W_1)=w_2-w_1,\qquad
        w_1=\frac qU T C_A h_1,\quad
        w_2=\frac qv Z B_0.
\]
Indeed the logarithmic gradient of each correction term
in (4) adds its exponent vector times the coefficient.
For \(t y_l/x_i\) this subtracts one on \(A\) and adds
nothing at slot \(n\). For the \(z\) term it adds one at
slot \(n\) and nothing on \(A\). The factor \(R\) in the
limit cancels \(\sigma\). Equation (6) becomes
\[
           w_1^U w_2^v=\sigma^{-q} C\,L_B(y)^{-1},\qquad
           C=(q/U)^U(q/v)^v X^{-v}\psi^q C_A^U\ne0.           \tag{7}
\]
All quantities in \(C\) are fixed independently of \(y\).

Now suppose \(s=2\), **including \(j=2\)**. Use all the
\(a\) functionals
\[
                N_i(W)=\frac qu W_i+\frac qv W_n
                           \quad (i\in A)
\]
together with the last slot and the traceless \(B\) components.
Use \(T_i=T/x_i\) as \(a\) independent variables, which
recover \(T,x\) since one \(x_i=1\). We have
\(X^{-v}\psi^q=X^u\) and \(U=a u\). Hence the normal
equations and (6) give
\[
 \begin{split}
    N_i(W_1)&=w_*-w_i,\qquad
         w_i=\frac qu T_i h_1,\qquad w_*=\frac qv Z B_0,\\
    w_*^v\prod_{i\in A}w_i^u
       &=\sigma^{-q} C\, L_B(y)^{-1},\qquad
                  C=(q/u)^U(q/v)^v\ne0.                       \tag{8}
 \end{split}
\]
In this case \(C_A\) need not be nonzero, since each
\(T_i\) enters separately. In the particular case \(j=2\)
the left block has one slot and the two normal variables
in (8) already give the required polynomial.

In (7) or (8) prescribe the \(N\) or \(N_i\) values so
that the \(w_l\) have the form \(w+c b_l\), with \(c\)
a complex parameter and \(b_l\) general distinct constants,
one of them zero by a translation of \(w\). Set all other
coordinates of \(W_1\) equal to zero. Let \(e_l\) be the
exponents in (7) or (8), of gcd \(G_0\). Substitution
\(w=c z_0\) gives
\[
             P(z_0)=\eta c^{-d'},\qquad
 P(z_0)=\prod_l(z_0+b_l)^{e_l/G_0},\qquad
           \eta^{G_0}=\sigma^{-q} C/L_B(y).                   \tag{9}
\]
There are \(m'\) **distinct** choices of \(\eta\) by (3)
and \(q=1\) when the opposite chart is used.

## 5. Passing from the limit to actual labels

The polynomial argument of the regular alternating theorem
applies to (9), including when it has just two distinct
factors. Here is the verification. The nonzero finite
critical values are simple and different up to all the
finitely many ratios of the \(\eta\)'s. Indeed for real
distinct \(b_l\) the log derivative has one simple zero
in each interval between successive roots. Varying a
free \(b_l\), the log derivative of the critical value
at \(z_0\) is \((e_l/G_0)/(z_0+b_l)\). Thus the ratio of
two different critical values cannot be constant. With
one critical value only, distinct phases already suffice.

For \(P(z_0)=v_0\) the simple swaps away from zero and
infinity generate transitively after conjugation. Otherwise
their orbits give a nontrivial connected power cover on
the punctured line. This would make \(P\) a rational power
of exponent greater than one, impossible by the gcd.
Consequently the group is \(S_{d'}\). The cyclic base
change \(v_0=\eta c^{-d'}\) preserves this group since
the image is normal and still contains the swaps. The
branch points in the punctured \(c\)-line for different
\(\eta\)'s are disjoint by the critical value comparison.
A small loop about any one gives a swap in one set, and
conjugation gives every swap there independently.

At all simple solutions of (9) these limiting systems are
nonsingular. More explicitly take (6) as an additional
equation with \(R\) an additional unknown. The last target
slot fixes \(R\) to first order. The traceless block
equations determine the angular coordinates by their
invertible derivatives, with only \(B\) used in (8).
The remaining normal variables are changed invertibly
to the \(w_l\). Their equations are independent differences
and one product, with last derivative nonzero by simplicity.
All \(w_l\) are nonzero. Equations (4) and (6) give analytic
systems near these points, including the divided normal
equations, since the normal functionals annihilate (5)
identically. Thus a finite collection of compact based
loops giving the product of symmetric groups lifts with
the same action for a common sufficiently small \(\epsilon>0\)
by the implicit function theorem. If necessary perturb
the base point and paths in the full target off the remaining
bad values as in the vertex argument. The displayed inverse
branches are already regular along the paths.

The selected labels are distinct from their ratio coordinates
and (6). In the opposite chart the inverted source has
the opposite order of the \(A,B,\{n\}\) scales, so the two
lists stay disjoint. This establishes (2) on actual points.
No independence between (1) and (2) is assumed.

## 6. Degree bounds and the range \(n\ge24\)

Put \(\ell=\min(u,v)\), write \(l_i\) for the active
labels and set \(W=\sum l_i\). We use the toric degree
bound by normalized volume of the orbit polytope, as in
[the face note](FACE_NONDEGENERACY_CLASSIFICATION.md).
In the present notation it gives
\[
 p\ \le\ q\min\left\{
    (n\ell/q)^r,\quad r!\, W^r,\quad
       \frac{\big(\sum_{i=a}^j i(n-i)l_i\big)^r}{r!}
                       \right\}.                              \tag{10}
\]
Indeed deleting the last centered coordinate identifies
\(Q\) with the standard integral lattice in the other
\(r\) slots. Translate by subtracting the smallest
coordinate value in each slot, first replacing the
weight by its dual if this reduces the translated sum.
This puts the polytope inside the nonnegative simplex of
sum \(n\ell/q\). The \(r\) retained coordinates also lie
in a box of widths \(W\). Finally use the dominant-chamber
simplex in the regular alternating theorem with fundamental
heights \(i(n-i)/2\). Its cutting height is the **full**
height \(\sum_{i=a}^j i(n-i)l_i/2\). All three bounds
acquire the factor \(q\) for the effective lattice.

Recall the [configuration test](A_WALL_CONFIGURATION.md).
An action of type \((D,M_0)\) suffices for alternating
containment if \(32p<7\cdot2^T\) with

* \(T=M_0(D-1)\) for \(D\ge13\), or for \(D\ge8\)
  and \(M_0\ge2\),
* \(T=\lfloor M_0(D-1)/2\rfloor\) for \(D\ge3\)
  and \(M_0\ge8\).

The second uses a possibly weaker bound when \(D\ge8\).
We now prove \(T\ge r\log_2(n\ell)+3\) for one of the
two actions when \(n\ge24\). This suffices by (10).

**Long tails.** Suppose \(b\ge n/3\), hence \(b\ge8\).
For the action (2) we have \(m'\ge2^{b-1}\) and
\[
   T=\tfrac12 f k^{b-1}(U+v-G_0)
     \ \ge\ 2^{b-3} b\ell .
\]
Here \(G_0\le v\), and \(U\ge b v/2\) by §2.
Now \(2^{b-3}\ge3b\ge n\) and
\(\log_2(n\ell)\le b\ell\), using
\(\log_2\ell\le\ell-1\) for positive integers.
This gives the required inequality.

**Short tails.** If \(b<n/3\), then \(s\ge n/3+1\).
Since \(2S_i-S_{i-1}-S_{i+1}=l_i\ge2\) on the active
interval, \(S_{a+h}\) lies at least \(h(s-1-h)\)
above the chord between \(S_a\) and \(S_j\).
Indeed subtracting this quadratic leaves a concave sequence.
Summing gives
\[
 qH\ge \frac{s(a u+b v)}2+q\binom{s}{3},\qquad
 T=fg(d-1)\ge\frac{r-1}{r}\left(
           \frac{s(n+1-s)}2\,\ell+\binom{s}{3}\right),        \tag{11}
\]
since \(d\ge r\ge23\). At \(\ell=1\) the bracket is
increasing in real \(s\), by differentiation. At
\(s=n/3+1\) its value is
\[
          n(n+3)/9+n(n^2-9)/162>n^2/4 .
\]
Thus the right side of (11) exceeds \(r\log_2 n+3\),
using \((r-1)/r\ge22/23\) and
\(\log_2 n\le n/5\) from \(n=24\) onwards.
Increasing \(\ell\) by one gains at least
\(3(n-2)(r-1)/(2r)>r\) since \(3\le s\le n-2\).
The required lower bound gains at most \(r\).

## 7. Small ranks

For \(5\le n\le23\) we give a terminating enumeration,
using only integer powers. The
[exact checker](tools/check_a_wall_size.py) implements it.
On each interval put
\[
 c_i=\sum_{h=a}^j\min(i,h)(n-\max(i,h)),\qquad
 c_*=\min_{a\le i\le j}c_i,\qquad
 A=nH=\sum_{i=a}^j c_i l_i .
\]
The expression for \(A\) follows from the inverse Cartan
matrix. Let \(z_*=2\) for \(n<9\), and \(z_*=1\) otherwise.
Given a lower bound \(A_0\) for a family of completions,
discard that entire family when all of the following hold.
\[
 \begin{gathered}
 t_0=\left\lfloor\frac{(r-1)A_0}{rn z_*}\right\rfloor
                  \ge 2r,\qquad n\ge14\ \text{or}\ A_0\ge56n,\\
              64n\,r!\, A_0^r < 7\cdot2^{t_0}c_*^r.          \tag{12}
 \end{gathered}
\]
Indeed \(d\ge r\) gives the first configuration test
when \(n\ge14\). Otherwise \(qH=gd\ge56\) implies
\(g\ge8\) for \(d\le7\) and \(g\ge2\) for \(8\le d\le12\).
Thus a test always applies to (1), with exponent
\[
                  T\ge \frac{(r-1)A}{rn z_*}-1 .
\]
Here rounding loses at most one. Meanwhile \(W\le A/c_*\)
gives \(p\le n\,r!(A/c_*)^r\) in (10). For \(A\ge A_0\),
\(2^{(r-1)A/(rn z_*)}/A^r\) is increasing by the
logarithmic derivative and \(t_0\ge2r\). The last
inequality in (12) therefore suffices throughout the family.

Enumerate \(a\ge1,\ \max(a,2)\le b\le n-a-1\).
Choose the labels in order, running each through
\(2,4,6,\ldots\). At each candidate fill the unassigned
positions by twos to compute \(A_0\). If (12) holds, break
this loop, including all higher values of the current label.
This terminates by exponential growth. Otherwise recurse.
When \(a=b\), discard completed lists larger than their
reversal in lexicographic order by duality.

This leaves \(68\,882\) lists. Use the integer part of
(10) and both actions in the two tests of §6.
Exactly four cases remain.

| \(n\) | \(a\) | \(b\) | Active labels | \((d',m')\) | Upper bound for \(p\) |
| ---: | ---: | ---: | --- | --- | ---: |
| 5 | 1 | 3 | \(6,2\) | \(4,8\) | 10000 |
| 5 | 2 | 2 | \(2,2\) | \(3,8\) | 6144 |
| 6 | 1 | 3 | \(2,2,2\) | \(4,8\) | 248832 |
| 6 | 1 | 4 | \(2,2\) | \(4,8\) | 7776 |

For these the sharper eight-triple and eight-four-set
tests of the configuration lemma give alternating
containment directly. This proves the theorem on the
ordered base. The geometric group can only enlarge on
passing to the Weyl quotient. The generic orbit argument
of the [lift proof](REGULAR_LIFT_AND_SIGN.md) then gives
the Lie base conclusion.

Run the checks from this directory with

~~~sh
python tools/check_a_wall_size.py
~~~

In addition to the enumeration, the script checks the
coefficients in (4) in eight examples by Jacobi–Trudi,
including \(j=2\) and an example with \(C_A=0\). It also
checks separation at binary targets \(Y_1=(k+1)/k\)
for \(k=2,4,6\). On the quotient by
\((k+1)h_k(t,1)-t\,\partial_t h_k(t,1)\) it checks
squarefreeness, that the relevant functions are units,
and that the first \(k\) powers starting with one of
\(L_B^2\) span. The arbitrary-parameter assertions
follow from §§2–5.
