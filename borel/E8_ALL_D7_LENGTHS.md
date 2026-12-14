# Exact boundary lengths on the E8 highest-root ray

Use the [D7 trace notation](E8_ALL_D7_ZEROS.md) for the
crosspolytope facet of the E8 weight \(m\theta\),
\(\theta=\omega_8,\ m\ge1\). Work over the complex numbers
with the trace projection. The degree is unchanged on removing
its nonzero trace scalar.

**Theorem (project deduction).** There is an all-\(m\) degree
rule involving only traces of seven vector letters, finite
angular alternants and local critical algebras of rank at
most **625**. No generic target parameters are required.
Every singular point contributes at least twice its Milnor
number to the loss of degree. A quadratic test determines
when this is exact for \(m\ge2\). The entire family of
constant Chebyshev remainders contributes twelve per point.
In particular the normalized Springer–Cayley degree on the
first seven multiples is as follows.

| \(m\) | Loss per D7 facet | Actual degree | Finite on the torus |
|---:|---:|---:|:---:|
| 1 | 0 | 328,320 | yes |
| 2 | 3,360 | 76,792,320 | no |
| 3 | 0 | 2,154,107,520 | yes |
| 4 | 161,280 | 21,168,414,720 | yes |
| 5 | 0 | 128,250,000,000 | yes |
| 6 | 1,938,720 | 547,263,889,920 | no |
| 7 | 3,870,720 | 1,884,338,709,120 | yes |

The small cases supplement the [earlier full-volume proof](E78_FULL_VOLUME.md).
The general rule is a finite formula by polynomial division
and local norms. It leaves the distribution of the remaining
higher polar orders as \(m\) varies open. In particular the
bound 625 is on the local rank, **not** on the number of
singular points or on the series precision in \(m\).

Four companion notes extend this calculation.

* The [independent review](E8_ALL_D7_LENGTHS_REVIEW.md) checks
  the profiles by weighted moments and the radial layers by
  a different root sum.
* The [cubic polar test](E8_ALL_D7_LENGTHS_JETS.md) determines
  the local Jacobian algebra, rules out orders strictly
  between two and three and gives the third coefficient.
* The [one-frequency theorem](E8_ALL_D7_LENGTHS_FAMILIES.md)
  gives a closed all-label loss and every polar order when
  \(R=aT_k+b\), \(a\ne0\). The possible remaining profiles
  with higher undetermined orders have at least two nonconstant
  frequencies and both the quadratic and cubic tests zero.
* The [pin obstructions](E8_ALL_D7_LENGTHS_BOUNDS.md) reduce
  the rank bound to **108**, and to **81** when both polar
  tests vanish. Only the latter cases can need local norms.

## 1. Angular inputs and Milnor numbers

Use \(e_8\) as radial direction and write \(t_i=e^{e_i}\) for
the first seven vector letters, \(x_i=t_i+t_i^{-1}\),
\(b_i=t_i-t_i^{-1}\). Put
\[
 \begin{split}
 N&=m+6,\quad B(X)=\prod_i(X-x_i),\qquad
 T_N(t+t^{-1})=t^N+t^{-N},\\
 T_N&=BQ+R,\quad\deg R<7,\qquad
 f=P_m=[X^6]R .
 \end{split}
\]
The [D7 lemma](E8_ALL_D7_ZEROS.md) gives
\(\partial_{x_i} f=Q(x_i)\).
The complete list of singular face zeros has
\[
       \deg R\le5,\qquad Q(u)=0
           \quad\text{for each free trace }u\ne\pm2.            \tag{1}
\]
For a distinct trace \(u\) let \(s_u\) be its multiplicity,
\(r_u=\operatorname{ord}_u Q\), and write
\(\delta_u=r_u-1\) on free traces, \(\delta_u=r_u\) at pins.
The exact Milnor number is
\[
 \boxed{\displaystyle\mu=
     \prod_{u\ {\rm free}} r_u^{s_u}
                \prod_{u\ {\rm pinned}}(2r_u+1)^{s_u}.}       \tag{2}
\]

**Proof.** At the chosen traces introduce increments
\(\xi_i\). The degree bound on \(R\) implies
\[
   f(x+\xi)=[X^{-1}]\
               Q(X)\prod_i(1-\xi_i/(X-x_i))^{-1}.
\]
Indeed \(R/\prod(X-x_i-\xi_i)\) has no residue at infinity.
Use local trace increments for the free letters and logarithms
at the pins, where
\(\xi_i=\pm z_i^2+\text{higher terms}\).
Give those local coordinates respective weights
\(1/(r_u+1)\) and \(1/(2r_u+2)\). A monomial contributes
only if its total degree in the \(\xi_i\) at **some** \(u\)
exceeds \(r_u\), since otherwise its rational summand has
no finite pole. The weighted initial has weight one and is
\[
             \sum_u \frac{Q^{(r_u)}(u)}{r_u!}
                   h_{r_u+1}(\xi_i^{\rm initial}:x_i=u).
\]
The summands have disjoint variables. Here \(h_d\) denotes
the complete symmetric polynomial. Its gradient has no
nonzero common zero on any coordinate subspace using the
retained derivatives there. For example if all derivatives
of \(h_d\) vanish, contracting with \(x_i^{k+1}\) successively
for \(k=0,1,\ldots\) and using the Newton identities gives
\(h_d,h_{d+1},\ldots=0\). The generating function then forces
all its letters zero. For squared letters apply this on the
nonzero positions. This proves isolation also at the pin blocks.

The initial derivatives therefore form a homogeneous regular
sequence. The associated graded quotient is the quotient by
these initials. One way to see equality is to use their Koszul
relations to lift any cancellation at lowest weight, increasing
the weight at each step in the complete local ring. Equivalently
homogenize with the positive integer weights after clearing
denominators. The special quotient has finite length and
the homogenized equations followed by the parameter form a
system of parameters, so the local family is finite flat.
The Hilbert series gives one factor \((1-w)/w\) per variable
of weight \(w\), yielding (2). This also proves that all the
singular points are isolated, hence finite in number.

A concrete enumeration loops over the pin counts and the
partition of the free count into multiplicities. With \(L\)
the monic polynomial of the distinct free traces, the
single division test equivalent to (1) is
\[
                  \deg(T_N\bmod BL)\le5 .                      \tag{3}
\]
For each multiplicity \(j\) use one monic polynomial of
unknown coefficients for all distinct traces of multiplicity
\(j\). Multiply these polynomials to form \(L\) and their
\(j\)-th powers together with the pins to form \(B\).
Impose \(L(2)L(-2)\operatorname{disc}(L)\ne0\), interpreting
the discriminant of one as one. Solve the coefficient equations
of (3) on this open. Only \(\deg L\le m-1\) is possible.
This enumeration counts geometric angular points. Use (2),
never the scheme multiplicity of the profile equations, for
their local ranks.

## 2. The bound independent of the label

Write \(g\) for the number of distinct traces. The second-order
operator in [the D7 lemma](E8_ALL_D7_ZEROS.md) gives the stronger
divisibility
\[
       \operatorname{ord}_u\big((X^2-4)R''+XR'-N^2R\big)
                       \ \ge\ s_u+\delta_u-1 .
\]
The polynomial on the left is nonzero, by the same argument
excluding \(R=0\) there. Thus
\(\sum\delta_u\le g-2\).
The first integral for the same Chebyshev equation is
\[
             (X^2-4)(T_N')^2=N^2(T_N^2-4).
\]
Since \(T_N-R\) has order \(s_u+r_u\), replacing \(T_N\)
by \(R\) gives
\[
       \prod_u(X-u)^{s_u+\delta_u}
             \ \Bigm|\ (X^2-4)(R')^2-N^2(R^2-4).               \tag{4}
\]
The extra factor \(X^2-4\) at a pin pays for the derivative.
If the right side vanishes identically then
\(R=2\) or \(-2\) by its leading coefficient. Otherwise
\(d=\deg R\) is four or five and
\(\sum\delta_u\le 2d-7\).

For fixed \(\delta_u\) the largest possible product (2) with
\(g\) groups uses all extra multiplicities on the largest
factor. For each \(g=2,\ldots,7\) the upper bounds with
\(\sum\delta_u\le\min(g-2,3)\) and at most two pins are
\(1,243,625,375,75,18\), respectively. The checker enumerates
the seven or fewer integers, each from zero through three.
The constant remainders have \(\mu=1\), as shown in §5.

## 3. Exact all-label rule

By the [orbit-hull and face calculation](E78_FULL_VOLUME.md)
the scaled E8 weight polytope has normalized volume
\(328320\,m^8\). Only the 2160 conjugate D7 facets can
contribute a loss, since the simplex characters have smooth
torus zeros. For one such facet put \(s=e^{-e_8/2}\) and
\[
                  S(s,t)=s^{2m}\chi_{m\theta}.
\]
The outward primitive normal is \(2e_8\) of height \(2m\).
The calculation can use the covering character lattice
\(P(D_7)\oplus\mathbb Z e_8/2\). It has the same primitive
radial valuation, hence is étale also along the open facet.
The kernel lattice at radial grade zero in E8 is \(Q(D_7)\),
of index four in \(P(D_7)\), and of index two in the
integer vector lattice. Thus one can use the **vector**
tuples in (1), choosing either compatible spin lift, and
divide their sum by two. Changing the lift preserving the
vector letters just changes the radial parameter by a root
of unity, since the ambient lattice projects surjectively
onto the radial grades. Likewise simultaneous negation of
the vector letters is invisible on \(Q(D_7)\).

At each ordered vector tuple \(P\) satisfying (1), form the
complete local angular algebra of \(S_z=0\) over the
\(s\)-disk, using seven angular log directions \(z\).
Let \(M\) be multiplication by \(S\) on this finite free
algebra of rank \(\mu\). Define
\[
       d_P=\operatorname{ord}_s
                         \det(s^{2m}Z\,I-M),
\]
where the order is the minimum over coefficients in the formal
indeterminate \(Z\). Write \(e_P\) for the degree in \(Z\)
of its leading coefficient in \(s\). Then
\[
       \boxed{\displaystyle
       N_{m\theta}=328320\,m^8-1080\sum_{P} d_P .}             \tag{5}
\]
The torus map is finite precisely if every \(e_P=0\).
These assertions follow from the
[isolated-facet polar formula](ISOLATED_FACET_POLAR_FORMULA.md),
now applicable by §1. An alternative count uses one representative
per simultaneous negation, multiplying the resulting sum by
2160. Each polar value of order \(c\) contributes
\(\min(c,2m)\) with multiplicity, with a zero value of order
infinity. Thus precision through \(s^{2m\mu}\) suffices.
The norm is over the actual local algebra, including nilpotents.

### Constructing the angular series

Here are two explicit ways to compute \(S\) without constructing
the full character. Use the finite Weyl numerator grouped by
the D7 Weyl group. With first seven coordinates ordered
appropriately the shifted highest weight is
\((N,5,4,3,2,1,0,23+m)\).
For each orbit point dominant for D7 write its coordinates
\((a_1,\ldots,a_7,H)\), and put \(j=2(23+m-H)\). Then
\[
 \begin{split}
 S&= F/\prod_{\beta_8>0}(1-e^{-\beta}),\\
 F&=\sum \det(w)\,s^j
    \chi^{D7}_{a-(6,5,4,3,2,1,0)} .
 \end{split}                                                   \tag{6}
\]
There are 2160 summands before truncation. The denominator
is an angular analytic unit with constant one. The D7
characters use the ratio
\[
       \frac{\det(t_i^{a_j}+t_i^{-a_j})+
             \det(t_i^{a_j}-t_i^{-a_j})}
            {\det(t_i^{7-j}+t_i^{-(7-j)})}.
\]
To evaluate it at repeated letters take remainders modulo \(B\)
in each column and use the determinant of the coefficient matrix
in descending powers divided by two. For integer \(a\) the cosine
column is \(T_{|a|}\) and the sine column is
\(b_i\,\operatorname{sgn}(a) U_{|a|-1}\), where
\(U_{-1}=0,\ U_0=1,\ U_{j+1}=XU_j-U_{j-1}\).
For \(a=\pm(k+1/2)\) use \(U_k-U_{k-1}\) in the cosine
and \(\operatorname{sgn}(a)(U_k+U_{k-1})\) in the sine.
Multiply the determinants respectively by
\[
            A=\prod_i(t_i^{1/2}+t_i^{-1/2}),\qquad
            D=\prod_i(t_i^{1/2}-t_i^{-1/2})
\]
for the half-integral columns. For integer sine columns the
outside product is \(\prod b_i=AD\). These rules follow by
cancellation of the Vandermonde, hence give polynomial identities
even at collisions.

The second method groups by the stabilizer of the highest root.
It gives
\[
        \chi_{m\theta}=
           \sum_{\alpha\in\Phi}
           \frac{e^{m\alpha}}
              {\prod_{\beta:(\alpha,\beta)>0}(1-e^{-\beta})}. \tag{7}
\]
Group the Weyl numerator into right cosets and cancel each
Levi denominator, using the alternation of the full denominator.
All nonpositive \(\alpha_8\) contribute at order at least
\(2m\) after scaling, by expanding any negative-grade factors
with their radial monomials removed first. Positive grade
means fourteen vector roots or 64 half-roots. For a half-root
with \(\alpha_8=1/2\), exactly seven factors have negative grade,
all \(-1\). Indeed among half-roots of negative last coordinate
the positive pairing requires changing exactly one more sign.
No integer root with negative last coordinate pairs positively.
Thus these terms start at order \(m+7\). If denominators
vanish at an angular tuple, cancel them in the sum before
specialization, or use (6).

For (5) it suffices to know \(S\bmod s^{2m}\), though the norm
on the chosen representative may require higher formal precision.
More generally adding \(b s^{2m}V(s,z)\) for a scalar \(b\) and
analytic \(V\) does not change \(d_P,e_P\). Work first over
the generic \(b\)-field as in the proof of the polar formula.
On a polar root the derivative with respect to \(b\) of the
critical value equals \(s^{2m}V\). Hence all terms below
\(2m\) are constant in \(b\) and at order \(2m\) the change
is the common scalar \(bV(0,0)\). The lowest norm coefficient
thus changes by translation of \(Z\), leaving its order and
degree fixed, including on specialization by finite-order
polynomial dependence. Similarly multiplication by a unit
\(1+sV\) is harmless. In the family \(1+b sV\) the parameter
derivative of a critical value is a multiple of that value
of order at least one in \(s\). Its first nonzero term is
therefore constant in \(b\), giving the same conclusion.
These arguments use the finite flat angular algebra at every
parameter, exactly as in the polar formula. In particular
(6) may use just \(F\), and (7) needs only its fourteen plus
64 positive-grade terms.

## 4. Why the first layer always cancels

Use \(F\) from (6) and write \(F=f+sF_1+s^2F_2+\cdots\).
Let \(H_j=[z^j]\prod_i(1-x_i z+z^2)^{-1}\) be the **full**
symmetric power, zero for negative index. Put
\(S_\pm=(A\pm D)/2\). Orient the letters so the first
correction has last spin sign negative. For every \(m\ge1\),
\[
 \begin{split}
 F_1&=-S_- H_m+S_+ H_{m-1},\\
 N F_1&=\sum_i\left(S_+-\frac{x_i}2S_-\right)\partial_{x_i}f
                         +(m/2-N)S_- f .
 \end{split}                                                   \tag{8}
\]
In fact the first two positive-grade dominant rows in (6)
have doubled angular frequencies
\[
    (2N+1,11,9,7,5,3,-1),\qquad
    (2N+2,12,10,8,6,2,0),
\]
with signs minus and plus. The shortest representatives are
the omitted simple reflection and its product on the right
by its single neighbor, respectively. Each additional inverted
root costs at least one and both displayed words have the
indicated grade. For the first row use the half-integral
rule in §3. The coefficient of \(X^6\) after reduction of
\(U_N\) is \(H_m\) by its generating series, giving the
first identity. The second is exactly the two gradient sums
of [the D7 lemma](E8_ALL_D7_ZEROS.md), §2.

In angular log coordinates (8) reads \(F_1=df(V)+c f\)
with regular vector field
\[
          V_i=\frac{A(2-x_i)+D(2+x_i)}{4N b_i}.
\]
Indeed at a plus pin \(2-x_i\) has a double zero and \(D\)
contains a vanishing half-letter. At a minus pin interchange
the roles. The change of variables \(z\mapsto z-sV(z)\)
in angular logs transforms \(F\) into
\[
                  (1+sc) f+s^2 G(s,z).
\]
The critical value on any local polar branch through a singular
zero has order at least two. To see this, divide out the unit
as allowed in §3 and use the total derivative on the branch,
which equals the partial derivative in \(s\). Its coefficient
at order two is therefore \(G(0,z_0)\), with \(z_0\) the
starting point. In particular \(d_P\ge2\mu\).

**Explicit second coefficient.** Expand the remainder as
\(R=c_0+\sum_{j=1}^5 c_j T_j\). Then
\[
 \boxed{\displaystyle
 G(0,z_0)=
 \frac{(N+1)c_1-3(N-3)c_3-(N^2-25)c_5}{2N^2}.}               \tag{9}
\]
For \(m\ge2\) this is nonzero exactly when \(d_P=2\mu\).
If it is zero every polar order is strictly larger than two.

First, the second row above shows that \(F_2\) is the
\(T_2\) coefficient in the Chebyshev expansion of
\(T_{N+1}\bmod B\). Indeed the six lower frequencies are
\(6,5,4,3,1,0\), and moving the top row to the missing
position takes four swaps. By (1),
\((X^2-4)(T_N'-R')\) is divisible by \(B\).
The Chebyshev recurrence thus gives
\[
 T_{N+1}\bmod B=\tfrac12(XR+(X^2-4)R'/N),
 \qquad F_2=\tfrac12((1+1/N)c_1+(1-3/N)c_3).
\]
The degree bound ensures no further reduction is needed.

Second, at the singular zero,
\(G(0,z_0)=F_2-D^2 f(V,V)/2\) by (8).
Set \(J=(X^2-4)R''+XR'-N^2R\). The partial fractions
\(J/B=\sum_u a_u/(X-u)\) have only simple poles by §2.
The residues are
\[
 a_u=\begin{cases}
       -s_u(s_u+1)(u^2-4)Q'(u)&u\text{ free},\\
       -s_u(2s_u-1)u Q(u)&u\text{ pinned}.
      \end{cases}
\]
Apply the Hessian blocks of the D7 lemma. The contribution
of a free group is
\[
         -a_u\frac{[A(2-u)+D(2+u)]^2}{16N^2(u^2-4)} .
\]
For a pinned group take the regular value after canceling
the factor \(u^2-4\) against the indicated products. For
example at a simple plus pin the squared component is
\(\prod_{j\ne i}(x_j-2)/(4N^2)\), and for a repeated plus
pin it vanishes. A simple minus pin instead gives
\(-\prod_{j\ne i}(x_j+2)/(4N^2)\).
Consequently
\[
             D^2 f(V,V)=\frac{J(-2)-J(2)}{4N^2}
                          =\sum_{j\ {\rm odd}}
                              (1-j^2/N^2)c_j .
\]
For the first equality expand the squared numerator, use
\(\sum a_u=0\), \(A^2=-B(-2)\), \(D^2=-B(2)\), and
evaluate \(J(X)=\sum_u a_u B(X)/(X-u)\) polynomially,
including at pins. Substituting gives (9).

## 5. The constant remainders

These singular zeros occur precisely at seven distinct traces
with \(t_i^N=\epsilon\) for every \(i\), for a common sign
\(\epsilon\in\{1,-1\}\). Indeed \(T_N-2\epsilon\) has
double free roots and simple pinned roots. Condition (1)
allows each at most once, and at each such tuple
\(R=2\epsilon\) and \(\mu=1\). This family begins at \(m=6\).

**The polar value has order exactly twelve.** To see the
cancellation use (7). The spin terms begin at \(m+7>12\).
Terms with \(\alpha_8=0\) have in fact order strictly
greater than \(2m\), since at least one grade-negative
root pairs positively with each such root. Thus even for
\(m=6\) there is no extra term through order twelve. In
using this expansion at distinct traces all angular root
denominators are units. The only grade-zero roots are D7
roots, and equality of two traces is exactly the corresponding
reflection condition.

Put \(\Gamma=\{\gamma:e_8/2+\gamma\in\Phi\}\), the 64
angular spin weights. Multiply by the unit product of the
positive-grade root factors. The two vector terms indexed
by \(e_8\pm e_i\) now give
\[
      \frac{K_{+i}t_i^N+K_{-i}t_i^{-N}}{B'(x_i)},\qquad
 K_{\delta i}=(1-s^2 t_i^\delta)
      \prod_{\gamma\in\Gamma,\ \gamma_i=-\delta/2}
                          (1-s t^{-\gamma}).
\]
Indeed the grade-zero denominator for sign \(\delta\) is
\(t_i^{-6\delta}B'(x_i)\). The product of the two \(K\)'s
is \((1-s^2x_i+s^4)\prod_\Gamma(1-s t^{-\gamma})\),
with the second factor independent of \(i\). Divide by the
square root of this common factor, choosing constant one.
Through order twelve the result is
\[
      \sum_i \frac{\sqrt{1-s^2x_i+s^4}}{B'(x_i)}
                       (W_i+W_i^{-1}),
        \qquad W_i=t_i^N\sqrt{K_{+i}/K_{-i}} .                 \tag{10}
\]
The parameter-dependent angular change to \(W_i\) is locally
invertible since the initial log derivative is \(NI\),
including at the pins.

Set all \(W_i=\epsilon\). The **difference** of (10)
from the expression with these factors frozen at \(2\epsilon\)
vanishes to second order in the angular displacements. The
frozen expression for arbitrary distinct \(x_i\) starts as
\[
             2\epsilon \binom{1/2}{6}s^{12}+O(s^{13}).
\]
Indeed \(\sum_i x_i^j/B'(x_i)\) vanishes for \(0\le j<6\)
and is one at \(j=6\) by interpolation. This leading term
is independent of the angles. Hence the angular gradient
on the displayed section vanishes through order twelve.
The actual stationary section has the same precision by the
invertible Hessian. This proves the asserted order, giving
\(d_P=12\) and \(e_P=1\) exactly when \(m=6\) in this family.

For each sign let \(p\) be the number of pinned \(N\)-th roots
of \(\epsilon\) and \(r=(N-p)/2\). Its vector-tuple count is
\[
               7!\sum_{j=0}^p
                    \binom pj\binom r{7-j}2^{7-j}.
\]
Sum both signs, then divide by two for the actual facet.
In particular the constant-remainder loss is explicit in
every exponent \(m\).

## 6. The first seven multiples

The [checker](tools/check_e8_all_d7_lengths.py) works in the
rational polynomial ring of the coefficients of the monic
factors of \(L\). For each profile of §1 it forms
\(T_N\bmod BL\) and equates all coefficients of degree
six or more to zero. On adjoining the inverse of the
separation product in (3), the ideal is either the unit
ideal or the polynomial remainder is forced by ordinary
ideal membership to be one of the following. We use
simultaneous negation of the traces to assume no more
plus pins than minus pins.

| \(m\) | Free multiplicities | Plus, minus pins | \(R\) |
|---:|---|---|---|
| 2 | \(3\) | \(2,2\) | \(4T_4-6\) |
| 4 | \(3,2\) | \(0,2\) | \(-4T_5-6\) |
| 4 | \(3,3\) | \(0,1\) | \(-4T_5-6\) |
| 6 | \(3\) | \(2,2\) | \(9T_4-16\) |
| 6 | \(2,2,2,1\) | \(0,0\) | \(-3T_4\) |
| 6 | \(1,1,1,1,1\) | \(1,1\) | \(2\) |
| 7 | \(1,1,1,1,1,1\) | \(0,1\) | \(-2\) |

There are \(4,20,40,56,65,70,72\) profiles in order.
For the four nonconstant remainders the differences
\(T_N-R\), in order of first occurrence, factor as
\[
       (T_4-2)^2,\quad (T_5+2)^2,\quad
       (T_4-2)^2(T_4+4),\quad T_4^3 .
\]
Membership in the table is thus also sufficient when the
specified divisibility holds, with no additional complex
roots to count. Here \(T_4-2=X^2(X^2-4)\) and
\(T_5+2=(X+2)(X^2-X-1)^2\). In particular the two
label-four profiles have \(\mu=4,3\), respectively, and
(9) gives \(3/2\) in both. The constant cases use §5.
We give details of the two remaining types of local analysis.

### The balanced pins

At \(m=2,6\) with two pins of each sign the only free trace
is zero with multiplicity three. All blocks are nonsingular,
hence \(\mu=1\). In (6) keep the pins fixed and take the
three other traces equal to \(u\). For the angular critical
equations of \(F\) this suffices. The half-letter products
\(A,D\) and their first derivatives vanish at the pins,
and the logarithmic derivatives of the pinned traces are
zero. The remaining derivatives in the free traces agree by
symmetry. Thus stationarity in \(u\) gives the full stationary
section, unique by nondegeneracy.

Here \(F_1,F_3\) vanish identically on this slice and
\(F_4(0)=0\). The leading terms \(a u^2+b u s^2\) have
\((a,b)=(6,3),(36,12)\), respectively, from the D7
determinants in (6). All omitted terms have weight above
four for weights two on \(u\), one on \(s\). The stationary
values start as \(-b^2s^4/(4a)\), giving \(d_P=4\)
in both cases and \(e_P=1\) only at \(m=2\).

### The free cubic at \(m=6\)

The four distinct traces are the roots of \(T_4\), three
used twice and one once. Thus \(Q\) has simple zeros at
the repeated traces and a double zero at the singleton.
The local Hessian has one-dimensional kernel, exactly that
singleton trace direction. Formula (2) gives \(\mu=2\).
Let \(e\) be the unit vector in that position. In trace
coordinates put
\[
      w_i=\frac{(2-x_i)A+(2+x_i)D}{4N},
      \qquad
      C(v)=[s^3] F(s,x-s w+s v e).
\]
The cubic \(C\) has nonzero discriminant. This can be
verified uniformly on all these tuples over \(\mathbb F_{97}\).
The traces are \(b^j+b^{-j}\) with \(b\) a primitive
sixteenth root and \(j=1,3,5,7\). All 32nd roots are in
this field, and the only denominators of the test are
units there. The checker takes each singleton and both signs
of both half-letter products. To vary \(A,D\) along the line
use the square root through order two of the ratio of their
squares to the starting values. The coefficient at order
three requires no higher expansion because \(F_0\) has no
half-letter factors. Four evaluations interpolate the cubic.
This calculation is a nonvanishing certificate in characteristic
zero, since every choice reduces into the tested list.

For clarity, after replacing the six nonsingular coordinates
by their stationary functions of \(s\) and the kernel
coordinate, \(C\) is exactly the homogeneous cubic of the
result on the line of kernel slope \(v\) in the translated
coordinates. Indeed translating first by \(-s w\) cancels the
mixed Hessian term by (8), and the pure quadratic in \(s\)
vanishes by (9). The additional adjustment of the six
coordinates starts at degree two, so cannot affect this
cubic. Its pure kernel coefficient is nonzero by the initial
form in §1. In the resulting plane with coordinates \(s,u\),
the angular equation begins with \(s^2 C'(u/s)\).
Every root approaching zero has \(u=O(s)\) because the
coefficient of \(u^2\) is nonzero. Its limiting slope
annihilates \(C'\) and thus does not annihilate \(C\).
Both polar values have order three, counting multiplicities,
so \(d_P=6,\ e_P=0\).

### Counts and reproducibility

For each specified assignment of the distinct traces to their
multiplicities, permute the seven slots with repeated slots
indistinguishable, and take two vector-letter lifts per free
slot. Include both signs of a profile if different, then divide
by two. The balanced profile gives 840 points. At label four
the \((3,2)\) row gives 13,440 points and the \((3,3)\) row
8,960. At six the free cubic gives 161,280, since the
singleton can be chosen in four ways. The constant rows
give 80,640 and 322,560 at six and seven respectively.
Multiplying by the local lengths gives the loss column
of the first table.

~~~sh
sage -python tools/check_e8_all_d7_zeros.py
sage -python tools/check_e8_all_d7_lengths.py
~~~

For the low layers in (6) the second checker starts at the
shifted weight, reflects in each of the 64 grade-one roots
when the cost increases by a positive amount within budget,
and restores D7 dominance by an even signed permutation.
This reaches every required representative. Any D7-dominant
regular orbit point other than the starting one has a negative
pairing at the omitted simple root. Reflecting there and
restoring dominance lowers the cost, and reversing the step
uses a D7 conjugate of this root. All degrees, signs, valuations
and multiplicities above concern the geometric map on the actual
E8 torus. No arithmetic specialization of the target is assumed.
