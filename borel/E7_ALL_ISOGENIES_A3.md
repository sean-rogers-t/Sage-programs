# E7 oriented escape – the A3 congruence case and larger chains

Let \(F=D\chi_\lambda\) for any faithful irreducible highest
weight, with the trace identification understood. Use the
oriented order \(E_F(r)\), primitive \(r\in N=Q^\vee\) dominant,
and zero diagram \(J\) as in [the parity note](E7_ALL_ISOGENIES_PARITY.md).
Put \(p_i=\langle\lambda+\rho,\alpha_i^\vee\rangle\).

**Partial theorem (project deduction).** For \(J=A_3\) or
\(A_3+A_1\), the oriented order is even except possibly when
all of the following hold.

* The class of \(r\bmod 2N\) equals the sum of the two A3
  endpoint coroots.
* The three shifted labels \(p_i\) on the A3 are even.
* The zero diagram and the set of odd shifted labels belong
  to the following table.

| \(J\) | Possible sets of odd \(p_i\) |
|---|---|
| \(1346\) | \(267\) |
| \(456\) | \(127,237,1237\) |
| \(1456\) | \(127,237,1237\) |

The table records unresolved patterns in the proof. It does
not exhibit an odd order. Applied after the three-orthogonal-root
test, the proof closes all shifted labels on 12 of the remaining
15 zero diagrams, and most label parities on the other three.
All label and order sizes are unrestricted.

**Further results.** Section 4 proves evenness for both
D5 zero diagrams. Section 5 excludes the pin \(-1\) for
A4 and A5, with an isolated-node condition if present,
and proves seven more even-order cases. It also derives a
necessary shifted-label resonance on the other three A4 diagrams.

## 1. The only fixed angular limit

Use §4 of the [transfer audit](E7_ALL_ISOGENIES_PARITY_REVIEW.md).
The three-orthogonal-root test covers every \(J\) containing
\(2,5,7\). The endpoint transfers followed by the folded
reflection apply unless the first condition holds. Suppose
that congruence does hold. Transfer just the two endpoint
reflections and the isolated node, if present. None agrees
with \(r\) modulo two. The fixed torus is connected since
\(J\) omits at least one of \(2,5,7\). Each restricted map is
dominant by the derivative at the identity.

Write the A3 simples in order \(\alpha,\beta,\delta\).
Use \(Y=t^{-\beta}\) and the remaining letters
\(X_i=t^{-\alpha_i}\) for \(i\in R=\{1,\ldots,7\}-J\).
Take the highest-face orientation, possible by inversion and
target negation. Rescale orders so
\(\operatorname{ord} X_i=r_i=\alpha_i(r)>0\).
The limiting \(Y\) is a unit. As in the singular-face test,
it must be a zero of the nonzero leading angular character.
In particular it belongs to a finite set of constants. The
folded reflection still acts on this torus and on the
general target wall. It takes \(Y\) to \(Y^{-1}\), so
reciprocal distinct limits contribute the same order sum
and cancel modulo two. This uses the induced bijection of
places over the generic hyperplane with its coefficient
field transported by the reflection. All order magnitudes
and residue degrees are preserved. The value \(1\) is
excluded by positivity. Thus only \(-1\) needs testing.

For three shifted labels \(u,v,w>0\) the normalized angular
character on the two equal pairs is, up to a monomial and
a nonzero scalar, the determinant with rows
\[
            (1,m,Y^m,mY^m),\qquad
            m=u+v+w,\ v+w,\ w,\ 0 ,
\]
divided by \((Y-1)^4\). This is the confluent four-letter
Weyl alternant. Its order \(q\) at \(-1\) follows from the
multiplicities of the signs \((-1)^m\).

| Sign multiplicities | \(q\) |
|---|---:|
| \(4\) | 4 |
| \(3,1\) | 1 |
| \(2,2\) | 0 |

For four equal signs replace \(Y\) by \(-Y\) in the numerator
and use the positive limit at the identity of the normalized
character. For the other cases the two equal columns on a
three-row block acquire a third independent power \(m^2\)
on the first derivative, or the two two-row blocks have
independent affine evaluations immediately. The checker also
expands all sign patterns over formal positive \(u,v,w\).
Hence a stationary zero requires all three initial labels even.

## 2. Minimal terms from binary reflections

Group the Weyl formula by left \(W_J\) cosets as in §5 of the
parity note. Write \(\lambda=\sum c_i\alpha_i\),
\(H=\sum_{i\in R}r_i c_i\). For a representative \(s\) let
\(n(s)\) be the simple-root coefficient vector of
\(\lambda+\rho-s(\lambda+\rho)\), and \(q(s)\) the preceding
angular order for its shifted A3 labels. Terms of the grouped
numerator are a monomial \(X^{n_R(s)}\) times a function of \(Y\)
of exact order \(q(s)\), including the positive dimension
from an isolated node. The off-Levi denominator is a unit of
leading value one.

For \(z=Y+1\) of order \(h>0\), the cost of such a term is
\[
                    r_R\cdot n_R(s)+h q(s).
\]
If \(z\) vanishes identically retain only \(q=0\) terms.
The identity has \(q=4\) and beats every other \(q=4\) term.
For each threshold \(j=0,1\) it suffices to take words
minimal under taking subsequences among those carrying the
initial shifted parity vector to \(q\le j\). Indeed such a
word is reduced by the deletion property. It is a minimal
left coset representative since the order \(q\) is
\(W_J\)-invariant, by the sign multiplicities. Any other
representative with the same threshold has one of these
words as a subword, hence larger outside cost. The Bruhat
order gives nonnegative difference in simple-root deficits.
Equality of outside costs would put the difference on \(J\),
where strict Levi dominance and equality of the two transformed
squared lengths force equality of the weights, and then of the
representatives by regularity.

Over \(\mathbb F_2\), reflecting at a node whose shifted label
is odd toggles its neighbors. A zero bit gives no change and
can be omitted. The checker stores the current label vector
and all vectors obtainable from strict subsequences of its word.
After an appended reflection the latter set is its old value
united with the reflected old value and the preceding current
vector. A prefix whose current vector is already attained by
a strict subsequence can never belong to a minimal word.
The same holds if a strict subsequence has already reached
the threshold. Thus this search is exhaustive and finite,
since every retained step adds at least one vector to the
strict-subsequence set. Different words with equal deficit
matrices are counted once.

Faithfulness gives \(p_2+p_5+p_7\) even. Together with
the A3 condition, for each zero diagram in the test there
are seven nonzero binary words and the zero word. In the
latter case every coefficient has the common factor \(z^4\),
with leading multiplier a unit. The bounded angular derivative
forces \(3h\ge H\). Then \(4h>H\), so all outside outputs tend
to zero, impossible at a general wall. If \(z\) vanishes
identically these outputs are zero as well.

For every nonzero binary pattern in the test, at least one
candidate with \(q=0\) has outside cost strictly below \(H\).
The checker proves this by substituting \(p_i=1+2k_i\) on
odd nodes and \(p_i=2+2k_i\) otherwise. All coefficients,
including the constant, of \(c_i-n_i(s)\) must be nonnegative
for every \(i\in R\), with a positive constant in at least
one outside row. This is verified for a witness in each
pattern and gives the assertion for all \(k_i\ge0,\ r_i>0\).

## 3. A necessary affine dependence

Let \(m<H\) be the minimum and \(b_s\ne0\) the leading
coefficients of the individual terms attaining it on an
arc. These coefficients include their monomial units. The
outside gradient and \(z\partial_z\) derivative, after
stripping the common leading factor, imply
\[
             \sum_s b_s(n_R(s)-c_R)=0,\qquad
             \sum_s b_s q(s)=0.
\]
In fact \(t^\lambda\) has order \(-H\); the angular
log derivative of its angular factor contributes a higher
order after multiplying the derivative by \(z\). The
off-Levi denominator and its derivatives cause no change
at the minimum. The \(z\partial_z\) equation follows from
boundedness of the ordinary angular log derivative since
\(Y\) is a unit. When \(z=0\) identically this equation
is vacuous. Pairing the first equation with \(r_R\) and
using the second gives \((m-H)\sum b_s=0\).
Thus the vectors
\[
                         (1,q(s),n_R(s))
\]
of the minimizers have a linear relation with **every**
coefficient nonzero.

The checker tests all subsets of the candidate list. It
rejects strict componentwise domination in the cost rows
and a coordinate with two distinct values one of which
occurs only once, using coefficientwise tests on the
positive labels. It also rejects a subset whenever some
maximal minor has all nonzero polynomial coefficients of
one sign. Such a minor cannot vanish at positive labels.
One extra check at diagram \(3457\) discards a formal
possibility requiring simultaneous minimization by the
identity, the word \(1\) and the word \(16\), written in
order of application. Indeed the outside deficit for
\(16\) is the sum of those for \(1\) and \(6\). The
orders for \(1,6,16\) are \(1,1,0\), respectively. A tie
with the identity therefore forces outside costs \(3h,h\)
for \(1,6\), making the cost of \(6\) equal to \(2h<4h\).

The remaining seven binary patterns give exactly the table.
No independence assumption on different terms of a tied
minimum has been made. Further work must address the
possible affine dependences, either by using the actual
nonzero coefficients or by controlling subsequent terms.

## 4. The D5 case

**Theorem (project deduction).** Both connected D5 zero
diagrams, \(12345\) and \(23456\), have even oriented order
for every faithful irreducible character.

Perform the D4 transfers of §3 in the
[transfer audit](E7_ALL_ISOGENIES_PARITY_REVIEW.md) on
\(2345\). The argument pairing the minus component by a
translation was internal to the D4 and applies unchanged.
On the plus component all D4 letters equal one. At the
remaining simple root, the vector node of D5, write the
letter as \(Y\). The D5 even-sign change of this vector
axis and one further coordinate normalizes that D4 and
induces \(Y\mapsto Y^{-1}\). As in §1 only the limit
\(-1\) needs testing.

The following elementary fact also applies to A4. For five
distinct integers \(x_i\) set
\(a_i=1/\prod_{j\ne i}(x_i-x_j)\). Then
\[
             \sum_i(-1)^{x_i}a_i=0
          \quad\Longleftrightarrow\quad
             \text{all five parities coincide}.
\]
Indeed \(\sum_i a_i=0\). If both signs occur, the minority
class would also have sum zero. A singleton is impossible.
For a pair \(i,j\) its vanishing says \(P(x_i)=P(x_j)\)
for the monic cubic on the other three nodes. But the
integer difference quotient modulo two equals the derivative
of that cubic at the common parity of the pair, which is one.

On this restricted torus the D5 character, up to an invertible
factor, is the vector-axis character at \((Y,1,1,1,1)\).
With \(l_i\) the absolute shifted vector coordinates, the
[D5 alternant](E6_AXIS_SESSION.md) gives
\[
        \frac{\sum_i a_i(Y^{l_i}+Y^{-l_i})}
             {(Y+Y^{-1}-2)^4},
          \qquad x_i=l_i^2.
\]
They are distinct, all integral or all half-integral. In
the integral case the five-node observation shows that
there is no zero at \(-1\) unless all shifted labels on
D5 are even. In the latter case the order there is eight,
by the first nonvanishing moment
\(\sum_i a_i x_i^4=1\) after the four zero moments.
For half-integers the order is exactly one by the derivative
calculation in the D5 alternant proof. Indeed writing
\(b_i=2(-1)^{l_i-1/2}l_i\), the derivative test reduces to
nonvanishing of \((\sum b_i)^3-\sum b_i^3\), which is
eight modulo sixteen since \(b_i\equiv1\bmod4\).

Consequently the angular order function for every grouped
Weyl numerator term is
\[
 q=\begin{cases}
    8 & \text{all five shifted labels even},\\
    1 & \text{two spin labels of different parity},\\
    0 & \text{otherwise}.
    \end{cases}
\]
The second line detects precisely the half-integral case.
It and the first line are \(W_J\)-invariant even before moving
a weight to the Levi chamber. The identity must have order
eight. If all seven labels are even the common-factor argument
of §2 gives \(7h\ge H\) and excludes escape. Otherwise
faithfulness leaves just one binary pattern per diagram,
the sole odd label at node 6 for the first diagram and at
node 1 for the second. The tests of §§2–3, with thresholds
zero and one and the new identity order, give a candidate of
order zero with cost below \(H\) and no possible dependence
at the minimum. This proves the theorem.

## 5. Chains of length four and five

For \(J=A_4,\ A_4+A_1,\ A_5\) we obtain an exclusion of
the angular limit \(-1\), subject in the middle family to
\(r\) not congruent to the isolated coroot modulo two.
The cases containing \(2,5,7\) are already settled. Fold
the first three consecutive nodes of the chain to the
identity by the transfers of §4 in the audit. Here the
folded coroot pairs oddly with the fourth node, so there
is no endpoint-sum obstruction. Also transfer at the fifth
node of A5, or the isolated node if present. Denote the
fourth-node letter by \(Y\). This leaves four equal and
one further letter in A4, or four equal and a second pair
of equal letters in A5. Each transfer has initial rank
at least three. Nonreal \(Y\) limits cancel in the count
by conjugation on coefficients and places, since the
character, restricted map and target wall are defined
over the reals. The possible limiting values are constants
as in §1. Again positive real limits are impossible.

For A4 use integer exponents \(m_i\) increasing from zero,
with consecutive differences given by the shifted labels in
one of the two chain orientations. The confluent alternant
is, up to an invertible monomial and constant,
\[
           \frac{\sum_i a_i Y^{m_i}}{(Y-1)^4},
          \qquad x_i=m_i .
\]
Thus the five-node observation in §4 gives \(q=4\) if all
four shifted labels are even and \(q=0\) otherwise.

For A5 the analogous determinant has six rows
\((1,m,m^2,m^3,Y^m,mY^m)\) and denominator \((Y-1)^8\).
Its order is eight for one sign, three for a singleton
minority sign, and zero otherwise. For a singleton at
\(m_j\), work at \(Y=-e^u\) modulo the first four columns.
The fifth column starts with a nonzero singleton vector.
Subtract \(m_j\) times the fifth column from the sixth.
This cancels its exceptional singleton term identically
and leaves first term, up to sign, \(u^3 m^4/6\), independent
of the singleton by polynomial interpolation on the other
five nodes. In a \(4,2\) split a relation would give a
cubic agreeing with an affine function on four nodes and
its negative on two, impossible for a nontrivial relation.
In a \(3,3\) split the cubic minus and plus the affine
function must both have the same leading two coefficients.
If cubic, the two triples would then have equal sums, ruled
out by parity. Lower degree forces both polynomials zero.
For the single-sign cases in either rank, replacing \(Y\)
by \(-Y\) in the numerator reduces the order test to the
confluent denominator at the identity.

The sign multiplicities up to exchange are \(W_J\)-invariant.
Repeat §§2–3 with thresholds zero and one for A4, zero
and three for A5, using the actual identity order each time.
The all-even pattern is excluded as before. The checker
finds ten A4 diagrams including those with an isolated
node, and two A5 diagrams after the three-root test.
It checks all 30 and 26 remaining binary patterns,
respectively, with the singular leading-order requirement.
Every one has a strict upper witness and no possible
affine dependence. Thus no such transfer can contribute
at the angular limit \(-1\).

### Some other real limits in A4

If the A4 alternant has a multiple zero at \(Y=-e^u\)
with \(u\ne0\), the five values \(Y^{m_i}\) interpolate
by a real polynomial \(P(m)\) of degree at most two.
Indeed the divided difference and its derivative annihilate
the values against \(a_i\) and \(m_i a_i\). These independent
conditions have as their joint solution space exactly
the space of quadratics evaluated on the five nodes.
For a triple zero the polynomial would be affine by the
additional \(m_i^2a_i\) test.

The function \(e^{-ux}P(x)\) has at most two real critical
points and tends to zero at one end of the real line.
On the last monotone interval at that end it can hit
at most one of the levels \(1,-1\), and on each other
interval at most two hits are possible. Thus it can have
at most five hits, or at most three for affine \(P\).
The putative multiple zero is exactly double. Five hits
also force the sign pattern, reading toward the end with
limit zero, to be \(+,-,-,+,+\) or its negative. Hence the
four shifted label parities along the chain alternate.

Suppose some outside node \(j\) attaches at a chain
endpoint. The simple reflection at that node changes
only one exterior gap of the exponent list. Up to a common
integer shift it preserves four interpolation nodes and
replaces the fifth by a new one. A zero there for the
shifted character would give a cubic through the new five
values, which must agree with \(P\) on the four common points.
This would give a sixth hit. Thus the changed coefficient
does not vanish. Common shifts here rescale all values by
the same power of \(Y\) and do not affect interpolation.

There is no need to assume the attachment has minimum
cost. On any arc with bounded logarithmic gradient,
\(\chi_\lambda\) itself is bounded, since its derivative
in the logarithmic parameter is bounded by the chain rule.
A pole would persist under that derivative. Consequently
the grouped numerator \(B\) after stripping the highest
monomial has order at least \(H\), as does each
\(X_j\partial_{X_j} B\), by the gradient equations and
the unit denominator. In this last derivative the simple
reflection at \(j\) is the **unique** lowest outside-cost
term by the subword argument. Its cost \(p_j r_j\) is
less than \(H\) since every inverse Cartan entry is at
least one and the two even chain labels give at least
two units to \(c_j\) beyond \(d_j=p_j-1\). Its coefficient
does not vanish, a contradiction. This closes all the A4
diagrams under consideration except \(1234,12346,12347\).

### A necessary resonance for the other A4 diagrams

The attachment in the three remaining diagrams is at the
interior node 4 via node 5. An escape requires
\[
 \begin{array}{ll}
 J=1234,\ 12347 &: p_4=p_5,\\
 J=12346 &: p_4=p_5\ \text{or}\ p_6=\min(p_4,p_5).
 \end{array}
\]
Here the isolated-node transfer condition is still assumed.

To prove this, orient the exponent list so that
\(Y=-e^u\) with \(u>0\), inverting the variable and
reversing exponents if needed. Write the five nodes
\(0,A,B,C,D\), with parities even, odd, odd, even, even.
Use \(P\) as above, so \(P(m)=Y^m\) on these five nodes.
For real \(x\) put
\[
     e^{ux}-P(x)=x(x-C)(x-D)\,G(x).
\]
Here \(G(x)\) is a strictly positive, strictly increasing
divided difference of order three by the simplex integral
formula for the exponential.

The reflection \(5\) must give a zero at \(Y\) by the
outside derivative test. It is simple. Indeed a double
zero would give a second quadratic agreeing with \(P\) at
the three unchanged nodes and having an additional hit.
We show the word \(45\) in application order gives a **nonzero**
coefficient at that same limit. In the D5 on nodes 1 through 5
the A4 Weyl action permutes the five exponents. Reflection
at 5 changes a pair \(i,j\) to \(K-i,K-j\), using the
exponents themselves as indices. This is a sign change and
interchange of two vector coordinates centered by subtracting
\(K/2\). With \(s=p_5\), the two orientations are
\[
\begin{array}{c|c|c|c}
 p_4 & K & \text{pair for }5 & \text{pair for }45\\ \hline
 B-A & A-s & 0,A & 0,B\\
 C-B & C+D+s & C,D & B,D.
\end{array}
\]
Indeed \(4\) interchanges the exponents at the indicated
gap. The new gap under \(5\) alone increases by \(s\),
determining \(K\). For each pair in the table, the test
for the new five values to admit a cubic is \(W_i=W_j\),
where
\[
 W_i=\frac{P(K-i)-Y^{K-i}}
             {\prod_{m\ne i}(K-i-m)} .
\]
All denominators here are nonzero. Subtract \(P\) from
the cubic and divide by the three unchanged nodal factors.
The extra denominator factor \(K-i-j\) is common to the
two tests at the changed points.

In the first row one has \(W_A>W_B\). Replacing the two
exponential values in the numerators by their positive
magnitudes gives respectively
\(G(-s)/(B+s)\) and \(G(A-B-s)/(B+s)\).
If the actual signs are negative, the extra positive term
is larger at \(A\) than at \(B\). Its numerator is larger
and the denominator factors in absolute value are
\(s,B+s,C+s,D+s\) at \(A\), with the first, third and fourth
increased by \(B-A\) at \(B\). Thus \(W_0=W_A\) excludes
\(W_0=W_B\).

In the second row, \(s\) cannot be even. Otherwise
\(W_C=W_D\) would give equal values at \(C+s,D+s\) of
\[
              \frac{(x-C)(x-D)G(x)}{(x-A)(x-B)} .
\]
This is nonpositive on \([C,D]\) and strictly increasing
and positive beyond \(D\). For odd \(s\), \(W_C,W_D>0\)
since the exponential signs are negative and \(P\) is
positive beyond \(D\). Indeed \(P\) has roots in \((0,A)\)
and \((B,C)\). But \(W_B<0\) by the displayed divided
difference formula at \(K-B>D\), an even exponent. Hence
the \(45\) term cannot vanish.

Put \(h=s r_5\). Bounded angular derivative forces
\(\operatorname{ord}(Y-Y_0)=h\), where \(Y_0\) denotes the
putative limiting value. The identity has a double zero,
\(5\) a simple zero, and every other term either retains
the original angular factor or has strictly greater outside
cost than \(5\). Also \(2h<H\) by row 5 of the inverse
Cartan matrix and the two positive original labels on
the chain.

Thus the identity and \(5\) have cost \(2h\) each. Every
other minimizing term must have nonvanishing angular
coefficient. By the subword test one needs only \(45\),
\(65\) and \(765\), with the latter two retained only when
their angular coefficients are nonzero. Indeed a word
containing \(45\) is accounted for. Otherwise a minimal
representative cannot use a chain reflection, since its
last such action must ultimately affect an outside node
via the edge \(45\). In the A3 on \(5,6,7\) alone the
possible positive deficits at 5 are \(p_5,p_5+p_6\)
and \(p_5+p_6+p_7\), from moving the first of four letters
to a later position. The respective paths \(5,65,765\)
are subwords, and this deficit alone determines the new
A4 labels. Any later term with the same deficit is more
costly. The checker verifies the A3 subword statement
and the projected exponent rows directly.

For \(1234\) the word \(765\) is the only possible
minimizer using node 7, so cannot minimize by the outside
derivative there. The same argument then excludes \(65\)
at node 6. For \(12347\) the two words have distinct
costs and each uses node 6, so neither minimizes.
This leaves \(45\) at cost \((s+p_4)r_5\). It must tie
the first two terms. Otherwise it is the sole minimizer,
or the identity and \(5\) alone minimize, both impossible
by §3. Hence \(p_4=s\).
For \(12346\) only \(765\) uses node 7 and is excluded.
A further possible \(65\) term now has cost \((s+p_6)r_5\).
If \(p_4<s\) it must tie \(45\) to avoid a lone minimum,
and if \(p_4>s\) it must have cost \(2h\). This proves the
stated necessary condition.

This does not decide the displayed resonances for the
three A4 diagrams, real nonunit limits in A5, or the seven
A3 patterns in the opening table. The binary tests concern
only the angular limit \(-1\).

## Reproduction

~~~sh
python -B tools/check_e7_all_isogenies_a3.py
~~~

All tests are in characteristic zero except the exact
tracking of shifted labels modulo two. The rank test uses
polynomials in the seven unrestricted positive shifted
labels. No finite range of highest weights is substituted.
