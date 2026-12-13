# Independent audit of hook escape and central shifts

I found no gap in the generic-wall and lift arguments in the
[type A three-box note](A_THREE_BOX_HOOK.md) and the
[signed lift note](SIGNED_STABLE_DEGREE_LIFTS.md), including the type D
parity contribution in odd size. Here I check the delicate steps and
derive a separate degree and wall formula for the signed three-box
character. This audit uses the stable effective monodromy theorems as
inputs. The explicit three-box calculations themselves do not require
a stable monodromy hypothesis.

## The type A calculation

In the notation of the type A note the map before centering is
\(x_i((\sum x_j)^2-x_i^2)\). In projective ratios its zero after
centering is a finite set. Assign the \(n\) labels to roots \(u,v,-u-v\)
of the common cubic. For every assignment the sum condition equates
the square of a linear form with \(u^2+uv+v^2\), impossible identically
even over \(\mathbb C\) by rank. This includes repeated roots. Hence
the ratio curve for a general direction is genuinely a proper cubic
intersection, generically reduced away from the finite base by generic
smoothness. The special base points with all coordinates nonzero do not
need a local smoothness claim. Branch by branch they cannot cancel a
zero of the scale function's numerator on the normalized curve.

At a point with \(p=n-l\) missing coordinates, scale the sum to one.
The nonzero coordinates are signs summing to one. The local inverse
of \(x-x^3=w\) at such a sign \(\epsilon\) starts with
\(\epsilon-w/2-3\epsilon w^2/8\). At zero it starts with \(w+O(w^3)\).
The derivative \(p-l/2\) of the sum constraint in the common scalar
cannot vanish since \(l\) is odd. Thus there is one branch at that
projective point for fixed direction. A missing coordinate has order
one in the small scale parameter \(\lambda\) for a general direction.
This proves the stated degree subtraction. Counting by a general
nonzero level on normalized components is justified by varying the
target length, even if some component has constant scale function.

The subtle issue is what happens over a **general point of an escape
wall**, where one linear coefficient ceases to be a unit.

* The effective inverse is recovered birationally from
  \(\lambda^{n/d}=(\prod x_i)^{3/d}\), \(d=\gcd(n,3)\),
  off the missing coordinates. Indeed the two powers determining
  the \(d\)-th power of the scaling factor are coprime. One must also
  use the target variables in this assertion. Fixing only a projective
  target would forget a scale.
* At an escaping place \(\lambda\to0\), and all missing coordinates
  are divisible by it. Thus \(l>2n/3\) is necessary, equality being
  excluded by oddness. At least one leading missing coefficient
  \[
       y_j-\frac3{3p-n}\sum_{i\ {\rm missing}} y_i
  \]
  must vanish. The corresponding wall has a unique majority coefficient
  class modulo adding a constant, and after normalizing this class to
  zero its remaining nonzero coefficients have a common sign with
  the distinguished entry strictly largest in absolute value. This
  identifies the active set and \(j\), including \(p=1\). No second
  coefficient vanishes at a generic point.
* Over this wall replace its normal coordinate by
  \(x_j/\lambda\) times the remaining unit product. This is an
  invertible formal coordinate change by the first-order formula.
  Then the normalized binomial has powers
  \(a=3/d,\ b=(n-3p)/d\), coprime. There is one branch per active
  sign pattern with \(\lambda=t^a\) and the new coordinate \(t^b\).
  This factorization does not discard a residue extension, since both
  series are defined over the wall field and the uniformizer is recovered
  by Bézout. On returning to the original normal coordinate the order
  is \(\min(a,b)\). When the two terms tie, vary the target entries
  of two equal active signs oppositely. The quadratic coefficient
  changes and the other leading coefficient stays fixed. Thus a genuine
  transverse inverse survives generically.
* Following one such cycle to completion, the common scalar changes
  by the class of \(-1/d\) in \(\mathbb Q/\mathbb Z\), since its cube
  is \(t^{-a}\). This is **one** shift per normalization branch,
  without multiplying by ramification. Interior cycles contribute zero
  since the central isogeny is étale. This yields the subgroup in the
  type A note. For clarity about unmarking, modulo ordered totals the
  residual total factors through the Weyl group, which acts trivially
  on the scalar center. Its image is zero since reflections have order
  two and the center in question has order dividing three.

## Checks on the signed proof

For B the product-of-inverses argument needs the actual value of a
constant. The only possibly troublesome interior limits at \(F_i=0\)
are on \(t_i=-1\). Every generic such point is étale in the remaining
coordinates by separability of the restricted dominant map. A
positive-dimensional family of fibers cannot persist over a divisorial
target, by dimension and irreducibility. Hence transverse oddness gives
odd local degree. The count of these points is even by the auxiliary
large symmetric simplex-layer deformation in the signed note. The key
pairing there combines inversion with negation of the generic target
field, fixing the perturbation parameter. It pairs solutions with opposite
nonzero valuations while leaving the simple zero-valuation count intact.

At escaping places positivity of the normalized \(i\)-th valuation
chooses one side of the reflection, and a pair contributes the sign
of that **normalized** order. An odd stabilizer index forces invariance
under all the other sign inversions, since this normal two-subgroup
lies in every Sylow two-subgroup. On the irreducible residue closure
this pins constants to signs and forces the other symmetrized coordinates
generically distinct. The singular-zero test then makes the restricted
exterior coefficient identically zero in those free coordinates, by its
affine linearity in elementary functions. Even if all coordinates are
pinned this is impossible. For \(r\) negative pinned signs the orbit
size is divisible by \(\binom{n-1}r\), so
\(\binom{2n-1}{2r}\) is odd. At the test point with all free signs
positive, the signed subset count of size \(b\) cannot vanish.
Double-counting interchanges sizes \(b,2r\) up to nonzero binomial
factors, and the latter signed count is odd. This validates the norm
argument even if residue degrees exceed one.

For D in odd size, only one member of each pair of vector cycles
must be followed. A fixed member under the pairing is impossible
because either valuations reverse or the finite limit lies in a finite
fixed locus. On an imaginary generic transverse disk, negative
conjugation preserves the oriented set of escaping cycles and the
valuation vector. It can reverse the generator of inertia without
changing the parity of a completed cycle's shift. Hence it suffices
to classify cycles fixed **as sets**. Residue limits and leading
ratios of equal pole order are single-valued on such a cycle in the
limit. This justifies the imaginary finite limits and real leading
ratios used in the proof.

I checked the following possible failure points.

1. When the number of top poles is at most the leg size, singular
   vanishing of the exposed product requires both factors to vanish.
   For a finite block with imaginary \(x_i\), rotating the series
   variable gives real-rooted quadratics. A missing interior coefficient
   has nonzero neighbors of opposite signs by interlacing applied after
   differentiation. Thus inserting the extra rotated factor \(1-w^2\)
   cannot also kill the next coefficient. This detail is necessary in
   the subtraction of two elementary factors. For a partially filled
   divergent block the extra quadratic term is strictly smaller. A fully
   filled block product cannot vanish. These exhaust even the transition
   from positive poles to finite coordinates.
2. With enough top poles, the complete-factor positivity and the
   consecutive-coefficient obstruction for the elementary factors
   force two distinct real letters \(\gamma,\delta\). The opposite
   factors are nonzero on each block. Lower-scale positions would
   then have the full order in both factors, with nonzero or diverging
   logarithmic multiplier. Hence none occur. Differences within each
   block force equality of entries of a tangent kernel vector, and
   joint variation of the complete block has nonzero derivative by
   the odd-moment argument. This gives the claimed rank including
   singleton blocks.
3. The next homogeneous layer is essential. With multiplicities \(L,M\),
   \(u=a-1\) and leg size \(b\), the full second-layer balance reduces
   exactly to
   \[
                   (u+b-1)((M-1)\gamma+L\delta)=0.
   \]
   The checker verifies the elimination identity symbolically and
   independently expands the two recurrences on bounded alphabets,
   including \(u=1\) and \(b=1\). The leading rank gives the needed
   \(O(R^{-2})\) precision in taking that layer, since the normalized
   gradient is \(O(R^{-k})\) and there is no intermediate degree.
   Odd complete moments increase strictly in each letter. Comparing
   with balanced opposite pairs then forces equal absolute values
   and one more positive letter.
4. At a surviving sign pattern the critical line is exact, so
   transverse inversion cannot contribute an overlooked lower power.
   The sum of the targets has no linear displacement because
   \(H(R)\sigma=0\). Expanding the multipliers and the gradient gives
   the quadratic form from \(R H(R)/Y+Y H'(R)/2\), with
   \(Y^2=R^2-4,\ Y/R\to1\). Thus the first generic nonzero normal
   order is \(k\), by the nonsingular transverse minor. There is only
   one cycle for the pattern since the radial parameter is recovered
   from a coordinate. Its valuation sum is odd, irrespective of its
   ramification length. The binomial parity test is therefore applied
   to the number of patterns.
5. At a reflection return it suffices to use a swap of two coordinates.
   Its wall forces opposite valuations there and all other valuations
   zero, so the Spin character \(U^2=\prod t_i\) has a nonzero limit.
   A return via the vector pairing would require imaginary limiting
   untouched coordinates and a real leading ratio of the two divergent
   coordinates. This is exactly the input used above, without needing
   the cycle to be fixed by conjugation itself. Such an escaping cycle
   is impossible. The finite alternative is excluded by dimension
   of the fixed locus. A return without the pairing preserves the
   limiting \(U\), ruling out a hidden central sign.

## A separate theorem for the signed three-box character

For shape \((2,1)\) the preceding D calculation can be checked
independently, without moment inequalities or residue symmetry.
In fact one obtains the full vector degree and all escape places in
B, C and D. Use \(n\ge3\) for B and C and \(n\ge4\) for D.
Put \(e=1\) for B and \(e=0\) for C and D. Write \(x_i=t_i+t_i^{-1}\),
\(y_i=t_i-t_i^{-1}\), \(S=e+\sum x_i\). Then
\[
                        F_i=y_i(S^2-x_i^2).
\]
This follows from the [signed hook derivative](SIGNED_HOOK_MONODROMY.md).
For this size it holds throughout the ranks just indicated. Indeed the
ordinary hook character on vector eigenvalues is
\((p_1^3-p_3)/3\). Its restriction is the traceless hook plus the
vector character by a single contraction (equivalently the Weyl
character formula or the one-box tensor rule on the second exterior
power). As \(p_3=e+\sum(x_i^3-3x_i)\), subtracting the vector
character gives the displayed gradient.

**Claim.** With \(C_l=\binom l{(l-1)/2}\) for odd \(l\), the vector
degree is
\[
 6^n-\sum_{\substack{1\le l\le n\\l\ \mathrm{odd}}}
 \binom nl C_l
 \left(2^n+
   \mathbf1_{\{e=0,\ n-l\ \mathrm{even}\}}\,
   2^{l+1}\binom{n-l}{(n-l)/2}\right),
\]
taking the extra term as zero unless the indicator holds. The vector
map is finite except for C and D in odd rank. In these latter cases
the escape walls are precisely
\[
                  \sum_{i\in I}\sigma_i F_i=0,\qquad
       l=|I|\ \mathrm{odd},\quad \sigma_i\in\{\pm1\},
\]
up to simultaneous sign. Each such wall has
\(2 C_l\binom{n-l}{(n-l)/2}\) distinct escaping vector places
over a generic geometric point, with ramification index 2 if \(l<n\)
and 3 if \(l=n\).

**Proof of degree.** Prescribe generic outputs \(v_i\). The vector
inverses correspond exactly to solutions of
\[
            (x_i^2-4)(S^2-x_i^2)^2=v_i^2 .
\]
Indeed the nonzero outputs recover \(y_i\) and hence \(t_i\).
Homogenize these sextics in \(\mathbb P^n\). At infinity the only
possibilities, normalized by \(\sum x_i=1\) in projective coordinates,
are \(l\) active signs \(\epsilon_i\) summing to one and zeros in
the other \(p=n-l\) positions. Thus the intersection is proper with
total length \(6^n\).

Near such a point use \(s=1/S,\ u_i=s x_i\). These are ordinary
projective chart coordinates with one relation \(\sum u_i=1-es\).
Temporarily omit that relation. The equations become
\[
        (u_i^2-4s^2)(1-u_i^2)^2=v_i^2s^6.
\]
They give \(2^n\) branches in the chosen neighborhood before the sum
constraint. In an active position choose \(\sigma_i=\pm1\) by
\(y_i/x_i\to\sigma_i\). In an inactive position choose \(\beta_i=\pm1\)
by \(x_i\to2\beta_i\). Analytic inversion gives
\[
 \begin{aligned}
 u_i&=\epsilon_i-\frac{\sigma_i v_i s^3(1+2s^2)}{2}
                  -\frac38\epsilon_i v_i^2s^6+O(s^7)
                  &&(i\in I),\\
 u_i&=2\beta_i s+\beta_i v_i^2s^5/4+O(s^7)
                  &&(i\notin I).
 \end{aligned}
\]
In the first line the linear-in-target term is
\(-\sigma_i v_i s^3(1+2s^2)/2\).
For precision about multiplicities, in each position the local
equation before imposing the sum is Weierstrass of degree two.
The two series just given separate over the Laurent field. Their
product over positions is a free algebra of rank \(2^n\) over
\(\mathbb C[[s]]\). The final intersection length is the order of
the multiplication determinant for the sum relation, hence the sum
of its orders along those branches.

The order is one unless \(e=0\) and the inactive signs balance.
Then it is three for a general target, by the sum of the active
linear terms. This gives the subtraction in the formula.

**Proof of escape.** With bounded target and an escaping torus arc
at least one \(x_i\) diverges. The same projective leading equations
force the same chart. Even if some limiting output is zero, the genuine
vector coordinates select unique signs. In active positions choose
the square root giving \(y_i/x_i\to\sigma_i\) and solve the unsquared
equation by its unit derivative. In inactive positions solve the
equation in \(x_i\) near \(2\beta_i\), then recover
\(y_i=v_i/(S^2-x_i^2)\) even at zero output. These analytic series
are therefore exhaustive for varying targets. The sum constraint first
forces \(e=0\) and balanced inactive signs, then the asserted linear
wall equation. This proves finiteness in all other cases by the
valuative criterion.

Conversely divide the sum constraint by \(s^3\) after the necessary
first cancellation. Any one active output can be solved for analytically
in terms of \(s\) and all other outputs by its nonzero linear coefficient.
When \(p>0\), the correction to the wall is of order two with nonzero
coefficient proportional to the freely varying
\(\sum_{i\notin I}\beta_i v_i^2\). When \(p=0\) it is of order
three with coefficient proportional to \(\sum\epsilon_i v_i^2\),
nonzero generically on the wall since \(n\ge3\).
The parameter \(s\) is recovered on the actual source. This proves
existence and the ramification orders. The walls are distinct modulo
the stated simultaneous sign. For a chosen wall there are two choices
of orientation, \(C_l\) choices of active leading signs and
\(\binom p{p/2}\) inactive choices. This proves the count.

**Independent D shift.** The involution \(t_i\mapsto-1/t_i\)
exchanges orientations. Using just one of them, the normalized valuation
sum on each branch is odd because precisely \(l\) entries equal
\(\pm1\), all others zero. Hence the spin shift at the wall is the
parity of \(C_l\binom p{p/2}\). This vanishes unless \(p=0\),
then is odd precisely for \(n=2^j-1\). At a D reflection wall no
such escape is possible, since the reflection has support size two.
This recovers the ordered shift phenomenon for the first genuine
hook without relying on the general parity proof. The generic groups
still require the applicable effective and lift-generation theorems.

## Reproduction and limits

Run the following with assertions enabled.

~~~sh
sage -python tools/audit_hook_escape.py
~~~

The [checker](tools/audit_hook_escape.py) verifies the inverse
expansions, the D balance identity and bounded recurrence and parity
tests. A separate Gröbner calculation of actual fiber dimensions over
\(\mathbb F_{32003}\) gives \(18,56,230,882\) for \(SL_n\) in
sizes three through six, and \(96,1040\) for the signed vector model
with \(e=0\) in ranks three and four, \(168,1040\) for \(e=1\).
These modular dimensions are consistency checks only. The degree
proofs above are in characteristic zero. All deductions here are
internal and no literature priority is asserted.

## The Euler reduction

I also checked the signed note's general degree reduction. On a generic
direction curve, rational independence rules out cancellation of a
logarithmic residue at every escaping place. Thus the two meromorphic
functions measuring gradient scale and potential have equal pole
divisors there by the differential identity. A generic level avoids
the finite exceptional points on each normalized component. This
justifies the comparison to the cited smooth very affine theorem.

For the moment reduction, compactification at infinity is transverse
because grouping equal nonzero leading values gives a Vandermonde
system when there are at most \(k\) of them. On a nearby smoothing
with \(j\) grouped values the constrained Hessian splits over
sum-zero spaces with nonzero scalars from simple roots. In the local
degree calculation the column matrix really is invertible by derivative
interpolation. The weights of omitted terms exceed one before the
inverse linear combination and therefore exceed each prescribed
leading weight afterward. The factorial factors count refinements of
each block, and permutation cycles encode allowed equalities without
requiring distinct assigned values. I found no sign or extra factorial
in the alternating sum. As a consistency check, the coefficient formula
in the signed note for \((2,1)\) expands to the independent projective
count above. This review uses the standard Milnor-number identities
cited in that argument.
