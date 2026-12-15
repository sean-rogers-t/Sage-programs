# Independent review of the strict type A lift calculations

## Scope and conclusion

This review concerns the [one-letter theorem](A_STRICT_LIFTS.md),
[permutation congruence](A_STRICT_LIFT_REDUCTION.md),
[integer end counts](A_STRICT_LIFT_ENDS.md),
[polar recurrence](A_STRICT_LIFT_POLAR.md),
[end threshold](A_STRICT_LIFT_THRESHOLD.md) and
[asymmetric family](A_STRICT_LIFT_FAMILY.md).
The conclusions hold with the corrected confluence calculation below.
The error affected the explanation of two leading coefficients. Their
stated formulas up to nonzero constants and the resulting counts survive.

The one-letter theorem gives an exact finite decision for each list
of strictly dominant weights of \(SL_N,\ N\ge5\), conditional on the
earlier project theorems it names. In particular this gives actual
inverse monodromy once the packet degree and indicated valuations
are computed. It does not prove arbitrary packet signs without the
sign tests, independent translations for all lists, or universal
vanishing of a paired reflection contribution. The asymmetric theorem
proves two-primary surjectivity for \((1,\ldots,1,d)\) with \(d>0\)
even and \(N\equiv2\bmod4,\ N\ge6\), plus the stated simultaneous
case. The full central conclusion for \(N=6\) uses the integer counts.

I checked how the following earlier project results apply. I take
their general theorems as inputs here.

* The [regular lift](REGULAR_LIFT_AND_SIGN.md) includes simply laced
  rank at least four, with \(p\ge10\). The simultaneous section of
  [alternating lifts](ALTERNATING_DECK_LIFTS.md) extends the application
  of [joint rigidity](JOINT_MONODROMY_RIGIDITY.md) to alternating
  packet permutations. The product of the kernels of sign and total
  is already available over the ordered base.
* The [deck description](UNIVERSAL_TORUS_DECK_THEOREM.md) and
  [uniform transfer](UNIFORM_MONODROMY_TRANSFER.md) apply to the
  above strict range. In particular the paired inversion total is
  zero over both bases and the ordered translation uses one orientation.
* The [boundary Euler formula](BOUNDARY_EULER_ROTATIONS.md) counts
  source orders with residue degrees on one oriented ray. Its geometric
  hypothesis is dominance of the logarithmic gradient. At the identity
  the restricted Hessian is positive definite on the real span of any
  of the subtori used here. The [arrangement computation](RHO_ESCAPE_AND_DEGREE.md)
  supplies the chamber counts and the polar degree of a central
  product of real linear forms.

The deductions below are internal checks. They include an alternative
proof of the factorial congruence, a smoothing calculation of the
polar corrections and a proof of both end parities through nearby
Euler functions.

## 1. Ordered and unmarked lifts

Write \(g=\gcd(N,\sum i d_i)\), \(q=N/g\) and
\(z=\exp(2\pi i/N)\). The action of \(z\) on the weight has order
\(q\), so \(z^{q/2}\) acts by minus one exactly in the even-order
duality identification. In a self-dual pair \(q=2\), the involution
\(j(t)=z/t\) takes \(a=x_3^g\) to \(-1/a\). These two values differ
generically. Equality between packets would force constancy on all
sheets, since a stabilizer is transitive outside its own packet and
a block meeting the outside would contain more than half the sheets.
Indeed an even permutation moves the second packet, and one spare
packet absorbs a compensating shift of the opposite abelian class.

For the invariant packet function \(a-1/a\), or \(a\) in the unpaired
case, constancy would give a rational function on the ordered target.
Applying coordinate permutations, each \(x_i^g\) would then satisfy
at most a quadratic there. Adjoining these roots and all their
\(g\)-th roots gives a solvable normal extension containing the inverse
field. The alternating packet action rules this out. In particular the
packet polynomial \(Q\) in the one-letter theorem is separable and
its Vandermonde detects the packet sign.

For the primitive polynomial \(P=A\prod(Z-a)\), at a target prime
the valuation of \(A\) equals
\(\sum\max(0,-\operatorname{ord}a)\) over geometric effective roots.
Indeed the minimum valuation of the coefficients is additive under
products after unit normalization and residue reduction. Similarly
\(\operatorname{ord}P(0)=\sum\max(0,\operatorname{ord}a)\).
A branch of degree \(e f\) contributes its source order times the
residue degree \(f\), since the valuation on one root has denominator
\(e\). A nonzero valuation forces a hyperplane normal to the character
order vector by the [logarithmic residue argument](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Thus the two coefficients have only homogeneous linear factors.
In the unpaired case the \(g\)-th root of the norm records the product
of the chosen \(x_3\)'s. In the paired case the involution matches the
two orientations, so the pole count equals \(E(v)|g v_3|\).
Its parity is the translation bit if \(2\mid g\), because \(v_i-v_j\)
is integral and \(g v_3\) represents the central class.

For the reflection \(s=(12)\), \(v_3=0\) at the reflecting hyperplane.
The nonzero norm there is a unit fixed by \(s\). Its local root can
be chosen \(s\)-invariant, giving zero extra unpaired translation.
In the paired case with \(2\mid g\), put \(y=x_3^{g/2}\). Translation
by \(z^2\) negates \(y\) and \(j\) takes \(y\) to \(i/y\).
Consequently \(y+i/y\) detects the translation and is fixed by
\(s,j\). The identity
\[
             (-i-a)(-i+1/a)=i(y+i/y)^2
\]
shows precisely why the paired test uses \(P(-i)/A\).
The packet discriminant and this quotient are reflection invariant.
In a transverse parameter \(u\) they are a power \(u^{2d}\) times an
even unit, whose square root is locally even. The half-turn gives
\((-1)^d\). This explains both divisions by two and the choice of an
index untouched by the swap. All reflection lifts are conjugate
modulo ordered loops, so a single **joint** row suffices. Passage to
the Lie algebra uses the integral geometric generic conjugacy orbit
as in uniform transfer.

## 2. Independent proof of the permutation congruence

Use the notation of the permutation note. Let \(G\) permute equal
orders in its cells, retaining a pinned index. For an invariant
monomial \(f=t^\gamma\) assume \(a=\langle\gamma,v\rangle>0\), by
taking its reciprocal if necessary. The zero case of the factorial
congruence is immediate.

In the toric chart of \(v\) with angular torus \(A\) and radial
parameter \(r\), the function \(f=r^a u(y)\) has invertible angular
factor. Take the graph closure of the scalar potential into
\(\mathbb P^1\). On its boundary integrate over finite scalar values
other than a general \(c\). Write \(\psi_f\) for the Euler characteristic
of a local nearby fiber of \(f\) there. With \(n=\dim T\),
\[
               \int\psi_f\,d\chi_c=a(-1)^{n-1}E_T(v).
\]
This follows from the boundary theorem by the nearby argument of
[the threshold note](A_STRICT_LIFT_THRESHOLD.md). A resolution over
the open toric ray sees multiplicities \(a\kappa\) at open boundary
points and Euler number zero at crossings. The input for passing
through the proper map is
[Achar–Riche, Proposition 9.1.4(1)](https://riche.perso.math.cnrs.fr/central.pdf#page=319).
The chart is stable under \(G\) since it preserves \(v\).

For \(x\) on this boundary let \(H=G_x\) and let \(M_x\) be a
sufficiently small nearby fiber in an \(H\)-invariant ball. Such a
ball is obtained by an equivariant local embedding with invariant
Hermitian norm. One may choose the Milnor data simultaneously for
the finitely many fixed graphs. For \(\sigma\in H\), let
\(\pi(\sigma)\) be its cycle partition and use the Euler number of
\(M_x^\sigma\), extended by zero when \(x\) is not fixed. This is
exactly the nearby function of \(f\) on the graph of the restricted
torus \(T_{\pi(\sigma)}\), extended by zero. Indeed at \(f\ne0\)
one is in the original torus, and the pin forces any central
multiplier to be one. Its fixed subtorus is connected. Since \(v\)
is primitive there too, the subtorus chart embeds as the closure
in the large chart. To see the embedding, use the same ambient
order-one character on both tori. The other characters of order
zero restrict onto all angular characters by surjectivity on
character lattices. Thus boundary components trapped in a fixed
locus and absent from the closure of fixed torus points give zero
for the fixed nearby fiber.

At \(x\) form
\[
           S(x)=\sum_{\sigma\in H}\operatorname{sgn}(\sigma)
                                      \chi(M_x^\sigma).
\]
This is divisible by \(|H|\). For example stratify the nearby fiber
by point stabilizer. The sum of signs over such a stabilizer is its
order when every element is even, and zero otherwise. Each orbit
therefore contributes a multiple of \(|H|\). Euler integration over
the finite-group quotient gives the same conclusion. The function
\(S\) is constructible and invariant on the boundary, so integrating
over orbits of size \(|G|/|H|\) gives a multiple of \(|G|\).
On the other hand
\(\operatorname{sgn}(\sigma)=(-1)^{n-\dim T_{\pi(\sigma)}}\).
Integrating each summand gives
\[
      a(-1)^{n-1}\sum_\pi
                \prod_{B\in\pi}(|B|-1)!\ E_\pi(v).
\]
This proves the factorial congruence, including its prime powers.
For a \(p\)-group simply take fixed points first on the boundary,
then on the local nearby fiber, both modulo \(p\). The dimension
signs agree modulo \(p\). Dividing by \(a\) when \(p\nmid a\) proves
the prime reduction separately. This argument avoids choosing a
compactification with prescribed stabilizer action on its divisors.

## 3. Angular reductions, including a coefficient repair

For the asymmetric family put \(m=N-1,\ C=d+1\),
\(H=(N-1)(N-2+2d)/(2N)\). The shifted exponents are
\(0,C,C+2,\ldots,C+2(m-1)\). Expanding the first column after
factoring \(x_i^C\) gives the reciprocal sum times the product
of pair sums and the determinant power. Oddness of \(C\) ensures
opposite analytic branches of the reciprocal coefficient at a
collision of squared letters. Positive multiplicities are needed
when assigning repeated letters. A regular divided difference stays
regular under these assignments.

**Confluence repair.** In (8) of the end note and (6) of the
family note, when one letter is negative in a mixed cluster it
is incorrect to discard the raw summands from all the positive
letters. They still have a pole from the negative letter. Write
\(u_i=x_i^2\), let \(k\) be the exceptional index and let \(V\) be
the common analytic coefficient on the positive branch. The true
cluster sum is
\[
      [u_1,\ldots,u_t]V
       -\frac{2V(u_k)}{\prod_{j\ne k}(u_k-u_j)} .
\]
Only after subtracting the full divided difference is the remaining
sum supported at the negative letter. Multiplying by the exterior
cross factors kills the divided difference on this stratum. The
remaining term is twice the raw exceptional term. This repair has
been made in both source notes.

For \(SL_6,d=2\), set \(x=(1,1,-1,a,a,ta^7)\). Before determinant
normalization the raw negative contribution has power \(t^3a^{27}\)
from the row factors including its own inverse cube. The remaining
pair sums give \(4a^3(1+a)^4(1+ta^7)^2(1+ta^6)^2\).
The denominator after cancellation has magnitude up to sign
\(4(1+a)^2(1+ta^7)\). Including the alternant sign and the factor
two gives exactly
\[
            s_{(6,5,4,3,2)}(x)
              =2t^3a^{30}(1+a)^2(1+ta^7)(1+ta^6)^2 .
\]
The revised checker tests every coefficient by Jacobi–Trudi.
In reverse order the lowest blocks have partitions \((6),(5,4)\)
and \((3,2,0)\), giving \(a^{6(5+4)+7(3+2)}=a^{89}\) and \(t^5\).
The last two Schur factors at \(1,1\) and \(1,1,v\) are \(2\)
and \(3v^3+6v^2+4v+2\). This checks the full reverse coefficient
independently of evaluation at \(t=1\).

**Several mixed blocks.** The analytic substitution in the end
note changes the variables of a given block by the same function
\(\varphi(u)\). For the positive nodes the required remainder
condition uses
\[
  \frac{V(u)}{\varphi'(u)}
       \prod_j\frac{\varphi(u)-\varphi(u_j)}{u-u_j}-1 .
\]
Evaluating at a node cancels the derivative, giving the desired
reciprocal product after the change. At coincident offsets the
linear coefficient for the \(j\)-th unknown Taylor term is
\(t-1-j\), nonzero for \(j\le |P|-1\) since the other sign occurs.
The constant equation is \(V(0)L^{t-1}=1\).
The blockwise Jacobian at the origin is scalar and invertible,
including on every repeated-letter diagonal. Adding a regular
remainder by the polynomial of degree \(t-1\) in the end note
does not change \(V(0)\) there. This verifies the reduction to
\(\sum_i S_i\prod_{j\ne i}R_j\), with all omitted factors units.

**Integer polar counts.** At a fixed angular limit with potential
\(r^{-B}UP(z)+R_0\), \(B>0\), \(R_0\) regular and \(P\) homogeneous
of degree \(e>1\), Euler's identity moves \(P\,d\log U\) into an
invertible rank-one perturbation of the identity on \(\nabla P\).
Thus \(\nabla P=r^B L\) for a general limiting covector. The
projective graph of \(\nabla P\) is irreducible, and the complement
of the regular graph has smaller dimension. Its image cannot
meet a general target. The surviving directions are ordinary
projective inverses. Scaling by \(r^{B/(e-1)}\) gives exactly
\(e-1\) simple lifts of each. Tangential equations count orders in
the source parameter, with no additional ramification factor.
If the coordinate change depends on \(r\), the chain rule adds
an \(O(r)\) multiple of a bounded angular gradient to the radial
logarithmic derivative.

The positive weighted Euler field kills a varying center contribution
from the pole part. Its derivative tends to zero by boundedness of
the angular output and vanishing of the field, and is the pole
part times a quantity tending to a positive degree. Differentiating
in any center at fixed offsets therefore gives zero in the limit.
This excludes proper clusters for a general right side unless a
regular term supplies nonzero center outputs. At \(C=H\) that term
on a proper singleton-sign cluster with \(a\) equal positive letters
and \(b=m-a-1\) outside letters is proportional to
\[
         \prod_i y_i(1+y_i)^{a-1}\prod_{i<j}(y_i+y_j).
\]
The only extra cases with \(a\ge2\) have \(a-1\) polar lifts of
each center solution. For \(a=1\) there is an uncanceled linear
pole derivative. The count of choices \(\binom m{a+1}(a+1)\)
gives the correction in (9) of the end note.

For the degree in (10) the supporting vectors are differences on
\(b+1\) letters including the pin. A positive indicator of \(j\)
letters has height
\(aj+\binom j2+j(b-j)=j(a+b)-j(j+1)/2\).
The negative indicator has negative height because the individual
monomial exponents are at least one. A general direction at infinity
cannot have any vanishing initial binomial. Their largest logarithmic
poles pair with the corresponding displacement coefficient to give
a strictly positive sum of multiplicities, leaving a direction in a
proper subspace. Thus the angular equation at an admissible facet
splits into the two stated complete graph arrangements, including
a one-letter factor of degree one. This checks the use of the
arrangement calculation despite the origin lying outside this
particular polytope.

## 4. A direct smoothing check on the polar recurrence

Use \(R,S\) and the collision partitions of the polar note.
At a stratum with \(k\ge1\) mixed blocks, write \(r_i=a_i b_i\),
\(d_i=a_i+b_i-1\), \(e_i=r_i-d_i\). Except for the constant
case, the normal polynomial
\[
                  P=\sum_i S_i\prod_{j\ne i}R_j
\]
is homogeneous of positive degree for weights \(1/d_i\).
When every offset vector is nonzero, fixing their projective classes
leaves a scaling torus. Fewer than \(k\) surviving summands give
Euler number zero by the free positive-dimensional kernel torus.
For \(k\ge2\) all terms survive on exactly the product of the
\(B\)-loci. The exponent matrix is
\({\bf1}(r_1,\ldots,r_k)-\mathrm{diag}(d_i)\),
of absolute determinant \((\prod_i d_i)(\sum_i r_i/d_i-1)\).
The hypersurface of nonzero coordinates summing to one has Euler
number \((-1)^{k-1}\). A zero offset kills every term unless just
one offset is zero and its \(e_i=0\). The remaining one-monomial
level has Euler number zero except for \(k=2\), which gives the
extra \(r_j A_{a_j,b_j}\) term. For \(k=1\) the degree-\(e_1\)
covering of the projective complement gives \(e_1 U_{a_1,b_1}\).
These are Milnor Euler numbers. For a positive weighted homogeneous
polynomial one can use its global unit level by positive scaling
in weighted balls. The truncated unit level stabilizes for large
radius by semialgebraic triviality.

To check the correction signs independently of the class formula,
take a general homogeneous \(G\) of the same positive degree \(e\)
as \(S\) and consider the projective pencil \(S=\epsilon G\)
near \(\epsilon=0\). Its general fiber is smooth. Choose \(G\)
transverse on all the collision strata that lie in the hypersurface
and at the smooth locus, avoiding all zero-dimensional strata.
At a point of a mixed stratum with \(G\ne0\), the local nearby Euler
number is the ordinary Milnor Euler number of \(P\), since a unit
is absorbed by weighted scaling. Where \(G=0\), transversality
makes \(G\) divided by the local unit of \(S\) a free coordinate
\(y\). The local family is \(P(z)=\epsilon y\). Its nearby fiber
contracts in a small ball by simultaneously scaling \(z\) with
its positive weights and \(y\) with the weight of \(P\), so has
Euler number one. Smooth points also contribute one.

Proper pushforward therefore gives the actual complement Euler
number as the smooth complement Euler number **plus** the sum of
\((\chi_{\rm Milnor}-1)\) times the Euler number of each stratum
with \(G=0\) deleted. On a closed \(\mathbb P^h\) that latter
number is \(C_h(e)=(1-(1-e)^{h+1})/e\) by adjunction. Passing to
the open stratum with \(p\) blocks gives the signed Stirling sum
over \(h=j-2,\ 2\le j\le p\), by partition-lattice inversion.
A general hyperplane reduces every \(h\) by one and preserves the
normal models. Subtracting gives \((1-e)^h\). Multiplication by
\((-1)^n\) for \(n=m-2\) gives the polar degree by
[Dimca–Papadima, Theorem 1](https://annals.math.princeton.edu/wp-content/uploads/annals-v158-n2-p03.pdf#page=3).
This recovers both formulas (4) in the polar note. It also agrees with
[Parusiński–Pragacz, Theorem 0.2 and Lemma 4.1](https://arxiv.org/pdf/math/9801102#page=2),
where the common \((-1)^{n-1}\) in the Milnor class and its
constructible function cancels. The hypersurface is reduced in
the positive-degree application since a codimension-one collision
is either pure or has a single mixed pair with \(e_i=0\), and
away from mixed collisions the Hermite test excludes singular zeros.

## 5. Both end parities by nearby Euler functions

Here is another derivation of the parity theorem. It avoids computing
the polar degrees, the chamber degrees and the signed Stirling
corrections.

### An even-mass lemma

Allow repeated positions in \(S\), every position assigned a positive
**even** mass. Use one variable per position, both colors present,
and projectivize after dividing out translation. Then the Euler
number of the projective complement is **odd**.

Indeed if \(A,B\) are the total color masses, the degree
\((A-1)(B-1)\) is odd. The polynomial is nonzero. For example
coalesce each color separately to a distinct value, obtaining a
nonzero multiple of \(\binom{A+B-2}{A-1}\) by the repeated-node
divided difference. The case of two positions follows. Induct
on the number of positions. Without a mixed block all zeros are
smooth by the same Hermite derivative test as for ordinary letters.
At coincident letters of one color the derivatives agree and taking
a position derivative multiplies that value by its mass.

In each mixed block \(r_i\) is even, \(d_i\) odd and \(e_i\)
positive odd. Every zero of \(R_i\) is a zero of \(S_i\), since
cross collisions have both color masses at least two. Thus the
\(B\)- and \(U\)-loci coincide. The transformation in §3 respects
all repeated positions and hence yields the same transverse model
with these masses. Every mixed block at a projective point is
smaller than the whole collection. For one mixed block induction
gives odd Milnor-fiber Euler characteristic
\(e_i U_i\). For several mixed blocks the determinant in §4 is odd,
the product of the complement Euler numbers is odd by induction,
and no zero offset term occurs. Thus the local Milnor Euler number
is odd everywhere on the hypersurface. The smoothing argument of
§4 now shows that its complement has the parity of the smooth
degree-\(e\) complement, which is odd by the formula for \(C_h(e)\).
This reasoning uses the smoothing even if a repeated-position
restriction is nonreduced.

For ordinary letters with **both** color sizes even, act by the
involution simultaneously swapping disjoint pairs within the two
colors. The fixed projective points are the positive and negative
eigenspaces on the translation quotient. The negative eigenspace
lies in \(S=0\), since the polynomial is invariant and has odd
degree. The positive eigenspace is precisely the even-mass model
with all masses two. Euler reduction modulo two proves
\[
             \chi(\mathbb P V\setminus\{S_{a,b}=0\})
                       \equiv1\pmod2\qquad(2\mid a,\ 2\mid b).
\]

### Applying the local graph calculation

For a nonconstant homogeneous \(P\) of degree \(e\), at the offset
origin in the graph \(r^B w=P(z)\) the nearby Euler number at \(w=0\)
is one, by contracting the offsets and \(w\) together. At \(w\ne0\)
it equals \(e\,\chi(\mathbb P V\setminus\{P=0\})\), by removing the
unit \(w\) by a local root and using the unit level. Thus the local
integral with a nonzero scalar omitted is
\[
                     1-e\,\chi(\mathbb P V\setminus\{P=0\}).       \tag{*}
\]
A constant nonzero \(P\) gives a pole and zero contribution.
For several mixed blocks the positive weighted version still has
constant nearby function on nonzero values, by scaling \(r\).
A regular shift and a unit on the graph only change which scalar
is omitted. In particular a proper pattern with \(p\ge2\) distinct
squares and no exceptional omitted value cancels modulo two.
Indeed its relative signs determine the same model at each angle,
while the angular domain covers the configurations of distinct
nonzero squares modulo scaling with degree \(2^{p-1}\).
In the absence of a mixed block, the leading coefficient is a unit
or has smooth zero. The first gives no finite graph, the second a
nearby function identically one on the finite line, of integral zero
after omitting one value.

For the **large singleton**, only one mixed block of all letters
survives this integration. Its polynomial is \(S_{a,b}\).
Singleton colors give a constant. With both colors of size at
least two, odd degree occurs exactly when both sizes are even,
in which case (*) is even by the lemma. Every other choice gives
odd contribution. For odd \(m\) there are \(2^{m-1}-1-m\) such
unordered choices, for even \(m\) there are \(2^{m-2}-m\).
Both are even, proving \(E_-\equiv0\) for all \(m\ge4\).

For the **small singleton** with \(C>H\), the full pattern uses
\(P=R\), of degree \(ab\). For completeness its projective
complement has Euler number
\[
   \sum_{p=1}^a
      \left\{\begin{matrix}a\\p\end{matrix}\right\}
      (-1)^{p-1}(p-1)!\,(1-p)^{b-1}.
\]
The braces denote Stirling numbers of the second kind. Pin one
letter of each color to one and zero using translation and scaling.
Partition the first color into \(p\) values disjoint from zero.
The remaining \(p-1\) distinct values avoid zero and one, and each
remaining second-color letter avoids the \(p\) values. This proves
the expression. Its parity is one precisely for \(a,b>1\) in the
range \(m\ge4\), since only \(p=1,2\) can survive. For a singleton
color one can equivalently use the torus of the remaining positions.
Thus (*) gives one for each mixed split except odd-odd sizes both
exceeding one. The number of excluded splits is zero for odd \(m\)
and \(2^{m-2}-m\) for even \(m\). The remaining count is odd.

At **equality** \(C=H\) the regular shift can move the exceptional
value onto the omitted \(c\). For a full cluster a general \(c\)
avoids the finitely many shifts. For a proper configuration the
only possible nonzero shift is (8) of the end note, with one
singleton sign in a mixed cluster and all outside square groups
pure. A mixed pair has linear pole numerator, hence no correction.
For \(a\ge2\), with \(a+1\) letters in the mixed cluster, there
are \(m\binom{m-1}{a}\) choices of that cluster and its exceptional
index. Their contributions agree by permutations.

When \(m\) is even this count kills the correction modulo two.
When \(m\) is odd, the equality
\(d=(N^2-5N+2)/2\) with \(d\) even forces \(m\equiv1\bmod4\).
Then \(\binom{m-1}{a}\) is even unless \(4\mid a\), by expanding
\((1+x)^{m-1}\) modulo two. In the remaining cases \(b=m-a-1\)
is also divisible by four. Permute the outside letters by disjoint
cycles of length four. Modulo two the exceptional correction
equals that on the fixed locus. This uses the original nearby
function as a weight, which is constant for this mixed pattern
once the exceptional value is specified. Equal outside letters
of the same sign add only smooth parameters. On the fixed locus
the regular shift in (8) is a square of a regular unit. Each
position contributes four identical factors, each internal pair
product has exponent \(\binom42=6\), and cross products between
positions have exponent sixteen. The allowed domain excludes
further mixed collisions and collisions with the distinguished
cluster. A general nonzero level of a square has even Euler number,
since the two opposite square-root fibers have the same general
Euler number. Hence every exceptional correction is even and
\(E_+\equiv1\) also at equality.

This proves the two parity assertions of the polar note by
independent arguments. The \(C<H\) side of the threshold requires
the additional analysis in the next section.

## 6. Threshold and three-level checks

At \(C<H\) in the threshold theorem the compressed small-end
model is
\[
    r^{-B}U\left(\prod R_i+r^D\sum_i S_i\prod_{j\ne i}R_j\right),
       \qquad B=qH>D=qC .
\]
The singleton detector has order \(m\), odd. Of the other positions
one has mass one and all the others are divisible by four. I checked
the three possibilities for nonzero exceptional graph values.

1. If \(B\ne D\sum r_i/d_i\), the weighted action is transitive on
   nonzero values and changes the radial parameter by a constant.
2. An odd mixed block has even \(r_i,d_i\). After removing the
   unit, negating just its offsets fixes \(r,w\). On the fixed
   nearby fiber the scalar is identically zero for \(e_i>0\).
   For \(e_i=0\) it is a constant times \(r^{D-B}\prod_{j\ne i}R_j\).
   If factors remain, one can scale them to move any nonzero value.
   Without factors there is a pole. The reduction takes fixed
   points on nonzero radial fibers, so a locus trapped at \(r=0\)
   contributes nothing.
3. If every mixed block is even and equality holds, each \(r_i\)
   is even and each \(d_i\) odd, so \(B\) is even. Pin the mass-one
   angle. On the cover extracting \(q\)-th and \(d_i\)-th roots,
   of odd degree, every exponent of the limiting unit is even.
   The letter power is \(q(C-1)-B\), cross powers are products of
   masses and internal powers are \(\binom l2\) for \(4\mid l\).
   The factors from the change of offsets have exponent \(-r_i\).
   The omitted-level corrections therefore cancel by the general
   square-fiber argument. The entire local integral is pulled back
   along the cover, so no choice of an individual root on the
   original stratum is required.

The remaining constant contributions cancel by distinct-square
covers except for a single mixed group. At that group negation
gives one if neither sign has mass one and zero otherwise.
There are \(2^{l-1}-2\) such patterns for the binary digit sum
\(l\ge2\) of \(m\). This verifies the even side of the threshold.

For the family theorem the shortest verification uses the last
section of the family note. With \(\alpha=(d-1)/N\), the gap
equation \(Pu=\eta v\) uses
\[
         P=(N-3)(\alpha+1/2),\qquad \eta=(N-5)/2-\alpha .
\]
It has a positive solution exactly below the end threshold.
Indeed \(H_m-C=\eta\) and \(J_3-H_3=P\). Since
\(g\mid N/2+d-1\) and \(q=N/g\) is odd, \(q(\alpha+1/2)\)
is integral. Its sum with \(q\eta\) is the odd integer
\(q(N-4)/2\). Hence the coprime gaps have opposite parity. In
levels \(3,N-4,1\), the determinant exponent sum
\((N-3)u+v\) is odd. Primitivity multiplies by an odd integer.
The central angular cover has odd degree since the ratio cover
has degree \(q\), already odd.

The pole height equals \(K(J_3u+Cv)\), odd. Comparison to the
reverse orientation changes the unscaled height by an element
of \(2\mathbb Z_{(2)}\), since both \(6-N\) and \(N-2\) are
divisible by four. Varying \(d\) by a multiple of four also
changes each height by an element of this ideal. In the middle
all mixed ratios \(r_i/d_i\) are even in \(\mathbb Z_{(2)}\).
Consequently the reverse direction and the forward direction
without a mixed top cannot meet the resonance equality. Their
constant contributions integrate to zero over the free central
angular torus. For the mixed top the two masses are \(2,1\).
After negation its fixed graph contributes nontrivially only
when \(B=D_{\rm top}\). The fixed restriction at \(1,1,-1\)
is legitimate even where other levels collide, because the
offset substitution preserves the zero block. Away from the
resonance the product of remaining factors either permits
nonzero-value scaling or is absent. At resonance the restriction
extends across the boundary, as shown by the exact confluence
calculation of §3.

The surviving scalar has degree vector \((qP,-q\eta)\), which
kills \((u,v)\) and is nonzero modulo two. Its degree in a
unimodular complementary parameter is therefore odd. The middle
arrangement parity has a short independent check. Pin one position
to one and invert every other middle ratio simultaneously. The
condition \(y_i\ne-y_j\) is preserved. The only fixed configuration
is all ones, because any minus one conflicts with the pin.
Euler reduction gives odd characteristic, also when there is just
one position. The odd cover leaves this parity unchanged.

Finally \(\eta/P\) is strictly decreasing while positive, so this
wall selects exactly one of the chosen labels congruent modulo
four. The singleton wall supplies the last independent coordinate
if one label reaches the threshold. This confirms the individual
and simultaneous results without needing the small-label
two-level witness. I also checked the latter's delicate product
step. At the only possible additional resonance the top has a
nontrivial even covering of the distinct-square configuration.
The bottom domain has Euler number \(-1-C\), since the confluent
bottom polynomial has \(C\) simple roots away from \(0,1,-1\).
On the separated odd covers the limiting unit factors into top
and bottom units. For a general level their exceptional values
do not coincide after reciprocal translation. Integrating over
one factor gives a sum of two products, each containing an even
domain Euler number. Hence the extra corrections indeed vanish
modulo two.

## 7. Reproducible controls and limits

Run these from the directory containing this note.

~~~text
python -B tools/check_a_strict_lift.py
python -B tools/check_a_strict_lift_ends.py
python -B tools/check_a_strict_lift_polar.py
python -B tools/check_a_strict_lift_family.py
~~~

All four checks passed. Their exact scope matters.

* The exterior-square control uses the independent quadratic
  coordinates of \(SL_4\), outside the large-group theorem. The
  positive/imaginary root phases at equal parameters agree with
  the two exchanged packet labels. The example with nonzero
  half-order is a formal polynomial test. The 999 three-letter
  cases compare to the [previous polar table](A3_REGULAR_DEGREES.md),
  including zero ordinary labels. Since the pin has order three,
  the congruence modulo six there tests parity after cancellation.
  The 24 arrangement controls separately test higher factorial
  divisibility and digit reductions.
* The end checker uses Schur jets, branching, resultants and
  confluent coefficients. The \(K_{3,2}\) elimination removes
  \(z=0\), impossible at the chosen targets since that case would
  require \(7=-(2+3+5)/2\). The remaining seven roots and the
  center degrees \(11,3\) confirm the \(SL_6\) counts. The
  correction is \(30\cdot11+40\cdot3=450\).
  Thus \((E_+,E_-)=(815,10)\) at \(d=4\) and \((365,10)\)
  at \(d=10,16,\ldots\). In the generator of the end note the
  translations are the **negatives** of \(805,355\) modulo six,
  both generators.
* The polar checker implements the recurrence through \(m=17\).
  Its separate ten-node Hessians give \(16-10=6\) for \(S_{4,2}\).
  The family checker independently derives the two \(SL_6\)
  coefficients by Jacobi–Trudi, checks a genuine \(SL_{10}\)
  resonance, 189,274 joint comparisons through \(N=42\), and
  the three range checks through \(N=154\). The lowest bottom
  tuple is \(0,3,5\). The lowest tuple omitting zero is \(3,5,7\).
  The \(SL_{10}\) product fiber has Euler number
  \(23(-4)+16(-2)=-124\), as required.

For additional checks of §5 the following Python block compares
the separate position count with the recurrence and verifies
the even-mass lemma in one projective dimension. For masses
\(a\mid b,c\) the repeated-node residue with a single position
of mass \(a\) is the coefficient of \(x^{a-1}\) in
\((x-u)^{-b}(x-v)^{-c}\). After factoring the two coordinate
powers it gives the polynomial in the block. Both coordinate
points are zeros of the original \(S\) since all masses exceed one.
The remaining roots are distinct and odd in number, hence the
projective complement has odd Euler number.

~~~python
from itertools import product
from math import comb, factorial
import sympy as s
from sympy.functions.combinatorial.numbers import stirling
from tools.check_a_strict_lift_polar import polar

count = [0, 0, 0]
for m in range(4, 18):
    for a in range(1, m//2 + 1):
        b = m-a
        U, _, A, _, _ = polar(a, b)
        assert A == sum(int(stirling(a, j, kind=2)) * (-1)**(j-1)
                        * factorial(j-1) * (1-j)**(b-1)
                        for j in range(1, a+1))
        assert A % 2 == (a > 1 and b > 1)
        count[0] += 1
        if not (a % 2 or b % 2):
            assert U % 2 == 1
            count[1] += 1

x = s.symbols("x")
for a, b, c in product(range(2, 14, 2), repeat=3):
    P = s.Poly(sum(comb(b+j-1, j) * comb(c+a-2-j, a-1-j) * x**j
                   for j in range(a)), x)
    assert P.eval(0) and P.degree() == a-1 and P.gcd(P.diff()).degree() == 0
    count[2] += 1
assert count == [70, 16, 216]
~~~

The checks do not prove unrestricted sign independence or a chamber-wall
lower bound. For the strict lift itself the remaining information is
exactly the row span of §1. Any attempt to replace its finite tests by
closed formulas must still account for simultaneous totals and the
paired reflection row.
