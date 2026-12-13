# Independent audit and branch degrees for the spin calculations

## Findings and scope

I found no gap in the marked or unmarked geometric groups in the
[spin monodromy note](SPIN_MINUSCULE_MONODROMY.md). This is an internal
mathematical check. The arguments here give three further conclusions
for **individual** half-spin, either chirality, on \(\operatorname{Spin}_{2n}\)
for \(n\ge5\). Everything about divisors below is on the **ordered Cartan**
over \(\mathbb C\).

* The critical divisor on the Spin torus is reduced and irreducible. Its
  image closure \(\Delta\), the ordinary branch, is irreducible.
* The entire inertia permutation at a general coordinate hyperplane can
  be written in terms of partitions of the other positions into two sign
  sets. Such hyperplanes can carry ramification at infinity even though
  the generic interior inverses there are simple.
* Write \(d=2^{n-1}(n^2-3n-2)+4n\) for the generic Spin degree and
  \(h=1\) for odd \(n\), \(h=4\) for even \(n\), the number of folded
  points on Spin above a general point of \(\Delta\). Then the projective
  degree of the reduced closure of \(\Delta\) is
  \[
    \boxed{\deg\Delta=\frac{n(d+W_n)}h},\qquad
    W_n=2\sum_{k=2}^{n-3}\binom{n-1}{k}
         \big(2(k-1)(n-2-k)+\max(k-1,n-2-k)\big).
  \]
  The effective map has the same ordinary branch. To obtain the degree
  of the **union** of all affine branch divisors of the marked function
  field cover, add \(n\) for \(n=8\) or \(n\ge10\), and zero for
  \(n=5,6,7,9\).
  The distinction comes from the explicit escape cycles below.

| \(n\) | \(d\) | \(W_n\) | \(\deg\Delta\) | Escaping sheets over one general coordinate wall |
|---:|---:|---:|---:|---:|
| 5 | 148 | 36 | 920 | 12 |
| 6 | 536 | 240 | 1164 | 40 |
| 7 | 1692 | 940 | 18424 | 140 |

These are deductions from the spin proof and its
[degree input](HALF_SPIN_RANK_DEGREES.md). Neither is being attributed to
Kostant–Michor, whose [generalized Cayley map](https://arxiv.org/abs/math/0109066)
provides the underlying construction. Their full spin calculation in
even orthogonal dimension combines the two half-spin characters. No
priority claim is made here.

## Audit of the monodromy proof

Use the coordinates of the spin note. Thus \(U^2=\prod z_i\),
\(u_i=(z_i-1)/(z_i+1)\), \(A=\prod(1+z_i)/U\),
\(B=\prod(z_i-1)/U\), \(p=B/A=\prod u_i\), and the chosen chirality has
\(c_i=A u_i+B/u_i\). Numerical checks below use the target \(c/2\).

### The finite calculations

Run the following from this directory with assertions enabled.

~~~sh
sage -python tools/audit_spin_minuscule_independent.py
~~~

The [independent replay](tools/audit_spin_minuscule_independent.py) imports
no project code. It shares only the proposed points and
[lists](tools/spin_minuscule_witnesses/) as witness data. In particular it
does not rely on the solver's report about completeness, dimension or
multiplicity.

1. Interpolate the determinant section from products at nonzero field
   points. The two extreme sign layers lie in the hyperplane of weights
   with first two signs equal. Thus the degree after clearing is at most
   \(2(n-1)\). The computed sections attain this bound, have nonzero
   constant term and are irreducible by successive Frobenius gcds.
   A factorization could not hide at the prime. Width is additive and
   preserved along the full root orbit. The squares of those directions
   span symmetric matrices, so any two nonunit factors would have to retain
   positive width together on some transported section. A smooth rational
   zero then forces geometric irreducibility, since Frobenius would
   permute distinct absolute factors transitively and a rational zero
   would lie on every such factor.
2. Differentiate the product Hessian determinant along its kernel by
   perturbing \(z_i,U\) over dual numbers. This checks transversality
   separately from the cubic test. For ranks \(5,6,7\) the respective
   determinant derivatives modulo 32003 were \(26029,6724,18301\)
   with the script's kernel choices.
3. In each reduced parameter algebra, recover the parameter from the
   actual Spin coordinates. Check every target equation by summing
   individual weights, then use Newton traces to evaluate the logarithmic
   Jacobian on the torus. The simple counts are \(146,528,1690\).
   The kernel test supplies respectively \(1,4,1\) further distinct fold
   germs, each of length two. Lift a point of the smooth determinant
   divisor **first**, then lift the simple residues at its actual target.
   All choices can be made algebraic by fixing lifts of free coordinates,
   solving the simple local equations and using the resulting isolated
   algebraic solutions. This avoids mistaking a modular branch point for
   ramification at an arbitrary characteristic-zero lift.
4. I checked the prior degree argument used to exhaust these germs.
   In the deformation, the transverse product ideal lies in the
   transverse maximal ideal times the transverse Jacobian ideal by the
   two radial derivatives. Thus all terms from the undeformed character
   are strictly smaller than the leading deformation or constant-target
   orders in the value and **free** derivatives. The fixed-coordinate
   normal equations exclude a deeper face by two distinct target slopes
   and nonsingularity of the freely varying cube polynomial. On a facet
   the independent first jets at fixed signs leave two transverse product
   systems with nonzero right sides after rescaling. The parity subsets
   span affinely since at least four positions are fixed to signs within
   that facet, so these jets are genuinely free in the auxiliary
   deformation. The script resums the resulting strata directly. Finite
   flatness away from the coordinate walls now rules out missing branches
   at the lifted targets. This last exhaustion uses the degree theorem,
   independently replaying the modular lists alone would give lower
   bounds.

### The large-rank recovery argument

For \(x_i=u_i^2\), \(P(X)=\prod(X-x_i)\), set
\[
 F=P'(1)/P(1),\qquad L=-P'(p)/P(p).
\]
Independently expanding the three sums
\(\sum x_i^j/((1-x_i)(x_i-p))\) for \(0\le j\le2\) gives the stated
rank-two determinant reduction
\[
 H=(1-n)(1-p)+(1-(n-1)p)F+p(p-n+1)L+p(1-p)FL .
\]
The checker verifies it over the rational function field, including the
coefficient determinant \(-p^2(n-2)^2\) and the four-jet minor
\(p^2(p-1)^4\). Ordering roots, choosing square roots with prescribed
product and adjoining \(A\) are finite étale away from the excluded
denominators and collisions. For clarity, the cleared determinant equals
\(P(1)P(p)H\) up to a unit even at \(P(p)=0\) when \(p\ne0,1\).
Independence of the jets excludes a component there. The tests at \(p=1\),
repeated \(x_i\) and \(z_i=\pm1\) in the spin note apply to every lift
since determinant vanishing is independent of the sign of \(U\).

The switched-subset exclusion is valid on **both** signs. For a proper
nonempty subset of size \(r\), fixing \(p\) and the two products
\(\pm p^r,\pm p^{2-r}\) leaves an irreducible torus in ordered \(x\).
At least four slots are available in the larger block. Specializing to
one root 1 and one root \(p\), both simple, leaves a nonzero mixed jet.
If the smaller singleton already equals \(p\), only 1 must be assigned.
There is no singleton forced to equal 1 for generic \(p\) in this range.
Clearing **before** specializing is essential. All finite sign components
over the open dominate the product torus, so none can support the critical
divisor.

The common normal to a generic ordinary branch makes the \(n\) pairs of
coordinates and normal entries lie on a single three-parameter plane
curve. The normal can be scaled consistently since if \(c\cdot v=0\),
the two kernel sums force \(n=2\). Two distinct such curves could intersect
only in points algebraic over their six combined parameters. The required
transcendence degree is \(n-1\) by finiteness off the walls, so the
argument genuinely starts at eight. In the normalization, the poles of
the coordinate separate \(\{0,\infty\}\), and the normal entries have
unramified poles at \(\{\pm1\}\) because the normalized numerator is
nonzero there. This rules out a hidden double parametrization by the
coordinate involution \(u\mapsto p/u\). The remaining simultaneous changes
of parameter are exactly \(\pm u,\pm1/u\). The unsquared product excludes
mixed choices at individual points by the subset test. Finally inversion
replaces \(A^2P(1)\) by \((-1)^nA^2P(1)\), excluding it in odd rank.
This establishes uniqueness up to the stated deck group at generic
ordinary branch values. It requires no irreducibility assertion upstairs.

### Topology, central parity and forgetting the marking

For half-spin, normal generation by ordinary swaps on blocks leaves an
abelian quotient action, because the remaining complement is a product
of punctured lines. Each coordinate meridian has a fixed sheet. Hence
it fixes a point on the quotient of blocks by the swaps. In a transitive
abelian action that forces triviality. Tree choices then realize the pure
symmetric group on blocks. No nontrivial deck element can stabilize a
generic individual inertia cycle since a central translation changes the
limiting signs of an escaping cycle and inversion negates its valuation.
For interior cycles nontrivial stabilizers are confined to finite fixed
loci. Thus the block translations sum to zero around every cycle. Each
generator fixes at least one block pointwise, allowing extraction of every
pair difference of its entries by a transposition. Transitivity forces those
entries to span the whole deck group. For a root wall the complementary
parity factor in the pullback is multiaffine and disjoint in variables
from the linear difference. This proves generic unramifiedness since the
map is finite there. A quotient reflection cannot contribute a nonzero
translation on a fixed block, by the fixed-locus test. This proves the
same full result after unmarking.

In type B spin the two splitting problems on the unmarked base share
the square root of the constant term in rank at least two. No additional
intersection survives since the conjugates of a general double-root swap
of the shifted polynomial normally generate the sum-zero signed subgroup
and the marking field is unramified there. The argument includes rank two.
Rank one has a separate constant shift. In triality rank four the lifts
\(U\mapsto iU/z_j\) over \(z_j\mapsto-1/z_j\) really are commuting
involutions. Conjugating by a sign inversion in that position multiplies
the lift by the central flip, explaining why the full even signed Weyl
action survives upstairs.

I also checked the more general unmarked **sign bound** of the spin note.
Only a cycle fixed setwise by \(t\mapsto z/t\), with \(z\) the effective
central element acting by minus one, can contribute odd sign to a reflection
return. At a finite limit this forces membership in a fixed locus of
dimension at most one. In rank two only \(B_2=C_2\) can have this central
character, and for a long root \(\alpha\) the weight \(\alpha/2\)
evaluates to \(-1\) at \(z\), excluding \(t s_\alpha(t)=z\).
At infinity a stable cycle has nonzero valuation along the coroot. Modulo
that one-dimensional torus its limit is a constant square root of the
projected center element. To justify pairing these labels at one generic
wall, extend negation on the wall function field to its algebraic closure
over \(\mathbb C\). On Puiseux parameters choose compatible roots for
negation. This substitution commutes with the half-turn because both act
by constant roots of unity there. Compose with central translation in
the source to return to the original target. This bijects stable cycles
at labels differing by the projected center, preserving all constant torsion
data except that translation. Thus sign cancels unless the center element
lies on the coroot torus. In this last case each root pairs evenly with
the primitive generator and hence with the coroot. An incident simple
edge of pairing \(-1\) rules this out. The only even coroot column left by
the diagrams is the short end of type B, including the rank-two
identification. This is a bound on the sign character. It does not
determine the rest of the monodromy for arbitrary self-dual irreducibles.

## Further theorem 1. Irreducibility in every rank

In ranks five to seven this follows from the replayed determinant sections.
For \(n\ge8\) the rank-two formula makes it possible to prove irreducibility
on the **ordered Spin torus**, beyond reducedness in the group calculation.

In monic coefficient space take \(P(0)=(-1)^np^2\) and
\(p\ne0,\pm1\). The critical equation \(H=0\) determines \(L\)
rationally from \(p,F\), since its bilinear coefficient matrix is
invertible. On the solution locus the coefficient of \(L\) cannot be
zero. The remaining conditions on \(P\) are linear,
\[
       P'(1)=F P(1),\qquad P'(p)=-L P(p).
\]
The jet minor gives an affine bundle over the allowed \(p,F\), before
removing denominators and collisions. In particular that coefficient
locus is irreducible. It remains to show connectedness after ordering
the \(x_i\), choosing their square roots of prescribed product \(p\),
and choosing \(\sqrt{P(1)}=2^n/A\). All covers are finite étale here.
It suffices to work over an algebraic closure of the generic \(p,F\)
field and show transitivity on **all** these choices. The following
arguments may equivalently be read using geometric inertia in Laurent
series fields.

1. The action on roots is doubly transitive. Incidence with two distinct
   specified roots outside \(0,1,p\) is an affine bundle over the possible
   ordered pairs before removing the bad loci. Linear interpolation uses
   one value at zero, two jets each at \(1,p\) (value and first derivative),
   and two further values. Seven conditions fit in the \(n\) free
   coefficients of a monic degree-\(n\) polynomial. The open is nonempty.
   A double root varying outside the fixed positions costs two independent
   equations for one parameter by the same interpolation, and roots at
   \(1,p\) can be avoided.
2. At a general polynomial of the hyperplane \(P(1)=0\), the root at 1
   is exactly double, all others simple and away from \(p\). The jet
   equation forces its first derivative to vanish. The second derivative
   is free. A second double root varying away from \(0,1,p\) is excluded
   by imposing a value and derivative there. All the stated independence
   tests fit in eight slots, including when imposing the second derivative
   at 1. Varying \(P(1)\) transversely therefore produces a root
   transposition, by the simple square-root expansion at the double root.
   Interchanging \(1,p\) gives a second such transposition. Only the first
   changes the sign of \(\sqrt{P(1)}\). Consequently the root group is
   \(S_n\), and the joint projection to roots and that square root is
   \(S_n\times C_2\). Indeed conjugate one transposition to the other
   on roots and multiply to obtain a pure sign there.
3. To see the independent sign choices on the ordered roots take a pencil
   \(P_*+tQ\), where \(Q(0)=0\) and \(Q\) satisfies the homogeneous
   derivative constraints. A general such \(Q\) has degree \(n-1\),
   all roots simple and none at \(1,p\). Independence of its top
   coefficient and derivative at zero and exclusion of repeated roots
   follow from the same interpolation, now with a free leading
   coefficient. As \(t\to\infty\), one root of the pencil has valuation
   1 in \(1/t\), tending simply to zero. One has valuation \(-1\),
   tending simply to infinity, and every other root has a distinct finite
   nonzero limit. All are unramified there. Analytic continuation or
   tame inertia thus fixes all roots and changes exactly two of their
   square-root signs. It can also change \(\sqrt{P(1)}\).
   One can take \(P_*,Q\) generic if using the function-field argument,
   so the generic pencil point lies over the generic polynomial.
   By conjugation there is such a lift for every pair with the same
   auxiliary sign. Multiplying the lifts for \((i,j)\) and \((j,k)\)
   gives the pure pair change \((i,k)\) with no auxiliary sign change.
   This supplies every even sign change, precisely those allowed by
   the prescribed product.

The two projections and this last kernel act transitively on all choices.
Therefore the critical locus on the indicated open is irreducible.
The determinant exclusions in the spin note show no component was lost.
The image closure is irreducible. It has codimension one by the ordinary
fold proof. It cannot be a hyperplane since it is invariant under the
irreducible Weyl action. In particular no interior ramification occurs
over the generic point of a coordinate hyperplane.

## Further theorem 2. All inertia cycles at an escape wall

Take the wall \(c_n=0\) with the other coordinates general. The valuation
argument in the spin note forces \(z_n\to\infty\) or \(0\). Of the
remaining coordinates a set \(I\) of size \(k\) tends to \(-1\), and
its complement \(J\) among these positions, of size \(l=n-1-k\),
tends to \(+1\). Both sizes are at least two. Put
\[
       m=k-1,\quad q=l-1,\quad g=\gcd(m,q).
\]
**For each sign set and each of the two directions there are exactly
\(g\) escaping cycles of length \(\min(m,q)/g\)**. All other sheets
are fixed individually. In particular the total number of escaping
sheets is
\[
    2\sum_{k=2}^{n-3}\binom{n-1}{k}\min(k-1,n-2-k).
\]

To prove this set \(a_i=1/u_i\) on \(I\), \(b_j=u_j\) on \(J\),
and \(z_n=t^{-2}\) or \(t^2\) according to direction. After choosing
local square roots of the other units, \(U\) specifies the sign of
\(t\). Thus this is a single Spin chart for each direction and sign
set, with no extra factor of two. There are units \(K,L_0\) such that
\[
 tA=K\prod a_i,\qquad tB=L_0\prod b_j,\qquad
 A+B a_i^2=c_i a_i,\qquad A b_j^2+B=c_j b_j.
\]
Both \(A,B\) tend to zero. Neither can be identically zero on a genuine
escaping branch. For instance \(A=0\) forces every \(a_i=0\) by the
third equation. With at least two such positions the regular continuation
of \(A/a_i\) vanishes there, forcing \(c_i=0\). The argument for \(B\)
is identical.

Solve the last two equations analytically with \(A,B\) independent,
getting \(a_i=A\) times a unit with constant \(1/c_i\), and
\(b_j=B\) times a unit with constant \(1/c_j\). Divide the product
equations by the justified factors. They now read
\[
             t=K' A^m=L' B^q.
\]
Both new coefficients are units depending on \(A,B,t\) and the wall
parameters. Absorb their local \(m\)-th and \(q\)-th roots into
\(\widetilde A,\widetilde B\), an invertible coordinate change. The
reduced curve \(t=\widetilde A^m=\widetilde B^q\) has \(g\)
normalization branches with parameter \(s\) and respective orders
\[
   a=\operatorname{ord}_s A=q/g,\qquad
   b=\operatorname{ord}_s B=m/g,\qquad
   H_0=\operatorname{ord}_s t=mq/g .
\]
Their punctured loci all give honest inverses by reversing the equations.
Since \(u_n\to\pm1\), the target \(c_n\) has order \(\min(a,b)\).
When \(a=b\), cancellation would require a fixed ratio of the leading
units \(K'(0),L'(0)\). Their dependence on the two disjoint products
of free wall coordinates rules it out generically. This proves the
cycle count. Ramification occurs exactly if some \(m+q=n-3\) has
neither summand dividing the other. For an odd sum at least five take
\(m=2\). For an even sum \(2j\ge8\) take \(j-1,j+1\), whose gcd is
at most two. The remaining sums \(2,3,4,6\) give no ramification.

The effective quotient in even rank identifies escaping cycles in free
pairs under the central kernel. Their lengths are unchanged and their
multiplicities are halved.

## Further theorem 3. Degree of the ordinary branch

Let \(J\) be the logarithmic Jacobian determinant on the Spin torus,
defined up to constant normalization. Consider its field norm \(N\)
down to the rational target field. Away from walls, the map is finite.
The divisor of \(J\) is the simple critical divisor, and its generic
degree over \(\Delta\) is \(h\). Thus the norm has order \(h\)
on \(\Delta\) and no other affine valuations to account for away from
the coordinate walls.

### The order on a coordinate wall

At a general wall point every interior place has unit Jacobian by
irreducibility and the ordinary branch description. Consider one of the
normalized escaping places above. Use independent parameters the
\(n-1\) wall coordinates and \(s\). The source invariant volume form
is, up to a unit,
\[
        \bigwedge_i da_i\ \wedge\bigwedge_j db_j\ \wedge dt/t .
\]
The logarithmic differentials of **all** \(a_i,b_j,t\) have nonzero
leading determinant in the basis of wall logarithmic differentials
and \(ds/s\). To see this, take their leading monomials in \(s\),
allowing coefficients depending on the wall coordinates. Recover leading
\(A,B\) by the two product equations, whose coefficients \(K,L_0\)
have constant nonzero limits independent of the wall parameters. Then
recover the leading wall coordinates as \(A/a_i,B/b_j\).
The recovered coordinates give \(n-1\) independent rows, with zero
\(ds/s\) entries. The row for \(t\) has last entry \(H_0\ne0\).
This proves the determinant assertion without assuming accidental
cancellations cannot occur.

Measured against ordinary wall and \(ds\) differentials, the source
volume therefore has order \(ka+lb-1\). The target volume has order
\(\min(a,b)-1\) by the transverse parameter calculation in the previous
section. Taking their ratio gives
\[
    \operatorname{ord}_s J=\min(a,b)-ka-lb
       =-2H_0-\max(a,b).
\]
One can also check the sign and exponents by implicit differentiation.
Adjoin \(A,B\) with constraints \(tA-K\prod a_i,tB-L_0\prod b_j\).
In an augmented determinant, division by the \(A,B\) minor \(t^2\)
and conversion from \(dt\) to \(dt/t\) give the factor \(t^{-1}\).
Clear the wall rows at a cost \((\prod a_i\prod b_j)^{-1}\), eliminate
\(a_i,b_j\) by their unit implicit minor, then factor \(AB\) from the
two constraint rows. The remaining determinant differentiates
\((t-\widetilde A^m,t-\widetilde B^q,c_n)\).
Its order is \(H_0-\max(a,b)\) by the two pure powers and the noncancellation
already checked for \(c_n\). Equivalently, use its two-constraint
minor eliminating \(t,\widetilde B\) of order \(H_0-b\) and differentiate
\(c_n\) on the branch with respect to \(\widetilde A\), adding
\(\min(a,b)-a\). Together the prefactors have order \(-3H_0\),
recovering the same expression.

Over a geometric generic transverse disk the norm order sums these
**normalized** orders once per cycle. Indeed all its conjugate sheets
have fractional order divided by the cycle length. Summing over \(g\)
cycles, both directions and all sign sets gives order \(-W_n\) on
each coordinate wall.

### The order at infinity

Take a generic target ray \(c=Yy\) with \(Y\) tending to infinity.
Each Puiseux inverse has a nonzero character valuation, hence exposes
a proper weight face at some positive pole height. The leading moment
cannot vanish. If it did, the face analysis in the spin note would
give two positions of each limiting sign. Divide the tangent equations
there by \(Y\), using \(A/Y,B/Y\) in place of \(A,B\) and fixed
\(y_i,y_j\) in place of the variable targets. The two-by-two unit
determinant forces \(A/Y,B/Y\to0\). Any vector coordinate with nonzero
valuation has \(u_i\to\pm1\), so its \(y_i\) would vanish. This is
impossible.

The leading moment therefore has precisely the pole order of \(Y\).
Its projectivization equals the generic direction \([y]\). On an
exposed face, ratios of the weight monomials vary in a torus of dimension
the face dimension. Hence the face must be a facet and the angular map
must be dominant from its \((n-1)\)-dimensional torus. In characteristic
zero this map is generically étale, and every inverse over a generic
direction avoids its rank-drop locus, by dimension. Consequently the
leading logarithmic Jacobian matrix is invertible. Its tangential columns
differentiate the moment with independent images modulo that moment,
and its normal column is the nonzero facet height times the moment.
It follows that **every** inverse gives \(J\) pole order \(n\) in \(Y\)
and the norm grows with degree \(nd\).

With a reduced affine equation \(\delta\) for \(\Delta\), unique
factorization on the affine target now yields
\[
            N=\mathrm{constant}\cdot
                 \delta^h\big/\prod_{i=1}^n c_i^{W_n}.
\]
Thus \(nd=h\deg\Delta-nW_n\), proving the formula. In even rank the
effective torus quotient is étale, identifying pairs of folds over
a general branch point and preserving the same reduced branch.

### Independent transverse-line check in rank five

Run the [line verifier](tools/audit_half_spin_branch_line.py) with the
[stored data](tools/half_spin_branch_line_d5.json).

~~~sh
sage -python tools/audit_half_spin_branch_line.py
~~~

For \(c/2=b+t v\), it takes
\[
 b=(1739,10067,561,25319,8073),\qquad
 v=(24227,31707,431,17291,11873)
\]
over \(\mathbb F_{32003}\). The data encode 920 torus solutions.
Powers of the actual line parameter span the squarefree residue algebra,
so **all 920 values are distinct**. At each value the torus Hessian
has corank one, its kernel \(w\) satisfies \(w\cdot v\ne0\), and the
third derivative along \(w\) is nonzero. All targets avoid the coordinate
walls. Thus the augmented system of the target equations and the Jacobian
equation has invertible derivative in the source and line parameter.
Indeed a vector in its kernel would first have zero line component by
pairing with \(w\), then its source component would be a multiple of
\(w\), then the third derivative kills that multiple. All points lift
to characteristic zero and persist under line perturbation. This proves
a separate lower bound of 920 on the branch degree, meeting the formula.
It does not assume that elimination found every solution.

As a caution, an initial trial line with direction \((11,13,17,19,31)\)
gave a smaller solver count of 916. That direction fails the genericity
test at infinity. For \(\sigma=(1,1,-1,1,1)\), its scalar product with
\(\sigma\) is three times its fourth coordinate. Thus it lies in the
span of the four vertices obtained by flipping one sign of \(\sigma\)
away from the fourth position, a proper face of the simplex facet.
A count on such a line cannot supply an upper bound. No assertion about
the allocation of the four missing intersections uses that trial.

To regenerate the successful trial instead of replaying it, set
the environment variable MS to an msolve executable and pass
\(\texttt{--generate}\). The all-rank degree and inertia proofs do
not depend on the line experiment.

The projective degrees here concern the reduced ordinary branch and,
separately, the stated union with ramified coordinate walls. They do
not give a defining equation, quotient discriminant multiplicities,
or the singular stratification of the full group morphism.
