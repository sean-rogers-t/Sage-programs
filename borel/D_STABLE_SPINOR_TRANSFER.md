# Type D spinor lifts, Weyl return and an escape obstruction

## Main conclusions

Use the hypotheses and character \(\Phi\) of the
[stable spinor theorem](D_STABLE_SPINOR_MONODROMY.md). In particular
\(\lambda\) is a nonempty partition of size \(k\) added to one of the
two half-spin highest weights, with the indicated choice of chirality.
The rank bound from that theorem is used for the lower monodromy
inclusions. Most of the local arguments below need much less.

1. **Forgetting the Weyl marking never enlarges the group in that
   theorem**, including the possible spin total. The full group over
   the Lie algebra has the same answer. In odd rank this is immediate
   from the symmetric answer.
2. In even rank the remaining possible total on the simply connected
   torus is a translation in the representation kernel. We give an
   exact square test for any specified input. We also rule out such a
   contribution over every wall with a zero normal coordinate, or with
   every absolute nonzero normal magnitude occurring an even number
   of times.
3. In particular, for **every single row or single column** added to
   either spin weight in the stable range, the total is zero. Thus in
   even rank the full group is
   \[
          \ker(D_0^p\xrightarrow{\sum}D_0)\rtimes S_p,\qquad
          D_0\simeq(\mathbb Z/2)^2 ,
   \]
   on both bases, where \(2p\) is the effective degree. The smaller
   effective group is the corresponding even-pair group in the
   stable theorem.

These are project deductions. For a general twisting partition the
square test decides membership in the two alternatives, but the
arguments here do not give a closed partition formula for that last
total. The main proof and its references supply the character formula
and the nonconical fold generation. See also the
[half-spin parity proof](SPIN_MINUSCULE_MONODROMY.md) and
[rotation formula](GENERAL_ROTATION_FORMULA.md). No priority claim is
intended.

## Centers, endpoint divisors and notation

Write \(t_i\) for the vector coordinates, \(U^2=\prod t_i\) for the
Spin coordinate, and \(z\) for the central element fixing the vector
coordinates and negating \(U\). It acts by minus one in the given
representation. We may use the positive last sign of the highest
weight, since inversion of that coordinate transports all assertions
to the other chirality. In even rank the nontrivial representation
kernel element \(\kappa\) then has all vector coordinates \(-1\) and
\(U=(-1)^k\). Indeed the character of the highest weight on the center
is \(U\prod t_i^{\lambda_i}\). Write \(\tau(t)=z/t\), including its
action on the Spin coordinate. The two commuting involutions
\(\kappa,\tau\) generate \(D_0\). Denote their induced inversion
pairing on \(T_{\rm eff}=T_{\rm Spin}/\langle\kappa\rangle\) by \(J\).
Weyl transport commutes with all these operations.

The two product factors in the character both matter. In particular
\(t_i=\pm1\) need not force a coordinate output to vanish. Nevertheless
**neither divisor contributes a generic critical component**. Each
is irreducible on the Spin torus since the vector weight is primitive
in the Spin lattice. It contains a central point with all coordinates
equal to the indicated sign. At that point the logarithmic Hessian is
a nonzero central scalar times the invertible weight second moment.
Thus its determinant does not vanish identically on either divisor.

In the rest take even rank. Orbit labels in a general Spin fiber form
\(p\) free \(D_0\)-orbits. A permutation commuting with \(D_0\)
acts by permuting these blocks and translating in each. The sum in
\(D_0\) of its translations is independent of the chosen origins.
Equivalently add the translations accumulated by following each block
cycle once through its whole length.

## What an ordered meridian measures

Over a general geometric point of a target divisor take Puiseux branches
of the *effective* inverse on a transverse parameter. Inversion \(J\)
pairs the inertia cycles freely. It reverses nonzero valuation vectors,
and at finite limits a fixed cycle would force an image from the finite
fixed set. Thus following a block cycle once takes an effective point
all the way around its own cycle. The accumulated translation on Spin
is either zero or \(\kappa\). It is zero at an interior limit, by
étaleness of the central isogeny.

Let \(v\) be the effective cocharacter valuation with orders measured
in the normalization parameter of that effective cycle. The lift
translates by \(\kappa\) exactly if \(v\) does not lie in the Spin
cocharacter lattice. This follows either by taking roots of monomials
or by evaluating the cocharacter at the end of a logarithmic circuit.
In that case \(2v\) is an integral Spin cocharacter taking \(-1\)
to \(\kappa\). Thus writing \(b_i=2v_i\) in vector coordinates,
\[
         b_i\ \text{all odd},\qquad \sum_i b_i/2\equiv k\pmod2 .
\]
Conversely these conditions give that translation for the chosen
chirality. In particular all vector coordinates must tend to zero
or infinity. One counts a qualifying cycle **once**, without an
additional ramification multiplier.

Every escaping valuation over an affine target divisor annihilates
its limiting target by the logarithmic residue identity
\(d\Phi=\sum F_i\,d\log t_i\), taking an equivalent target scaling
or lattice basis as needed. Hence its target divisor is a rational
hyperplane through zero, with that valuation as normal up to scaling.
Choose an orientation on the normal line. The total of this meridian
is \(\kappa\) precisely when the number of qualifying effective
cycles in the chosen orientation is odd. This describes the only
possible additional total, since affine meridians and their conjugates
generate.

## No additional total on the Weyl quotient

The following check includes ramification at infinity. Once ordered
totals have been divided out, the total of a Weyl return depends only
on its marking element. It suffices to consider a reflection \(s\)
swapping positions 1 and 2, since all roots are conjugate. Use the
return \(h\) consisting of a half-turn of a transverse parameter at
the generic reflection wall followed by the swap. Work over an
algebraic closure of the wall function field. The return commutes
with \(D_0\) and maps a valuation \(v\) to \(sv\). For an escape
here, \(v\) is parallel to the coroot \(r=e_1-e_2\).

A block cycle cannot accumulate \(\kappa\) alone. Indeed an untouched
vector coordinate has nonzero finite limit on an individual Puiseux
cycle, and the return preserves this limit while \(\kappa\) negates
it. An accumulation of \(\tau\) or \(\kappa\tau\) at an interior
point would require a fixed point of the corresponding inversion
translation, possibly composed with \(s\). The fixed set has dimension
at most one and cannot dominate this wall.

Consider an escaping block cycle accumulating \(\tau\) or \(\kappa\tau\).
At the effective level it is then a single \(J\)-stable cycle on
individual points: continuing once around the block cycle exchanges
the two effective members. It has the following constant label.
Project to \(T_{\rm eff}\) modulo the coroot subtorus. The projected
limit \(q\) exists since all tangential valuations are zero. It is
unchanged by the return since \(s\) acts trivially on the projection.
Hence \(q^2=\bar z\), the projected central element. This is nonidentity:
already on Spin the coroot torus has untouched coordinates one, so
it cannot contain \(z\kappa\). Nor can it contain \(z\), since both
of its moving vector coordinates equal one only at the identity.
The labels \(q\) are therefore constant torsion labels with a
fixed-point-free permutation \(q\mapsto\bar z q\).

Both kinds of accumulated translation cancel separately under that
permutation. Indeed translate the source by \(z\) and negate the target.
The target negation can be implemented on Puiseux solutions over the
generic wall by extending negation of the wall function field to its
algebraic closure over \(\mathbb C\), and negating the transverse
parameter with compatible choices on fractional powers. This commutes
with the half-turn, since its scalar roots of unity are fixed, and
with \(s\). Combined with the source translation it bijects the cycles
at the two labels **on the same generic problem**. It commutes with
both deck operations, so preserves the actual accumulated element.
Alternatively the untouched limits satisfy \(t_j^2=1\) for \(\tau\)
and \(t_j^2=-1\) for \(\kappa\tau\), and the combination preserves
this distinction. The torus coordinates themselves may depend on the
choice of lift, but their squares do not. Thus the return has zero
total. The ordered lower bound already includes all permutations
with allowed total, proving equality of the groups.

Finally the inverse over a regular semisimple Lie target lies in its
centralizer torus, by equivariance. The Lie target comparison is by
pullback of the simultaneous quotient problem along a map with
geometrically integral generic conjugacy orbit, as in the
[exceptional adjoint proof](EXCEPTIONAL_ADJOINT_MONODROMY.md).
This preserves the generic splitting group.

## A residue norm obstruction for arbitrary twisting partitions

Fix a wall with potentially nonzero ordered total. Write \(w\) for
the oriented primitive normal in the effective cocharacter lattice.
Let \(M_0\) be the effective characters perpendicular to \(w\).
Take the prime places \(E\) above the generic wall with valuation
a **positive** multiple of \(w\) and shift \(\kappa\), in the
normalization of the affine target in the effective torus function
field. Let \(N\) be the sum of their residue degrees. This is just
the geometric cycle count of that orientation. For \(\mu\in M_0\)
form a rational function on the wall
\[
             a_\mu=\prod_E \operatorname{Nm}_{E/{\rm wall}}
                               \overline{t^\mu}.
\]
The bar is the nonzero residue. The following homogeneity observation
is useful because the individual residues need **not** be constant.

**Claim.** Each \(a_\mu\) is homogeneous rational on the wall.
Write \(D(\mu)\) for its degree. Then \(D\) is a linear functional
on \(M_0\), invariant under the stabilizer of the oriented normal,
and
\[
                         (-1)^{D(\mu)}=\mu(z)^N.
\]

Choose a basis \(\mu_i\) of \(M_0\), extended by one character taking
value one on \(w\), in additive pairing notation. Use \(Y_i\) for
the corresponding target coefficients on the wall. At any such \(E\),
\(\Phi\) is regular: \(d\Phi\) has at most a logarithmic pole by the
gradient identity, and a pole of the function would give a higher-order
pole in characteristic zero. Restrict the identity to the residue
field. The term from the last character disappears because its target
coefficient vanishes on the wall. More explicitly in logarithmic
differentials along the divisor, its coefficient is divisible by the
uniformizer. Terms from regular differentials proportional to the
ordinary differential of that uniformizer also pull back to zero.
Taking traces and using the logarithmic derivative of the norm gives
\[
        d\sum_E \operatorname{Tr}_{E/{\rm wall}}\overline\Phi
                   =\sum_i Y_i\, d\log a_{\mu_i}.
\]
At any prime divisor of the affine wall the left side has zero residue,
while the right has at most a logarithmic pole with residue the linear
form whose coefficients are the orders of the \(a_{\mu_i}\).
If any coefficient is nonzero, the divisor therefore lies in the
corresponding central hyperplane within the wall and equals it.
Unique factorization now expresses each \(a_\mu\) as a product of
powers of linear forms times a constant. This proves homogeneity.
Multiplicativity and Weyl transport give linearity and invariance.
Finally translating by \(z\) identifies the specified places above
opposite targets, preserving orientation and the shift criterion.
The norm changes by the scalar \(\mu(z)^N\), proving the claim.

Suppose each block of equal absolute normal magnitudes has even size.
If any coordinate vanishes, the shift was already excluded. Otherwise
choose \(\mu\) with entries \(\pm\tfrac12\), balanced in each block
after multiplying by the signs of the normal. This is a Spin character
annihilating \(w\) and detecting \(z\). It is effective since
\(\kappa\) lies in the Spin normal subtorus by the valuation test,
unless the set of places was already empty. Signed permutations
preserving the oriented normal include all permutations of each block
conjugated by the fixed signs of its entries. These belong to the
even signed Weyl group, since the inserted signs come in even total.
Thus the stabilizer average of \(\mu\) is zero. It follows that
\(D(\mu)=0\), and the claim forces \(N\) even. In particular this
rules out **every all-equal-magnitude wall** in even rank, even when
its residue coordinates vary.

## Row and column twists

Suppose an oriented wall contributes oddly. Choose a general real
point of it and a real transverse direction, possible by the rational
wall description. Complex conjugation preserves the effective cycle
set of that orientation and shift. At least one qualifying cycle is
therefore fixed as a set. Lift to Spin to use the vector coordinates.
The shift \(\kappa\) means that this effective cycle has a single
lifted inertia cycle. Thus for coordinates \(x_i=t_i+t_i^{-1}\)
of equal pole order, their limiting ratios are real: they have
single-valued leading ratios on the cycle, preserved by conjugation.
The possible simultaneous sign of the lift cancels in those ratios.

Every vector coordinate must diverge or vanish. Invert an arbitrary
subset of vector positions to arrange that all \(t_i\) have poles.
For an odd number of inversions use the other chirality. Put
\[
 P=P_+,\qquad p=\pm P_-/P,\qquad A=1+p,\qquad B=1-p ,
\]
with the sign corresponding to that chirality. Thus \(|P|\to\infty\)
and \(p\to\pm1\). In either family write
\[
        \Phi/P=G=A L_k-B L_{k-1}.
\]
For a single row \(L_j\) is the coefficient of \(z^j\) in
\(\prod(1-x_i z+z^2)^{-1}\). For a single column it is the
coefficient in \(\prod(1+x_i z+z^2)\). Indeed the type B tensor
character is \(L_k+L_{k-1}\) by the symmetric traceless or exterior
vector character identity. Taking the other parity in the spin
formula gives \(L_k-L_{k-1}\).

Bounded output gives \(G=O(1/P)\) by regularity of the potential.
On differentiating, let \(\partial_i^*G\) differentiate only the
polynomials \(L_j\), holding \(A,B\) fixed. The ordinary gradient
equations read
\[
 (x_i^2-4)\partial_i^*G - B L_k + A L_{k-1}
                  + x_i G/2=O(x_i/P).                         \tag{1}
\]
Indeed multiply the \(i\)-th logarithmic output by \(y_i/P\), where
\(y_i=t_i-t_i^{-1}\). This uses the derivatives of **both** product
factors.

### One row

Choose the largest pole scale \(R\) from the \(x_i\). Write \(X\)
for the limiting nonzero real alphabet \(x_i/R\) in the largest block.
In this paragraph \(h_j\) denotes the ordinary complete homogeneous
polynomial. The top terms of \(L_j/R^j\) tend to \(h_j(X)\).
If \(|AR|\to\infty\), apply (1) in the largest positions and divide
by \(A R^{k+1}\). This forces all partials of \(h_k\) there to vanish,
impossible by the complete homogeneous argument in the
[face note](FACE_NONDEGENERACY_CLASSIFICATION.md).
Thus \(A\to0,\ B\to2\) and \(a=\lim AR/B\) is finite, by Puiseux
orders. Dividing the value equation gives
\[
                          a h_k(X)=h_{k-1}(X).
\]
These two adjacent coefficients cannot both vanish. The even one is
positive, being the corresponding moment divided by its factorial for
a real linear combination of independent standard exponential variables.
Hence \(h_k(X)\ne0\).

A slower divergent position would leave the term \(-B L_k\) in (1)
of exact order \(R^k\) while all others are \(o(|R|^k)\).
Indeed \(\partial_i^*G=O(|R|^{k-2})\), also at \(k=1\).
Thus every position is on the same pole scale. The residue norm
obstruction now contradicts odd total.

### One column

Choose \(R\) of the **\(k\)-th largest** pole order. Let \(J\)
be the positions of strictly larger order, \(h=|J|<k\), \(D_J=\prod_{i\in J}x_i\)
and \(j=k-h\). Let \(X\) be the alphabet of nonzero real limiting
ratios on the \(R\) scale. Then
\[
        \frac{L_k}{D_J R^j}\longrightarrow e_j(X),\qquad
        \frac{L_{k-1}}{D_J R^{j-1}}\longrightarrow e_{j-1}(X),
\]
where \(e_j\) is elementary. These limits follow by selecting every
larger position and then single terms of the indicated scale. Quadratic
terms contribute strictly lower order. For derivatives in the scale
block the same limits hold after dropping one power of \(R\) and
taking the corresponding partial. For lower positions these derivative
estimates are still upper bounds. When \(j=1\), differentiating
\(L_{k-1}\) outside \(J\) even loses a factor from a larger position,
giving the required \(O(|D_J/R|)\).

Again \(|AR|\to\infty\) would force all derivatives of \(e_j\)
at \(X\) to vanish, impossible for \(1\le j\le |X|\).
Thus \(B\to2\) and \(a=\lim AR/B\) satisfies
\[
                         a e_j=e_{j-1}.
\]
The coefficients are consecutive in the real-rooted product
\(\prod_{x\in X}(1+x z)\) with nonzero constant term. They cannot
vanish together, by interlacing (a repeated zero of a derivative
at the origin would require an original zero). Hence \(e_j\ne0\).
As in the row proof, a slower divergent position in (1) leaves
\(-B L_k\) uncanceled. Thus no position is slower and \(j<|X|\)
since \(k<n\).

Writing \(e_b^{(i)}\) for omission of a specified scale letter, the
scale-block gradient equations, divided by \(B D_J R^j\), give
\[
 X_i^2(a e_{j-1}^{(i)}-e_{j-2}^{(i)})=e_j,\qquad
                  (1+aX_i)e_j^{(i)}=0,
\]
the second equality by \(a e_j=e_{j-1}\) (negative subscripts give
zero). The \(e_j^{(i)}\) cannot all vanish since their sum is
\((|X|-j)e_j\ne0\). Thus \(a\ne0\), and the nonzero ones occur only
at \(X_i=-1/a\). Consequently
\[
               (j+1)e_{j+1}=\sum_i X_i e_j^{(i)}
                     =-(|X|-j)e_j/a\ne0.                    \tag{2}
\]

If \(J\) is nonempty, take \(i\in J\). With \(L_b^{(i)}\) the same
coefficient omitting position \(i\), the identity
\[
        x_i\partial_i L_b=L_b-L_b^{(i)}-L_{b-2}^{(i)}
\]
allows cancellation of the large term via \(G=O(1/P)\).
Divide (1) by \(B D_J R^j\). In the term
\(x_i(x_i\partial_i^*G)\), the \(x_i G\) part tends to zero after
division since \(x_i\) is among the factors of \(D_J\).
For the omitted-position terms use the same highest-scale estimates
with one fewer larger position. Thus
\[
 \frac{x_i L_k^{(i)}}{D_J R^{j+1}}\to e_{j+1},\qquad
 \frac{x_i L_{k-1}^{(i)}}{D_J R^j}\to e_j,
\]
and the subscript-lowered terms are negligible. The correction
\(-4\partial_i^*G\) is also negligible since it replaces
\(x_i^2\) by a constant. In all, the surviving equation is
\(-a e_{j+1}+e_j-e_j=0\), contradicting (2). Therefore \(J\) is
empty. Every position has the same pole magnitude, again excluded
by the residue norm argument. This finishes both families.

## Exact decision in a remaining shape

There is a direct field test independent of enumerating escape walls.
Let \(K=\mathbb C(F_1,\ldots,F_n)\) and \(L=\mathbb C(T_{\rm Spin})^{D_0}\).
Then the additional total occurs exactly when
\[
              \operatorname{Nm}_{L/K}\big((t_1+t_1^{-1})^2\big)
\]
is **not a square** in \(K\). In fact \(x_1=t_1+t_1^{-1}\) is
fixed by \(\tau\) and negated by \(\kappa\). Choose an origin per
block. The product of its values at those origins is a square root
of the displayed norm. Its sign changes precisely by the accumulated
kernel translation, and independence from all deck label permutations
is automatic for the product. It lies in the base field exactly
when the total is always zero. Either choice of chirality may be
used with its corresponding kernel.

To compute the test, take the generic inverse algebra on Spin from
the actual Laurent equations. The determinant of multiplication by
\(x_1^2\) equals the **fourth power** of the displayed norm, so one
must retain the intermediate norm. For example the characteristic
polynomial of this multiplication is the fourth power of a monic
polynomial. Recover the monic root and take its constant term up to
sign. Square testing then amounts to parity of irreducible exponents
in numerator and denominator over characteristic zero. The equations
can be taken over the rationals, and rational constants do not matter
over \(\mathbb C\). This is an exact finite prescription rather than
a small matrix bound.

## Independent audit of the moment proof and local checks

I found no gap in the [stable D proof](D_STABLE_SPINOR_MONODROMY.md).
Here are the pressure points for that argument.

* The sign equation \(P_+P_-=\prod y_i\) is genuinely needed for
  reconstructing the Spin point. With it imposed, fixing the two
  nonzero endpoint values of the coordinate polynomial fixes the
  desired local signs after a choice of lift on the étale chart.
  Differentials of those two constraints contribute the independent
  simple fractions with poles at \(2,-2\). Alongside the moment rows
  they have full rank by interpolation on the distinct \(x_i\).
* Stationarity of the rational sum involving \(A^2/T\) against these
  extra constraints initially allows endpoint fractions in its derivative.
  Clearing \((X^2-4)T^2\) really fits the degree bound \(3d+5<n\).
  The logarithmic residues of a rational derivative are zero, so the
  extra simple fractions vanish. This argument holds even where the
  leading coefficient drops. That coefficient's two parts have no
  common divisor, since their nonconstant top Schur parts are irreducible
  and their next layers change relative sign. For hooks both parts
  are nonzero constants up to the scalar factors. Thus the leading
  drop is simple on any relevant divisor. A transverse velocity would
  make \(A\) full degree there, impossible by stationarity.
* The normalized vertical kernel comparison works at persistent
  multiple roots, including either endpoint where the indicial
  multiplier is \(r(2j-1)\ne0\). One may choose a pole locally
  after restricting to the generic multiplicity stratum. Jet variation
  still works with both endpoint **values fixed**, even when one of
  the required logarithmic derivative jets is there. At such an endpoint
  the velocity singles out a log-product coordinate, so its Hessian
  annihilation would force a scalar character and all its derivatives
  to vanish together along a hypersurface. That contradicts reduced
  irreducibility. Elsewhere the integral curve keeping the gradient
  fixed would have nonzero velocity in the first moment and in the
  first log product. A nonzero polynomial of exact degree \(k\)
  times the resulting nonconstant exponential cannot be constant.
* On general slices, the two independent log-product variations of
  the gradient follow from symmetry of its Hessian on the analytic
  constant-rank locus. In particular there is no assumption that the
  Hessian is invertible. The directions \(1,X\) of polynomial variation
  distinguish critical values by differentiating the equality of their
  two nonzero rational values. The perturbation preserving jets has
  degree \(2d+6<n-d\), so every sample genuinely moves in its own
  fixed-parameter fiber, including at the stated rank bound.
  The pole at infinity of the sample's first coordinate has order
  \(2d\ge2\), distinct from both simple endpoint poles even at \(d=1\).
  Keeping the sign equation in the final recovery then leaves exactly
  the stated deck operations.

Run the [independent checker](tools/audit_d_spinor_transfer.py)
from this directory with assertions enabled.

~~~sh
sage -python tools/audit_d_spinor_transfer.py
~~~

It compares all gradient coordinates of the product identities over
the rationals with direct Weyl weight sums in 20 small-rank cases,
using both chiralities. It also verifies elementary identities in
the column argument and the balanced spin-character construction
for 34,944 signed normals in ranks four, six and eight. These tests
are independent of the moment proof. They are finite controls on
the algebra and lattice conventions, and imply no extension of the
stable monodromy bound by themselves.
