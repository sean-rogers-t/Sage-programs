# Audit of the stable signed-partition geometry

I find the vertical exclusion and horizontal fold recovery in the
[general signed theorem](SIGNED_STABLE_SCHUR_MONODROMY.md) valid in the
stated range \(n\ge4d+1\), \(d=\lambda_1+\ell(\lambda)-1\).
This note checks the main possible degeneracies, gives a second proof
of the horizontal critical-value assertion, and records a small
interpolation issue and its repair in the earlier lower-rank hook
argument. It also checks the special
[one-interior-box proof](SIGNED_ONE_INTERIOR_BOX.md). This is internal
work. The result here concerns the geometric steps used in identifying
monodromy. It does not compute the remaining total of the odd D spin
lift in arbitrary shape.

Throughout \(c_j=\sum x_i^j/j\), \(x_i=t_i+t_i^{-1}\),
\(y_i=t_i-t_i^{-1}\), \(Q(X)=\sum_j\chi_{c_j}X^{j-1}\),
\(T=XQ+(X^2-4)Q'\), \(Y=(X^2-4)Q^2\),
\(u=(1,X,\ldots,X^{d-1})^t\), and \(S\) is the moment Hessian.

## Character and irreducibility checks

The appropriate primary reference is the **corrected** proof of
connected skew irreducibility, Barekat, Reiner and van Willigenburg,
[Advances in Mathematics 220 (2009), 1655–1656, Theorem 1](https://doi.org/10.1016/j.aim.2008.10.010)
([journal text](https://personal.math.ubc.ca/~steph/papers/HDL2corrADV.pdf)).
It corrects the earlier argument for Corollary 6.3 of “Coincidences
among skew Schur functions.” The stated coefficient ring is the
integral polynomial ring in complete symmetric generators.
To pass to \(\mathbb C\), their proof also supplies degree exactly
one in the largest complete generator. Over the algebraic numbers
there is therefore just one irreducible factor involving it. Normalize
one coefficient of this factor. Every Galois conjugate must be identical,
so any nontrivial factorization would descend, contrary to rational
irreducibility. A complex factorization would give one over algebraic
numbers by the finite coefficient equations. Triangular rational
conversion to power sums preserves the conclusion.

For a nonhook, \(\lambda/(1)\) is connected. Its polynomial is the top
weighted term of each \(Q(\pm2)\), by differentiation in \(c_1\).
For the leading coefficient \(q=\chi_{c_d}\) the top weighted term is
the straight Schur function of the nonempty inner partition up to sign.
Both assertions suffice for absolute irreducibility by taking highest
weighted parts. This distinction matters at the endpoints. For hooks
the removed-box skew diagram can disconnect, and one should use the
separate hook proof.

The stable inverse restriction operator is triangular and consists of
constant-coefficient differential operators in the power sums, including
the identity. It commutes with differentiation there. The size bound
on individual diagrams in its expansion is harmless even when
\(|\lambda|>n\), since shapes are contained in the original partition
and the stable length hypotheses hold. The change from vector power
sums to moments is triangular with only lower terms of the same parity
of index, plus constants. These facts justify the moment cutoff and
staircase test. In particular no even rim hook exists on a staircase.
If a diagram is not a staircase, a removable domino exists, and the
different remaining shapes rule out cancellation. Its derivative gives
the first potentially nonzero difference of the two endpoint
polynomials, in weight \(k-2\), and is genuinely nonzero.

For \((a,2,1^b)\), the inner partition has one box and \(q\) is
exactly a signed \(c_1+e\), where the sign multiplies the entire
quantity and \(e\) records the extra vector eigenvalue in B. Symmetry
of mixed derivatives then gives the constant variation in \(c_d\).
The special case \((3,2,1)\) is a staircase, so the above general
argument verifies the evenness used there without its hook-recursion
calculation.

## Vertical exclusion under adversarial specializations

At a general point of a nonconical branch the inverse is finite locally,
using the residue exclusion of divisorial escape. Restriction to a
contributing critical divisor is generically separable of rank \(n-1\).
Thus the kernel is a transverse line even before proving simple
ramification. This is the reason one can normalize its derivative
of a moment hypersurface equation. A component over a proper moment
locus must fill the local fibers above a hypersurface, by dimension
and smoothness of the projection on distinct \(x_i\) away from
the two covering endpoints.

* **Singular moment Hessian.** On a general fixed-moment slice the
  diagonal \(D=\operatorname{diag}(T(x_i))\) is invertible since
  the coordinate polynomial \(f=\prod(X-x_i)\) has free lower
  coefficients. For \(V_{ij}=y_i x_i^{j-1}\), write \(a=S V^t v\)
  at a logarithmic kernel vector \(v\). Then \(v=-D^{-1}Va\).
  Differentiating the quadratic form at its kernel along the slice
  gives \(-a^t\,\delta(V^tD^{-1}V)\,a=0\) directly. No inverse of
  \(S\) was used. With \(A=-u^t a\) this gives stationarity of the
  sum of \((X^2-4)A^2/T\) holding \(A\) fixed. Its derivative agrees
  at every \(x_i\) with a polynomial of degree at most \(d-1\).
  After clearing \(T^2\), degree at most \(3d-1\) proves identical
  equality. Thus the summand itself is a polynomial of degree at most
  \(d\).
* **Drop of leading degree.** A divisor where \(q=0\) has generic
  order one by the character test. Hence \(\dot q\ne0\) along the
  transverse line, forcing \(\deg A=d-1\). If \(\deg T<d\), the
  stationarity degree bound is impossible. This leaves full degree.
* **Repeated or endpoint roots of \(T\).** At fixed moments the
  normalized difference \(B\) of two choices of \(A\) comes from a
  tangential variation on the hypersurface. On a local labeling of
  roots with fixed multiplicities, \(XB+(X^2-4)B'\) must vanish to
  order at least \(m-1\) at a nonendpoint of multiplicity \(m\).
  Stationarity forces \(B\) itself to vanish there. Thus its order is
  at least \(m\). At an endpoint \(r\) the root is fixed and order
  at least \(m\) is required of the variation. The multiplier of a
  term of order \(j\) is \(r(1+2j)\), never zero. Hence \(T\mid B\),
  forcing \(B=0\). The **normalized** kernel polynomial is therefore
  constant along the slice.
* **A finite pole that survives in \((X^2-4)A/T\).** Vary the free
  coefficients of \(f\) through the highest required logarithmic
  derivative jet at that pole only. Each pole of order \(j\) costs
  \(j+1\) coefficients if fixing the value as well. The sum is at
  most \(2d\). Polynomial parts of the entries of
  \(u(X)(X^2-4)A/T\) have degree at most \(d\), with fixed sums.
  Thus the residue computation changes the moment velocity by a
  nonzero multiple of the evaluation vector \(u(r)\). It must be
  tangent to the hypersurface and killed by \(S\), by the normalization
  and the constancy just proved. Choose the pole on a local smooth
  root labeling over a general open of that hypersurface. Integrating
  \(u(r)\) keeps all coefficients of \(Q\) constant, hence \(T\)
  constant, hence the labeled \(r\) constant. The resulting line would
  have constant moment gradient. This is impossible because the sole
  ordinary term of degree \(k\) is a nonzero multiple of \(c_1^k\)
  and the velocity has first entry one. The reasoning works even for
  a repeated pole and requires constancy only on a line germ.
* **Endpoint residues canceled by \(X^2-4\).** One endpoint \(r\)
  gives an affine velocity proportional to \(X+r\), and the comparison
  of leading coefficients requires \(d q+E_r q=0\), with
  \(E_r\) induced by that velocity of unit scale. The left side has
  weight \(k-d\) and nonzero top term, while the hypersurface must be
  the irreducible \(Q(r)=0\) of weight \(k-1\). If both endpoints
  occur, their polynomials must agree by equal top terms. The staircase
  test gives \(Q,A\) even and \(T\) odd. The two residues of \(A/T\)
  are then equal, giving the same contradiction with pure Euler
  velocity.

This rules out vertical **contributors to a nonconical branch**.
Contraction or conical ramification need not be ruled out for that
claim. For a one-box interior the endpoint argument in the earlier
proof is also valid directly, since each endpoint equation is affine
with a constant nonzero coefficient of \(c_d\), leaving \(c_1\) free.

## Independent route through the horizontal critical values

The generic-image tangent argument in the main proof works. On a
regular fiber of the moment gradient over a smooth general image
point, \(\operatorname{im} S\) is the same tangent space throughout.
By symmetry the kernel is fixed, so the local fiber is open in
an affine space. The \(c_1^k\) term forbids any kernel direction
with nonzero first entry. Thus a constant variation of \(Q\) is
available, giving a convenient local pencil.

Here is a different proof for nonhooks which need not build this pencil.
It tests the coincidence step against arbitrary other coefficient
dependencies.

1. Give \(X\) weight one. The top of the full polynomial \(Q(c,X)\)
   specializes at \(X=0\) to the irreducible skew function above of
   the same weight \(k-1\). If it factored, both positive-weight
   homogeneous factors would have to survive specialization. Thus
   \(Q\) itself is irreducible and generically squarefree in \(X\).
   It avoids the endpoints generally and is coprime to \(T\)
   by differentiation.
2. At general moments there cannot be a root \(r\) of \(T\) with
   \(S u(r)=0\). Otherwise integrate that vector field as above,
   using a local labeled root, to get the forbidden affine restriction.
   Nor can \(T\) have a generically repeated root. Differentiating
   its root identity would put
   \[
                   (r^2-4)u'(r)+r u(r)
   \]
   in \(\ker S\). Integration again keeps \(Q,T,r\) constant. The
   first velocity coordinate \(r\) forces \(r=0\). But
   \(T'(0)=Q(0)-4Q''(0)\) has the nonzero top term of \(Q(0)\),
   ruling out a repeated zero there.
3. If distinct labeled roots \(r,s\) have equal \(Y\)-values
   generically, differentiate this equality. Root movements drop
   out by \(Y'=2QT\). Dividing by the common nonzero value shows
   \[
                     u(r)/Q(r)-u(s)/Q(s)\in\ker S .
   \]
   Integration keeps \(Q\) and both labeled roots constant. Again
   the first entry must vanish, giving equal \(Q\)-values and
   \(s=-r\). This time the constant direction changes **only even
   moments**, and changes \(c_2\) nontrivially.
4. Let \(\nu\) be the 2-core of the partition, and put
   \(D_2=(k-|\nu|)/2\). The highest **ordinary degree in all even
   moments together** of \(\chi\) equals \(D_2\). Its whole term
   in that degree is
   \[
                        \mathrm{const}\ c_2^{D_2}\chi_\nu,
                        \qquad\mathrm{const}\ne0.
   \]
   Indeed removing an even rim hook preserves the 2-core. In the
   two-runner description it slides a bead by an even number of
   positions on the same runner. Thus any sequence of \(D_2\)
   even removals must consist entirely of dominoes, and no longer
   sequence is possible. All full domino sequences have the same
   height sign since the parity of the number of vertical dominoes
   is the parity of the number of removed boxes in even rows. At
   least one sequence reaches the packed runners, so the coefficient
   survives. Apply Murnaghan–Nakayama, then commute differentiation
   with inverse restriction. Finally the triangular substitutions
   for even vector power sums involve only even moments and constants,
   and that for \(p_2/2\) is \(c_2\) plus a constant. The core is a
   staircase and depends only on odd moments.
5. If \(D_2\ge2\) this term forbids affine restriction in the indicated
   direction at a general starting point. If \(D_2=1\) the core is
   nonempty for a nonhook, and \(\partial_{c_1}\chi_\nu\ne0\)
   generally by its top ordinary term. Thus the first entry of the
   gradient cannot stay constant either. It follows that the only
   potential repeated critical values are opposite-root values for
   a staircase, where the whole polynomial family \(Q\) is even.

The usual derivative and raising/lowering identities used here are
standard symmetric-function inputs. The main pencil argument avoids
even this use of 2-cores.

## Fold and sample checks

Over general moments the residues at simple roots of \(T\) give
independent ratio variables by Hermite interpolation. After restricting
the moment Hessian to its actual image, the vectors in the rank-one
terms are all nonzero by the preceding test and span by Vandermonde.
Each can be completed to a basis, so its corresponding variable
occurs in a top monomial of the small determinant. Affinity in each
variable then proves squarefreeness, with no lost factors on clearing
the denominators \(f(r)\). In detail, the product of the denominators
changes the monomial of a basis to the product of its selected \(f'(r)\)
and the complementary \(f(r)\). Thus every alleged component \(f(r)=0\)
is excluded individually. This supplies ordinary folds using separability
on a contributing divisor. No invertibility of the full moment Hessian
was assumed.

The variation \(f+\tau T^2\) here preserves the prescribed moments
and jets since \(2d<n-d\). It preserves the projective kernel by the
small determinant description and moves every individual sample root.
Distinct normal curves would force transcendence degree at most
\(4d-1\), contradicting the \(n-1\) dimensional branch. On each curve
choose any \(T\)-root off \(A=0\), possible by degree. The second
coordinate \(A/(TQ)\) has a simple pole there, so it is unramified
over the normalized image point. Every other point over it would
likewise be a simple pole and another root of \(T\) with the same
nonzero finite first coordinate. At most the opposite one survives.
A degree-two identification would give a Möbius deck involution fixing
infinity and preserving \(\{2,-2\}\) by the first coordinate's odd
zeros. But negation would reverse the nonzero odd second coordinate
in precisely that staircase case. This establishes birationality
even if \(A\) and \(T\) share other roots. No individual sample lies
over its own exceptional parametrization locus by the free variation.
Matching the two curves now leaves only the usual simultaneous signs.
In B the coefficient \(q\) for a nonhook has consecutive nonzero
weighted layers. Indeed the extra vector eigenvalue contributes the
first derivative of the inner Schur character in \(c_1\) to the layer
just below the top. This excludes equality of squares under simultaneous
negation.

These checks also cover the horizontal part of the one-interior-box
argument. The stable theorem's remaining step uses the separate
[conical inertia theorem](CONICAL_INERTIA_THEOREM.md). In particular
a full symmetric group on the effective points does not predict a
full wreath product on the lifts.

## Equality in the smaller hook rank bound

In the [genuine hook proof](SIGNED_HOOK_MONODROMY.md), let \(k\)
be size and \(l\) the larger arm or leg. The finite lower-coefficient
map follows from factoring the two prescribed-degree polynomials and
recovering the moments from the longer factor. The vertical divisibility
test works even when their coefficient map ramifies. After the
stationarity bound there are at most \(l-1\) distinct nonendpoint roots
of \(T\). If any remain, the fixed zero next coefficient gives the
extra linear relation needed for codimension two. With none remaining
and \(l=1\) the endpoint sum cannot vanish in odd degree three.
The horizontal incidence dimension argument on coprime kernels uses
independent jets and the stated Vandermonde rank. Fixing a sample root
at a root of \(T\) forces at least one common zero or a kernel supported
on the pinned positions, both already counted. In the surviving locus
the generic kernel numerator thus misses all roots of \(T\) and is
general over the fixed moments.

There is one interpolation subtlety at \(n-l=2k\). The naive variation
\(f+\tau T^2\) need not preserve the last of the \(l\) prescribed
coefficients there. This does **not** affect the general signed proof
above. Here is a repair retaining the smaller hook bound.

At fixed general moments and projective kernel numerator, the
\(k\) ratios \(h_r=f'(r)/f(r)\), indexed by distinct roots of \(T\),
are subject to \(l\) independent affine linear equations. All compatible
ratios are free on a dense open by exactly the Hermite interpolation
used for the incidence dimension. Thus their dimension is
\(k-l\ge2\). For each root \(r\) use the polynomial
\[
 g_r(X)=
 \left(1+\left(h_r-2\sum_{s\ne r}\frac1{r-s}\right)(X-r)\right)
            \prod_{s\ne r}(X-s)^2.
\]
It has degree at most \(2k-1\). Perturbing \(f\) by any sufficiently
small multiple preserves the moments and all the ratios, and therefore
the kernel numerator. A common zero \(x\) outside the roots of \(T\)
would force
\[
            h_r=2\sum_{s\ne r}\frac1{r-s}-\frac1{x-r}
\]
for every \(r\). This is a locus of dimension at most one. It cannot
fill any of the allowed affine ratio families. Consequently at a
general point some perturbation moves each given sample root. This
supplies the needed transcendence even at equality.

## Independent exact tests

Run the [Weyl checker](tools/audit_signed_partition_geometry.py) from
this directory with assertions enabled.

~~~sh
sage -python tools/audit_signed_partition_geometry.py
~~~

For each of B, C and D it takes **all 83 nonhook partitions of sizes
4 through 10** and rank \(4k+1\). It works over \(\mathbb F_{1000003}\).
It computes the character directly as a determinant of Weyl columns,
using the reciprocal-variable recurrences as in the
[alternant hook audit](SIGNED_HOOK_AUDIT.md). Reduction modulo the
monic coordinate polynomial expresses these columns in the basis of
the denominator. Only the exchanged highest rows of the determinant
are needed. Newton identities reconstruct precisely their required
coefficients from the moments. This route bypasses stable restriction.

The checks verify the cutoff and the actual signed inner-character
derivative, the staircase endpoint test, the degree and top derivative
in even moments, and the obstruction from the extra B eigenvalue.
At selected moment tuples the checker verifies simplicity, absence
of stationary critical roots and the predicted collision count by
a resultant in the critical-value variable. All 249 tests passed.
A preliminary assertion used stepped slicing on a Sage exponent
tuple, which on the tested version ignored the stride. Converting
to an ordinary tuple before selecting the even positions fixed the
test, without changing a character formula. These computations are
finite checks only. The arguments above are in characteristic zero.
