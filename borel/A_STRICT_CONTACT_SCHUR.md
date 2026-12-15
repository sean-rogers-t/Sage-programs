# Codimension two on the Schur torus

We prove a restriction on the limiting source directions
in the [real primary comparison](A_STRICT_PARITY.md).
Its use is geometric. It does not replace the asymptotic
conclusion of the [finite-exception theorem](FINITE_EXCEPTION_MONODROMY.md).

These are project deductions. For background see
[Ferme, *Singular loci of Schur hypersurfaces*](https://digicoll.lib.berkeley.edu/record/140273/files/2018Spring_Ferme_Elizabeth.pdf)
and [Esterov, Statnik and Voorhaar on sparse resultants and
Vandermonde matrices](https://arxiv.org/abs/2301.07001).
We give the torus arguments directly, without a claim of
priority. Coordinate boundary components are not covered.

## Primitive alternants

Let \(0=M_1<\cdots<M_l\) be integers with gcd one.
On \((\mathbb C^*)^l\) consider
\[
        S(x)=\frac{\det(x_j^{M_i})}
                      {\prod_{i<j}(x_j-x_i)}
\]
with regular extension across coincident letters.

**Claim.** The locus \(S=0,\ dS=0\) has codimension at least
three. A constant polynomial is allowed.

For \(l=2\) it is constant. For \(l\ge3\) write
\(C(t)=(t^{M_i})_i\) and let \(f(t)=\sum_i c_i t^{M_i}\)
with \(c\) projective of dimension \(l-1\). The curve
\([C(t)]\) is injective on \(\mathbb C^*\) by gcd one, and
nondegenerate. Its first three jets at a nonzero point are
independent by the Vandermonde determinant on any three
exponents, using the logarithmic derivative.

We use two facts about this linear system.

* The locus of forms with two distinct multiple roots in
  the torus or a root of order at least three there has
  dimension at most \(l-3\). Indeed the incidence of a
  specified double root, with the root allowed to vary,
  is irreducible of dimension \(l-2\) by the first two jets.
  The fibers over \(f\) are finite. A triple root costs one
  further condition. At a general form of the double-root
  divisor, every double root gives its conormal \([C(t)]\)
  by differentiating the two root equations. The projection
  has full differential rank there since the second derivative
  is nonzero. The conormal is unique at a smooth point, so
  injectivity precludes two such roots. The general
  double-root form has nonzero end coefficients, as one can
  already arrange this with the first, last and any intermediate
  exponent using the independent pairs of first jets.
* The monodromy of the \(M_l\) nonzero roots of a general
  form is the full symmetric group. The incidence of two
  ordered distinct nonzero roots is irreducible by independence
  of their evaluations. Thus the action is doubly transitive.
  At a general double-root point a small meridian exchanges
  exactly two roots by the nonzero second derivative and a
  transverse coefficient variation. This proves the assertion.

First consider distinct \(x_j\). The incidence of an ordered
selection of \(l\) distinct torus roots of \(f\) has dimension
at most \(l-1\), since the fibers over \(f\) are finite. If
\(M_l<l\) the incidence is empty. Otherwise over the open of
simple nonzero roots it is irreducible by the monodromy just
proved. The general selected columns span a hyperplane. In
fact the full collection of \(M_l\) roots does so, as any other
form vanishing on all of them is proportional to \(f\) by
its degree. One can therefore select \(l-1\) independent
columns and add another. It follows that the incidence with
rank at most \(l-2\) has dimension at most \(l-2\), including
over the complement of that open. Its fibers over the
letter tuple have dimension at least one by the family of
annihilating hyperplanes. Thus those tuples have dimension
at most \(l-3\).

In rank \(l-1\), differentiating the determinant gives, up
to a common nonzero scalar, the entries \(u_j f'(x_j)\),
where \(u\) is the unique column dependence up to scale.
This dependence uses at least two entries. Singularity
requires at least two distinct multiple roots, giving
dimension at most \(l-3\) by the first fact and finiteness
over \(f\).

Now suppose exactly two letters coincide and the others
are distinct from one another and from them. The numerator
after dividing by the vanishing difference has, up to a
unit, the columns \(C(x), C'(x)\) and one ordinary column
per remaining letter. Incidence with annihilating \(f\)
has dimension at most \(l-2\), since \(f\) has a double
root. In rank at most \(l-2\) the positive-dimensional
fiber over the letter tuple gives the desired bound.
In rank \(l-1\), if \(f\) had just one double root and the
others simple, the dependence coefficients on the other
letters would have to vanish by differentiating in those
letters. But the first two columns are independent, a
contradiction. Hence a triple or two distinct multiple
roots are needed, giving the bound as before.

Finally equality patterns with at least two independent
coincidences already have dimension at most \(l-2\).
The polynomial is not identically zero on any such pattern,
since at all letters one its value is nonzero by the confluent
Vandermonde formula. This completes the proof.

## Real codimension-two singular points for a general face

After removing monomial factors, a proper type A face
character is a product of independent block alternant
quotients. In a block let \(d\) be the gcd of the shifted
exponent differences. After shifting the smallest exponent
to zero, its quotient factors as
\[
   S(x_1^d,\ldots,x_l^d)\,
          \prod_{i<j}\frac{x_j^d-x_i^d}{x_j-x_i},
                                                        \tag{1}
\]
with primitive \(S\) as above. A one-letter block is a
unit. Scaling all letters and taking finite torus covers
do not affect the local assertions.

At a general real point of any codimension-two component
of the singular locus with Zariski-dense real points, there
are precisely two smooth factors meeting transversely.
Here letters need only have real ratios. Indeed the primitive
part in (1) has singular locus of codimension at least three
by the étale power map. The real linear factors can only
occur for even \(d\), and are the pair equations \(x_i+x_j=0\).
Three distinct such equations have codimension at least three
on the torus if consistent. A triangle is inconsistent, and
three edges not forming a triangle give a forest with
independent equations. Two such factors are transverse.
On real letters for an even \(d\) the primitive factor
never vanishes, since all powered letters are positive
and the Schur coefficients nonnegative. Factors in separate
blocks have independent coordinates. These checks exhaust
codimension two, since a third independent block condition
raises the codimension.

At the indicated intersections the log Hessian \(H\) of
the face character is a nonzero multiple of
\(l_1l_2^t+l_2l_1^t\) with independent gradients of the two
factors. Its kernel is the simultaneous annihilator of the
two gradients. If either factor is linear in (1), then one
gradient is proportional to a root. Thus a general marked
normal \(v\in\mathbb P(\lambda^\perp)\) cannot be in this
kernel, since no root is parallel to the regular weight
in rank at least three. If both smooth factors are from
different blocks, the [two simple blocks
argument](A_STRICT_PARITY_MULTIPLICITY.md) rules out this
contact too. In detail its real angular curvature calculation
implies \(\lambda\in\operatorname{im}H\) when \(H\) has
rank two. Thus each of \(l_1,l_2\) is proportional to the
corresponding fixed block restriction of \(\lambda\), both
nonzero by regularity. They impose an extra fixed linear
condition on \(v\), impossible for general \(v\).

## Consequence for the rank of the limiting source

In the primary comparison write \(r=n-1\),
\(s=\epsilon^{-w}(u(z)+o(1))\) with \(r-2\) angular
parameters \(z\), and suppose there is a real family of
higher-height competitors. Consider the leading source map
\[
               (\tau,z)\longmapsto \tau^{-w}u(z)
\]
on a finite cover clearing rational powers. Its image has
dimension **at most \(r-3\)**. Indeed the image is in the
singular locus of the exposed face, since the latter is
preserved by the exposing one-parameter group. The Hessian
kernel condition \(Hv=0\) also persists under this scaling.
If the image closure had codimension two it would fill a
component with Zariski-dense real points, just excluded.
All arguments can be made on the complexified parameter
variety of a real angular patch.

There is an additional improvement if \(\lambda\cdot w\ne0\).
The angular logarithmic velocities of \(u(z)\) lie in
\(\lambda^\perp\) by the scalar identity in the cited
two-block argument. Thus without \(\tau\) the rank is
at most \(r-4\) in this case. If \(\lambda\cdot w=0\),
the same angular rank bound holds whenever \(w\) is outside
their span. These are bounds on the velocities at order
zero. They do not identify all later velocity orders.
