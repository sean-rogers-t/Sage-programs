# When do two E6 inverse problems become the same after changing the target?

**Two comparison theorems.** Take nonzero irreducible highest
weights of the simply connected complex group of type E6.
Use the trace normalization, the effective torus and the notion
of a packet from the [classification](E6_ALL_CLASSIFICATION.md).
The following are additional project deductions. On a common
target we compare **splitting fields on packets**, or equivalently
the two actions of the same fundamental group, up to relabelling.
In particular the question includes an unspecified birational
change of inverse coordinates. It differs from comparing the
abstract symmetric groups.

* **On the ordered Cartan \(V\)** let \(L\) be any polynomial
  automorphism. Compare \(F_\lambda(t)=h\) and \(F_\mu(s)=L(h)\).
  Their packet splitting fields agree exactly when
  \[
       L(h)=\zeta R h,\qquad
       \mu=\operatorname{dom}(R\lambda),\qquad
       \zeta^{[M_\lambda:Q]}=1 ,
       \tag{1}
  \]
  where \(R\) is any automorphism of the E6 root system,
  \(M_\lambda=Q+\mathbb Z\lambda\) and \(\operatorname{dom}\)
  takes the dominant representative. Thus even a nonlinear
  polynomial change cannot give another identification.
* **On the full Lie algebra** compare \(\theta_\lambda(g)=x\)
  and \(\theta_\mu(s)=L(x)\) for an invertible **affine** \(L\).
  Equality holds exactly when
  \[
       L(x)=\epsilon\zeta\phi(x),\qquad
       \mu=\begin{cases}
         \phi_*\lambda&\epsilon=1,\\
         \phi_*(\lambda^*)&\epsilon=-1 ,
       \end{cases}
       \quad \zeta^{[M_\lambda:Q]}=1 ,
       \tag{2}
  \]
  where \(\phi\) is a Lie algebra automorphism and \(\phi_*\)
  is its action by transport of representations. The scalar
  condition allows all cube roots precisely for a faithful
  representation.

In both statements the identifications hold already on the
**actual** inverse sets by a fixed algebraic change of source.
If no identification holds, the two effective splitting fields
have intersection of degree at most two. Section 4 computes the
exact group for arbitrary lists in these different frames. An
equation written in its own frame is evaluated at \(L_i(h)\)
or \(L_i(x)\) throughout. Pairwise comparison uses \(L_jL_i^{-1}\).

## 1. Recognizing one packet

The packet group is \(S_p\) with \(p\ge27\) by the
[classification](E6_ALL_CLASSIFICATION.md). Equal packet splitting
fields force equal degrees by group order. Every automorphism
of \(S_p\) is inner in this range. One elementary verification
uses the size of an involution class. For \(k\) disjoint switches
the ratio to the transposition class is
\[
       \frac{2(p-2)!}{(p-2k)!\,2^k k!}.
\]
It exceeds one for \(k\ge2,\ p\ge\max(7,2k)\), by the first
two cases and growth at \(p=2k,\ k\ge4\). The stars at single
letters are the unique largest sets of pairwise noncommuting
transpositions. They recover the letters and their action.
So equality gives a birational equivalence of the effective
sources over the specified change of target, by taking the
point fields. Conversely such an equivalence gives equality
by normal closure. This also shows that equality of actual
splitting fields implies equality on packets. Indeed the
solvable radical of the actual group is exactly the translation
subgroup, with quotient \(S_p\).

## 2. Polynomial rigidity on the Cartan

Let \(\sigma:T_{M_\lambda}\dashrightarrow T_{M_\mu}\) be the
birational equivalence, so \(F_\mu\circ\sigma=L\circ F_\lambda\).
By the [logarithmic volume theorem](UNIVERSAL_TORUS_DECK_THEOREM.md)
\(\sigma\) is translation times a torus isomorphism. Indeed
its composition with the receiving gradient is regular, and
each character edge, after removing a monomial, is a string
\(1+z+\cdots+z^d\) with \(d>0\). Write
\(S:M_\mu\longrightarrow M_\lambda\) for its exponent pullback.

**Recover the Euclidean metric.** Write \(J_\lambda\) for the
logarithmic Jacobian determinant and \(C_\lambda\) for its
Newton polytope. The chain rule gives
\(S C_\mu=C_\lambda\) since a polynomial automorphism has constant
nonzero Jacobian. There is no monomial shift when using log
differentials. Each polytope is \(W\)-stable. It has nonzero
points by the facet calculation below and hence spans the
space by irreducibility. The sum of the outer squares of
its vertices is a positive scalar times the identity in
orthonormal coordinates. Comparing these sums shows that
\(S\) is a similarity.

Its squared similarity ratio is rational by the rational
inner products. The volume ratio of the two lattices is its
cube. This excludes the two ratios \(3\) and \(1/3\) between
the root lattice \(Q\) and weight lattice \(P\). The lattices
therefore agree and \(S\) is an isometry. In either lattice
the vectors of squared norm two are precisely the roots.
Indeed the two nontrivial cosets in \(P/Q\) have squared norm
\(4/3\bmod 2\), and the norm-two vectors of the simply laced
root lattice are the roots. For the latter assertion one may
move to the dominant chamber and use the inverse Cartan
matrix. Only \(\omega_2\) has norm two among dominant weights
of that norm, by positivity and the diagonal entries.
Thus \(R=S^{-1}\) is a root automorphism.

**Recover the ordinary target degree.** Use the common lattice
via \(S\) and replace \(P_\mu=\operatorname{conv}W\mu\) by
\(S P_\mu\). Each hull has a facet normal among at least two of
the three end fundamental coweights. Indeed removing any end
leaves a connected diagram and the remaining labels give a
nonconstant orbit, except possibly if the support is just
that end. The orbit of the face differences spans the
connected subsystem. Choose a common such normal \(u\).
Let \(a,b>0\) be the two respective support heights.

Along a facet of height \(a\), the leading gradient is dominant
since its differential at identity is a positive definite second
moment. This uses the full affine span and nonzero height. Thus
the top of the Jacobian has height \(6a\), and the top of a
nonconstant polynomial of degree \(d\) in the target, evaluated
on \(F_\lambda\), has height \(da\). This holds for the translated
source as well by applying the translation to the Laurent
polynomials. From the two equal Jacobian polytopes one gets
\(6a=6b\). From the vector equation the maximum component height
is \(b=(\deg L)a\). Hence \(L\) has degree one. The constant term
must vanish since logarithmic gradients have no constant term.

**Recover the source and the scalar.** Comparing exponents gives
\(S P_\mu=P_\lambda\), so \(\mu=\operatorname{dom}(R\lambda)\).
The multiplicities and trace normalizations now match by transport.
For each nonzero weight \(v\) of \(V_\lambda\), comparison of
coefficients gives
\[
                  R^{-1} L v=z^v v
\]
for the translation \(z\) transported to \(T_{M_\lambda}\).
To see that the eigenvalues agree, use the
finest direct-sum decomposition of the spanning configuration,
given by the equivalence relation generated by common minimal
linear dependencies. Each part lies in one eigenspace, and
the parts are permuted by \(W\). If there are several, the
space of symmetric forms constant on the individual summands
in an invariant orthogonal metric, with different scalar
multipliers allowed on the summands, is a \(W\)-module of
dimension between two and six. Such a metric is obtained by
summing the restrictions of the Weyl metric on the summands
and declaring distinct summands orthogonal. The module includes
the metric. But the traceless symmetric forms are irreducible
of dimension 20, as verified below. Thus there is one summand.
Consequently \(R^{-1} L\) is scalar. Along one nontrivial edge
two successive nonzero weights differ by a root, and Weyl
conjugates give every root. Hence \(z\) kills \(Q\) and the
scalar is as in (1). Conversely transport by \(R\) and translate
by a central element with this value. The transformation lifts
to the full weight torus since \(R\) preserves \(P\) and a
central element on the effective group lifts to the center.

## 3. The Lie target

We need a rigidity argument even when the nonconical branch
is reducible. Use the full reduced affine **ramification divisor
of the packet sign character** in the Lie target, including
all homogeneous components. Its intersection with regular
semisimple elements is, after conjugation, the corresponding
divisor in the regular Cartan. In fact the ordered inverse
problem there is the base change along
\(G/T\times V_{\rm rs}\to\mathfrak g_{\rm rs}\), an étale
Weyl cover. Local products with the smooth orbit give the
divisor and its tangent spaces. The Cartan divisor away from
root walls has nonempty closure \(D\), by the
[sign estimate](E6_ALL_SIGN_DEGREE_REVIEW.md). It is \(W\)-stable.
At least one component dominates every nonconstant homogeneous
polynomial.

The affine stabilizer of \(D\) has zero Lie algebra. For the
reflection representation \(V\), the affine Lie algebra
decomposes under \(W\) as
\[
       V\oplus\mathbb C\oplus\bigwedge^2 V\oplus
                             \operatorname{Sym}^2_0 V
\]
with pairwise inequivalent irreducible summands. For an
element of trace \(t\) and square trace \(u=\operatorname{tr}(w^2)\)
the respective characters are \(t,1,(t^2-u)/2,(t^2+u)/2-1\).
The [finite check](tools/check_e6_all_affine.py) generates
all 51840 matrices by the six reflections and obtains the
identity Gram matrix after division by 51840. A nonzero
infinitesimal affine stabilizer would therefore contain a
whole summand. All translations are impossible for a proper
nonempty divisor. Scalars are impossible by nonconicality.
The traceless symmetric summand generates the skew summand by
brackets. But invariance by the special orthogonal group would
put every component in a level of the quadratic form, since
each nonzero level is one orbit and the connected group
preserves each component. This contradicts the dominance above.

For an infinitesimal affine symmetry \(x\mapsto A x+b\) of
the Lie divisor, restriction and Killing projection to a Cartan
gives an affine field tangent to \(D\) on a dense smooth part
of every component. The derivative of its reduced equation
along the field is divisible by the equation, so the field
is an infinitesimal symmetry. Thus the projection is zero on
every Cartan. This forces \(b=0\) by density. Also \(A\) is
inner by the [Cartan-pair lemma and its direct root proof](F4_LIE_RIGIDITY.md),
§2, which applies to any complex simple Lie algebra. Conversely
inner automorphisms preserve the divisor. Thus its affine
stabilizer has identity component exactly the adjoint group.

Equality of packet fields identifies their signs and hence their
Lie divisors. The affine map normalizes this common connected
group, so fixes zero, its only fixed point. The linear map is
a scalar times a Lie automorphism, by its conjugation action
on the inner derivations and irreducibility. Restrict the
packet-field equivalence to a general Cartan and its image,
conjugating both to the fixed Cartan. Equivalently, base change
by a common Weyl marking of the regular semisimple target,
applying the automorphism to the marking in the second frame.
The problems then depend only on the Cartan coordinate, with
the same independent orbit factor \(G/T\). That factor is
geometrically integral, so equality of the finite splitting
fields persists after removing it. The scalar case of (1)
has root automorphism \(+1\) or \(-1\). Negation exchanges the
two dual highest weights after taking dominant representatives.
This proves (2). Conversely use the group automorphism lifting
\(\phi\), central translation as above and, for the minus sign,
inversion. The identity
\(\theta_{\lambda^*}(g^{-1})=-\theta_\lambda(g)\) follows
on a dense set by the torus formula and hence everywhere.

## 4. Joint answer in arbitrary frames

Identify repetitions by (1) or (2) and use those identifications
on the inverse points. For each remaining entry take the
discriminant \(\delta_i\) of the trace pairing of the effective
packet field over the common rational function field. Its square
class measures the packet sign since the determinant of the
matrix of embeddings squares to this discriminant. On the
ordered base a triple entry also uses \(R_i\) from
[the norm recipe](E6_ALL_CLASSIFICATION.md), evaluated in its
frame. On the Lie base one may instead compute \(R_i\) by
taking the norm from the effective packet field of an element
whose cube root defines the cyclic cubic lift. Such an element
is the cube of any nonzero rational eigenfunction on the group
for the central character of \(\omega_1\), for example a
nonzero matrix coefficient of the 27. Changing the eigenfunction
multiplies the norm by a cube.

Form the column spans
\[
      C_2=\langle(\operatorname{ord}_H\delta_i\bmod 2)_i\rangle,
 \qquad C_3=\langle(\operatorname{ord}_H R_i\bmod3)_{i\in J}\rangle
\]
over the two prime fields, using all affine primes \(H\) and
only triple entries for \(J\). **The answer consists of all
packet permutations and cyclic shifts with the sign tuple in
\(C_2\) and total tuple in \(C_3\).** These are finite tests.
In general frames we impose the divisor test even if the
representation labels differ. The independence of all signs
in the common unmodified frame has its own proof.

Indeed the derived packet action projects onto each \(A_{p_i}\).
A subdirect product of nonabelian simple groups is a product
of diagonals, by induction and Goursat's lemma. A diagonal
would force equality of the two packet splitting fields.
An element trivial on one packet set would centralize the
whole alternating group in the other and hence be trivial
there too, and vice versa. This was excluded. We therefore
have all independent alternating groups. For two fields the
only possible common quotient left is trivial or sign, proving
the intersection assertion.

Each projection on actual points has all opposite shifts.
To isolate a shift \(a(e_i-e_j)\) of one entry, take a lift of
this pure shift to the joint group. Commute with a lift of an
independent three-cycle moving \(i\) and fixing \(j\) in that
entry. The commutator has trivial packet permutation everywhere
and the desired difference on two new letters there, up to
sign and labelling. Repeating once removes all other shifts.
After factoring out these independent sum-zero groups the
ambient group is a direct product of packet permutations and
totals. Its derived subgroup supplies the independent alternating
groups with trivial totals. The remaining abelian image is
exactly the one given above by Kummer theory, unique
factorization and coprimality.

**Arbitrary torus isogenies on the ordered base.** Replace the
triple covers by the [connected finite covers](E6_ALL_ISOGENIES.md)
of one's choice. In identified entries transport the lattices
by the fixed monomial isomorphism, lift its translation, and use
the intersection of the cocharacter sublattices before projecting
to the desired sheets. For distinct packet problems the same
proof with three-cycles works for every abelian deck group,
including 2-torsion. Take the subgroup generated by the **joint**
columns of signs and total order vectors from that note,
evaluated in their respective frames. This works since affine
meridians generate the abelian image. Separating signs from
even-order totals automatically in arbitrary frames would
require a further argument. The Lie theorem concerns affine
frames. Nonlinear conjugations depending on the target already
give additional identifications on the full Lie algebra.
