# Exactly when a general E8 character fills its regular weight polytope

## 1. A criterion using only paths of the diagram

Use E8 with edges \(13,34,45,56,67,78,24\), weight lattice
\(P=Q\) and fundamental weights \(\omega_i\). Take
\(\lambda=\sum_i d_i\omega_i\) with **each \(d_i\ge1\)**.
Let \(\Delta=\operatorname{conv}(W\lambda)\). Vary freely
the multiplicities of all irreducibles of dominant highest
weight in \(\Delta\). Statements for the general sum hold
on a nonempty Zariski open, interpreted at nonnegative
integral points. For the normalized Springer–Cayley map use
\(N\) for its generic degree.

Call a nonempty simple path \(J=(j_1,\dots,j_s)\) eligible
if there is a node outside \(J\) with no edge to \(J\).
Include singleton paths. Reversing a path changes the sign
of the congruence below.

**Theorem (project deduction).** The following are equivalent.

1. At least one dominant logarithmic gradient of a Weyl-invariant
   Laurent polynomial supported in \(\Delta\) has full degree
   \(8!\operatorname{vol}_P(\Delta)\).
2. The general sum above has this full degree.
3. For every eligible path one has
   \[
                     \sum_{b=1}^s b\,d_{j_b}=0\pmod{s+1}.       \tag{1}
   \]

Even when the tests fail, the [last corollary](COMMON_POLYTOPE.md)
gives independent symmetric groups and one irreducible
torus critical divisor with a single ordinary fold over
the general point of its image. If the tests pass, the
general sum has the finiteness,
individual and joint group, irreducible branch, pole and
genus formulas of [the polytope theorem](COMMON_POLYTOPE.md),
including with fixed offsets supported in \(\Delta\).
Here the proof below replaces the sufficient face condition
there. The containment of \(4\omega_j\) needed for the branch
claim follows already from \(\lambda\ge\rho\) in dominant
labels and the inverse Cartan rows. See the
[volume review](COMMON_POLYTOPE_REVIEW.md).

For \(d\rho\) the answer is just even \(d\). For other
weights the conditions include more than parity. For example
adding \(2\omega_1\) to \(2\rho\) preserves all singleton
tests but fails the path \(13\). The irreducible of highest
weight \(\lambda\) is a special member of this family. Even
when (1) holds, that individual member loses degree on a
disconnected face by the [irreducible obstruction](FACE_NONDEGENERACY_CLASSIFICATION.md).
The [irreducible monodromy theorem](E8_ALL_CLASSIFICATION.md)
holds either way.

## 2. Restriction to the faces

We use the [toric degree criterion](FACE_NONDEGENERACY_CLASSIFICATION.md)
and its [graph argument](COMMON_POLYTOPE_REVIEW.md), which
apply to any Laurent polynomial with the given support
allowance. The full degree is attained exactly when there
is no singular torus zero on any proper nonempty face.
Here a face polynomial identically zero also fails this test.

Move an exposing normal into the closed dominant chamber.
The face has the form \(\operatorname{conv}(W_J\lambda)\)
for its zero nodes \(J\), a proper subset. Every Weyl orbit
meeting the face intersects it in one \(W_J\)-orbit.
Indeed, making a maximizing weight dominant by reflecting
negative labels may use only nodes with zero pairing against
the normal. Hence an arbitrary invariant linear combination
of those face orbits extends to an ambient invariant one.
The allowed characters span the full ambient system by
triangularity.

Up to translation this face is the product of the Weyl
polytopes of the restricted labels on the connected components
of \(J\). The lattice parallel to the face is exactly
\(\bigoplus Q_C\) over these components \(C\), since the
simple roots form a basis. Use the simply connected torus
of each component for calculations. Translation by the
orthogonal component of \(\lambda\) means that a face
exponent on \(C\) is in the coset \(\lambda_C+Q_C\),
where \(\lambda_C\) has labels \(d_i\) on \(C\).
One may divide off the vertex monomial first, then pull
back along the finite étale isogeny of tori and put back
the highest monomial of the subsystem. This preserves the
test for singular zeros. The face system is the tensor
product of the full invariant systems in the indicated
cosets. For a trivial coset it contains the constant, since
zero lies in every component polytope. Thus if all the
cosets are trivial a general restriction passes, by varying
the constant and avoiding the finitely many critical values.
This includes vertices in dimension zero.

## 3. Necessity, even for a single polynomial

Fix an eligible path of type \(A_{n-1}\) failing (1), and
a separate node \(i\) with no edge to it. Use the face of
type \(A_{n-1}+A_1\). On the first component use eigenvalues
of product one. Multiplication by a primitive \(n\)-th root
\(\zeta\) acts on every allowed term by the same nontrivial
character \(\zeta^k\), with \(k\) the path sum in (1).
Choose the eigenvalues to be all \(n\)-th roots of unity
times a common scalar making the product one. This central
multiplication is then a cyclic permutation of the tuple.
Thus for every value of the other variable the face polynomial
is zero there. The derivative in the path directions lies in
a **single line**, since the cyclic permutation on the
sum-zero log tangent space has each nontrivial character once.

In the \(A_1\) letter the scalar coefficient of this derivative
is a polynomial after stripping the highest monomial, with
exponents from 0 to \(d_i>0\) in the lowering letter.
If either extreme coefficient vanishes, the corresponding
end face already has a singular zero at the chosen tuple.
Otherwise the polynomial has a nonzero root in the
\(A_1\) torus. At that root all derivatives vanish, including
the \(A_1\) derivative since the value was identically zero.
This proves strict volume loss in every case of failure.

## 4. The remaining diagrams

Assume (1). Every singleton and every edge is eligible,
so all \(d_i\) are even, hence at least two, and they
are all congruent modulo three. Every proper component of
type D or E has trivial coset.

* For D of even rank and for E7 use the exponent two of
  the weight group modulo roots.
* For either odd D rank (5 or 7) let \(i,j\) be the short-arm
  ends adjacent to node 4. The two spin weights have opposite classes of
  order four, the other weights have order dividing two.
  The eligible path \(i,4,j\) gives \(d_i=d_j\bmod4\).
* The E6 subdiagram is \(123456\). The residue
  \(d_1-d_3+d_5-d_6\) vanishes modulo three.

These elementary lattice rules can also be read by
inverting the corresponding Cartan matrices. A disconnected
face has trivial cosets on all components, because every
type A component is eligible. The only remaining test
is on a connected face of type A.

## 5. Type A with labels at least two

Here is the needed statement in arbitrary rank. On the
simply connected torus of \(\mathrm{SL}_n\), take the
invariant Laurent polynomials supported in the polytope
of a weight \(\gamma\) with all labels at least two,
using only the coset \(\gamma+Q_{A_{n-1}}\).
Then a general such polynomial has no singular torus zero.

Use the elementary symmetric functions
\(u_1,\dots,u_{n-1}\) on the determinant-one tuple.
Their central charges are their indices modulo \(n\).
The system contains every monomial of ordinary degree at
most \(n\) and total charge \(k\), the charge of \(\gamma\).
Indeed \(n\omega_j\) is dominated in the real root cone
by \(2\rho\), since in simple-root coordinate \(a\)
\[
         \min(a,j)(n-\max(a,j))\le a(n-a).
\]
By convexity the same bound holds for the highest weight
of each indicated product. The weight polytope of that
product is therefore contained in the allowed one.

At a tuple \(t\) let \(p\) be the order of its stabilizer
under central multiplication **up to permutation**. The
indices of nonzero \(u_j(t)\) generate the subgroup
\(p\mathbb Z/n\) because the \(u_j\) determine the entire
multiset. Every element of this subgroup is realized by a
product of at most \(n/p-1\) nonvanishing factors. A shortest
word has no repeated partial sums, and inverses are positive
powers in this finite group. If \(p\mid k\) this supplies
a nonvanishing member. The general zero set is smooth
off the base locus by Bertini in characteristic zero.

If \(p\nmid k\) then the value vanishes automatically.
For every \(j\equiv k\bmod p\), the differential \(du_j\)
at the tuple is available up to a nonzero scalar. Indeed
\(u_j(t)=0\), and one multiplies \(u_j\) by a nonzero
product as above of charge \(k-j\). It remains to count
the rank even when eigenvalues repeat.

Write the distinct eigenvalues as \(b\) disjoint cycles
of length \(p\) under scalar multiplication. Within each
cycle the multiplicity is constant. For fixed multiplicities
the stratum has dimension at most \(b-1\), since we choose
one representative per cycle subject to the determinant.
Under a permutation implementing a generator of the scalar
action, the space of log tangent vectors constant on equal
entries is \(b\) copies of the regular representation of
the cyclic group minus the one determinant direction.
The full differential of \((u_j)\) is injective on this
space. Indeed differentiating the characteristic polynomial
and dividing by it gives a rational function with one
simple fraction for each distinct eigenvalue. Its residues
recover the velocities times their nonzero multiplicities.
Equivariance under the scalar followed by the compensating
permutation now shows that the indicated \(du_j\) have rank
\(b\) there, the multiplicity of the nontrivial character
of charge \(k\). Thus singularity imposes at least \(b\)
independent linear conditions on a space of points of
dimension at most \(b-1\). The incidence cannot dominate
the coefficient space. There are finitely many strata.

This proves the type A statement. Restriction to each face
is onto by §2, so the finitely many good coefficient opens
meet. This proves (3) implies (2), and (2) implies (1)
in the numbered statement by definition.

## 6. Checks and consequences

There are 32 eligible paths, counted up to reversal.
An independent [lattice calculation](COMMON_POLYTOPE_REVIEW.md),
§7, gives the quotient of the full label lattice by the
solutions of (1). Its invariant factors are
\(2,6,60,60,60,60,60,420\). Every strictly dominant
label vector therefore succeeds after dilation by 420.
This exponent is sharp. For the generalization to all
simple types and any choice of lattice between roots and
weights see [the stabilizer theorem](COMMON_POLYTOPE_STABILIZERS_REVIEW.md),
especially §§3, 4 and 7. The E8 argument above avoids
the use of affine alcoves.

The [diagram checker](tools/check_e8_all_general_volume.py)
independently enumerates the induced subgraphs, recovers
the congruences by inverse matrices and checks the D and E
implications and the type A interpolation bounds. It uses
only rational arithmetic. The incidence proof in §5 handles
the infinitely many eigenvalue tuples.

~~~sh
python -B tools/check_e8_all_general_volume.py
~~~
