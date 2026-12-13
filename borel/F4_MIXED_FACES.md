# Higher poles for at least two positive F4 labels

Use [the general height test](F4_HEIGHT_REDUCTION.md) and
[the angular notation](F4_SINGLE_FACE_REVIEW.md). Here \(S\)
is the support of the **ordinary** Dynkin labels, \(|S|\ge2\),
\(A=\sum_{i\in S}a_i\), \(a_i\) the simple coefficients.
In the frame of the competitor write \(m\) for the Weyl transform
of the leading target \(\lambda\), and \(v_0\) for the limiting
normal, general in \(\ker m\). Use \(n_j=d_j+1\) everywhere,
including the value 1 at inactive nodes.

**Result.** No competing inverse can have leading angular
diagram \(A_2,\ A_1^2\), or \(A_2+A_1\), with inactive nodes
permitted. Together with [the signed-plane check](F4_CLASSIFICATION_AUDIT.md)
this leaves only the two connected facets. The result concerns
the **number of ramified inverse points**. The symmetric
permutation group has a separate [proof](F4_CLASSIFICATION_SESSION.md).

## 1. The angular test without a regular-weight assumption

The height \(h>A\) forces the face to have zero value and
gradient. Ignore monomial factors when computing its first nonzero
jet. Two strings with a singular product have independent simple
zeros and a nonsingular binary Hessian, contradicting the kernel
condition. The same applies to any binary node. Indeed the
projection of \(v_0\) to a fixed root plane is nonzero, and its
line is general unless \(m\) belongs to that plane. In that event
its line is fixed and real. In **all** cases \(v_0\) is nonzero
on every root, because the only dominant multiples of roots are
on the two outer rays. For example these are the two highest roots
of their respective lengths.

For the \(A_2\) factor the possible singularities are just the
nodes and ordinary triples of the [three-letter calculation](A3_REGULAR_MONODROMY.md).
That proof uses shifted gaps, still valid if one is 1. More
explicitly, powering by their gcd separates the translated root
factors from the reduced character, whose zeros are smooth and
meet a single translated wall transversely. Two translated
factors can meet only when all three powered letters agree and
the remaining character is a unit. Thus if a gap is 1 there are
no singular points. A triple requires both labels positive and
three **distinct** letters \(\xi_j\) with both shifted powers
constant on the three letters. Their moduli agree. The points
are finite in the determinant-one angular frame.

Use §1 of [the face calculation](F4_SINGLE_FACE_REVIEW.md),
checked by [word recursion](tools/audit_f4_single_face.py) and
[Euclidean enumeration](tools/audit_f4_polar.py). The positive
shifted labels were the only hypothesis for its first-change
test. In particular, in the plane, or on a disconnected facet,
the first radial term changing a triple is unique and changes one
gap. Its leading \(A_2\) term is a nonzero linear form
\[
 \ell(Z)\ \sim\
      (b_2-b_3)Z_1+(b_3-b_1)Z_2+(b_1-b_2)Z_3,\qquad
 b_j=\xi_j^l ,
\]
where \(l\) is the shift in ordinary or dual letters (choose
these so it changes the upper gap), and \(Z_1+Z_2+Z_3=0\).
Here \(\sim\) permits a nonzero complex scalar. This follows by
expanding the alternant with two proportional columns at the pin.
Three different \(b_j\) on a circle cannot be collinear, hence
cannot give a form proportional to a real covector. Two equal
give a root. Thus \(\ell\) cannot be proportional to \(m\), and
\(\ell(v_0)\ne0\), **even if \(m\) lies in this root plane**.

## 2. A triple with unit remaining factor

Let \(P(Z)\) denote the ternary Vandermonde on the sum-zero
plane. In orthonormal coordinates it is a nonzero multiple of
\(X^3-3XY^2\) up to rotation. Let \(q\) be the least displacement
order and \(U\) the first changed order of §1, using infinity
for absence. When \(q<U\), the leading Hessian equation reads
\(P''(z)v_{0,Z}=0\) at a nonzero leading displacement \(z\).
By symmetry of the cubic tensor this is impossible. The matrix
\(P''(v_{0,Z})\) has determinant a nonzero multiple of the sum
of squares of the two coordinates. It is invertible also in the
fixed real-line case.

When \(q\ge U\) and \(U\) is finite, the first changed term
gives the leading pure angular target \(\ell\) if the opposite
factor is a unit there. This was excluded in §1. If the opposite
factor in the changed term has a simple zero, use the opposite
\(A_1\) row of the Hessian instead. At order \(U\) it gives a
nonzero multiple of \(\ell(v_0)\), since earlier terms retain
the triple. This covers the case where the original \(A_1\)
factor is a unit, including a trivial representation. With both
orders infinite the target vanishes.

## 3. A vanishing opposite factor

On the disconnected facet a simple string zero together with
a smooth \(A_2\) zero gives a mixed Hessian whose \(A_2\) rows
cannot kill the nonzero string component of the normal. If the
\(A_2\) zero is singular, both its labels and the opposite label
are positive. Full support is treated in
[§§3–4 of the face calculation](F4_SINGLE_FACE_REVIEW.md)
with the [independent audit](F4_POLAR_REVIEW.md). It remains
to consider supports \(124,134\) with the connector \(i\)
inactive, respectively \(i=3,2\).

At a node the cubic in three displacements is \(x P_2(Z)\)
with \(x\) in the string and \(P_2\) a nonsingular binary
quadratic. It is a product of three independent linear forms.
None can vanish on the entire projected normal space. Indeed
that would make \(m\) a root multiple or put \(m\) in the
\(A_2\) plane. Its perpendicular root system consists of a
single root pair, whereas the perpendicular to this plane
contains an \(A_2\). In coordinates given by the three forms,
the contracted Hessian determinant is twice their product on
the normal. Finally the growth is \(p=h/a_i>A/a_i>1\)
by the inverse Cartan matrix. For \(124\) the difference
\(A-a_3=3d_1+5d_2+2d_4\), and for \(134\) it is
\(A-a_2=5d_1+7d_3+4d_4\). The [cubic polar theorem](F4_CUBIC_POLAR.md)
therefore excludes this case, also when \(m(e)=0\).

At a triple, the connector shift is now \(n_i=1\).
The adjacent \(A_2\) gap changes by 1 or 2, depending on the
orientation. Neither power can be constant on the three distinct
letters. The opposite string gap changes by **one**. A simple
string zero cannot remain a zero on changing the gap by one,
since in a root coordinate \(z\ne1\) the equations would be
\(z^n=z^{n+1}=1\). Hence the first perturbation at order \(p\)
has nonzero linear term \(\ell\) and a unit opposite factor.

Write \(r\) for the order of the string displacement, \(q\)
for the least \(A_2\) displacement order. Before order \(p\)
the only possible leading Hessian is that of \(xP(Z)\), up
to a nonzero scalar. Indeed every other numerator term has
order at least \(p\), and the monomial and denominator units
contribute no earlier derivatives. Suppose
\(\min(2q,r+q)<p\). If \(r<q\), the angular block contradicts
invertibility of \(P''(v_{0,Z})\). If \(r>q\) the mixed block
gives \(v_{0,x}\nabla P(z)=0\), impossible by squarefreeness
and \(z\ne0\). In case of equality \(r=q\) we have
\[
 \nabla P(z)v_{0,Z}=0,\qquad
 x_0 P''(z)v_{0,Z}+v_{0,x}\nabla P(z)=0 .
\]
Pairing the last equation with \(z\) gives \(P(z)=0\). Then
the first puts the normal on a root line, excluded above.
Consequently \(2q,r+q\ge p\). All gradient contributions
from \(xP\) have order greater than \(p\), so the first changed
term gives the impossible leading direction \(\ell\).
This argument needs no divisibility of the displacement orders.

## Scope

An order vector exposing a connected rank-three diagram is
not controlled by the binary classification above. Any such
competitor still has \(h>A\), even for a nonregular dominant
weight. The argument here neither bounds the number of its
possible higher-order singularities nor assumes that a Weyl
character on that facet has only isolated singularities.
