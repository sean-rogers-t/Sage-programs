# A branch at infinity seen from several faces of an E6 weight polytope

## 1. A uniform sign bound

Use complex simply connected E6, the ordered Cartan \(V\), roots
of squared length two and the trace normalization of the
[classification](E6_ALL_CLASSIFICATION.md). Write \(F_\lambda\)
for the effective gradient of the irreducible character and
\(J_\lambda\) for its log Jacobian, ignoring nonzero constant
factors in the latter. A packet means an effective inverse.
For **every nonempty list of distinct nonzero dominant weights**
let \(D\) be the reduced union of the nonconical affine divisors
on which the product of their packet signs ramifies.

**Theorem (project deduction).** There is one distinguished
irreducible branch \(B_\lambda\) for each entry, the image
closure of the prime of the determinant specified below.
These branches are pairwise distinct. In the order of §3 the
first entry of the list has \(B_\lambda\subseteq D\).
In particular
\[
                           \deg D\ \ge\ 108 .
\]
More precisely the top homogeneous term of a reduced defining
polynomial for this first branch has the following forced factors.
Put \(a_i=(\lambda,\omega_i)\). Delete any two different end
nodes \(i,j\in\{1,2,6\}\) for which at least one label outside
the pair is positive. For the hyperplane
\[
                 L_{ij}=(a_j\omega_i-a_i\omega_j)^\perp
\]
and **all its Weyl translates** the respective linear equations
occur with multiplicity at least the numerator of \(a_i+a_j\)
in lowest terms. If two tests give the same hyperplane one may
take the larger bound. We claim no additivity for repeated
hyperplanes and no exact branch degree in general.

This improves the [plane estimate](E6_ALL_SIGN_DEGREE.md)
and its [independent degree-24 proof](E6_ALL_SIGN_DEGREE_REVIEW.md).
The advance is that one can move the retained character in
**four** variables and use the same critical prime even when
changing the pair of deleted ends.

## 2. The prime and the two missing letters

For every nonzero \(\lambda\), write \(J_\lambda=K A\) up to
Laurent units on the effective torus. Use the following inputs.

* On a ray \(K\) is the entire determinant and \(A=1\), by
  [the end proof](WALL_DET_END_RAYS.md) and
  [the internal proof](WALL_DET_INTERNAL_RAYS.md).
* On the simple tangent supports use the prime receiving
  the reciprocal sum from [the vertex proof](WALL_FACE_SIEVE.md),
  §1, including [strict weights](ADE_REGULAR_DETERMINANT.md).
* On the other 45 supports use the
  [mixed vertex theorem](E6_ALL_VERTEX.md).

The facts needed are that \(K\) is a simple prime stable under
\(W\) up to units, and the product \(A\) has a Weyl orbit polytope
up to translation. In particular for a dominant cost with zeros
on the retained diagram its leading form is a monomial times
a polynomial of the retained variables alone. Indeed all
maximizing exponents of the orbit hull lie in one translate
of the span of the simple roots at cost zero. This statement
also applies on a common finite cover used to center coordinates.

Remove the two ends \(i,j\) as in the theorem. The retained
diagram is connected of rank four. The top character \(H(z)\)
in its log coordinates \(z\) is nonconstant, with positive
dimension at the identity. Its log covariance
\(D^2\log H(0)\) is nonsingular since its weights affinely span.
In the plane orthogonal to the retained diagram let
\(\beta_i,\beta_j\) be the projected simple roots. Center the
omitted lowering letters \(x,y\) using these projections,
working on a finite monomial cover if necessary. Put
\(a=a_i,\ b=a_j,\ h=a+b\). Then
\[
 \Phi=x^{-a}y^{-b}H(z)
           \{1+xV_i(z)+yV_j(z)+O((x,y)^2)\}.
\]
Each \(H V\) has positive value at zero. To see existence of a
weight in the layer, lower along the path from a retained active
node to the given end. At each step the next simple pairing has
increased by one, so another lowering is possible. The path
misses the other end.

Consider the symmetric logarithmic Hessian, after removing
\(x^{-a}y^{-b}H(z)\). Its constant term has rank five near zero.
At zero this follows from the nonzero vector
\(a\beta_i+b\beta_j\) and the rank-four second moment. The
constant kernel direction \(v\) has evaluations \(b,-a\) on
\(\beta_i,\beta_j\), and vanishes on the retained span. Thus the
first nonzero determinant term is a unit depending on \(z\) times
\[
                        b^2 x V_i(z)+a^2 y V_j(z).              \tag{1}
\]
Indeed in first variation only the quadratic entry on \(v\)
contributes and each weight of a given layer has the same
evaluation there. Hence one can solve the critical equation
analytically near zero by
\[
          y=-\frac{b^2 V_i(z)}{a^2 V_j(z)}x+O(x^2).
\]
For general \(z\) the leading form of \(A\) does not vanish,
since it depends, up to a monomial, only on \(z\). Thus these
critical points lie on \(K\). Analytic limits cover special
angles as well whenever this same graph is defined.

Normalize the output by its first plane coefficient divided by
\(a\), calling this scalar \(Y\). It has pole order \(h\) in
\(x\) and, after removing \(x^{-h}\), is an ordinary series unit.
The normalized second coefficient divided by \(b\), minus one,
is
\[
     w=\frac{x V_i(z)}a-\frac{y V_j(z)}b+O(x^2)
       =\frac{h V_i(z)}{a^2}x+O(x^2).
\]
The four normalized angular components tend to \(\nabla\log H(z)\)
in a fixed metric. They vary over an open set, while \(w\)
moves to exact order one. Thus the limiting directions cover
an open set in the projective hyperplane of the theorem, and
the critical image has dimension five. Its closure \(B_\lambda\)
is irreducible and Weyl stable. The varying directions even fill
an open set of projective space, so the hypersurface is nonconical.

Let its reduced equation have top homogeneous part \(P_d\).
Divide the equation on the graph by \(Y^d\). If \(h=u/l\)
in lowest terms, only the terms of degrees \(d,d-l,d-2l,\ldots\)
can cancel its top part, by separating fractional powers of
\(x\). Every such lower term has order at least \(u\).
If \(P_d\) is divisible exactly \(m\) times by the hyperplane
equation then it has order exactly \(m\) at general angle,
by the formula for \(w\). Thus \(m\ge u\). This proves the
asserted multiplicities without imposing any condition on
the restriction of the full equation to a fixed plane.

## 3. Why these are the odd branches detected by specialization

Order the ordinary rows by decreasing plane height as in
[the triangular sign theorem](WALL_E6_JOINT.md). Finish with
the 27, its dual, then the 650, using the
[alternative order](E6_ALL_JOINT.md), §§4–6. The sign theorem
supplies a meridian odd in the selected entry and even for all
later entries. For the last entry oddness also follows from its
individual sign. It remains to ensure we are using the very
same prime.

When the central D4 sees a positive label use \(i=1,j=6\).
The marked real plane arc in the sign theorem has \(z=0\),
both letters of order one, with the ratio prescribed by (1).
Its transverse Hessian is invertible and its determinant zero
is the unique graph of §2. Thus the arc belongs to \(K\),
even if the initial of \(A\) happens to vanish at that angle.
On a ray this is automatic by irreducibility.

For support \(16\) the active initial of the complementary
product is just a monomial by the
[mixed vertex table](E6_ALL_VERTEX.md). Thus the ordinary
plane arcs for these weights, on which both letters have order
one, also lie on \(K\). This uses the initial of the full
**complement**. The transverse block of the determinant itself
can have extra cancellation at a balanced pair.

For \(\lambda=\omega_1+\omega_6\), the 650, there is an
additional conclusion. Its determinant is **irreducible**.
Indeed the only possible labels of the complementary orbit
hull are 1 and 6. At the facet obtained by deleting 6, the
retained D5 character is the vector character. In standard
orthogonal coordinates \(x_l,\ 1\le l\le5\), write
\(t_l=x_l+x_l^{-1}\), \(u_l=x_l-x_l^{-1}\).
After removing monomials and rescaling the radial coordinate
the facet determinant is
\[
    \det\begin{pmatrix}\sum t_l&u^t\\u&\operatorname{diag}(t_l)\end{pmatrix}
                =4\sum_l\prod_{j\ne l}t_j .
\]
This follows by expansion, using \(t_l^2-u_l^2=4\).
The hull in D5 is the orbit hull of \((1,1,1,1,0)\).
Its dominant vertex has label **zero** at the vector node 1.
The corresponding face of \(A\) is an orbit hull of D5 with
only that possible label. This label must vanish. For example,
take the exposed edge test on the wall of node 1 in an otherwise
open D5 chamber. The full face there is a point, so the face
of every Minkowski summand is a point. Deleting 1 gives the
same conclusion for 6. Hence \(A\) is a unit. This places
the exceptional plane meridian on \(B_\lambda\) as well.

It follows that all these branches are odd for their own
packet signs and even for all later entries. If two branches
coincided their meridians would have the same parity in the
later entry, a contradiction. For a product take its first
entry. Its branch survives with multiplicity one in the
reduced ramification support.

## 4. Extracting a numerical bound

Every real projective Weyl orbit has size at least 27.
Indeed the only nonzero vector orbits smaller than 72 are
the two minuscule-ray orbits of size 27, and they are exchanged
by negation. This follows from the parabolic stabilizers.
For a retained nontrivial D4 the sum \(a_1+a_6\) is
\[
             2d_1+2d_2+3d_3+4d_4+3d_5+2d_6 .
\]
At four or above §2 suffices. The value three occurs only
at \(\omega_3,\omega_5\). Here the normal is proportional
to \(4\omega_1-5\omega_6\) or its diagram mate,
with 270 distinct projective translates. At two only the
adjoint occurs, with [branch degree 8748](E6_ARITHMETIC_MONODROMY.md).

For a weight \(d\omega_1+e\omega_6\) take \(d\ge1\) by symmetry,
and delete 2 and 6. The retained A4 contains the first end, and
\[
                 a_2+a_6=(5d+7e)/3 .
\]
For \(e>0\) this is at least four. For \(e=0\) its numerator
in lowest terms is at least five. This finishes the uniform
bound including the exceptional entries.

The [finite check](tools/check_e6_all_sign_orbits.py) verifies
the orbit data, the D5 determinant expansion in a Laurent ring
by its exponent dictionary, and the minima of the height
bounds from the inverse Cartan matrix. The critical-prime and
oddness arguments are characteristic-zero deductions from
the indicated earlier inputs. The estimate neither proves
a single fold over a generic branch point nor identifies all
the other possible branch components.
