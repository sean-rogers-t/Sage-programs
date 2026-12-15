# A determinant formula for the packet count, rotations and simple meridians

## 1. Purpose

Given the Dynkin labels of a nonzero irreducible representation of
the complex simply connected E6 group, we need **two** pieces of
data for the [monodromy theorem](E6_ALL_CLASSIFICATION.md). The
packet degree \(p\) is always needed. If the central class is zero,
we also need the norm of \(t^{3\omega_1}\) modulo cubes. We give
one matrix formula for both. It also decides for each input whether
some **nonconical** affine branch has a meridian exchanging just
two packets. This last decision is separate from computing the group.

The perturbation is a version of the generalized characteristic
polynomial method of Canny and Rojas. See
[Rojas, Toric Generalized Characteristic Polynomials](https://arxiv.org/abs/math/9702222)
and, for the danger of extraneous components,
[Pogudin, Persistent components](https://arxiv.org/abs/2401.01948).
Here the torus fiber over the generic target is reduced and finite.
We exploit this to remove all contributions from outside the torus
in one perturbation. The matrix formula and its use below are
deductions in this setting. They work in any fixed simple type.

## 2. Construct one polynomial

Use a basis of \(M=Q+\mathbb Z\lambda\), with torus variables
\(x_1,\ldots,x_r\). In E6 take simple roots when \(M=Q\) and
fundamental weights when \(M=P\). The ordered target \(h\) is a
tuple of independent indeterminates. Use the polynomial equations
\(f_i(x)=0\) obtained from
\[
            D\chi_\lambda(x)-B_\lambda(h,-)=0
\]
by multiplying the coordinates by monomials clearing negative
exponents. All coefficients come from the Weyl character formula
and the trace form. Use \(k=\mathbb Q(h)\) in a rational frame,
or \(\mathbb C(h)\). For simultaneous calculations always convert
back to the **same** target frame.

Set \(D_0=1+\max_i\deg f_i\) and \(s=1/\epsilon\). Take the box
\(0\le b_i<D_0\) as a list of \(D_0^r\) monomials \(x^b\).
Form matrices \(M_i\) of multiplication by \(x_i\) using the rule
\[
                       x_j^{D_0}\longmapsto -s f_j(x).
\]
This terminates because every step decreases the total degree.
It gives the actual quotient basis over \(k(s)\). Indeed the
leading monomials for any graded order are pairwise coprime.
For completeness their pair differences
\(s x_j^{D_0}f_i-s x_i^{D_0}f_j\) reduce to zero by applying
the two indicated rules. Thus the equations form a Gröbner
basis and there is no ambiguity in normal form.

Introduce independent \(U_0,\ldots,U_r\), and work over the
field \(k\) when taking all polynomial greatest common divisors
and least common multiples in \(U\). Compute
\[
 \begin{split}
     P(U)&=\operatorname{lc}_s
             \det(U_0 I+\textstyle\sum_i U_i M_i),\\
     Q_j(U)&=\gcd\big(P,\operatorname{lc}_{U_j}P\big),
                        \qquad 0\le j\le r,\\
     H(U)&=\frac{P}{\operatorname{lcm}_{0\le j\le r}Q_j},
 \end{split}
\]
and normalize \(H\) to be monic in \(U_0\).
Here \(\operatorname{lc}\) means the coefficient of the highest
power of the specified variable. Then
\[
      \boxed{\displaystyle H(U)=
       \prod_{x\in F^{-1}(h)}(U_0+U_1 x_1+\cdots+U_r x_r)}
                                                               \tag{1}
\]
on the effective torus in the indicated target frame.

**Proof.** Over an algebraic closure of \(k((\epsilon))\) the
determinant is the product of the linear evaluations at the
points of the perturbed equations \(f_i+\epsilon x_i^{D_0}=0\),
with local lengths. This follows by decomposing the finite
algebra into local factors. For each such point write the
projective limit of \([1:x_1:\cdots:x_r]\) by making the
minimum valuation of these coordinates zero. The initial
coefficient of the product in \(\epsilon\) is the product
of the initial linear forms. This is just \(P\), up to a
nonzero scalar, since \(s=1/\epsilon\). There is no leading
cancellation because the \(U\)'s are independent.

A limiting point with every projective coordinate nonzero
is a solution of the original torus problem. Each such
solution is simple by generic separability and lifts uniquely
with length one by the implicit function theorem or Hensel's
lemma. All other limiting forms omit at least one variable.
In a product of linear forms its leading coefficient in \(U_j\)
is, up to a scalar, precisely the product of all forms omitting
\(U_j\), with their multiplicities. The least common multiple
removes each unwanted form with its full multiplicity, even when
it misses several variables. Taking the gcd first is harmless
over \(k\) and avoids spurious target content when using a
polynomial ring before inverting the target coefficients.
This proves (1).

## 3. Read the answers

The degree in \(U_0\) is \(p\). Write \(e_i\) for the
coordinate point with \(U_i=1\) and the others zero.
The norm of \(x^\gamma\) is
\[
                        \prod_i H(e_i)^{\gamma_i}.
\]
In the E6 triple case use \(\gamma=(4,3,5,6,4,2)\).
Prime orders modulo three give the individual and simultaneous
answers of the classification. This calculation uses the actual
weights and makes no assumption about smooth zeros on the faces
of their polytope.

One can also recover the full torus field by adjoining a root
of (1) with general projection coordinates. For E6 **any single
nonconstant character** is already a primitive element. Indeed
the full symmetric packet action implies that the effective field
has no proper intermediate field other than the base. If the
chosen monomial were in the base, the same would hold for its
Weyl translates. They span a finite-index sublattice by
irreducibility. The effective torus field would be abelian
Galois over the field generated by this sublattice, by the
torus isogeny. It would then be abelian Galois over the
intermediate target field, impossible since the normal closure
has group \(S_p\) with \(p\ge918\). In particular the integer
monomial relation of [the moment formula](WEIGHT_MOMENT_ROTATIONS.md),
§2, has last-variable degree \(p\) when applied to E6.

**Meridians.** Compute
\[
               \mathcal D=\operatorname{disc}_{U_0} H
                 \in\mathbb C(h)[U_1,\ldots,U_r].
\]
For each irreducible target divisor \(B\) away from the conical
divisors, take the minimum order of the nonzero coefficients of
\(\mathcal D\) at \(B\). Equivalently take target content after
clearing and accounting for denominators. Then this number is
\[
                 \sum_{x\ \mathrm{above\ a\ general}\ B}(e_x-1),
                                                               \tag{2}
\]
over the geometric generic point and with local ramification
indices \(e_x\). In particular an order **one** somewhere here
is equivalent to a single-transposition meridian about such
a branch.

Indeed at the general point the map is finite, by the
[conical escape theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
There are no positive-dimensional fibers there, also by dimension
since a divisor in the target has inverse image of dimension at
most \(r-1\). At a general point of each divisor upstairs the
restriction to the divisor is unramified in the tangential
directions by characteristic zero. Locally the map thus has
coordinates \((z,y)\mapsto(z^{e_x},y)\) after extracting a
root of a unit. A general linear function of the original
coordinates separates the finitely many different points and
has nonzero derivative on the transverse kernel at every
ramified point. For the \(e_x\) resulting values, each
within-block difference has order \(1/e_x\) in the transverse
base parameter. Every other difference is a unit. The squared
Vandermonde therefore has order \(e_x-1\) per block.
Independence of the \(U_i\) means its order is exactly the
minimum on the coefficients. Specializing a single coordinate
before this test could introduce false collisions. Formula
(2) does not assign an inertia type to a multiple order, or
handle a hyperplane with simultaneous escape.

## 4. Size and controls

In a fixed simple type one can take \(D_0=O(n)\), for
\(n=\sum_i(d_i+1)\). Use the smallest clearing powers in
the chosen lattice basis. The matrix order is \(O(n^r)\),
hence \(O(p)\) by the [uniform growth theorem](E6_ALL_GROWTH.md).
It is at least \(p\) by (1). This is a size estimate on
the matrix, not a linear running time. Its entries, the
auxiliary variables and intermediate coefficients can make
the method expensive. The calculation is a finite formula
from the labels even when exact factorization of the original
torus ideal is inconvenient.

The [exact checker](tools/check_e6_all_cycle.py) runs two
symbolic controls in characteristic zero. In the first take
\(F=(x+xy,y+xy)\) and target \((a,b)\), and introduce a
spurious origin by multiplying the equations by \(y,x\).
Independently one has \(y=x+b-a\) and
\(x^2+(1+b-a)x-a=0\). The perturbation has length 16,
the limiting polynomial contains factors at infinity and a
factor from the origin, and the filter gives degree two with
coordinate norms \(-a,-b\). In the second use the A2 defining
character \(x+y+1/(xy)\). With \(z=1/(xy)\) one has
\(z(z+a)(z+b)=1\). The same size matrix gives degree three.
Both tests compare all coefficients of the recovered polynomial
with direct elimination, as well as the discriminant with
the univariate one including the linear projection factor.

~~~sh
sage -python tools/check_e6_all_cycle.py
~~~

These controls test the mechanism. They do not evaluate the
dense perturbation determinant of any particular E6 representation.
