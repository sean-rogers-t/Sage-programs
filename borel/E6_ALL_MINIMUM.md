# The two smallest packet degrees and the minimum actual degree in E6

## 1. Statements and normalization

Use the [ordered inverse problem](E6_ALL_CLASSIFICATION.md)
for the complex simply connected group of type E6 and any
nonzero irreducible \(V_\lambda\). Let \(p\) count inverse
packets, and let \(D\) count actual inverse points. Thus for
\(M=Q+\mathbb Z\lambda\) and \(q=[M:Q]\in\{1,3\}\) one has
\(D=3p/q\). Trace normalization is a fixed invertible change
of output. The count for the actual points is also the degree
on the full group and on the simultaneous Weyl quotient.

**Theorem (project deduction).** The unique smallest packet degree
is \(918\), for \(\lambda=\omega_2\). The next is \(1080\), attained
exactly at \(\omega_1,\omega_6\). In particular the **minimum degree
on the actual group** among maps of nontrivial irreducibles is
\(1080\), attained exactly by the 27 and its dual. The adjoint has
2754 actual inverses. The minimum among all dominant rational
equivariant maps is a different problem.

The degrees at these three weights are the earlier
[adjoint](E6_ARITHMETIC_MONODROMY.md) and
[minuscule](EXCEPTIONAL_MINIMAL_MONODROMY.md) results.
We prove a strict lower bound for every other weight.

## 2. A lower bound from the faces

Write \(d_i=\langle\lambda,\alpha_i^\vee\rangle\) and
\(a_i=(\lambda,\omega_i)\) with squared root length two.
For deletion of \(j\) let \(I\) be the retained nodes.
Use the deletion precisely when every connected component of
\(I\) has a positive label. The retained weights then affinely
span a facet. Indeed the top character after removing its
highest monomial is the normalized Levi character in the
simple lowering letters of \(I\). Each active simple component
has a nontrivial representation, whose weight differences span
its root lattice. Distinct dominant fundamental coweight rays
give distinct facet orbits.

Let \(D_I\) be the degree of the **angular map** for this
character. This is the logarithmic gradient of its logarithm,
on the root torus of \(I\), up to translation and a linear
change of frame. It is dominant since the covariance at
positive real letters is positive definite. Then
\[
     p\ \ge\ \sum_{j\ {\rm usable}}
       [W:W_I]\,q a_j\,D_I.                                      \tag{1}
\]
In fact the leading equation at that facet fixes the value
of the top character by its normal component. Dividing the
other components by that value gives the angular equations.
With the retained root letters and the highest monomial
specified, the choices on the effective torus number
\([M:Q_I+\mathbb Z\lambda]=q a_j\), by the determinant in
simple roots. Every such point over a general target is simple
in the leading system. Along a general target ray tending to
infinity each lifts, by scaling with the facet normal divided
by its height and using the implicit function theorem after
extracting a parameter root. Different facets have different
scaling vectors. This is a lower bound even in the presence
of singular face zeros.

**Restriction lemma.** \(D_I\) is at least the angular degree
on any connected retained subdiagram with a positive label.
This works in arbitrary type. Retain that subdiagram \(S\),
write \(z\) for its simple lowering letters and take the other
letters to be \(\epsilon u_i\). Divide out the highest monomial.
The angular components in \(S\) tend to the smaller map.
For an omitted letter \(i\), let \(b_i\) be one plus its distance
in the omitted graph to the set of omitted nodes that are active
or adjacent to \(S\). Every omitted component has such a node
because each component of \(I\) is active.

In the normalized character a term containing \(i\) has omitted
degree at least \(b_i\). Indeed an ordered lowering word has to
start in each connected component of its support at an active
node. A first use of an inactive node needs an earlier neighbor,
or the corresponding simple lowering operator commutes to the
right and kills the highest vector. A shortest path realizes
the bound, first lowering through \(S\) from an active node if
needed. The simple-root strings permit each step. Equality
uses one copy of \(i\) and only omitted nodes of smaller
distance besides \(i\), by minimality of the path. Consequently
the \(i\)-output divided by \(\epsilon^{b_i}\) starts with
\(u_i\) times a nonzero rational function of \(z\) and the
earlier \(u\)'s. Positivity of coefficients before division by
the top character excludes identical cancellation.

At a common general angular output on \(S\), solve the new
equations successively for general scaled outputs. The triangular
diagonals are simultaneously units on every inverse. Indeed
the nonvanishing conditions are nonempty opens on source, and
each step is an invertible scaling in its new variable over the
preceding field. The leading system is regular and all these
inverses lift. This proves the restriction lemma.

## 3. Four small angular lower bounds suffice

On a chain of \(k\) nodes use \(k+1\) defining letters up to
common scale. Their ratios are root-torus coordinates. Work with
the homogeneous polynomial \(H\), so the outputs
\(G_i=t_i\partial_i H/H\) sum to its degree.

* **One end label \(d\)** and no others. For \(H=h_d\) the degree
  is at least \(1+(2^k-1)(d-1)\). Use the vertex inverse germs
  as in [the angular count](E6_ALL_SIGN_ORBITS_REVIEW.md), §4,
  now counting source points rather than graph equations.
  Set \(t_1=1\), choose a nonempty subset of size \(b\) of the
  other letters, put them equal to \(x\), and the rest zero.
  Put \(P=h_d(1,x,\ldots,x)\) with \(b\) copies. Each root of
  \(P'\) gives output \((d,0,\ldots,0)\). They are simple since
  \[
        (1-x)P'=bP-(b+d)\binom{b+d-1}{d}x^d .
  \]
  Neither 0 nor 1 is such a root. The identity and its derivative
  give \(P,P''\ne0\) there and
  \(h_{d-1}=P-\binom{b+d-1}{d}x^d\ne0\).
  The Jacobian in the nonzero varying block is proportional
  to \(I+\mathbf1\mathbf1^t\) with nonzero scalar, by the
  generating series of \(h_d\) or the cited calculation. The
  outside diagonal is \(h_{d-1}/P\). Include the coordinate
  vertex as well. Perturbing the common output puts all
  inverses inside the torus. When \(d=1\) use just the vertex.
* **A3 with middle label one alone.** For \(H=e_2\) use the
  all-equal tuple and the three projective permutations of
  \((1,1,-1,-1)\). All have equal components of \(G\). At
  the balanced signs the ordinary log-coordinate Hessian of
  \(H\) is \(tt^t-2I\). On the sum-zero subspace this has
  eigenvalues \(2,-2,-2\), and passing to \(\log H\)
  preserves invertibility. Thus the bound is four.
* **A2 with labels 11.** Here \(H=s_{(2,1)}=(p_1^3-p_3)/3\)
  in power sums. The all-equal tuple and the two projective
  permutations of the three cube roots of unity give the
  uniform output. At the latter the log-coordinate Hessian
  of \(H\) is \(-3I\), giving bound three.
* **A3 with labels 110 or 011.** Orient the chain with labels
  110 and use the same Schur formula in four letters. Beside
  the all-equal tuple take the four projective permutations
  of \((1,1,1,-8/5)\). For the axial variable \(x\),
  \(H=8+9x+3x^2\) and \(4xH'-3H\) has two simple roots,
  1 and \(-8/5\). This gives the uniform output and an
  invertible axial derivative. The log-coordinate Hessian of
  \(H\) acts on differences in the three equal positions by
  the nonzero scalar \((3+x)^2-3\). This gives bound five.

At the all-equal tuple in each case use positive covariance.
The proof uses only lower bounds, and no generic-coefficient
hypothesis about the character.

## 4. Reduction and check

For \(d\omega_1\) or \(d\omega_6,\ d\ge2\), the A5 after
deletion of 2 contributes at least \(72qd(1+31(d-1))\).
For \(d\omega_2,\ d\ge2\) both D5 facets contain an A4
chain starting at 2. They contribute at least
\(54d(1+15(d-1))\) in total. Both estimates exceed 1080.

Otherwise the three end facets all occur. Taking their angular
degrees to be at least one bounds \(p\) below by
\[
            q(126d_1+198d_2+225d_3+324d_4+225d_5+126d_6).
\]
Drop \(q\) for enumeration and allow the linear form to be
at most 1080. Keep the lexicographically larger of a label
and its opposition. After removing zero and the end rays,
295 inputs remain. For each use (1) with \(q\) restored.
Take the largest of one and the applicable bounds of §3
on **one** connected chain of each usable deletion. The six
possible facet orbit sizes are \(27,72,216,720,216,27\).
The least bound in this test is 1296, at \(\omega_4\).
Together with the previous cases this proves §1.

Run the [finite test](tools/check_e6_all_minimum.py) by

~~~sh
sage -python tools/check_e6_all_minimum.py
~~~

It constructs the Cartan matrix, enumerates the facets and
connected chains, and also checks the angular witnesses
from monomial second moments. The bound 1296 is a minimum
in this finite test. It is not asserted to be the next degree.
The [growth proof](E6_ALL_GROWTH.md) gives the uniform order
in large weight independently of this enumeration.
