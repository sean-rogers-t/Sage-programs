# Independent degree checks for the inverse character gradient

The first argument uses a real Jacobian integral. It gives uniform
growth both for the ordinary logarithmic-coordinate gradient of a
character and for the gradient of its logarithm. The second argument
checks the two smallest effective degrees in type \(E_6\) by a hand
case split and, separately, by exact enumeration. The exact degrees
of the adjoint and minuscule representations themselves are inputs
from the earlier degree calculations. The deductions here concern
their ordering among *all* nonzero dominant highest weights. No
priority claim is intended.

## 1. Uniform growth, including sequences tending to any walls

Fix a simple type of rank \(r\), weight lattice \(P\), root lattice
\(Q\), and Weyl-invariant norm. For any nonzero integral dominant
\(\lambda\) put \(\chi=\chi_\lambda\), \(M=Q+\mathbb Z\lambda\).
Write \(D=(z_i\partial_{z_i})\) in torus coordinates. Then on the
effective torus with character lattice \(M\), both maps
\[
                 D\chi,\qquad D\chi/\chi
\]
have generic degrees of order \(\|\lambda\|^r\), with upper and
positive lower constants depending only on the type and the norm.
In particular the first assertion applies to any invertible linear
change of outputs such as trace normalization.

Indeed every weight lies in \(\lambda+Q\), and every simple root
occurs as a difference of weights since its root vector acts
nontrivially by simplicity. One can therefore work on the fixed
weight torus, multiplying both generic degrees by \([P:M]\le[P:Q]\).
Both maps are dominant. At the identity the two Jacobians in log
coordinates are respectively a positive multiple of the second
moment and the covariance of the weights, with multiplicities.
Their mean is zero by Weyl symmetry and they span by irreducibility.
In any fixed basis of \(P\) the weights have all coordinates
\(O(\|\lambda\|)\), by the Weyl polytope bound. Clearing Laurent
denominators in the fiber equations gives the upper bound by
Bézout for isolated points, retaining only points of the given
domain.

Suppose along an unbounded sequence either degree divided by
\(n^r\) tends to zero, where
\(\eta=\lambda+\rho,\ n=\|\eta\|\). Pass to a subsequence with
\(n\to\infty\) and \(\eta/n\to\nu\), a unit vector. For \(s\) in the
compact weight torus \(K=(S^1)^r\), set
\[
 A_\rho(s)=\sum_{w\in W}\det(w)s^{w\rho},\qquad
 a_v(s)=\sum_{w\nu=v}\det(w)s^{w\eta}\quad (v\in W\nu).
\]
Regularity of \(\eta\) makes the characters in each sum distinct,
even for singular \(\nu\). The product \(A_\rho\prod_v a_v\)
is a nonzero integral Laurent polynomial. Its squared Haar norm
is at least one by Fourier orthogonality. Its sup norm is at most
\(C=|W|^{1+|W|}\), as is the sup norm of any subproduct.
Consequently its modulus is at least \(1/2\) on a set of normalized
Haar measure at least \(3/(4C^2-1)\). There all individual factors
have modulus at least \(1/(2C)\). This good set can vary with
\(\lambda\).

For good \(s\) and \(x\in B=[-1,1]^r\) write
\[
 f(x)=\chi(s\exp(x/n)),\qquad
 g(x)=\sum_{v\in W\nu}\frac{a_v(s)}{A_\rho(s)}\exp(v\cdot x).
\]
Here and below the exponential is coordinatewise in the chosen
basis. The Weyl character formula gives \(\|f-g\|_{C^2(B)}=o(1)\)
uniformly in good \(s\). The numerator exponent vectors tend to
the indicated \(v\), and the denominator differs from \(A_\rho(s)\)
by \(O(1/n)\) in this norm. The coefficients of \(g\) lie in a fixed
compact annulus excluding zero.

Define
\[
 J_0(g)=\det g'',\qquad
 J_1(g)=\det\begin{pmatrix}g&(\nabla g)^t\\
                            \nabla g&g''\end{pmatrix}.
\]
Each is a nonzero exponential polynomial for *every* such choice of
coefficients. For \(J_0\) take columns \(b_v=v\), for \(J_1\) take
\(b_v=(1,v)^t\). They span in each case, since the orbit spans
by irreducibility and has mean zero. In the Cauchy–Binet expansion
the terms indexed by bases have coefficients equal to a nonzero
squared minor times the product of the selected coefficients, and
exponents \(\sum v\). Order the orbit by a real linear functional
taking distinct decreasing values on it. The greedy basis has as
many elements in every prefix as its rank, while any different
basis has strictly fewer in at least one prefix. Summation by
parts shows that this basis alone maximizes the functional on
the sums. Its term survives even if other sums coincide.

Thus
\[
                \int_B |g J_0(g)J_1(g)|^2\,dx
\]
is positive, uniformly by compactness of the coefficient annuli.
Indeed a nonzero real-analytic exponential polynomial cannot vanish
on the open box. The same lower bound, reduced by a factor two,
holds for \(f\) for large \(n\). All factors are uniformly bounded.
It follows that for each good \(s\) there is a set of \(x\)'s of
uniformly positive volume where \(|f|,|J_0(f)|,|J_1(f)|\) are all
bounded below by a fixed positive constant. One may take the set
where the squared product exceeds half the uniform lower bound for
its average.

Finally set \(s=\exp(i\theta)\). In these \((x,\theta)\) coordinates
the two maps divided by \(n\) are \(\nabla f\) and \(\nabla f/f\).
They take the selected set into a fixed ball in \(\mathbb C^r\).
Their \(x\)-derivative matrices have complex determinants \(J_0(f)\)
and \(J_1(f)/f^{r+1}\), respectively, by the Schur complement.
The \(\theta\)-derivative columns are \(in\) times the corresponding
\(x\)-columns, so the absolute real Jacobian is \(n^r\) times the
squared modulus of the relevant determinant. Its integral is at
least \(c n^r\). The parametrization of the annulus is injective
with \(\theta\in[0,2\pi)^r\). Local change of variables on a
countable partition into injective pieces bounds the integral by
the volume of the ball times the generic degree on the weight
torus. Exceptional algebraic target sets have measure zero.
This contradicts the sequence assumption. Bounded weights pose
no issue since the degrees are positive and there are only
finitely many such weights. This proves both bounds.

## 2. A facet contribution on the effective torus

For the rest use \(E_6\) with edges \(13,34,45,56,24\), squared
root length two, \(d_i=(\lambda,\alpha_i)\) and
\(a_j=(\lambda,\omega_j)\). Write \(q=[M:Q]\), equal to one or
three. Let \(I\) be the diagram obtained by deleting \(j\).
Keep the deletion if every component of \(I\) has some \(d_i>0\).
Put \(Q_I=\sum_{i\in I}\mathbb Z\alpha_i\). On the root torus
with characters \(Q_I\), use coordinates \(x_i=t^{-\alpha_i}\)
and the polynomial \(f_I\) obtained by factoring \(t^\lambda\)
out of the face character. Write \(D_I\) for the generic degree of
\(D\log f_I\) on this torus. Then
\[
              p(\lambda)=\deg_M D\chi_\lambda
       \ \ge\ \sum_{j\ {\rm kept}}
                [W:W_I]\,q a_j\,D_I.                         \tag{1}
\]

To see the face description, lowering words omitting \(j\) span
the top \(\omega_j\)-weight space, an irreducible highest weight
Levi module with the retained labels. The constant term of \(f_I\)
is one. Each active simple component has full-dimensional weight
polytope and an inactive component contributes a point. Thus the
kept faces are facets, with distinct orbits by the dominant
normal rays and stabilizers \(W_I\). In the disconnected case
\(f_I\) factors and the degrees multiply. Each factor has
positive degree by covariance at positive real coordinates.

Here is a lattice check for (1). Let \(L=M\cap\mathbb R Q_I\)
and let the image of \(M\) under pairing with \(\omega_j\)
be \((1/e)\mathbb Z\). Then \(q=e[L:Q_I]\), and the primitive
height is \(h=e a_j\). Splitting the lattice into \(L\) and a
transverse generator gives a chart in which, with the sign of
the radial letter \(z\) chosen suitably,
\[
                 \chi=z^{-h}(H(u)+O(z)).
\]
The angular variables \(u\) are torus coordinates for \(L\).
The character \(H\) is a monomial times the pullback of \(f_I\),
so the angular map \(D_u\log H\) has degree \([L:Q_I]D_I\)
by an invertible affine change of outputs and a finite isogeny.
For target \(c/\epsilon\) with \(c\) general, put
\(z=\epsilon^{1/h}v\). The leading radial and tangential equations
read \(-hH=v^h c_z,\ D_uH=v^h c_u\). Every regular angular
inverse at general direction has \(h\) simple nonzero radial
lifts, and the implicit function theorem lifts the combined
solutions. Distinct facets give different valuation rays, so the
counts add. This proves the lower bound without any requirement
excluding other lifts with initial cancellation.

## 3. Restricting angular degree to a smaller subdiagram

Suppose \(J\subseteq I\) is a nonempty subdiagram with a positive
label in each of its components. Then
\[
                               D_I\ge D_J.                    \tag{2}
\]
Here \(D_J\) uses the restricted labels. This also works in other
finite types. To check the passage from a smaller chain, scale
\(x_l=\epsilon^{c_l}y_l\) for \(l\in I\setminus J\), using
distinct powers of two for the positive costs \(c_l\). Leave
the letters in \(J\) unscaled. The cost-zero part is \(f_J\).

Fix an omitted \(l\). Every lowering monomial containing it has a
connected component of its support containing \(l\) and reaching a
positive label. Indeed the first lowering operator to act in that
component commutes past the earlier operators on other components,
so it must act nontrivially on the highest weight line. Conversely
a simple path from a positive node to \(l\) yields a monomial using
each vertex of the path once. At each new vertex the current
simple coroot pairing is positive by the preceding adjacent
lowering. Thus the minimum cost \(b_l\) in \(x_l\partial_l f_I\)
is that of a simple path from \(l\) to a positive node, counting
only omitted vertices. Every term at that cost uses precisely
the omitted vertices on a minimizing path once. Distinct subsets
of omitted vertices have different costs by binary encoding. In
particular paths tied inside \(J\) cause no ambiguity.

Write \(p_l\) for the resulting omitted incidence vector.
Its \(l\)-entry is one, and an omitted \(i\ne l\) in this vector
satisfies \(b_i<b_l\) by taking a suffix of the path.
It follows that after ordering by \(b_l\), the exponent matrix
is unit triangular. Divide each omitted angular output by
\(\epsilon^{b_l}\). The limiting map is
\[
             (x_J,y)\ \longmapsto\
       \left(D\log f_J(x_J),\
          \left(y^{p_l}F_l(x_J)/f_J(x_J)\right)_l\right),
\]
with nonzero polynomials \(F_l\) by positivity. At a general
retained target all \(D_J\) solutions are regular and avoid
each excluded divisor, since these have smaller dimension.
The other equations have a unique regular torus solution there.
Deforming gives (2). Equivalently one may choose a nearby
general output after the implicit lifts.

## 4. Three sufficient chain tests

For type \(A_k\) use \(k+1\) projective letters \(t_i\), with
root coordinates the successive ratios. For a homogeneous
character \(H\) of degree \(d\), the angular outputs
\(t_i\partial_i H/H\) sum to \(d\) and differ from the previous
coordinates by an affine isomorphism. Reversing a chain does not
affect its degree.

* On a chain with labels \((d,0,\ldots,0)\), \(d\ge1\),
  the degree is at least \(1+(2^k-1)(d-1)\).
* On \(A_3\) with labels \((0,1,0)\) it is at least four.
* On \(A_3\) with labels \((1,1,0)\) it is at least five.

For the first take \(H=h_d\), the complete symmetric polynomial.
Here is the count with all derivative roots in the
[angular vertex argument](E6_ALL_SIGN_ORBITS_REVIEW.md).
Use \(t_1=1\) and the target \((d,0,\ldots,0)\).
Besides the coordinate vertex, choose any nonempty subset of
the other letters of size \(m\), giving those letters a common
value \(z\) and the rest zero. Take every root of \(P'(z)\) for
\[
 P(z)=\sum_{i=0}^d {m+i-1\choose i}z^i,\qquad
 (1-z)P'=mP-(m+d){m+d-1\choose d}z^d.
\]
Such roots avoid zero and one, and \(P,P''\) are nonzero there
by the equation and its derivative. Thus there are \(d-1\)
distinct choices. By symmetry all first derivatives on the
selected block vanish, and the ordinary Hessian there is
\(P''(I+\mathbf1\mathbf1^t)/(m(m+1))\), by the generating
function for \(h_d\). The angular Jacobian on that block is
this matrix times \(z/P\). At every zero letter its row is
diagonal, with entry \(h_{d-1}/P\ne0\) since
\(h_{d-1}=P-{m+d-1\choose d}z^d\). At the coordinate vertex
the Jacobian is the identity on the free letters. A nearby
general target moves every germ into the torus. This proves
the first test.

The remaining tests use the central target \((d/4,\ldots,d/4)\).
In both cases the all-equal point is regular by covariance.
For \(H=e_2\) take the three other projective permutations of
\(t=(1,1,-1,-1)\). There \(H=-2\) and each angular coordinate
is \(1/2\). The logarithmic Jacobian is
\(I-tt^t/2-\mathbf1\mathbf1^t/4\), of rank three.
For \(H=s_{(2,1)}=e_1 e_2-e_3\) take the four permutations
of \((1,1,1,-8/5)\). Here \(H=32/25\),
\(\partial_i H=e_1^2-t_i^2\) and each angular coordinate is
\(3/4\). Differentiation gives eigenvalue \(-13/16\) on the
two differences of the first three letters, and \(65/4\) on
the line generated by \((1,1,1,-3)\). This checks regularity,
with the scalar direction removed.

## 5. Two smallest effective degrees, by hand

The known evaluations are
\[
                p(\omega_2)=918,\qquad
                p(\omega_1)=p(\omega_6)=1080.
\]
For the first see the [large-target check](EXCEPTIONAL_LARGE_TARGET_AUDIT.md)
and [degree proof](EXCEPTIONAL_DEGREES.md). For the other two see
the [minuscule calculation](EXCEPTIONAL_MINIMAL_MONODROMY.md).
Here is an independent exclusion of every other weight.

The orbit counts in order \(1,\ldots,6\) are
\((27,72,216,720,216,27)\). The relevant linear forms are
\[
\begin{split}
3a_1 &=4d_1+3d_2+5d_3+6d_4+4d_5+2d_6,\\
a_2 &=d_1+2d_2+2d_3+3d_4+2d_5+d_6,\\
3a_3 &=5d_1+6d_2+10d_3+12d_4+8d_5+4d_6.
\end{split}
\]
Diagram symmetry exchanges \(1,6\) and \(3,5\).
One has \(q=1\) exactly when \(d_1-d_3+d_5-d_6\equiv0\bmod3\).
Except on single end rays all three end deletions are active
and their coarse sum, taking angular degrees one, is
\[
            q(126,198,225,324,225,126)\cdot d.               \tag{3}
\]

On \(d\omega_1\) with \(d\ge2\), deletion 2 gives a chain \(A_5\)
with active end and contributes at least
\(72d(1+31(d-1))\). Use symmetry for \(d\omega_6\).
On \(d\omega_2\) with \(d\ge2\), the two long-end deletions
each retain an \(A_4\) with active end 2. Together they give
at least \(54d(1+15(d-1))\).

Next suppose \(d_1>0\), using symmetry if \(d_6>0\) instead.

* If \(d_6>0\) also, deletions 3 and 5 are both active and
  together give at least \(2\cdot216\cdot3\).
* If \(d_6=0\) and some \(d_2,d_4,d_5\) is positive, deletion 3
  is active with \(q a_3\ge4\) by integrality and \(3a_3\ge11\).
  Thus its contribution plus (3) is at least
  \(216\cdot4+126+198>1080\).
* It remains that the support is precisely \(\{1,3\}\).
  If \(d_3\ge2\), deletion 2 has the active-end chain
  \(3,4,5,6\), giving angular degree at least 16.
  If \(d_3=1\) and \(d_1\ge3\), use the single node 1 in
  deletion 2, giving at least \(72\cdot5\cdot3=1080\)
  before counting the other ends. If \((d_1,d_3)=(2,1)\),
  \(q=3\) suffices in (3). For \((1,1)\) use \(1,3,4\)
  in deletion 2, giving \(72\cdot3\cdot5=1080\), again
  with the other ends still to count.

Finally take \(d_1=d_6=0\), with at least one of \(d_3,d_4,d_5\)
positive. If \(d_3\ge2\), the chain \(3,1\) in deletion 2
gives at least \(72\cdot4\cdot4\), and likewise for \(d_5\).
For \(d_4\ge2\) with \(d_3+d_5>0\) the single node 4 gives
at least \(72\cdot8\cdot2\). If \(d_3=d_5=0\) instead, use
\(4,3,1\), giving at least \(72\cdot6\cdot8\).
This leaves binary triples \((d_3,d_4,d_5)\), up to reversal.
The label \(d_2\) may still be arbitrary.

| Triple | Angular test and resulting lower bound |
|---|---|
| \(010\) | \(3,4,5\) in all three end deletions gives \(4\cdot324\). |
| \(100,101\) | \(1,3,4\) in deletion 2 gives \(72\cdot4\cdot4\) or more, since \(q=3\) for \(100\). |
| \(110\) | \(q=3\), so deletion 2 gives \(72\cdot3\cdot5=1080\) plus positive contributions at both other ends. |
| \(111\) | \(4,3,1\) in deletion 2 gives at least \(72\cdot7\cdot5\). |

This completes the comparison. It uses only lower bounds for
angular degrees and does not require the exact degree for any
further weight.

## 6. Independent exhaustive check

Run `python -B tools/check_e6_all_growth_review.py`.
The [checker](tools/check_e6_all_growth_review.py) verifies the
inverse Cartan rows, the Levi subgroup counts and both special
\(A_3\) Jacobians by exact arithmetic. It enumerates *all*
nonzero weights off the three single end rays for which (3)
without \(q\) is at most 1080. There are 553, reduced to 191
after \(q\) and 33 after all active facets are counted with
angular degree one. At each active component it then takes the
best of the three chain tests over all oriented simple paths,
multiplying the results on disconnected components. The smallest
bound on the list of 553 is 1296 at \(\omega_4\). This is a
minimum of the computed lower bounds on that list.

For comparison the 33 coarse survivors have the following 22
representatives up to duality, with labels in numerical order.
The checker prints the two bounds for each representative.

```text
000100  000200  000300  001000  001010  001110  002020  003000
003100  010100  010200  013000  020100  020200  023000  030100
101000  104000  202000  303000  401000  502000
```

## 7. The second smallest degree on the actual simply connected group

The two smallest degrees **on the actual group** in the same
irreducible class are
\[
       1080\quad(\omega_1,\omega_6),\qquad
       2754\quad(\omega_2\text{ alone}).
\]
Indeed the actual degree is \(3p/q\). For \(q=1\) the comparison
in §5 suffices. The two long end rays with \(q=3,\ d\ge2\)
already give \(p\ge72\cdot3d(1+31(d-1))>2754\).

For \(q=3\) off the end rays, (3) leaves only 186 candidates,
since its linear form before the factor \(q\) is at most 918.
The checker in §6 gives a lower bound exceeding 2754 by
the three chain tests in every case except
\[
                \omega_3,\quad 2\omega_1+\omega_3
                           \quad\text{and their duals}.
\]
Here are two additional regular angular tests, again at the
central target and counting the all-equal tuple each time.

* For \(\omega_3\), deletion 2 contains \(1,3,4,5\), with
  character \(H=e_2\) in five letters. At the ten permutations
  of \((1,1,1,-2,-2)\), \(H=-5\) and every angular output
  equals \(2/5\). The log Jacobian acts on differences within
  the two equal groups by \(3/5\) and \(6/5\), respectively.
  In the remaining projective direction use
  \(P(x)=H(1,1,1,x,x)=3+6x+x^2\). The root \(-2\) of
  \(5xP'-4P=6(x-1)(x+2)\) is simple. Thus the angular
  degree is at least 11, giving \(p\ge72\cdot6\cdot11\).
* For \(2\omega_1+\omega_3\), deletion 2 contains \(1,3,4\)
  with character \(H=s_{(3,1)}=h_3h_1-h_4\). On
  \((1,1,1,x)\) one obtains
  \[
      P(x)=3(x^3+3x^2+6x+5),\qquad
      xP'-P=3(x-1)(2x^2+5x+5).
  \]
  Take both roots of the quadratic and all four permutations.
  Their central outputs are one. At these roots \(P\ne0\)
  and the axial derivative is nonzero by simplicity.
  On differences among the first three letters the eigenvalue
  of the log-coordinate Hessian of \(H\) is
  \(x^3+6x^2+21x+20\), nonzero at both roots. In fact the
  two remainders modulo \(2x^2+5x+5\) are
  \((45+27x)/4\) and \((45+39x)/4\) for \(P\) and the
  eigenvalue. Dividing the latter by \(P\) gives the angular
  Jacobian eigenvalue there. Thus the angular degree is at
  least nine, giving \(p\ge72\cdot12\cdot9\).

The checker verifies the counts and these two tests using
integer moments and rational polynomial reduction.
