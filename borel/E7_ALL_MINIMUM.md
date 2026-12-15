# The two smallest degrees among E7 irreducibles

**Theorem (project deduction).** On the simply connected group
of type E7 the smallest degree of a Springer–Cayley morphism
attached to a nontrivial irreducible representation is **7272**,
attained only at \(\omega_7\). The second smallest is **33664**,
attained only at \(\omega_1\). Thus the two smallest packet
counts in the [inverse classification](E7_ALL_CLASSIFICATION.md)
are 3636 and 16832 in the same order.

The two exact counts are inputs from the
[degree calculation](EXCEPTIONAL_DEGREES.md). Here we rule
out every competing highest weight, without assuming equality
in a volume bound or knowing its exact degree. This is an
extremum for irreducible trace projections. We do not compare
it with the Cayley degree, which allows arbitrary dominant
equivariant rational maps.

## 1. Facets and a finite bound

Use \(d_i=\langle\lambda,\alpha_i^\vee\rangle\) and
\(a=C^{-1}d\). For deletion of node \(j\) retain \(I\).
Use the deletion when each component \(R\) of \(I\) contains an
active node. Write \(D_R\) for the degree of the logarithmic
gradient of the **logarithm** of the retained character, on the
root torus of \(R\), removing the highest monomial. This removal
only translates the angular output. We have
\[
          N_\lambda \ge
          \sum_{j\ {\rm usable}} 2a_j o_j\prod_{R\subset I}D_R,
          \qquad o=(126,576,2016,10080,4032,756,56),
\]
where the product is over components. This is the
[facet and restriction lemma](E6_ALL_MINIMUM.md), §2. The proof
uses the implicit function theorem on a generic target ray.
The angular solution and the highest monomial on each facet
give \([P:Q_I+\mathbb Z\lambda]=2a_j\) independent lifts, and
different facets have different orders. Each \(D_R\) is at
least one by positive covariance. It is at least the analogous
degree on any active connected subdiagram by the triangular
shortest-path extension in that lemma.

Truncate each label at four. The following lower bounds on a
chain of \(k\) nodes are valid for **every** lift of a truncated
pattern. Use reversal freely. All unmentioned chain positions
have label zero.

| Chain and labels | Lower bound |
|---|---:|
| One end label \(a\ge1\) | \(1+(2^k-1)(a-1)\) using its truncated value |
| A2, \(11\) | 3 |
| A3, \(110\) | 5 |
| A4, \(0100\) | 11 |
| A6, \(p10000\) with \(p=1,2,3\) | \(7p+1\) |

The first three are [chain estimates](E6_ALL_MINIMUM.md), §3.
The last two are proved below. In the first row the bound is
monotone in the true label. The other rows use exact labels
strictly below four. No monotonicity of the actual degree is
assumed. Take a maximum over the retained chains in each
component and the product over different components. Use
the truncated heights, which are lower bounds by positivity
of \(C^{-1}\).

Among \(5^7-1=78124\) nonzero patterns just 3048 can survive
even the three usable end contributions with angular lower
bound one (omit an end if the only label is there). Applying
the displayed rules to all deletions leaves exactly
\(\omega_1,\omega_2,\omega_7\) at or below 33664. Each of these
is a single weight since no label is capped there. This finite
step is reproduced in the [checker](tools/check_e7_all_minimum.py).

## 2. Two chain estimates

Represent the A root torus by \(k+1\) letters modulo common
scale. For a homogeneous character \(f\) look for points with
\(f\ne0\) and equal components of \(D\log f\). Every simple
solution contributes to the degree by perturbing this common
output. At such a point the log-coordinate Hessian of \(f\)
on the sum-zero subspace suffices, since the rank-one term
vanishes there. The all-equal tuple works by positive covariance.

For \(e_2\) on five letters take the ten projective permutations
of \((1,1,1,-2,-2)\). The value is \(-5\), the five first
log derivatives are \(-2\), and for a column \(t\) of letters
the Hessian is
\(-2I+tt^t-\operatorname{diag}(t_i^2)\).
Its restriction is invertible by direct substitution.

For the last row on seven letters the Jacobi–Trudi identity
gives \(f=h_{p+1}h_1-h_{p+2}\). Set the letters to \(s,1^6\)
and \(F(s)=f(s,1^6)\). Stationarity on the axis means
\(7sF'-(p+2)F=0\). Up to nonzero constants and the root
\(s=1\) the three polynomials are
\[
  11s+35,\quad 17s^2+77s+140,\quad
           23s^3+119s^2+308s+420 .
\]
Each has simple nonzero roots. They avoid \(F=0\) and the
vanishing of the second derivative varying two equal letters
as \(e^u,e^{-u}\). For reproducibility, in \(h_j(s,1^6)\)
the coefficients at \(s^i\) of the value and this second
derivative are \(\binom{5+j-i}{5}\) and
\(2\binom{6+j-i}{7}\) by generating series. The checker takes
the three gcds. Symmetry splits the Hessian into the axial
line and the irreducible standard module of the other six
letters. Thus all these points are simple, and each of the
\(p\) additional roots gives seven distinct positions.

## 3. The weight \(\omega_2\)

Its two usable facets retain D6 half-spin at node 1 deletion
and E6 adjoint at node 7 deletion. We prove
\[
             N_{\omega_2}\ \ge\ 504\cdot49+168\cdot80
                       =38136>33664 .
\]

In D6 choose chirality so the character is half the sum of
\(\prod_j(s_j^{1/2}+s_j^{-1/2})\) and
\(\prod_j(s_j^{1/2}-s_j^{-1/2})\). The other chirality is
obtained by inverting one vector letter. Use
\(u_j=(s_j-1)/(s_j+1)\), \(v=\prod_j u_j\). Away from zero
denominators and when these variables are units, the logarithmic
derivatives are \((u_j+v/u_j)/(2(1+v))\). Thus set
\(u_j^2=-v,\ v^4=1,\ v\ne-1\). For each of the three choices
of \(v\) there are 32 choices of square roots with product \(v\).
None has \(u_j=\pm1\). The equations have invertible logarithmic
matrix \(2I-\mathbf1\mathbf1^t\). On passing to the root torus
the common change \(s\mapsto-s\) in all six coordinates
identifies \(u\) with its coordinatewise reciprocal, a free
involution here. We obtain 48 distinct simple solutions.
The identity adds one more.

In E6 take the point of the root torus with letter 4 a primitive
cube root and the others one. Its orbit has 80 elements. To
verify stationarity directly, partition the roots by their
coefficient at 4 modulo three. The sizes are \(18,27,27\),
and each sum of root vectors is zero. The character value is
\(6+18-27=-3\). For the three sums \(H_j\) of root outer
products in simple coordinates,
\[
          H_1=H_2,\qquad (H_0-H_1)C_{E6}=-3I .
\]
Thus the Hessian is invertible. The checker constructs all
72 roots by simple reflections and the orbit on letter
exponents modulo three by the transpose action. This last
test and the D6 calculation take place at nonzero character
values, as required for the angular system.

## Reproduction

~~~sh
python -B tools/check_e7_all_minimum.py
~~~

This verification only requires SymPy. Neither the proof nor
its enumeration uses the monodromy classification, so there is
no dependence on its packet size assertion.
