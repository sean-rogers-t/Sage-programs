# A single actual fold for every E8 highest-root multiple

Use the complex E8 and the Springer–Cayley map of the
[all-weight theorem](E8_ALL_CLASSIFICATION.md).
Let \(\theta=\omega_8\) denote the highest **root** in this
note. For every integer \(m\ge1\) take the irreducible character
\(\chi=\chi_{m\theta}\). Use \(F=D\chi\) in ordered torus
coordinates, suppressing the constant trace normalization.

**Theorem (project deduction).** The reduced irreducible
critical hypersurface \(C\) on the torus maps birationally
onto its nonconical branch \(B=\overline{F(C)}\). Over a
general point of \(B\) there is exactly one critical inverse,
an ordinary fold. A meridian exchanges exactly two actual
inverse points. This proves the local assertion on this entire
ray, including \(m\) for which the Newton volume overcounts.

The [adjoint case](EXCEPTIONAL_GAUSS_WORK.md) was known in the
project. The [end-ray determinant](WALL_DET_END_RAYS.md) and
[comparison at equal vertex orders](WALL_FOLD_FUNDAMENTAL.md)
are inputs for all \(m\). Here we exclude the remaining orders.
The argument is separate from the proof of symmetric monodromy.

## 1. A general normal from the minuscule 56

Take the first-layer fold of [the transfer proof](FIRST_LAYER_TRANSFER.md)
at the vertex \(m\theta\) with cost one at 8 and zero elsewhere.
Its height is \(H=2m\). The target and normal have expansions
\[
    \epsilon^{-H}(m\theta+O(\epsilon)),\qquad
            v_\epsilon=v+O(\epsilon),\quad \theta(v)=0 .
\]
The correction transverse to the vertex varies over the
leading branch. On a constant radial slice the leading map,
up to scalar, is the gradient of the minuscule E7 character
\(P\) on the orthogonal E7. Its critical locus is irreducible
and generically an ordinary fold by the
[residual comparison](WALL_FOLD_FUNDAMENTAL.md). The full
critical germ lifts by the implicit theorem. The additional
radial parameter and the six free transverse parameters sweep
a dense part of the actual branch, as in the transfer proof.

**The limiting normal line is general in**
\(\mathbb P(\theta^\perp)\). Take an E7 root \(\alpha\)
and evaluate \(P\) at \(\alpha^\vee(\mathrm i)\). The 32
orthogonal weights span the perpendicular six-space and
the 24 others span the seven-space. Opposite weights have
opposite character values in the second set. Thus \(D^2P\)
has kernel exactly \(\mathbb C\alpha\), and
\(D^3P(\alpha,-,-)\) is \(\mathrm i\) times the sum of the
outer products in the second set, invertible. The axial
first and third derivatives are nonzero. Consequently the
incidence \(D^2P(z)v=0\) can be solved locally for the seven
logarithmic coordinates of \(z\) as the line of \(v\)
varies freely. This establishes dominance for the selected
irreducible fold. The ranks and counts are verified
[from simple-root data](tools/check_e8_all_root_ray.py).

Any additional general critical inverse can be followed
over a Puiseux extension of this general branch chart. There
are no escaping generic inverses over \(B\) by
[logarithmic residue](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md),
and the differential of every such critical lift has image
the branch tangent by generic separability. Its Hessian
therefore kills the same \(v_\epsilon\). Let \(p\) be its
order vector in the convention \(t=\epsilon^{-p}(u+\cdots)\),
and let \(h\) be the greatest weight height there. We have
\(h\ge H\). On the exposed face write \(\psi\) for the
whole face character. At the leading unit \(u\),
\[
 D\psi=\begin{cases}m\theta& h=H,\\0&h>H,\end{cases}
                   \qquad D^2\psi\,v=0.                         \tag{1}
\]
Transporting the face by Weyl symmetry may replace \(\theta\)
in (1) by any root and \(v\) by a general vector perpendicular
to that root.

## 2. Faces and higher growth

The orbit hull is \(m\) times the E8 root polytope. Its
positive-dimensional proper faces are simplexes and one orbit
of seven-dimensional crosspolytopes. This is the shape result
in the [adjoint calculation](E8_ADJOINT_TORUS_DEGREE.md).
For characters of the multiples the following more precise
description follows from Levi restriction. Move an exposing
vector into a dominant chamber and keep the zero-cost nodes.
The component containing 8 is a chain with 8 at an end or
a D7 with 8 its vector node. Indeed retaining the trivalent
node and all three neighbors on a connected subtree through
8 already requires nodes 2 through 8. If 8 is absent the
face is a vertex. The normalized character retains exactly
the lowerings within that component. The face polynomials
are consequently

* \(h_m(z_1,\ldots,z_k)\), the complete symmetric function
  on \(z_i=t^{\mu_i}\) for a simplex with root vertices
  \(\mu_i\), \(2\le k\le8\);
* \(t_8^m P_m(t_1,\ldots,t_7)\) on the crosspolytope with
  vertices \(e_8\pm e_i\), where
  \[
       P_m=[s^m]\frac{1-s^2}
            {\prod_{i=1}^7(1-x_i s+s^2)},\qquad x_i=t_i+t_i^{-1}.
  \]

These vector letters may be used on a common finite étale
torus cover. The simplex vertices have Gram matrix \(I+\mathbf
1\mathbf1^t\), hence are independent.

When \(h>H\) a vertex is impossible. No simplex can have zero
gradient since the hypersurface \(h_m=0\) is smooth on the
torus, as in [the complete-function calculation](E6_FULL_VOLUME.md).
For the D7 facet (1) requires \(P_m=DP_m=0\). The
[D7 singular-zero lemma](E8_ALL_D7_ZEROS.md) excludes a
general ambient root-orthogonal \(v\) from these Hessian
kernels. This is the only higher-growth case.

## 3. Simplex at equal height

Write \(Y_i=D_i h_m\) and \(M_{ij}=D_iD_j h_m\) for the
log derivatives in \(z\). The projective map \([z]\mapsto[Y]\)
is finite. It has no base point, because on every coordinate
stratum the remaining complete symmetric function has no
singular torus zero. Its pullback of the hyperplane bundle is
ample. The prescribed nonzero target in (1) fixes \([Y]\).
There are therefore only finitely many possible Hessians up
to scale. For general \(v\) a kernel must contain the entire
hyperplane perpendicular to the target. Symmetry implies
\(M\) has rank one with image spanned by \(Y\). Since
\(M\mathbf1=mY\), this requires \(h_m\ne0\) and
\(M=YY^t/h_m\).

For distinct letters and for equal letters respectively the
generating series gives
\[
  M_{ij}=\frac{z_jY_i-z_iY_j}{z_i-z_j},\qquad
  M_{ii}=Y_i+2M_{ij}\quad(i\ne j,\ z_i=z_j).
\]
A zero entry of \(Y\) is impossible by pairing it with a
nonzero one. Set \(q_i=Y_i/h_m\). Distinct letters satisfy
\(z_i(1+1/q_i)=z_j(1+1/q_j)\). Equal letters force
\(q_i=q_j=-1\), hence all \(q_i=-1\), contradicting their
sum \(m\). Thus the \(q_i\) are all distinct.

The target root \(\theta\) must be in the span of these
vertices. It is not a signed vertex since all entries are
nonzero. Put \(r_i=(\theta,\mu_i)\in\{-1,0,1\}\).
By the Gram matrix the entries \(r_i\) are distinct, and
\[
          2=\sum r_i^2-\frac{(\sum r_i)^2}{k+1}.
\]
At most two entries are nonzero, forcing \(\sum r_i=0\).
This forces \(\sum Y_i=0\), impossible.

## 4. D7 at equal height, with nonzero radial target

Use the crosspolytope coordinates of §2. If \(\theta_8\ne0\)
we have \(P_m\ne0\) and
\[
       Y_i=D_iP_m=W_iP_m,\qquad W_i=m\theta_i/\theta_8 .
\]
After sign changes and permutations \(W=m e_1\) or \(m\mathbf1\).
Independent letter inversions preserve the D7 vector character
regardless of their parity.

**The angular solutions are finite.** Otherwise choose a
curve of solutions and compactify its normalization. On that
curve \(P_m/t^W\) is a nonzero constant by logarithmic
differentiation. At every puncture with nonzero order vector
the character has a pole. Otherwise its strictly positive
highest face height and \(DP_m=WP_m\) force a common zero
of the face value and gradient. Every proper face of the D7
vector hull is a simplex with complete symmetric character,
which excludes this. At all other points the monomial
relation excludes zeros of \(P_m\). A nonconstant curve in
the torus has a puncture with nonzero order vector, so this
would give a function on a complete curve with poles and
no zeros.

As in §3, the full Hessian must have rank one. The radial
entry is nonzero, so its Schur complement says
\(D_iD_jP_m=W_i W_jP_m\). Write
\(p_i=t_i-t_i^{-1}\), \(q_i=\partial_{x_i}P_m\), so
\(Y_i=p_iq_i\). The generating series gives
\[
 D_iD_jP_m=p_i p_j\,\frac{q_i-q_j}{x_i-x_j}
                    \quad (x_i\ne x_j),\qquad
 D_i^2P_m=x_iq_i+2D_iD_jP_m
                    \quad (t_i=t_j,\ i\ne j).
\]
For \(W=m\mathbf1\) no letter is pinned at \(\pm1\), and
equal traces imply equal letters. In the unequal case
\((p_j-p_i)/(x_i-x_j)=m\), and in the equal case
\(x_i/p_i=-m\). Both give \(t_i t_j=(m-1)/(m+1)\).
Thus all letters coincide at a real value if any solution
exists. On that tuple all monomials have the same sign
by parity. Their normalized first moment lies in the
crosspolytope \(\|W\|_1\le m\), a contradiction.

For \(W=m e_1\), \(p_1q_1\ne0\). Any other free letter
would have \(q_j=0\), unequal trace and nonzero mixed
derivative with 1. Hence all six others are pins. Each
\(q_j=0\) there since \(D_j^2P_m=x_jq_j=0\).
Write \(R,S\) for the numbers of plus and minus pins.
The radial character equation gives
\[
       R\frac{t_1+1}{t_1-1}+S\frac{t_1-1}{t_1+1}=6 .
\]
Indeed the D7 Casimir eigenvalue is \(m(m+12)\), the
ordinary log trace is \(m^2P_m\), and the two roots
\(e_1\pm e_j\) contribute \(2mP_m p_1/(x_1-x_j)\).
Pairs among the pins contribute zero, also at a reflection
wall by the zero corresponding second derivative. Thus
\((R-S)t_1=-6\), making \(t_1\) rational. But \(q_j\)
at any pin is a monic integral polynomial of degree \(m-1\)
in \(x_1\) by the generating series. If \(m=1\) it is one.
Otherwise \(x_1\) is an algebraic integer, so \(t_1,t_1^{-1}\)
are rational integers, impossible away from the pins.

## 5. D7 at equal height, tangent target

Orient \(\theta=e_1+e_2\) by symmetry, so \(P_m=0\) and
\(Y_1=Y_2\ne0\) with all other \(Y_j=0\). Every component
of this angular locus has dimension at most one. Indeed on
a curve with \(t_1\) constant, an escaping point would have
a leading simplex face omitting position 1. Its gradient
cannot vanish by smoothness. The gradient line would then
be in its span, impossible. Thus no such curve exists, proving
the bound by the fiber dimension theorem.

For isolated solutions the full Hessian has rank at least
two by its zero radial entry and nonzero radial mixed row.
On any moving component its rank is generically at least
three. First \(t_1t_2\) is constant there by \(dP_m=0\).
The traces \(x_1,x_2\) differ generically, since equality
of the two nonzero log derivatives would force \(t_1=t_2\).
If some \(j>2\) is free then \(q_j=0\), \(x_j\ne x_1,x_2\)
and
\[
  D_j(D_1-D_2)P_m=p_jY_1
            \left(\frac1{x_1-x_j}-\frac1{x_2-x_j}\right)\ne0 .
\]
This is a nonzero restriction of the angular block to the
kernel of the radial mixed row. If all five remaining letters
are pins, substitute \(t_1=s,t_2=A/s\) with \(A\) constant.
The two highest coefficients in \(P_m\), at \(s^m,s^{m-1}\),
are \(h_m(1,A^{-1})\) and
\((\sum_{j>2}x_j)h_{m-1}(1,A^{-1})\). The sum is nonzero
by the odd number of pins and consecutive geometric sums
have no common zero. Hence this cannot be a curve.

A rank at least three Hessian has a projective kernel of
dimension at most four. Varying over a curve gives at most
five, as do the isolated rank-two possibilities. This cannot
contain a general line in \(\mathbb P(\theta^\perp)\) of
dimension six.

## 6. The remaining vertex

An equal-height vertex must be \(\pm m\theta\) by the gradient
line. Invert and negate the output if needed. Use the stabilizer
of \(\theta\) to make the simple costs \(p_i\) nonnegative.
The vertex condition gives \(s=p_8>0\). Height equality gives
\(s\le1\), with equality only for the selected order. If \(s<1\)
some other cost is positive. The terms of first deficit \(s\)
are the first-layer roots of cost \(s\), each once by the Weyl
formula. They form a proper exposed face of the minuscule 56
after projection to \(\theta^\perp\). Projecting the gradient
equation there and comparing order \(s\) gives zero gradient
for this face sum. The transverse Hessian on \(v\) also
vanishes, by the projected kernel equation.

All such faces are simplexes or D6 crosspolytopes by the
[root check](tools/check_e8_all_root_ray.py). The exposing
height is nonzero since zero is interior to the centered
minuscule hull. Thus a simplex has independent vertices and
its gradient cannot vanish. For a crosspolytope the vanishing
of the gradient implies vanishing of the value by homogeneity.
After stripping the central monomial, the polynomial is
\(\sum_{i=1}^6(z_i+z_i^{-1})\). A stationary zero has all
letters signs and invertible Hessian in the six independent
angular directions. Its kernel cannot contain the general
normal \(v\). This proves \(s=1\).

At exactly these vertex orders or their opposites the earlier
[equal-order separation](WALL_FOLD_FUNDAMENTAL.md) applies to
every \(m\), including \(m=1\) with its different second layer.
There is no deck mate in E8. Thus only the selected ordinary
fold remains. By irreducibility and [conical inertia](CONICAL_INERTIA_THEOREM.md)
this also gives a proof of symmetric monodromy on the whole
ray without the doubly transitive classification.

~~~sh
python -B tools/check_e8_all_root_ray.py
~~~

The [second proof check](E8_ALL_ROOT_RAY_REVIEW.md) addresses
the normal and the equal-height exclusions. The computation of
the group for all eight labels uses none of the single-fold
conclusions of this note.
