# Equal monomial height with zero face value

## Statement

Work over a real angular function field and real Puiseux series
as in §2 of [the strict comparison](A_STRICT_SECOND_GUIDE.md).
The following is a project deduction. It excludes equal-height
zero-value competition against a strictly dominant type A
marking. No condition on the parity of the competing Dynkin
labels enters this step.

Let \(V\) be the sum-zero space for \(\mathrm{SL}_n\),
\(r=n-1,\ n\ge5\). Mark a strictly dominant \(\lambda\)
with height \(A>0\) and put \(K=\lambda^\perp\).
The \(r-2\) angular parameters \(z\) are independent.
At this marked critical target use
\[
 \epsilon^A y=\lambda+\epsilon Y+O(\epsilon^2),\qquad
 v_\epsilon=v+O(\epsilon),\quad v\in K\setminus\{0\}.
\]
For angular derivatives \(D\) we have
\[
             v\cdot D Y=0,\qquad Dv\cdot D Y\ne0
                           \quad(D\ne0).                        \tag{1}
\]
Indeed the projected first target is the differential of
\(C_*\prod_i |\alpha_i(v)|^{a_i/A}\), with
\(\lambda=\sum a_i\alpha_i,\ a_i>0\), \(A=\sum a_i\).
Euler's identity gives the first assertion and the weighted
variance on projective directions gives the second, as in
[the primary comparison](A_STRICT_ALTERNATE.md).
This definite form stays definite over real closed extensions.

Let an effective torus point \(s\) of a competing character
\(\Phi\) (including the trace scalar) satisfy the actual
target and conormal equations
\[
             D_{\log}\Phi(s)=y,\qquad
             D_{\log}^2\Phi(s)v_\epsilon=0.
\]
All series are over the real closure of the angular function
field. Define
\[
 w=-\operatorname{res}\dot{\log s},\quad
 H=\max_{\nu\in\operatorname{supp}\Phi}\nu(w),\quad
 g(X)=\epsilon^A\Phi(s\exp X),
\]
where the dot is \(\epsilon\partial_\epsilon\). Assume
\(H=A\). All spatial derivatives at zero are integral in
the valuation ring. Write \(g_0\) for the reduction and
\(J=\nabla^2 g(0)\), \(J_0=\operatorname{res}J\).

**Proposition.** The leading face cannot have \(g_0(0)=0\).
More generally, whenever the angular velocities below have
at least one positive order, the hypotheses force
\[
                        \operatorname{rank}J_0=1 .
\]
Only the leading face, bounded spatial derivatives, the
angular conormal and strict curvature are required. This
argument does not assert that every higher-height face is
excluded.

## 1. Angular orders and the first variation

The exposed character \(f\) is the sum of the terms of
\(\Phi\) with height \(A\). Thus \(g_0(X)=f(s_0\exp X)\)
on leading units \(s_0\). Homogeneity gives
\[
  \nabla g_0(0)=\lambda,\qquad J_0w=A\lambda,\qquad
  \lambda\cdot w=A g_0(0).                                     \tag{2}
\]
In particular \(J_0\) is nonzero and symmetric. Take the
**angular columns alone** of \(\partial_z\log s\). Derivatives
of a unit have nonnegative order because exponents are constant
rational numbers and differentiation acts on coefficients.
These columns are independent over the series field since
their images by \(J\) are the angular derivatives of the
scaled target, independent by (1). By integral invertible
column operations choose an angular derivation frame \(\delta_i\)
with
\[
           \delta_i\log s=\epsilon^{C_i}u_i,\qquad C_i\ge0
\]
and independent residues \(\bar u_i\). This is ordinary
diagonalization over the valuation ring in a fixed common
Puiseux denominator. Write \(\bar\delta_i\) for its residue
frame, which is invertible on the angular parameters. Then
\[
         J\,\epsilon^{C_i}u_i
            =\epsilon(\bar\delta_i Y+o(1)).                     \tag{3}
\]

By integrality and (1), \(C_i\le1\). For every \(C_i>0\),
\[
            \bar\delta_i J_0=0,\qquad
            J_0\bar\delta_i v=0 .                              \tag{4}
\]
The first follows from
\(\delta_i J=(\nabla^3g)(0)[\epsilon^{C_i}u_i,-,-]\).
For the second differentiate the conormal equation.
If \(C_i=1\), then \(\bar\delta_i Y=J_0\bar u_i\)
by (3). Its pairing with \(\bar\delta_i v\) vanishes
by (4), contradicting (1). Thus \(C=\max C_i<1\).
This also rules out a joint angular-radial leading motion
of order one with positive angular target rank. Adding the
single column \(\epsilon\dot{\log s}\) cannot cancel any
angular image of order one modulo \(\lambda\). More
precisely, the normalized angular residues now lie in
\(S=\ker J_0\) by (3), and \(w\notin S\) by (2).
Consequently in the joint frame the sole order-one
column is the radial one, with no angular image.

## 2. Why \(C>0\) at a zero value

If \(C=0\), the leading torus units \(s_0\) vary in
dimension \(r-2\). Their logarithmic derivative columns
are the angular residues. Include the independent scaling
direction \(w\), after clearing denominators. The resulting
family varies in dimension \(r-1\) because \(w\notin S\).
Its projective logarithmic gradient for \(f\) is fixed at
\([\lambda]\) by (2) and homogeneity.

Suppose \(g_0(0)=0\). The closure of that family is
then an irreducible component of \(f=0\), generically
smooth since the gradient is nonzero. This component has
constant log normal \([\lambda]\). It must be a translate
of the codimension-one subtorus with this normal. In fact
choose the primitive character in the rational direction
\(\lambda\) on the effective torus. Its differential
vanishes on the generic tangent space. In characteristic
zero a rational function with zero differential over
\(\mathbb C\) is constant. The component lies in the
corresponding binomial fiber, hence equals it by dimension
and primitivity. This argument takes the closure over
\(\mathbb C\), using algebraicity in the angular parameters.

That binomial would divide \(f\), giving a segment in
direction \(\lambda\) as a Minkowski summand of its Newton
polytope. Such a sum has an edge in that direction. Indeed
expose by a generic covector annihilating \(\lambda\).
Only pair differences parallel to \(\lambda\) can tie,
and the segment ensures positive length. But the polytope
of \(f\) is a face of a type A weight polytope. Every edge
is parallel to a root, by sorting the coordinates of the
exposing covector and using the tied permutation blocks.
No root is parallel to the strictly dominant \(\lambda\)
in these ranks. This proves \(C>0\) when \(g_0(0)=0\).

For a genuine competing wall the same positivity at
\(g_0(0)\ne0\) follows from the codimension count in
§2 of [the even-wall comparison](A_WALL_EVEN_SIGNS.md).
In its one-dimensional-face case the face gradient fiber
is finite and scaling fixes the value, so the remaining
dimension bound by itself need not be strict. The
independent kernel obstruction there excludes that case.

## 3. Slow directions and rank

Assume \(0<C<1\). Put \(l=\#\{i:C_i=C\}\) and
\(T=\langle \bar u_i:C_i<C\rangle\), of dimension
\(r-2-l\) inside \(S\). The directions of order \(C\)
are called fast. For every fast index \(a\), we have
\[
           T\perp\bar\delta_a Y,\qquad
                         \bar\delta_a T\subseteq T .            \tag{5}
\]
For the first assertion pair (3) for each slower index
\(i\) against the fast velocity, and vice versa. Symmetry
makes the results equal. The coefficient of order
\(1+C_i<1+C\) gives the assertion.

For the second use the derivation commutator
\[
 \delta_a u_i
     =\epsilon^{C-C_i}\delta_i u_a
       +\epsilon^{-C_i}[\delta_a,\delta_i]\log s .
\]
The commutator is an integral linear combination of the
angular frame since the frame change is invertible over
the valuation ring and derivatives preserve integrality.
The first term has positive order. In the second term
expand on the \(u_j\). Each resulting coefficient is
integral because the whole vector is integral and the
residues of the \(u_j\) are independent. The coefficients
for \(C_j>C_i\) have positive order. Reduction proves
the second assertion for all generators, hence for \(T\).

Now \(v\) and every \(\bar\delta_a v\) for \(a\) fast
lie in \(S\) by the conormal and (4). The classes of
these \(l\) derivatives are independent modulo \(T\).
Indeed a nonzero linear combination in \(T\) would
annihilate the corresponding combination of derivatives
of \(Y\) by (5), contrary to (1). Also \(v\notin T\),
since otherwise (5) puts every one of these derivatives
in \(T\). Finally the class of \(v\) is independent of
the \(l\) derivative classes, because \(v\) annihilates
every angular derivative of \(Y\) and (1) again excludes
any nonzero combination modulo \(T\). Hence
\[
             \dim S\ \ge\ (r-2-l)+l+1=r-1 .
\]
By (2) this proves rank one. But at \(g_0(0)=0\),
\(w\perp\lambda\) and \(J_0w=A\lambda\ne0\), impossible
for a symmetric rank-one matrix. This finishes the proof.

## Checks and limit of the argument

In the rank count (5), the fixed-height angular columns
are used throughout. Replacing them by arbitrary normalized
columns with a radial correction would not justify the
commutator formula as written. In particular \(C=1\)
is excluded before using any slow spans. The sole use of
strict dominance in the zero-value exclusion beyond (1)
is to rule out the direction of a root. The dimension
argument therefore works as well for a simple-vertex
marking with (1) and no root direction. For a nonzero
value, rank one still allows
\(J_0=\lambda\lambda^t/g_0(0)\), so this proof gives no
contradiction from rank alone. At \(H>A\), differentiated
spatial tensors need not be integral and (3)–(4) cannot
be inferred by this argument.
