# An earlier angular variation at a pin

This is a project deduction in the
[radial residual chart](A_STRICT_ALTERNATE_FOLD.md) for
strict type A. Assume \(c=1,\ j=0,\ \lambda\cdot w=0\),
and use the largest pure angular order \(0<C<1\), of
multiplicity \(l\). Work with the real moving family and
actual conormal in rank \(r=n-1\ge4\). All vector-letter
entries of \(\lambda\) in this note are **nonzero**.
They are distinct by strictness.

**Theorem.** If \(q_0=\nu g(0)>p\), where \(p\) is the
maximum positive pin order or zero, the least order \(a\)
of the nonconstant terms in \(G(\epsilon^C X)\) is \(C\).
In particular \(p\le C/2\). This includes \(q_0=\infty\).

The proof gives two tests. In one, the limit alternant
has a prescribed quadratic term and the denominator forces
a divided-difference constraint. In the other we eliminate
the normal variable and use the real bounded chamber
obstruction in two different coordinate systems.

## 1. Coefficients through the first possible cubic

Write \(K=\lambda^\perp,\ e=\lambda/\|\lambda\|\), and put
\[
      \eta=1-C,\quad \delta=C-p,\quad
      V(X)=\epsilon^{-C}\big(g(\epsilon^C X)-g(0)\big)
                                      -\lambda\cdot X .
\]
Then \(\nabla V=G(\epsilon^C X)-\lambda\) and the linear part
of \(V\) has order at least one. We have \(a\le C\) since
\[
     D^2g(0)w_\epsilon=A\lambda+O(\epsilon),
                      \qquad w_\epsilon=-\dot{\log s}.
\]
Assume \(a<C\). As in the
[three-jet argument](A_STRICT_ALTERNATE_JETS.md), the
leading potential is independent of \(T+\mathbb R w\),
where \(T\) is the span of normalized angular residues below
\(C\). Its gradient vanishes along the reduced angular
family. Adding \(T+\mathbb R w\) to that family fills \(K\)
densely by independence of the angular residues and \(w\).
Thus the leading potential has a repeated factor \(\lambda X\).
If \(a\le0\) this contradicts the weighted harmonic argument
of the [primary test](A_STRICT_ALTERNATE.md). Consequently
\(a>0,\ p<C\) by the wall displacement test.

The radial Weyl equation of the same proof, differentiated
before scaling, now gives
\[
                 \Delta \nabla V
                    =-\epsilon^{2C}(Dd)(\epsilon^C X)\lambda
                                      + O(\epsilon^{a+\delta}).
             \tag{1}
\]
Here \(d\) is the Weyl drift and \(D\) denotes spatial
differentiation before the \(\epsilon^C\) substitution.
Indeed the term with \(d\) times the Hessian of \(g\)
has order at least \(a+C-p\), and the error from the
gradient in the displayed term has order at least
\(a+2\delta\). The scalar eigenvalue contributes at
order \(2C\), larger than \(a+\delta\).
For \(p>0\), \((Dd)(0)\lambda\) has order exactly \(-2p\)
by the negative sum of squares upon pairing with \(\lambda\).
Thus \(a\le2\delta\). This gives \(p\le C/2\) directly
if \(a=C\).

The leading gradient has constant Laplacian by (1).
The leading potential therefore has degree at most three,
since a higher top form would be harmonic with a repeated
real factor. When \(a<2\delta\) it is quadratic, and the
trace of \(D^2 g(0)\) has order at least \(-p\) by the
radial Weyl equation. This quadratic is proportional to
\((\lambda X)^2\), with nonzero trace. Hence
\[
                          \delta\le a\le2\delta .
                 \tag{2}
\]
This excludes \(p=0\) in the present case.

Put \(m=\min(C,2\delta,a+\eta)\). Every coefficient
of \(V\) at orders **strictly below \(m\)** is a constant
multiple of \((\lambda X)^2\). Here are details.

* The fast angular family can be augmented by all slower
  angular flows, each slow derivative of order
  \(\beta_i<C\) being multiplied by \(\epsilon^{C-\beta_i}\).
  Also use \(\epsilon^C\dot{\ }\) as a further flow.
  The displacements divided by \(\epsilon^C\) then project
  onto \(K\) with full rank, by independence of the
  normalized angular residues and \(w\). The parameter
  \(\epsilon\) changes by a ratio \(1+O(\epsilon^C)\).
  With the original normalization,
  \(\nabla V=O(\epsilon^C)\) along the resulting family.
  The \(e\)-component of the scaled displacement is
  \(O(\epsilon^{\min(\eta,q_0)})\), since every angular
  velocity before normalization pairs with \(\lambda\)
  to order at least one, and
  \(\lambda\cdot w_\epsilon=O(\epsilon^{\min(q_0,1)})\)
  by the scalar radial identity. The rescaled derivations
  preserve these order bounds in all flow coefficients.
* We have \(a+q_0>C\) by \(q_0>p\) and (2). By inversion
  of the projected formal parameters and the order \(a\)
  bound on all positive spatial derivatives of \(V\),
  it follows that \(\nabla V|_K\) has order at least
  \(\min(C,a+\eta)\). Thus the potential coefficients below
  \(m\) have a repeated factor \(\lambda X\).
* By \(a+\delta\ge2\delta\), equation (1) gives constant
  Laplacian for those potential coefficients. Harmonic
  squarefreeness applied to any top degree greater than
  two proves the assertion.

In particular \(D^2 g(0)\) has order at least \(-p\),
and \(D^3 g(0)\) has order at least \(m-2C\).
In the case \(2\delta<\min(C,a+\eta)\) the same
argument gives a repeated factor \(\lambda X\)
also at order \(2\delta\).

## 2. A bounded initial alternant from three orders

Set \(b=C-m/2\), so \(b\ge p>0\).
Write \(\mathcal D\) for the denominator alternant with
centered exponents. When \(q_0>b\), the coefficients of
\[
             N(X)=\epsilon^{-b}g(\epsilon^b X)
                \frac{\mathcal D(s\exp(\epsilon^b X))}
                     {\mathcal D(s)}
              \tag{3}
\]
are integral through degree three by the preceding bounds.
The denominator ratio has integral coefficients by the
Vandermonde formula. The constant term of \(N\) reduces
to zero and its linear term to \(\lambda X\).

**Claim.** All coefficients of (3) are integral, so the
reduction is a common-nilpotent determinant by the
[lattice lemma](A_STRICT_ALTERNATE_ALTERNANT.md).

If necessary translate \(X\) by \(\epsilon^d X_0\) for
generic \(X_0\) and sufficiently large \(d\), so the
constant term becomes nonzero. All coefficient orders
have a uniform lower bound from the finite exponential
sum in the numerator, so this preserves coefficients
through order zero and the required integral bounds.
Reversing this translation preserves integrality as well.

Let \(u=N(0)\), of positive order. For the numerator
evaluation basis at this center write
\[
      N=u\det[\exp(X_j B)e_j]_j,\qquad
      B=\epsilon^b E^{-1}\operatorname{diag}(M_i)E
\]
as in the [cycle calculation](A_STRICT_PINNED_CYCLES.md).
Thus \(d_i=uB_{ii}\) is a unit reducing to \(\lambda_i\),
and \(\sum d_i=0\). The principal minors through order
three of \(u B\) are governed by the squarefree coefficients
of \(N\). For a pair let \(P_{ij}\) be its off-diagonal
product in \(uB\) divided by \(d_i d_j\). Let \(T_1,T_2\)
be the two opposite triangle products of \(uB\) divided by
\(d_i d_j d_k\). Then
\[
      P_{ij}=1+O(u),\quad
      T_1+T_2=P_{ij}+P_{jk}+P_{ki}-1+O(u^2),\quad
      T_1 T_2=P_{ij}P_{jk}P_{ki}.
\]
In particular the sum of \(T_1-1,T_2-1\) is \(O(u)\) and
their product \(O(u^2)\), giving \(T_1,T_2=1+O(u)\).
Gauging entries from vertex 1 to equal the corresponding
\(d_j\) gives
\[
                    B=u^{-1}\mathbf1 d^t+J,\qquad J=O(1).
              \tag{4}
\]
Since the rank-one part squares to zero,
the coefficient of \(X_i^2 X_j\) for \(i\ne j\) is
\[
  \tfrac u2\big((B^2)_{ii}B_{jj}-(B^2)_{ji}B_{ij}\big)
       =\frac{d_i d_j}{2u}\big((J\mathbf1)_i-(J\mathbf1)_j\big)+O(1).
\]
Consequently \(J\mathbf1\) is a multiple of \(\mathbf1\)
modulo \(u\). The lattice generated by the ordinary coordinate
vectors and \(u^{-1}\mathbf1\) is \(B\)-stable by (4).
All Taylor columns therefore lie in this lattice of determinant
order \(-\nu u\), proving the claim.

More generally all terms of the scaled potential \(V\)
of degree at least four have order **strictly above \(m\)**.
For \(q_0>b\) this follows from the claim after division by
the integral unit denominator series and returning to scale
\(C\), since \((j-1)(C-b)>m\) for \(j\ge4\).

If \(p<q_0\le b\), put \(t=C-q_0\), so
\(m/2\le t<\delta\). Work instead with the numerator ratio
at scale \(C\) divided by its value at zero. Its linear terms
have orders \(t\). The quadratic terms have order at least
\(t+\delta>2t\) and terms of degree at least three have
order at least \(t+m\), by the preceding potential bounds
and the denominator bounds \(j\delta\) in degree \(j\).
Indeed \(m\le2\delta\) and the product of a quadratic potential
term by a denominator linear term costs at least \(t+2\delta\).
The pair products in the evaluation matrix thus have orders
exactly \(2t\), and opposite triangle products have sum of
order at least \(t+m\le3t\) and product of order \(6t\).
Each triangle costs at least \(t+m\). As \(m\ge\delta>t\)
by (2), splitting a longer cycle along a chord gives cost
strictly greater than \(t+m\). Products of cycles of total
length at least four also cost strictly more, by the loop,
pair and triangle bounds. This controls every exponential
determinant term since its paths close to walks. Removing
the denominator preserves the conclusion by the same order
bounds.

## 3. A divided-difference identity at the pin scale

We exclude \(2\delta<\min(C,a+\eta)\). Now \(b=p\)
and \(q_0>b\). The reduction of (3) is \(D\), a determinant
of columns \(\exp(X_i B)v_i\) with \(B\) nilpotent.
Write \(L=\lambda X\). The scalar before multiplying
by the denominator reduces, through degree three, to
\[
                  L+\tfrac12 hL^2+\tfrac12 L^2 L_1(X)
\]
for some constant \(h\) and linear \(L_1\), by §1 applied
in degrees two and three. Let \(d_0\) and \(D_0\) be the
gradient and Hessian at zero of the log of the reduced
denominator ratio. The latter matrix has off-diagonal entries
\[
   (D_0)_{ij}=
       \begin{cases}
        1/z_{ij}^2 & \nu(s_i/s_j-1)=p,\quad
               z_{ij}=\operatorname{res}\epsilon^{-p}(s_i/s_j-1),\\
        0&\text{otherwise}
       \end{cases}
\]
by the Vandermonde formula. Put \(b_i'=(d_0)_i+h\lambda_i/2\).
Then \(D\) has quadratic term \(L(b'\cdot X)\), and
\(\widetilde D=e^{-b'\cdot X}D\) has expansion
\[
              \widetilde D=L+
                 \tfrac12 L\big(X^tD_0 X+ L L_2(X)\big)
                         +\text{terms of degree at least four}
              \tag{5}
\]
for a linear \(L_2\).

We show that for some scalars \(c_i,r_i\),
\[
           \frac{2(D_0)_{ij}}{\lambda_i\lambda_j}
                    +c_i+c_j
                 =\frac{r_i-r_j}{\lambda_i-\lambda_j}
               \qquad (i\ne j).
              \tag{6}
\]
Use the column reduction of the
[three-jet lemma](A_STRICT_ALTERNATE_JETS.md), with
one change for the quadratic term. Namely, normalize
\(\sum_i v_i=0\) and identify the span with
\(\mathbb C^n/\langle\mathbf1\rangle\), with the same
argument over an algebraic closure. In the lifted matrix
\[
                 B=\begin{pmatrix}T&h_0\\\lambda^t&0\end{pmatrix}
\]
choose \(T_{ii}=b'_i\). The zero lower-right entry is
achieved as before since the bottom functional composed
with \(B\) is nonzero on the column span. Let
\(\Lambda=\operatorname{diag}\lambda_i,\ D_b=\operatorname{diag}b'_i\).
Multiply each exponential column by \(e^{-b'_iX_i}\).
Its lower row has linear term \(s_i=\lambda_i X_i\)
and zero quadratic term, the latter by the pure quadratic
coefficients of \(\widetilde D\). The upper lifted matrix
is
\[
             U=I+(T-D_b)X+\tfrac12 N X^2+\cdots ,
       \qquad N=T^2+h_0\lambda^t-2TD_b+D_b^2 ,
\]
using diagonal \(X\) in matrices. The determinant is the
lower row times \(U^{-1}\mathbf1\det U\) by the quotient
calculation. The mixed quadratic coefficients therefore
give \(T-D_b=u\Lambda\) with \(u\) skew. Consequently
\[
       N_{ij}=\lambda_j(m_{ij}+(h_0)_i),\qquad
       m_{ij}=(u\Lambda u)_{ij}+(b'_i-b'_j)u_{ij},
                      \quad m=m^t .
\]
As in the cubic expansion of the three-jet lemma, the
coefficient of \(s_i^2s_j\) in twice the cubic part of
\(\widetilde D\) is
\[
                \frac{m_{ii}+(h_0)_i-m_{ij}-(h_0)_j}{\lambda_i}.
\]
Indeed the extra lower-row cubic affects pure cubes only.
On the other hand (5) makes this coefficient
\(\gamma_i+b_{ij}\), where \(\gamma_i\) is the coefficient
of \(s_i^3\), and
\[
           b_{ij}=2(D_0)_{ij}/(\lambda_i\lambda_j)+c_i+c_j,
           \qquad L_2(X)=\sum c_i s_i .
\]
Multiplying by \(\lambda_i\) and subtracting the interchanged
identity gives (6) with \(r_i=m_{ii}+2(h_0)_i-\lambda_i\gamma_i\).

Partition the indices into maximal pin clusters, including
singletons. Entries of \(D_0\) off the diagonal are positive
within clusters and zero between them. The growth vector
\(w\) is constant on each cluster. There are at least two
clusters since \(w\ne0\) in the sum-zero space.
For any three indices in separate clusters, summing (6)
after multiplication by \(\lambda_i-\lambda_j\) shows
that \((\lambda_i,c_i)\) at those three indices are collinear.
With at least three clusters all these points lie on one
line, by fixing two clusters at a time. Applying the same
sum with a pair from a nonsingleton cluster and a third
index outside then forces that within-cluster entry of
\(D_0\) to vanish, impossible since \(p>0\).

With just two clusters \(I,J\), the sum of the \(\lambda_i\)
on each is zero by \(\lambda\cdot w=0\). Both clusters then
contain both signs. Using the four cross identities for
\(i,i'\in I,\ j,j'\in J\) gives
\[
          (c_i-c_{i'})/(\lambda_i-\lambda_{i'})
            =(c_j-c_{j'})/(\lambda_j-\lambda_{j'}).
\]
Thus the slopes agree with one constant, with intercepts
\(c_I,c_J\) on the two clusters. Subtracting two cross
equations through a common \(j\) now gives
\(2(D_0)_{ii'}/(\lambda_i\lambda_{i'})=c_J-c_I\),
with the opposite constant on \(J\). Both constants must
be negative by choosing opposite signs in each cluster.
This contradiction finishes this case.

## 4. The first angular reaction

It remains that \(m=\min(C,a+\eta)\le2\delta\). In particular
\(a<m\). The leading potential is now \(\tau x^2/2\)
with \(\tau\ne0,\ x=e\cdot X\). Write
\[
  d_*=C-a,\qquad \theta=m-a=\min(d_*,\eta),\qquad
                  \kappa=A\|\lambda\| .
\]
To keep the radial equation exact use the following
coordinates in the ambient space. Let
\(L=(T+\langle w,e\rangle)^\perp\) of dimension \(l\),
and work on the plane
\[
      X=Z+xe+y f_\epsilon,\qquad
              Z\in L,\qquad f_\epsilon=\operatorname{pr}_K w_\epsilon .
\]
Here \(f_\epsilon\) reduces to \(w\). The plane is
complementary to \(T\), though it need not be orthogonal
to \(T\). Follow the fast angular flows with slow corrections
keeping the actual displacement in this plane, as in the
[second angular contact](A_STRICT_ALTERNATE_FOLD.md).
This uses the inverse projection of the normalized slow
columns onto the quotient by this plane, invertible in
residue, hence the corrections have positive order.
The resulting displacement has independent \(Z\)-projection
in residue. Use its actual \(Z\)-projection after scaling as
parameter. The remaining coordinates are \(x_\epsilon(Z)\)
of order at least \(\eta\), and an integral \(y_\epsilon(Z)\).
Their transverse output \(\bar Y'\) lies in
\(\bar Y+(T^\perp\cap K)\) with rank \(l\), by the
same slow-column and symmetric-Hessian argument as there.
Its coordinates in this plane of targets are equivalently
\[
                     P=\operatorname{pr}_L Y',\qquad
                     t=w\cdot Y' .
\]
Indeed \(w\) is independent of \(T\) and is perpendicular
to \(L\). Write \(t_0=w\cdot Y\).

The radial equation in the ambient spatial variables is
\[
     \nabla V\cdot w_\epsilon
       =\epsilon(Y+O(\epsilon))\cdot w_\epsilon
        +\epsilon^C\big(\kappa x+(A-C-\dot{\ })V
                                  + C\nabla V\cdot X\big).
                \tag{7}
\]
This follows by differentiating the definition of \(V\)
at fixed \(X\), including the exponent \(\epsilon^C X\).
In the plane this differs from \(V_y\) by
\((e\cdot w_\epsilon)V_x\), of order greater than \(C\)
since \(a+q_0>C\) and \(e\cdot w_\epsilon=O(\epsilon^{\min(q_0,1)})\).

Solve \(V_x=0\) for \(x=\xi(Z,y)\). After division by
\(\epsilon^a\), the linearization is the constant \(\tau\);
the resulting series has polynomial coefficients. The pure
quadratic assertion of §1 and the degree bound of §2 show
\[
          \xi=\epsilon^\theta(u(Z)+v y+o(1)),\quad
          \deg u\le2,\qquad
          v=\begin{cases}-\kappa/\tau&m=C,\\0&m<C.\end{cases}
                \tag{8}
\]
In fact the terms of \(V_x\) at \(x=0\) below \(m\) vanish.
At order \(m\) they are at most quadratic and their
\(y\)-derivative is \(\kappa\) for \(m=C\), zero otherwise,
by (7). The actual \(x_\epsilon\) differs from \(\xi(Z,y_\epsilon)\)
by \(O(\epsilon^{1-a})\) since \(V_x=O(\epsilon)\) there.
Substituting the lift leaves the reductions of \(V_y/\epsilon\)
and \(V_Z/\epsilon\) unchanged, since the mixed Hessian entries
have order greater than \(a\).

Put \(W(Z,y)=V(Z+\xi e+y f_\epsilon)\), polynomial in
\(Z,y\) at each order. Its derivatives are just the corresponding
partials of \(V\) on the lift. On \(x=\xi\) all terms in the
parentheses in (7) other than \(\kappa x\) have order
strictly above \(\theta\), by §1 since \(m=a+\theta\).
This applies also to the dot derivative at fixed ambient
\(X\), since the terms below \(m\) are scalar multiples of
the fixed quadratic \(x^2\). Consequently
\[
             W_y=\epsilon(t_0+o(1))
                     +\epsilon^{C+\theta}
                          \big(\kappa(u(Z)+v y)+o(1)\big).
             \tag{9}
\]

### A conormal check

We use the limiting normal in a possibly nonorthogonal
coordinate frame. Subtract multiples of the normalized slow
angular columns from \(v'_\epsilon\) so the resulting vector
belongs to the working plane. In coordinates \((Z,x,y)\)
its reduction has the form \((v_L,0,v_y)\). Equivalently
the reduction of the ambient vector before correction is
\(v_L+v_y w\) modulo \(T\). This pair is generically nonzero
by strict angular curvature, as in the second angular contact.
By the exact kernel equation the restricted Hessian of \(V\)
on this vector is \(o(\epsilon)\), since the scaled slow
contributions have orders at least \(1+C-\beta_i>1\).
This estimate still holds on replacing \(x_\epsilon\)
by \(\xi\), since the third spatial derivatives have order
strictly greater than \(a\). Eliminate the \(x\) row and
column by the Schur complement using \(V_{xx}\) of order
\(a\). Its off-diagonal entries before elimination have
order greater than \(a\), so the same error bound holds.
We obtain
\[
          D^2 W(Z,y_\epsilon)\,(v_{L,\epsilon},v_{y,\epsilon})
                                        =o(\epsilon),
             \tag{10}
\]
with reduction of the vector equal to \((v_L,v_y)\).

### When \(C+\theta=1\)

From (9) and the reductions of the lifted gradient,
for \(y=\operatorname{res}y_\epsilon\) we have
\[
       P=\nabla B(Z)+\kappa y\nabla u(Z),\qquad
       t=t_0+\kappa(u(Z)+v y),\qquad
                           B(Z)=[\epsilon] W(Z,0).
                \tag{11}
\]
The \(y\) row of (10) gives
\(v_L\cdot\nabla u+v_y v=0\). Thus the direction
\((\nabla u,v)\) in the \((P,t)\) coordinates is killed
by the marked conormal. If \(v\ne0\), the change from \(y\)
to \(t\) in (11) gives exactly the polynomial pencil
\[
           P=\nabla\!\left(B-\tfrac{t_0}{v}u
                      -\tfrac{\kappa}{2v}u^2\right)
                               +t\nabla (u/v).
\]
This is impossible by §§2–3 of the second angular contact.
Those arguments only use a fixed linear realization of
\((P,t)\) in the affine plane of angular targets, the
rank, the marked normal killing the pencil direction and
the gradient form of \(P\). They apply here with the
covector \((v_L,v_y)\) and with \(\deg(u/v)\le2\).

Suppose \(v=0\). The function \(t=t_0+\kappa u\) is
nonconstant, since constant \(t\) would put the full-rank
angular family in an affine \(l\)-plane contrary to strict
curvature. Through a general \(Z\) there is a line along
which \(\nabla u\) is proportional to a fixed nonzero
vector. Indeed if the constant Hessian is singular take
a nonzero vector in its kernel. Otherwise take a line
through the unique zero of this affine gradient. On this
line (11) is a polynomial vector plus an unknown scalar
times a fixed nonzero direction killed by the marked
conormal. The real bounded chamber argument of §3 there
applies verbatim with that fixed direction. The proportionality
factor is absorbed in the unknown scalar and need only be
nonzero near the starting point. Thus the output is constant
along the line, again impossible.

### When \(C+\theta<1\)

Here \(m=C\), \(v=-\kappa/\tau\ne0\). Put \(h=C+\theta\).
Solve \(W_y=0\) for \(y=y_0(Z)\) by dividing by
\(\epsilon^h\). The linearization is \(\kappa v\), so
the lift has polynomial coefficients and reduces to
\(-u/v\). By (9) and the true output,
\[
                 y_\epsilon-y_0
                    =\epsilon^{1-h}(t/(\kappa v)+o(1)).
\]
Put \(B_1(Z)=[\epsilon] W(Z,y_0(Z))\). Its gradient
is the corresponding coefficient of \(W_Z\) on this
second lift. The mixed derivative from (9) now gives
\[
                         P=\nabla B_1+t\nabla(u/v).
\]
By the \(y\) row of (10) divided by \(\epsilon^h\),
\(v_L\cdot\nabla (u/v)+v_y=0\). Again the resulting
pencil is excluded by the second angular contact.

This proves the theorem. In conjunction with the
[sign partition](A_STRICT_SIGN_CYCLES.md) it removes
the indicated \(q_0>p\) case. The argument obtaining
the earlier coefficient bounds and the divided differences
uses the scalar inequality and nonzero normal entries
essentially.
