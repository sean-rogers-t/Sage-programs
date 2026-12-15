# E7 sign degrees – lower bounds beyond the two exact cases

This is a project deduction and audit of the
[sign-degree argument](E7_ALL_SIGN_DEGREE.md). Work on the ordered
Cartan, with \(B_\lambda\) the irreducible nonconical branch of the
distinguished determinant prime, as in the [sign audit](E7_ALL_SIGNS_REVIEW.md),
§6. All degrees are unchanged by a nonzero constant rescaling.

**Result here.** Apart from \(\omega_1,\omega_2,\omega_7\), every
nonzero dominant integral weight gives \(\deg B_\lambda>140224\).
The argument here gives **84672** at \(\omega_2\), enough for
the minimum of 31752, but a separate step is needed to compare
this weight to the adjoint degree of 140224. The [half-spin calculation](E7_ALL_D6.md) and its
[second count](E7_ALL_D6_REVIEW.md) supply that step.
The exact minuscule
and adjoint degrees used for comparison are earlier project inputs.
All other bounds below concern one component and need not be exact.

## 1. Checking the count at infinity

For a usable pair of omitted nodes \(i,j\) in §2 of the sign-degree
argument, put \(A=2(\lambda,\omega_i)\), \(B=2(\lambda,\omega_j)\).
The angular logarithmic gradient of the retained character \(H\)
is locally invertible at general angles. Indeed its Hessian at
positive angles is a covariance with no null space because the
support spans affinely on every active component. The first
omitted layers \(X,Y\) are nonzero. At the face the full character
Hessian has kernel the one-dimensional normal to the heights
in the two-dimensional omitted plane. In a normalization evaluating
to \(B,-A\) on the lowering roots, the first terms of the kernel
entry are \(B^2 xX+A^2 yY\) after stripping the common monomial.
The cross terms in the Schur complement start in degree two, so
the critical equation actually solves for \(y\). The complementary
factor to the distinguished prime is a unit at general retained
angles after stripping its monomial.

Writing \(a=A/2,\ b=B/2\), the two radial output coefficients
start with
\(aH+(a-1)xX+ayY\) and \(bH+bxX+(b-1)yY\).
Thus the normalized deviation of their ratio starts with
\(xX/(aH)-yY/(bH)\), of order one after the substitution.
If \(T\) is the inverse leading radial output, \(T^2\) starts
at order \(A+B\) in this deviation, with coefficient a fixed
constant divided by
\[
              \mathcal L=H^{2-A-B} X^A Y^B .
\]
On a finite monomial cover all initial terms are ordinary analytic
expressions in suitable roots of the coordinates. General values
give graphs in the target. For each distinct coefficient there
are two opposite roots for \(T\) by Weyl negation, even when the
order of each root is half integral. In a general angular slice
the homogenized equation prepared in \(T\) must contain all these
distinct roots. Its restriction to \(T=0\) consequently vanishes
to order at least \(A+B\) per coefficient along the corresponding
hyperplane. Preparation applies since the entire affine hyperplane
cannot lie in the irreducible nonconical branch. This counts
**graphs on the image**, regardless of coincidences among source
points giving the same graph.

For the finite searches we therefore count \((A+B)\) times the
size of the projective Weyl orbit of \(B\omega_i-A\omega_j\),
times a lower bound on the different coefficients. Use the maximum
within each orbit and sum over distinct orbits. The
[checker](tools/check_e7_all_sign_degree_review.py) makes each
normal primitive, reflects to the dominant chamber and uses the
Weyl order of its zero nodes for the point stabilizer. Negation
divides the point count by two.

## 2. A finite reduction and two-block angular tests

For every weight other than a multiple of the three end weights,
§3 of the sign-degree argument gives an orbit of size 2016 using
\(12\) when some label outside \(1,2\) is positive and \(27\)
otherwise. Thus only the labels satisfying respectively
\[
 (8,11,14,20,15,10,5)\cdot d\le69,\qquad
 6d_1+10d_2\le69
\]
need checking, since \(70\cdot2016>140224\). There are 1861 such
weights excluding end powers. Using every usable pair with just
one graph leaves 29.

For these 29, test the A5 chains in the orders \(34567\) and
\(13456\) for pairs \(12\) and \(27\), when usable. Let \(T_0\)
be the polynomial degree of the retained character \(H\) in
six letters and \(l,r\) the attachment positions. The first
layers in polynomial letters are
\[
 X=H e_l-\mathbf1_{d_i=0}\chi_{\mu+\varpi_l},\qquad
 Y=H e_r-\mathbf1_{d_j=0}\chi_{\mu+\varpi_r}
\]
with \(\mu\) the retained highest weight. This follows by expanding
the highest-weight character through omitted degree one. The
denominator contributes the retained orbit character for the
attachment. The reflected numerator starts in omitted degree
\(d_i+1\) and subtracts the highest summand precisely when
\(d_i=0\), and likewise for \(j\).

Take \(k\) copies of \(t\) and \(6-k\) of 1, with \(k=2,1,3\)
in that test order. Put \(D=t\partial_t\). At a simple root of
\[
                   6DH-kT_0H=0
\]
away from \(t=0,1\) and the zeros of \(HXY\), the centered
angular output is zero, with invertible axial derivative.
For each block of size at least two require a nonzero second
log-coordinate derivative of \(H\) along a difference in that
block. These are all remaining Hessian eigenspaces by permutation
symmetry. In homogeneous letters the expression for \(\mathcal L\)
must be corrected by
\((\prod z_i)^{-(2T_0+Al+Br)/6}\). Hence a nonzero output derivative
of \(\log\mathcal L\) is guaranteed by
\[
       6(A Y DX+B X DY)-k((A+B)T_0+Al+Br)XY\ne0.
\]
The covector is then nonzero, centered and constant on each block.
It has \(\binom6k\) distinct permutations. The corresponding inverse
germs over output zero have different log derivatives, so their
values are different at a general output. All tests use exact
univariate gcds over \(\mathbb Q\), removing failed roots from
the squarefree part. The three smallest resulting bounds are
87624 at \(3\), 134208 at \(13\), and 180792 at \(113\), writing
strings for sums of fundamental weights.

## 3. Independent D5 computation over the rationals

Delete \(17\), with D5 vector end at 6 and spin ends \(2,3\).
Let \(S=(1,1,1,1,1)/2,\ S'=(1,1,1,1,-1)/2,\ V=e_1\). For
\(\lambda=d\omega_2\) use \(S\) at 2 and \(W=S'\) at 3.
For \(\lambda=\omega_3+n\omega_1\), \(n=0,1\), use \(S\) at 3,
\(W=S\) and \(d=1\). The layers are
\[
 H=\chi_{dS},\quad X=H\chi_W-\mathbf1_{d_1=0}\chi_{dS+W},
 \qquad Y=H\chi_V-\chi_{dS+V}.
\]
Here \((A,B)=(4d,3d)\) or \((6+4n,4+2n)\) respectively.

To verify this angular count independently of the modular
Demazure computation, take all five vector letters equal to
\(t^2\), \(x=t^{-4}\). For \(L=2(\nu+\rho)\) with
\(\rho=(4,3,2,1,0)\) write \(\chi_\nu=t^{2\sum\nu_i}P_\nu(x)\).
Grouping the Weyl alternant by even sign changes and taking the
confluent limit of the five permuted letters gives
\[
 P_\nu(x)=\frac1{(1-x)^{10}}\sum_{\prod\epsilon_i=1}
 \frac{\prod_{i<j}(\epsilon_i L_i-\epsilon_j L_j)}
      {\prod_{i<j}(2\rho_i-2\rho_j)}
 x^{\sum_{\epsilon_i=-1}L_i/2}.
\]
Indeed the ten difference-root factors cancel the lowest
alternating term in the five letters, leaving the indicated
Vandermonde ratios. The other ten positive roots supply
\(1-x\) each. The checker divides exactly. On a prefactor \(t^m\)
the log derivative acts on the polynomial by \(m-4x\partial_x\).

We check the transverse Hessian by a different identity as well.
For \(f=\chi_{dS}\), expanding the Euclidean Laplacian of the
product with the Weyl denominator gives
\[
 \Delta f + \sum_{\alpha>0}\coth(\alpha(\log z)/2)\,D_\alpha f
       =(dS,dS+2\rho)f .
\]
Both alternants are Laplacian eigenfunctions, which proves the
identity directly. At an axial stationary point with \(x\ne1\),
the full gradient vanishes by permutation symmetry. Each
difference root contributes \(2c\) by taking a limit, where \(c\)
is the Hessian eigenvalue on the sum-zero four-space. Each other
root contributes zero. Since \(\Delta f=4c+D^2 f/20\), this gives
\[
                   24 c=(dS,dS+2\rho)f-D^2 f/20 .
\]
For each \(d=1,\ldots,26\) in the first family and each of the
two other weights the polynomial for \(DH\) has degree \(2d\).
Exactly \(2d-1\) simple roots survive removal of the zeros of
\(x(1-x)HXYc(A Y DX+B X DY)\). The resulting nonzero covector
in angular output coordinates is a multiple of the all-ones
vector, giving 16 different even sign changes.

Consequently the last two weights of §2 have bounds 152640 and
243072, even without their A5 multipliers. For end powers
\(d\omega_2\) one obtains \(16\cdot5292d\) through \(d=26\).
The single graph bound \(5292d\) suffices from \(d=27\) on.

## 4. Long end powers and the extra root hyperplanes for \(2\omega_1\)

For \(d\ge2\) the 32 graphs in §4 of the sign-degree argument
give \(32\cdot1728d\) for \(d\omega_1\) and \(32\cdot10080d\)
for \(d\omega_7\). To check distinctness, on each inverse germ of
\(h_d\) the coordinates vanishing at the chosen vertex output
are exactly the outside letters. Each is the corresponding output
component times a unit by the nonzero \(h_{d-1}\) there. With the
end hook \(e_6h_{d-1}\) extracted, the remaining determinant power
is \(e_6^{-2d}\). The other hook has length at most five, so does
not vanish identically on any outside coordinate divisor. The
inverse is locally open on that divisor. This proves order
\(-2d\) there, whereas all inside output divisors have nonnegative
order. No assertion that all stationary roots of the same subset
provide different graphs is required.

Only \(2\omega_1\) still needs improvement. Omit **one** node 6,
retaining D5 on \(12345\) and A1 on 7. Use the centered omitted
letter \(x\), D5 vector letters \(z_i\), and A1 defining letter
\(q\). Write \(u_i=z_i+z_i^{-1}\), \(V_1=\sum u_i\), with spin
at 5 denoted by \(S\). The first terms are
\[
 \Phi=x^{-4}\big(H+x X(q+q^{-1})+O(x^2)\big),\quad
 H=\tfrac12(V_1^2+\textstyle\sum u_i^2)-6,\qquad
 X=V_1\chi_{S'}-\chi_S .
\]
Here \(H\) is the traceless symmetric square of the D5 vector.
Tensoring it with \(S\) and removing the highest summand leaves
the constituent \(V+S'\), by the minuscule spin tensor rule.
The checker also builds the full E7 character and verifies both
layers, including the A1 signs, directly.

Where \(H X\ne0\) and \(D_z^2\log H\) is invertible, the radial
and D5 Hessian block is invertible after stripping \(x^{-4}\).
Its last Schur complement is \(xX(q+q^{-1})+O(x^2)\).
After division by \(x\) solve the critical equation near \(q=i\).
This belongs to the full critical prime by the ray theorem.
Use outputs
\[
 Y=-D_x\Phi/4,\quad w=D_q\Phi/Y,\quad G=D_z\Phi/Y,\quad T=1/Y
\]
with all derivatives logarithmic. Then \(G\to D_z\log H\),
\(w=2ixX/H+O(x^2)\), and
\[
             T=(2i)^{-4}w^4 H^3/X^4+O(w^5).
\]
The opposite \(T\) gives multiplicity eight for every distinct
value of \(H^6/X^8\). The hyperplane normal is a root, with
63 lines. This orbit is distinct from the 288 lines used at \(27\).

For a common angular output zero put
\(z_1=\cdots=z_4=(-1+2i\sqrt6)/5,\ z_5=1\).
Then \(u_1=\cdots=u_4=-2/5,\ V_1=2/5,\ H=-18/5\). The equations
\(D_iH=(V_1+u_i)(z_i-z_i^{-1})=0\) hold. The Hessian has first
block \((-96/25)(I+\mathbf1\mathbf1^t)\), last entry \(24/5\)
and zero cross terms. With \(P_\pm=\prod(z_i^{1/2}\pm z_i^{-1/2})\)
we have \(2X=(V_1-1)P_+-(V_1+1)P_-\), nonzero there. Directly,
\[
 (D_z^2\log H)^{-1}D_z\log X
 =(-13i\sqrt6/64,\ldots,-13i\sqrt6/64,-63/32)^t .
\]
Thus the output log derivative of \(H^6/X^8\) has \(5\cdot16=80\)
different Weyl translates by permutations and even signs. This
gives at least 80 graph coefficients over general output. Adding
the two disjoint orbits proves
\[
              \deg B_{2\omega_1}\ge32\cdot3456+8\cdot63\cdot80
                                  =150912 .
\]

## Reproduction and scope

~~~sh
python -B tools/check_e7_all_sign_degree_review.py
~~~

The script uses exact arithmetic, the Cartan data of the
[minimum audit](E7_ALL_MINIMUM_REVIEW.md) and the Demazure routine
of the [path audit](E7_ALL_PATH_REVIEW.md). The general
preparation and local inverse arguments above are mathematical
deductions. The checks verify the finite arithmetic, character
calculations and axial tests. The result does not compute exact
degrees outside the two prior cases or assert one fold per generic
branch point.
