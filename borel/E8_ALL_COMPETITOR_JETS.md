# Restricted E8 operators at a competing edge

## Scope

Work with a complex E8 irreducible character in the comparison
of [the D6 plane](E8_D7_EDGE_SESSION.md). We use the notation
of [the scaling proof](E8_SCALE_SESSION.md) and the
[corner function](E8_ALL_COMPETITOR.md). This argument applies
at a regular angular point and also at the E7 negative pin.
It uses derivatives of the full Weyl numerator. In particular
**no simultaneous E7 eigenvalue assumption on different E8
radial layers** is made.

At the principal scale \(\beta=q\) write \(\delta=x^q\) and
use \(U,Z\) for the angular and D6 transverse displacements
divided by \(\delta\). Set \(\xi=0\) off the pin. At the pin
the center has \(u_c\sim a_0 x^\xi\), \(a_0\ne0\), with
\(0<\xi<q\), as proved in the scaling addendum. Consider the
remaining vertical situation
\[
                    r<2(q-\xi).
\]
The two expansions there are
\[
 \begin{split}
 G &=G_c+\delta \big(f_c U+H(Z)\big)+o(\delta),\\
 K &=K_c+x^r Q(Z)+o(x^r),\qquad K=D_vG,\qquad
 v=\partial_u-k\partial_s,
 \end{split}                                                   \tag{1}
\]
where \(f_c=(G_u)_c\). The normalizing scalar \(x^d\) in
\(G=x^d\chi/c_\chi\) is held fixed in spatial derivatives.
Here \(G_c,f_c\) have bounded Puiseux coefficients,
\(K_c=O(x^r)\), and \(k=k_0+O(x^r)\). The two polynomials are
real and D6-invariant, \(H\) is nonzero without constant or
linear terms, and \(Q\) may be zero.

**Deductions.** Both \(H,Q\) belong, degree by degree, to
explicit spaces of total dimension 42 and top degree 38.
If the corner function has nonzero quadratic term, the real
vertical square with sign-changing lowest part obtained in
the scaling proof is impossible. This uses neither a global
minimum of the corner function nor a prescribed Hessian sign.
We prove the operator bound first, independently of the
quadratic-term hypothesis.

## 1. Keeping the full invariant differential equations

For any homogeneous Weyl-invariant polynomial \(P\) of
degree \(m\ge2\), the constant-coefficient operator
\(P(\partial)\) in Euclidean log coordinates acts on the full
Weyl numerator by the scalar \(P(\lambda+\rho)\). This follows
termwise from the Weyl formula. Write
\[
 \pi(Z)=\prod_{1\le i<j\le6}(Z_i^2-Z_j^2),\qquad
       P_0(Y)=P(Y_1,\ldots,Y_6,0,0).
\]
The asserted necessary equations are
\[
                P_0(\partial_Z)(\pi H)=
                P_0(\partial_Z)(\pi Q)=0.                    \tag{2}
\]

Here are the estimates including the extra root at the pin.
Strip a fixed radial exponential from the Weyl denominator
so it is analytic in the edge chart and nonzero generically
on the radial boundary. Call this denominator \(A\). The
stripping simply translates \(\partial_s\) in the operator
by a constant. Thus for \(N=A G\) the equation is \(E N=0\)
for an operator with symbol \(P\) in order \(m\) and constant
lower terms. At the pin
\(A=uA_0\), and otherwise put \(A=A_0\). In either case
\(A_0=\pi(z)\) times an analytic unit. Indeed the D6 roots
supply exactly these 30 factors and the pin supplies just
the extra angular reflection factor. Radial derivatives
of analytic units are bounded. Write \(w_c=u_c\) at the
pin and \(w_c=1\) otherwise. In scaled coordinates
\(A/(\delta^{30}w_c)\) reduces to a nonzero constant times
\(\pi(Z)\).

After division by \(\delta^{30}w_c\), the operator
\(\delta^m E\) on these expansions has bounded coefficients
with reduction \(P(0,\partial_U,\partial_Z)\) in the
radial, angular, transverse frame. In detail each scaled
radial derivative acts by
\[
 \delta\big(x\partial_x-q\mathcal E-d\big)
                 -\dot u_c\partial_U
\]
on normalized expressions, up to a bounded scalar times
\(\delta\) accounting for the chosen prefactors.
Here \(\mathcal E\) is the spatial Euler operator. A radial
constant shift is harmless. The two displayed coefficients
have positive order, and \(x\partial_x\) preserves order
bounds. Repeated applications include derivatives of the
prefactors and of previous \(\delta\)'s, also with these
bounds. Spatial power series are compared coefficientwise,
as in the original scaling proof.

For the first equation subtract the smooth jet
\(G_c(x)+f_c(x)(u-u_c(x))\) before applying the operator.
Its contribution after scaling has order at least
\(mq-\xi>q\). To see this, apply the unscaled operator to
its product with \(A\), remembering the constant normalization
shift in radial derivatives. The resulting series is D6
alternating and analytic in the displacements with bounded
coefficients, so still contains \(\pi(z)\). Division by
\(w_c\) costs at most \(\xi\) in order. The first expansion
in (1) now gives the first equation of (2).

For the second equation freeze \(k\) at each \(x\) and
commute \(D_v\) through \(E\). Then
\[
                E(AK)=-[E,D_v\log A]N.                      \tag{3}
\]
The discrepancy from differentiating the moving \(k\) in
the scale formulas is harmless. A derivative hitting \(k\)
has order at least \(r\) and costs one scaled derivative
factor \(\delta\) on the left, with the remaining scaled
derivatives applied to \(A G_s\), bounded after division
by \(\delta^{30}w_c\) by the estimates for \(S=G_s\)
in the scaling proof.

For the regular term \(D_v\log A_0\) the commutator on
the smooth jet has order at least \(mq-\xi\) after scaling,
by the same D6 alternation. The drift is regular since \(v\)
has no D6 part. On the remaining \(O(\delta)\) expression
at least one scaled derivative hits the regular drift,
so the result has order at least \(2q\).
At the pin the singular contribution comes from \(1/u\).
Put \(N_0=A_0 G\), so \(N=uN_0\). Instead of differentiating
the apparent pole repeatedly, use the exact identity
\[
             E(N/u)=E N_0=-u^{-1}[E,u]N_0.
\]
The commutator is a constant-coefficient D6-invariant operator
of order at most \(m-1\). After multiplying by
\(\delta^m/(\delta^{30}w_c)\) the smooth-jet term has order
at least \(mq-2\xi\) by alternation. The remaining term has
order at least \(2q-2\xi\) by the \(O(\delta)\) remainder
and the saved scaled derivative. Thus every term on the
right of (3) has scaled order strictly above \(r\). In the
reduction on the left the constant \(K_c/x^r\) gives no
contribution since \(P_0(\partial)\pi=0\) by alternation.
The second expansion of (1) gives (2). In particular
\(P=\|\cdot\|^2\) gives ordinary harmonicity of \(\pi H,\pi Q\).

## 2. A finite-dimensional calculation

The D6 invariant ring \(R\) on six transverse variables is
\[
       \mathbb Q[a,b,c,d,e,h],\qquad
       (a,b,c,d,e)=(e_1,\ldots,e_5)(Z_i^2),\quad
                       h=\prod_i Z_i .
\]
The degrees are \(2,4,6,8,10,6\) respectively. Even sign
changes give parity zero or one in all six positions and
permutations give the symmetric functions in the squares.
D6 alternating polynomials are exactly \(\pi R\) by division
on the mirrors. Use the homogeneous ideal \(J\) generated
by the restrictions \(P_0\) for
\[
          P(X)=\sum_{\alpha\in E8}(\alpha,X)^m,\qquad
                       m=2,8,12,14,18,20,24,30.
\]
These polynomials are invariant by permutation of the roots.
No generation theorem for E8 invariants is needed.

By (2), every permitted polynomial belongs to the orthogonal
complement of \(J\) in each degree for the pairing
\[
              (f,g)=(\pi f)(\partial)(\pi g)\big|_0.
\]
Indeed moving each generator to the other side as a
differential operator gives zero. The pairing is positive
definite over the reals. The [exact checker](tools/check_e8_all_competitor.py)
computes the dimensions of \(R/J\), from degree 0 through 38
in steps of two, as
\[
    1,0,1,2,1,3,3,2,5,3,3,5,2,3,3,1,2,1,0,1.
\]
All higher dimensions vanish. The calculation takes the
112 two-position roots by the binomial theorem and the
128 half-roots by the even Taylor series of
\(\prod_{j=1}^6\cosh(tZ_j/2)\). The latter identity holds
because the last two signs allow both parities on the first
six. The initial monomials of a homogeneous Gröbner basis
give a finite standard monomial set by testing closure under
the six generators.

For explicit bases take \(s_\lambda(Z_i^2)h^\epsilon\),
Schur polynomials of partitions with at most six parts and
\(\epsilon=0,1\). Multiplication by \(\pi\) makes these
alternants, pairwise orthogonal with squared norm
\(6!\prod_{i=1}^6(2(\lambda_i+6-i)+\epsilon)!\).
For every standard monomial \(v\), represent the functional
taking the coefficient of \(v\) in the normal remainder.
In the Schur basis its representing vector has entries equal
to those coefficients on the basis vectors divided by their
squared norms. Clearing denominators gives the integral
bases used below. The implementation uses the elementary
and complete symmetric function recursion and the
Jacobi–Trudi determinant.

## 3. Excluding a vertical square when the quadratic term survives

Assume the quadratic term of \(g(Y)-g(0)\) is
\(c_0\|Y\|^2\), \(c_0\ne0\). Suppose the vertical reduction
\[
                  Q(Z)-\big(g(\nabla H(Z))-g(0)\big)          \tag{4}
\]
has a repeated formal divisor whose lowest homogeneous part
\(D\) is invariant and takes both signs on the real Cartan.
One may absorb fixed scalar changes of the argument into
\(g\). These properties of \(D\) are the conclusion of the
intermediate-scale argument in [the scaling proof](E8_SCALE_SESSION.md).
Invariance follows by comparing the linear \(U\) terms before
rescaling, which makes the unit relating two translates have
constant term one. A common negative \(c_0\) causes no change
to the real argument since the intermediate expressions are
divided by it.

Let \(l\) be the lowest degree of \(H\). By §2 it is even
and \(4\le l\le38\). A nonzero term of \(Q\) below \(2l-2\)
would give a harmonic initial form with a square factor,
impossible by [squarefreeness](E8_ALL_COMPETITOR.md), §2.
At degree \(2l-2\) the term is
\[
        F=Q_{2l-2}-c_0\|\nabla H_l\|^2.
\]
It cannot vanish since the squared gradient is not radial
harmonic. Indeed applying \(\mathcal D\) gives
\(2\|\operatorname{Hess}H_l\|^2+
4\sum_{\alpha>0}(\partial_\alpha H_l)^2/\alpha(Z)^2\)
by differentiating its radial harmonic equation. This is
positive on a nonempty real open set. Thus \(D^2\mid F\).
When \(l\ge22\), \(Q_{2l-2}=0\). The real zero locus of
\(\nabla H_l\) has codimension at least two by
[the gradient-fiber argument](E8_ALL_COMPETITOR.md), so
cannot contain the zeros separating the signs of \(D\).

For \(4\le l\le20\) we prove a stronger finite assertion.
No nonzero member of the indicated family has a nonconstant
invariant square divisor, even over \(\mathbb C\). The
coefficient \(c_0\ne0\) is absorbed over \(\mathbb C\) by
scaling \(H_l\). Write \(Q_{2l-2}\) and \(H_l\) in the
bases of §2. The family lies in the span of the degree
\(2l-2\) basis and the gradient products
\[
   (2-1_{i=j})\,\nabla H_i\cdot\nabla H_j,\qquad i\le j,
\]
for the degree-\(l\) basis \(H_i\). The symmetric matrix
of coefficients of the latter terms has rank at most one.
Their polynomials are computed by the chain rule from the
six generators. For instance
\(\nabla e_i\cdot\nabla h=2(7-i)e_{i-1}h\) and
\(\nabla h\cdot\nabla h=e_5\).

### Exact certificate for the finite assertion

Reduce the **whole projective identity** \(F=D^2 R_1\),
including \(D,R_1\), at the prime 32003. Since \(D\) and
\(F\) are invariant their quotient is invariant, so the
identity belongs to the six-generator ring. Its factors
are weighted homogeneous. A complex solution gives one over
a number field by algebraic closedness of \(\overline{\mathbb Q}\).
At a place over the prime normalize each homogeneous
coefficient vector to have a unit entry. The family basis
above stays independent, checked directly modulo the prime,
so \(F\) remains nonzero. The reduced product is nonzero
as well. Thus the proportionality scalar between the two
normalized sides is a unit. The rank constraints persist
and the reduction of \(D\) still has positive weighted
degree. It suffices to exclude the resulting identity over
the algebraic closure of the residue field.

The checker uses these necessary conditions there.

1. Order generators \(a,b,c,h,d,e\) by nondecreasing degree.
   Take \(v\) to be the last variable occurring in the
   **reduced** divisor \(D\). For each monomial in the later
   variables its coefficient in \(F\) is a multiple of
   \(D^2\), hence zero if the remaining weight is less
   than twice the weight of \(v\). Solve these linear
   constraints on the family coefficients.
2. Keep the two-by-two minors for rank at most one. If the
   surviving degree in \(v\) is at most one there is no such
   divisor. In the other cases, after excluding zero-dimensional
   homogeneous cones in this step, the maximum degree is
   two or three. Treat \(F\) as a polynomial in \(v\) with
   coefficients in the other variables. It has a repeated
   root over their function field. Thus its discriminant
   vanishes identically, also when a cubic drops to a
   repeated quadratic. Each specialization of the other
   variables gives a necessary homogeneous equation.
3. Use the fixed substitutions in the checker. The generated
   ideals and their dimensions or ideal-membership tests
   are exact over the prime field. For \(l=16,\ v=e\)
   the single harmonic coefficient has weight two and the
   symmetric rank-one coefficients are parametrized as
   \(t_i t_j\), which includes every such matrix over the
   algebraic closure. Every tested cone either has dimension
   zero or, for \(l=16,18,\ v=e\), contains only polynomials
   of degree at most one in \(e\). In these last two tests
   the fifth powers of all quadratic and cubic coefficients
   belong to the ideal. This last distinction matters,
   since a degree drop to one would automatically pass
   the cubic discriminant test.

These are exclusions by necessary identities. The substitutions
need no genericity and are not estimates of a probability.
The full assertion follows, ruling out (4) in the stated
nonzero-quadratic case.

## Reproduction and limits

~~~sh
sage -python tools/check_e8_all_competitor.py
~~~

The [independent review](E8_ALL_COMPETITOR_JETS_REVIEW.md)
reconstructs the same spaces and checks the homogeneous
exclusion at a second prime.

The finite certificate concerns the homogeneous initial forms.
The derivation of (1), transport of the repeated divisor and
its real sign change are separate inputs. The operator bound
in §§1–2 requires only the given vertical expansions. The
quadratic vertical exclusion does not apply when the Hessian
of \(g\) at zero vanishes.
