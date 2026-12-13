# Stable type A hooks

Work over \(\mathbb C\). Let \(a,b\ge1,\ k=a+b+1,\ m=\max(a,b)\). Take the irreducible representation of \(SL_n\) with Schur diagram \((a+1,1^b)\) or its dual. Put \(d=\gcd(n,k)\) and suppose
\[
 n\ \ge\ \max(2k+m+2,\ 4m+4).
\]
This is a sufficient stable range. Pure rows and columns have separate all-rank results for [symmetric](A_SYMMETRIC_POWER_MONODROMY.md) and [exterior](A_EXTERIOR_GLOBAL.md) powers. Throughout this note monodromy means geometric permutation monodromy of the generic inverse points.

**Theorem (project deduction).** On the effective torus, the Springer–Cayley inverse group is the full symmetric group \(S_M\), where \(M\) is the effective degree. This also gives the effective group on the simultaneous Weyl quotient and the Lie base. Every nonconical divisorial branch has one simple effective fold over its general point. At least one such branch exists. On the simply connected torus the ordered group is
\[
 \{(c,\sigma)\in(\mathbb Z/d)^M\rtimes S_M:
                  \textstyle\sum_i c_i\in B\},
\]
where \(B\) is the subgroup given by the [norm valuation formula](GENERAL_ROTATION_FORMULA.md). Thus we obtain a full answer on effective points, and an exact norm test for the total on lifts. The statement does not give closed formulas for all degrees or all norm valuations.

The inputs are the [trace construction](https://arxiv.org/abs/math/0109066), [weight formula](https://arxiv.org/abs/1701.01538), standard Schur identities and the [conical inertia argument](CONICAL_INERTIA_THEOREM.md). The kernel calculation below adapts the [exterior interpolation proof](A_EXTERIOR_MONODROMY.md) and parallels the [signed interpolation](SIGNED_STABLE_MONODROMY.md). The key issue for hooks is a possibly singular change from ordinary moments to coefficients. We treat its divisors separately. No claim of priority is intended.

## Hook gradients

Work on the determinant-one torus with coordinates \(x_i\) and power sums \(p_j=\sum_i x_i^j\). Let \(h_j,e_j\) be the complete and elementary symmetric functions, and write \(\Pi\) for subtracting the coordinate average. Let \(S\) denote the hook Schur character. Pieri gives
\[
 \sum_{a,b\ge0} s_{(a+1,1^b)}z^a w^b
   =\frac{\prod_i(1-x_i z)^{-1}(1+x_i w)-1}{z+w}.
\]
Differentiation in \(x_i\) and extraction yield \(\partial_i S=Q(x_i)\), where
\[
 Q(X)=\left(\sum_{j=0}^a h_{a-j}X^j\right)
       \left(\sum_{j=0}^b e_{b-j}(-X)^j\right),\quad
 P(X)=XQ(X),\quad T(X)=XP'(X).
\]
The desired output is \(F=\Pi(P(x_i))\) up to an invertible scalar. Dualizing negates the output after inverting the source. The weight differences generate the root lattice since some root acts nontrivially and all roots are conjugate. The common central character gives translation kernel \(\mu_d\).

The polynomial \(Q\) has leading term \((-1)^b X^{k-1}\) and all remaining terms have degree at most \(m-1\), by \((\sum h_j z^j)(\sum e_j(-z)^j)=1\). Its \(m\) lower coefficients are polynomials in \(p=(p_1,\ldots,p_m)\). The map to these coefficients has finite fibers, since factorization gives finitely many possible longer factors, each determining every \(p_j\) by triangularity. Thus the map is dominant, generically étale and its inverse image of a subset of codimension at least two has codimension at least two. In particular \(T\) has leading term \(k(-1)^b X^k\), arbitrary general lower coefficients of degrees \(1,\ldots,m\), and generically has distinct roots (use just a nonzero linear term below the leading one).

For a logarithmic variation \(v\) in determinant-one directions put \(\sigma_j=\sum_i v_i x_i^j\), so \(\sigma_0=0,\ \dot p_j=j\sigma_j\). Coefficient variation gives
\[
 \dot P(X)=\sum_{i,j=1}^m X^i B_{ij}\sigma_j ,
\]
where \(B=B(p)\) is generically invertible by the coefficient calculation. It is symmetric everywhere. Indeed the log Hessian before projection is the diagonal matrix with entries \(T(x_i)\) plus \(V B V^t\), \(V_{ij}=x_i^j\), and symmetry with generically full column rank forces the identity, which extends polynomially.

The projective kernel is described by
\[
 v_i T(x_i)=A(x_i),\quad A(X)=K-\dot P(X),\qquad
 nK=k\sum_i v_i F_i.                                      \tag{1}
\]
Here \(K\) is the common derivative before projection. The last equation follows by differentiating \(\sum_iP(x_i)=kS\). At a generally smooth nonconical branch value with conormal \(v\), the right side is nonzero, since a hypersurface whose radial field is everywhere tangent generically is conical. For the latter fact, its irreducible polynomial divides its Euler derivative, hence is homogeneous by comparing degrees. We will justify the conormal identification below.

## Excluding critical divisors over special parameters

Remove the target cones \(F_i=F_j\), so the \(x_i\) are distinct. They are ordered roots of the monic polynomial \(f\) with constant \((-1)^n\) and first \(m\) coefficients after its leading term prescribed by \(p\). The other \(n-m-1\) coefficients are free. Passing to ordered roots here is finite étale. A source divisor whose parameters are nongeneral must therefore lie over a parameter divisor and contain the general configurations there, up to a choice of ordering. In particular \(f\) avoids all roots of \(T\) generically there.

Fix such \(p\). We show that the restricted log Hessian cannot be singular for all general \(f\), even when \(B\) is singular. Identify coefficient vectors of polynomials of degree at most \(m\) with columns in the monomial basis starting at one. Set
\[
 V_0=\mathbb C\oplus\operatorname{im}B,\qquad
 G_f(c,c')=\sum_i\frac{c(x_i)c'(x_i)}{T(x_i)}.
\]
On \(V_0\) define a fixed symmetric form \(D\), zero on the constant direction and given on \(\operatorname{im} B\) by
\(D(Bs,Bs')=-s^t B s'\). This is well defined by symmetry. A nonzero kernel in (1) gives a nonzero radical vector \(A\) for \(G_f-D\) restricted to \(V_0\). Indeed \(A=K-B\sigma\) in coefficient notation, and pairing with \(K'+Bs'\) gives \((s')^t B\sigma\) for both forms. Also \(A=0\) would force \(v=0\).

Only the proper fraction part of \(cc'/T\) varies in this root sum, since the polynomial part has degree at most \(2m-k\le m\). More precisely the sum of the proper part over roots of \(f\) is the negative of the sum over the finite poles of its residues after multiplication by \(f'/f\,dX\). This is the residue theorem, with zero residue at infinity for that proper part times \(f'/f\). All jets of \(f'/f\) through order \(s-1\) at roots of \(T\) of multiplicity \(s\) vary freely. Indeed one may prescribe jets of \(f\) through order \(s\), with nonzero values and the fixed constant at zero, then use triangularity. These prescriptions cost at most \(2k-1\) free coefficients, available by the rank bound. Interpolation with the constant fixed is ordinary Hermite interpolation, using that zero itself is among these roots. Open restrictions do not affect the tangent variations at a general admissible \(f\).

Suppose the restricted form were always singular. At a general \(f\) choose a nonzero radical vector \(A\) varying locally with \(f\), possible by constant rank there. Differentiating the vanishing on \((A,A)\) kills both derivatives of the vector by the radical condition. By the free jets just proved every principal part of \(A^2/T\) must vanish. Hence **\(T\mid A^2\)**.

This is impossible over a general point of any parameter divisor. Indeed \(A\) has degree at most \(m\), so \(T\) could have at most \(m\) distinct roots. For \(m\ge2\) this requires at least two repetitions counted with multiplicities since \(k-m\ge2\). Here is the codimension check in the allowed sparse family, with \(T=X U\). The polynomial \(U\) has fixed leading monomial of degree \(k-1\) and arbitrary terms of degrees \(0,\ldots,m-1\).

* If \(U(0)=0\), generally on that hyperplane \(U\) has one simple zero there and its remaining roots distinct and nonzero (use a nonzero linear term alone). So \(T\) has only one repetition.
* For \(U(0)\ne0\), the incidence of a specified nonzero double root \(\alpha\), allowing \(\alpha\) to vary, is irreducible. Its equations solve for the linear and constant coefficients over the nonzero root line and the other coefficients. Generically this gives just one ordinary double root. Indeed take the leading monomial plus linear and constant terms making \(\alpha=1\) double. The derivative vanishes only at the \((k-2)\)-th roots of unity, and substitution gives only \(1\) as a root of both. The double is simple as a critical point. The extra repetitions therefore have codimension at least two in coefficient space, since projection from this incidence has finite fibers.

For \(m=1\) we have \(k=3\) and the only degeneration is \(T\) proportional to \(X^3\), which cannot divide the square of a nonzero linear or constant polynomial. This proves the exclusion, using the finite-fiber parameter map. It controls vertical critical divisors without any nonsingularity assumption on the change of moments there.

## The incidence over general moments

We may now take \(p\) general, so \(B\) is invertible and \(T\) has simple roots. All parameter and dimension counts include the \(m\) dimensions of \(p\). A divisor on the torus has dimension \(n-2\).

If \(A=0\) then \(v\) is supported on \(h\le k\) distinct roots of \(T\), fixed up to finite choice. Its moments through degree \(m\) vanish, so \(h\ge m+2\) by Vandermonde and it has projective dimension \(h-m-2\). The monic polynomial on the remaining coordinates has \(n-h-m-1\) free coefficients after its top coefficients and constant are fixed. This gives total dimension \(n-m-3<n-2\).

Otherwise take the parameters \(p,[A]\), of total dimension \(2m\) since \(B\) is invertible. Normalize one coefficient. The prescribed \(\sigma_j\), \(1\le j\le m\), are recovered linearly from \(A\). Include also \(\sigma_0=0\). If \(l=\deg\gcd(A,T)\), those parameters lose \(l\) dimensions by divisibility of \(A\) for each fixed \(T\). Suppose \(h\le l\) of the distinct coordinates are zeros of \(T\), necessarily common roots with \(A\). Fix their values and temporarily the \(h\) vector entries there. Elsewhere \(v_i=A(x_i)/T(x_i)\).

On the remaining monic coordinate polynomial \(f\), there are \(n-h-m-1\) free coefficients before imposing the \(m+1\) moments. The proper fractions in \(X^j A/T,\ 0\le j\le m\), have rank \(\min(m+1,k-l)\), by evaluation at the \(k-l\) surviving simple poles. Polynomial parts have degree at most \(2m-k\), so contribute fixed sums. The residue argument above again makes these exactly \(\min(m+1,k-l)\) independent conditions when consistent. Indeed values and first jets at the poles are simultaneously available by interpolation, even accounting for the fixed constant when zero is absent from the pole list, since \(n-h-m-1\ge2(k-l)\). Restoring the \(h\) vector entries gives dimension at most
\[
 (2m-l)+(n-h-m-1)+h-\min(m+1,k-l).
\]
For \(l>0\) this is strictly less than \(n-2\) since \(k-m\ge2\). For \(l=0\) it is \(n-2\), and every proper closed specialization of the parameters also drops dimension. In this last stratum the equations are smooth at general parameters. Indeed one eliminates independent log-derivative jets by linear equations, recovers the original jets by invertible triangular operations, and passes to ordered roots étale locally. All changes use actual equations, with the moments and \(A\) introduced by their defining equalities. At a general divisorial point the projective kernel must be zero dimensional by the same bounds. Thus the determinant vanishes simply, since solving the kernel equations using an invertible minor identifies the incidence locally with the determinant scheme.

Moreover every individual \(x_i\) is transcendental over these general parameters. Varying \(f\) by a scalar times \(T^2\) preserves the jets, leading coefficients and constant, and moves every root at a general point. This works locally on each component.

## The conormal determines the effective point

Consider a general target of a nonconical branch divisor. There is no escape by the [hyperplane theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md), so a finite neighborhood is available. The simple determinant order gives ordinary folds by generic separability, and symmetry of the projected log Hessian identifies the common target conormal with the projective kernel at every critical inverse. The radial test after (1) allows the normalization \(K=1\) simultaneously. This removes any relative scale between normals.

For two competing critical points the pairs \((P(x_i),v_i)\) lie on two rational curves parametrized respectively by
\[
 (P(X),A(X)/T(X)),\qquad
 (\widetilde P(X)+\delta,\widetilde A(X)/\widetilde T(X)).
\]
Here \(\delta\) is one common difference of averages. If the curves differ, all common pairs are algebraic over the two parameter sets and \(\delta\), of combined transcendence degree at most \(4m+1\). Subtracting the average recovers the full target of transcendence degree \(n-2>4m+1\), impossible.

Each parametrization is birational. Otherwise the map of the parameter line to the smooth projective normalization would ramify only where \(P\) ramifies. Every finite critical point of \(P\) is a simple pole of \(A/T\), excluding ramification there by multiplicativity of indices. A cover from the projective line of degree greater than one cannot ramify only at infinity, by Riemann–Hurwitz. Equality of the curves therefore gives a Möbius change fixing infinity. It fixes zero as well, the unique finite pole of the second function where the first is unramified. Thus it is \(X\mapsto\zeta X\), and \(\zeta^k=1\) by the leading coefficient. Also \(\delta=0\).

Every coordinate matches this change since exceptional inverse parameters of each birational parametrization form a finite set algebraic over its own coefficients. Translation of the first output does not affect that set. The earlier transcendence excludes every such exception. The product constraint gives \(\zeta^n=1\), so the two critical points represent the same effective point. This proves the single-fold assertion on every nonconical branch.

For existence, one may apply the [conical theorem](CONICAL_INERTIA_THEOREM.md) on a nontrivial connected torus isogeny of the effective torus. The lift has degree greater than one and the identity still supplies a local section. There must be a nonconical branch, which also occurs on the effective torus by étaleness and the absence of nonconical escape. The same theorem applied on effective points gives the full symmetric group. On any connected lift, nonconical meridians match two blocks with opposite shifts, fixing the rest. Thus the ordered group contains the full sum-zero subgroup and is determined by its total, precisely the norm subgroup in the theorem.

### Irreducibility off the omitted cones

In fact the closure of the nonconical branch part is irreducible. To see this, work over the general \(p,[A]\) on the loss-free stratum, with \(K=1\). Before ordering roots the solution space for \(f\) is geometrically irreducible. After listing the simple poles, their nonzero values of \(f\) are free except for the fixed constant, the log jets satisfy independent affine equations, and the extra interpolation coefficients are free. Deleting closed exceptions preserves this conclusion. Ordering the roots still gives an irreducible space. Indeed choose a squarefree admissible member \(f_0\) over general complex parameters and vary it by
\[
 f=f_0+T^2(u+vX).
\]
The degree bound \(2k+1\le n-m-1\) ensures these variations are allowed. Two distinct roots away from the poles determine \(u,v\) uniquely. The ordered-pair incidence is therefore irreducible, giving double transitivity. Double roots occur at tangencies to \(g=-f_0/T^2\). At a general tangency \(g''\ne0\), and the parameter curve in \((u,v)\) has derivative \(g''(X)(-X,1)\). Its tangent recovers the unique contact parameter, so a general such polynomial has exactly one double root and supplies a transposition. The pencil has geometric group \(S_n\). Deleting any further proper exceptional loci from the parameter plane does not decrease monodromy, by perturbing loops. The same argument over general parameters, or over an algebraic closure of their function field in characteristic zero, proves irreducibility of the ordering cover. All divisorial components under consideration dominate the parameters by the incidence bounds. Hence there is just one such component, proving the assertion about its image. This says nothing about other components on the omitted cones.

## Weyl return and effective degree

The full symmetric group on effective points cannot increase on the simultaneous Weyl quotient. In fact the simply connected ordered group also persists there. Here is a more general observation for \(SL_n,\ n\ge3\). Let \(P_0\) be the rational product of all effective inverse points and let \(B\subset\mu_d\) be the ordered norm subgroup. This product has a rational lift \(P_1\) to \(T/B\). Indeed the divisor valuations of \(P_0\) belong to the cocharacter lattice of \(T/B\) by definition of \(B\). Lift its factorization as a product of cocharacters evaluated on irreducible polynomials, choosing a lift of the remaining constant. Equivalently the product of lifted origins modulo \(B\) has trivial ordered continuation. The different choices of lift differ by \(\mu_d/B\).

For a coordinate transposition \(s\), the ratio \(sP_1(sy)/P_1(y)\) is constant in \(\mu_d/B\) by equivariance downstairs. At the reflecting hyperplane the valuation of \(P_1\) is zero or proportional to the corresponding coroot, by the log-residue constraint on norm valuations. Thus an unchanged coordinate character \(t_i^{|B|}\) has valuation zero there. Evaluating it on the ratio and specializing to a general point of that hyperplane gives one. This character distinguishes \(\mu_d/B\), so the ratio itself is one. Hence \(P_1\) is Weyl equivariant and no return adds a total outside \(B\). Weyl permutations act trivially on the central shifts. The Lie-base statements follow by conjugation and the geometrically integral generic orbit as in the [exterior argument](A_EXTERIOR_GLOBAL.md).

There is an exact degree prescription. Use independent generic output differences \(c_i\) over \(\mathbb Q\), \(1\le i<n\). In their rational function field form the algebra on \(x_1,\ldots,x_n\) with relations \(\prod x_i=1\) and \(P(x_i)-P(x_n)=c_i\), with the moments computed from those same variables. The dimension is \(dM\) by the actual generic fiber equations. Dominance and generic finiteness follow from the invertible trace differential at the identity. The norm subgroup can be computed by the cited norm method, using the effective invariant subalgebra. This prescription may be computationally expensive.

## Cross-checks and extensions

The [general Schur theorem](A_STABLE_SCHUR_MONODROMY.md) proves the same conclusion in a larger required rank by a different argument, including a direct derivative test at zero. For the [three-box hook](A_THREE_BOX_HOOK.md) the degree and total subgroup have closed formulas. In particular the nonzero total permitted by this theorem actually occurs.

Run the [hook audit](tools/audit_type_a_hooks.py) from this directory.

~~~sh
sage -python tools/audit_type_a_hooks.py
~~~

The Weyl-character tests passed for \((n,a,b)=(9,1,1),(12,2,1),(12,1,2),(14,2,2)\). They construct the actual log Hessian from weight multiplicities and find a simple sectional critical root modulo \(65537\), with nonzero kernel cubic and radial pairing. These witnesses lift by simplicity. Independently differentiating the two hook factors over dual numbers verifies (1). The leading-moment and rational-moment equations have combined rank \(2m+2\) by direct differentiation in the root coordinates, including the product equation. The proof of uniformity uses the incidence and valuation arguments above.
