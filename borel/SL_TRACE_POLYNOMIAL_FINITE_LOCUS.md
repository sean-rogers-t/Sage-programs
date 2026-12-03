# Trace-polynomial characters on \(SL_N\): the full finite locus, exceptional fibers and defining monodromy

Let \(N\ge2\). Suppose an actual locally faithful representation of \(SL_N\) has character \(F(A)\) with \(A=\operatorname{tr}g\), \(F\in\mathbb C[t]\) of degree \(d\ge1\). Nonnegative integral sums of tensor powers of the defining representation supply such characters. Put \(D=F'\). On \(\mathfrak{sl}_N\), the trace form of the representation is \(D(N)\operatorname{tr}(XY)\), by the second-order expansion of \(F(\operatorname{tr}\exp X)\) at zero. Its coefficient is nonzero by local faithfulness. For the scaled target \(H=D(N)\theta_\rho(g)\), the full group map is exactly
\[
                   H=D(A)(g-AI/N).
\]
Indeed the derivative of the character in the direction \(gX\) pairs \(F'(A)g\) with \(X\) by the defining trace form. The results concern this given generalized Cayley map; scaling the target by \(D(N)\ne0\) preserves the loci and degrees below.

**Theorem.** The generic degree is \(Nd\). For \(d=1\) the group map is finite flat of rank \(N\) on the whole Lie algebra, in agreement with the published defining case. For \(d\ge2\), the nonproper-value locus of the group map is exactly the determinant hypersurface \(\det H=0\). On its complement the map is finite flat of rank \(Nd\). For \(N\ge3\) the diagonal torus map has the same finite/nonproper assertions with the determinant restricted there; the \(SL_2\) torus map is finite everywhere. In particular, when \(N\ge3\) the generic target on a single repeated-eigenvalue wall is invertible. The map is finite near its generic regular Jordan target on that wall even though \(D(A)\) is a nonconstant factor of every root coefficient. This family distinguishes a generic wall test from the bare existence of zeros of a root coefficient.

## Monic reconstruction and genuine exceptional roots

Introduce a scalar variable \(a\) and the polynomial
\[
 P_H(a)=\det\!\left(H+\frac{aD(a)}{N}I\right)-D(a)^N.
\]
Its leading coefficient is constant and nonzero and its degree is \(Nd\); the two terms have unequal degrees \(Nd\) and \(N(d-1)\). Wherever \(D(a)\ne0\), its roots recover the source by
\[
                     g=H/D(a)+(a/N)I .
\]
This matrix has determinant one and trace \(a\). Conversely these are the original equations. Over \(\det H\ne0\), \(D(a)\) is a unit in the quotient by \(P_H\), since \(P_H\equiv\det H\pmod{D}\). Consequently the displayed scalar polynomial, made monic by constant division, presents the actual inverse scheme there, giving finite flatness. For \(d=1\), \(D\) is a nonzero constant and the presentation works everywhere. Over the generic target the algebra is separable since the source is integral and the function field has characteristic zero. The argument works on the torus by replacing \(H\) by its diagonal entries. [Kostant–Michor, §6.2](https://arxiv.org/pdf/math/0109066)

If \(d\ge2\), choose any complex root \(a_0\) of \(D\). At a nonzero singular \(H_0\) the scalar polynomial has the root \(a_0\). Approach \(H_0\) by invertible traceless \(H\); along a branched curve a root \(a\to a_0\) exists by monicity. At least one matrix entry of \(H/D(a)\) is unbounded, so its reconstructed source escapes. There is no cancellation with the bounded scalar \(aI/N\). At \(H_0=0\) the full group fiber contains each trace level \(A=a_0\); each contains a noncentral matrix and an unbounded conjugacy class. The torus statement at zero follows by closure from nonzero singular diagonal targets when \(N\ge3\). There is one low-rank **exception for the torus**: if \(N=2\), its determinant-zero target is just zero, and \(D(a)\) times the defining torus coordinate gives a nonconstant Laurent polynomial on \(\mathbb G_m\) with nonzero poles at both zero and infinity. It is finite on the whole torus target for every \(d\). The full group still has nonproper locus the nilcone for \(N=2\).

For nonzero singular \(H\), discard exactly the roots with \(D(a)=0\); none of them is an actual matrix solution. Their polynomial multiplicity is not automatically their multiplicity as points of the group fiber. To compute the algebra remaining after discarding them, invert \(D(a)\) in \(\mathbb C[a]/P_H\). For explicit local orders let \(m\) be the algebraic multiplicity of the zero eigenvalue of \(H\), and write \(\det(H+tI)=t^m Q_H(t)\), \(Q_H(0)\ne0\). When \(0<m<N\), a nonzero root \(a_0\) of \(D\) of order \(e\) occurs in \(P_H\) with order \(em\). If \(a_0=0\), write \(D(a)=a^eD_0(a)\) with \(D_0(0)\ne0\). The order is \(\min(m(e+1),Ne)\) when the two integers differ. When equal, the order is \(Ne\) plus the order at zero of
\[
       N^{-m}Q_H(aD(a)/N)-D_0(a)^{N-m}.
\]
This follows by direct factorization, retaining the possible cancellation at this special value. The bracket cannot be the zero polynomial, because \(P_H\) has nonzero leading coefficient. No division by the vanishing derivative recovers a missing source.

For a nonzero nilpotent \(H\), one has \(P_H(a)=D(a)^N((a/N)^N-1)\). Thus the actual fiber is the reduced set
\[
          g=\zeta I+H/D(N\zeta),\qquad
          \zeta^N=1,\quad D(N\zeta)\ne0.
\]
For a mixed character some \(N\zeta\) can be roots of \(D\). For example if \(N\) is even, take \(F(A)=2NA+A^2\). It is an actual character, and \(D(-N)=0\), so a nonzero principal nilpotent target has \(N-1\) points. This is consistent with Kostant–Michor Corollary 4.7, which assumes irreducibility. If \(H=0\), one must restore all of \(D(A)=0\); as a set the fiber is the union of these trace levels with the central scalars \(\zeta I\). This statement does not assign a reduced scheme structure to that union.

## Monodromy for the defining representation

For \(F(a)=a\), rescale \(a/N=t\). On an ordered diagonal target with coordinates \(c_i\) and \(\sum c_i=0\), let \(p(t)=\prod_i(t+c_i)\). The \(N\) inverse points are the roots of \(p(t)-1\), with source eigenvalues \(t+c_i\). We compare four bases over \(\mathbb C\), always restricting to a dense open where the inverse points are distinct.

1. **Unordered eigenvalues, the base \(\mathfrak t/W\).** The coefficients of the depressed monic polynomial \(p\) are independent. The splitting field of \(p-1\) has group \(S_N\): adding a constant to the last free coefficient preserves the generic depressed polynomial, whose independent ordered roots with fixed sum zero have invariant field the symmetric coefficient field. The generic fiber of the induced \(T/W\to\mathfrak t/W\) has these \(N\) points, with full symmetric monodromy.
2. **Ordered eigenvalues, the base \(\mathfrak t\).** Ordering the \(c_i\) adjoins the splitting field of \(p\). It does not reduce the group of \(p-1\). Indeed its discriminant is an irreducible divisor in the coefficient space, by the parametrization with one double root and the remaining roots generically simple, or by the symmetry of all transposition walls. It differs from the discriminant of \(p\): \(p=t^N+1\) belongs only to the former divisor. At the generic point of this divisor the inertia of the splitting field of \(p-1\) is a transposition (the two coalescing labeled roots supply its quadratic normal parameter), and the splitting field of \(p\) is unramified there. Their intersection is a Galois subextension on which this transposition acts trivially. The normal closure of a transposition is all of \(S_N\), so the intersection is the base coefficient field. Thus the monodromy of \(T\to\mathfrak t\) is again \(S_N\), including \(N=2\). Equal base dimensions by themselves would not prove this.
3. **The full Lie algebra \(\mathfrak{sl}_N\).** Dominantly parameterize its regular semisimple part by \(SL_N/T\) times the ordered torus target. The geometrically integral variety \(SL_N/T\) leaves the preceding splitting group unchanged over its function field. The full-matrix group therefore contains \(S_N\) as a subgroup of its own permutation group on \(N\) letters, and equals \(S_N\). This is also immediate from the geometrically integral generic fiber of the characteristic-polynomial map.
4. **An individual isospectral conjugacy orbit.** When the eigenvalues are fixed, each scalar root \(t\) is constant; \(H\mapsto H+tI\) is a global regular section. Thus on an individual generic isospectral orbit the cover splits and the monodromy is trivial. This differs from the ordered eigenvalue base where the \(c_i\) vary.

The preceding groups are geometric generic monodromy groups. They do not assert \(S_{Nd}\) for general \(F\). For a pure tensor power \(F(a)=a^d\) with \(\gcd(N,d)>1\), multiplying by a central \(\gcd(N,d)\)-th root of unity fixes the map, giving a nontrivial deck action on a generic fiber. The determinant-one reconstruction is essential when comparing different group lattices.

## Symplectic defining comparison

On the ordered diagonal target for the defining \(Sp_{2n}\) map, after a scalar normalization the independent equations are \(z_i-z_i^{-1}=c_i\). The \(n\) square classes \(c_i^2+4\) are independent in \(\mathbb C(c_1,\ldots,c_n)^*/(\cdot)^2\): valuation at \(c_i=2\mathrm i\) detects the \(i\)-th exponent alone. The monodromy on the \(2^n\) sheets is the translation action of \((\mathbb Z/2)^n\). On a generic isospectral orbit the equations have fixed root choices and the cover splits as above, since the eigenspace projectors are global polynomials in the matrix with constant coefficients. This independently illustrates why an ordered torus base and a fixed-spectrum orbit must be distinguished.


For comparison, on the **unordered symplectic base and on the full Lie algebra** the group is \((\mathbb Z/2)^n\rtimes S_n\), acting on the sign vectors by independent flips and permutations. Indeed the invariant base has independent coefficients of the polynomial with roots \(r_i=c_i^2\). The source quotient chooses the unordered values \(x_i=z_i+z_i^{-1}\), which satisfy \(x_i^2=r_i+4\). Its Galois closure is obtained by adjoining the ordered \(r_i\) and then their independent radicals \(\sqrt{r_i+4}\); permutations of the pairs split the extension by \(S_n\). The action on sign vectors is faithful. For a full generic semisimple \(H\), choose the polynomial \(X(t)\) of degree less than \(n\) interpolating \(X(r_i)=x_i\). Then \(g=(H+X(H^2))/2\) in the same normalization; this formula and its inverse are invariant under simultaneous relabeling. The generic symplectic adjoint-quotient fiber is geometrically integral, so passage to the full Lie algebra preserves the invariant-base Galois group. Ordering only the \(r_i\) already removes its permutation part; ordering the \(c_i\) as well leaves the same sign group previously verified.
