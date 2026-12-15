# Stable spinor highest weights in type B

**Later results.** The [uniform total rules](UNIFORM_MONODROMY_TRANSFER.md) settle the return sign.

Let \(\lambda\) be any nonempty partition of size \(k\), with largest hook \(d=\lambda_1+\ell(\lambda)-1\). For
\[
 n\ge 4d+5
\]
take the irreducible of \(\operatorname{Spin}_{2n+1}(\mathbb C)\) with highest weight
\(\lambda+(\tfrac12,\ldots,\tfrac12)\) in vector coordinates, padding by zeros. The representation is faithful. Together with the [tensor calculation](SIGNED_STABLE_SCHUR_MONODROMY.md) and [pure spin](SPIN_MINUSCULE_MONODROMY.md), this treats both stable series in type B.

**Theorem (project deduction).** On the ordered Cartan the geometric monodromy is the full symmetric group on the inverse pairs together with every even total flip. The pairing is \(J(t)=z/t\) for the nontrivial center element \(z\). A general value of every nonconical branch component carries one such pair of ordinary folds. The theorem by itself leaves the possible extra sign on forgetting the marking. The exact ordered degree is specified at the end. No small-rank sharpness is claimed.

## The two extra scalar quantities

Use vector torus coordinates \(t_i\), \(x_i=t_i+t_i^{-1}\), \(y_i=t_i-t_i^{-1}\),
\(u_i=(t_i-1)/(t_i+1)=y_i/(x_i+2)\) and
\[
 P=\prod_i(t_i^{1/2}+t_i^{-1/2}),\qquad P^2=\prod_i(x_i+2),\qquad
 c_j=\sum_i x_i^j/j .
\]
The product is a single-valued spin character, distinguishing the two Spin lifts off its zeros. The other new quantity is its local logarithm \(p\). The Weyl formula gives the character here as \(P f(c)\), with \(f=\chi^{C_n}_\lambda\). Indeed the B numerator now equals the C numerator with the ordinary integral highest weight \(\lambda\), and the ratio of the two denominator alternants is \(P\). The center acts by minus one. This uses no tensor-product irreducibility premise.

Take twice the logarithmic gradient, an invertible linear target change of the [trace map](https://arxiv.org/abs/math/0109066) by the [explicit coefficient formula](https://arxiv.org/abs/1701.01538). Put
\[
 Q(X)=\sum_{j=1}^d f_{c_j} X^{j-1},\quad
 R=f+2(X+2)Q,\quad T=2R+(X^2-4)R',\quad
 Y=P^2\frac{X-2}{X+2}R^2 .
\]
Then \(F_i=P u_i R(x_i)\). Off the homogeneous walls \(F_i=0,F_i=\pm F_j\), every \(t_i\ne\pm1\), \(P\ne0\), and the \(x_i\) are distinct. Indeed \(t_i=-1\) forces all outputs except possibly the \(i\)-th to vanish by the product formula before division. Also \(F_i^2=Y(x_i)\).

Use the character facts in the [signed proof](SIGNED_STABLE_SCHUR_MONODROMY.md). The polynomial \(f\) uses just the first \(d\) moments, with highest weighted part \(s_\lambda\). The leading coefficient \(q=f_{c_d}\) of \(Q\) is a nonzero constant for hooks. Otherwise it is reduced by its irreducible highest weighted part, the inner Schur function up to sign. Also \(R(2)=f+8Q(2)\) is irreducible of weight \(k\) by its top \(s_\lambda\). Here one needs only straight-diagram irreducibility, using the same [corrected theorem](https://personal.math.ubc.ca/~steph/papers/HDL2corrADV.pdf) and absolute irreducibility argument as there.

## Kernel equations

Set \(m=(p,c_1,\ldots,c_d)\), \(S=e^{-p}\operatorname{Hess}_m(e^p f)\) and
\(w(X)=(1/2,(X+2),(X+2)X,\ldots,(X+2)X^{d-1})^t\).
Let \(V\) have rows \(u_i w(x_i)^t\), the logarithmic differentials of \(m\) in the source coordinates. Then
\[
 P^{-1}dF = D+2V S V^t,\qquad D_{ii}=\frac{T(x_i)}{x_i+2}
\]
in logarithmic coordinates, with \(D\) diagonal. For example \(\partial_{\log t_i}u_i=2/(x_i+2)\). All entries of the matrix after removing \(P\) depend on the moments and vector coordinates without a choice of logarithm. A logarithmic kernel vector \(v\) satisfies
\[
 \dot m=V^t v,\quad A=-\dot R-\dot p R=-2w^t S\dot m,\quad
 v_i T(x_i)=y_i A(x_i).                                      \tag{1}
\]
The pairing with the target is
\[
                   \langle v,F\rangle=-2P A(-2).
\]
Thus on any contributing nonconical branch \(A(-2)\ne0\) generically. Indeed the kernel gives the normal by symmetry and the radial vector cannot be generically tangent to a noncone hypersurface, by Euler's equation. As in the signed proof, escape is conical, so we work locally with a finite map, and a contributing critical divisor has transverse one-dimensional kernel by separability.

## Eliminating vertical critical divisors

Here project to \(c\) **without fixing \(P\)**. Singularity of the scaled derivative is independent of this extra sign and scalar. If a contributing divisor fails to dominate \(c\), it fills an open subset of slices over a hypersurface in \(c\), by smoothness of the moment projection on our open. Fix a general such slice. The root polynomial \(L(X)=\prod_i(X-x_i)\) has its first \(d\) coefficients after the leading term fixed and the others free. We have \(T(x_i)\ne0\) generally since the operator \(R\mapsto T\) is injective on polynomials (check at the endpoint \(2\) by the first nonzero term) and \(R\ne0\).

Stationarity at fixed moments now gives
\[
                    (X-2)A^2/T\ \text{polynomial of degree at most }d .       \tag{2}
\]
Indeed differentiating the singular matrix in its kernel as in the signed proof makes \(w\)-coefficient contraction of \(\delta(V^tD^{-1}V)\) zero, with vector \(2S\dot m\). Equivalently the sum over \(x_i\) of the indicated rational function with \(A\) fixed is stationary under all fixed-moment variations. Its derivative agrees at the \(x_i\) with a polynomial of degree at most \(d-1\). Clearing \(T^2\) costs degree at most \(3d+1<n\), giving the identity. The argument does not require \(S\) invertible.

If \(q\) vanishes on this divisor, it vanishes simply. Transversality gives \(\dot q\ne0\), so \(\deg A=d\) even though \(\deg R<d\) and \(\deg T\le d\), contradicting (2). Hence \(T\) has degree \(d+1\). Also \(T(-2)\ne0\) by (2) and \(A(-2)\ne0\).

Normalize the transverse velocity by differentiating an equation of the moment hypersurface to one. The polynomial \(A\) is fixed along the slice. For two such choices, write \(B\) for the difference of the polynomials. Then \(2B+(X^2-4)B'\) is a tangent derivative of \(T\) up to a multiple of \(T\) and sign (the multiple accounts for \(\dot p\)). At an interior root of multiplicity \(h\), (2) forces \(B\) to vanish and the tangent derivative vanishes through order \(h-2\), by differentiating the locally constant multiplicity pattern. Thus \(B\) has order at least \(h\). At \(2\) the derivative must have order at least \(h\) if this fixed root occurs. The first term of \(B\) of order \(j\) contributes with nonzero factor \(2+4j\), so \(B\) again has order at least \(h\). This would give \(T\mid B\), forcing \(B=0\).

Suppose \(g=(X^2-4)A/T\) has a pole \(r\). We have excluded \(-2\). The following argument includes \(r=2\), since a higher-order root of \(T\) there could in principle leave a pole. We have
\[
 \dot m=\sum_i g(x_i)
       \left(\frac1{2(x_i+2)},1,x_i,\ldots,x_i^{d-1}\right)^t .
\]
Vary \(L'/L\) in the highest relevant jet at \(r\), keeping the other pole jets unchanged. This varies \(\dot m\) by a nonzero multiple of
\[
 w_r=\left(\frac1{2(r+2)},1,r,\ldots,r^{d-1}\right)^t .
\]
Indeed the polynomial parts of the summands have degree at most \(d\), and there is no extra pole at \(-2\) because \(g\) vanishes there. The sums of proper fractions are given by the negative residues after multiplication by \(L'/L\). Hermite interpolation costs at most \(2(d+1)\) free coefficients. Normalization and (1) imply that \(w_r\) is tangent to the product of the moment hypersurface with the \(p\)-line and \(S w_r=0\).

Integrate this field locally with a chosen pole label. The gradient of \(e^p f\) is fixed along it. In particular \(e^p R\) is fixed, and so is \(e^p T\). Hence \(r\) is constant and the moments run along a line with first \(c\)-velocity one. But \(e^p f\), itself a gradient entry, cannot be constant there. The polynomial \(f\) on this line has exact degree \(k\) by its unique top ordinary-degree term in \(c_1^k\), and the exponential has nonzero exponent slope \(1/(2(r+2))\). This contradiction excludes every pole of \(g\).

Consequently \(A/T=b/(X-2)\) for \(b\ne0\). Then \(\dot x_i=b(x_i+2)\) and \(\dot p=nb/2\). Comparing the leading terms of \(A\) in (1) gives
\[
                 (E_2+d+n/2)q=0
\]
on the moment hypersurface, where \(E_2\) is the derivation induced by \(\dot x_i=x_i+2\). The left side has weight \(k-d\) with nonzero top part \((k+n/2)\) times the top of \(q\). But the hypersurface must be \(T(2)=0\), equivalently the irreducible \(R(2)=0\) of weight \(k\). This is impossible. No vertical divisor contributes.

## General moments and simple folds

Over general moments the space of first variations of \(P R\) includes the constant polynomial. Indeed consider the gradient map of \(e^p f(c)\) on a local analytic chart in \((p,c)\). At general points its tangent image is the image of \(S\), and its fibers are locally open in affine subspaces. This follows by the constant rank theorem and symmetry of the Hessian, since the kernel is the orthogonal complement of that image, hence fixed locally along each fiber. On a line in such a fiber the entry \(e^p f(c)\) itself is constant and generically nonzero. Polynomiality of \(f\) forces \(p\) constant on the line. Thus all kernel vectors have zero \(p\)-coordinate. The image contains the first coordinate vector, and \(2w^t\) converts it to the constant polynomial. Integrating a local lift of this variation gives the pencil \(P R+\tau\). In using general parameters we may vary \(P\) independently of \(c\), since fixing it means prescribing the extra value \(L(-2)\).

Therefore \(T\) is simple at general moments. For \(P T\) the pencil adds \(2\tau\), and the endpoint values can both be made nonzero. Likewise \(R\) is simple and avoids the endpoints. The two are coprime.

Factor \(2S=B S_0 B^t\) with \(B\) full column rank and \(S_0\) nonsingular. Off roots of \(T\), the determinant after division by the diagonal determinant and \(\det S_0\) is
\[
 \det\left(S_0^{-1}+B^t
   \sum_i\frac{x_i-2}{T(x_i)}w(x_i)w(x_i)^t B\right).
\]
The polynomial parts have degree at most \(d\) and hence fixed sums. By partial fractions each root \(r\) of \(T\) contributes a rank-one term with vector \(B^t w(r)\) multiplied by a nonzero constant times \(L'(r)/L(r)\). These vectors are all nonzero by the constant variation, and span by evaluation of the basis through degree \(d\). Jets at all \(d+1\) roots are independent since \(n-d\ge2(d+1)\). As in the [signed proof](SIGNED_STABLE_SCHUR_MONODROMY.md), this determinant is squarefree because it is affine in each ratio. Every ratio occurs via a squared basis determinant. Restoring the diagonal determinant clears the factors \(L(r)\) without introducing a component there. Hence each contributing branch has ordinary folds, with generic source coordinates avoiding the roots of \(T\).

The variation \(L+\tau(X+2)T^2\) preserves the leading coefficients through the required range since \(2d+3<n-d\). It preserves \(L(-2)\), the small kernel and the parameters \(c,P,[A]\), while moving every coordinate. The assertion on \([A]\) follows by eliminating the invertible diagonal in (1). Thus every individual sample is transcendental over its parameter field.

## Identifying two folds with a common target and normal

The samples \((F_i^2,v_i/F_i)\) lie on the rational curve
\[
 X\longmapsto\left(
 Y(X),\quad Z(X)=\frac{(X+2) A(X)}{P\,T(X)R(X)}
 \right).
\]
If two critical inverses gave different curves after normal scale is matched, the common points would be algebraic over two sets of parameters \(c,P,[A]\) and one relative scale. Their dimension at most \(4d+3\) is less than target branch dimension \(n-1\). Hence the curves agree.

The parametrization is birational. Indeed \(Y\) has just two poles of orders one and \(2d\) at \(-2\) and infinity. It admits no nontrivial rational decomposition. For an outer function with one pole, its degree would divide both orders. For two poles there must be just one point over each under the inner function, so its degree would divide both. More poles are impossible. Apply this to factorization through the rational normalization of the curve. The sole remaining nonbirational possibility is \(Z\in\mathbb C(Y)\), taking parameters fixed. But at some root of \(T\) the numerator \(A\) is nonzero by degree. This gives a simple pole of \(Z\) at a ramified point of \(Y\), since \(Y'=2P^2 R T/(X+2)^2\). Such a pole is impossible for a function of \(Y\).

The comparison Möbius map must fix both poles individually and also \(2\), the unique odd-multiplicity zero of \(Y\). It is the identity. By transcendence of every sample over the parameters no exceptional point intervenes. Thus all \(x_i\) agree, and \(P\) agrees up to sign. If the sign is the same, the outputs recover each \(u_i\) and hence the vector point, while \(P\) specifies the lift. Otherwise all \(u_i\) negate, precisely the action of \(J\) (inversion alone preserves \(P\)). This proves uniqueness on pairs.

Finally the [conical theorem](CONICAL_INERTIA_THEOREM.md) gives the transitive matching subgroup, hence all permutations with all even flips. No odd total can occur on the ordered base by the same theorem's divisorial argument for a central inversion. This finishes the proof.

## Exact degree prescription

Over the rational function field of independent \(b_i\), take the equations
\[
 P^2=\prod_i(x_i+2),\qquad
 P^2 (x_i-2) R(x_i)^2=b_i^2(x_i+2)
\]
in \(P,x_1,\ldots,x_n\), **inverting** \(P\). Their finite algebra has dimension the full degree. Indeed \(u_i=b_i/(P R(x_i))\) recovers \(t_i=(1+u_i)/(1-u_i)\) and \(P\) fixes the lift. The inversion removes spurious clearing-of-denominator solutions. Generic finiteness follows independently at the identity. Halve the dimension to get the number of pairs. For the excluded empty diagram use the much simpler published spin map directly. The general proof above is a project deduction.
