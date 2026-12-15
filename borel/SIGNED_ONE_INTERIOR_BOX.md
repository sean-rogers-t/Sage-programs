# Beyond hooks. Signed characters with one interior box

Work over \(\mathbb C\) in types \(B_n,C_n,D_n\), with a simple simply connected group. A partition has exactly one box off its first row and first column precisely when
\[
 \lambda=(a,2,1^b),\qquad a\ge2,\quad b\ge0 .
\]
Write \(k=a+b+2\) for its size and \(d=k-1\) for its longest hook. Assume \(n\ge4d+1\). Use the irreducible with this highest weight in vector coordinates. Over the ordered Cartan the geometric group on the **effective** inverse points is symmetric except in C and D with \(k\) odd, where it consists of all permutations of inversion pairs together with the even total flips. In the symmetric case the full simply connected answer adds precisely the sum-zero translations by the representation kernel. In the paired case C already is faithful, and D has an additional spin double cover. On that lift the group contains every sum-zero shift by the four-element combined deck group above the pairs, with possible further total in the spin direction. No assertion here fixes that extra total or the effect of forgetting the marking.

The jump from [hooks](SIGNED_HOOK_MONODROMY.md) matters. The leading gradient coefficient now **varies** and can vanish. The moment Hessian need not be invertible even at general parameters. Two methods remove these obstacles. Variations transverse to a candidate exceptional divisor fix its kernel polynomial up to scale. Over general moments a determinant affine in each independent residue variable gives generic reducedness even if it factors.

## Character input

Use \(x_i=t_i+t_i^{-1}\), \(y_i=t_i-t_i^{-1}\), \(c_j=\sum_i x_i^j/j\) and \(e=1\) in B, zero otherwise. Let \(\chi\) be the character. The [weight formula](https://arxiv.org/abs/1701.01538) identifies the map after a linear change with
\[
 F_i=y_iQ(x_i),\qquad Q(X)=\sum_{j=1}^d \chi_{c_j} X^{j-1}.
\]
There are no higher moments in \(\chi\), and with a fixed sign \(\sigma=\pm1\)
\[
 [X^{d-1}]Q=\sigma(c_1+e),\qquad \partial_{c_d}Q=\sigma.       \tag{1}
\]
Indeed stable [Littlewood restriction](https://arxiv.org/pdf/math/0311159) differs from the vector GL Schur character only in degrees at most \(k-2\). In the usual power sums of vector eigenvalues, differentiation in \(p_j/j\) removes a rim hook of length \(j\) with its height sign by Murnaghan–Nakayama and the Frobenius formula. There is no full rim hook. Removing \(d\) leaves the first box, with a unique border strip, hence gives \(\sigma p_1\). Vector power sums divided by \(j\) are \(c_j\) plus lower terms by the reciprocal two-term recurrence and \(p_1=c_1+e\). This proves both identities, including the mixed derivative assertion.

We need one endpoint fact. The identity \(Q(2)=Q(-2)\) in the moments is possible only for \((3,2,1)\), and then \(Q\) is even in \(X\). Indeed the top weighted term of the difference comes from \(j=2\) whenever a domino can be removed. It is nonzero, since the resulting distinct Schur characters are independent. A partition with no removable domino is a staircase (successive row lengths drop by one including the last). The only such diagram here is the one stated.

To check evenness in this case write \(H_*,E_*\) for the corrected series in the [hook formula](SIGNED_HOOK_MONODROMY.md), with coefficients \(h_j,e_j\). They satisfy \(H_*(z)E_*(-z)=1-z^2\), so \(e_1=h_1\) and \(h_3-e_3=h_1(h_2-e_2)\). Multiplying the character of \((3,1,1)\) by the vector character adds or removes one box, each once. This follows also by multiplying its Weyl numerator by the vector weights and straightening, where in B the zero-weight term cancels the sign reflection at the last coordinate. Subtract all other summands to isolate \((3,2,1)\). By the hook product derivative and the second-order recurrences, with
\(P=X^2+h_1X+h_2-1,\ R=X^2-h_1X+e_2-1\), this gives
\[
 Q=h_1 P R-h_3 R-e_3 P+\chi_{(3,1,1)}.
\]
Indeed the two larger outer hooks and the two removals pair along the row and column recurrences. The odd coefficients vanish by the stated identities.

## Set-up on a nonconical branch

Work off \(F_i=0,\ F_i=\pm F_j\), so that the \(x_i\) are distinct and \(y_iQ(x_i)\ne0\). Put
\[
 T=XQ+(X^2-4)Q',\quad
 S=(\chi_{c_i c_j})_{1\le i,j\le d},\quad
 u(X)=(1,X,\ldots,X^{d-1})^t,\quad V_{ij}=y_i x_i^{j-1}.
\]
Then \(H=dF\) in logarithmic coordinates is
\[
 H=\operatorname{diag}(T(x_i))+V S V^t .
\]
The moment projection is smooth on this open. The [escape theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) excludes divisorial nonproperness away from linear hyperplanes through zero. Hence at a general point of any nonconical branch we work with a finite torus map locally. Any critical divisor there maps generically finitely and separably to the branch. Its logarithmic kernel is a line, **transverse** to the divisor since the restriction has rank \(n-1\). Take a nonzero kernel vector \(v\) and use a dot for its variation. Then
\[
 A=-\dot Q=-u^t S V^t v,\qquad v_i T(x_i)=y_i A(x_i).        \tag{2}
\]

### Vertical exclusion, first step

Suppose a contributing critical divisor lies over a proper locus of moments. It then fills an open subset of fibers above a hypersurface \(D\) in moment space. Fix a general point of \(D\). The monic polynomial \(f=\prod(X-x_i)\) now has fixed first \(d\) coefficients after the leading one, with the rest free. The polynomial \(T\) cannot vanish identically since \(Q\ne0\) and \(Q\mapsto T\) is injective. Therefore every \(T(x_i)\ne0\) at the general point and \(A\ne0\).

Stationarity as in the [direct Hessian audit](SIGNED_HOOK_AUDIT.md) gives
\[
 R=\frac{(X^2-4)A^2}{T}\quad\text{is a polynomial of degree at most }d.       \tag{3}
\]
Here is the detail allowing the leading degree to drop. For fixed moments the Hessian is singular throughout the slice. Differentiate \(v^t H v=0\) along it. Terms involving derivatives of \(v\) disappear. Using \(v=-\operatorname{diag}(T(x_i))^{-1}V S V^t v\), the result is stationarity of \(\sum_i R(x_i)\), holding the current \(A\) fixed. Thus \(R'(x_i)=B(x_i)\) for one polynomial of degree at most \(d-1\), by the differentials of the moment constraints. Clearing \(T^2\) gives a polynomial of degree at most \(3d-1<n\), so equality is identical. This proves (3).

If \(D\) is \(c_1+e=0\), transversality forces \(\dot c_1\ne0\), so \(\deg A=d-1\) by (1). But \(\deg T<d\), contradicting (3). Hence \(T\) has degree \(d\).

### Vertical exclusion, transverse uniqueness

Normalize the kernel direction by requiring the derivative of a local equation of \(D\) to equal one. **At fixed general moments \(A\) is now independent of the remaining coefficients of \(f\).** To prove this compare two points. Their difference \(B\) of kernel polynomials comes from a variation tangent to \(D\). On a dense smooth open of \(D\), the root multiplicity pattern of \(T\) and the multiplicities at the two endpoints are constant. After local labeling, a tangent variation therefore differentiates \(T\) to
\[
 \pm\big(XB+(X^2-4)B'\big),
\]
vanishing to order at least \(m-1\) at each nonendpoint root of multiplicity \(m\), and at least \(m\) at an endpoint root of multiplicity \(m\). At a nonendpoint root (3) already makes \(B\) vanish. Its first nonzero term of order \(j\ge1\) contributes order \(j-1\) to the displayed derivative. At an endpoint \(r\) a term of order \(j\ge0\) contributes at order \(j\) with multiplier \(r(1+2j)\ne0\). Thus \(T\mid B\). Since \(\deg B<d\), the difference is zero.

The top coefficient of (2) and (1) now give a constant over the fixed-moment slice,
\[
 [X^{d-1}]A=-\sigma\dot c_1
   =-\sigma\sum_i\frac{(x_i^2-4)A(x_i)}{T(x_i)}.
\]
Use the same interpolation by differentiation as in (3), with this fixed \(A\). The summand must be polynomial. Hence
\[
 A/T=\frac{b_+}{X-2}+\frac{b_-}{X+2}
\]
with some nonzero residue. Comparing leading coefficients gives
\[
 d(c_1+e)(b_++b_-)
   =-c_1(b_++b_-)-2n(b_+-b_-).                            \tag{4}
\]
A nonzero residue requires \(Q\) to vanish at its endpoint. Either endpoint equation solves for \(c_d\) with constant nonzero coefficient by (1), so \(c_1\) remains free along \(D\). This immediately excludes a single residue. If both occur, \(Q(2)=Q(-2)\) must be an identity by (1). In that case \(Q,A\) are even and \(T\) odd. Hence \(b_+=b_-\), again impossible by (4). This excludes every vertical divisor contributing a nonconical branch.

## Horizontal divisors. A determinant in independent residue variables

Now the moments are general. Then \(Q\) has no multiple or endpoint zeros since its constant coefficient varies freely by (1). Likewise \(T\) is simple and avoids the endpoints. Indeed holding \(c_1,\ldots,c_{d-1}\) fixed gives a pencil with variable term \(\sigma c_d X\). Away from zero its roots are the general fiber of a nonconstant rational function. A fixed zero is simple at general \(c_d\). The polynomials \(Q,T\) are relatively prime.

Write \(S=B S_0 B^t\) with \(B\) of full column rank \(s\) and \(S_0\) nonsingular. Where \(T(x_i)\ne0\), the determinant of \(H\) equals
\[
 \prod_i T(x_i)\,\det S_0\,\det\left(
 S_0^{-1}+ B^t\sum_i\frac{x_i^2-4}{T(x_i)}u(x_i)u(x_i)^t B\right).
\]
Each rational summand has polynomial part of degree at most \(d\), so these parts have fixed sums. Partial fractions turn the remaining matrix into a constant plus independent rank-one terms proportional to
\[
 \frac{f'(r)}{f(r)}\, w_r w_r^t,\qquad
 w_r=B^t u(r), \qquad T(r)=0 .
\]
Here \(f(r),f'(r)\) are independent affine coordinates among the free coefficients by \(n-d\ge2d\). All proportionality constants are nonzero. Each \(w_r\ne0\) because \({\rm im}\,S\) contains the constant polynomial by (1). Together they span by Vandermonde.

The small determinant is affine in each ratio separately, and depends on every ratio. Indeed each vector belongs to a basis among them. The corresponding top monomial has coefficient a nonzero scalar times the squared basis determinant. Therefore the determinant is squarefree in those ratios. In the polynomial expression for the large determinant the factor \(\prod_i T(x_i)\) clears precisely the denominators \(\prod_r f(r)\). None of the divisors \(f(r)=0\) divides the result, by the same basis monomials. Ordering the roots and choosing the torus points above them are étale on our open. We have proved generic reducedness for every horizontal critical divisor and excluded every pinned coordinate \(T(x_i)=0\) there in general position. Combined with separability on a contributing divisor this gives ordinary folds.

In addition \(f+cT^2\) preserves the moments and the residue matrix. At a general fold it keeps the kernel polynomial \([A]\) fixed. Indeed eliminating the diagonal part in (2) identifies the kernel with that of the small matrix by \(S V^t v=B w\) for a small kernel vector \(w\). As \(c\) varies no root of \(f\) stays fixed since \(f(r)\ne0\) at every root of \(T\). Consequently each sample \(x_i\) is transcendental over its moments and projective kernel polynomial.

## Recovering a sample without assuming coprimality of the normal numerator

At a general branch point, symmetry identifies the projective kernel with the target normal. Comparing two critical inverses and matching normal scale, we get the same samples \((F_i^2,v_i/F_i)\) of the rational curves
\[
 X\longmapsto \left(Y(X),R(X)\right)=
 \left((X^2-4)Q(X)^2,\ \frac{A(X)}{T(X)Q(X)}\right).
\]
The curves coincide by dimension. Otherwise these finitely many intersection points would be algebraic over two sets of \(d\) moments and \(d-1\) projective parameters with one relative scale, of dimension at most \(4d-1<n-1\).

Each parametrization is birational even if \(A\) and \(T\) share roots. At any root \(r\) of \(T\), \(Y(r)\ne0\) is a simple critical value in the sense of local index two, since \(Y'=2QT\). Two different such roots can have equal values generically only if \(Q\) is even and the roots are negatives. Indeed differentiate equality along \(c_d\). The root movements disappear at critical points. By (1) the equality and its derivative force identical \(Q\)-values and equal squares of the roots. A nonzero root of the pencil varies with \(c_d\), and the odd part of \(Q\) is independent of \(c_d\). Thus equality for opposite roots forces identical vanishing of that odd part. In this event \(A\) is even and \(T,R\) odd.

Choose a root \(r\) of \(T\) where \(A\ne0\), possible by degree. Then \(R\) has a simple pole, so the map to the normalized image curve has local index one. Every other point over this normalized image point has \(Y=Y(r)\ne0,\infty\) and a pole of \(R\), hence also is a root of \(T\) and is likewise unramified. The only possible failure of birationality is therefore degree two in the even case. The resulting Möbius deck involution must fix infinity and preserve the two odd zeros \(2,-2\) of \(Y\). It would negate \(X\), contradicting oddness of the nonzero \(R\). This proves the assertion.

For the same pole and odd-zero reasons the parameter change between the two curves is \(X\mapsto\eta X,\ \eta=\pm1\). Individual samples are matched by it, since none is exceptional by the free variation above. Hence the two moment tuples are related by \(c_j\mapsto\eta^j c_j\). For \(\eta=1\) the actual polynomials agree, including their sign, and equality of \(F\) gives the same torus point. In B, \(\eta=-1\) is excluded already by comparing the squares of the leading coefficients in (1), since \(e=1\). In C and D the character has parity \(k\) under negation of all \(x_i\), from the scalar center. Thus this sign gives exactly simultaneous negation of the torus for even \(k\), and inversion followed by simultaneous negation for odd \(k\).

This proves that every nonconical branch has a single free orbit of folds under the stated symmetries. The [conical theorem](CONICAL_INERTIA_THEOREM.md) and the same central and inversion arguments as in the [signed theorem](SIGNED_STABLE_MONODROMY.md) give the claimed groups. The degree is also specified by the finite algebra there using this \(Q\). These are deductions. The sufficient rank bound, the spin and Weyl totals and a closed degree formula are distinct questions.

## What extends further

For general moment characters the transverse uniqueness argument through (3) still applies at full degree. It implies
\[
 T\ \mid\ (X^2-4)A\,U
\]
for every coefficient variation \(U=\partial_{c_j}Q\), by taking the \(j\)-th coefficient of (2), using symmetry of the moment Hessian and varying the free roots. In particular a nonendpoint pole of \(A/T\) must be a common zero of **all** coefficient variations. Here the constant variation rules this out. For an arbitrary partition it is a substantive condition. Also, when the leading coefficient has a simple zero along a hypersurface, (3) and transversality alone still exclude that vertical branch. One cannot assume such simplicity, independence of a constant variation or simplicity of the general critical polynomial without additional argument.
