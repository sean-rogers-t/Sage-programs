# One nonconical branch hypersurface in all the stable signed series

## The theorem

In each of the [tensor](SIGNED_STABLE_SCHUR_MONODROMY.md), [B spinor](B_STABLE_SPINOR_MONODROMY.md) and [D spinor](D_STABLE_SPINOR_MONODROMY.md) theorems, with their stated bounds and nonempty diagrams (tensor size at least two), there is **exactly one irreducible nonconical branch hypersurface on the ordered Cartan**. Its critical preimage, meaning the closure of the ordinary ramification points dominating it, is irreducible even on the simply connected torus. The critical map has degree equal to the size of the full deck orbit described in each theorem.

This says nothing about components over conical targets or about critical loci contracted into higher codimension. It uses the general-fold, horizontal dominance and existence statements already proved in the linked notes. We give a separate argument for irreducibility. Uniqueness of a fold orbit over one general branch value alone would not imply this conclusion.

## A determinant in independent variables

Work over the field of generic moments, including \(P_\pm\) or \(P\) where applicable. Let \(L\) be the monic polynomial whose roots are the \(x_i\). In each proof, on the open relevant to the nonconical branch, the critical equation up to units is
\[
 \det\left(K_0+\sum_{T(r)=0} a_r z_r w_r w_r^t\right)=0,\qquad
                 z_r=L'(r)/L(r).
\]
Use the polynomial \(T\) of the corresponding proof, with distinct roots off the endpoints. All \(a_r\ne0\). Over the field splitting \(T\), the ratios and the values \(L(r)\) are independent coordinates among the free parameters, by interpolation. This remains true with the endpoint prescriptions present in the spinor cases. The rank-one vectors \(w_r\) are nonzero and span. Thus every ratio occurs, by the nonzero squared basis minors. The determinant is affine in each ratio separately. Any factorization splits the variables into disjoint sets. Passing to the other free interpolation coordinates or localizing off \(L(r)=0\) makes no new factors.

Consequently if \(T\) is irreducible over the moment field, there is at most one factor there. Indeed a factor defined over the field and depending on any ratio must involve that entire Galois orbit. More explicitly one may normalize the displayed polynomial over the splitting field and use the permutation action on the coordinates. The zeros are unchanged by these normalizations. Only the base field irreducibility is needed before restoring ordered torus coordinates.

## The two spinor series

In B put \(R=f+2(X+2)Q\) as in the [proof](B_STABLE_SPINOR_MONODROMY.md). The polynomial \(2R+(X^2-4)R'\), regarded in the moments with \(X\) of weight zero, has top part \(2s_\lambda\). This is absolutely irreducible by the straight-diagram argument in the [tensor proof](SIGNED_STABLE_SCHUR_MONODROMY.md). Therefore in the joint ring any extra factor would depend only on \(X\), which the top part precludes. This proves irreducibility over the moment field by Gauss's lemma, unchanged by the extra independent scalar \(P\).

In D the [proof](D_STABLE_SPINOR_MONODROMY.md) uses \(T=(X^2-4)R'-XR\). It is linear homogeneous in the two independent product variables. Write \(R/P_+\) for the contribution of the plus term alone after removing its scalar. It is \((X-2)R_f/2\) with \(R_f=f+2(X+2)Q_f\). Its contribution to \(T\) is therefore
\[
 \tfrac12(X-2)\big(2R_f+(X^2-4)R_f'\big).
\]
The minus contribution analogously is
\[
 \tfrac12(X+2)\big(-2R_g+(X^2-4)R_g'\big),\qquad R_g=g+2(X-2)Q_g .
\]
Each parenthesis is irreducible by the same highest-weight argument. Neither is an endpoint factor. They are not associates. To check the latter, multiply each by the constant giving top part \(s_\lambda\). At weight \(k-1\), put \(p=\partial_{c_1}s_\lambda\ne0\). The coefficient of \(X^2\) is \(p\) for the normalized plus parenthesis and \(-p\) for the normalized minus one, from differentiating \(2(X\pm2)Q\). The next part of \(f\) or \(g\) itself contributes no \(X\). The two scalar coefficients of \(T\) are thus relatively prime. Linearity and Gauss give the claimed irreducibility also in D.

## Tensor diagrams

For hooks the image of the moment Hessian is the coefficient space of polynomials of degrees \(0,\ldots,l-1\), with \(1\le l<d\). This follows from the [hook factorization](SIGNED_HOOK_MONODROMY.md), and for rows or columns from triangularity in the [signed moment proof](SIGNED_STABLE_MONODROMY.md). Thus every \(l\)-subset of the \(d\) evaluation vectors is a basis. The highest homogeneous part of the small determinant contains precisely every squarefree monomial of degree \(l\). No disjoint partition of the variables allows it to be a product of homogeneous polynomials in the two parts. The number of factors from one side of such a partition varies among the \(l\)-subsets. This proves irreducibility in the ratios even without transitivity on the roots.

For nonhooks \(T=XQ+(X^2-4)Q'\) has top moment-weight part \(X s_{\lambda/(1)}\). The skew Schur factor is absolutely irreducible by the [corrected theorem](https://personal.math.ubc.ca/~steph/papers/HDL2corrADV.pdf) as explained in the tensor proof. The only possible extra factor thus depends on \(X\) alone and must be \(X\). Unless the partition is a staircase, a domino can be removed, and the top term of \(Q'(0)\) from the second moment is nonzero by Murnaghan–Nakayama. Thus \(T\) is irreducible in the nonstaircase case.

### The fixed root in the staircase case

For a staircase \(Q\) is even, \(T\) odd, with \(T/X\) irreducible by the same top part. The only possible factorization over the moment field therefore isolates the variable at zero. Suppose a factor depends just on this variable. At a general zero of that factor the small determinant vanishes simply, with zero partial derivative in every other ratio. The adjugate of the symmetric small matrix is a nonzero scalar times the square of its kernel column. Differentiating therefore makes that column orthogonal to every \(w_r\) with \(r\ne0\). By the kernel elimination in the tensor proof the resulting \(A\) vanishes at each such \(r\).

This calculation can be made at the generic ratio point on that factor. Choose \(L\) squarefree with no endpoint roots. This is possible regardless of the ratios, since after fixing general nonzero values at the roots of \(T\), the variation \(L+\tau T^2\) avoids both endpoints and has general simple roots by separability. Rescale the kernel so \(A=T/X\). In the tensor notation this means \(v_i=y_i/x_i\). Thus for \(j\ge2\)
\[
 \dot c_j=\sum_i x_i^{j-2}(x_i^2-4)
\]
is \(j c_j\) plus terms two weights lower (including a constant for \(j=2\)). Write \(\dot c_1=c_1+a\) with \(a\) left free.

Set \(q_j=\partial_{c_j}\chi\), \(p_j\) its weight \(k-j\) part. The equation \(\dot Q=-T/X\) gives
\[
 a\,\partial_{c_1}q_j=-k p_j+\text{terms of moment weight below } k-j .
\]
In fact coefficient \(j-1\) of \(T/X\) is \(j q_j-4(j+1)q_{j+2}\) with out-of-range terms zero, and the weight Euler operator acts on \(p_j\) by \(k-j\). Eliminate \(a\) from the equations for \(j=1,d\). Their highest terms imply
\[
                p_1\partial_{c_1}p_d=p_d\partial_{c_1}p_1
\]
identically in the general moments. This is impossible. On setting all higher moments zero, both polynomials specialize to nonzero multiples of distinct powers of \(c_1\), by the identity-cycle terms of the outer and inner Schur functions. This rules out the isolated factor.

## Lifting from unordered coordinates

It remains to prove connectedness of the finite choices over a general point of this irreducible determinant. Ordering the roots, selecting signs of \(y_i\), and where necessary selecting a spin lift can otherwise split the result.

Through a general allowed \(L_0\), keep all moments, endpoint prescriptions and jets at \(T=0\) unchanged using
\[
                     L=L_0+M(X)(a+bX).
\]
Take \(M=T^2\) for tensors, \((X+2)T^2\) for B spinors and \((X^2-4)T^2\) for D spinors. In the respective rank ranges the free coefficients include both variations. The numerator \(L_0\) avoids all roots of \(M\). The root group in this pencil is \(S_n\). Indeed two distinct roots determine \(a,b\) uniquely, giving double transitivity. General tangency of a line \(a+bX\) to \(-L_0/M\) gives one double root. The second derivative is not identically zero, and the slope of the parameterized tangent curve recovers the point of tangency at a general smooth image. This gives the transposition. Unramified extra open restrictions do not change the geometric group.

For tensors, either endpoint \(r=\pm2\) can be reached by a single root. The line in the parameter plane with that prescribed root is distinct from the line for the other endpoint and from the nonlinear tangency curve. A general transverse circuit flips one \(y_i\), leaving all other choices fixed on the vector torus. Ordering and all signs therefore form one orbit. On Spin write \(U^2=\prod t_i\). For an additional independent route to connectedness there, use \(P_+^2=\prod(x_i+2)\) as the lift label. A circuit at \(+2\) preserves this label and one at \(-2\) negates it. By conjugating we can flip the same coordinate in these two ways, since the sign of the square root \(P_+\) is measured by its own two-sheet continuation. Their product exchanges the Spin lifts. This applies also to tensor characters that factor through a smaller central quotient.

For B spinors \(+2\) is still free, giving every vector sign by the same argument. The fixed \(P_+\) determines the Spin lift. For D spinors the product of the \(y_i\) is fixed by the two prescribed \(P_\pm\). Every allowed even flip occurs. To see this, the incidence of two distinct roots with specified square roots \(y_i^2=x_i^2-4\) is irreducible, since one may choose any two general points of these rational conics and solve uniquely for \(a,b\). This gives transitivity on ordered signed pairs over distinct indices. Near a general double root away from the endpoints a meridian exchanges just the two root indices by a matching of their signs, leaving the others fixed. Its conjugates give either matching on any pair by this transitivity. Composing the two gives a flip of signs on the two indices. These generate all even changes. Again the vector coordinates and \(P_+\) fix the Spin lift.

Thus the actual ordered torus choices form a single orbit in each case. The irreducible critical equation downstairs has just one component after these lifts on the open in question. The main theorems ensure that some such component dominates a nonconical branch, and no vertical component can do so. This proves the assertion.
