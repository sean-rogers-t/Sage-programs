# One Kostant line realizes the entire strict exceptional group

For the consequences at numerical targets see the [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md). It distinguishes the ordered torus formula, ordinary Lie lines, general lines in the quotient and highest Kostant lines. A possible infinite family of cubic losses on the last kind of line disappears on the first three.

## Main theorem

Let \(G\) be simple, simply connected and complex of type E6, E7 or E8. Take the original Springer–Cayley maps for a finite list of distinct strictly dominant highest weights. Use one common Lie algebra target and the actual inverse points. On the adjoint quotient \(V/W\), \(V=\mathfrak t\), choose **any** homogeneous system of polynomial generators \(p_d\). The indices are their degrees. They are distinct in these types.

| Type | Invariant degrees | One sufficient moving coordinate |
|---|---|---|
| E6 | \(2,5,6,8,9,12\) | \(5,8,9,12\) always, with the test below for 2 and 6 |
| E7 | \(2,6,8,10,12,14,18\) | any one |
| E8 | \(2,8,12,14,18,20,24,30\) | any one |

**Fix general constants for all coordinates but one and vary the indicated coordinate.** Along this affine line the joint group is exactly the full group of the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md). Moreover the marking of the target Cartan has the entire Weyl group **independently**, so including this marking gives the direct product with \(W\). All statements concern the good open of the line. Generality is for the chosen finite list.

In particular in every type in the table one may vary just the highest-degree generator. Lift to the Kostant section using a principal triple \(e,h,f\). This gives **actual Lie targets on an affine line**
\[
                           x(s)=x_0+s e_{-\vartheta}
\]
in the slice \(e+\mathfrak g^f\), with \(\vartheta\) the highest root. The origin \(x_0\) here is general in the slice. The point \(e\) would be a special choice and is not prescribed. One can therefore see the full inverse action by moving just the highest negative root coordinate in a fixed Kostant slice. The Weyl permutations of the centralizing tori of these same elements remain independent of all inverse permutations.

**Exact rule for every coordinate, including the smaller E6 degrees.** The group always contains the simultaneous zero-total subgroup \(G_0\) and the entire independent \(W\). For the remaining E6 rotations use the ordinary orbit columns from the strict theorem. Keep a column precisely when the invariant product of its hyperplane orbit depends on the moving coordinate. The span of the kept columns is the exact space of allowed total vectors. The [stronger root-wall argument](INVARIANT_LINE_AUDIT.md) shows that only the orbit of the [27-dimensional determinant](E6_DETERMINANT_COORDINATES.md) can be lost, and only when varying degree 2 or 6. Both losses really occur in suitable coordinates. With a general choice of homogeneous generators for the given list **any one** coordinate suffices in E6 as well.

This is different from varying an ordinary linear coordinate on the **marked** Cartan. The inverse equations on this quotient line permit nontrivial Weyl continuation. One can use the line directly in the Lie algebra, or take the simultaneous quotient \(T/W\to V/W\). Passing to the connected marking curve of the line simply removes the independent \(W\) factor.

## 1. What is sufficient on the quotient

On the whole quotient the joint group including the marking is already \(G_*\times W\), where \(G_*\) denotes the strict theorem's group. Indeed the ordered base change retains the full inverse group and the marking is Galois. For the projection forgetting \(p_d\), the geometric generic group on the resulting line is normal and contains inertia of every horizontal divisor, as in the [line argument](STRICT_LINE_MONODROMY.md). It gives the group on a general complex line of the indicated family by the same spreading argument.

The reflection discriminant is irreducible here, since all roots form one orbit. It is horizontal for **every** generator. Otherwise the general affine line would miss it completely. The pullback of the Weyl cover would be finite étale over the whole affine line and hence trivial in characteristic zero over the complex numbers. On a polynomial lift of the line to \(V\), every root form would be a nowhere zero polynomial, hence constant. Since the roots span, this contradicts the nonconstant line. Therefore horizontal inertia surjects normally onto \(W\), being a reflection there.

Each distinguished nonconical branch is horizontal as well, by Section 2. Its generic point, chosen off all other divisors, gives an odd packet sign in just that factor and trivial marking. The normal closure argument in the strict theorem gives \(G_0\times1\). In the quotient by this subgroup only the ternary total space and \(W\) remain. The two parts of any subgroup surjecting onto \(W\) are independent. Indeed any graph correlation with the abelian total space would give a nontrivial ternary quotient of \(W\), impossible since it is generated by involutions. Explicitly divide the total space by the subgroup attained with trivial marking and take the induced homomorphism from \(W\).

By the [product theorem](STRICT_ARITHMETIC_MONODROMY.md) on the quotient, the only additional characters come from cube roots of products of invariant orbit equations. Such an orbit equation is irreducible for an orbit with a nonzero column. Indeed we can choose compatible orientations, each ordinary form occurs once and the orbit is transitive. An equation independent of \(p_d\) becomes a constant on the line and contributes no monodromy. Each equation depending on it is irreducible of positive degree over the field of the other coordinates by primitivity. It has simple roots, disjoint from those of the other such equations, on the general line by separability and resultants. The corresponding meridians give all the retained columns, proving the exact rule.

## 2. A distinguished branch varies in every basic coordinate

This is the key geometric step. Write \(a=(a_i)\) for the simple-root coordinates of the highest weight, all positive, \(A=\sum a_i>1\). Work on the ordered target in these covector coordinates. Suppress one constant trace factor. On the regular Cartan there is a homogeneous rational vector field \(X\), the lift under the étale quotient of \(\partial/\partial p_d\). Thus \(dp_j(X)=\delta_{jd}\). It is regular and nonzero at \(a\), by strict dominance. A vertical branch would be a cylinder in the omitted coordinate, so \(X\) would be tangent to its ordered pullback.

Use the actual vertex folds from the [vertex calculation](DOUBLE_TRANSITIVITY_THEOREM.md), equivalently the [real vertex argument](REGULAR_REAL_ODDNESS.md) through the implicit solution. Here only the complex source arc is needed. For a general covector \(v\) on our target-coordinate space with \(v\cdot a=0\), take a moving normal \(v+\epsilon v_1\), \(v_1\cdot a=1\). In the inverse simple-root letters the fold has
\[
             x_i=\frac{\epsilon a_i}{(A-1)v_i}+O(\epsilon^2).
\]
Indeed differentiating the vertex expansion \(t^\lambda(1+\sum x_i+O(x^2))\) gives the kernel equations with invertible linearization. The vertex determinant is the distinguished critical factor and the third derivative is nonzero for general \(v\). Choose any compatible lift after a finite power change. The actual target \(y\) there has the form
\[
 y=C\epsilon^{-A}(a+\epsilon u+O(\epsilon^2)),\qquad
                u_i\equiv-\frac{a_i}{(A-1)v_i}
                                      \pmod{\mathbb C a},            \tag{1}
\]
where the congruence is a vector congruence. In particular \(v\cdot u=-A/(A-1)\). Normality here just means annihilating the tangent to the chosen local fold image. A vector field tangent to the algebraic branch is tangent on this smooth sheet by density, even if another sheet also meets it. At the displayed points the field is regular because the limiting direction is regular.

By homogeneity, tangency at order zero gives \(v\cdot X(a)=0\) for every general \(v\) in the indicated hyperplane. Thus \(X(a)=c a\) with \(c\ne0\). If \(d\ne2\) this is already impossible, since the retained invariant quadratic norm is nonzero at \(a\). This suffices for the highest-degree conclusion. We give the extra argument for arbitrary generators, including systems in which all retained invariants happen to vanish at \(a\).

By homogeneity \(dX_a\) preserves the radial line. Comparing the next coefficient in the tangency equation gives
\[
                v\cdot dX_a(u)+c=0,\qquad
    v\cdot M(u)=0,\qquad M=dX_a-\frac{A-1}{A}c\,{\rm Id}.
\]
On the quotient by the radial line \(M\) must vanish. Indeed (1) gives a rational identity with denominators \(v_i\) on the hyperplane \(v\cdot a=0\). Taking the residue at \(v_i=0\) forces \(M e_i\in\mathbb C e_i+\mathbb C a\). Those pole hyperplanes are distinct since the rank is at least three and all \(a_i>0\). The only relation among the classes of the \(e_i\) is spanned by \(a\), so the induced diagonal action is scalar. Since \(v\cdot u\ne0\), that scalar is zero.

For every retained \(p_j\), differentiate \(dp_j(X)=0\) at \(a\). Euler homogeneity gives
\[
        dp_j(a)\circ dX_a=-(j-1)c\,dp_j(a).
\]
The covector is nonzero and annihilates \(a\). This contradicts the just established quotient scalar \((A-1)c/A\). Thus every branch is horizontal. The proof uses the original map through its first two weight layers and nonconical vertex fold. It does not require knowing the number of complex folds above a general point.

## 3. Which columns must vary?

In E6 let \(L\) be a hyperplane with a contributing normal \(v\). Its setwise stabilizer fixes \(v\), because reversing it would force its product order to vanish. It is a proper parabolic Weyl group \(W_v\). The normalization of the image of \(L\) in the quotient is
\[
                             L/W_v .
\]
Indeed the map is finite, normal on this source and generically one-to-one since a general point of \(L\) avoids every distinct translate. The coordinate ring of this normalization is polynomial with generators of degrees at most eight. A parabolic subgroup acts in its reflection representation together with a trivial summand on \(L\), and proper parabolics have only A or D components of rank at most five.

If the orbit equation were independent of \(p_d\), its quotient hypersurface would be a graded cylinder in that coordinate. Its normalization would be the same cylinder over the normalization of the base, since normalization commutes with polynomial extension. In particular the derivation \(\partial/\partial p_d\) would extend to a nonzero homogeneous derivation of degree \(-d\) on the normalization. This is impossible for \(d>8\) by the generator degrees. This proves the two highest-degree cases and uses no census of possible escape walls. The stronger argument just cited gives the rest of the table. For an individual orbit the same proof works whenever \(d\) is greater than its particular parabolic generator bound.

For the other degrees \(d=2,5,6,8\), take a triangular change of coordinates adding a weight-twelve monomial involving \(p_d\) to \(p_{12}\) with an adjustable coefficient. Use respectively \(p_2^6,p_5^2p_2,p_6^2,p_8p_2^2\). Each orbit equation depends on \(p_{12}\), so a general shear makes it depend on \(p_d\) as well. Indeed differentiation at fixed new highest coordinate introduces an adjustable multiple of the nonzero derivative in the old highest coordinate. Avoid finitely many closed conditions for all contributing orbits. This proves the last generic-coordinate assertion.

## 4. Kostant sections, arithmetic and sources

Use [Kostant's section theorem](https://doi.org/10.2307/2373130), also treated by [Riche](https://arxiv.org/abs/1411.3112). In a principal triple take \(h=2\rho^\vee\). On the slice the action \(x\mapsto t\,\operatorname{Ad}(\rho^\vee(t)^{-1})x\), using the adjoint torus, fixes \(e\) and assigns weight \(d\) to \(p_d\). The section is an isomorphism to the quotient. Its differential at \(e\) identifies the weights of the linear slice parameters with the invariant degrees. The highest weight here belongs to the negative highest root vector, which centralizes \(f\) by root height. In the polynomial inverse isomorphism every smaller weight coordinate is independent of the largest generator, and the last is affine linear in it with nonzero constant slope. This proves the asserted line description. Regular semisimple targets identify the unmarked inverse set with the actual group inverses by equivariance, since every inverse centralizes its image.

For a split group over a number field choose rational generators and a general rational tuple of lower constants. Along the highest line the **arithmetic** group is the full generic arithmetic group times \(W\). Indeed the geometric subgroup already occurs, restrictions cannot enlarge the generic arithmetic action, and the only possible constant extension is still detected by conjugation on the rationally defined central translations by \(\mu_3\) when triples occur. Here rationally defined means the group scheme action, with its cyclotomic action on points. The marking field contributes no constants. Hilbert irreducibility in this one parameter gives infinitely many rational targets realizing the whole group with independent Weyl field. For E7 and E8 these are regular one-variable realizations of the geometric groups already over the rationals.

The invariant ring, principal slice, geometric specialization and Hilbert theorem are standard inputs. The horizontality arguments and application to these fixed inverse covers are project deductions. See the [separate internal review](INVARIANT_LINE_AUDIT.md). This is a statement over a general line parallel to the given axis in the quotient. We have made no claim about the very special line with all the other coordinates zero.

