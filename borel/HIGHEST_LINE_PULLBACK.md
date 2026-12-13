# Rational reparametrizations of the highest Kostant line

**Update.** The [low-genus theorem](LOW_GENUS_INVERSE_THEOREM.md) removes every restriction on substitution degree and composition factors, and also treats elliptic substitutions. This shorter proof supplies its independent branch bounds.

## Main result

Use the [invariant-line theorem](INVARIANT_LINE_MONODROMY.md) in strict E6, E7 or E8, over complex constants. Fix any homogeneous basic invariants and **general** values for all except the one of highest degree \(h\). Write \(s=p_h\). Work with a finite list of distinct weights and the original maps. Include both the inverse permutations and the independent \(W\)-marking of the centralizer. Let \(m\) be the smallest number of packets in any entry, counting singleton packets individually.

Replace \(s\) by **any** nonconstant rational function \(R(z)\) of degree less than \(m\). The entire simultaneous group survives, with exactly the following possible exception.

* Only in E6, check whether the Kummer class of \(\Delta_{27}\) by itself belongs to the span of the individual total classes. In the [wall matrix](STRICT_ARITHMETIC_MONODROMY.md) this asks whether a row combination can give a nonzero entry at the minuscule orbit and zero at every other orbit.
* If so, write \(\Delta_{27}=a(s-b)\) on the line, with \(a\ne0\). If and only if \(R(z)-b\) is a cube in \(\mathbb C(z)\), impose the one additional condition that this total character vanish. This costs exactly index three. Everything else, including the full independent marking group, survives.

There is no generality restriction on the rational substitution after choosing the original general line. In particular **every quadratic substitution retains the whole group**, even with deliberate branch collisions. The same classification holds for arbitrary degree provided the Galois closure of \(\mathbb C(z)/\mathbb C(s)\) has none of the alternating groups on our respective packet sets as a composition factor. This covers all solvable substitutions and iterated compositions of substitutions of individual degrees less than \(m\).

Part of the conclusion is unrestricted. For **any** rational substitution the full Weyl group, the independent packet signs and their joint action with all ternary totals still obey exactly the rule above. The degree or composition hypothesis is used to retain the alternating groups and the independent internal shifts. The proof below assumes the [marking genus lemma](WEYL_LINE_GENUS.md) for the general result. The quadratic case has a shorter independent proof at the end.

## 1. Many separate odd branch values on the line

For a weight write \(\lambda=\sum a_i\alpha_i\), let \(q\) be its order modulo the root lattice and put \(A=\sum a_i\). The image in the quotient of its distinguished nonconical branch meets a general highest line in **at least \(qA\)** distinct points. The same holds for any moving basic degree other than two. For each entry these points can be taken disjoint from all other bad divisors in a fixed finite collection not containing its branch. In particular the packet sign there is odd for just that entry, with no Weyl or total ramification. Here \(qA\) is an integer, at least 78 in the three E types by the inverse Cartan row sums.

We prove the bound, taking the trace scalar out by homogeneity of the coordinates. Let \(b\) be an irreducible equation of the quotient branch and \(p=(p_j)\) the basic invariants. In a neighborhood of the regular point \(a\) the differential \(dp(a)\) is invertible. Substitute
\[
          p_j=\epsilon^{-Aj}\big(p_j(a)+\epsilon\, dp_j(a)u\big)
\]
into \(b\) and take its first nonzero coefficient as a polynomial \(b_0(u)\), clearing fractional orders. This is well defined since the substitution for fixed nonzero parameter is an affine isomorphism. The degree of \(b_0\) along
\[
                          L=dp(a)^{-1}e_d
\]
is at most the degree of \(b\) in the moving coordinate \(p_d\). For \(d\ne2\), \(L\) is nonradial since the quadratic norm has nonzero radial derivative.

The zero set of \(b_0\) contains the following **whole cylinder** in the original vector coordinates:
\[
 u=-X+w a,\qquad
 \prod_i X_i^{q a_i}=1,\qquad
              \sum_i a_i^2/X_i=0,\qquad w\in\mathbb C.               \tag{1}
\]
Indeed set the vertex letters \(x_i=t^{-\alpha_i}=\epsilon X_i+O(\epsilon^2)\). The last reciprocal equation in (1) is the vertex initial critical equation on units. Its nonzero differential gives an actual critical arc through each such leading vector, on the distinguished determinant factor. The monomial equation permits exactly the effective lift with \(t^\lambda\sim\epsilon^{-A}\), since \(M=Q+\mathbb Z\lambda\). The first two layers of the gradient now give
\[
             y=\epsilon^{-A}(a+\epsilon(-X+w a)+O(\epsilon^2))
\]
for some \(w\). Replacing the parameter by \(\epsilon(1+c\epsilon)\) changes \(w\) arbitrarily. Higher terms cannot affect the vanishing of \(b_0\) at this first displacement. Formally substitute \(u+O(\epsilon)\) into the polynomial expansion defining \(b_0\), using invertibility of the differential. This proves the inclusion.

The cylinder is closed and pure of codimension one. Substitute \(X=w a-u\). The product equation is monic up to constant in \(w\), so the elimination projection is finite and every \(X_i\) remains nonzero. In \(X\)-space the two equations meet transversely, since radial scaling preserves the reciprocal equation and changes the product with nonzero derivative. Adjoining \(w\) gives the claimed dimension. In particular the reduced hypersurface equation of this cylinder divides \(b_0\).

Intersect the cylinder with the **specific** line \(u=tL\). At \(t=0\) there is no solution. For \(t\ne0\) put \(w=t v\). The reciprocal equation is
\[
                 \sum_i\frac{a_i}{v-L_i/a_i}=0 .
\]
It has a finite nonempty set of solutions off the poles. After combining equal fractions there are at least two poles, no zero residues and nonzero sum of residues. The numerator has degree one less than the number of poles and no common factor with the denominator. Each solution gives \(qA\) distinct nonzero values of \(t\) by the product equation. The cylinder equation thus restricts to a **nonzero** polynomial with at least that many zeros. Even if an extra factor of \(b_0\) vanishes identically along this particular line, degree along a direction on the polynomial ring is additive on nonzero products. This proves the degree bound. Irreducibility and characteristic zero give distinct points on general coordinate lines. The assertion on other divisors follows by removing their codimension-two intersections from the parameter calculation.

## 2. Sizes of the cubic branch sets

For the E6 highest line an orbit product giving a potential ternary column has degree one in \(s\) for the minuscule orbit. Every other such product has degree at least eight. Here is an intrinsic proof.

Take an order-twelve Coxeter element \(c\) and a regular eigenvector \(x\) with eigenvalue a primitive twelfth root \(\zeta\). We use the classical Coxeter eigenvector theorem, see [Springer, *Regular elements of finite reflection groups*](https://mathweb.ucsd.edu/~nwallach/Springer-reg.pdf). By homogeneity the lower invariants vanish there. Scale \(x\) to have \(p_{12}(x)=1\), possible since the quotient is finite. Take a large radial variable \(T\) with \(s=T^{12}\). There is a marked point \(T x(T)\) over the line with
\[
         x(T)\longrightarrow x,\qquad
                   p_j(x(T))=u_j T^{-j}\quad (j<12)
\]
for the fixed general lower values \(u_j\), by étale inversion. Put \(L_j=dp(x)^{-1}e_j\). Then \(c L_j=\zeta^{1-j}L_j\), by equivariance and homogeneity. In the local expansion
\[
               x(T)=x+u_2 T^{-2}L_2+T^{-4}v_4
                            +u_5 T^{-5}L_5+O(T^{-6}),
\]
the vector \(v_4\) has eigenvalue \(\zeta^{1-4}\) by the same rule applied to the quadratic Taylor term.

A rational form annihilating \(x\) vanishes on the rational primitive-twelfth summand, since the four conjugate eigenvalues occur once. This follows by choosing an algebraic eigenline generator and taking conjugates. Its orthogonal complement is the two-dimensional real plane of the primitive-third summand. Consequently that form kills \(L_2,v_4\) as well. A nonzero rational form supported on the latter plane cannot annihilate \(L_5\), a generator of one of its two conjugate eigenlines. Since \(u_5\ne0\) generally, each of the \(m_0\) vanishing forms has order **exactly five** in \(x(T)\). An oriented orbit product of \(n\) linear factors on \(T x(T)\) therefore has degree
\[
                              (n-5m_0)/12                           \tag{2}
\]
in \(s\).

For a useful uniform estimate take the Weyl orbit of a unit normal with equal probabilities and let \(Z\) be its squared projection onto that real plane. Its second and fourth **vector** moments agree with those of the unit sphere. Indeed invariant polynomials of degree two and four are spanned by the respective powers of the norm, so Weyl averaging and orthogonal averaging coincide there. Hence \(E Z=2/6,\ E Z^2=2(2+2)/(6(6+2))=1/6\), for instance by integrating a standard Gaussian and dividing by the corresponding radial moments. Thus
\[
            m_0/n=\Pr(Z=1)\le
                 E[(Z-1/4)^2]/(1-1/4)^2=1/9.
\]
The degree is at least \(n/27\). For a fundamental direction the six orbit sizes are \(27,72,216,720,216,27\) by parabolic orders. The 72 direction has trivial central class. With at least two active labels the stabilizer has rank at most four, hence order at most 192 and \(n\ge270\). Thus a nonminuscule contributing orbit has degree at least eight. The minuscule assertion follows from its [cubic form](E6_DETERMINANT_COORDINATES.md). The [marking calculation](WEYL_LINE_GENUS.md) includes another root-data check of (2).

## 3. Rational intermediate fields of the sign, total and marking cover

Over \(K=\mathbb C(s)\), let \(L_0\) denote the Galois field recording just the packet signs, the total vector and the marking. Its group is
\[
                         C_2^l\times B^{\rm rot}\times W
\]
for \(l\) distinct entries. Consider a rational intermediate field, equivalently a coset action with genus-zero quotient. Projection of its fixing subgroup onto \(W\) must be surjective by the marking genus lemma. Otherwise it would contain a positive-genus marking subfield, impossible by Lüroth. Since the other factors are abelian, commutators now give \(1\times1\times[W,W]\) in the subgroup. Hence it is normal, and the intermediate field is abelian Galois, using only the signs, totals and Weyl sign.

A quadratic subfield would be ramified at all the separate odd points of at least one entry, or be the Weyl sign field alone. The latter is branched at the \(r\) simple reflection values on the general highest line. For the count, the reflection discriminant has weight \(r h\) and does not vanish at a regular Coxeter eigenvector, so its degree in \(p_h\) is \(r\). Its roots are simple by irreducibility. Since \(r\ge6\), Riemann–Hurwitz excludes genus zero in either case.

A nontrivial cubic subfield is the cube root of a product of the orbit equations, with exponents taken modulo three. Their roots on the line are simple and disjoint. If any nonminuscule factor occurs, at least eight points ramify, again impossible for a rational field. Thus the only possible nontrivial field is
\[
                              K(\sqrt[3]{s-b})
\]
and this occurs exactly when the minuscule character alone is available as in the statement. Indeed any elementary abelian ternary extension is generated by its cyclic subextensions. This accounts for **all** rational intermediate fields of \(L_0/K\).

For any rational substitution the intersection of \(L_0\) with \(\mathbb C(z)\) is rational by Lüroth. The group on restriction is the fixing subgroup of that intersection since \(L_0/K\) is Galois. This proves the unrestricted part.

## 4. Restoring every packet permutation and rotation

Let \(L\) be the full joint splitting field including the marking. Let \(H\) fix \(L\cap\mathbb C(z)\) in its Galois group. Under the degree hypothesis the action on cosets of \(H\) has fewer letters than each packet count. The independent pure alternating group on each packet set must act trivially by simplicity and order, since every packet count is at least five. Under the alternative composition hypothesis the same conclusion holds. The coset action is a quotient of the Galois closure group of the substitution. If the image of a pure alternating group were nontrivial, its composition type would occur. For precision, use the normal preimage of that alternating factor supported on its entry, with sum-zero shifts. Its abelian shift kernel has abelian image. A surviving simple nonabelian alternating subgroup cannot map into that image. The quotient by the shift image would therefore still contain that simple factor as the entire image of this normal preimage modulo shifts. This proves the composition claim. For iterated low-degree substitutions use the tower of normal closures. Each successive kernel embeds in a product of subgroups of symmetric groups of the individual smaller degrees. Filtering by the individual projections bounds the orders of all its simple factors.

Commutators of even permutations with arbitrary sum-zero shifts now put the whole sum-zero module in the coset kernel. For instance use a three-cycle carrying \(i\) to \(j\) and fixing a fourth coordinate \(k\), and commute with \(e_i-e_k\). Thus \(L\cap\mathbb C(z)\) is contained in \(L_0\), and Section 3 applies. This proves the theorem.

## 5. Spectral curves as an application

For any \(u\in\mathbb C,\ \mu\ne0\), take
\[
                         R(z)=u+z+\mu/z .
\]
This is exactly the highest-Casimir substitution used for spectral curves, for example in [Lerche and Warner, equations (2.1)–(2.6)](https://arxiv.org/abs/hep-th/9608183). It cannot turn the indicated linear factor into a cube. Thus **every such substitution preserves all the inverse permutations and the independent Weyl marking group**, once the original lower invariants are general.

For this application one can bypass the marking genus proof and the cubic degree estimate. A quadratic loss would have to come from a quadratic character of the full group. The abelianization is generated dually by packet signs, totals and Weyl sign, since differences of shifts are commutators. A quadratic character therefore uses only signs. Section 1 and the reflection count show it has at least six distinct branch points. A rational quadratic cover has only two. The intersection is trivial.

On a spectral sheet corresponding to a nonzero weight, the eigenvalue is obtained by evaluating that weight at the marked Lie target. Distinct weights of its orbit give distinct values generically on the general line, since the finitely many equality hyperplanes do not contain its general lifts. Their simultaneous splitting field is the marking field, since the orbit spans and the Weyl action is faithful. Consequently passing to **any one spectral sheet**, or even to the field of all these sheets, leaves the Springer–Cayley inverse group unchanged. In E6 this includes the classical 27-sheet spectral problem. The inverse sets for the maps being classified here still come from the specified strict weights. This makes no assertion that the classical spectral equations themselves are new.

The bounds, field comparison and application to these inverse problems are project deductions. The argument here left open the possibility of genus-zero intermediate covers retaining nonabelian packet information. The [degeneration proof](LOW_GENUS_INVERSE_THEOREM.md) excludes them.

