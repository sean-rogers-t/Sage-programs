# Audit of arithmetic specialization along a general Lie polynomial path

## Finding

The inclusive degree ranges in the [specialization theorem](GENERAL_LIE_LINE_SPECIALIZATION.md) follow as stated, conditional on the strict group and highest-line low-genus inputs. The strict inequality needed arithmetically holds even at the integer endpoints \(6m,9m,15m\). This audit checks the interpolation, ramification and arithmetic steps independently. See the [separate low-genus audit](LOW_GENUS_INVERSE_AUDIT.md) for the degeneration used on the highest line.

There are two lines playing different roles. One is the special affine line obtained by holding all the lower-degree invariants fixed in a Kostant slice. The other is a general affine line in the Lie algebra, extended to a general polynomial path of degree \(m\ge1\). Ramification increases under this comparison, including for the minuscule determinant radical. This removes the infinite family of possible cubic exceptions in the bounded-degree statement for the second family.

## 1. An alternative connectedness check by Bertini

Work over algebraically closed constants of characteristic zero. The simultaneous splitting torsor including marking on a good quotient open remains connected after pullback to the corresponding regular semisimple Lie open. Indeed the generic fiber of the adjoint quotient is geometrically integral. Alternatively restrict further to the known connected highest-line cover. Use the common global group \(\Gamma\) so all subgroup labels can be compared.

For polynomial paths take the product of the irreducible pulled-back torsor with the affine parameter line of coordinate \(s\). In linear Lie coordinates \(y_i\), successively impose
\[
                 y_i=P_i(s),\qquad \deg P_i\le m .
\]
At each step the base-point-free linear system with coordinates \(1,s,\ldots,s^m,y_i\) has image dimension at least two. In fact before this cut the previous graph equations leave \(s,y_i\) jointly free over a dense open. This holds also upstairs by finite étale surjectivity. Bertini irreducibility thus applies successively and the coefficient of \(y_i\) is generically nonzero. The final graph pulls the torsor back to a geometrically integral curve. One can make the choices successively over algebraic closures of the coefficient fields, then spread geometric integrality to a nonempty open of the joint coefficient space. This independently verifies the continuation argument in the main proof. It is important here that \(m\ge1\).

## 2. Ramification comparison for all subgroups

Fix \(H<\Gamma\) proper and \(n=[\Gamma:H]\). For an irreducible omitted quotient hypersurface with equation \(b\), let \(\iota\) be the index of a meridian on those cosets. A general finite line intersection contributes precisely this index when transverse to the single divisor, by the cycle interpretation of ramification on the completed smooth curve. The cover need not extend étale on the divisor. This index counts all ramification there, including missing inverse points at infinity in source coordinates.

On the highest-coordinate line the number of finite intersections is \(\deg_{p_h} b\), counting zero for vertical divisors. In Lie coordinates the pullback is irreducible even on the reflection discriminant. Connectedness preserves each factor up to scalar, and absence of nontrivial group characters makes each factor invariant. Thus any proper factorization, including a power, would descend to the polynomial invariant ring. Moreover the Kostant section makes the quotient smooth on a dense open of the pullback of this divisor. In particular one gets the **same** meridian index at general transverse points upstairs. Pullback to a marked Cartan instead could multiply the meridian by two and invalidate this step.

The polynomial degree \(d\) upstairs is the maximal weighted degree downstairs by algebraic independence of the homogeneous generators. Hence \(d\ge h\deg_{p_h} b\). The finite intersection count on a general polynomial path is \(md\) with all roots distinct. For fixed parameter, varying the coefficients of the constant and linear terms independently controls evaluation and first derivative. Thus loci of tangency or meeting a proper closed subset of the divisor have codimension at least two before letting the parameter vary. The top coefficient stays nonzero by genericity of the leading Lie vector. All required open conditions are finite in number for the fixed list. It follows that
\[
                    R_{\rm path}\ \ge\ mh R_{\rm high,fin}
\]
where \(R\) is the total degree of ramification, with no assumptions on inertia at infinity on the polynomial path.

For a highest-line quotient of genus \(g_0\ge1\), Riemann–Hurwitz gives
\[
          R_{\rm high,fin}\ge 2g_0-2+2n-(n-1)
                             \ge n+1.
\]
The sole possible proper genus-zero subfield is the cubic from \(\Delta_{27}\). Its equation on the Lie algebra uses the invariant determinant itself. Indeed its Kummer character is global by the product formula, and restriction to the highest line identifies the same subgroup because the full joint group survives there. The determinant is irreducible downstairs by transitivity on its 27 distinct weight factors, and hence upstairs as above. Its degree is 27. On the path its \(27m\) simple zeros each contribute two, so \(R_{\rm path}\ge54m>12m\cdot3\). This verifies **strictly**
\[
                  R_{\rm path}>m h n
\]
in every proper coset cover. The cruder estimate \(R_{\rm high,fin}\ge n-1\) would not justify the claimed endpoint.

## 3. The published inequality and the field bookkeeping

Use [Song and Tucker, *Arithmetic discriminants and morphisms of curves*, Proposition 2.3, pp. 1925–1926](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf#page=6). For a finite map \(f\) of smooth projective curves over a number field of degree \(n\) as a map, let \(g,g'\) be the two genera. For a positive integer \(\nu\), their displayed hypothesis (2.3.1) is
\[
                        g-1>(\nu+g'-1)n.
\]
Under it only finitely many points \(P\) of degree \(\nu\) have the same residue field as \(f(P)\). By Riemann–Hurwitz the hypothesis is \(R_f>2\nu n\). This direction follows directly from (2.3.1). One should not rely on the inequality direction in the following remark of the linked copy. The proof of the project statement only requires the strict version given here.

Fix once and for all a number field \(E\) containing the necessary cyclotomic constants and the original coefficient field \(k\). Take the polynomial path defined over \(k\) in the indicated good open. Geometric fullness and the arithmetic upper bound after these constants give precisely \(\Gamma\) over \(E\) with independent marking. Thus every coset curve under consideration over \(E\) is geometrically integral.

If an algebraic good parameter \(s_0\) yields a proper image over \(E(s_0)\), the image lies in some conjugate of a proper subgroup \(H\). The fixed coset gives an \(E(s_0)\)-rational point \(P\) on the coset curve lying over \(s_0\). Consequently
\[
                  E(P)=E(s_0),\qquad
    \nu=[E(P):E]\le [k(s_0):k]\le mh/2 .
\]
The inclusion of \(E(s_0)\) in \(E(P)\) is essential. Merely finding a point on the curve in some bounded extension of \(E(s_0)\) would not give the hypothesis of the arithmetic theorem. The strict ramification bound now gives finiteness, uniformly for all such \(s_0\), since there are finitely many subgroups and degrees to consider. This is stronger than separate finiteness over each bounded-degree number field.

Over \(k(s_0)\) we retain this geometric subgroup. If E6 triples occur, the only possible further quotient is detected by the actual action on the cube roots of unity. Thus reversal is restored precisely when those roots are absent from \(k(s_0)\). Fixing \(E\) first is necessary for the avoidance statement. For rational parameters, taking it to contain previous specialized splitting fields proves the inductive disjointness assertion by the usual Galois degree criterion. None of these uses makes the finite exceptional sets effective.

## 4. Smaller ranges by two independent arguments

The highest-line **group** theorem alone, with no classification of its low-genus subfields, gives \(R_{\rm high,fin}\ge n-1\). Hence \(R_{\rm path}\ge mh(n-1)\). For \(\nu<mh/4\) this is strictly larger than \(2\nu n\) for every \(n\ge2\), so Proposition 2.3 already gives a smaller unconditional-on-genus range.

There is also an argument for that smaller range using the Mordell–Lang theorem for abelian varieties over number fields. It illustrates what prevents small moving functions in this comparison.

* Every intermediate path cover \(C\) of degree \(n>1\) has
  \(g(C)\ge(mh/2-1)(n-1)\). If a nonconstant rational function \(f\) on \(C\) has degree less than \(mh/2\), take the field generated by \(s,f\). On its smooth model the two degrees \(n',d'\) give the upper bound \((n'-1)(d'-1)\) on genus by the arithmetic genus in \(\mathbb P^1\times\mathbb P^1\), since the pair is birational onto its image there. But this is itself an intermediate cover, and \(d'\le\deg f<mh/2\). Thus \(n'=1\). Every such function factors through \(s\).
* Infinitely many bad parameters would give, on a fixed coset cover, infinitely many \(E\)-rational effective divisors of the same degree \(\nu<mh/4\). Each is a single Galois orbit because it is formed from one \(P\) as above. Its base projections are distinct because \(E(P)=E(s_0)\). Such a divisor cannot move, even geometrically. A nonconstant function with poles under it would have to factor through \(s\), so its pole divisor would contain a full scheme fiber of degree \(n\ge2\), impossible under a reduced divisor with distinct base projections.
* Consequently their images under the Abel map to \(\operatorname{Pic}^\nu C\) are infinite. Use one rational class as origin. Faltings gives a positive-dimensional abelian translate carrying a dense subset of these images. On an open each class has a unique effective representative, reduced with distinct base projections. This follows from closedness of the effective locus, upper semicontinuity and properness of the Abel map applied to the bad divisors.
* General pairs in this open have disjoint base supports. A fixed base value cannot be obligatory on the translate, because each arithmetic divisor in the dense set has a single orbit of base projections. Containing that value would leave only finitely many possibilities. Now fix any representative and avoid its finitely many base values. The pair condition is open by properness of the support incidence.
* Choose four general classes on the translate with the first pair summing to the same class as the last pair. Every pair projection of the resulting family is dominant, since three classes are free and the last is forced on the same translate. Thus all four base supports can be pairwise disjoint. Their representatives give a nonzero principal relation and hence a function of degree at most \(2\nu<mh/2\). Its pole divisor again cannot contain a full scheme fiber, contradiction.

The two smaller-range arguments are independent of the stronger arithmetic use of the special cubic. They still use the full group along the original highest-coordinate family in comparing all coset covers.

## 5. Extension to independently moving functions on an arbitrary curve, with prescribed jets

The comparison works in a larger family. Take **any** smooth projective geometrically integral curve \(C/k\) over a number field. Fix an effective divisor \(D\) for allowed poles, of positive degree \(m\), and a disjoint effective divisor \(J\) for interpolation. Prescribe Lie-valued jets modulo \(J\) defined over \(k\). Suppose

* at least one map \(P^0\in L(D)\otimes\mathfrak g\) realizes the jets,
* the line bundle \(\mathcal O_C(D-J)\) is globally generated and its complete linear system is nonconstant.

Here \(L(D)\) means functions with poles bounded by \(D\), plus zero. For example the conditions are automatic for arbitrary jets when \(m-\deg J\ge2g(C)+1\), by Riemann–Roch. They hold on the projective line as soon as \(m-\deg J\ge1\).

Use a general \(k\)-rational choice in
\[
                     P^0+L(D-J)\otimes\mathfrak g .
\]
This allows all coordinates to vary independently. The geometric group on this curve is the full joint group including marking. If \(J_{\rm bad}\) retains the full prescribed multiplicities at those interpolation points whose constant term is outside the original good Lie open, put \(m_*=m-\deg J_{\rm bad}\). Then **all but finitely many** closed points \(x\in C\) of degree at most \(m_* h/2\) have the full anticipated arithmetic group over \(k(x)\), including the same extension and avoidance conventions as in the main theorem. One may count as bad just the interpolation points meeting a divisor with nontrivial inertia. The conclusion excludes the interpolation points themselves if necessary. Thus prescribing good targets, even with higher derivatives, does not change the sufficient range. On the affine parameter line with \(m\) as the degree and all poles allowed at infinity, this includes a general polynomial interpolation through arbitrary specified targets, with the stated reduction in the guaranteed range at bad points.

**Proof.** Remove the pole and interpolation supports and pull back the torsor on its good Lie open. In the graph argument of Section 1 replace each linear system by
\[
                       y_i-P_i^0,\quad L(D-J).
\]
It is base-point-free on this open. Ratios among the functions in the second summand vary nontrivially with the parameter on \(C\), while \(y_i\) remains free at the corresponding stage. Thus each system has image dimension at least two and Bertini again gives connectedness.

Fix an irreducible branch polynomial on the Lie algebra of degree \(d\). Its evaluation is a meromorphic function with pole divisor **exactly** \(dD\) for general coefficients, by nonvanishing of the leading homogeneous part on the freely varying leading pole vectors. Away from \(D,J\), first jets are freely variable off finitely many points, since the globally generated moving system is nonconstant and the characteristic is zero. At the exceptional points values are freely variable, so we can miss all branch polynomials there. Elsewhere transversality and avoidance of codimension-two sets follow by the previous incidence argument.

At a bad prescribed point of multiplicity \(e\), vanishing of the polynomial consumes **at most \(ed\)** of the zero count. Indeed with local parameter \(t\) one has \(P=P^0+t^e V\), with \(V(0)\) freely variable. The coefficient of \(t^{ed}\), as a polynomial in the free parameters, has leading homogeneous piece the degree-\(d\) part evaluated at \(V(0)\). Thus that coefficient is generically nonzero whatever the earlier cancellations. Good prescribed points consume no zeros. This leaves at least \(m_*d\) transverse intersections for each relevant divisor. All the genericity conditions are Zariski open and finite in number.

Consequently \(R>m_* h n\) in **every** proper coset cover, using the same comparison and the separate cubic degree. This inequality involves total relative ramification and is independent of the genus of \(C\). Proposition 2.3 for arbitrary target curve now gives exactly the degree range asserted, by the residue-field argument in Section 3.

One can also ensure infinitely many algebraic specializations in this range on the chosen curve. Pick a nonconstant \(k\)-function from the ratio of two sections of \(\mathcal O_C(D-J)\), of degree \(a\le m-\deg J\). Fibers over varying rational values give infinitely many points of degree at most \(a\). For a stronger disjointness conclusion, use Hilbert irreducibility for this auxiliary function to choose points of exact degree \(a\) whose residue fields are disjoint from any previously fixed finite extension \(E/k\) containing the required constants. For instance require preservation of the full degree in the tower obtained by adjoining \(E\) to the function field of \(C\), possible since \(C\) is geometrically integral. Remove the finite exceptions of the avoidance statement for this \(E\). Then the specialized splitting field taken over \(k'(x)\), including the marking and the forced constants \(k'\), is linearly disjoint from \(E\) over \(k'\). Indeed \(k'(x)\) first has unchanged degree after adjoining \(E\), and the entire group remains over \(E(x)\). This construction concerns algebraic points in the stated range. It does not require the source curve to have infinitely many rational points.

## 6. Small-index check for paths on the ordered Cartan

This verifies a separate step in the [ordered specialization argument](ORDERED_CARTAN_SPECIALIZATION.md). On a general line in the **ordered** Cartan use the full strict inverse group, with no independent marking factor there. The packet counts \(p_i\) all exceed nine. For example the node-four facet argument in [the low-genus audit, Section 3](LOW_GENUS_INVERSE_AUDIT.md) gives at least 21 in each type, already counting packets.

In any coset action of degree \(n<\min_i p_i\), all the pure alternating groups act trivially by simplicity and order. Their commutators with the independent sum-zero modules generate those modules too. Concretely use three-cycles fixing one of the coordinates of a difference and moving the other. Thus this entire action factors through packet signs and totals. Any nontrivial such coset field contains a quadratic sign subextension or a cubic total subextension.

For a sign combination involving some entry, the exclusive branch of that entry downstairs has at least 78 roots in the highest coordinate on a general line. Its Cartan pullback has total polynomial degree at least \(78h\) by weighted degree. This pullback can be reducible. However **each** irreducible component dominates the quotient branch by finiteness, and the generic point is off the reflection discriminant since the selected divisor is nonconical. Therefore the pullback is reduced and its general local meridian on each component still gives the same odd sign and no other entry's sign. On the general ordered line there are at least \(78h\) distinct simple branch values for this quadratic extension.

For a cubic combination the Kummer product involves at least one orbit of distinct linear hyperplanes with nonzero reduced exponent. Such an orbit has at least 27 members by the E6 parabolic counts. The general ordered line meets all separately, giving at least 27 distinct ramified values. Thus either subextension has genus greater than one, as does the original coset field. The same counts on general degree-\(m\) polynomial paths gain a factor \(m\) by the ordinary transverse intersection test.

This check deliberately uses divisors distinct from the reflection discriminant. Pullback along the ordered marking map would not preserve all meridian indices at the discriminant itself.

