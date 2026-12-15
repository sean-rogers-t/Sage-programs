# Independent check of the prescribed cubic argument

I found no gap in [the prescribed cubic specialization theorem](PRESCRIBED_CUBIC_SPECIALIZATION.md) under its stated hypotheses. This is an internal review. It takes as inputs the [strict arithmetic theorem](STRICT_ARITHMETIC_MONODROMY.md), including its geometric dependencies, and the classical invariant, section and Hilbert results cited in the specialization theorem.

## A separate rationality check directly on the root datum

Use coordinates \(x_i\) on the split Cartan in the basis of simple coroots. Thus a weight with Dynkin coefficients \(u_i\) evaluates to \(\sum u_i x_i\). Generate the orbit of the first fundamental weight by the six simple reflections. At
\[
                         x=(0,5,12,15,-12,13)
\]
only the first fundamental weight among the 27 vanishes, also modulo 101. Write \(p_d\) for the moments as in the theorem. The Jacobian rows of \(p_d/d\), in degrees \(2,5,6,8,9,12\), reduce modulo 101 to
\[
 \begin{pmatrix}
 29&71&54&49&92&26\\
 11&13&84&43&44&39\\
 10&6&26&1&91&14\\
 30&66&8&13&46&87\\
 80&91&32&93&83&60\\
 53&14&23&80&77&51
 \end{pmatrix}.
\]
The determinant is 54. Its minor on the first five rows deleting column one is 52. At this point the gradient of the product \(\Delta\) is supported exactly in coordinate one, with entry the product of the other 26 values. Both Jacobian tests therefore pass over the rationals by integer determinants.

The six moments generate the invariant ring by algebraic independence and equality of graded dimensions. Since there is no invariant of degree three, \(\Delta\) has degree at most one in the degree-twelve generator. The second Jacobian test forces degree precisely one. Birational substitution of \(a z^3\) for \(\Delta\) consequently leaves a purely transcendental field over the given number field \(k\). This test point on the vanishing divisor of \(\Delta\) is used only for the polynomial identities.

~~~sh
python tools/check_prescribed_cubic_audit.py
~~~

## Field checks

Let \(K\) be the unmarked quotient field, \(L\) the simultaneous inverse splitting field and \(M\) the marking field. Use the theorem's \(k'=k(\mu_3)\), taking \(k'=k\) if the cube roots are present. The nonzero joint character \(j\) is essential. It gives both the common Kummer subfield over \(k'\) and surjectivity of the joint sum onto the one-dimensional permissible space. The exponent uses the positive coweight convention. Indeed \(\langle3\omega_1,\omega_1^\vee\rangle=4=1\bmod3\) and the signed order with that normal is \(J_+-J_-\).

1. The comparison with the marked group proves \(L\cap M=K\) by the degree of the compositum after extending to \(M\). It is important that this comparison holds also over algebraically closed constants. Otherwise a further common constant extension inside \(LM\) would still need to be excluded. Here the two comparisons together give exactly the constants \(k'\) in \(LM\).
2. Put \(\delta^3=\Delta,\ z^3=\Delta/a,\ F=K(z)\). One may choose \(\delta\) in \(L\) since the character is nontrivial and \(L\) contains \(k'\). The coordinate description proves both cubic polynomials irreducible over \(K\). Over \(LM\), \(\delta/z\) would be a constant cube root of \(a\) if \(z\) were in \(LM\). Thus for a noncube \(a\) the second polynomial remains irreducible there. A root suffices to test reducibility of a cubic. This proves disjointness even if \(F/K\) is nonnormal. The combined group over \(F\) is unchanged. If \(a\) is a cube, embed \(F\) in \(L\). In this case the index-three stabilizer of a specified root contains the full zero-total part. When required, a reversal survives since \(F\) misses the quadratic constants, and changing origins normalizes it as in the arithmetic theorem. In both cases the Weyl direct factor remains untouched.
3. Over algebraically closed constants the compositum group has lost exactly the order-three quotient. Comparing group sizes shows that the new constants over \(k'\) have degree three in the noncube case and one otherwise. Thus \(k_a=k'(\sqrt[3]{a})\), already exhibited by \(\delta/z\), is the entire constant field. The distinction between orientation-preserving and absolute Galois groups matters here. The character itself is defined over \(k'\).
4. After shrinking to the finite étale open, a connected specialization of the combined Galois cover realizes the whole group because its action is regular. On a further common open the permutations of inverse points and markings give the actual specialized problem. A chosen diagonalization differs from another by normalizer transport, so the unmarked inverse identifies with the actual Lie inverse. For a split group the induced Weyl action on the characters of the centralizing torus is faithful. Consequently the specialized marking field is exactly its splitting field.
5. For disjointness on repetition, take a Galois constant extension \(E/k\) containing \(k_a\) and all previously chosen fields. Regularity over \(k_a\) gives \([LMFE:EF]=[LMF:k_a F]\). Preserving the compositum degree and its projections under Hilbert specialization forces the new combined splitting field to meet \(E\) in exactly \(k_a\). The rational parameter open, split section and conjugation argument therefore also give density with this extra constraint.

These arguments need the variable \(z\). They do not prove preservation of the group after prescribing a particular numerical value of \(\Delta\). The rational chart belongs to the **unmarked** base. The method places no Hilbert-set claim on ordered Cartan points with that cube condition.

## Which cubic splitting fields can be prescribed?

There is a useful elementary consequence. If \(k'=k\), all cyclic cubic fields occur by Kummer theory. If \(k'\ne k\), every \(S_3\)-extension of \(k\) with quadratic subfield \(k'\) is of the required form. Indeed over \(k'\) it determines a one-dimensional Kummer space. The nonidentity element of \(\mathrm{Gal}(k'/k)\) acts trivially on that space, because it acts by inversion on both the cubic group and the roots of unity. Equivalently, if a cyclic generator multiplies a chosen radical by \(\zeta_3\), it also multiplies its conjugate under a reversal by \(\zeta_3\). Their quotient belongs to \(k'\). Thus a class generating that space has norm representing **twice** the class after pullback, still a generator. The norm is an admissible \(a\in k^\times\). In all these nontrivial cases the cubic splitting field in question occurs as the common total field for the entries with nonzero \(j_\lambda\).
