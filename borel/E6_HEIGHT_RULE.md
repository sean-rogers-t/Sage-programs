# A 27-number decision for central rotation in E6

This is a short form of the [parity theorems](E6_PARITY_CHAMBERS.md), which arise from studying the inverse of the [explicit torus formula](https://arxiv.org/abs/1701.01538). All the inverse permutations in this note concern the **original**, trace-normalized Springer–Cayley map. This gives an arithmetic decision on a sublattice. The [general strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) covers weights outside it using a different, more expensive total test.

## Input and answer

Let the six ordinary Dynkin labels \(l_i>0\) in Bourbaki order satisfy
\[
                          l_i+1=0\bmod3\qquad(1\le i\le6).
\]
Then \(\lambda=\sum l_i\omega_i\) lies in the root lattice. The \(N\) actual inverse points over a general target come in \(p=N/3\) central triples. After choosing a cyclic origin in each, an allowed permutation consists of an arbitrary permutation of the triples and a rotation in each triple. We need decide only whether the rotations have to add to zero.

Compute the **27 integers**
\[
                h_\mu=(\lambda+\rho,\mu),\qquad
                \mu\in W\omega_1,\quad (\alpha,\alpha)=2 .
\]
Keep multiplicities. Count the even entries. There will be 27, 15 or 11. If all are even the rotations must add to zero. Otherwise perform the following test twice, first with the list as given, then with every entry negated. In each pass put \(a=\max h\), \(H=a-8\), for that signed list.

* **15 even.** Let \(d=a-\max\{h:h\text{ even}\}\). Return \(J=1\) if \(3d<2H\le4d\), and zero otherwise.
* **11 even, \(a\) odd.** Return \(J=1\).
* **11 even, \(a\) even.** Put \(d=a-\max\{h:h\text{ odd}\}\) and \(x=H/d\). Set \(z=-\tfrac14\sum_{h\ {\rm even}}h\) in the current signed list.
  * If \(a=z\), return zero for \(3/2<x\le17/10\) and one otherwise.
  * If \(a\ne z\), return two if
    \[
         x\in(2,3]\ \cup\ (9/2,11/2]\ \cup\ (17/2,10],
    \]
    and one otherwise.

Write the two answers as \(J_+\) and \(J_-\). Use both answers zero in the all-even case. Then

\[
 \boxed{\quad J_+=J_-\ \Longleftrightarrow\
       \text{the sum of the rotations must be zero}.\quad}
\]
If equal, the group is \((\mathbb Z/3)^{p-1}\rtimes S_p\). If different, it is the full wreath product \((\mathbb Z/3)^p\rtimes S_p\). This holds over each of the ordered torus target, its Weyl quotient and the Lie algebra. All comparisons are exact rational inequalities, including their endpoints.

For **any finite list** of distinct such weights use the vector with entries \(J_+-J_-\) reduced modulo three. Then **the vector of total rotations can be any scalar multiple of this one vector**, and these are the only constraints. All permutations of triples and all choices of shifts meeting the constraint occur. Use one common central generator across the list. Reversing that common generator does not change the answer. Thus the apparent extra freedom of full rotations in several different representations can be just **one common ternary choice**. The tests give the group law and relations. To get the degree \(N\) itself use the separate degree procedures in the strict theorem.

For example take shifted weight \(3(16\omega_1+\omega_3+\rho)\). The [odd-stretch example](E6_ODD_STRETCH.md) gives nonzero total, as the arithmetic test also shows. Its distinct dual has the opposite total. At twice this **shifted** weight all sums vanish. These examples always subtract \(\rho\) again to get ordinary labels.

## Computing the integers without a Weyl group program

Set \(b_1=0\) and let \(b_{i+1}-b_i\) run successively through \(l_j+1\) for \(j=1,3,4,5,6\). Define
\[
 c=l_2+1-b_1-b_2-b_3+\tfrac13\sum b_i,\quad
 y_i=c+b_i,\quad t=\tfrac13\sum y_i .
\]
Use the six numbers \(-y_i\), the fifteen numbers \(y_i+y_j-t\) for \(i<j\), and the six numbers \(t-y_i\).

Indeed in the cubic surface lattice take the formal vectors \(h,e_1,\ldots,e_6\) with intersection matrix \(\operatorname{diag}(1,-1,\ldots,-1)\). Work perpendicular to \(3h-\sum e_i\) with the negative intersection form. The five consecutive differences \(e_i-e_{i+1}\) are the chain nodes and \(h-e_1-e_2-e_3\) is node two, as their Gram matrix shows. The vector \(t h-\sum y_i e_i\) pairs correctly with all simple roots. Projecting the 27 classes
\[
               e_i,\qquad h-e_i-e_j,\qquad 2h-\sum_{j\ne i}e_j
\]
orthogonally gives one orbit. The chain reflections permute the indices and the remaining reflection preserves the list and connects all three families. The last family at \(i=1\) gives \(\omega_1\), and the first at \(i=6\) gives \(-\omega_6\). Pairing now gives precisely the listed integers. This realizes standard E6 root data by direct calculation.

## Why it works

Use \(m=3\), \(\eta=(\lambda+\rho)/3\) throughout the parity theorems, even when a greater stretch is possible. Multiplying their heights, pole heights and gaps by three gives the present integers. Changing \(\eta\) by \(2P\) preserves the parity of all 27 heights since \(3P\subset Q\). The 64 classes consist of zero, 36 root pairs and 27 distinct minuscule classes. In a root class exactly the fifteen minuscule weights perpendicular to that root have even height. In a minuscule class the even heights occur on the distinguished weight and its ten partners of pairing \(-2/3\). The sixteen odd heights occur on its spin orbit. The maximum of the original list occurs at \(\omega_1\), and that of the negated list at \(-\omega_6\). The sum of the ten partners equals minus five times the distinguished weight. Indeed this sum is fixed by its \(D_5\) stabilizer and the ratio follows by pairing. Thus the distinguished signed height is exactly \(z\). Unique maximality identifies its occurrence by \(a=z\). Equivalently for the first pass node 1 must be the only odd entry of \((l_i+1)/3\), and for the second pass use node 6. Substituting in the two parity theorems proves the individual decision.

The [one-orbit theorem](STRETCH_UNIFORM_CONGRUENCE.md) supplies the joint conclusion. Only the orbit of the first fundamental wall can contribute, and every member gives the same column. In the orientation convention of the parity theorem its count difference is \(J_--J_+\). Here we instead orient by the **positive** fundamental coweight, giving \(j=J_+-J_-\). This is the orientation used by the [arithmetic theorem](STRICT_ARITHMETIC_MONODROMY.md). Hence no test for dependence between different splitting fields needs to be run separately.

The short rule and the underlying geometric argument are project deductions. See the [review](STRICT_EXCEPTIONAL_REVIEW.md) for dependencies. The [independent implementation](tools/check_e6_height_rule.py) compares the integer rule with direct D5 frequency sorting. Run it with no arguments for the checks or with six **ordinary** labels for an individual decision. A failed divisibility condition means this shortcut does not apply.


For example run `python tools/check_e6_height_rule.py 50 2 5 2 2 2`. The answer is \(J_+=1,J_-=0\). See also the [exact conditional density](E6_ROTATION_DENSITY.md) and the [determinant specialization](PRESCRIBED_CUBIC_SPECIALIZATION.md).

