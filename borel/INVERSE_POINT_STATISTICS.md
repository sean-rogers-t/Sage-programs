# How often does the Springer equation have a solution?

For the [strict exceptional theorem](STRICT_EXCEPTIONAL_MONODROMY.md), monodromy gives a numerical prediction with an exact limiting law. Work with the original representation maps, any fixed finite list of distinct strictly dominant weights of **one** type E6, E7 or E8, with the group split and simply connected. Count distinct **actual** inverse points. The formulas below are deductions from the group calculation and standard Chebotarev theorems. They do not require computing the full Galois closure numerically.

## Two interpretations

1. **Fix a target and vary the prime.** Take a rational target over a number field, in the common good open, with the full predicted arithmetic action. The [specialization theorems](INVERSE_SPECIALIZATION_GUIDE.md) supply these on entire general lines apart from finitely many parameters. Count solutions after reduction in the residue field of each prime of good reduction. The probabilities are prime densities, conditional on the indicated action on the third roots of unity when triples occur. Only use a condition that occurs in the constant field action.
2. **Fix the field and vary the target.** Reduce the split equations over the rationals, omitting finitely many characteristics depending on the data. Over \(\mathbb F_q\) choose a target uniformly in the ordered Cartan or in the Lie algebra. The formulas give probabilities up to \(O(q^{-1/2})\) for a fixed list. Work on the good open for the full count distribution and its moments. Discarding its complement costs \(O(q^{-1})\) in probabilities of events, including the fraction of the whole target in the image. Special fibers need separate treatment for unbounded moments. One can equally vary the parameter on a fixed rational line known to have the full geometric group and the same forced constants.

The reason is that a rational inverse is exactly a fixed point of arithmetic Frobenius on a good fiber. For the first interpretation apply [the Chebotarev density theorem](https://math.mit.edu/classes/18.785/2018fa/LectureNotes28.pdf) to the one simultaneous specialization field. Remove finitely many primes so the finite étale inverse set and all identifications spread out. For the second, spread the simultaneous permutation torsor and all associated finite sets over an open of the integers, shrinking the good target open if needed. The original morphisms on this open are the finite étale covers in question after spreading the actual inverse-scheme identifications. Over the forced constants the appropriate connected component stays geometrically integral outside finitely many primes by openness after shrinking. Group actions, torsor identities and the permutation of components by constants all spread as well. The geometric group therefore stays full. The arithmetic Frobenius coset is determined by its action on the forced constants. Apply the finite-field Chebotarev estimate, e.g. [Entin, Theorem 3](https://arxiv.org/abs/1805.05454), to the connected arithmetic torsor for that field (choose a component if constants have split). Its complexity is bounded for fixed data, also when passing to finite residue field extensions. This gives a uniform element in the indicated coset up to the stated error on conjugacy-invariant events. The same interpretation works for the simultaneous quotient. In the Lie and unmarked settings with independent full marking we can also condition on a Weyl conjugacy class without changing the limiting inverse law.

## The exact probability polynomial

Let \(X_i\) count rational inverse points for entry \(i\). Write \(p_i\) for its number of packets, and \(a_i=1,2,3\) for positions per packet. These are respectively singletons (E8 and faithful E6), pairs (E7) and central triples (other E6). Define
\[
              D_p(u)=\sum_{j=0}^p\frac{u^j}{j!}.
\]
We compute the joint probability generating polynomial of the uniform group element in the designated coset. Thus the coefficient of \(\prod z_i^{b_i}\) is the probability of the tuple of counts \((b_i)\) in that law.

**When triple orientation is preserved** (in particular if \(q=1\bmod 3\)), draw a uniform vector \(c\) from the exact space of allowed triple sums. For pairs put \(c_i=0\). Given this vector the count polynomials multiply independently. Use the following factor for each entry and then average the product over \(c\).
\[
\begin{array}{ll}
 a_i=1:&D_{p_i}(z_i-1),\\
 a_i>1:&D_{p_i}(u_i)+
      \big(a_i{\bf1}_{c_i=0}-1\big)\dfrac{u_i^{p_i}}{p_i!},
              \qquad u_i=(z_i^{a_i}-1)/a_i .
\end{array}                                                        \tag{1}
\]

**When triple orientation is reversed** (\(q=-1\bmod3\) in E6), use just \(D_{p_i}(z_i-1)\) for *every* E6 entry, independently. A stable triple then has exactly one rational member, since \(x\mapsto b-x\) on \(\mathbb F_3\) always fixes exactly one position.

The conditional vector here is an auxiliary draw in the uniform permutation model. A Frobenius conjugacy class need not specify it in chosen coordinates. Conjugation may negate a preserving total or change the total of a reversing element by changing origins. The final count events and the zero tests on preserving totals are conjugacy invariant.

**Proof of (1).** In the orientation-preserving case a packet contributes \(a_i\) points precisely if its packet is fixed and its shift is zero. Given \(c\), take a uniform permutation and uniform shifts with that sum. For any prescribed \(j\) packets the first condition has probability \((p-j)!/p!\). If \(j<p\), the second has probability \(a^{-j}\) independently of the first, since there is still a free coordinate to compensate. If \(j=p\), replace that probability by \(a^{1-p}{\bf1}_{c=0}\). Expanding the product of the factors \(1+(z^a-1){\bf1}_{\rm contributing}\) gives (1). For singletons just count the fixed letters. This proof keeps the final term even when the packet count is divisible by the shift prime.

## Reading the result

* **Image fraction.** Substitute zero in an individual polynomial for the miss probability, then subtract from one. For a singleton entry the hit fraction differs from \(1-e^{-1}\) by at most \(1/(p+1)!\). For pairs or oriented triples it differs from \(1-e^{-1/a}\) by at most
  \[
                    \frac{1}{a^{p+1}(p+1)!}
                   +\frac{a-1}{a^p p!}.
  \]
  Thus the respective fractions are extremely close to **63.2%, 39.3%, 28.3%** in the limiting law. Reversing triple orientation restores the **63.2%** behavior, even though there are three times as many geometric inverse points as packets. These estimates concern the main term. They do not bound the finite-field error by a factorial.
* **Mean and shape.** Every individual mean is one. For arbitrarily large packet counts the law approaches \(a\) times a Poisson variable of mean \(1/a\) in the oriented case, and a Poisson variable of mean one in the reversed case. This follows from (1), taking the large-field limit for fixed representations first. No uniform estimate in varying rank, degree or highest weight is used.
* **Independence has an exact test.** Conditional on preserved orientation, discard entries whose total coordinate is identically zero, as well as singletons. Regard the remaining triple coordinates \(c_i\) as nonzero linear forms on the total space. The counts are mutually independent in the limiting law **if and only if these forms are linearly independent**. The same test works just for the events of lying in the respective images. Hence dependence can be real even though it only affects extremely small terms.

For the last assertion the forward construction of independence is immediate. Conversely take a minimal dependent set \(J\). Write \(\psi_i=3{\bf1}_{c_i=0}-1\). Its mean is zero. With a primitive cube root \(\zeta\), \(\psi_i=\zeta^{c_i}+\zeta^{-c_i}\). Character orthogonality gives
\[
         \mathbb E\prod_{i\in J}\psi_i
         =\#\{(e_i)\in\{1,-1\}^J:\ \sum e_i c_i=0
                          \text{ as a linear form}\}=2.
\]
Indeed a minimal dependence has a one-dimensional relation space and no zero coefficient. In the average product in (1) all proper nonempty correction terms vanish by independence, leaving a nonzero difference from the product of marginals. It is still nonzero at all \(z_i=0\). For two entries with a common nonzero character up to sign, the exact covariance of their miss indicators is consequently
\[
                   \frac{2(-1)^{p_1+p_2}}
                        {3^{p_1+p_2}p_1!p_2!}.
\]
These are conditional statements. Averaging over both orientation cosets can itself introduce dependence because the same orientation acts on all triples.

## Conditioning on the E6 determinant

On the [shifted three-sublattice](E6_HEIGHT_RULE.md), whenever a nonzero coordinate occurs, the whole vector is \(c_i=j_i b\). Over a field with the third roots of unity, \(b\) is the Frobenius exponent on a cube root of \(\Delta_{27}\). Thus for \(j_i\ne0\) the top correction in (1) uses the factor two exactly for a nonzero cube determinant, and minus one otherwise, on the good open. Within the preserving coset, removing determinant zero, conditioning on this cube test makes the counts independent within this sublattice in the limiting distribution. In either Chebotarev interpretation, first count jointly with the Kummer character and then condition. When orientation reverses, the shifts have no effect on the count.

These calculations address the existence and number of rational inverses after reduction. They say nothing directly about lifting any such point to the original number field. A factorization pattern over larger residue extensions can also be read from the same permutations. On a packet cycle of length \(j\), iterate its affine shifts around the cycle to obtain one affine map on the \(a\) positions. Each cycle of length \(d\) of that return map gives one orbit of length \(jd\) on actual points. This follows by returning to the first packet every \(j\) steps.


The [independent count check](tools/check_inverse_point_statistics.py) enumerates actual permutations of small model packet systems for all shift totals, tests a ternary dependence invisible to pairwise tests, and compares a split rank-one equation directly over eight prime fields. The small groups test the probability identity only. The rank-one example illustrates why finite-field errors must be allowed. Neither test substitutes for geometric monodromy or Chebotarev.


## Can all the inverses form just one Frobenius orbit?

This is irreducibility of the entire finite étale inverse algebra over the residue field. An affirmative case forces a full cycle on packets, with probability \(1/p\). It also requires a transitive return permutation on the positions of one packet. The following probabilities are exact in the same group law. In an impossible case the exclusion is literal on every good fiber whose Frobenius lies in that group.

| Entry | Probability of one orbit |
|---|---:|
| Singletons | \(1/p\) |
| E7 pairs | \(0\) |
| E6 triples, preserved orientation, conditional on total \(c\) | \({\bf1}_{c\ne0}/p\) |
| E6 triples, reversed orientation, \(p\) odd | \(0\) |
| E6 triples, reversed orientation, \(p\) even | \(2/(3p)\) |

For pairs and oriented triples the return along the full cycle translates by the total, zero for pairs. In particular an oriented triple entry with full rotation freedom gives probability \(2/(3p)\) after averaging. Under reversal an odd-length cycle returns by a reflection, hence cannot be transitive on three positions. For even length its return translates by an alternating sum of shifts. This sum is uniform even conditional on a prescribed ordinary total, because the two linear functionals on the shifts are independent over \(\mathbb F_3\). The same argument applies to joint lists in coordinates where the common reversing involution is pure. Multiply the conditional factors and average over the shared total vector. Thus simultaneous irreducibility for a list of oriented triples is possible exactly when the total space contains a vector nonzero in every indicated position. Merely knowing the individual projections need not decide such a linear test.

There is an analogous recipe for every factorization type. Conditional on the vector of ordinary totals, choose independent uniform packet permutations. For a fixed permutation, take one ordinary sum \(b_j\) per packet cycle, uniformly among vectors adding up to the prescribed entry total. This is the pushforward of uniform shifts by a surjective linear sum in each cycle. For oriented packets the return is translation by \(b_j\). Under reversal the odd cycles return by reflections, all with the same cycle type, and the even cycles return by independent uniform translations, also independent of the \(b_j\). Combining these rules with the cycle-length multiplication above gives the degrees of all residue field factors. This concerns Frobenius over finite fields. Over the original number field a transitive Galois action need not contain any transitive single element, as the paired case demonstrates.


### E6 parity directly from the labels

In the reversal test for an E6 triple entry there is a particularly short answer. With ordinary Bourbaki labels \(l_i\),
\[
                            p\equiv l_3+l_5\pmod 2.
\]
Thus the last two rows are distinguished by whether these labels have opposite or equal parity. Both occur even with strict labels and central kernel, for instance \(\rho+3\omega_3\) and \(\rho\).

Here is a direct independent proof. On the root torus the effective degree \(p\) equals the signed compactly supported Euler characteristic of the complement of a general level of the character, by the [scalar formula](SCALAR_PROJECTION_THEOREM.md). Use the subgroup of even sign changes in the D5 obtained by deleting node one. This is a two-group. Modulo two only its fixed locus contributes to Euler characteristic, by stratifying by stabilizer or applying the involution rule successively.

The differences of its actions on \(Q\) generate the entire D5 root lattice. They lie in it since the Weyl subgroup uses only those roots. Conversely the projection of the omitted simple root onto D5 is a negative spin weight (its only neighboring node is the short arm ending at node three). In signed vector coordinates a two-sign change gives the pair sum for that pair, after fixing signs once. These pair sums generate the even-sum lattice, since differences give all coordinate differences. Thus the fixed torus is a **single** one-dimensional torus parametrized by \(\omega_1^\vee\).

The highest and lowest exponents of the character there are \(h_1\) and \(-h_6\), with \(h_i=\langle\lambda,\omega_i^\vee\rangle\), by opposition. Neither coefficient can cancel, by positivity. A general level has \(h_1+h_6\) simple points on this torus, which has Euler characteristic zero. Hence
\[
              p\equiv h_1+h_6
              =2l_1+2l_2+3l_3+4l_4+3l_5+2l_6\pmod2
\]
by the inverse Cartan matrix. One can also sum the [fixed pole formula](FIXED_DEGREE_RESIDUES.md) mod two. Only the two end orbits have odd size (the joint stabilizer has index 270), and the same fixed torus argument gives the separate pole heights.

For a faithful E6 entry the same parity formula holds for its singleton count. On the weight lattice the difference lattice is still exactly the D5 root lattice. The map \(3\omega_1^\vee:P\to\mathbb Z\) is onto by its values on roots and \(\omega_1\), with that lattice as kernel (the quotient \(P/Q\) is detected by the map modulo three). Thus the fixed torus is connected there too. Its width is three times the displayed sum, with unchanged parity.

