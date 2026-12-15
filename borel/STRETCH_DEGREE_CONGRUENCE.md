# A congruence for the generic degree in all simple types

Use a simple simply connected complex group of rank \(r\), root lattice \(Q\), weight lattice \(P\), positive roots and Weyl vector \(\rho\). In this note take a nonzero dominant highest weight in the **root lattice**. Let \(d\) be the generic degree on the effective torus, i.e. the torus with character lattice \(Q\). The actual degree on the simply connected group is \([P:Q]d\), by the central isogeny and [Kostant–Michor, Corollary 3.3](https://arxiv.org/abs/math/0109066). This concerns the representation-induced map with its trace normalization. It gives no lower bound for the minimum degree across unrelated equivariant rational maps.

Let
\[
       o_i=|W\omega_i^\vee|,\qquad g=\gcd_i o_i,\qquad
       H=\sum_i (o_i/g)\,\omega_i^\vee ,
\]
using fundamental **coweights**. Then always \(g\mid d\).

Now write the highest weight in the form
\[
                        \lambda=m\eta-\rho,\qquad m>0,
\]
where \(\eta\) is strictly dominant integral. For the root system obtained by deleting node \(i\), let \(b_i\) be the least common multiple of exponents of the finite quotients of its root lattice by full-rank subsets of its roots. Use one for an empty system. Set
\[
                  L=\gcd\big(\{m\}\cup
                           \{o_i/g:\ b_i\nmid m\}\big).
\]
Then
\[
       \boxed{\displaystyle
          d/g\equiv (-1)^{r-1}\langle\lambda,H\rangle
                                               \pmod L .}       \tag{1}
\]
In particular \(L=m\) if every \(b_i\) divides \(m\). When \(H\) belongs to the coroot lattice the right side can be replaced by \((-1)^r\langle\rho,H\rangle\).

These are deductions from the [fixed resolution degree formula](STRETCH_QUASIPOLYNOMIAL.md) and the [uniform congruence argument](STRETCH_UNIFORM_CONGRUENCE.md). No nondegeneracy assumption is used. The factor \(g\) is taken out **before** reducing modulo \(L\), even when both have a common prime factor.

## Why the orbit factor can be removed

For the first claim, sum the pole contributions to \(d\), grouped by oriented source ray. One can use (8) of the fixed resolution formula, including \(m=1\). Equivalently use the negative scalar orders on the inverse of a general line there. A pole must have nonzero torus order, since the character is Laurent. The integer contributions match on Weyl translates. Indeed the orders and residue degrees are transported when changing from one general line to another. Alternatively compute on Weyl-equivariant boundary models by functorial resolution. The stabilizer of any oriented ray is parabolic contained in a maximal proper parabolic. Hence its orbit size is a multiple of \(g\). This proves the divisibility.

Now compute the pole sum for any one primitive ray. Each open boundary divisor in (8) contributes an integer multiple of \(C/m\), since its scalar integer \(k\) satisfies \(k\in\mathbb Z\). This integrality uses \(\lambda\in Q\). The lift count \(C\) is an alternating sum of counts requiring equality on root subsets \(J\) tied along the given ray. As in the uniform proof these counts are divisible by \(m^{r-\mathrm{rank}\,J}\). All contributions are therefore multiples of \(m\) unless the tied roots span a hyperplane. This requires a fundamental coweight direction up to Weyl action.

For \(v=-\omega_i^\vee\) with \(b_i\mid m\), choose the product models near identity from §2 of the uniform proof. Each surviving term modulo \(m\) requires all powered tied root values to be one. There is just one such angular point because those simple roots generate the whole angular lattice. An open polar divisor there comes from the toric axis, since angular divisors have zero torus order. The powered stratum must have the tied roots identically one. Indeed all additional root equalities are equations in the angular coordinates alone there, and their occurrence would impose further boundary. On this one-dimensional stratum only lifts with every tied root still one can give a pole. There are exactly \(m\) radial choices. Take the smooth root chamber fan. The open divisor is one point, with primitive powered order \(v\). Write \(h_i=\langle\lambda,\omega_i^\vee\rangle>0\). Its scalar order parameter is \(k=-h_i\), since the normalized residual and all string factors at the leading end are units. Thus the only surviving term is
\[
                              (-1)^{r-1}h_i \pmod m .
\]
The other orientation is covered using the opposite dominant coweight in this indexing by orbits. Multiply each orbit's contribution by its orbit size **divided by \(g\)**. For \(b_i\nmid m\) this multiplier vanishes modulo \(L\), which proves (1).

### E6

In Bourbaki order
\[
   (o_i)=(27,72,216,720,216,27),\quad g=9,\qquad
        (\langle\rho,\omega_i^\vee\rangle)=(8,11,15,21,15,8).
\]
Here \(H\) belongs to the coroot lattice since opposition fixes it, hence \(2H\) is in that lattice and the index is odd. Therefore
\[
      \boxed{\displaystyle
        d/9\equiv 2536\pmod{
             \begin{cases}m & m\text{ even},\\
                         \gcd(m,30)&m\text{ odd}.
             \end{cases}}}                                     \tag{2}
\]
For even \(m\) every \(b_i\mid m\) by the A and D calculation in the uniform proof. For odd \(m\) the only possible exception to the top-pole calculation is at the two D5 deletions. Beyond the tied identity there are just ten possible mixed angular points, given by a partition of the five vector indices into two and three, as in §4 of that proof. The pole sum over each of these points separately is integral, by the \(C/m\) formula. The ten sums match by Weyl symmetry on an equivariant model. Since \(o_i/g=3\), their aggregate is divisible by 30. This strengthens (1) to (2).

Consequently **for every E6 input with all shifted labels divisible by three**, the actual generic degree \(N\) has
\[
                       d=9\bmod27,\qquad N=27\bmod81 .
\]
Indeed take \(m=3\) in (2) and \(N=3d\). In particular the 3-adic valuation of the actual degree is exactly three, independently of which central total occurs in the [height classification](E6_HEIGHT_RULE.md).

### Type A

Write the group as \(\mathrm{SL}_n\). Then \(o_i=\binom ni\) and all \(b_i=1\), so (1) applies modulo every common stretch \(m\). For **odd** \(n\), opposition again gives \(H\) in the coroot lattice. Using \(\langle\rho,\omega_i^\vee\rangle=i(n-i)/2\) and summing binomial coefficients gives
\[
                      d/g\equiv \frac{n(n-1)2^{n-3}}{g}
                                                    \pmod m .
\]
In particular take \(n=p^a\) for any odd prime \(p\), and suppose all shifted labels are divisible by \(n\). The root-lattice condition is then automatic, since \(nP\subset Q\) and \(\rho\) is in \(Q\). We have \(g=p\). Indeed modulo \(p\) the binomial expansion of \((1+x)^{p^a}\) has only its endpoint terms. The coefficient at \(i=p^{a-1}\) is \(p\binom{p^a-1}{i-1}\) with second factor nonzero modulo \(p\), by dividing the same expansion by \(1+x\). Finally \(g\mid n\) by \(i=1\). Taking \(m=n\) gives the exact valuations
\[
               v_p(d)=a,\qquad v_p(\text{actual degree})=2a .
\]
This is a degree statement. No symmetric monodromy assumption for type A enters its proof.

## Separate degree checks

The [verifier](tools/check_stretch_degree_congruence.py) uses the [arrangement degree theorem](RHO_ESCAPE_AND_DEGREE.md) for pure stretches \(\lambda=(m-1)\rho\). It computes the **whole** angular complement Euler characteristics, independently of dropping any strata modulo \(m\). It checks odd type A through \(n=47\) at several stretches and E6 for every \(2\le m\le150\), including the two top-pole residues in the [joint shifted rule](E6_SHIFTED_HEIGHT_RULE.md). For example at \(2\rho\) in E6 the actual degree obtained is \(212299488\).

The arrangement excludes root values in \(\mu_m\setminus\{1\}\). For an A block partition the letters by equal \(m\)-th powers. Within a block the letters themselves must then agree. With \(j+1\) blocks, fixing one letter by projective scaling leaves Euler weight \((-1)^j j!\) for the distinct remaining powered letters, and \(m^j\) lifts. For D first use the vector cover. Separate powered letters equal to either sign, then partition the remaining powered letters up to inversion. In either sign block with at least two letters, equality and inverse-equality constraints force the original letters to be the same sign. A singleton instead has \(m\) choices. In a free block every index after the first freely chooses the equal or inverse orientation. At the \(j\)-th free block the new powered representative ranges over the one-torus omitting both signs and \(j-1\) earlier inverse pairs, of Euler weight \(-2j\), and has \(m\) lifts. Finally divide by two for the vector cover. The cross-check \(D_3=A_3\) is included.

~~~sh
python tools/check_stretch_degree_congruence.py
~~~
