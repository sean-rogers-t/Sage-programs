# Generic fibers on every fixed semisimple target direction in type A

Work with the adjoint generalized Cayley map of \(SL_N(\mathbb C)\). Fix any nonzero semisimple direction and let \(2Nh=t\,\mathrm{diag}(a_i)\) in ordered slots. Only \(t\) is assumed generic. Group equal nonzero values of the \(a_i\) into distinct values \(a_j\) of multiplicities \(m_j\). Let \(m_0\) be the multiplicity of zero, allowing \(m_0=0\). Thus \(m_0+\sum_{j\ne0}m_j=N\) and \(\sum_{j\ne0}m_ja_j=0\). The following integers use actual signed and unsigned relations among the specified complex numbers. No general position of these direction values is assumed.

**Full count.** Define
\[
 B(a)=\#\{(p_j)_{j\ne0}:\;0\le p_j\le m_j,\quad p_j\in\mathbb Z,\quad
                       \sum_{j\ne0}p_j a_j=0\}.
\]
For all \(t\) on a dense open of this line the entire fiber is a smooth disjoint union of semisimple conjugacy orbits. The number of \(Z_G(h)\)-classes is
\[
 \boxed{\,N\left[(m_0+1)\prod_{j\ne0}(m_j+1)-
                    \big(\lfloor m_0/2\rfloor+1\big)B(a)\right].\,} \tag{1}
\]
If \(m_0=0\) and the ray is generic in its multiplicity stratum, then \(B(a)=\gcd_j(m_j)+1\) and this recovers the earlier full-fiber count. A given relation involving distinct direction values can change the answer even when all multiplicities are one.

**Regular count and individual orbits.** An eigenspace of dimension greater than two excludes regular solutions. Otherwise let \(s\) be the number of one-dimensional eigenspaces, including the zero eigenspace if its dimension is one. Then the regular count is
\[
 \boxed{\,N\left[2^s-
  \#\{(\epsilon_j)_{m_j=1,\ a_j\ne0}:\;\epsilon_j=\pm1,\quad
                       \sum_{m_j=1,\ a_j\ne0}\epsilon_j a_j=0\}\right].\,} \tag{2}
\]
An empty sign set has one empty assignment with sum zero. The formula therefore gives zero when every block has size two.

More generally, prescribe the smaller multiplicity \(p_j\) of the two possible source eigenvalues in each nonempty block \(j\), including the zero target block. Here \(0\le p_j\le\lfloor m_j/2\rfloor\). Set \(k_j=m_j-2p_j\), \(q=\#\{j:k_j>0\}\), and \(J=\{j:k_j>0,\ a_j\ne0\}\). The number of actual classes with this profile is
\[
 N\left[2^q-\#\{(\epsilon_j)_{j\in J}:\ \epsilon_j=\pm1,\quad
                     \sum_{j\in J}\epsilon_j k_j a_j=0\}\right].       \tag{3}
\]
Each such class has dimension \(2\sum_j p_j(m_j-p_j)\). Choosing \(p_j=0\) on singletons and \(p_j=1\) on doubles gives (2). [Previous matrix and trace-character derivations](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md) · [All-orbit and scheme proof](SL_ADJOINT_COUNT_CHARACTERS.md)

## Proof on the actual direction

Let \(A=\operatorname{tr}g\), \(B=\operatorname{tr}g^{-1}\), and \(P=AB\). The matrix identity \(2N\theta(g)=Bg-Ag^{-1}\) forces block diagonality over this target. Both traces vanishing would give zero target. Exactly one trace vanishing makes either \(g\) or its inverse proportional to \(h\), impossible in the presence of a zero target slot. When all target values are nonzero the inverse-trace relation forces \(\sum_j m_j/(ta_j)=\pm1\), which excludes at most two scale values. Thus every actual solution has \(P\ne0\) for generic \(t\).

A block of \(Bg\) satisfies \(X^2-ta_jX-P=0\). At a generic scale its roots are distinct in every block of every solution. Indeed, use the substitution \(P=t^2u,\ y_j=t v_j\), where \(y_j\) is a signed difference between the two quadratic roots. For a profile as above the full trace equations become
\[
 v_j^2=a_j^2+4u\quad(k_j>0),\qquad 2tu=\sum_j k_j v_j .
\]
This trace condition is still necessary for matrices carrying Jordan blocks. For each of the finitely many \(u=-a_j^2/4\ne0\), finitely many \(v\) are possible and each determines at most one \(t\). For \(a_j=0\), coincidence would require the excluded value \(u=0\). Elsewhere the square-root cover is étale over the \(u\)-line, including for repeated squared direction values. The function \(\sum k_jv_j/(2u)\) on each component is either constant or has reduced generic fibers by separability. We therefore may exclude finitely many further scale values simultaneously over all profiles. This argument only needs the direction to be nonzero.

For a surviving profile the unscaled equations before removing \(P=0\) have total length \(2^q\). One can eliminate \(P\) by \(2P=\sum k_jy_j\); the \(q\) monic quadrics have pairwise coprime leading terms \(y_j^2\). If \(q=0\), the sole residual solution has \(P=0\) and must be deleted, in agreement with (3). For \(P\ne0\) the two source eigenvalues are \((ta_j\pm y_j)/2\) in the scaled matrix. A balanced pair needs no root ordering, since its two multiplicities agree. The previous matrix reconstruction then gives \(N\) different inverse traces \(B\) by \(B^N=\det X\). The trace identity \(\operatorname{tr}X^{-1}=1\) follows from the quadratic and \(\sum m_jta_j=0\), including zero slots. Each choice of \(B\) gives exactly one determinant-one conjugacy class at the chosen spectrum. Over a local base, the spectral projectors are idempotents since all the discriminants are units. On fixed ranks their varieties of decompositions are smooth. The remaining scalar equations have just been shown to be étale at this scale, so the actual scheme is a smooth disjoint union as claimed.

## Multiplicity at the excluded origin

For \(j\in J\), the square-root equations split at \(P=0\) as
\[
 y_j=\epsilon_j t a_j+2P/(\epsilon_j t a_j)+O(P^2).
\]
The constant part of the sum equation vanishes exactly for the sign assignments counted in (3). If no unbalanced zero block occurs, the remaining equation in \(P\) has linear coefficient \(2-2\sum_{j\in J}k_j/(\epsilon_jt a_j)\), generically nonzero. The boundary contributes length one per such assignment.

If \(m_0>0\) and \(k_0>0\), use \(y_0\) itself as local parameter, with \(P=y_0^2/4\). The sum equation has linear coefficient \(-k_0\) in \(y_0\), so once again each qualifying assignment contributes precisely length one. The two orientations assigned to a zero target block cannot be counted as two separate points at the boundary. This proves (3) for an arbitrary direction, including balanced and unbalanced zero eigenspaces.

Summing over profiles gives (1). The nominal \(2^q\) assignments per profile sum to \((m_0+1)\prod_{j\ne0}(m_j+1)\). For the nonzero blocks, choosing a profile and an orientation on every unbalanced block is equivalent to choosing arbitrary plus multiplicities \(0\le p'_j\le m_j\). The signed relation is \(2\sum p'_j a_j-\sum m_j a_j=0\), yielding exactly \(B(a)\) choices. The zero block has \(\lfloor m_0/2\rfloor+1\) profiles, each contributing the same boundary correction. The factor \(N\) counts the determinant lifts after deletion.

## Independent check using labeled slots and permutations

Label all slots and use the character equations or matrix quadratics at each slot. For a permutation of the slots preserving target values, write \(\ell_i\) for its cycle lengths. Its fixed equations are \(y_i^2=t^2 a_{j(i)}^2+4P\), \(2P=\sum_i\ell_i y_i\). Their full length is \(2^{\#\mathrm{cycles}}\) by the same pairwise coprime leading terms. We compute the deleted length by the determinant of multiplication by \(2P-\sum_i\ell_i y_i\) in the radical-coordinate algebra free over \(\mathbb C[P]\). It is the product over all signs; cycles belonging to the zero block supply terms \(\epsilon_i2\sqrt P\). A qualifying signed assignment on the nonzero cycles obeys \(\sum_i\ell_i\epsilon_i a_{j(i)}=0\). For each extension to the zero cycles the factor order at \(P=0\) is \(1/2\) if \(\sum_{i\,\mathrm{zero}}\ell_i\epsilon_i\ne0\), and one if that sum vanishes, by the same generic-scale linear coefficient. These fractional orders are valuations of factors of the norm; their sum is the integral deleted length. With no zero cycles the empty assignment is balanced, of order one.

Average over the independent permutations of the different blocks. Burnside gives \(\prod_j(m_j+1)\) for the unrestricted signs and \(B(a)\) for the qualifying assignments on the nonzero blocks. On the zero block there are \(m_0+1\) sign orbits, of which exactly one is balanced when \(m_0\) is even, and none when it is odd. The average zero-slot weight is \((m_0+1+\mathbf1_{2\mid m_0})/2=\lfloor m_0/2\rfloor+1\). The full fixed loci on \(P\ne0\) are generically reduced by the same one-variable separability argument applied with cycle weights \(\ell_i\); hence this is a Burnside count of geometric orbits as well. This independently gives (1). For the torus stratum with one zero singleton, trace zero on the other slots alone does not force an additional loss relative to the usual degree; extra signed relations among the nonzero coordinates are what matter.

## Scope and controls

At \(SL_4\) in the direction with nonzero slots \(a,-a\) and a zero plane, \(B(a)=2\), so the total is 32. The regular count is 8, whereas a generic direction of block type \((2,1,1)\) has 16 regular classes. At \(SL_4\) in a regular direction \((a,-a,b,-b)\) with \(ab(a^2-b^2)\ne0\) and generically chosen ratio, \(B(a)=4\), giving 48 classes in the torus, compared with degree 56 off the additional subset-sum loci. At the rational targets \((11,-11,0,0)\) and \((11,-11,17,-17)\) the [original character and torus equations](tools/check_sl_adjoint_orbit_counts.py) independently yield the counts \(8,32\) and \(48\). Formula (1) concerns a generic scale on each prescribed line; it does not assert simple spectra at the finitely many exceptional scale values. The zero target itself is excluded. [Collision theorem for target multiplicity refinements](SL_ADJOINT_COLLISION.md) · [Published construction](https://arxiv.org/abs/math/0109066) · [Related Kuramoto count](https://arxiv.org/abs/1705.06568)
