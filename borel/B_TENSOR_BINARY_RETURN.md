# A binary character test for every integral type B highest weight

Let \(G=\mathrm{Spin}_{2n+1}\), \(n\ge2\). Use an irreducible representation with nonzero **integral vector weight** \(\lambda_1\ge\cdots\ge\lambda_n\ge0\). Its effective torus is the vector torus. Write \(F=D\chi\) for the [explicit torus expression](https://arxiv.org/abs/1701.01538) of the [Springer–Cayley map](https://arxiv.org/abs/math/0109066), dropping a fixed linear normalization. Consider all inverse points above a general ordered target. Mark the two Spin lifts of each.

**Theorem.** Their total lift sign is trivial on ordered loops. After simultaneous Weyl quotient (equivalently over the Lie algebra), a long reflection still gives trivial total. The short reflection gives
\[
 (-1)^c,\qquad
 c=\#\{\epsilon\in\{1,-1\}^{n-1}:
                \chi(t,\epsilon_2,\ldots,\epsilon_n)
                     \text{ is constant in }t\}.
 \tag{1}
\]
Include an identically zero restriction. For any signed-permutation invariant Laurent character with dominant gradient the same assertion measures the lift from the vector torus. This version counts **all vector inverses**, even if another quotient is available.

For an irreducible there is the following test involving only \(n\)-row rational matrices. Put \(m=n-1\), \(k_i=\lambda_i+n-i+1/2\), and choose \(x_i=\pm2k_i\) congruent to \(1\bmod4\). For each \(r+s=m\) with **disjoint binary digits** in \(r,s\), form the matrix with rows
\[
          (1,x_i^2,\ldots,x_i^{2r-2}\ ;\
               x_i,x_i^3,\ldots,x_i^{2s-1}).
 \tag{2}
\]
Omit a list of length zero. Count the rank drops below \(m\), modulo two. This is \(c\bmod2\). In particular no inverse algebra or search for escaping places is needed.

There is also an all-weight bound. The sign is **always positive** in any rank \(n=m+1\) avoiding all the congruences
\[
       m\equiv -u\pmod {2^{H(u)}},\quad H(u)=\min_{j\ge u}(j+2+s_2(j))\qquad (u=1,2,\ldots),
 \tag{3}
\]
where \(s_2\) counts ones in binary. This covers at least seven eighths of ranks in lower natural density. The congruences are necessary conditions for an exception. The [negative-return theorem](B_TENSOR_NEGATIVE_RETURN.md) gives the first such rank, 16, and two infinite series. Formula (2) still decides every input in these congruences.

In particular where the [stable Schur argument](SIGNED_STABLE_SCHUR_MONODROMY.md) gives every permutation and all even lift choices, (2) completes the unmarked group using just the shifted labels. The sign theorem itself requires no large group hypothesis. These are project deductions.

## Proof of (1)

Inversion forces the vector product of all inverses to be constant by the [norm argument](GENERAL_ROTATION_FORMULA.md). This also proves the ordered assertion. Signed symmetry makes all entries the same sign. The Spin coordinate satisfies \(U^2=\prod t_i\). A swap preserves \(U\) and a single inversion sends \(U\) to \(U/t_i\), proving the reduction to the first entry.

Write \(b_H\) for the sum of positive orders at a wall as in the [absolute valuation formula](SIGNED_TRANSFER_AND_ESCAPE.md). Namely, take a primitive integer normal \(v_H\) and sum the coefficients of that vector among valuation vectors on its positive ray, with residue degrees. Either orientation gives the same answer by inversion. We use two descriptions of the parity.

**First.** The first entry of the constant product is \((-1)^{b_{h_1=0}}\), taking zero for an absent wall. For clarity take a generic transverse parameter \(h_1\) there. Places tending to an interior point are paired by the reflection except for fixed limits with first coordinate \(1\) or \(-1\). The latter contribute evenly. Indeed choose the tangential target purely imaginary with sufficiently large norm, still in the geometric general open. Inverse conjugation \(t\mapsto1/\bar t\) then preserves the equations on the wall (the character has real coefficients and is self-dual) and preserves lengths. A fixed point would be compact, excluded by boundedness. This argument can also be applied to the nearby branches using a purely imaginary normal parameter. The formulation for characters uses real coefficients throughout. For escape, the valuation vectors are axial by the residue theorem. Pair a positive cycle with its reflection. Its first-coordinate product has order \(l>0\) if the valuation is \(l e_1\). The two together give the limit of its ratio at opposite parameters, equal to \((-1)^l\). This proves the first description.

**Second.** Perturb on the cover \(z^q=t_1\) by adding \(a z\) to the potential with \(a\) general and \(q\) sufficiently large. If \(N\) was the vector degree, the new degree is
\[
                   qN+\sum_H b_H\,|(v_H)_1|.
 \tag{4}
\]
Here we use the small perturbation argument of the signed transfer proof in the **fixed** direction \(e_1\). A general parallel line meets every nontangent wall transversely at a general point, misses the parallel ones, and avoids the bad sets of codimension at least two. On the smooth complete inverse curves of \(F=h-\lambda e_1\), after adjoining \(z\), use the rational function \(q\lambda/z\). The zeros above zero give \(qN\). At each other finite parameter the zeros count precisely the poles of \(z\). Their total equals the pole order of \(t_1\) before adjoining, by divisor degree under finite pullback and division by \(q\). There are no zeros over infinity for sufficiently large \(q\). Indeed fix the general line over the generic tangential field first. There are finitely many orders over infinity on its original normalized curves. At each, \(\operatorname{ord}\lambda<0\) and the correction before scaling by ramification is \(-\operatorname{ord}(t_1)/q\). This works even if the line direction at infinity is special. General fibers of the displayed rational function are precisely the perturbed inverses and avoid all omitted points. This proves (4).

Modulo two only the coordinate wall survives. For any other normal with nonzero first entry, reversing *all* the remaining entries gives a distinct wall with the same summand. Compute the same degrees by the [Euler formula](SIGNED_STABLE_DEGREE_LIFTS.md), a project deduction from [Huh's Theorem 1](https://arxiv.org/abs/1207.0553) on general invariant forms on smooth very affine varieties. Gradient degree equals signed compactly supported Euler characteristic of a general level. Inversion of the remaining positions is an involution of both levels. Modulo two only its fixed locus counts, by additivity and the free double cover on its complement. For each binary choice the old restricted polynomial is invariant under \(t\mapsto1/t\). A nonconstant restriction of Laurent extremes \(\pm d\) gives \(2d\) points before and \(2qd\) after perturbation (\(q>1\)). A constant gives zero before and one after. Generic levels are simple in these univariate tests. Comparison with (4) proves (1).

This distinction matters. Vanishing of the highest angular coefficient at a binary point alone does not compute the parity. For example with four pinned positions, signed shifted entries \((-55,-27,41,49)\) in the pinned alternant and one minus sign, the leading determinant with exponents \(0,1,3,5\) vanishes. An added larger frequency \(57\) restores full column rank. The full restriction still varies.

## Reduction to (2)

With \(r\) minus and \(s\) plus signs among \(m\) positions the multiplicity is \(\binom mr\), odd exactly in the stated binary case by expanding \((1+X)^m\) modulo two. Use the type B Weyl alternant with unpinned row \(t^{k_i}-t^{-k_i}\). Taking the usual confluent limits at plus and minus pins gives respectively \(k_i^{2j+1}\) and \((-1)^{k_i-1/2} k_i^{2j}\), up to nonzero common row scalars. This follows immediately from the sine series at zero and pi by multilinearity and Vandermonde division. The denominator has exactly this limiting order by its root product for general \(t\). Rescale each frequency column by its sign and the rows by powers of two to get (2) transposed. Distinct unpinned frequencies are linearly independent, so rank drop is equivalent to identically zero restriction.

There is no other constant in a contributing sign pattern. Indeed the confluent denominator as a Laurent polynomial in the unpinned letter is, up to monomial and scalar,
\[
                     (1-t)^{2s+1}(1+t)^{2r}.
\]
**Every coefficient is nonzero** when \(\binom mr\) is odd. Substitute \(-t\), expand the \(2r\) chosen factors as \((1+t)-2t\), and divide coefficient \(j\) by \(\binom{2m+1}j\). The result is a 2-adic unit. The constant term in this expansion in powers of \(-2\) is one, and the coefficients
\[
 \binom{2r}l\binom{2m+1-l}{j-l}/\binom{2m+1}j
 =\binom jl\binom{2m+1-l}{2r-l}/\binom{2m+1}{2r}
\]
are 2-integral. Thus equality to a nonzero constant times this alternant requires all \(n\) positive frequencies of the trivial highest weight in the numerator. This forces that weight itself, excluded here.

## Uniform rank bound

Here is the 2-adic interpolation argument proving (3). A single parity list gives a Vandermonde and needs no test, so assume \(r,s>0\). Set \(y_i=(x_i^2-1)/8\in\mathbb Z_2\). These \(m+1\) points are distinct and \(x_i=(1+8y_i)^{1/2}\) for the binomial branch congruent to one modulo four. The column span therefore evaluates the converging series
\[
       y^i\quad(0\le i<r),\qquad
       y^i(1+8y)^{1/2}\quad(0\le i<s).
\]
Normalize this basis over \(\mathbb Q_2\) so its first \(m\) coefficients are the identity. The relevant minor on indices \(r,\ldots,m-1\) is invertible. Indeed factor \(8^k\binom{1/2}k\) from row \(k\) and \(8^{-i}\) from column \(i\). The entries remaining are
\[
   \frac{k^{\underline i}}{(3/2-k)^{\overline i}} .
\]
Clearing the common row denominator of rising length \(s-1\) gives a polynomial basis of degrees at most \(s-1\), independent by triangular evaluation at \(0,\ldots,s-1\). Hence any such determinant is a Vandermonde times the explicit row factors and a common constant.

For the normalized column with initial index \(j=m-1-b\ge r\), its coefficient at \(k=m+a-1\), \(a\ge2\), is a minor ratio replacing row \(j\) by row \(k\). Write \(d=a+b=k-j\) and \(v=v_2\). Its valuation is
\[
  2d-v\!\left(\prod_{\ell=-b}^{a-1}(m+\ell)\right)+v(L),\qquad
 L=\binom{s+a-1}d\binom{d-1}b .
 \tag{5}
\]
Indeed the rising row denominators all have valuation \(-(s-1)\), the binomial factor has valuation \(-k-v(k!)\), and the absolute Vandermonde ratio is \(L\).

We claim (5) is positive away from (3). Delete a term of maximal valuation \(h\) in the interval about \(m\). Every other valuation is at most that of its distance from the deleted term, so their sum is at most \(v((d-1)!)\). If (5) fails positivity then
\[
           h\ge 2d-v((d-1)!)=d+1+s_2(d-1).
\]
If the maximal term is \(m+u\) with \(u>0\), then \(u\le d-1\) and \(i+s_2(i)\) need **not** be monotone. The precise sufficient exclusion uses the slightly weaker exponent \(u+3\) for all \(u\ge1\), or the sharper
\[
        H(u)=\min_{j\ge u}\{j+2+s_2(j)\}.
\]
If the maximal term is \(m-i\), \(0\le i\le b\), the low \(h\) digits of \(s\) are a subset of those of \(i\) by disjointness. Thus the corresponding interval about \(s\) also contains a multiple of \(2^h\). Since
\[
          L=\frac{\prod_{\ell=-b}^{a-1}(s+\ell)}{d\,b!\,(a-1)!},
\]
(5) is then at least \(2d-v((d-1)!)-v(d!)>0\), a contradiction.

Consequently, outside (3), all coefficients past degree \(m\) in the normalized basis are even and tend to zero. Any proposed nonzero relation can be scaled so that its first \(m\) coefficients are integral with at least one unit. Its coefficient at degree \(m\) is unrestricted. The largest index of maximal absolute coefficient is at most \(m\). Such a series has at most \(m\) distinct zeros on \(\mathbb Z_2\). For a quick proof, division by \(y-t\) for an integral zero \(t\) gives coefficient \(i\) equal to the converging sum of coefficients from \(i+1\) onward weighted by successive powers of \(t\). Thus the largest maximal index drops by one. This contradicts the required \(m+1\) zeros.

Since \(H(u)\ge u+3\), the sum of densities excluded is at most \(1/8\). Up to a bound \(X\), only \(O(\log(X+2))\) progressions can contribute because \(2^{u+3}\le X+u\). The rounding error vanishes in density. This completes the uniform bound.

## Checks and limits

Run `sage -python tools/audit_binary_return.py`. The [independent script](tools/audit_binary_return.py) constructs the full characters for 40 restrictions, observes the stated highest-frequency cancellation directly in (2), checks 10,640 valuations in (5) by rational Taylor matrix inversion, and computes twelve vector products from inverse ideals over the rationals. The latter include both signs. The [spin square](B_SPIN_SQUARE_MONODROMY.md) has \(c=2^{n-1}-1\) in all ranks here, agreeing with its independent scalar inversion proof. It is reducible. The matrix criterion is exact for every irreducible. For an irreducible counterexample use the [rank 16 proof and infinite families](B_TENSOR_NEGATIVE_RETURN.md). An [independent exact calculation](tools/check_b16_character_return.py) uses Chebyshev columns of the full character and divides out the confluent denominator over the integers. The univariate degree is 25 at every pin count except nine minus signs, where the entire character vanishes. This independently gives \(\binom{15}9=5005\) constant restrictions and negative return. Thus the stronger all-positive extrapolation fails, even though (3) excludes every smaller rank. Inferring universality by checking just the leading angular determinant is invalid.
