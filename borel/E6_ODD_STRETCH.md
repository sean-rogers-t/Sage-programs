# Odd stretches can have full E6 central monodromy

Use the original Springer–Cayley map for the irreducible representation of a simple simply connected E6, over \(\mathbb C\). Number the nodes as in Bourbaki, normalize root lengths squared to two, and identify coweights with weights. The fixed invertible identification between the gradient of the character and the Springer map on a torus plays no role in an individual monodromy group.

## Theorem

For **every odd** \(m\) divisible by three, let \(q\ge1\) be **any odd integer**. Put
\[
 \nu=(q-1)\omega_1+\omega_3,\qquad
 \lambda=m(\nu+\rho)-\rho,\qquad
 H=\frac{4q+25-24/m}{3}.
\]
The weight \(\lambda\) is strictly dominant and belongs to the root lattice. For an oriented primitive coweight \(v\), let \(E_\lambda(v)\) be the oriented horizontal order on the effective root torus, in the convention of the [uniform stretch congruence](STRETCH_UNIFORM_CONGRUENCE.md). Then
\[
 \boxed{\quad
 E_\lambda(-\omega_1)-E_\lambda(+\omega_1)
 \equiv
 \begin{cases}
    -4,&3q/2 < H\le 2q,\\
     0,&\text{otherwise}
 \end{cases}
 \quad\bmod 3 .\quad}                                      \tag{1}
\]
In particular take **\(q=17\)**. The first case holds for every allowed \(m\). The monodromy on the actual inverse points is then the **full wreath product**
\[
                           (\mathbb Z/3)^d\rtimes S_d
\]
where \(d\) is the generic degree on effective points. This applies over the ordered Cartan, Weyl quotient, and Lie algebra bases. The same full group holds for every input in the first line of (1). Indeed by the [meridian rule](GENERAL_ROTATION_FORMULA.md), (1) then gives a nonzero total on the meridian perpendicular to \(\omega_1\). The [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) supplies all rotations of total zero and the symmetric permutations. In the **second line** the only rotations are those of total zero and the group is
\[
                   \ker((\mathbb Z/3)^d\xrightarrow{\sum}\mathbb Z/3)
                                       \rtimes S_d .
\]
For that last inference we use the [one-orbit theorem, §4](STRETCH_UNIFORM_CONGRUENCE.md), which rules out every other orbit of hyperplanes when \(3\mid m\). Therefore (1) gives a complete choice of the two groups throughout this two-parameter family. Their degrees can be computed separately by the fixed resolution formula.

For comparison, if \(6\mid m\), the uniform congruence gives **zero total** for every seed. Thus in E6 that hypothesis cannot be weakened to \(3\mid m\), even for unbounded \(m\) along a single fixed seed. The depth at which the normalized face character starts to move matters.

These are project deductions. Published inputs include the Weyl character formula, its classical spin specialization and characteristic-zero toric resolution. The geometry below uses the [fixed torus comparison](FIXED_EULER_ROTATIONS.md), the [fixed resolution formula](STRETCH_QUASIPOLYNOMIAL.md), including the [all-level rule](STRETCH_ALL_LEVELS.md), and the [uniform congruence proof](STRETCH_UNIFORM_CONGRUENCE.md), with their indicated sources.

## 1. A single point controls the difference

Compare \(\lambda\) and its dual at \(v=-\omega_1\). Duality reverses all order directions, so this computes (1). Deleting node 1 leaves \(D_5\). Use the ordinary roots \(\pm e_i\pm e_j\) there, with 6 the vector node, 5 the adjoint node, and 2 and 3 the two spin nodes. The \(3\)-cycle of the first three vector indices fixes \(v\) and the invariant integral character \(3\omega_1\) pairs to \(-4\) with \(v\). Its fixed torus is connected since the cycle is a product of the adjacent simple reflections 6 and 5, as in the fixed torus comparison. Thus modulo three both oriented orders may be computed on this **rank-four** fixed torus. The gradients there are dominant by positivity and spanning of the restricted character supports.

Use the powered coordinates \(X=x^m\) there. Write \(T=X^{-\alpha_1}\) for the radial letter tending to zero. The remaining character lattice is the projection of the \(D_5\) root lattice identifying the first three vector letters. In additive coordinates \(y,r,s\) this is
\[
       \Lambda=\{(a,b,c)\in\mathbb Z^3:a+b+c\ \text{even}\}.
\]
We also use \(y,r,s\) as multiplicative vector letters, up to simultaneous negation. They stand for \((y,y,y,r,s)\) on the five-vector torus. The full rank-four lattice splits using the radial letter. The nonzero projections of positive tied roots are, up to signs,
\[
             2y,\quad y\pm r,\quad y\pm s,\quad r\pm s.
                                                               \tag{2}
\]
Their multiplicities are respectively three, three for each root in the middle two pairs, and one for each root in the last pair. Identically trivial root restrictions just give constant \(m\) in the Weyl string factors.

Here are the details localizing the comparison. Apply Sections 1–3 of the uniform congruence proof to the restricted Weyl product, with the fan on which the signs of all projected roots are constant on open cones. We only need terms giving the ray \(v\).

* In a boundary term with incident powered orders spanning dimension \(l=1,2\), at least \(4-l\) independent projected roots must take value one for the term to survive modulo \(m\). Indeed each inclusion-exclusion summand requiring lift equalities on a set \(J\) has choice count divisible by \(m^{4-\mathrm{rank}\,J}\). For one incident axis divide by \(m\). For two divide by \(m^2\), with an extra factor \(m\) from the mixed determinant for dependent orders. The linear terms cancel for proportional orders on the restricted fan just as on the full one. We are using whole integer vectors before reducing.
* Those roots kill all the incident orders and hence kill \(v\), including the case when \(v\) points along only one of two incident axes at scalar order zero. Thus they occur in (2), and \(4-l\) is the largest possible rank. A spanning set here spans all common tied roots. We use **powered** value one. Lifted value one is an extra condition in the choice count.
* Every subset of (2) is saturated in its span in \(\Lambda\), with one kind of exception. To see this use a signed graph on \(y,r,s\) with a loop for \(2y\). After sign changes along a tree, a connected component generates either the sum-zero lattice there or the even-sum lattice if there is an extra sum or loop. The saturation inside \(\Lambda\) can be larger only with two even-sum components. This requires the loop alone on \(y\) and both edges on \(r,s\), a full-rank set. In this exception the powered values are all signs, with the two last signs equal. Up to simultaneous negation the only possibility other than all equal is
  \[
                      p:\qquad (y,r,s)=(1,-1,-1).
  \]
  Here \(l=1\) and \(T=0\). In the saturated cases all roots tied along the incident orders take value one, since they belong to the lattice generated by the required equations. The saturation here is also the one in the full rank-four lattice because the angular lattice splits off.
* Where every tied root takes value one, the two residuals are units after chamber normalization, by positivity of each maximizing face. Use the same product models there as in the uniform congruence proof. This works also on a restricted torus. The equations through the orbit point are characters in the angular letters alone. Every toric axis has strictly positive pole height, since the restricted supports have zero in their interior. Angular axes have orders determined by the common string factors. Thus the two answers agree there for horizontal terms. Terms with a root factor identically zero also agree. All other contributions away from \(p\) vanish separately modulo three.

For precision about locality, compactify the smooth powered pieces as in the fixed resolution proof, dominating a toric model with the indicated fan. On an open stratum the incident orders and the set of roots limiting to one are constant. In particular a retained stratum over \(p\) lies wholly over \(p\). For the others requiring comparison, the whole stratum lies over the all-tied-equalities locus. Its Euler weight is computed there in the common model. Hence we can compute for the two residuals with **different models near \(p\)**. No general assertion that local Euler terms are independent of arbitrary blowups is needed. For instance first resolve only the root arrangement on each coset closure, excluding toric boundary from this step. It is locally a smooth pullback of an angular arrangement with the same local components, as in the uniform proof. Use functorial resolution preserving simple normal crossings ([Bierstone–Milman, Theorem 1.5, Remark 1.6 and §3](https://arxiv.org/abs/1107.5595)). The model stays a product in radial coordinates and does nothing near \(p\) where the reduced arrangement is already coordinate. Near \(p\) add the weighted blowup below. This is an algebraic local choice in étale parameters, supported over the point, and glues off that point. Take a toric resolution preserving the original proper coordinate faces, which were already regular. Finally stratify the residual zero sets and resolve remaining closures away from the already smooth pairs. Around the indicated point or its inverse image these zero sets are either absent or handled by the explicit transform below.

## 2. The two residuals and their radial orders

Near \(p\) use powered angular parameters
\[
                         A=y^2-1,\qquad B=rs-1,\qquad C=r/s-1.
\]
They are étale coordinates there. They are the only three distinct root equations. On an angular lift the Weyl string product contributes, up to a unit,
\[
                      A^{3e}B^j C^k,\qquad e,j,k\in\{0,1\}.
                                                               \tag{3}
\]
A bit is one when the corresponding unpowered root value differs from one. The patterns occur with multiplicities
\[
                            (m-1)^{e+j+k}.                       \tag{4}
\]
Indeed the three roots generate a sublattice of index two in \(\Lambda\), so for odd \(m\) their values label all \(m^3\) angular lifts independently. These multiplicities include **no** radial factor.

For the first input the radial pole before any residual cancellation is \(H\) in powered coordinates, since
\[
            \langle\lambda,\omega_1\rangle/m
                       =8(1-1/m)+(4(q-1)+5)/3 .
\]
Ratios like \(H\) are order parameters. The actual orders on the cover are integral.

Strip off the extremal monomial of the seed character. Write \(f\) for the resulting residual in powered variables. Assign weights \(1/q,1/3,1/2,1/2\) respectively to \(T,A,B,C\). Then
\[
                   f=c_0 T^q+c_1 A^3+c_2 B^2+c_3 C^2
                          +\text{terms of weight greater than one}
                                                               \tag{5}
\]
with every \(c_i\ne0\). For the dual seed the corresponding residual is a **unit** at \(p\).

Here is the character verification.

1. The top \(D_5\) face for \(\nu\) has the half-spin character. On the vector cover, using local square roots, this is
   \[
      \tfrac12\left(\prod_{i=1}^5(z_i^{1/2}+z_i^{-1/2})
              \ \pm\prod_{i=1}^5(z_i^{1/2}-z_i^{-1/2})\right)
   \]
   with \(z=(y,y,y,r,s)\). The plus-factor product has leading angular form a nonzero multiple of \(B^2-C^2\) since its two vanishing factors have linear terms proportional to \(B+C\) and \(B-C\). The minus-factor product has a triple zero in \(A\) times a unit. Extremal monomial removal is also by a local unit.
2. Group the Weyl numerator into left cosets \(W_I w\) for \(I\) deleting node 1, then divide off the \(D_5\) denominator. The remaining denominator is a unit with radial constant term one. The first drop after the identity coset in \((\nu+\rho,\omega_1)\) is exactly \(q\), reached only for \(W_I s_1\). Indeed a minimal left representative of positive length begins with \(s_1\). In the inversion sum for a reduced word, the first positive root is \(\alpha_1\) with coefficient \(q\). For a word of length at least two the next simple reflection must neighbor 1, since otherwise it could commute to the front. Its positive inversion root then also uses \(\alpha_1\) and its coefficient is positive. All later contributions are nonnegative. After division by the Levi denominator the next coefficient, up to sign and a unit monomial, is therefore the character with spin label \(q+1\). This follows by restricting \(s_1(\nu+\rho)\) to the Levi, which adds \(q\) at node 3. Weyl denominator division is valid even on the repeated letters by the character identity before restriction.
3. For the dual seed the top Levi label is instead \((q-1)\) times the vector label plus the adjoint label. Here are the two required trace values at \(p\), writing \(d_0=(q+1)/2\):
   \[
      \chi_{(q+1)\mathrm{spin}}(p)
        =\frac{(d_0+1)(d_0+2)^2(d_0+3)}{12},
         \qquad
      \chi_{(q-1)\mathrm{vector}+\mathrm{adj}}(p)
         =-\frac{(d_0+1)(d_0+2)}2.                           \tag{6}
   \]
   For an explicit derivation let \(D(a)\) be the five-by-five determinant whose \(i\)-th column is
   \[
              (1,a_i^2,a_i^4,(-1)^{a_i},(-1)^{a_i}a_i^2)^t.
   \]
   For integral vector frequencies \(a\) equal to the Levi highest weight plus \(\rho_I=(4,3,2,1,0)\), the trace is \(D(a)/D(\rho_I)\). Indeed take the \(D_5\) alternating determinant in sums of signed powers, expanding at the three plus and two minus letters. The first possible total degree is \(0+2+4+0+2=8\), with this determinant and separate even Vandermondes. The denominator has nonzero determinant there. The determinant in differences only starts in strictly higher degree. Substituting \(a=(4,3,2,1,0)+d_0(1,1,1,1,\pm1)\) or \(a=(q+4,4,2,1,0)\) gives (6). For the first substitution remove \((-1)^{d_0}\) from the last two rows and use the displayed determinant directly as a polynomial.

This proves (5), including its first radial term, and the unit assertion. The seed residual can be very singular away from this point.

## 3. A local computation that retains the zero sets

The following calculation works for any number of angular variables and any positive integer powers in a diagonal initial form as in (5). Write \(P_i\) for the angular powers, here \((3,2,2)\), and \(b_i\) for the multiplicities in (3), here \((3e,j,k)\). We first omit the common outer Euler sign \((-1)^3\).

Fix one angular lift label. Stratify by the set \(S\) of **nonzero** angular parameters in the powered open piece. These parameters may tend to zero at the boundary. Put \(r_0=|S|\). If some \(b_i>0\) outside \(S\), the scalar is identically zero on that piece and the answer over \(p\) is the same for both inputs. See the zero-piece check below. Otherwise define
\[
                         h_S=q\left(1+\sum_{i\in S} b_i/P_i\right).
\]
For the residual (5) the entire local contribution over \(p\) from this \(S\) and label, before the outer sign, is
\[
 \boxed{\displaystyle
      -\sum_{i\in S} b_i\!\!\prod_{j'\in S\setminus\{i\}}\!\!(-P_{j'})
                 +\mathbf 1_{H\le h_S}\prod_{i\in S}(-P_i) .}   \tag{7}
\]
For the unit residual the entire local contribution is
\[
                       -b_i\ \text{if }S=\{i\},\qquad
                       0\ \text{otherwise}.                    \tag{8}
\]
The unit case uses its own pole height, which can be any positive number. The formulas concern these specified local models and their toroidal subdivisions.

### The Euler rule in powered coordinates

For one angular label, write \(v_E=\operatorname{ord}_E T\), \(W_E\) for the order parameter of the scalar on a boundary divisor \(E\). On the nonzero piece this parameter is
\[
                  W_E=-H v_E+\operatorname{ord}_E f+
                                  \sum b_i\operatorname{ord}_E A_i
\]
with \(A_i\) denoting the three parameters. Use the appropriate \(H,f\) for each input. Over \(p\) all torus orders are radial. Apply the fixed resolution formula to this one label. There are \(m\) choices of radial root, before accounting for boundary ramification. Hence (6) of that formula gives
\[
                  v_E\chi_c(E^\circ)\quad (W_E\ge0)
\]
for open divisors. For open pairs \((E,F)\) with \(W_E<0\le W_F\) it gives
\[
              (W_E v_F-W_F v_E)\chi_c((E\cap F)^\circ).
                                                               \tag{9}
\]
Indeed the scalar integers there are \(mW_E,mW_F\), so the common \(m\) choices cancel the remaining denominator. An identically zero scalar piece gives just the open divisor rule without any sign test. Only open strata lying over \(p\) are included in the local comparison.

### Computing on a finite cover

Take a common multiple \(L\) of \(q\) and all \(P_i\), and use
\[
        T=u^{d_T},\quad A_i=z_i^{d_i}\quad(i\in S),\qquad
                d_T=L/q,\quad d_i=L/P_i .
\]
Blow up the origin upstairs in these \(1+r_0\) letters. The exceptional divisor is \(E=\mathbb P^{r_0}\), with coordinate sections from the axes. For \(r_0=0\) take the boundary point itself. For (5) the strict transform of the residual zero set, when present, meets \(E\) in the diagonal degree \(L\) hypersurface
\[
                       c_0u^L+\sum_{i\in S} c_i z_i^L=0
                                                               \tag{10}
\]
with nonzero coefficients relabeled as needed. This is smooth and transverse to all coordinate strata wherever it meets them. Hence these boundary models really have normal crossings near the exceptional fiber, even with all higher terms present. On the residual zero piece take the induced model. It is smooth over this neighborhood, including when a curve has to be separated into its branches.

Use the preceding rules upstairs and **divide by \(d_T\prod_{i\in S}d_i\)**, working over the integers or rationals before reduction modulo three. We give the justification because this auxiliary degree need not be prime to three.

* Downstairs use the toric weighted blowup inserting the ray of \((d_T,(d_i)_{i\in S})\), with a regular subdivision. This fan is the image of the ordinary blowup fan under the diagonal power map. Locally its unsubdivided charts are the finite diagonal quotients of the charts upstairs. The additional residual section is transverse in these toroidal models. In a blowup chart any stabilizer of a point acts trivially on the ratios corresponding to the nonzero projective coordinates there. It acts trivially on the local strict-transform equation as well, since the exceptional parameter is scaled by an \(L\)-th root of unity. At a residual zero the equation can replace one nonzero-ratio coordinate, by (10). This supplies product coordinates including for the residual zero piece. Equivalently refine the coordinate fans and use the transverse section as one further boundary parameter.
* To see the Euler scaling, on a simplicial chart before regular subdivision use primitive lattice vectors for orders. Divide the pair determinant in (9) by the index of its two primitive vectors in the saturated plane lattice. This computes the regular-subdivision formula. In fact open strata above an old depth \(s\) stratum and belonging to a cone of dimension \(j\) have torus fibers of dimension \(s-j\), so contribute zero unless \(s=j\). Over a depth-two stratum the sign test singles out exactly one adjacent pair in a regular subdivision if a mixed sector occurs, including equality. Its determinant is the old determinant divided by the indicated index, by linearity of both order maps. Over depth one the old primitive ray is unchanged. The same reasoning works with scalar identically zero.
* Under a diagonal power cover before subdivision, the order of a ray scales by its lattice ramification index. The normalized pair determinant scales by the index of the image of the saturated plane lattice in the corresponding downstairs plane lattice. This follows by evaluating the determinant in bases of the two saturated lattices. For a given stratum, the number of preimages of a point times that index is the cover degree. In coordinate charts this follows either from the diagonal group stabilizer or by separating the finite torus map into its transverse lattice index and its induced degree on the orbit torus. The residual direction, when present, is a transverse unramified extra parameter by the preceding local coordinates. The count therefore applies also on its zero piece, with all inverse components included. Euler pushforward gives the stated division.

### Evaluation on the exceptional divisor

If the scalar is identically zero because of a missing angular factor, one can recombine the open divisor terms for residual-zero and residual-nonzero pieces. Indeed on the blowup the two terms take \(E\) minus its coordinate sections, separated by whether (10) holds. Together their Euler weight is that of a torus of dimension \(r_0\). After division the answer is \(1\) for \(r_0=0\) and \(0\) otherwise, also for the unit input.

Now suppose no factor is missing. For (5) write \(R\) for its strict zero divisor on the blowup. The order data on the nonzero piece are as follows.

| Divisor | \(v\) | \(W\) |
|---|---:|---:|
| \(E\) | \(d_T\) | \(d_T(h_S-H)\) |
| strict radial axis | \(d_T\) | \(-d_T H\) |
| strict angular axis \(i\) | \(0\) | \(b_i d_i\) |
| \(R\) | \(0\) | \(1\) |

Omit absent divisors. All open pairs over the origin involve \(E\). For \(r_0\ge1\), deleting (10) from the coordinate torus in \(E\) gives Euler characteristic \((-L)^{r_0}\). The corresponding open part on each coordinate section has Euler characteristic \((-L)^{r_0-1}\). Indeed on a projective coordinate torus of dimension \(j\) the power map has degree \(L^j\) and a transverse linear hyperplane complement has Euler characteristic \((-1)^j\) by inclusion-exclusion. Thus \((E\cap R)^\circ\) has Euler characteristic \(-(-L)^{r_0}\).

First take \(W_E<0\). The residual zero piece contributes \(d_T\chi_c((E\cap R)^\circ)\), which cancels **exactly** with (9) for \(E,R\). The remaining pairs give
\[
                   -d_T\sum_{i\in S} b_i d_i\,(-L)^{r_0-1}
\]
before division, yielding the linear term of (7).

When \(W_E\ge0\), the total of the mixed determinants is unchanged from the preceding expression for the same \(b_i\), before recombining residual pieces. To check this directly, the only new mixed pair is the radial axis with \(E\). Its determinant is
\[
                  -d_T^2 H-W_E d_T
                       =-d_T^2 h_S=-d_T(L+\sum b_i d_i).
\]
Multiplication by \((-L)^{r_0-1}\) gives exactly the former angular and residual pairs combined. The residual zero piece still contributes as before. Now \(E\) itself also contributes \(d_T(-L)^{r_0}\), which after division is the product in (7). This calculation includes exact equality. For \(r_0=0\) the same formula is just the single radial order test.

In the unit case there is no residual cut or zero piece. The Euler characteristics in the coordinate torus and on its open coordinate sections vanish except in dimension zero. With one angular variable the mixed contribution is \(-b_i\), whichever side of zero the exceptional scalar order occupies, by the same determinant calculation without the \(L\) term. With no angular variables the unmodified positive pole gives zero. This proves (8).

## 4. Summing and checking the result

Modulo three the lift multiplicity (4) is \((-1)^{e+j+k}\). Terms where a bit outside \(S\) is one cancel between inputs because the scalar is identically zero there. Set these outside bits to zero. The linear part of (7) now sums to zero for \(|S|\ge2\), by varying an unused bit in each term. For a singleton it agrees with (8). Thus only the indicator term of (7) remains.

Every \(S\) containing \(A\) has product a multiple of three. The empty set has \(h_S=q<H\). For \(S=\{B\},\{C\},\{B,C\}\), direct summation gives, before restoring the outer Euler sign,
\[
 \begin{array}{c|c}
    S & \text{remaining term modulo three}\\ \hline
   \{B\}\ \text{or}\ \{C\}\ \text{each}
          &2\,\mathbf1_{H\le 3q/2}\\
   \{B,C\} &4\,\mathbf1_{H\le2q}-8\,\mathbf1_{H\le3q/2}.
 \end{array}
\]
The outer sign is minus in rank four. The result is (1). Observe that deleting all residual zeros, or testing only the highest face at \(T=0\), does not compute the mechanism in (7).

The [verifier](tools/check_e6_odd_stretch.py) checks the restricted lattice, the two symbolic trace determinants and the half-spin initial form. It also evaluates the blowup terms directly with exact arithmetic before applying any congruence, including different auxiliary covers and sign transitions. The proof of (1) uses the order formulas in characteristic zero. A finite table alone could not prove the claimed range in both parameters.

~~~sh
python tools/check_e6_odd_stretch.py
~~~
