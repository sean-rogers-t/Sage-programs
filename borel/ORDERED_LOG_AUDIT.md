# A second ramification estimate on ordered Cartan lines

I checked [the logarithmic forms argument](ORDERED_LOG_RAMIFICATION.md). I find its conclusion valid. Here is a partly independent proof which also gives a larger total estimate. The stronger finite estimate uses the toric observation added in Section 6 of that note. The main new calculation in this check concerns the passage from one packet to an arbitrary coset action. We retain the transitive-projection count from that argument.

Work geometrically with the same strict exceptional weights, the original maps and general ordinary lines. Use \(R\) for total ramification degree, \(R_f\) for the part over finite values, \(n\) for the degree of a nontrivial coset cover and \(r\) for rank. Set
\[
    c=1-\frac{2}{P-1},\qquad
    A=c\left(r+1-\frac1M\right).
\]
The constants are as follows.

|Type| \(P\), packet lower bound | \(M\), support height lower bound |
|---|---:|---:|
|E6|15120|8|
|E7|241920|27/2|
|E8|65318400|29|

The [exact replay](tools/check_ordered_log_audit.py) independently enumerates the fundamental Weyl orbits and checks the constants. It also compares the moving-subset lower bound below against direct cycle counts for every permutation cycle type in degrees 4 through 26 and every nontrivial subset size. All 251580 comparisons pass. The proof works in arbitrary degree \(p\ge4\).

Then for every proper subgroup
\[
                          R>An,\qquad R_f>rn .                  \tag{1}
\]
These are sufficient bounds. The constants \(P\) are the [node-four counts](ORDERED_SECTIONAL_GENUS.md). The numbers \(M\) are the minimum row sums of the inverse Cartan matrix. We include the argument explaining their relevance below.

## 1. Log volume on a single packet field

The field giving **one** packet is the function field of the effective torus mapping to the ordered Cartan by the character gradient, except that for twisted pairs in E7 we take its quotient by \(t\mapsto z/t\). Indeed the pointwise map from a torus solution to its packet is exactly the indicated orbit map. Write \(p\) for the resulting field degree, and normalize the projective target in this field. Put \(L\) for the pulled back hyperplane bundle, \(L_\infty\) for its divisor over infinity and \(B\) for the associated reduced boundary. A general line cuts a smooth connected curve, entirely in the smooth locus used for the following divisor computations, by the argument in the main note.

On the effective torus take
\[
                 \Omega=d\log x_1\wedge\cdots\wedge d\log x_r
\]
in lattice coordinates. Its tensor square is a rational bicanonical section \(\eta\) of the packet field, also for twisted pairs. We claim that both rational divisors
\[
             \tfrac12\operatorname{div}(\eta)+B,\qquad
             \tfrac12\operatorname{div}(\eta)+M^{-1}L_\infty
                                                                  \tag{2}
\]
are effective.

To check this, let \(w\) be a normalized prolongation to the torus field of the valuation \(v\) at a prime on the finite normalization. The order vector \(u\) on characters is an integral cocharacter of the effective torus. If nonzero, choose lattice coordinates so that only the first has nonzero order. Then \(\Omega\) has at most a simple pole, and in case of a pole its angular units \(x_2,\ldots,x_r\) have algebraically independent residues. Indeed its logarithmic residue is the nonzero radial order times the wedge of their logarithmic differentials.

Let \(J=\max_\mu -\mu(u)\). This is positive. Move \(-u\) to the dominant chamber. The weights include the whole orbit of \(\lambda\), so \(J\) is the pairing of the dominant cocharacter with \(\lambda\). All simple roots take integral values there because they belong to the effective lattice. At least one value is positive. Every simple root coefficient of \(\lambda\) is at least the corresponding one of \(\rho\), proving \(J\ge M\). In case of a pole, the terms of order \(-J\) in the target gradient cannot cancel. After removing their common radial factor they have distinct angular Laurent monomials with nonzero vector coefficients. Thus the pullback of infinity has order \(J\). In particular a finite escape cannot carry a pole of this form.

For twisted pairs and \(u\ne0\), the partner valuation has order vector \(-u\), so \(w/v\) is unramified. If \(u=0\), the form \(\Omega\) is regular at \(w\). It remains to check descent when \(u=0\) and the order-two involution ramifies there. Its inertia acts trivially on residues, so each angular coordinate has residue squaring to the constant \(x_i(z)\). Thus the center is a fixed torus point. All \(r\) coordinates minus their values there have positive order. Wedge their differentials using a uniformizer. At most one differential can reduce an order by one, so \(\operatorname{ord}_w\Omega\ge r-1\). The characteristic-zero formula
\[
        2\operatorname{ord}_w\Omega
              =e\operatorname{ord}_v\eta+2(e-1)
\]
now gives regularity downstairs even for \(e=2\). This proves (2). The argument uses the square only on the packet field itself. Taking a trace of a quadratic differential through arbitrary ramification would need a separate pole check.

On the curve the canonical bundle differs from the restricted ambient canonical bundle by adding \((r-1)L\) by adjunction. Write \(g\) for its genus. The degree of \(L\) is \(p\). The degree \(b\) of the reduced boundary on the curve counts the points over infinity, since the general line gives transverse cuts on each reduced divisor. Formula (2) gives
\[
              2g-2\ \ge\ (r-1)p-\min(b,p/M).
\]
Since \(R=2g-2+2p\) and \(R_f=R-p+b\) on this cover, we obtain
\[
                R/p\ge r+1-1/M,\qquad R_f/p\ge r.                \tag{3}
\]
The original torus map need only be generically finite. We use finiteness of the normalization.

## 2. Moving subsets and permutation indices

Here is an elementary bound valid in every degree \(p\ge4\). If a permutation \(\sigma\) moves \(m>0\) letters, choose a uniform \(k\)-subset \(S\), \(0<k<p\). Let
\[
              X=\#\{i\in S:\sigma(i)\notin S\}.
\]
Every moved directed edge has probability
\(a=k(p-k)/(p(p-1))\) of being counted. Two can be counted together only if disjoint, and then with probability
\[
         b=\frac{k(k-1)(p-k)(p-k-1)}{p(p-1)(p-2)(p-3)} .
\]
Each moved edge meets at least one other moved edge, including when its reverse is present. Hence
\[
           \mathbb EX=ma,\qquad \mathbb EX^2\le ma+m(m-2)b.
\]
By Cauchy–Schwarz,
\[
\begin{aligned}
 \Pr(\sigma S\ne S)
    &\ge\frac{ma}{1+(m-2)b/a}\\
    &\ge\frac{m}{p}\frac{p-3}{p-1}
                         \frac{k(p-k)}{k(p-k)-2}\\
    &>\frac{p-3}{p-1}\frac{m}{p}.
\end{aligned}
\]
The middle line simply replaces \(m\) by \(p\) in the denominator.

The index of a permutation, divided by the set size, is the average fraction moved by its powers, by orbit counting. Thus the normalized index in the \(k\)-subset action exceeds \((p-3)/(p-1)\) times that on letters whenever the latter is positive. This works for elements of any finite group mapping onto \(S_p\), including inertia with simultaneous shifts.

If a subgroup acts intransitively on the packet letters, choose an invariant subset as above. The uniform measure on its cosets pushes forward to uniform measure on \(k\)-subsets by full packet symmetry. Any moved subset forces all its preimages to move. Apply the comparison to each branch cycle and sum. Since \(p\ge P\), (3) gives \(R/n>A\) and \(R_f/n>cr\). For the strict finite estimate in (1), use also the following gain on a single packet.

## 3. Checking the extra finite contribution

Here is how I verified the stronger toric observation of Section 6 in the main note. Work first on the effective point cover, before passing to twisted pairs. The top volume as a log section must have a zero divisor. Suppose otherwise. At a finite divisor an escaping inverse would have angular residue rank at most \(r-3\), as checked in the next section. This makes the **ordinary** volume vanish. Indeed in a logarithmic frame of rank \(r\), the radial logarithmic differential and the angular unit logarithmic differentials span rank at most \(r-2\) modulo the uniformizer. Angular columns have vanishing normal coefficient and tangential rank at most \(r-3\). Thus the determinant has order at least two in that frame, leaving at least one ordinary zero. So finite divisors have only unit coordinates. At any prime over infinity the log volume must have nonzero residue. The independent angular residues then give exact pole order \(J\) for the target as seen in Section 1. Every weight monomial therefore has poles bounded by the pullback of infinity at every prime.

By normality each such monomial gives a global section of the pulled-back hyperplane bundle. Include also the constant monomial \(1\). This system is base-point-free since it includes by linear combinations the original projective coordinates of the target. The image of its projective map equals the closure of the monomial image from the torus, by properness and density. On this closure, the same target linear forms can have no common zero. Yet one can expose the two-dimensional square face for any two nonadjacent simple nodes. Strict dominance gives the full product of two multiplicity-one strings. Choose torus ratios annihilating both geometric sums simultaneously, possible by independence and algebraic closedness. Along a cocharacter exposing the face, the limiting projective coordinates keep exactly the face monomials. The constant coordinate vanishes because zero is interior. The gradient vanishes too since the face polynomial and all its derivatives vanish there. This contradiction proves existence of a log zero.

A prime giving such a zero has nonzero order vector. Otherwise the center lies in the torus, and must have dimension at least \(r-1\), since its image in the finite target contains a divisor in its closure. More explicitly the target coordinates are regular at the center and their residues already have transcendence degree \(r-1\). At the resulting torus prime the divisorial order is the ordinary one there by domination of a discrete valuation ring. The volume has no zero there.

Thus a zero occurs on a whole orbit with at least \(27,56,240\) distinct primes respectively, by the minimum indices of proper parabolic subgroups of the Weyl group. Each meets a general line cut in positive degree since the normalization is finite. Consequently the effective cover has at least this additional finite ramification degree in the adjunction calculation (3). For twisted pairs the involution is unramified at all these general line points, and indeed generically over every target divisor. Nonzero order vectors are exchanged with their negatives. With zero order vector a ramified prime would center on a fixed torus point, already impossible. Hence for one packet
\[
                     R_f\ge rp+27
\]
in every type, even after dividing the E7 gain by two. Our moving-subset estimate now gives
\[
            \frac{R_f}{n}>\frac{p-3}{p-1}\left(r+\frac{27}{p}\right)>r
\]
for intransitive packet image, since \(p\ge P\). The use of \(p\) rather than \(P\) in this last step matters, as a fixed loss factor would not suffice for unbounded packet counts.

## 4. Audit of the other steps

For even rank the top log form is already invariant inside each packet. Pull it through each inverse in an invariant proper subset and sum on the splitting field. Each summand is log along infinity and regular at finite divisors by the valuation argument in Section 1, also after finite pullback. Descent of this invariant log form is legitimate, since in log coordinates a tame ramification index multiplies residue by a nonzero scalar. A zero subset sum would force all summands equal by comparing two translates differing in just one packet, hence all zero, impossible. The descended nonzero log top form on the general coset field gives \(R_f/n\ge r\) directly by adjunction as in (3).

The main note instead obtains \(R_f/n\ge6\) uniformly in E7 with an invariant wedge of degree six. I checked the extra residue condition there. Vanishing of the full leading gradient forces the angular residues into the singular locus of the face polynomial because the radial weight is nonzero. For a repeated factor, the Minkowski sum description of face polytopes forces its exposed face polynomial on every edge to be a monomial, by squarefreeness of the multiplicity-one strings. Vertex decompositions agree across each edge on the summand from that factor. Edge connectivity then makes the factor a unit. Thus the singular locus has codimension at least two and the required wedge of five angular residue differentials vanishes. Restriction as a bundle section, followed by the logarithmic conormal sequence on the transverse complete intersection, yields the stated numerical inequality. The seven independent six-forms also give strictness there since their restrictions on all sheets above a general point detect independence by subset subtraction. Estimate (1) upgrades this without a lower-degree trace.

The separate count in Section 4 of the main note handles subgroups transitive in every packet projection. Its explicit estimates in fact give \(R_f/n\ge18\) in the cubic case, and \(R_f/n\ge78h\cdot3/32\) in the others. Both exceed every constant needed in (1). I checked the following points.

* When a transitive projection misses its alternating group, the bound on the three-cycle proportion follows by overlapping supports and equal component sizes. The fixed-coset lower bound \(4f-3\) uses only intersections of translated subsets, so it works even when an odd meridian has other cycles or shifts.
* When all projections contain their alternating groups, lack of a joint sign relation gives the full product. Indeed any nontrivial quotient shared with one symmetric factor has a sign quotient which induces a sign relation. The shift intersection is then stable by the independent permutations, even when those lift with extra shifts. Comparing two unequal coordinates by one transposition yields a pure shift difference. If all vectors in the intersection are constant in one entry, conjugation of a moving inertia by an appropriate pure difference yields a fixed set disjoint from its original fixed set, exactly as claimed.
* After quotienting by all sum-zero shifts the only remaining possible deficiency, given full packet projection, is a ternary character, since no symmetric product has such a quotient. Nonzero residue along at least 27 separate hyperplanes gives the required bound. A potential mixed coset action cannot lower this count.

These checks complete (1).

## 5. Consequences for parameter degree

Use the arithmetic hypotheses and the same fixed-extension convention as the main note. On a general rational path with \(m\) prescribed distinct simple poles, (1) gives the conclusion for degrees \(\nu\le m A/2\). On a general polynomial path of degree \(m\), it gives the conclusion for \(\nu\le mr/2\) in every type. On straight lines the strict total estimate applies. These implications follow by multiplying the corresponding ramification degrees and applying the same [Song–Tucker inequality](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf). For general paths, full geometric monodromy can also be seen by the graph argument in the [Lie line audit](GENERAL_LIE_LINE_AUDIT.md).

**Prescribed pole multiplicities.** In fact suppose the degree \(m\) pole divisor has multiplicities \(e_1,\ldots,e_l\) and use the same general path hypotheses with the full system allowed. The sufficient inclusive range becomes
\[
      2\nu\ \le\ mr+\sum_{i=1}^l
                     \max\{0,1-e_i(r+1-A)\}.
\]
To check this, let \(\sigma\) denote inertia at a general point of infinity in one coset action, and write \(f=R_f/n\). Each prescribed pole has general leading projective direction, so the path meets smooth infinity there away from other branch components. Local inertia is conjugate to \(\sigma^{e_i}\). The original cycle count divided by \(n\) is \(1-R/n+f<1-A+f\). Each cycle splits into at most \(e_i\) cycles. Thus the normalized ramification of the path is bounded below by
\[
               mf+\sum_i\max\{0,1-e_i(1-A+f)\}.
\]
Keep only the indices with \(1-e_i(1-A+r)>0\) and replace their maxima by the second arguments. The resulting expression is nondecreasing in \(f\), since \(\sum_i e_i=m\). Replace \(f>r\) by \(r\). The final inequality on ramification is strict. If any index was kept, its actual contribution strictly exceeds its second argument by the strict cycle count. If none was kept use \(mf>mr\). This proves the inclusive bound by the same arithmetic theorem.

Here the new estimates are project deductions. The group and separate branch results provide substantial inputs. No priority or effective arithmetic assertion is intended.
