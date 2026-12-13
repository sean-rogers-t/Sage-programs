# A nonzero threefold total in E6, independently checked

Take simply connected E6 and the irreducible of highest weight
\[
 \lambda=\rho+2\nu,\qquad \nu=4\omega_1+\omega_3,\qquad
             (l_1,\ldots,l_6)=(9,1,3,1,1,1)
\]
over \(\mathbb C\), in Bourbaki numbering. Its center acts trivially. I recover the nonzero total predicted by the [project family calculation](E6_TOTAL_SESSION.md). On actual inverse points its geometric group on **all three bases** is
\[
               (\mathbb Z/3)^m\rtimes S_m,
\]
where \(m\) is the effective degree. Thus dropping the sum constraint can be necessary even in the strictly dominant range. This is a project deduction combining the [individual sign theorem](E6_SIGNED_SESSION.md) with the [total rotation formula](GENERAL_ROTATION_FORMULA.md). This note checks the calculation of one nonzero total independently. It does not claim to classify all other weights by congruences on their labels.

## What to count along a wall

Work on the effective torus with character lattice \(Q\). Use the logarithmic gradient of the actual character \(\Phi=\chi_\lambda\), up to the common trace scalar. For a target hyperplane with primitive conormal \(v\), the [norm formula](GENERAL_ROTATION_FORMULA.md) sums the signed source valuations times residue degrees and reduces modulo the simply connected cocharacters. Here choose \(v=\omega_3^\vee\), identified with \(\omega_3\), outside the root lattice. In simple-root coordinates \(3v=(5,6,10,12,8,4)\), and \(\lambda=(22,23,35,45,31,16)\). It suffices that the signed scalar sum be prime to three. The longest element sends \(v\) to \(-\omega_5^\vee\). Thus we count the two opposite growth orientations by omitting node 3 and node 5 respectively.

In either orientation split off a parameter \(t\) evaluating the **negative** omitted simple root. The angular coordinates are the other five negative simple-root letters, with no isogeny factor. Write \(\alpha,\beta\) for the radial and angular target components in these coordinates. Regard \(\beta\) as independent indeterminates. Normalize and complete the curve of the source over \(\mathbb C(\beta)\). Both \(\alpha\) and \(t\) are nonconstant functions on it. Dominance for \((\beta,t)\) follows, for instance, from positive definite angular second moment at identity. Look only at places over **finite** \(\alpha\). Among these, those with \(t=0\) and all angular letters units give precisely the growth orientation being counted. At these places \(\alpha\to0\) by the residue calculation below. Conversely every escaping place with this orientation over the finite wall has these orders.

The **weighted sum of valuation magnitudes** is the number of geometric branches intersected at a generic small nonzero value of \(t\) near those places. On the normalized curve this counts \(\operatorname{ord}t\) at each geometric point, hence includes residue degrees over the original angular target. In particular one should not multiply by the ramification index of \(\alpha\) as a second factor. One can work throughout over an algebraic closure of the angular target field with Puiseux series in \(t\).

## Local calculation

The Weyl formula gives \(\chi_\lambda=\chi_\rho\,\chi_\nu(t_{\rm tor}^2)\), where \(\chi_\rho\) is a monomial times the product of \(1+t_{\rm tor}^{-\gamma}\) over positive roots. Write the angular torus of type \(A_1+A_4\) with a single letter \(x\) and five letters \(y_i\) modulo common multiplication. Active factors from \(\chi_\rho\) are \(x=-1\) and \(y_i=-y_j\). Factors from roots outside the Levi are units after taking out the top monomial. At \(t=0\) the remaining normalized \(\chi_\nu\) is the highest Levi character at squared letters, up to a monomial. It gives one of the following.

* Omitting 3 leaves the A1 character \(1+x^2+x^4+x^6+x^8\). It has eight simple zeros, all away from \(-1\).
* Omitting 5 leaves the A4 character \(f=s_{(5,1)}=h_1h_5-h_6\) at \(y_i^2\), where \(h_j\) are complete symmetric polynomials. Indeed the A4 chain is \(1,3,4,2\), with labels \(4,1,0,0\). This residual equation is smooth and transverse on every signed flat, as checked below.

At a proposed limiting angular point use analytic normal coordinates \(u\) to the active flat, adjoining the **full** residual equation as one more normal coordinate if it vanishes, and let \(z\) complete the angular coordinates. This is possible by the smoothness on flats and the implicit function theorem, including \(t\) as an unchanged variable. The signed equations are exactly linear forms times units in centered angular logs. We obtain
\[
                     \Phi=t^{-h}U(t,u,z)P(u),
\]
with \(h>0\), \(U\) a unit, and \(P\) the degree \(b\) product of the active linear forms spanning the normal dual, including one independent factor for an active residual. For fixed \(t\) denote by \(\beta_u,\beta_z\) the corresponding components of the prescribed angular one-form \(\beta\cdot d\log t_{\rm ang}\), analytic functions of these coordinates.

We explain the count, including exclusions.

1. A place with finite \(\alpha\) requires \(b>0\). Otherwise \(\Phi\) would have a pole, impossible since \(d\Phi\) is a linear combination of logarithmic differentials with bounded coefficients. Places with \(\alpha\) infinite give no finite-wall valuation.
2. On the generic inverse curve \(\Phi\) is nonzero as a rational function. Pair the normal equations with \(u\). Euler homogeneity gives \(u\cdot\beta_u=(b+O(u))\Phi\), hence \(\Phi\to0\). The equations along \(z\) now require \(\beta_z=0\) at the center. This is the conormal incidence on the limiting stratum. Also \(\alpha\to0\). Indeed the radial log derivative at fixed \(u,z\) is \((-h+O(t))\Phi\), and the coordinate correction evaluated against the bounded angular target has a factor \(t\). Equivalently take the logarithmic residue of \(d\Phi\).
3. The conormal bundle has dimension five on each stratum. For general \(\beta\), any centers contributing are finite and simple for its projection, by dominance on the contributing components and separability. Their normal covectors are general in the following sense. Any proper algebraic condition on the conormal fiber at general center defines a locus of smaller dimension, avoided by general \(\beta\). This allows us to use generic polar degrees and exclude all proper spans of subcollections of normals. A lone factor \(b=1\) is impossible since its normal derivative scales as a unit times \(t^{-h}\).
4. For \(b\ge2\), take the largest positive vanishing order \(k\) among the active linear forms. In the logarithmic derivative of \(P\) only forms of this order can contribute the coefficient at \(-k\). Their sum of log derivatives cannot cancel there. Evaluate the coefficient on the degree \(k\) displacement in \(u\), obtaining the number of those forms. Thus \(k=\operatorname{ord}\Phi\), since the limiting normal covector is general. These largest-order forms must span the whole normal dual by the preceding exclusion. Therefore all forms have this same order and \(k=h/(b-1)\) in \(t\).
5. Substitute \(u=t^{h/(b-1)}V\). At leading order the equations are
   \[
                   U(0,0,z)\nabla P(V)=\beta_u(0,0,z),
                   \qquad \beta_z(0,0,z)=0 .
   \]
   They are regular after taking a root of \(t\). For a fixed center let \(\mu\) be the number of solutions to \(d\log P=\) a general constant normal covector. This number is the projective polar degree, since on each line the nonzero logarithmic gradient scales with degree \(-1\). The ordinary gradient scales with degree \(b-1\), giving \((b-1)\mu\) simple solutions at general target. No hyperplane factor vanishes there. Indeed gradients at zeros lie in the finitely many normal lines, excluded by genericity when the normal dimension exceeds one, as it does for our contributions. Simplicity also follows by generic separability. The leading system is triangular and simple, so each solution lifts uniquely. This gives exactly \((b-1)\mu\) per center.


## Independent polar count

The graph on the five letters whose edges impose \(y_i=-y_j\) is a union of complete bipartite connected components and isolated vertices. In normal variables a component contributes the product of the associated differences of the linear log displacements, taken modulo one common translation. Components use independent variables. The residual and A1 each contribute only one independent linear factor when active. Thus logarithmic gradient degrees multiply. A star component contributes one by independent edge coordinates. The only other possibility is \(K_{2,d}\), \(d=2,3\).

Its polar degree is \(2^d-1\), as can be checked without an arrangement theorem. Put the two log variables on one side at \(0,v\) and the others at \(w_j\). Solve
\[
      1/w_j+1/(w_j-v)=b_j,\qquad
                   -\sum_j1/(w_j-v)=b_0
\]
for general constants. Write \(z_j=-1/(w_j-v)\). Then
\[
       v=1/z_j+1/(b_j+z_j),\qquad \sum_j z_j=b_0 .
\]
On the completed normalization of the product of these quadratic covers of the \(v\)-line, the sum has poles only over \(v=0\). Each equation has one finite branch there and one simple pole with leading term \(2/v\). Thus the sum has precisely \(2^d-1\) simple poles, with no cancellation. Count on every component. A constant component would not meet a general \(b_0\). The nonconstant components therefore give precisely this many distinct generic solutions, all away from exceptional values of the individual substitutions.

## Independent residual count

Write \(r\) for the number of graph components, of sizes \(n_i\), and \(s\) for the number of singletons. On the flat the five squared letters become \(r\) projective torus letters \(z_i\) repeated \(n_i\) times. Squaring from the signed flat to this torus has degree \(2^{r-1}\). Call the repeated specialization of \(f\) by the name \(f_n\).

**Smoothness check.** On every nonempty coordinate support of at least two actual letters, the repeated polynomial has no zero in its torus where all its partials vanish. For every multiplicity partition of support size two through five except five distinct slots the [rational checker](tools/check_e6_total_audit.py) proves this by setting the first active value to one and computing a unit Gröbner basis over \(\mathbb Q\) for the gradient equations. A single variable with multiplicity at least two gives a nonzero monomial. There is no finite-field lifting premise.

For five distinct values, if all five partials vanished then the five values would be the roots of
\[
     g(Z)=-Z^5+(h_1^2-h_2)Z^3+(h_1h_2-h_3)Z^2+
                         (h_1h_3-h_4)Z+h_1h_4 .
\]
Indeed differentiate \(h_1h_5-h_6\) in a letter using the generating series for \(h_j\). Compare with minus the monic root polynomial. Its \(Z^4\) term gives \(e_1=0\). Successive lower coefficients give \(e_2=e_3=e_4=e_5=0\) by the elementary and complete relations, impossible. If some letters coincide, vanishing of all the partials implies the repeated specialization has vanishing gradient, already checked. This argument concerns the derivatives **on the stratum**, and so suffices even for coincidences that occur only after squaring.

**Degree.** For \(r=1\) the residual has no torus zero. Otherwise its logarithmic conormal count on the projective torus is
\[
                              d_n=6^{r-1}-s .
\]
Indeed impose \(f_n=0\) in \(\mathbb P^{r-1}\) and \(r-2\) general linear equations on the \(r\) logarithmic partials \(z_i\partial_i f_n\). Their sum vanishes there by Euler's identity, and these equations prescribe a general projective value on that hyperplane. No boundary solution can have nonzero log gradient, since the prescribed direction has full support. The only base points are singleton coordinate vertices by the smoothness check on supports. At such a vertex \(i\), in the chart \(z_i=1\), the linear terms of \(f_n\) sum to \(\sum_{j\ne i} n_j z_j\). For instance the coefficient of the monomial of shape \((5,1)\) in \(s_{(5,1)}\) is one. The other log partials have independent linear terms \(n_j z_j\). Thus the prescribed intersection is simple there. Away from the base points, the general fiber on the hypersurface is zero-dimensional or empty by dimension, and reduced in the dominant case by generic smoothness. Bézout now gives the stated count, which is positive. Also any equality \(z_i=z_j\) on such a fiber would require the prescribed components divided by their respective multiplicities to be equal by symmetry. Thus these solutions avoid accidental additional signed equations. This checks the exact open stratum used for the incidence.

## Numerical reconciliation

On omission 3, the residual depends only on \(x\). For general angular target the graph must be connected, since any free relative component scaling would annihilate that target. The \(x\) direction must be pinned either by the arrangement or by one of the eight residual roots. Each contributes the same \((b-1)\mu\), where \(b-1\) is the number of graph edges. The connected sum is
\[
                           5\cdot4+10\cdot6\cdot7=440 .
\]
Thus the magnitude is \(9\cdot440=3960\).

On omission 5, \(x=-1\) is mandatory by the same free-direction test. The connected sum is still 440. A disconnected graph must have an active residual to remove the free relative scalings from the conormal obstruction. The prescribed covector restricts to a general covector in relative scaling directions. Thus the number of centers there is \(2^{r-1} d_n\) by the log Gauss calculation. The multiplier per center is \((1+\#\text{edges})\mu\). Enumerating all \(2^{10}\) possible active edge sets and rejecting inconsistent or nonclosed sets gives the following subtotals.

| Sizes | Additional magnitude |
|---|---:|
| \(4,1\) | 3050 |
| \(3,2\) | 1440 |
| \(3,1,1\) | 12240 |
| \(2,2,1\) | 6300 |
| \(2,1,1,1\) | 34080 |
| \(1,1,1,1,1\) | 20656 |

Thus the opposite magnitude is \(440+77766=78206\). In the original frame the omitted-3 growth has **negative** order on the positive omitted simple root. The net sum is
\[
                     (78206-3960)\omega_3^\vee
                         =74246\omega_3^\vee .
\]
This is nonzero in the quotient of order three. The total subgroup is therefore full.

Run the exact controls with

~~~sh
sage -python tools/check_e6_total_audit.py
~~~

They verify the Dynkin and central data, the stated rational chart ideals, and the graph counts. The geometric reasoning above supplies the connection between those finite checks and actual geometric monodromy.
