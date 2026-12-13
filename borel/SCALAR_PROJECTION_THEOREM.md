# The additive and logarithmic inverse problems are two projections

## Statement and consequences

Let \(\Phi\) be any complex Laurent polynomial on an \(n\)-torus \(T\) whose logarithmic-coordinate gradient \(F\) is dominant. Thus
\[
        d\Phi=\sum_{j=1}^n F_j\,d\log t_j .
\]
Write \(d=[\mathbb C(T):\mathbb C(F)]\), and define the monic norm
\[
     D(y,z)=\operatorname{Norm}_{\mathbb C(T)/\mathbb C(F)}
                     (z-\Phi),\qquad y=F.
\]
We allow a power in this definition. In particular it includes all sheets if one keeps the original torus in a representation with a central kernel. For group characters on the effective torus, the [character separation theorem](CHARACTER_PRIMITIVE_ELEMENT.md) shows that the power is one.

For a finite \(c\in\mathbb C\), let \(G_c=F/(\Phi-c)\) on the open graph
\[
 U_c=\{(t,u):u=\Phi(t)-c\ne0\}\subset T\times\mathbb C^\times .
\]
We call \(F\) additive and \(G_c\) logarithmic because their associated one-forms are \(d\Phi\) and \(d\log(\Phi-c)\). Both use logarithmic coordinates on the source. For an irreducible character, \(F\) gives the torus restriction of the Springer–Cayley map up to the fixed trace identification. Dividing by the shifted trace gives a related rational map. The two can have different monodromy.

**Projection theorem.** The following statements hold without any face condition.

1. \(D\in\mathbb C[y,z]\) has total degree \(d\). For **every** \(c\), let \(m_c\) be its order of vanishing at \(y=0,z=c\), including zero for a nonroot. Then
   \[
        m_c=\operatorname{ord}_{z=c}D(0,z),\qquad
        \deg G_c=d-m_c,\qquad
        (-1)^n\chi_c(U_c)=d-m_c .
   \]
   Degree zero means nondominance. In the Euler expression the subscript on \(\chi\) means compact supports. At each exceptional value the entire tangent cone polynomial, up to a constant in coordinates \(y,z-c\), is a product of rational-slope linear factors described below. In particular the drops sum to the full degree.
2. For \(D(0,c)\ne0\), on the projective finite normalization of the additive target the two maps are everywhere defined by the **same line bundle** and are finite of the same degree. They use different linear systems inside it.
3. For such \(c\), fix \(0\le k\le n\). Inside \(U_c\) take inverse images of general affine \(k\)-planes under the two maps. Their closures give the **same cycle class** on any smooth complete toric compactification of the graph torus. In homology it is
   \[
                  (-1)^{n-k}c^{\rm SM}_k(U_c)
   \]
   where the subscript denotes dimension. In particular for \(k=1\) their weighted tropical curves agree. For general \(c\), the horizontal ray weights then determine all oriented central rotation sums, and the upward ray gives \(d\), as in the [pencil theorem](ADDITIVE_TROPICAL_PENCIL.md). For \(k=0\) one recovers the degree. Specialization of the **class** does not imply equality of branch divisors or permutation groups.

This gives a short proof of the fan comparison and extends it to every polar dimension. The [other proof](ADDITIVE_TROPICAL_PENCIL.md) computes individual weights directly, including the polar ones, with an excess intersection audit. Computationally one can exploit whichever projection is easier.

The comparison and tangent-cone applications are project deductions. Published inputs include [Huh, Theorem 1](https://arxiv.org/abs/1207.0553) for the signed Euler identity for smooth very affine varieties and [Esterov, Theorem 1.1](https://arxiv.org/abs/2408.06270) for the polar representation of CSM classes. The projection formula for degree from a point of a hypersurface is elementary. The torus formula being applied to representations is [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538) for the [Kostant–Michor construction](https://arxiv.org/abs/math/0109066). We make no claim that these consequences have not appeared elsewhere.

## Proof

### Growth and the exceptional centers

Along any divisorial valuation a pole of \(\Phi\) has order at most the largest pole order among the \(F_j\). Compare coefficients of the uniformizer differential in the displayed identity after completion, holding the residue parameters constant. A logarithmic derivative has at most a simple pole, and differentiating a pole increases its order by exactly one in characteristic zero. This applies also to conjugates over the target. Consequently \(D\) has polynomial coefficients by normality of affine space. At the generic hyperplane at infinity the same bound shows that the coefficient of \(z^{d-i}\) has degree at most \(i\). This part repeats the [norm argument](CHARACTER_PRIMITIVE_ELEMENT.md) and requires no separation assumption.

Now take the generic radial line \(y=s b\) with independent direction coordinates. Work over the algebraic closure of the direction field and use Puiseux series at \(s=0\). Count each of the \(d\) inverse sheets, including repetitions of scalar values. Write
\(t_j=s^{v_j}(\text{unit})\) with \(v_j\in\mathbb Q\).
The differential identity gives, on each sheet,
\[
              \frac{d\Phi}{ds}=\sum_j s b_j\,\frac{t_j'}{t_j},
       \qquad \Phi=c_0+s\langle v,b\rangle+o(s).
\]
The constant \(c_0\) is a complex root of \(D(0,z)\), which is monic. Exactly its multiplicity many sheets have that limit. Substituting \(z=c+sZ\) into the norm now proves the first equality for \(m_c\), since \(b,Z\) are generic. The first nonzero homogeneous term at a root is a nonzero constant times
\[
                 \prod_{\text{sheets limiting to }c}
                       \big((z-c)-\langle v,y\rangle\big).
\]
This includes \(v=0\). The vectors count radial approach to **the origin of target space**. They should not be substituted for the meridian vectors above a general point of an escape hyperplane.

The affine image closure under \((F,\Phi)\) is the irreducible support of \(D\), with generic source degree equal to its power in \(D\). Project from \((0,c)\). On a general direction with last coordinate one, intersect \(D\) with \((y,z)=(s b,c+s)\). There are exactly \(d-m_c\) residual intersections counting multiplicities, none at infinity. Indeed a general direction avoids both the tangent cone and the leading hypersurface at infinity. Outside the center the general line misses any fixed lower-dimensional subset of this hypersurface, by dimension in the space of directions. This includes the complement of the finite étale open for the map to its reduced support. Separability for the projection, if dominant, gives ordinary points of intersection on that open, with the norm power recording the number of inverse points above each. If no intersections remain the projection is nondominant. This proves the degree formula for \(G_c\).

On the smooth very affine graph, zeros of a general invariant one-form are the inverse of a general target of \(G_c\), since the coefficient of \(d\log u\) can be taken to be one. Huh's theorem gives the signed Euler equality, with zero allowed. In particular this detects the exceptional levels by Euler jumps, even when the zero target of the additive problem has missing points at infinity.

### A common polarization

Let \(p:Y\to\mathbb P^n\) be the finite normalization in \(\mathbb C(T)\) and write \(s_0,\ldots,s_n\) for the pulled-back homogeneous coordinates, sections of \(L=p^*\mathcal O(1)\). Thus \(s_j=F_j s_0\) on the affine chart. By the pole estimate the rational section \(\Phi s_0\) has no divisorial poles on \(Y\). Indeed in a local frame the maximum pole order of the \(F_j\)'s is bounded by the zero order of \(s_0\). Normality makes the section regular.

Consider the linear system
\[
                [(\Phi-c)s_0:s_1:\cdots:s_n] .
\]
A base point would have every \(s_j=0\) for \(j\ge1\), thus would be over the affine origin. There \(D(0,\Phi)=0\). Hence the system is free of base points whenever \(D(0,c)\ne0\). Its morphism is finite since \(L\) is ample and no curve can be contracted. It agrees with \(G_c\) on the common open. The original torus maps to \(Y\) over the affine chart by normality of the torus, whether or not \(F\) is finite there. These statements concern a finite model of the function field. They impose no properness on the torus map itself.

### Equality in every dimension

Fix a toric compactification as in the statement. Take one smooth complete model \(X\) of the graph closure dominating \(Y\) and unchanged on \(U_c\), using the morphism just described and resolution. Arrange simple normal crossings boundary. On \(X\) both systems remain free of base points. For either map a general codimension \(n-k\) target linear space cuts the expected cycle, with class
\(c_1(L)^{n-k}\cap[X]\) using pullback notation. It has no component on the boundary. Indeed a general linear section cuts the inverse dimension on any fixed closed boundary piece by its codimension, or misses it, by the universal incidence dimension bound. Thus each cycle is the closure of its interior cut. Proper pushforward proves equality in the compactification, already in Chow groups.

For the logarithmic system this is the polar cycle of \(k+1\) general invariant forms on the graph. By row operations take one form \(d\log u-a\cdot d\log t\) and \(k\) more with independent constant coefficient vectors on \(d\log t\). These latter forms are independent everywhere on \(U_c\). The dependence condition is exactly that \(G_c\) belong to the affine plane through \(a\) parallel to the span of those vectors, scheme-theoretically by row reduction. Esterov's result gives the stated signed CSM class. For the tropical curve assertion, on this fixed model the general inverse curves miss all boundary crossings by the same incidence argument. Intersection with each boundary component gives the same degree for either system. At an intersection, multiply the vector of orders of the graph characters on the component by the intersection order on the normalized curve. This gives the actual order vector there, since all the divisors of these characters are on the boundary. Thus summing the intersections recovers the same weighted rays, as asserted.

## An independent check that avoids compact linear systems

Here is a direct slice argument for the comparison. Test the two \(k\)-cycles against \(k\) general very ample sections in a smooth projective toric compactification. This suffices since products of divisor classes span the relevant complementary Chow space, ample classes span rationally, and there is perfect intersection pairing. Write \(Z\subset U_c\) for the resulting smooth cut of dimension \(q=n-k>0\). For \(q=0\) the original assertion is immediate. Choose \(q-1\) general homogeneous linear forms vanishing on \(F\), away from \(F=0\). By Bertini this cuts the same smooth curve (possibly empty) for both systems. One last general equation sets \(a\cdot F\) or \(a\cdot F/u\) equal to a general nonzero constant. These are general affine linear sections by row operations. On smooth completions of each curve component the counts are total pole degrees. Constants contribute zero, and a general level avoids all deleted points. The original complete intersection test misses boundary points as well, by generality of all choices and dimension.

At each place the pole order of \(a\cdot F\) for generic \(a\) equals the largest entry pole order, truncated below by zero. Only finitely many places with poles or with nonzero order of \(u\) matter. A pole of \(u\) has at most this largest order by differentiation along the curve. At a zero of \(u\) at least one \(F_j\) has order \(\le0\), since otherwise the identity \(D(F,\Phi)=0\) would give \(D(0,c)=0\). Thus dividing by \(u\) changes the pole degree at each place by **exactly** \(\operatorname{ord}u\), including when negative. The sum of these changes is zero. This recovers the equality on all the tests.

