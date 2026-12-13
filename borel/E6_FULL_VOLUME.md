# Exactly which E6 characters attain the full polytope degree?

## The theorem and its use

Take simply connected \(E_6\) over \(\mathbb C\) in Bourbaki numbering and the irreducible representation of nonzero dominant integral highest weight \(\nu\). Its [Springer–Cayley map](https://arxiv.org/abs/math/0109066) uses trace projection. On a maximal torus use the logarithmic gradient of the character as in [Rogers's formula](https://arxiv.org/abs/1701.01538), after a constant change of target. Write \(P\) for the weight lattice, \(Q\) for the root lattice and \(M=Q+\mathbb Z\nu\) for the effective lattice. Normalize volumes so a unimodular simplex has volume one.

**The generic inverse degree equals the normalized volume of \(\operatorname{conv}(W\nu)\) exactly for**
\[
       \boxed{\omega_1,\quad\omega_6,\quad
              3\omega_1,\quad 3\omega_6,\quad 2\omega_2.}
\]
Use lattice \(M\) for the degree on effective inverse points and \(P\) for the actual degree on simply connected lifts. In these cases the torus map is finite. We make no converse assertion from finiteness alone.

| Highest weight | Effective degree | Actual degree |
|---|---:|---:|
| \(\omega_1,\omega_6\) | 1080 | 1080 |
| \(3\omega_1,3\omega_6\) | 262440 | 787320 |
| \(2\omega_2\) | 179712 | 539136 |

Here the earlier [volume calculation](EXCEPTIONAL_DEGREES.md) gives the volumes for \(\omega_1\) on \(P\) and \(\omega_2\) on \(Q\), respectively 1080 and 2808. Scale by the sixth power, using \([P:Q]=3\). All other nonzero dominant weights have a strict loss from the polytope count.

This classification also enters a different question. Starting from any of these five characters, the [stretch calculation](E6_STRETCH_TOTALS.md) gives full permutations modulo the center and exactly the zero-total central rotations for **every** \((m-1)\rho+m\nu\), \(m\ge2\). Those stretches are strictly dominant. The five original weights are on walls. The degree table by itself does not determine their permutation groups.

The classification is a project deduction. Besides the earlier results explicitly referenced, the classical inputs include highest-weight polytopes, the Weyl character formula, the vector and middle exterior representations of orthogonal groups and plane Bézout. There is no priority claim.

## Reduction to a few Levi problems

By the [general degree criterion](FACE_NONDEGENERACY_CLASSIFICATION.md), full degree is equivalent to **every proper face polynomial having smooth zero scheme on its torus**, allowing the empty scheme. In particular test every proper subset of simple nodes. The corresponding polynomial, up to a monomial, is the highest Levi character with the retained labels. This follows by retaining only lowerings on those nodes. Testing on the simply connected Levi or on any finite torus cover gives the same answer in characteristic zero. These are all the required tests up to Weyl conjugacy. We never need smooth zeros of the full E6 character itself.

Two nonadjacent nonzero labels would give a singular crossing on their two-node face, so the support consists of one node or two adjacent nodes. A nontrivial irreducible on a connected component has a torus zero since its character is a nonunit in the Laurent ring. With these possible supports only one component of a face can be active.

We will use the \(D_4\) on \(2,3,4,5\), with central node 4, and the \(D_5\)'s obtained by adjoining 1 or 6. Triality lets us put any specified outer node of \(D_4\) at the vector end. In the \(D_5\) containing 1, the vector end is 1, the second node is 3 and the branching node is 4. The spin nodes are 2 and 5. Use the reflected numbering on adjoining 6.

### Chebyshev rank test for singularity

Write \(t_i\) for orthogonal vector letters,
\(x_i=t_i+t_i^{-1}\), and \(T_j(x_i)=t_i^j+t_i^{-j}\).
Then \(T_0=2,T_1=X\), and, for \(j\ge2\), the monic \(T_j\) starts with \(X^j-jX^{j-2}\). In \(D_n\), for an integral vector highest weight with last vector coordinate zero, the sine alternant vanishes identically. The Weyl formula gives, up to a nonzero scalar,
\[
        \frac{\det(T_{E_i}(x_j))}
             {\prod_{j<k}(x_k-x_j)},
\]
where \(E\) is the highest vector weight plus \((n-1,\ldots,1,0)\).

Choose any monic degree \(n\) polynomial \(B(X)\). If the remainders \(T_{E_i}\bmod B\) have rank at most \(n-2\), the character has a singular torus zero. Indeed for distinct roots \(x_j\) of \(B\) the quotient is the determinant of the remainder coefficients. This is a polynomial identity extending to repeated roots. Rank at most \(n-2\) kills that determinant and its whole differential. Every complex root lifts to a nonzero vector letter. In particular repeated roots cause no Vandermonde ambiguity.

Two other tests will be useful.

* If all \(x_i=\pm2\), their logarithmic derivatives all vanish. Thus a zero there is singular. We call such coordinates pinned.
* For vector highest weight \(a e_1\), the exponents are \(N=a+n-1,n-2,\ldots,0\). If \(\lfloor N/2\rfloor+1\ge n\), choose \(n\) distinct \(x_i\) among \(2\cos(2\pi j/N)\). Then \(T_N(x_i)=2\) and every log derivative of this row vanishes. Subtract the constant row to get a singular zero. This applies to all \(a\ge4\) in both \(D_4,D_5\).

## Eliminating supports meeting the central four nodes

### Two positive labels in \(D_4\), or a lone central label

Write \(a\) for the outer label and \(b\) for the central label, allowing zero. All other labels of \(D_4\) are zero. The four exponents are
\[
                  A=a+b+3,\qquad B=b+2,\qquad 1,0.
\]
Odd \(a\) gives a singular zero at the balanced pins \((2,2,-2,-2)\). Simultaneous negation preserves that multiset and acts with sign \((-1)^a\) on the character by parity of the determinant.

Suppose \(a\) even and \(b\ge2\). Set
\[
     d=\lfloor B/2\rfloor,\qquad e=\lfloor A/2\rfloor,\qquad
     T_B=X^{B\bmod2}F(X^2),\quad T_A=X^{A\bmod2}G(X^2).
\]
We have \(d\ge2,\ e\ge d\). Except when \(a=0,b=2\), we have \(e\ge3\). In that range there exist \(u,v\) at which **both** divided differences
\[
                 \frac{F(u)-F(v)}{u-v},\qquad
                 \frac{G(u)-G(v)}{u-v}
\]
vanish, allowing \(u=v\). Then modulo \((X^2-u)(X^2-v)\) the two high rows are in the span of \(1,X\), giving the rank test.

To prove existence, homogenize the two divided differences to degrees \(d-1,e-1\). Their common points at infinity have the form \([\zeta:1:0]\) with \(\zeta\ne1,\ \zeta^d=\zeta^e=1\). In coordinates \((u,w)\) with \(v=1\) the first gradient there is
\[
        \left(\frac{d\zeta^{-1}}{\zeta-1},\,B\zeta^{-1}\right).
\]
The second uses \(e,A\). Since \(A,B\) have opposite parity, \(A/e\ne B/d\), so the intersections at infinity are simple. A common curve would already have affine points. Otherwise Bézout gives \((d-1)(e-1)>d-1\) intersections counting multiplicity, more than can be at infinity.

For \(b=1,\ a>0\) even the rows are \(T_{a+4},T_3,X,2\). Take the two pins \(2,-2\) and the two distinct interior values \(\pm2\cos(2\pi/(a+4))\). The first row is constant there, with zero log derivatives, proving singularity.

For \(b=1,\ a=0\) this is the \(D_4\) adjoint character \(4+e_2(x)\), with \(e_j\) denoting elementary symmetric functions. It has a singular zero at \((2,-2,0,0)\). For \(b=2,\ a=0\), use the \(D_5\) containing 1 instead. By the support restriction the only nonzero label is at 4. The rows there have exponents \(6,5,4,1,0\). Modulo \(X(X^4-5X^2+5)\), one has \(T_5=0,\ T_6=-T_4\). This gives the required rank drop.

We have now excluded every support containing node 4.

### A remaining outer label

In \(D_4\) any remaining positive outer label is a vector label up to triality. Odd values and all values at least four have been excluded. Only two remains. At node 2 this leaves the candidate \(2\omega_2\).

Consider a label two at 3, interchanging ends for a label at 5. The only possible additional positive label is at 1. Let that label be \(c\ge0\).

For \(c=0\), the \(D_5\) containing 1 has vector-coordinate highest weight \((2,2,0,0,0)\). The remainder determinant of rows \(6,5,2,1,0\) gives up to scalar
\[
                (e_2+5)(e_2+6)-5e_1^2-e_1 e_3 .
\]
At \(x=(2,-2,-1,1,1)\) it vanishes with the last three derivatives, hence is singular on the torus.

For \(c>0\) use the same \(D_5\), now with exponents \(N=c+6,5,2,1,0\). Reduce modulo
\[
                X(X^4-5X^2+w).
\]
Already \(T_5\) reduces to \((5-w)X\). We claim there is a complex \(w\) making the remainder of \(T_N\) have degree at most two. This will give rank at most three.

To see the claim put \(T_N=X^{N\bmod2}G(X^2)\) with \(j=\lfloor N/2\rfloor\). For \(N\) even reduce \(G(Z)\) modulo \(Z(Z^2-5Z+w)\) and set the coefficient of \(Z^2\) to zero. For \(N\) odd reduce \(G(Z)\) modulo \(Z^2-5Z+w\) and set the coefficient of \(Z\) to zero. Write \(L=j-2\) or \(j-1\), respectively, so \(L\ge2\). The equation is
\[
    H_L-N H_{L-1}+\text{a linear combination of earlier }H_i=0,
 \qquad H_0=1,\ H_1=5,\ H_i=5H_{i-1}-wH_{i-2}.
\]
This follows by reducing the successive monomials of \(G\). For \(L=2t\) the leading term of the left side is \((-1)^t w^t\). For \(L=2t+1\) the coefficient of \(w^t\) is \((-1)^t(5(t+1)-N)\), by the same recurrence. The parenthesis is \(t-1\) for \(N\) even and \(t\) for \(N\) odd. Thus a nonconstant polynomial supplies a root except possibly at \(N=10\). There \(w=5\) works since \(T_{10}=T_5^2-2\).

This finishes the singular constructions for every support meeting \(2,3,4,5\) except \(2\omega_2\).

## End nodes and verification of all survivors

If just node 1 is active (or dually node 6), use the \(D_5\) containing 1. The vector test excludes all labels at least four. Label two gives the trace-free quadratic
\[
                   h_2(x)-6,\qquad
            h_2(x)=\tfrac12\bigl((\sum x_i)^2+\sum x_i^2\bigr).
\]
It is singular at \((2,2,-1,-1,-1)\). This leaves \(\omega_1,3\omega_1\) and their duals.

For every remaining candidate only three kinds of proper active diagram can occur.

* In \(A\), the active label is at an end, so we need a complete symmetric function \(h_j\), or its dual. These have smooth zeros. For clarity, in \(n\) letters summing the partials gives \((n+j-1)h_{j-1}\), and \(\partial_i h_j=h_{j-1}+x_i\partial_i h_{j-1}\) by the generating series. Vanishing of all derivatives on the torus therefore descends to a contradiction. Homogeneity allows one to work in letters modulo common scaling, and zero letters can simply be omitted when checking restrictions.
* In \(D_4\) the only candidate is node 2, vector label two by triality. The function \(h_2(x)-5\) is smooth at its torus zeros. Indeed if \(l\) letters are unpinned and the other \(4-l\) pins have excess \(d\) of positive over negative signs, a critical point forces each free \(x_i=-p\), with \(p=\sum x_i=2d/(l+1)\). Its value is \(2d^2/(l+1)+3-2l\), never zero.
* In \(D_5\) we need the vector labels one and three at node 1, and label two at a spin node for \(2\omega_2\). We prove smoothness next.

### The vector and trace-free cubic in D5

For the vector \(\sum x_i\) a critical point has every letter pinned. Its value is nonzero since five is odd. For the trace-free cubic the function is
\[
                      h_3(x)-7h_1(x).
\]
For instance expand degree three in \((1-z^2)/\prod_i(1-x_i z+z^2)\). Every free \(x_i\) at a critical point is a root of
\[
                  X^2+h_1(x)X+h_2(x)-7 .
\]
Hence at most two free values are needed, leaving a short exact polynomial check. For every list of five letters made from \(2,-2,X,Y\), substitute into \(h_3-7h_1\). The polynomial and its two partial derivatives generate the unit ideal over \(\mathbb Q\), as verified by the [checker](tools/check_e6_full_volume.py). This test even allows repeated free values. It handles every pin subset and proves smoothness.

### Twice a spin weight in D5

The middle exterior power of the ten-dimensional orthogonal vector representation splits into the two irreducibles with these highest weights. Twice their characters are
\[
           f_\pm=\prod_i x_i+2e_3(x)+6e_1(x)
                       \ \pm\ \prod_i(t_i-t_i^{-1}).
\]
Indeed their sum counts all exterior monomials (choose five singles, three singles and a pair, or one single and two pairs). The difference uses only the weights with all five entries nonzero. Every other weight has a zero coordinate and its multiplicities agree by the outer involution in that coordinate. The all-nonzero weights divide by sign parity between the two Weyl orbits of highest weights.

Exactly one pin gives a nonzero derivative in that log letter. With two or more pins it suffices to test the first three terms for a singularity after the pins are set. For each possible list of pins these terms and the derivatives in the remaining letters generate the unit ideal. This is another small exact test in the checker.

Without pins put \(u_i=(t_i-1)/(t_i+1)\), \(z_i=u_i^2\). All \(u_i\) are finite, nonzero and different from \(\pm1\). Multiply by \(\prod_i(1-z_i)/4\) to get
\[
     B(z)\ \pm\ 256\prod_i u_i,\qquad
     B=63+7e_1+3e_2+3e_3+7e_4+63e_5.
\]
Here the elementary functions use \(z\). At a critical zero the \(z_i B_i\) (subscripts for derivatives) must all agree. For two unequal \(z_i,z_j\), expanding their difference and dividing by \(z_i-z_j\) therefore gives
\[
                    7+3e_1+3e_2+7e_3=0
\]
on the three remaining \(z\) values.

If there are at least three distinct \(z\)'s, select a distinct triple. Keeping the two complementary letters \(v,w\), the last equation holds at each of the three choices of third letter. Its constant and linear coefficients must vanish. This gives \(vw=1,\ v+w=-10/3\). The complementary pair is exactly \(\{-3,-1/3\}\) for every such triple. Four distinct values are impossible by varying the omitted letter among four. For three distinct values the two repeated values must each occur twice and equal \(-3,-1/3\) (a triply repeated value would leave two identical complements). Writing \(X\) for the last \(u\), the equation reduces to
\[
                     (128/3)(X^2\pm6X+1)=0,
\]
with only simple roots. So there is no critical zero.

Finally, with at most two distinct squares, we may set \(k\) of the \(u_i\)'s equal to \(X\) and the other \(5-k\) equal to \(Y\), with \(k=0,1,2\). Individual sign changes merely change which sign to test. Write
\[
        H=B(X^2,\ldots,X^2,Y^2,\ldots,Y^2)
                         \ \pm\ 256 X^kY^{5-k}.
\]
The checker verifies by rational Gröbner bases that \(Y^2-1\) belongs to \((H,H_X,H_Y)\) in each case. This would force an excluded value. These restrictions are necessary for an ambient critical zero, which suffices for the exclusion.

Thus every retained proper face is smooth at its torus zeros for the five listed inputs. Together with the explicit failures, this proves both directions of the classification.

## Exact checks

~~~sh
python tools/check_e6_full_volume.py
~~~

The [checker](tools/check_e6_full_volume.py) uses SymPy over \(\mathbb Q\). It gives reproducible ideal tests for the small remaining polynomial systems in the positive proof. It checks the Cayley substitution, the pinned witnesses and representative Chebyshev remainder identities, including repeated nodes. The unbounded-label parts use the plane intersection and recurrence arguments in the text. Testing finitely many labels is insufficient there.

The generic degree statement concerns the character on its **effective** torus and restores the actual center in the table. A singular zero used to exclude full volume need not itself supply an escape valuation. In particular this argument does not count the degree loss for all excluded weights.
