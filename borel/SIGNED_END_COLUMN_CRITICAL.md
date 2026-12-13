# Irreducibility of the last signed exterior critical divisors

## The result and a criterion

Let \(n\ge3\). Take the ordinary \(k\)-th exterior vector representation in B or D and the primitive exterior representation in C. For \(k=n-1\) in B, C, D, and for \(k=n\) in B, C, the logarithmic critical determinant is irreducible and reduced on the vector torus and also on the simply connected torus. The same follows on the effective torus by finite étale descent. In B the top column is the integral highest weight \(2\omega_n\). The two constituents of the middle orthogonal exterior power in D are outside this statement. In rank three use the vector frame also for \(D_3\).

The proof is a project deduction for the fixed [Springer–Cayley torus formula](https://arxiv.org/abs/1701.01538). It uses only three derivatives of a symmetric multiaffine polynomial at the positive endpoint. In particular no deformation to a general character is being assumed. Irreducibility by itself does not count folds sharing the same target.

Use \(x_i=t_i+t_i^{-1},\ y_i=t_i-t_i^{-1}\). For any symmetric multiaffine \(f(x)\) write \(f_i,f_{ij}\) for its ordinary partial derivatives, with \(f_{ii}=0\). The logarithmic gradient has entries \(y_i f_i\) and determinant of its derivative
\[
 J=\det\left(\operatorname{diag}(x_i f_i)
          +\operatorname{diag}(y_i)(f_{ij})\operatorname{diag}(y_i)\right).
\]
This is a polynomial in \(x\). In the determinant one may move the right-hand \(y\) diagonal to the left and replace \(y_i^2\) by \(x_i^2-4\), by conjugation on the dense open of units.

Evaluate at \(x=(2,\ldots,2)\) and put
\[
 D=f_1,\quad A=f_{12},\quad C=f_{123},\quad
 r=D/A-2,\quad g=C/A,\quad a=1-(r+2)g,\qquad c=(2-r)/r .
\]
Here the letters \(C,D\) in formulas denote numbers. Assume
\[
 AD\ne0,\quad r>0,\quad r\ne4,\qquad
 a(a-c)\big(3a-2(n-1)(a-c)\big)\ne0 .                    \tag{1}
\]
Then the irreducibility and reducedness statements hold. The inequality \(r>0\) is just a convenient restriction on the parameters here. Importantly \(r=2\) is admissible.

## A high-multiplicity intersection with only one local component

Let one coordinate equal \(t\) in \(x\)-space, and all others equal \(2\). We call these the axis tests. Direct substitution gives
\[
                             J=tD\,\big(2A(t+r)\big)^{n-1}.              \tag{2}
\]
This has degree \(n\), the full possible degree in that single coordinate. Indeed a determinant term using its diagonal takes at most one power there and one from every remaining row. Otherwise the two incident off-diagonal entries contribute together at most two powers and the other \(n-2\) rows at most one each. Thus **every polynomial factor retains its degree in each axis test**.

The simple point \(t=0\) singles out one factor. We claim that the point \(t=-r\), of multiplicity \(n-1\) on the line, also lies on a unique simple *factor*, which accounts for the whole intersection multiplicity there. We prove the stronger assertion that the tangent cone of the full equation there is irreducible.

Take \(x_n=-r+w,\ x_i=2+u_i\) for \(i<n\). Eliminate the last diagonal entry \(-rD\) at the central point by Schur complement. For distinct \(i,j<n\), \(f_{ij}/A\) specializes to \(a\). Also \(f_{in}=A\) there, and
\[
              \frac{y_n^2 f_{in} f_{jn}}{x_n f_n A}
              =\frac{r^2-4}{-r(r+2)}=c
\]
at this point, with the same expression for \(j=i\). After dividing the complementary matrix by \(2A\), its initial diagonal terms are
\[
                w+a\sum_{j\ne i,\ j<n}u_j-2c u_i.
\]
The off-diagonal entries to first order are \(2(a-c)\sqrt{u_i u_j}\). This shorthand is legitimate on substituting \(u_i=v_i^2\) and taking local square roots \(y_i=v_i\sqrt{4+v_i^2}\), with \(w\) of weight two. The determinant returns a polynomial in the \(u_i\) at this order.

Put \(W=w+a\sum_{i<n}u_i\), \(L_i=W-3a u_i\). The initial matrix is a diagonal matrix with entries \(L_i\) plus a rank-one correction. Thus the candidate initial form, up to a unit, is
\[
                \prod_{i<n} L_i
           +2(a-c)\sum_{i<n}u_i\prod_{j\ne i,\ j<n} L_j.           \tag{3}
\]
It is nonzero since its restriction to \(u=0\) is \(w^{n-1}\). Dehomogenize at \(W=1\) and use \(z_i=-3a u_i\). The coefficient of each squarefree monomial of degree \(j\) is
\[
                   1-jb,\qquad b=\frac{2(a-c)}{3a}.
\]
This symmetric multiaffine polynomial has full total degree \(n-1\), since \(1-(n-1)b\ne0\). In any factorization its variables partition among irreducible factors by additivity of individual degrees. The partition is invariant under the full symmetric group. Thus there is either one factor, or every variable occurs separately. Separate linear factors with constant term one would force \(1-2b=(1-b)^2\) since there are at least two variables. This contradicts \(b\ne0\). Rehomogenization introduces no \(W\) factor by the total-degree check. The tangent cone (3) is irreducible, proving the local assertion.

## Bringing the two axis points into the same factor

Allow two coordinates \(x,y\) to vary, pinning all others to \(2\). Each pinned position contributes, up to nonzero scale,
\[
             G(x,y)=r+2+(x-2)+(y-2)+g(x-2)(y-2).
\]
The remaining two-by-two determinant is, up to nonzero scale,
\[
 B_r(x,y)=xy(y+r)(x+r)-(x^2-4)(y^2-4)
        =rxy(x+y)+r^2xy+4(x^2+y^2)-16.                    \tag{4}
\]
For \(r\ne2\) this cubic is irreducible over \(\mathbb C\). A linear factor would have to be vertical, horizontal or \(x+y=t\) by its leading term. Substitution in the first two possibilities requires \(r=2\). In the last case it requires \(t=\pm2\) and \(rt+r^2=8\), giving \(r=2\) or \(4\) when positive. On \(y=2\),
\(B_r=2(r+2)x(x+r)\).
Consequently some global factor restricts to a multiple of this cubic and must contain both axis points on *both* axes. The local uniqueness proved above and the simple zero at the other point force all axis zeros into the same global factor by varying the pair. No further nonconstant factor is possible by the degree preservation in (2). The simple zero gives multiplicity one.

### The exceptional slice \(r=2\)

Here
\[
                   B_2=2(x+2)(y+2)(x+y-2).
\]
The last factor links the zero points across axes. The pinned factor \(G=x+y+g(x-2)(y-2)\) links all the \(-2\) points across axes. Indeed it is irreducible, including the linear case \(g=0\), since a separated product in \(x,y\) would force \(4g=1\), contradicting \(a\ne0\). Since \(n\ge3\) there is at least one pinned position. If the two global factors so obtained differ, call the one consuming the zeros \(L\). It has degree one in every variable by (2) and local uniqueness at both points. Its restriction to every two-coordinate slice is a scalar times \(x+y-2\) by degree and (4).

Now use three coordinates \(x,y,z\), pinning all others as before, and put \(z=-2\). On this slice \(L\) at \(x=2\) is a nonzero multiple of \(y-4\). We compare all factors of the actual determinant. The \(z\) position gives \(G(x,y)\). The two-by-two determinant on \(x,y\) comes from partials proportional to \(y-2,x-2\) with the same nonzero multiplier \(1-4g\). It is therefore proportional to
\[
                       (x-2)(y-2)(x+y+2).
\]
Every further pinned factor, evaluated at \(x=2\), is proportional to \(G(y,-2)=(1-4g)(y-2)\), and \(G(2,y)=y+2\). Remove \(x-2\), which cannot divide \(L\) on this slice. All remaining factors specialize at \(x=2\) to nonzero polynomials with roots among \(2,-2,-4\). Their product cannot be divisible by \(y-4\). This contradiction proves irreducibility also in this case.

## Lifting the critical hypersurface

To restore torus coordinates, each endpoint \(x_i=\pm2\) must admit a transverse smooth intersection with \(J=0\) away from all other endpoints. For the positive endpoint, start at the zero point of another axis in (2). Vary all remaining pinned coordinates away from endpoints, solving for that axis variable by its simple zero. For the negative endpoint when \(r\ne2\), take \(x=-2\) on the two-coordinate slice. The only two roots of \(B_r(-2,y)\) are \(0,-r\), both simple. At least one avoids \(G(-2,y)=0\), since this is a polynomial of degree at most one and \(G(-2,2)=r-2\ne0\). Again solve for \(y\) and move away from any other endpoints.

For \(r=2\) use the three-coordinate slice just computed and the simple factor \(x+y+2\). Along this line \(G(x,y)\) is generically nonzero, since it becomes \(-2+g(x-2)(y-2)\). Any extra pinned factor, after scaling, has form
\[
                  (1-4g)(x+y-4)+d'(x-2)(y-2)
\]
for a constant \(d'\). This follows by expanding the pinned partial from \(x=y=2,\ z=-2\) using symmetry and multiaffinity. It is generically nonzero on the line since \(1-4g\ne0\). Thus there is a transverse point for \(z=-2\), and the same deformation works. Permutation handles every index.

On the connected open avoiding singularities and endpoints, a transverse positive loop flips precisely the chosen square root \(y_i\) of \(x_i^2-4\). A negative loop does the same and negates the extra square root of \(\prod_j(x_j+2)\). The latter, given by \(\prod_j(1+t_j)/U\) with \(U^2=\prod_j t_j\), labels the Spin lifts. Paths between loop bases do not change the sign operations, which commute. Thus even the full lift is connected and irreducible there. The coordinate covers are finite flat and étale generically above this divisor, so no vertical or repeated component occurs. For instance the finite flat algebra over the integral divisor injects into its generic fiber, which here is a field. This completes the criterion.

## Substituting the actual character

For the exterior column use
\[
 f=[z^k]P(z)\prod_i(1+x_i z+z^2),\qquad
 P(z)=1+z,\ 1-z^2,\ 1
\]
in B, C, D respectively. This is the exterior generating series with the standard symplectic contraction correction. The three derivatives \(D,A,C\) have the uniform form
\[
 D_j=[z^{k-j}]P(z)(1+z)^{2(n-j)},\qquad j=1,2,3.
\]
They give the following parameters. In particular \(D_1,D_2>0\).

| Type | \(k\) | \(r\) | \(g\) |
|---|---|---|---|
| B | \(n\) | \(2(n-1)/n\) | \((n-1)/(2(2n-3))\) |
| B | \(n-1\) | \(2(n^2-2n+3)/((n-2)(n+1))\) | \(n(n-3)/(2(n-2)(2n-3))\) |
| C | \(n\) | \(2(n-2)/(n+1)\) | \(n/(2(2n-3))\) |
| C | \(n-1\) | \(2(n^2-3n+5)/((n-2)(n+2))\) | \((n-3)(n+1)/(2(n-2)(2n-3))\) |
| D | \(n-1\) | \(2(n^2-3n+3)/(n(n-2))\) | \((n-3)(n-1)/(2(n-2)(2n-5))\) |

Substitution gives (1) throughout. One exact arithmetic certificate is to take each rational function
\[
        r-4,\quad a,\quad a-c,\quad 3a-2(n-1)(a-c).
\]
Cancel over \(\mathbb Q(n)\). Neither numerator nor denominator has an integer root at least three in any row. These are single-variable checks of degrees at most six, also testable by divisors of the nonzero constant terms after removing powers of \(n\). Positivity of \(r\) is immediate. Testing \(r-2\) gives precisely \(B_5,k=4\) and \(C_3,D_3,k=2\).

Run the [independent checker](tools/check_signed_end_column.py) with assertions enabled.

~~~sh
sage -python tools/check_signed_end_column.py
~~~

It computes the rational parameters directly from binomial ratios and performs the all-rank integer-root tests. As separate controls I checked full determinants from the original character in every row for ranks three and four and also at the exceptional \(B_5,k=4\) slice. The script directly factors over \(\mathbb Q\), tests a smooth rational zero (ruling out conjugate absolute factors), expands the tangent cone by truncated convolution, and checks the negative endpoint transversality. All checks passed. Only the univariate rational-function checks enter the proof.
