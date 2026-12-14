# Vector arrival at a multiple of a half-spin weight

**Project deduction.** In type \(D_n\), \(n\ge4\), let \(S\)
be either half-spin weight, \(V=\chi_{\omega_{\rm vec}}\)
the vector character, \(d\ge1\), and
\[
 H=\chi_{dS},\qquad
 X=VH-\chi_{dS+\omega_{\rm vec}},\qquad
 m=d/2 .
\]
Work on the complex weight torus. Write \(x_i=t^{e_i}\) for
the vector letters in the usual orthonormal frame and \(D_i\)
for log differentiation in \(x_i\). They are local coordinates
up to an étale cover. At a point with \(H\ne0\) put
\(\tau_i=D_i\log H\). Suppose
\[
                D^2\log H=0,\qquad X=0,\qquad DX=0 .          \tag{1}
\]
Then each \(\tau_i\ne\pm m\). Moreover, if the moment is real,
there must be coordinates with \(|\tau_i|<m\) and coordinates
with \(|\tau_i|>m\). In particular (1) is impossible for a
vertex moment or for the second D5 moment in §2 below.
No genericity of the letters, regular semisimplicity or
nonvanishing of \(V\) is assumed.

## 1. The two-term identity

Put \(u_i=x_i+x_i^{-1},\ v_i=x_i-x_i^{-1}\), so
\(V=\sum_i u_i\). We claim
\[
               (d+n-1)X/H=mV-\sum_i v_i\tau_i .              \tag{2}
\]
Inverting the last vector letter interchanges the spin weights.
Thus take \(S=(1,\ldots,1)/2\) and
\(\rho=(n-1,n-2,\ldots,0)\). Write
\(A_\xi=\sum_{w\in W}\det(w)t^{w\xi}\),
\(A=A_\rho\), \(F=A_{\eta}=AH\), \(\eta=dS+\rho\).
The only inputs are the Weyl character and denominator formulas.

In \(V F=\sum_{i,\pm} A_{\eta\pm e_i}\) all terms with two
equal coordinates vanish by antisymmetry. Only \(F_+\) and
\(F_-\), corresponding to \(+e_1\) and \(-e_n\), remain.
Both shifts are regular, including \(m=1/2\). Thus
\(F_+=A\chi_{dS+\omega_{\rm vec}}\) and \(F_-=AX\).
The same signed sum with coefficient \(\pm\eta_i\) gives
\[
      \sum_i v_i D_i F=(m+n-1) F_+-m F_- .
\]
Indeed differentiate a weight monomial before multiplying by
\(x_i-x_i^{-1}\), then reindex the signed coordinate by \(w^{-1}\).
The denominator satisfies \(A=\mathrm{const}\cdot
\prod_{i<j}(u_i-u_j)\), and
\[
             \sum_i v_iD_i A/A
                 =\sum_{i<j}(v_i^2-v_j^2)/(u_i-u_j)
                 =(n-1)V .
\]
Substitution gives (2). Cancellation in the rational function
field proves the identity on the whole open \(H\ne0\), including
collisions.

An independent check uses \(\Delta=\sum D_i^2\) on the Weyl
numerator. The two shifted eigenvalues minus \(\|\eta\|^2+1\)
are \(2(m+n-1)\) and \(-2m\). Applying
\(\Delta-\|\eta\|^2-1\) to \(V F\) gives exactly
\(2\sum v_iD_i F\) by the product rule, recovering both
coefficients and the factor \(d+n-1\).

At a point of (1), the ratio \(X/H\) has a stationary zero
and all \(D_j\tau_i\) vanish. Differentiating (2) gives
\[
            m v_i=\tau_i u_i,\qquad
            u_i\ne0,\qquad
            \left(\tau_i/m\right)^2=1-4/u_i^2 .              \tag{3}
\]
The inequality follows from \(u_i^2-v_i^2=4\). In particular
no entry can be \(\pm m\). Substituting back into (2) gives
\[
                             \sum_i 1/u_i=0 .                 \tag{4}
\]
These deductions also apply to a stationary zero of the arrival
multiplied by a unit, or divided by \(H\).

## 2. D5 with the E7 numbering

On the diagram \(1,2,3,4,5\) of E7 take \(1\) as vector end,
\(4\) as trivalent node and \(2\) as the active spin end.
Use fundamental weights **of the retained D5** in the next
formula. The two spin weights at \(2,5\) can be taken as
\((1,1,1,1,\pm1)/2\), and
\(\omega_4=(1,1,1,0,0)\). For \(S=\omega_2\) and
\(H=\chi_{dS}\), (1) is impossible at either of the following
moments up to the D5 Weyl group.

* At a vertex all coordinates have absolute value \(m\),
  excluded by (3).
* At \(3d(\omega_4+3\omega_5)\) the absolute values divided by
  \(m\) are \(15,15,15,9,9\). By (3), the numbers \(2/u_i\)
  are respectively signs times \(i\sqrt{224}\) or
  \(i\sqrt{80}\), where \(i\) here is the imaginary unit.
  Their sum cannot vanish by the irrational ratio
  \(\sqrt{14/5}\), since the first multiplicity is odd.
  This contradicts (4).

Thus the local test in [the equal-height analysis](E7_ALL_LOCAL.md),
§8, excludes these moment possibilities **whenever** the
first arrival is the indicated vector correction and is
required to have a stationary zero. The local identity
treats the two moments as inputs. It does not derive an
inventory of possible ambient orders.

## 3. A second obstruction, including collisions

Here is a stronger way to exclude the second moment without
the radical comparison. From the eigenvalues of \(AH\) and
\(A\), division by \(AH\) at a flat log Hessian gives
\[
       \sum_i\tau_i^2+
       2\sum_{i<j}\frac{v_i\tau_i-v_j\tau_j}{u_i-u_j}
                      =n m^2+n(n-1)m .                      \tag{5}
\]
Each quotient individually extends across its collisions.
Indeed the numerator vanishes at \(x_i=x_j\) and at
\(x_i x_j=1\) by the two root reflections of these indices.
The denominator is a unit times the product of the two local
factors, each simple. This argument works also on the weight
torus because the reflection fixes every point where its
root character is one. At the intersection the factors are
still relatively prime.

Write \(w_i=2/u_i\). For distinct \(u_i,u_j\), (3) gives
\(m(1+w_i w_j)\) for that quotient. For \(u_i=u_j\)
with \(v_i\ne0\), differentiate numerator and denominator
in the \(i\)-th log direction. The value is
\(u_i\tau_i/v_i=m\) by (1) and (3). For \(u_i=u_j=\pm2\),
hold \(x_j\) fixed and vary \(x_i\) on the log scale by \(t\).
Then \(v_j=0,\ v_i=O(t)\) and \(\tau_i=O(t^2)\)
by (1) and (3), while \(u_i-u_j\) has order two.
This quotient is zero.

Substitute in (5), using \(\sum w_i=0\) and
\(\tau_i^2=m^2(1-w_i^2)\). The resulting equation is
\[
    (m+1)\sum_i w_i^2+
      2\sum_{\substack{i<j\\u_i=u_j}}
          (1+\mathbf1_{v_i=0})w_i^2=0 .                     \tag{6}
\]
For a real moment all \(w_i^2\) are real and nonzero by
(3). If the absolute values of the entries of \(\tau\)
are all below \(m\), or all above \(m\), every term of
(6) has the same strict sign. This proves the broader
assertion, with no claim of sufficiency for mixed sizes.

## 4. Related type A calculation

For a rectangular Schur character \(H=s_{(d^k)}\) on
\(N>k\) letters use \(\tau_i=D_i\log H\) for the homogeneous
polynomial, of total moment \(kd\). The identical argument
for the defining arrival gives
\[
       (d+k)\left(e_1-\frac{s_{(d^k)+(1,0,\ldots,0)}}H\right)
                         =d e_1-\sum_i x_i\tau_i .           \tag{7}
\]
Indeed the only surviving shifts of the descending exponents
\(\lambda_i+N-i\) are at rows 1 and \(k+1\), with coefficients
\(d+N-1\) and \(N-k-1\). The Vandermonde denominator contributes
\((N-1)e_1\). At a stationary zero with flat log Hessian,
each \(x_i(d-\tau_i)=0\), impossible by the total moment.
On determinant-one letters the same conclusion holds by
homogeneity. A stationary zero on that torus is stationary
in the radial direction too, and the radial log Hessian rows
vanish identically. This verifies the end attachment without
any distinctness condition. For an arbitrary Pieri product
there may be more than two surviving shifts with different
coefficients. In that case the weighted numerator derivative
does not directly compute the unweighted correction.

## 5. The actual other-spin arrival in E7

In the E7 face on \(1,2,3,4,5\), the omitted node \(6\)
attaches at **node 5**, the other spin end. Thus the vector
test above does not by itself settle this attachment. We now
write
\[
  S=(1,1,1,1,1)/2,\qquad S'=(1,1,1,1,-1)/2,\qquad
  H=\chi_{dS},\qquad
  X_{\rm spin}=H\chi_{S'}-\chi_{dS+S'} .
\]
The vector letters \(x_i\) and \(m=d/2\) remain as above.

**Vertex theorem.** If \(H\ne0,\ D^2\log H=0\), and
\(\tau=D\log H\) is a vertex of the \(dS\) polytope, then
\(X_{\rm spin}\ne0\). Thus even vanishing of this arrival
is impossible, before asking for its stationary derivatives.

We use the quadratic tensor Casimir twice. The vector tensor
identity will restrict the letters at a flat vertex. The
other-spin tensor identity will then compute the value of the
arrival from data of order at most two. This avoids any
assumption of distinct letters.

### Tensor identities and their diagonal entries

For either minuscule module \(U\), with highest weight \(\omega\),
use on \(U\otimes V_{dS}\) the operator
\[
  \Omega=\sum_i H_i\otimes H_i
        +\sum_{\alpha} E_\alpha\otimes E_{-\alpha}.
\]
Here \(H_i\) is the orthonormal Cartan basis and root vectors
are dual for opposite roots, with
\([E_\alpha,E_{-\alpha}]=H_\alpha\) for root length squared
two. The sum is over all roots. The scalar on a summand of
highest weight \(dS+\gamma\), with \(\gamma\) a weight of \(U\),
is
\[
                    \ell_\gamma
            =(dS,\gamma)+(\rho,\gamma-\omega).                \tag{8}
\]
Indeed twice \(\Omega\) is the total quadratic Casimir minus
the two separate ones, by expanding the tensor action.
The Casimir is central by invariance of the dual-basis tensor,
and on a highest vector of weight \(\xi\) gives
\((\xi,\xi+2\rho)\) by commuting raising operators to the right.
The equal lengths of the minuscule weights give (8).

To see the summands directly, multiply \(A_{dS+\rho}\)
by the minuscule orbit sum. The result is
\(\sum_\gamma A_{dS+\rho+\gamma}\). The vector case was
computed in §1. In the other-spin case the signs of \(\gamma\)
have an odd number of minus signs. A minus immediately before
a plus produces two equal coordinates and zero alternant.
All remaining shifts are regular dominant, with the last
\(k=1,3,5\) signs negative. Thus each summand occurs once.
These arguments include \(d=1\).

Let brackets at a weight \(\nu\) of \(U\) mean the diagonal
matrix entry in that weight line followed by the partial
trace against \(t\) on \(V_{dS}\), divided by \(H(t)\).
At a point of flat log Hessian we have
\[
 \begin{split}
    \langle\Omega\rangle_\nu&=(\nu,\tau),\\
    \langle\Omega^2\rangle_\nu&=(\nu,\tau)^2+
         \sum_{(\nu,\alpha)=1} q_\alpha,\\
    q_\alpha&=\operatorname{tr}_{V_{dS}}
          (t E_{-\alpha}E_\alpha)/H(t)
          =\frac{(\alpha,\tau)}{t^\alpha-1}.                 \tag{9}
 \end{split}
\]
For the square, the Cartan contribution follows from
\(D_iD_jH/H=\tau_i\tau_j\). The only other returning products
are opposite roots. Their coefficient on a minuscule weight
is one when the lowering acts and zero otherwise, by the
length-one root string. Cyclicity of the trace and the root
commutator give the last identity. When \(t^\alpha=1\),
the trace is regular since \(H\ne0\), and its value is
**zero** by differentiating
\((t^\alpha-1)q_\alpha=(\alpha,\tau)\) in a transverse direction
and using flatness. This resolves the possible collision
denominators in (9).

### Vector constraints at a vertex

Rotate by the D5 Weyl group so \(\tau=m(1,1,1,1,1)\).
In particular \(x_i x_j\ne1\) for \(i\ne j\) by the
commutator identity for \(e_i+e_j\). Put
\[
                   y_i=x_i^{-1},\qquad
                   w_{ij}=\frac{y_i y_j}{1-y_i y_j}.
\]
The two vector eigenvalues (8) are \(m,-m-4\).
Use \(\Omega^2+4\Omega-m(m+4)=0\) in the diagonal line
\(\nu=e_i\). For \(e_i-e_j\) the trace in (9) vanishes
even at equal letters. For \(e_i+e_j\) it is \(2m w_{ij}\).
The resulting five equations are
\[
                       \sum_{j\ne i} w_{ij}=0 .               \tag{10}
\]
We next show that (10) forces
\[
                              e_2(x)=-10/3 .                  \tag{11}
\]

Multiply (10) by \(x_i-x_i^{-1}\), then by
\(x_i^2-x_i^{-2}\), summing over \(i\) in each calculation.
For an unordered pair the first contribution is \(y_i+y_j\).
The second is \(x_i/x_j+x_j/x_i+y_i^2+y_j^2\).
Thus
\[
                 \sum_i y_i=0,\qquad \sum_i y_i^2=5/4 .
\]
Write \(b=e_3(y),\ c=e_5(y)\). Dividing row \(i\) by \(y_i\)
and clearing its four denominators gives, with \(z=y_i\),
\[
  0=e_1(\widehat y_i)-2z e_2(\widehat y_i)
      +3z^2 e_3(\widehat y_i)-4z^3 e_4(\widehat y_i),
\]
where the hat omits that letter. Using \(e_2(y)=-5/8\)
and dividing by the nonzero \(z\) shows that every \(y_i\)
is a root of
\[
                3z^4+z^2/8-(3b-4c)z-1/4=0.                \tag{12}
\]
The four roots counted with multiplicity have sum zero,
sum of squares \(-1/12\) and product \(-1/12\).

Four distinct \(y_i\) values would leave one repeated value
zero by the two sum conditions. Five are impossible. Suppose
there are three distinct values \(a,b_0,c_0\).

* For multiplicities \(3,1,1\), the fourth quartic root is
  \(2a\). The square sums give \(a^2=-2/3\), and
  \(b_0c_0=6a^2-5/8\). The quartic product would be \(37/6\).
* For multiplicities \(2,2,1\), put \(s=a+b_0\). The singleton
  is \(-2s\) and the fourth root is \(s\). The square sums
  give \(s^2=-17/72,\ ab_0=-2/3\), hence product \(-17/54\).

Both contradict (12). A single value is excluded by the zero
sum, and multiplicities \(4,1\) contradict (10) at the
singleton. We are left with \(a,a,a,b_0,b_0\), with
\(b_0=-3a/2,\ a^2=1/6\). This yields
\(3/a^2+6/(ab_0)+1/b_0^2=-10/3\), proving (11).

### The other-spin projector

The three eigenvalues (8) are
\[
        \ell_1=3m/2,\qquad
        \ell_3=-m/2-3,\qquad
        \ell_5=-5m/2-10.
\]
Put \(A_0=2m+3,\ B_0=4m+10\), their respective gaps from
\(\ell_1\), and \(L=\ell_1-\Omega\). The operator
\(L(A_0+B_0-L)\) is zero on the highest summand and
\(A_0 B_0\) on each other one. Its total trace against \(t\)
divided by \(H\) is consequently \(A_0B_0 X_{\rm spin}/H\).

For a spin weight \(\nu\) let \(I\) index its \(k\) negative
signs. Equations (9) give
\[
 \begin{split}
   \langle L\rangle_\nu&=m(k-1),\\
   \langle L^2\rangle_\nu&=m^2(k-1)^2+
       2m\left(\binom k2+\sum_{\rm same}w_{ij}\right).
 \end{split}
\]
The last sum runs over unordered pairs with equal signs.
Indeed two positive signs give \(2m w_{ij}\), two negative
signs \(2m(1+w_{ij})\), and unequal signs give zero.
By (10) the sum over all pairs vanishes, and the internal
sums of \(I\) and its complement are equal, by comparing
the two sums of rows. The diagonal values of
\(L(A_0+B_0-L)\) are therefore
\[
 \begin{array}{c|c}
 k&\text{value}\\ \hline
 1&0\\
 3&2m B_0-4m w_{ij},\quad \{i,j\}=I^c\\
 5&2m(4m+16).
 \end{array}
\]
Since \(t^\nu=t^S\prod_{l\in I}y_l\), summing these
values with the spin weight factors gives
\[
  \frac{A_0 B_0 X_{\rm spin}}
       {2m H\, t^S \prod_l y_l}
       =B_0 e_2(x)-2\sum_{i<j}x_i x_j w_{ij}+4m+16
       =B_0 e_2(x)+4m-4 .                                  \tag{13}
\]
Here \(x_i x_j w_{ij}=1+w_{ij}\) and there are ten
pairs. Substitution of (11) gives
\(-(28m+112)/3\), nonzero for \(d>0\).
This proves the vertex theorem.

The theorem uses only flatness, the specified vertex moment
and nonvanishing of the top character. It does not transfer
the vector-arrival hypothesis of §1 to a spin attachment.
The nonvertex moment in §2 for the **spin** attachment has
not been excluded by this computation.

## 6. Direct character check excluding the flat vertex itself

In fact no \(d\ge1\) admits a flat log Hessian with a vertex
moment in this D5 half-spin problem, **irrespective of the
arrival**. We give a different test of the \(3+2\) configuration
after (10). It uses the finite character, independently of
the other-spin tensor projector.

Write \(F_d=t^{-dS}H\) as a polynomial in \(y_i=x_i^{-1}\).
We claim coefficientwise
\[
   0\le F_d\le F_\infty:=\prod_{i<j}(1-y_i y_j)^{-1},
   \qquad F_\infty-F_d
       \text{ has no terms of total degree below }2d+2 .       \tag{14}
\]
Indeed, in a PBW ordering the lowering operators for differences
\(e_i-e_j\) may be placed to act first on the highest vector,
which they kill. Ordered monomials of the other negative roots,
with drops \(e_i+e_j\), span, giving the coefficient bound.
For agreement in low degrees use the Weyl numerator directly.
Set \(j=0,1,2,3,4\) in the columns. Then
\[
 \frac{F_d}{F_\infty}=
 \frac{\det(y_i^j+y_i^{d+8-j})+\det(y_i^j-y_i^{d+8-j})}
             {2\det(y_i^j)} .                                \tag{15}
\]
In fact the two determinants in the numerator project to
even sign choices after factoring out the top monomial
and scaling rows by \(y_i^4\), while the denominator uses
\(u_i-u_j=(x_i-x_j)(1-y_i y_j)\). Expand by columns.
The unshifted term gives one and the other terms are polynomial
alternant quotients from even nonempty sets of shifted columns.
The smallest total degree shift is \(d+(d+2)\). This proves
(14), including at collisions by polynomial continuity.

At our proposed point, \(y=(a,a,a,-3a/2,-3a/2)\) up to
permutation, \(a^2=1/6\). Let \(E\) be log differentiation
scaling the last two letters together. The vertex moment and
flat Hessian imply \(E F_d=E^2 F_d=0\). But (10) gives
\(E F_\infty=0\) and
\[
 E^2 F_\infty=
       \left(4\frac{24}{25}-6\frac4{25}\right)
           \left(\frac65\right)^3\left(\frac45\right)^6
           \frac85>2.
\]
Here the products within the last block equal \(3/8\) and the
six cross-block products equal \(-1/4\). Each absolute pair
product is at most \(3/8\). In degree \(2r\) the product series
comes from \(\binom{r+9}9\) choices of pair multiplicities.
By (14) this gives an absolute tail bound for \(d\ge26\),
\[
     |E^2(F_\infty-F_d)|
         \le\sum_{r\ge27}4r^2\binom{r+9}9(3/8)^r<2 .
\]
For the strict inequality use the first term divided by
one minus the ratio \(3(r+1)(r+10)/(8r^2)\) at \(r=27\),
since this ratio decreases.

For \(1\le d\le25\) a short exact test gives \(E F_d\ne0\).
In (15) put \(y=a(1,1,1,z,z)\). For each even shift set
\(I\) let \(e_j=d+8-j\) on \(I\), \(e_j=j\) elsewhere.
The corresponding summand after confluent evaluation is
\[
   6^{-(\sum_j e_j-10)/2}
      \frac{\det\big(1,\ e_j,\ \binom{e_j}2,\
                  z^{e_j},\ e_j z^{e_j-1}\big)_{\rm columns}}
           {(z-1)^6}.
\]
The first three rows are Taylor coefficients at one, the
last two at \(z\), and the denominator is the same determinant
for the ordinary exponents. At \(z=-3/2\), the derivative
\(z\,d/dz\) of the sum is nonzero in all 25 cases. This
suffices by \(E F_\infty=0,\ F_\infty\ne0\).

Run the [standard-library checker](tools/check_e7_all_local_spin.py).

~~~sh
python -B tools/check_e7_all_local_spin.py
~~~

It sums the five-row determinants over permutations with
rational arithmetic and checks the tail inequality. It also
tests the quartic products and evaluates the projector in
(13) directly at the two-block tuple for three \(m\)'s,
sufficient since the identity before dividing by \(2m\)
is quadratic in \(m\).
