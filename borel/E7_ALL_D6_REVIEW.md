# Independent check of the D6 angular branch and its E7 contribution

We recover degree **342** in [the half-spin argument](E7_ALL_D6.md)
by intersecting a curve with a septic in projective space. We also
check the motion and Weyl stabilizer using an algebraic point in
characteristic zero. The E7 conclusion
\(\deg B_{\omega_2}\ge170856\) is a lower bound. These are project
deductions using the Weyl character formula, basic intersection
degrees for curves and local analytic inversion.

## 1. Model and generic number of critical points

Use the notation \(c=(-4,1,1,1,1,1,1)\),
\(S=\{t^c=1\}\), \(y_j=t_j+t_j^{-1}\),
\(z_j=t_j-t_j^{-1}\). Put \(r_j=y_j/z_j\),
\(R=\sum c_jr_j\). The map to \(\mathbb P^6\) is \(t\mapsto[y]\).
For the D6 letters \(s_i\) define \(u_i=(s_i-1)/(s_i+1)\),
\(v=\prod u_i\). The spin product formula
\(H=(1+v)\prod(s_i^{1/2}+s_i^{-1/2})/2\) gives
\(2D_i\log H=(u_i+v/u_i)/(1+v)\), which is \(y_i/y_0\)
on putting \(t_0^2=1/v,\ t_i=u_i t_0\). The common sign of
\(t\) and the simultaneous inversion are precisely the two
square-root choices and the two common signs of \(s\) over
the D6 root torus. In particular their combined order four
is not a degree multiplier on the angular **image**.

Where all \(z_j\ne0\) and \(y\ne0\), differentiating in log
coordinates identifies the critical equation with \(R=0\)
and its kernel with \(r\). Since
\(D_jr_j=-4/z_j^2\), the nonzero kernel derivative in §3
gives ordinary folds on a dense open once irreducibility is
known. Here is a check of that step. Over the first five
letters let \(P=t_0^4/(t_1t_2t_3t_4)\),
\(C=4r_0-\sum_{i=1}^4r_i\). For \(t_5t_6=P\) one gets
\[
                 r_5+r_6=\frac{2(P^2-1)}
                                    {(t_5^2-1)(t_6^2-1)} .
\]
Solving it equal to \(C\) recovers both \(t_5+t_6\) and
\(t_5-t_6\) by square roots of
\((P\pm1)^2-2(P^2-1)/C\). At generic \(P=1\) the
minus radicand has a simple zero and the plus one equals 4.
At generic \(P=-1\) the reverse holds. At both loci \(C\) is
generically finite and nonzero, since one can approach
\(t_1=1\) at fixed \(P\) while the other three letters
stay general away from their poles. Hence the generic extension has degree four, giving
one horizontal component. For a positive-dimensional last-letter
fiber one must have \(P^2=1\) and \(C=0\), a locus of codimension
two since \(C\) is nonconstant on both product levels. Even with
a one-dimensional fiber it cannot give an extra component.

The image closure \(D\) is thus an irreducible hypersurface.
For a general point of \(D\) the tangent images of all its
general folds are its tangent hyperplane. The conormal in the
\(y\)-coordinates is \([c_j/z_j]\), so for projective representatives
\(Y,N\) of point and conormal the squares of the two scale
factors are determined by
\[
                 a^2 Y_j^2 - b^2 c_j^2/N_j^2=4 .
\]
Indeed the \(y_j^2\) are not all equal at the point of §3 and
therefore not all equal generically. The two scale signs give
exactly the four distinct lifts. The complement of the locus
of such good folds in the irreducible critical hypersurface has
dimension at most four, hence its image misses a general line.

## 2. An independent degree count in \(\mathbb P^9\)

Take a general line in \(\mathbb P^6\) with coordinates
\(L_j(p,q)\) linear in \(p,q\). In coordinates
\([p:q:u:Z_0:\cdots:Z_6]\) use the seven quadrics
\[
               Z_j^2=L_j^2-4u^2.
\]
On \(u=1\), take the curve with \(t_j=(L_j+Z_j)/2\),
\(t^c=1\), and close it projectively. In counting orders we
always work on the normalizations of its reduced components.
A general line avoids the images of positive-dimensional fibers
by dimension, since the map is dominant and generically finite.
Away from projection bases the curve is generically étale over
the line. All ordinary fold intersections with this general
line are transverse intersections on the critical divisor. At
the bases the affine curve is smooth by the tangent test below.

First compute the degree by the hyperplane \(u=0\). On it
\([p:q]\) is defined and at most one \(L_j\) vanishes. Work
in a chart with a nonzero linear representative fixed.

* **All \(L_j\ne0\).** Each \(t_j\) has leading term
  \((L_j/u)^{\epsilon_j}\) with \(\epsilon_j=\pm1\).
  Only the 12 choices with \(c\cdot\epsilon=0\) occur, and
  \(\prod L_j^{c_j\epsilon_j}=1\) cuts five simple points
  per choice. This is the intersection with a binomial of
  degree five on the coordinate torus, with primitive exponent
  difference. A general line avoids the coordinate boundary
  of the binomial and is transverse there. The product equation
  solves for the line coordinate with \(u\) as parameter. This
  gives \(12\cdot5\) branches with \(\operatorname{ord}u=1\).

* **One \(L_j=0\).** For the other six signs put
  \(a=\sum_{i\ne j}c_i\epsilon_i\). The normalized order of
  \(t_j\) relative to \(u\) has absolute value less than one,
  since \(u(t_j+t_j^{-1})=L_j\to0\). Thus \(|a|<|c_j|\).
  For \(j>0\) this is impossible by parity. For \(j=0\) there
  are 20 choices with \(a=0\) and 15 each with \(a=2,-2\).

  In the latter chart take \(w=L_0\) as coordinate. We have
  \(t_0^4=u^{-a}M(w,u)\) with \(M\) a unit from the other six
  letters. If \(a=0\), its four fourth roots give four branches
  through \(w=u(t_0+t_0^{-1})\), each with parameter \(u\).
  The values of \(M(0,0)\) are general since the point of the
  line on the coordinate hyperplane is general. If \(a=\pm2\)
  put \(u=h^2,\ t_0=h^{-a/2}V\). Solve
  \[
            V^4=M(w,h^2),\qquad
            w=h^{2-a/2}V+h^{2+a/2}V^{-1}
  \]
  by the implicit function theorem at any of the four roots.
  The substitution \((h,V)\mapsto(-h,-V)\) pairs these roots.
  The remaining two branches are distinct by their leading
  \(w^2/u\). Each has parameter \(h\) since \(w\) has order
  one. Each has \(\operatorname{ord}u=2\).

Consequently the degree is
\(60+20\cdot4+30\cdot2\cdot2=260\).
Now clear the critical equation by the septic
\[
             J=\sum_j c_j L_j\prod_{i\ne j}Z_i .
\]
No curve component lies on this septic. Its divisor has total
degree \(7\cdot260=1820\). There are three corrections.

1. All \(y_j=0\) gives 64 bases, with \(t_j=\pm i\) and the
   product relation. In local log displacements \(d_j\) one
   has \(c\cdot d=0\) and \(R=\sum c_j\tanh d_j\). The
   differential of \(y\) identifies the tangent space with a
   hyperplane. The affine two-plane of the line cuts a smooth
   curve with general tangent there. The linear term of \(R\)
   vanishes identically and the cubic does not, as witnessed
   by \(d_0=1,d_1=4\), others zero. As \(\prod Z_j\) is a unit,
   these contribute \(3\cdot64=192\).
2. At the 60 balanced branches all \(Z_j\) are units. Expanding
   \(R=\sum c_j L_j/Z_j\) gives
   \(2u^2\sum c_j\epsilon_j/L_j^2+O(u^4)\).
   The coefficient is nonzero generically since the terms are
   distinct characters on the product subtorus. This contributes
   \(2\cdot60=120\).
3. At the charts with \(L_0=0\), the only nonunit is
   \(Z_0=u(t_0-t_0^{-1})\), of order one on **each** normalized
   branch. When \(a=0\), \(t_0\) tends to a general fourth root,
   hence \(R\) has finite nonzero limit. For \(a=\pm2\), the
   limit is \(a-4\operatorname{sgn}(a)\ne0\). Thus the septic
   contributes \(20\cdot4+30\cdot2=140\) here.

In the affine chart two simultaneous \(z\)-zeros are avoided on
a general line by dimension, and one \(z\)-zero cannot be a
zero of \(J\). All remaining intersections therefore count
ordinary folds on the stated open. We obtain
\[
                    \deg D=\frac{1820-192-120-140}{4}=342.
\]

## 3. Exact checks of the E7 application

Use the following point of \(S\) in place of a modular lift,
\[
       t=(2,i,i,i,i,(\sqrt{850}+\sqrt{594})/4,
                         (\sqrt{850}-\sqrt{594})/4).
\]
The last product is 16, and \(R=0,\ dR(r)=-25000/153\).
All \(z_j\ne0\), \(y_0\ne0\), and all \(s_i=(t_0+t_i)/(t_0-t_i)\)
are defined and nonzero.

The [checker](tools/check_e7_all_d6_review.py) reconstructs
the 912-dimensional E7 character with the Demazure operations
of the [path review](E7_ALL_PATH_REVIEW.md). It projects the
first two layers at node 1 to D6. The first is the 32 even
half-spin weights, and the next is the sum of the vector and
third exterior power, of dimension 232. Thus for
\(U_i=s_i+s_i^{-1}\) the second layer is
\(X=6\sum U_i+e_3(U)\). At our point one has
\[
      X=368/15,\qquad
      n_0X/4+\sum_{i=1}^6 n_i D_iX=2656/45,\qquad
      n_j=c_j/z_j.
\]
This pairing is the correct normal displacement. In the basis
\((2\alpha,e_1,\ldots,e_6)\) the first radial correction
\(\alpha X/2 + D_sX\) has first coordinate \(X/4\). Changing
the radial normalization or the angular source to first order
adds only a tangent vector to the cone at the general fold.
A single nonzero value suffices by irreducibility, even if
the chosen image is a nongeneral point.

For an independent orbit test use the mixed root
\(\beta=(\alpha-e_1-e_2+e_3+e_4-e_5+e_6)/2\). In the same
basis, with metric \(G=\operatorname{diag}(8,1^6)\), apply
\(M=I-\beta\beta^tG\) to \(y\) and \(M^t\) to \(n\).
The resulting \(Y,N\) violate the scale recovery equations.
Indeed the minor of \(c_j^2,N_j^2,(Y_jN_j)^2\) in rows \(0,1,3\)
is
\[
                \frac{i(27797500-550625\sqrt{66})}{294912}.
\]
If the reflection preserved \(D\), the polynomial relation on
the conormal would hold throughout the open critical source by
density. This rules it out. To check the stabilizer argument,
\(W(D_6)\) preserves the spin angular map equivariantly, and
reflection in \(\alpha\) acts projectively as simultaneous
negation of the six D6 coordinates, another symmetry. These
operations are transitive on the mixed root lines. If a further
symmetry from \(W(E_7)\) transported \(\alpha\) to a D6 root,
the stabilizer would contain the conjugate D6 Weyl group on
its perpendicular space. This includes a mixed reflection, since
one can arrange equal signs on the first two positions for the
root \(e_1-e_2\). This excludes any further root-line identifications.
There are \(126/2=63\) different translates.

## 4. Counting the contribution to the sign hypersurface

At the general angular fold use five tangential target parameters,
a normal coordinate \(w\) for \(D\) and inverse radial coordinate
\(T\). The first target derivatives in the radial letter \(x\)
have \(T_x=2x\,(\text{unit})\), \(T_s=O(x^2)\). Dividing the
Jacobian determinant by \(x\) gives at zero the angular determinant
times a unit. Its simple kernel derivative gives a critical
deformation with tangent parameters held fixed. It is carried
by the unique effective determinant prime on this ray by
[the ray theorem](WALL_DET_END_RAYS.md). The displacement in §3
shows \(w\) is a parameter, so the image contains a graph
\(T=C w^2+O(w^3)\) with \(C\ne0\). Target negation takes it to
\(T=-C w^2+O(w^3)\) on the same branch. These are distinct graphs
of intersection multiplicity two each with \(T=0\). The reduced
homogenized branch equation therefore has order at least four
along \(D\) in its leading term. This argument does not identify
the number of source folds over either graph.

The 63 translates all have degree 342, hence none coincides
with a hyperplane from the [D5 computation](E7_ALL_SIGN_DEGREE_REVIEW.md),
§3. Adding the two independent lower bounds gives
\[
               63\cdot4\cdot342+16\cdot5292=170856>140224.
\]
This supplies the last comparison for single weights, with
the two exact degrees as earlier project inputs.

~~~sh
python -B tools/check_e7_all_d6_review.py
~~~
