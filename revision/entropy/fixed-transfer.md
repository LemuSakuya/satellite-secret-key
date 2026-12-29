# A fixed weight for the affine channel comparison

This note uses the variational idea from the
[one-sided transfer inequality](../root/transfer.md).
Keeping its weight constant and evaluating the derivative exactly
gives a useful bound in expected Hamming distance. For the first
transition in the [two-channel calculation](../network/direct-comparison.md)
the distance multiplier is below \(113\). All logarithms are natural.

## Finite comparison

Write \(h(x)=\operatorname{atanh}x\). Let \(\pi\) be a prior on a
finite row set. For each row let \(R_t\) be a product sign channel
with coordinate means \(x=x_i(t,\mathrm{row})\). Let \(S_t\) be a
product sign law with means \(q=q_i(t)\). All means are continuously
differentiable and strictly inside \((-1,1)\) on \(0\le t\le T\).
At every site and time suppose
\[
 \dot x=f(x)=u-d(x-q),\qquad \dot q=f(q)=u ,
\]
where \(u,d\) may depend on the site and time. For \(\eta>0\) set
\[
 \begin{split}
  a&=\frac{\eta}{1+\eta},\qquad
  \mathcal L(s)=\coth s-1/s,\quad \mathcal L(0)=0,\\
  \Delta&=h(w)-h(q),\\
  C_\eta(w,q)&=
     \frac{q+(1+\eta)\mathcal L(\Delta)
                        -\eta\mathcal L(a\Delta)}{1-q^2}.
 \end{split}                                                    \tag{1}
\]
Suppose \(d\ge u C_\eta(w,q)\) for every \(w\) between the two
extreme row means at that site and time. For any law \(P\) on rows
and signs with row marginal \(\pi\), there is a joint law \(Q\)
with the same row marginal and
\[
 D(Q_V\Vert S_T)+\eta^{-1}D(Q\Vert\pi R_T)
       \le D(P_V\Vert S_0)+\eta^{-1}D(P\Vert\pi R_0).              \tag{2}
\]
Here \(V\) denotes the output in any of these laws. In particular,
if \(P_V=S_0\) and the expected initial joint divergence divided by
the expected length \(N\) is \(K\), there is a coupling of the output
of \(\pi R_T\) with \(S_T\) of normalized expected Hamming distance
at most
\[
                       (1+\eta^{-1/2})\sqrt{K/2}.                \tag{3}
\]
This can be applied conditional on external data, averaging at the
end. The data include the coordinate set when this set is random.
Only the first part of the coupling, from \(\pi R_T\) to \(Q\),
needs to retain the row. The empty word contributes zero.

### Proof

For each \(t\) minimize the left side of (2) with \(t\) in place
of \(T\), over all \(Q\) with the fixed row marginal. Compactness
and strict convexity give a unique optimizer on the positive-prior
rows. Its conditional probabilities are positive. Mixing with
\(\pi R_t\) by a small fraction increases the marginal divergence
by at most a linear amount and, in the presence of a zero entry on
a supported row, decreases the joint divergence by more than a
linear amount. The first-order equation therefore gives
\[
 Q(v\mid\mathrm{row})\ \propto\
 R_t(v\mid\mathrm{row})\big(S_t(v)/Q_V(v)\big)^\eta .
\]
Uniqueness and compactness imply continuity of the optimizer.
The derivative of the minimum is the partial derivative at the
optimizer, as follows by testing the minimizers at two neighboring
times against one another.

Fix a site and the other signs. Under the optimizer let \(b\) be
the conditional mean of this sign and \(\tilde x\) its conditional
mean with a row also given. Define
\[
 D=h(b)-h(q),\quad z=\tanh(\eta D),\quad
 w=\tanh(h(b)+\eta D).
\]
Then \(\tilde x=(x-z)/(1-xz)\). Since \(b\) is the conditional
average of \(\tilde x\), the inverse map gives \(w\) in the
closed interval of the row means. Also \(\Delta=(1+\eta)D\).
The contribution to the derivative from this site and these
other signs is
\[
 \begin{split}
 J&=-u\frac{b-q}{1-q^2}
        +\mathbb E\!\left[\frac{f(x)z}{\eta(1-xz)}
                                    \,\middle|\, V_{-i}\right]\\
  &=-u\frac{b-q}{1-q^2}+\frac{f(w)z}{\eta(1-wz)} .
 \end{split}                                                     \tag{4}
\]
Indeed \((x-\tilde x)/(1-x^2)=z/(1-xz)\) gives the first line.
For the second line use \(x=(\tilde x+z)/(1+\tilde x z)\).
The expression \(f(x)/(1-xz)\) is affine in \(\tilde x\), so
averaging replaces \(\tilde x\) by \(b\) and \(x\) by \(w\).

When \(D=0\), (4) vanishes. Otherwise factor it as
\[
 J=\frac{(w-q)z}{\eta(1-wz)}
                \big\{u C_\eta(w,q)-d\big\}.
\]
To verify the factorization, the coefficient of \(u\) in braces is
\[
 \frac{1}{w-q}
   -\frac{\eta(1-wz)(b-q)}{(1-q^2)z(w-q)}
 =
 \frac{q+\coth\Delta
             -\eta\{\coth(a\Delta)-\coth\Delta\}}{1-q^2}.
\]
The last equality follows from the hyperbolic subtraction formula
and \(\Delta-a\Delta=D\). The reciprocal terms in the two
hyperbolic cotangents cancel, yielding (1). The prefactor is
positive since \(w-q\) and \(z\) have the same sign. Thus each
contribution is nonpositive. Integrating the derivative and
testing the initial minimum at \(P\) proves (2).

For (3), the two terminal divergences in (2), normalized and averaged,
are at most \(K/\eta\) and \(K\), respectively. Couple \(Q\) to
\(\pi R_T\) at each row by sequential maximal coupling to the product,
then couple its output marginal to \(S_T\) in the same way. The
divergence chain rule, Pinsker and Cauchy–Schwarz give the two
distance bounds \(\sqrt{K/2}\) and \(\sqrt{K/(2\eta)}\), also when
averaging over a random length. Gluing through the common marginal
proves (3). A joint use of both divergences gives the optional
slightly smaller bound \(\sqrt{(1+\eta^{-1})K/2}\).

## Verification on the four-word data

Take \(T=1/25000\), \(\eta=1/12500\). The check uses the original
[coefficient table](../../proof/field_square.dat)
and the rational field and endpoint routines of
[verify_direct.py](../network/verify_direct.py). Run
<code>python3 -I -B verify_transfer.py</code> in this folder.
The [recorded output](verify_transfer.txt) reports a lower bound
above \(3.03\cdot10^{-7}\) for the slack. The assertions use exact
fractions.

For this part call the initial reference \(q_0\), its current value
\(q_t=q_0+tu\) and each initial row \(v\). Its current value is
\(v_t=v+te\) with \(e=u-d_0(v-q_0)\). The affine slope parameter
at time \(t\) is \(d_t=d_0/(1-td_0)\). Define
\[
 C(w,q)=\frac{q+\mathcal L(h(w)-h(q))}{1-q^2}.
\]
For \(|\Delta|\le .6\), one has
\[
 .29<\mathcal L'(\Delta)\le 1/3,\qquad
 |\mathcal L''(\Delta)|\le2/3 .
\]
For the lower bound use
\(\mathcal L'(s)=s^{-2}-(\sinh s)^{-2}\) and
\(\sinh |s|\ge |s|(1+s^2/6)\), extending by continuity at zero.
For the upper bound the series gives
\(\sinh^2s\le s^2/(1-s^2/3)\) on this range. For the second derivative
use the third centered moment of a uniform random variable on
\([-1,1]\) under exponential tilting. Its absolute value is at most
twice its variance, which equals \(\mathcal L'\). These bounds show
that \(C_\eta(w,q)\) is increasing in \(w\) for our weight, since
\((1+\eta)\mathcal L'(\Delta)-\eta a\mathcal L'(a\Delta)>0\).
Consequently it suffices to check the two endpoint rows. On either row,
\[
        |u(C_\eta-C)(v_t,q_t)|
        \le\eta\,|u|\,|h(v_t)-h(q_t)|/(3(1-q_t^2)).              \tag{5}
\]

Here are the bounds used over each closed cell \([m_0,m_1]\) of the
interpolation in the frozen prior \(m\). The initial row is
\(v=v_{yz}(m)\) in (1) of the [nested-erasure lemma](nested-erasure.md),
\(q_0=q_{\ell y}\), and \(d_0\) is affine in \(m\). Put
\(M=\max |m|\) on the cell. At time zero the field difference is
\(h(q_{\ell z})-h(m)\). The bounds on \(\mathcal L'\) and
\(\mathcal L''\) and the second-derivative interpolation error give
a lower bound \(J_0\) on \(d_0-u C(v,q_0)\) by taking the smaller
endpoint slack and subtracting
\[
 \frac{|u|(1+M)(m_1-m_0)^2}
      {12(1-q_0^2)(1-M^2)^2}.
\]
This is the same initial bound as the direct comparison.

Let \(b=|u|\), and take \(E\) to bound \(|e|\) by testing the four
corners of the rectangle of values of \(d_0\) and \(v\).
Use \(A=|q_0|+Tb\), \(V=\max|v|+TE\), and
\[
 B=\max_{j=0,1}|h(q_{\ell z})-h(m_j)|
       +T\{E/(1-V^2)+b/(1-A^2)\},
\]
with the field enclosure error added to \(B\). The check gives
\(A<.77,V<.92,B<.6\). The exact derivative
\[
 \frac{d}{dt}\{u C(v_t,q_t)\}
 =
 \frac{u^2(1+q_t^2+2q_t\mathcal L(\Delta))}{(1-q_t^2)^2}
 +\frac{\mathcal L'(\Delta)}{1-q_t^2}
       \left(\frac{ue}{1-v_t^2}-\frac{u^2}{1-q_t^2}\right)
\]
is bounded above by
\[
 D_{\max}=
 \frac{b^2(1+A^2+2AB/3)}{(1-A^2)^2}
 +\frac{\max(0,bE/(1-V^2)-b^2)}{3(1-A^2)}.
\]
If \(d_{\min},d_{\max}\) denote the minimum and maximum of
\(|d_0|\) over the cell, then
\(d_t'=d_t^2\ge (d_{\min}/(1+Td_{\max}))^2=:D_{\min}\).
Combining these estimates and (5), the verifier checks
\[
 J_0-T\max(0,D_{\max}-D_{\min})
                -\eta bB/(3(1-A^2))>2\cdot10^{-7}
\]
on every one of the 1120 cells. The four-word input may therefore be
transferred by (3) at this fixed weight. In particular the multiplier
\(1+\eta^{-1/2}\) is less than \(113\). Using the joint bound after
(3) gives \(\sqrt{12501}<112\).
