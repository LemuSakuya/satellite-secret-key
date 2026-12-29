# Nested erasures for the second posterior draw

This is a finite lemma for the three-word experiment of
[Section 4 of the manuscript](../../paper/star.tex).
All entropies and divergences use natural logarithms. The tested
coordinates are a random subset. The normalization is by its expected
size, including outcomes in which no coordinate is tested.

## Statement

Let \(W\) be a label, \(L=(X_1,X_2)\) two leaf words and \(Y\) a center word.
The observation \(V\) has \(n\) signs. Given \(W,L,Y\) they are independent.
Write \(x=X_{1i}\), \(\ell=xX_{2i}\), \(y=xY_i\) and
\[
 \mathbb E[xV_i\mid W,L,Y]=q_{\ell y},\qquad
 \begin{array}{c|cc}
   &y=+&y=-\\ \hline
 \ell=+&37863/49862&21/50\\
 \ell=-&336/1259&-336/1259
 \end{array}
\]
at site \(i\). No assumptions about dependence inside the input words
are needed. Write \(B(t)\) for the sign law of mean \(t\),
\(D_s(t\Vert u)=D(B(t)\Vert B(u))\), and \(h(t)=\operatorname{atanh}t\).
When \(\ell\) is fixed, abbreviate \(q_y=q_{\ell y}\) and set
\[
 \begin{split}
  \pi_+(t)&=\frac{t-q_-}{q_+-q_-},\qquad \pi_-(t)=1-\pi_+(t),\\
  p_{yz}(t)&=\pi_y(t)\pi_z(t)
       \left(1+\frac{(q_y-t)(q_z-t)}{1-t^2}\right),\\
  v_{yz}(t)&=\tanh(h(q_y)+h(q_z)-h(t)).
 \end{split}                                                     \tag{1}
\]

For an independent Bernoulli set \(M\) of density \(u\), put
\[
 f(u)=n^{-1}\mathsf H(V_M\mid W,L,M,V_{M^c}).
\]
Independently at every coordinate choose one of the following three
roles, with \(0<\lambda\le1\), \(0<\theta<1\).
The entire role assignment is independent of the original experiment.

| Role | Probability | Use |
|---|---:|---|
| Exposed, \(R^c\) | \(1-\lambda\) | Include the observation in the common label |
| Erased, \(A\subset R\) | \(\lambda\theta\) | Keep the index and omit the sign |
| Tested, \(S=R\setminus A\) | \(\lambda(1-\theta)\) | Keep the observation for the test |

Define
\[
 G=(W,R,A,V_{R^c}),\qquad U=V_S,\qquad N=n\lambda(1-\theta),\qquad
 [F]=\frac{1}{N}\mathbb E\sum_{i\in S} F_i .
\]
The bracket is expectation in a probability experiment. Choose \(i\)
uniformly from \(1,\dots,n\), independently, and condition on \(i\in S\).
In particular it does not first choose an unweighted mask and then
choose a site uniformly among the surviving signs.

At a tested site define two prior means, with \(i\) always known,
\[
 m=\mathbb E[xV_i\mid G,L,i],\qquad
 b=\mathbb E[xV_i\mid G,L,U_{S\setminus\{i\}},i].
\]
Both belong to \([q_-,q_+]\). The frozen parameter \(m\) uses only
the exposed signs. The second mean \(b\) uses every unerased sign
other than the tested sign. Let \(Y_1=Y\), and given \(G,L,U\)
sample an independent copy \(Y_2\) of the entire word \(Y_1\).
Set \(z=xY_{2i}\), \(a=xU_i\), and \(F=(L,Y_1,Y_2)\). Then
\[
 \begin{split}
 \Delta&=f'(\lambda)-f'(\theta\lambda)
             =[D_s(b\Vert m)]\ge0,                               \tag{2}\\
 N^{-1}\mathbb E D\left(P_{U\mid G,F}\,\middle\Vert\,
            \prod_{i\in S} B(xv_{yz}(m))\right)&\le 2.34\,\Delta, \tag{3}\\
 \left[\left\|P_{y,z,a\mid G,L,i}-
        \big(p_{yz}(m) B(v_{yz}(m))(a)\big)_{y,z,a}
                  \right\|_{\rm TV}\right]&\le 33\,\Delta.        \tag{4}
 \end{split}
\]
Here total variation is half the sum of absolute differences.
Equation (4) retains \(G,L,i\), and therefore also retains \(\ell,m\).
Its comparison also holds after marginalizing out \(a\).

## The entropy identity and choice of scale

By the chain rule,
\[
 nf(u)=\mathsf H(V\mid W,L)
           -\mathsf H(V_{M^c}\mid W,L,M).
\]
Differentiate the finite polynomial in the independent inclusion
probabilities by toggling each site and then setting the probabilities
equal to \(u\). This gives
\[
 f'(u)=n^{-1}\sum_i \mathsf H(V_i\mid W,L,M_{-i},
                 V_{[n]\setminus(M\cup\{i\})}).
\]
Only the membership of sites outside \(i\) is used on the right.
Under the bracket experiment those memberships still have their
original distribution, for both \(R\) and \(A\). When \(M=R\), the
additional knowledge of \(A\) does not change the conditional entropy.
When \(M=A\), the division of the other unerased sites between
\(R^c\) and \(S\setminus\{i\}\) is immaterial since their signs are
all known. The difference is the conditional information in the extra
signs at fixed \(G,L,i\). This proves (2). In particular there is no
loss of \(1/(1-\theta)\) in (2). The derivative \(f'\) is nondecreasing
by nested sampling and conditioning.

Here is a useful deterministic scale choice. Let \(B_0,h_0\) be positive
integers, \(\theta=2^{-h_0}\), and \(\lambda_j=2^{-j}\) for
\(0\le j<B_0\). If the entropy budget
\[
 f'(1)-f'(2^{-(B_0+h_0-1)})\le K
\]
holds, some \(j\) in this range satisfies
\[
                         \Delta\le h_0 K/B_0 .                    \tag{5}
\]
Indeed the sum of \(f'(2^{-j})-f'(2^{-(j+h_0)})\) over this range
is a sum of the first \(h_0\) terms minus the \(h_0\) terms starting
at \(B_0\), counting any overlapping terms on both sides. Each
difference is at most \(K\). The choice depends only on the law.
If available estimates apply down to \(2^{-B}\), take
\(B_0=B-h_0+1\) to stay in that range.

A sufficient budget is a bound \(K\) on the normalized divergence
at the smallest density \(u_*=2^{-(B_0+h_0-1)}\) to a product
whose means \(x\mu_\ell\) are fixed by the leaves. To see this, let
\(a_*\) be the per-site cross entropy against this product, unchanged
by restriction. Then \(f'(1)\le a_*\) by the one-site entropy bound
and \(f'(u_*)\ge f(u_*)/u_*\) by convexity and \(f(0)=0\).
The difference \(a_*-f(u_*)/u_*\) is that normalized divergence.
This is different from the cost \(f'(\lambda)-f(\lambda)/\lambda\)
of replacing the whole retained law by its own conditional marginals
at the selected density. Equation (5) controls the needed derivative
difference directly. Even without a separate budget, \(K=\ln 2\)
always suffices.

## The conditional posterior calculation

Before observing \(a\), the distribution of \(y\) given
\(G,L,U_{S\setminus\{i\}},i\) is \(\pi_y(b)\), by the two distinct
rows and their conditional product property. After observing \(a\)
its probability becomes
\[
                 \pi_y(b)\frac{1+a q_y}{1+a b}.
\]
The two centers are independent conditional on the entire observation
and the leaves. Thus the law of \((y,z,a)\) given the data before \(a\)
is the eight-entry table
\[
 T_{yza}(b)=\frac{\pi_y(b)\pi_z(b)(1+a q_y)(1+a q_z)}{2(1+a b)}
            =p_{yz}(b) B(v_{yz}(b))(a).                            \tag{6}
\]
The last equality follows either by summing and taking the sign odds
or by direct multiplication. Given both full center words and the
other signs the conditional law of \(a\) is also \(B(v_{yz}(b))\).
Indeed the posterior odds multiply the two individual likelihoods
and divide by the prior likelihood. Each individual sign likelihood
is from \(B(q_y)\) or \(B(q_z)\), since either branch individually
has the original conditional product observation.

For fixed \(\ell,y,z\), let \(c=\tanh(h(q_y)+h(q_z))\). The
transformation \(t\mapsto v_{yz}(t)=(c-t)/(1-ct)\) is a reflection
and translation in the natural sign parameter. The log partition
function on this parameter is \(\log(2\cosh s)\), of second derivative
\(1-\tanh^2 s\). The divergence \(D_s(t\Vert m)\) is the Bregman
remainder of this function at \(h(m)\) about \(h(t)\). Apply the
integral Taylor formula on the same line segment after the reflection
and translation. It gives
\[
 \frac{D_s(v_{yz}(b)\Vert v_{yz}(m))}{D_s(b\Vert m)}
 \le \max_{q_-\le t\le q_+}\frac{1-v_{yz}(t)^2}{1-t^2}
 =\max_{t\in\{q_-,q_+\}}\frac{1-c^2}{(1-ct)^2}<2.34
\]
when \(b\ne m\). At equality both divergences vanish. The reference
in (3) is measurable given \(G,F\). Expand its divergence by the
chain rule and enlarge each sign history to all the other signs
by convexity. The preceding pointwise estimate and (2) prove (3).

## A linear bound on the averaged scalar error

Condition on \(G,L,i\) and use \(\mathbb E[b\mid G,L,i]=m\). By (6)
the actual table is \(\mathbb E[T(b)\mid G,L,i]\). The linear
Taylor term around \(m\) therefore cancels *before* taking absolute
values. Write \(d=q_+-q_-\), and let \(\xi_+=1,\xi_-=-1\).
Differentiation gives
\[
        T''_{yza}(t)=\xi_y\xi_z
           \frac{[(1+a q_+)(1+a q_-)]^2}{d^2(1+a t)^3}.
\]
The convex entropy deficit of a sign has second derivative
\(1/(1-t^2)\). Comparing Taylor remainders with its divergence
yields a total variation bound of
\[
 \mathbb E[D_s(b\Vert m)\mid G,L,i]\,
 \max_{q_-\le t\le q_+}
 \frac{2}{d^2}\sum_{a=\pm1}
     [(1+a q_+)(1+a q_-)]^2\frac{1-a t}{(1+a t)^2}.
\]
Here the factor \(2\) comes from four pairs \(y,z\) and the
half in total variation. Equivalently one can integrate the sum of
absolute curvatures against the common nonnegative Taylor weight.
Each summand is convex because the second derivative of
\((1-u)/(1+u)^2\) is \(2(5-u)/(1+u)^4\). The maximum is at an
endpoint and is less than \(33\) in both leaf classes. This proves
(4). The endpoint bounds for (3) and (4) use only rational operations,
checked in [verify_nested.py](verify_nested.py) with
[recorded output](verify_nested.txt).

## Costs inherited from the three-word experiment

Fix any old label \(D\) formed from the three vertices, retaining all
their coordinates. If \(V\mid W,D\) had normalized divergence at most
\(d_D\) against an old product specified by \(W,D\), then
\(U\mid G,D\) has normalized divergence at most
\(d_D/(\lambda(1-\theta))\) against the restricted reference.
Expand the divergence first over \(R^c\), then over \(S\), then over
\(A\), and average over the independent assignment. If the old
normalized bound \(d_D^{R}\) was already on \(R\) given its exposed
complement, the new bound is \(d_D^{R}/(1-\theta)\). For \(D=(L,Y)\)
the old channel stays an exact product on \(S\). These statements hold
with either single posterior branch in place of \(Y\).

If \(n^{-1}\mathsf H(L,Y\mid W,V)\le d_{\rm rec}\), then for either
\(j=1,2\),
\[
 N^{-1}\mathsf H(L,Y_j\mid G,U)\le
       \frac{d_{\rm rec}/\lambda+\theta\ln 2}{1-\theta}.
\]
Indeed providing the erased signs recovers the original conditioning
at cost at most \(\mathbb E|A|\ln 2\). The same bound applies separately
to \(N^{-1}I(X_1;X_2\mid G,Y_1,Y_2,U)\) and to
\(N^{-1}I(Y_1;Y_2\mid G,X_1,U)\) by dropping conditioning from
the respective first entropies. The recovery entropy for all four
words is at most twice the displayed bound.

Finally, conditional on \(R\), the test \(i\in S\) thins the retained
sites independently of \(V,W,L,Y\). The frozen \(m\) does not depend on
that thinning. Thus every bracket involving only the original input
and \(m\) has the same value as at a uniformly weighted retained
site of \(R\), with normalization \(n\lambda\). In particular all
first moments and the three-word penalty at the selected density
transfer unchanged. The law after duplication also remains invariant
under exchanging the leaves whenever the three-word law had that
symmetry, since the posterior draw uses the unordered information
in \(L\). All estimates precede any replacement of the output by the
product in (3).

## Sharpening the full divergence by averaging the two rows

One can replace \(2.34\) in (3) by \(1.53\). The improvement uses a
common local prior \(b\) for the two posterior draws at fixed
\(G,L,U_{S\setminus\{i\}},i\). Before applying any uniform bound,
average the full conditional divergences over those draws. For
\(t\in[q_-,q_+]\) define
\[
 K_b(t)=\sum_{y,z}p_{yz}(b)D_s(v_{yz}(b)\Vert v_{yz}(t)).
\]
For \(c=\tanh(h(q_y)+h(q_z))\) the derivative of one summand's
divergence is
\[
 \frac{v_{yz}(b)-v_{yz}(t)}{1-t^2}
   =\frac{t-b}{1-t^2}\frac{1-c^2}{(1-cb)(1-ct)}.
\]
Substituting the masses in (1) and cancelling \(1-cb\) gives
\[
 K_b'(t)=\frac{t-b}{1-t^2}
 \sum_{y,z}\frac{\pi_y(b)\pi_z(b)}{1-b^2}
     \frac{(1-q_y^2)(1-q_z^2)}
          {1+q_yq_z-t(q_y+q_z)}.
\]
The square root of the ratio used to prove (3) is
\[
 \frac{\sqrt{(1-q_y^2)(1-q_z^2)}}
          {1+q_yq_z-t(q_y+q_z)}
    =\frac{\sqrt{1-c^2}}{1-ct}<\sqrt{2.34}.
\]
Also
\[
 \left(\sum_y\pi_y(b)\sqrt{1-q_y^2}\right)^2
     \le\sum_y\pi_y(b)(1-q_y^2)\le1-b^2.
\]
It follows that the sum multiplying \((t-b)/(1-t^2)\) lies between
zero and \(\sqrt{2.34}<1.53\). This prefactor is the derivative of
\(D_s(b\Vert t)\). Integrate from \(b\) to \(m\), reversing the
integration if \(m<b\). Thus \(K_b(m)\le1.53D_s(b\Vert m)\).
Using (6) and the same expansion of the full divergence as in (3)
now gives the claimed improvement. No extra hypotheses or extra
endpoint checks are needed.
