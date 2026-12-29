# A physical perturbation with three projected divergences

This note uses the [nested erasures](../entropy/nested-erasure.md),
the [two-channel entropy identities](../network/direct-comparison.md)
and the [new four-vertex coefficients](../root/sharp.dat) checked by
[sharp.py](../root/sharp.py). It gives a finite estimate on the
original, possibly dependent, output of the second posterior draw.
All logarithms are natural. The [arithmetic](projection.py) uses
exact fractions and the rational field enclosures from the witness
verifier. The [record](projection.txt) includes a sample error budget.

## Result and notation

Use the random tested set $S$, common data $G$, leaves
$L=(X_1,X_2)$, two centers $C=(Y_1,Y_2)$ and output $U$ from the
nested-erasure lemma. Write $F=(L,C)$, $D_j=(C,X_j)$ and
$E_j=(X_1,Y_j)$. All labels stand for entire words. Put
$N=\mathbb E|S|>0$ and $[f]=N^{-1}\mathbb E\sum_{i\in S}f_i$.
At a tested site orient by $x=X_{1i}$, so
$\ell=xX_{2i}$, $y=xY_{1i}$, $z=xY_{2i}$. The two values $+1,-1$
are indexed by $0,1$ in the programs. Let $H=\operatorname{atanh}$,
$r=.42$, $\alpha=21/34$, and
$a_y=\alpha(1+y)/2$. The nested-erasure definitions give
$q=q_{\ell y}$, $m$, $v=v_{yz}(m)$, $\Delta$ and $p_{yz}(m)$.
For example $v=\tanh(H(q_{\ell y})+H(q_{\ell z})-H(m))$.

Write $u=u_{\ell y}$, $d=d_{\ell y}(m)$ for the new witness, and
$e=u-d(v-q)$. In this note $d$ denotes a slope only. For the first
velocity write $a(v)=-wv-\tau$, using
$(w,\tau)=(s_0+s_1,(s_0-s_1)y)$ when $y=z$ and $(s_2,0)$ otherwise.
Put $q^*=.66936y$ when $y=z$ and zero otherwise. For a function $f$
write $T_bf(t)=f(b)+(t-b)f'(b)$. Finally write
$\Phi(v)=-a(v)H(v)$ and $\sigma=H(a_y)+H(a_z)$.

Use the following pointwise part of the witness. For the polynomials
$J_{yz}$ and $K_{\ell yz}$ in the coefficient file, the check gives
$$
 \begin{split}
 \Phi(v)+T_{q^*}\Phi(v)+2\sigma e-2(wb+\tau+e)H(b)
 \ \ge\ K_{\ell yz}(m)+(v-b)J_{yz}(b) .                         \tag{1}
 \end{split}
$$
Here $b$ lies in the indicated interval for $y,z$ containing all the
possible $v_{yz}(m)$, including variation of $\ell$.
The bound $|K_{\ell yz}|\le 1$ holds. This $J_{yz}$ is the polynomial
in the pointwise check and is distinct from the three-word penalty.

Let $h_A(V)=N^{-1}\mathsf H(V\mid G,A)$.
Use
$$
 j_1=N^{-1}I(X_1;X_2\mid G,C,U),\qquad
 j_2=N^{-1}I(Y_1;Y_2\mid G,X_1,U).
$$
Assume $j_1,j_2\le h_0$, and that the normalized output divergences
at $E_j$ to their edge products of physical means $x a_y$ and $x a_z$
are each at most $d_0$. Retain the nested-erasure exact product channel
at $(G,L,Y_1)$, and symmetry under exchanging leaves. Suppose the
moment errors in (5) of [one-mask.md](../root/one-mask.md) are at
most $10^{-70}$. Put $\epsilon=10^{-10}$. We prove
$$
 \boxed{\begin{aligned}
 \sum_{\ell,y,z}\big[\mathbf1_{\{\text{class}=\ell\}}
                 p_{yz}(m) K_{\ell yz}(m)\big]
 \ \le\ &
 \frac{3h_0+(4+2\cdot612)d_0}{\epsilon}\\
 &+(2\cdot 5400000\cdot4.68+3000)\Delta\\
 &+1.8\sqrt{4.68\Delta}+100\epsilon+10^{-35}.
 \end{aligned}}                                                   \tag{2}
$$
In particular the right side is below $.000039$ if
$\theta=2^{-60}$, $h_0\le(10^{-100}+\theta\ln2)/(1-\theta)$,
$d_0\le 10^{-100}/(1-\theta)$, $\Delta\le 7\cdot10^{-13}$.
The separate three-word penalty and centering terms have yet to
be added when applying (2) to the capacity problem.

## 1. Two independent-coordinate operations on the existing signs

The proof of (3) in the nested-erasure lemma bounds a sum of the full
one-site conditional divergences before dropping later signs. Thus,
with $n_0(0)=\mathbb E[xU_i\mid G,F,U_{-i}]$,
$$
 [D_s(n_0(0)\Vert v)]\le2.34\Delta,\qquad
 [(n_0(0)-v)^2]\le4.68\Delta .                                   \tag{3}
$$
Here $D_s$ is the divergence of sign laws in means, and the second
inequality is Pinsker. Further $n_0(0)=v_{yz}(b_{\rm full})$ for some
$b_{\rm full}\in[q_{\ell,-},q_{\ell,+}]$. Therefore every bound
on the range of $v$ in a fixed class of signs also applies to
$n_0(0)$.

The first operation $A$ changes an oriented sign of mean $s$ to
one of mean $s+\epsilon a(s)$. It is the physical flip of the
direct-comparison proof and uses only the centers and the old output.
The second operation $B_t$, $0\le t\le\epsilon$, independently resets
the oriented sign to $\xi=\operatorname{sign}(e)$ with probability
$t\rho$, where
$$
                   \rho=\frac{|e|}{1-\xi v}.
$$
At $e=0$ use $\rho=0$. The reference mean $v$ moves to $v+te$.
At any other mean $s$ the change is $t(e-\rho(s-v))$. These
transitions can use $G,F,i$ and their parameters, but require no
other output sign. The check below gives $|e|<.34$ and
$0\le\rho<.72$. Write $U^A,U^B$ for the outputs at $\epsilon$.
The conditional law given $G,F$ can retain dependence among signs.

## 2. The three projections

Consider $V=B_t(U)$. Use four label sets in decreasing order
$$
 M_0=F,\qquad M_1=(L,Y_1),\qquad M_2=E_1,\qquad M_3=X_1 .
$$
Let $\mathcal H_j=(G,M_j,i,V_{-i})$,
$n_j=\mathbb E[xV_i\mid\mathcal H_j]$, and put
$$
 \begin{array}{c|ccc}
 j & q_j(t) & u_j=\dot q_j & d_j(t)\\ \hline
 0& v+te & e & \rho/(1-t\rho)\\
 1& q+tu & u & d/(1-td)\\
 2& a_y+t\gamma(r-a_y) & \gamma(r-a_y) & D/(1-tD)\\
 3& r & 0 & \gamma/(1-t\gamma)
 \end{array}
$$
where $\gamma=.001$ and
$D=(u_{-,y}-u_{+,y})/(q_{+,y}-q_{-,y})$. In this table $d_0(t)$
denotes a moving slope, while $d_0$ without an argument denotes the
initial edge bound in (2). We have, for $1\le j\le 3$,
$$
                u_{j-1}=u_j-d_j(t)(q_{j-1}-q_j).                 \tag{4}
$$
At the middle step this is precisely the affine interpolation using
the two $q_{\ell y}$ and their weighted average $a_y$.

Set $\delta_j=n_j-q_j$ and $h_j=(H(n_j)-H(q_j))/\delta_j$ with
its continuous value at equality. Write $\mathcal D_j(t)$ for
the expected conditional divergence given $G,M_j$ of $V$ to the
product with physical means $xq_j(t)$, divided by $N$.
For each site, the law of the other signs has no derivative with
respect to the parameter of this site alone. At the full conditioning
the velocity of $n_0$ in this partial derivative is
$e-d_0(t)\delta_0$. At a coarser conditioning the velocity is
the conditional expectation of this same quantity. Repeated use of
(4) expresses that expectation as
$$
 u_j-d_j(t)\delta_j+
 \mathbb E\left[\sum_{k<j}(d_{k+1}(t)-d_k(t))\delta_k
                         \ \middle|\ \mathcal H_j\right].
$$
The formula follows also by conditioning successively, since the
slopes $d_{k+1}(t)$ are measurable at level $k$.

Expand divergence first on the other signs and sum the partial
derivatives over sites. Suppressing time arguments gives the exact
identity for $j=1,2,3$
$$
 \mathcal D'_j=
 \left[h_j\delta_j\left\{
 -(d_j-u_j C(n_j,q_j))\delta_j+
            \sum_{k<j}(d_{k+1}-d_k)\delta_k\right\}\right],       \tag{5}
$$
where
$$
 C(s,q)=\frac{q+\mathcal L(H(s)-H(q))}{1-q^2},\qquad
 \mathcal L(t)=\coth t-1/t,\qquad \mathcal L(0)=0.
$$
Indeed the derivative of $D_s(n\Vert q)$ is
$\dot n(H(n)-H(q))-(n-q)\dot q/(1-q^2)$.
Finite sums justify all derivatives. The means stay strictly interior
on supported rows.

At level 1 the nominal range of the contraction is the interval with
endpoints $v_{y,+}(m)+te_{y,+}(m)$ and
$v_{y,-}(m)+te_{y,-}(m)$. The actual $n_1$ can leave this interval.
Define $\bar v=\mathbb E[q_0(t)\mid\mathcal H_1]$, which belongs to
it. Replace $C(n_1,q_1)$ by $C(\bar v,q_1)$ in (5), and replace the
coefficient of $\delta_0$ in the level-1 line by
$$
 A_{10}=d_1-d_0(t)+u_1\delta_1
             \frac{C(n_1,q_1)-C(\bar v,q_1)}{n_1-\bar v} .        \tag{6}
$$
Use the derivative at coinciding means. This preserves the averaged
identity because $\mathbb E[\delta_0\mid\mathcal H_1]=n_1-\bar v$.
At time zero the witness verifies a margin greater than $.00595$.
The change of the row and reference means is at most $t$.
On $|s|<.92,|q|\le.76$ both partial derivatives of $C$ are below
$30$ in magnitude by $|\mathcal L|\le1$, $0\le\mathcal L'\le1/3$
as in the direct comparison. Also $d_1(t)$ is nondecreasing.
Consequently $d_1-u_1 C(\bar v,q_1)\ge .00594=:g_1$ throughout
the interval. At level 2 use the uniform bound
$$
 g_2=D-|u_2|\frac{|a_y|+\epsilon+1}{1-(|a_y|+\epsilon)^2}>.58
 \quad\Longrightarrow\quad d_2-u_2 C(n_2,q_2)\ge g_2 .
$$
At level 3 use $d_3\ge\gamma$.

### Eliminating the three mean errors

The following estimate is the reason to keep the conditional errors
together. The terms involving $\delta_0,\delta_1$ in the last two
lines of (5) are identical. Set
$$
 B=(d_1-d_0(t))\delta_0+(d_2-d_1)\delta_1,\qquad
 \lambda_1=144000,\qquad\lambda_2=612 .
$$
Choose $H_j^{\max}$ to bound $h_j$ in the current class of signs.
Use $k_3\ge H_3^{\max}/(4\gamma)$. Maximizing the third line of
(5) in $\delta_3$ bounds its integrand by
$k_3(B-(d_2-d_3)\delta_2)^2$. Add $\lambda_2$ times the second
integrand, using $g_2$. With $w=\lambda_2 h_2$ the result is at most
$$
 k_3(B-(d_2-d_3)\delta_2)^2+w\delta_2(B-g_2\delta_2)
 \ \le\ k_2 B^2,
$$
where a sufficient $k_2$ is an upper bound on
$$
 k_3+\frac{(w-2k_3(d_2-d_3))^2}{4(wg_2-k_3(d_2-d_3)^2)}
                                                              \tag{7}
$$
at $w=\lambda_2,\lambda_2 H_2^{\max}$. These endpoints suffice
since the expression before maximization is affine in $w$.

Let $c_{10},c_0,c_1$ bound, respectively, $|A_{10}|$,
$|d_1-d_0(t)|$, $|d_2-d_1|$. Add $\lambda_1$ times the first
integrand with the substitution (6). With $w=\lambda_1 h_1$,
the result is at most
$$
 k_2(c_0|\delta_0|+c_1|\delta_1|)^2+
    w(c_{10}|\delta_0\delta_1|-g_1\delta_1^2)\le M\delta_0^2
$$
provided that $M$ bounds
$$
 k_2c_0^2+\frac{(w c_{10}+2k_2 c_0 c_1)^2}{4(wg_1-k_2c_1^2)}
                                                               \tag{8}
$$
at $w=\lambda_1,\lambda_1 H_1^{\max}$. The same affineness
argument applies. The verifier checks all denominators are positive
and permits $M=5400000$ in all four $(\ell,y)$ cases.

At each $t$, $[\delta_0^2]\le4.68\Delta$ by (3). Indeed at fixed
$G,F$ the other outputs are obtained independently of the tested
sign given the other old signs. Average $n_0(0)-v$ at the new
conditioning, multiply by $1-t\rho$ and use conditional Jensen.
Integrate the preceding inequality for
$\lambda_1\mathcal D'_1+\lambda_2\mathcal D'_2+\mathcal D'_3$.
The initial first divergence is exactly zero, the initial second
at most $d_0$. Dropping their nonnegative terminal values gives
$$
 \mathcal D_3(\epsilon)-\mathcal D_3(0)
           \le 612d_0+\epsilon\,5400000\cdot4.68\Delta .           \tag{9}
$$

### Arithmetic for (7) and (8)

The [verifier](projection.py) imports the exact sign tables, coefficients
and field routine from [sharp.py](../root/sharp.py). It does not rerun
the polynomial positivity check. Both programs are needed. For
$H_j^{\max}$, take the range of $v_{yz}(m)$ allowing all remaining
signs and endpoint values of $m$, and enlarge it by $\epsilon$
on either side. This contains the corresponding $n_j$ because
the full unperturbed law has its means in this range. For each
$(\ell,y,z)$ the checker bounds $\rho$ on each cell, and bounds the
absolute change rate by multiplying this upper bound by the maximum
of $|\xi-v_{yz}(b)|$ at the two endpoint values of $b$. The rate
is always below one.
The averaged derivative $(H(n_j)-H(q_j))/(n_j-q_j)$ is an
integral of the convex function $H'$ between the two means, so
its maximum over their rectangle occurs at a corner. It is at
least one everywhere. Tiny denominators may instead be bounded
by the maximum derivative on the intervening interval.

For each $(\ell,y)$ split the interval of $m$ into forty equal
parts, evaluate the endpoints of $v,d$ and use the rectangle of
their ranges to enclose $e,\rho$. This bounds $d_1-d_0(t)$ by
enlarging the two initial slope intervals by $\epsilon$ on either
side. All the slopes have magnitude below $.82$ initially, so
their motion is at most $\epsilon$. For the extra coefficient
in (6), the divided difference is between zero and
$1/(3(1-\max|q_1|^2)(1-\max|n_1|^2))$, using an upper bound on
the absolute value over the full class interval for $n_1,\bar v$.
Use $d_2-d_3\in[D-\gamma-2\epsilon,D-\gamma+\epsilon]$ in (7).
The program rounds upper bounds outwards and tests the endpoint
weights in both square completions.


## 3. Comparing the two outputs

The conditional information identities in the direct comparison do
not require product outputs. With $\Delta^J h_A=h_A(U^J)-h_A(U)$
they give
$$
 \begin{split}
 \Delta^A h_C+\Delta^A h_F+
       2\{h_{D_1}(U^B)-h_{D_1}(U^A)\}
 \le j_1+2j_2+2\sum_{j=1}^2\Delta^B h_{E_j}
                              -2\Delta^B h_{X_1}.                 \tag{10}
 \end{split}
$$
The first conditional information uses leaf exchange, which holds
after $A$ since it uses just the centers and the old sign.
For example expanding the changed nonnegative information gives
$\Delta^A h_C+\Delta^A h_F-2\Delta^A h_{D_1}\le j_1$.
The other inequality is
$\Delta^B h_{D_1}\le j_2+\sum_j\Delta^B h_{E_j}-\Delta^B h_{X_1}$.

Put $\zeta_i=\mathbb E[xU_i\mid G,F]-v$. By the site variation bound
(4) in the nested-erasure lemma, for every function $f$ of
$(G,L,i,y,z)$,
$$
                    |[f\zeta_i]|\le132\|f\|_\infty\Delta.          \tag{11}
$$
Indeed $(xU_i-v)f$ has zero mean under the comparison law and
magnitude at most $2\|f\|_\infty$ under either law.

### Entropies for A

At $F$ test against the product with means $xv$, and at $C$ against
the product with means $xq^*$. The latter physical means depend only
on the two center signs. Apply the same physical transition $A$
to each such reference. Since the conditional divergences cannot
increase, the actual entropy changes are at least the changes in
cross entropies to these references.

For a reference mean $b$ and an actual mean $s$, the sign cross
entropy is $\ln 2+\ln\cosh H(b)-sH(b)$. When both means move with
the same affine velocity function $a$, the directional derivative
of this expression is $T_b\Phi(s)$. The second derivative along the
straight paths has magnitude at most
$$
  \frac{4\cdot.56^2}{(1-.92^2)^2}
   +\frac{2\cdot.56^2}{1-.92^2}<60.
$$
Here $|a|<.56$, and the old and changed means in these comparisons
are bounded by $.92$. The old means are in the convex hull of the
endpoint values of $v$ in their respective classes, and $q^*$ is
also in the indicated range. The physical rates and the margins
are checked in the program. Average first at the full words to
use $s=v+\zeta_i$ even for the reference at $C$. This is legitimate
because the physical reference and the physical transformation are
both known at $C$. Therefore
$$
 \begin{aligned}
 \Delta^A h_F+\Delta^A h_C\ \ge\
 \epsilon[\Phi(v)+T_{q^*}\Phi(v)
           +(\Phi'(v)+\Phi'(q^*))\zeta_i]-60\epsilon^2 .           \tag{12}
 \end{aligned}
$$

### Edge and singleton entropies for B

The mean displacement divided by $\epsilon$ at the full words is
$e-\rho\zeta_i$. At each edge cross entropy to the fixed edge product
is linear in this mean. The new divergence is nonnegative. At the
first leaf use the fixed reference of mean $xr$ and retain the
divergence difference. This gives
$$
 \begin{aligned}
 \textstyle\sum_j\Delta^B h_{E_j}
      &\le-\epsilon[\sigma(e-\rho\zeta_i)]+2d_0,\\
 -\Delta^B h_{X_1}
      &=\epsilon H(r)[e-\rho\zeta_i]
                  +\mathcal D_3(\epsilon)-\mathcal D_3(0).
 \end{aligned}                                                     \tag{13}
$$
The expectation of $e$ under the reference law given $G,L,i$ is
$\sum_y\pi_y(m)u_{\ell y}$, since
$\sum_z p_{yz}(m)(v_{yz}(m)-q_{\ell y})=0$.
The displayed sum is affine in $m$ with slope bounded by $2$.
Its class average at $m=\mu_\ell$ is zero after averaging the
classes with their reference probabilities, by the definition of
$u$ in the witness. The moment errors and the site variation bound
thus imply
$$
                       |[e]|\le .34\cdot66\Delta+10^{-67}.          \tag{14}
$$

### A common conditioning for the two changed experiments

Telescope $h_{D_1}(U^B)-h_{D_1}(U^A)$ by replacing one transition
at a time. For the current site write $O$ for all other signs, using
$B$ on preceding sites and $A$ on following ones. Put
$$
 \mathcal J_i=(G,D_1,i,O),\qquad
 b'=\mathbb E[xU_i\mid\mathcal J_i],\qquad
 R_i=\mathbb E[xU_i\mid G,F,i,O]-v .
$$
This $b'$ refers to the old sign at the tested site.
Since each other operation uses only the input words, its own old
sign and its own coins, conditional Jensen as in (3) gives
$[R_i^2]\le4.68\Delta$. At the same conditioning the old mean is
a mixture of the full conditional means $v_{yz}(b_{\rm full})$.
Consequently $b'$ belongs to the exact witness interval at fixed
$y,z$, and
$$
            \mathbb E[v+R_i\mid\mathcal J_i]=b'.                   \tag{15}
$$
The two new conditional means are $b'+\epsilon a(b')$ and
$b'+\epsilon\mathbb E[e-\rho R_i\mid\mathcal J_i]$, respectively.
The entropy difference at those means is bounded below by its
linear part at $b'$ minus $7\epsilon^2$.
In fact the first sign divergence has a favorable sign in the
difference, the second velocity has magnitude at most $.72(1+.92)$,
and the second derivative of the negative sign entropy is
$1/(1-s^2)$ on the interval of means. We obtain
$$
 2\{h_{D_1}(U^B)-h_{D_1}(U^A)\}\ge
 -2\epsilon[(e+wb'+\tau-\rho R_i)H(b')]-14\epsilon^2.              \tag{16}
$$

Using (1) at $b'$ in (12), (13), (16) leaves a term
$$
                    [R_i(2\rho H(b')-J_{yz}(b'))] .               \tag{17}
$$
This follows from (15), since
$[(v-b')J_{yz}(b')]=-[R_i J_{yz}(b')]$. For each fixed
$\ell,m,y,z$ the coefficient in (17) has magnitude below $6.4$
and range below $3.6$ as $b'$ varies in its interval.
For the range bound the program subdivides each full Bernstein
interval of $J$ into 16 equal parts by exact bisection. On each
part it bounds $J$ by its control values and $H$ by its endpoint
values with outward errors. This is done at $\rho=0,.72$.
The oscillation is a supremum of affine functions of $\rho$ and
therefore convex, proving the bound between these two values.
This argument does not assume monotonicity of $J$.

Subtract the midpoint of the coefficient range. The remaining
coefficient has magnitude at most $1.8$. The midpoint depends
only on $(\ell,m,y,z)$, so its product with $R_i$ has expectation
equal to its product with $\zeta_i$. Combining Cauchy–Schwarz
and (11) bounds (17) in absolute value by
$$
                 1.8\sqrt{4.68\Delta}+6.4\cdot132\Delta .           \tag{18}
$$

### Total cost

Use (9), (12), (13) and (16) in (10), then divide by $\epsilon$.
The terms proportional to $\zeta_i$ have a combined coefficient
bounded by $13$, since
$$
 |\Phi'|<5,\qquad |\sigma|<1.45,\qquad H(r)<.45,\qquad \rho<.72 .
$$
Apply (11), (14) and (18), and use the nested site variation bound
once more to replace $[K_{\ell yz}(m)]$ by its reference average,
costing at most $66\Delta$. The total additional linear coefficient
in $\Delta$ is bounded by
$$
                  132(13+6.4)+.34\cdot66+66<3000 .
$$
The two Taylor costs together are below $100\epsilon$ after
division. This gives (2).

## Reproduction

From this directory run

    python3 -I -B ../root/sharp.py
    python3 -I -B projection.py

The first program checks the witness and the second checks the
projection, velocity, oscillation and charge estimates. The second
uses only standard-library arithmetic and the local witness data.
The decimal output is for inspection. The assertions use fractions.


## Optional class and row refinement

For a smaller averaged coefficient one may instead set
$\lambda_1=132000$, keeping $\lambda_2=612$. Only (9) changes in
the use of the result. Let $M_{\ell yz}(m)$ be the piecewise
constant function returned by `KTABLE` in the verifier, using eight
equal subintervals of $[q_{\ell,-},q_{\ell,+}]$ in increasing order.
The four coefficients following the two endpoints use the order
$(++,+-,-+,--)$. Either adjacent bound works at an interior endpoint.
Then a valid replacement for (9) is
$$
 \mathcal D_3(\epsilon)-\mathcal D_3(0)
 \le 612d_0+\epsilon
   [M_{\ell yz}(m)\{v_{yz}(b_{\rm full})-v_{yz}(m)\}^2].           \tag{19}
$$
To apply this refinement in (2), replace
$2\cdot5400000\cdot4.68\Delta$ by twice the bracket in (19).

Here is the extra sign argument. At level 1 use (6) only on the
event $u_1\delta_1\ge0$, which is measurable at $\mathcal H_1$.
There its added term is nonnegative by monotonicity of $C$.
Otherwise keep $C(n_1,q_1)$ and the coefficient $d_1-d_0(t)$
unchanged. In the latter case
$u_1 C(n_1,q_1)\le u_1 C(q_1,q_1)$, and $q_1$ itself is in the
nominal interval because the two underlying rows bracket it. This
preserves the margin $g_1$ there too. Thus only zero and the
nonnegative end of the correction interval are needed for $c_{10}$.

For each frozen cell the program uses twelve subintervals for the
coefficient bounds and fixes $z$ when enclosing $\rho$. It continues
to allow both signs in the bounds on the actual projected means.
All intervening square completions are pointwise after the one
substitution in the expectation in (6). The resulting coefficient
multiplies $\delta_0(t)^2$ at that same point. The final conditional
Jensen argument remains valid with this weight because $\ell,y,z,m$
are known given $G,F,i$, and remain fixed over the physical flow.
This proves (19). The total average with the smaller weights needs
the true conditional two-draw law at $b_{\rm full}$.


## A refinement with both prior means

The separate [refinement verifier](refine_projection.py) permits
$M_{\ell yz}$ in (19) to depend also on $b_{\rm full}$. Use
$\lambda_1=88500$, $\lambda_2=569$ and $\lambda_3=1$ throughout
this version, including the coefficient of $d_0$ in (9).
The following gives the justification of its two tables.
All other data are exactly those of the previous comparison.

First, for $h_j$ in (7) and (8), use the lower bound
$$
 h_j=\int_0^1 \frac{dt}{1-(q_j+t\delta_j)^2}
   \ \ge\ \frac{1}{1-(q_j^2+q_j n_j+n_j^2)/3}.
$$
This is Jensen's inequality. At the initial reference mean, minimize
the quadratic numerator of the subtracted term over the allowed
interval for $n_j$ by projecting $-q_j/2$ into the interval.
Motion of the reference mean by at most $\epsilon$ changes the
average of the squared argument by at most $2\epsilon$. The lower
bound $1$ is always permitted. For the first level, work separately
on the two signs of $u_1\delta_1$ using also the corresponding
smaller interval for the possible values of $n_1$.

In (6) use the substitution precisely when
$u_1\delta_1\ge0$ and
$u_1(C(n_1,q_1)-C(\bar v,q_1))>0$.
This event is measurable at $\mathcal H_1$ before taking any
expectations. Otherwise keep the true $C(n_1,q_1)$ and the
uncorrected coefficient $d_1-d_0(t)$. Thus the first damping
coefficient is always at least $.00594$ and also at least
$d_1-u_1C(n_1,q_1)$. On the negative half, already
$d_1-u_1q_1/(1-q_1^2)$ is a lower bound. Use these facts and the
sharper field intervals in (7) and (8). This gives the first refined
table, `KTABLE2`, with the same format as `KTABLE`.

For the final table, `KTABLE3`, additionally subdivide the range of
$|\delta_1|$ into eight intervals on each half. Let $[a,b]$ be one
of them. The same Jensen lower bound and the same endpoint upper
bound on the field slope apply on the restricted range. At $t=0$
one has $C(q_1,q_1)=q_1/(1-q_1^2)$, with a variation cost below
$100\epsilon$ over the step. On the positive half use the upper
bound
$$
 u_1\{C(n_1,q_1)-C(q_1,q_1)\}
       \le\frac{|u_1|H_1^{\max}b}{3(1-q_1^2)} .
$$
On the negative half an upper bound is $-|u_1|a/10$.
Indeed the field argument in $\mathcal L$ is at most $2.6$ in
magnitude as the means are bounded by $.92$ and $.76$.
For $|s|\le2.6$,
$$
 \mathcal L'(s)=s^{-2}-(\sinh s)^{-2}
 \ge \frac{12+s^2}{(6+s^2)^2}> .1
$$
by $|\sinh s|\ge |s|+|s|^3/6$, with the continuous value at zero.
Use also $H'\ge1$. These estimates give the additional lower bounds
on $g_1$ in the verifier.

To justify taking the last table on rectangles of $(m,b_{\rm full})$,
first fix the cell of $m$ only. For each half, interval and endpoint
weight $w$ in the first-level estimate, write
$L_*=wc_{10}+2 k_2c_0c_1$ and $G_*=wg_1-k_2c_1^2>0$.
After elimination of the last two levels we have an upper bound
on the combined derivative by the expectation of the following
function evaluated at $\delta_0(t)$:
$$
 f(s)=k_2c_0^2s^2+
   \max_{[a,b],w}\ \sup_{a\le t'\le b}
        \{L_* |s|t'-G_* t'^2\}.
$$
All coefficients here are determined by $G,F,i$ and the cell of $m$.
Both halves are included in the maximum. In particular there is no
dependence on the current unobserved conditioning or on
$b_{\rm full}$. This function is convex and nondecreasing in $|s|$,
so the same conditional Jensen argument as in (9) bounds
$[f(\delta_0(t))]$ by $[f(\delta_0(0))]$.

Only now fix the cell of $b_{\rm full}$ and enclose
$|\delta_0(0)|=|v_{yz}(b_{\rm full})-v_{yz}(m)|$
in $[s_-,s_+]$ using monotonicity on the two intervals.
For $s\ne0$ the optimization of $f(s)/s^2$ reduces to maximizing
$L_* t''-G_*t''^2$ on $a/s_+\le t''\le b/s_-$, with no upper
restriction when $s_-=0$. Project $L_* /(2G_*)$ onto this interval.
For $s=0$, $f(0)=0$. This proves (19) with the two-argument
coefficient returned by `KTABLE3`, using the new weights stated
above. Its rows consist of both endpoints of the $m$ cell, both
endpoints of the $b_{\rm full}$ cell, and the four coefficient
bounds in order $(++,+-,-+,--)$. The argument works for any positive
integer subdivision count for which the stated verifier completes
with all assertions enabled.
