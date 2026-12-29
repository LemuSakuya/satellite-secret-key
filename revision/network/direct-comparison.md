# A finite two-channel comparison without a second restriction

This note uses the four-vertex certificate in
[the working paper](../../paper/witness.tex).
After the first restriction and the second posterior draw, regenerate
the product output given all four vertices. Stop there. Neither the
center pair nor either triple with one leaf needs a product approximation.
The argument also applies to any finite law satisfying the assumptions
below.

All entropies, logarithms and divergences are in nats. The function
$H(x)=\operatorname{atanh}(x)$ denotes a sign field. Write $L(x)$ for
the entropy of the sign law $B(x)$ of mean $x$ and
$D_s(x\Vert y)=D(B(x)\Vert B(y))$.

## Finite inequality

Let $G$ include the finite tested set $R$ and let $N=\mathbb E|R|>0$.
Use $[f]=N^{-1}\mathbb E\sum_{i\in R} f_i$ and
$h_D(V)=N^{-1}\mathsf H(V\mid G,D)$, allowing $D$ to be empty.
Set
$$
 C=(Y_1,Y_2),\qquad D_j=(C,X_j),\qquad
 F=(C,X_1,X_2),\qquad E_j=(X_1,Y_j).
$$
All words in conditioning variables remain whole. Conditional on
$G,F$, the old observation $V$ has independent signs. Write $x=X_{1i}$,
$y=xY_{1i}$, $z=xY_{2i}$. The oriented sign $xV_i$ has mean $v$,
a function of $G,F,i$. The law with $V$ is invariant under exchanging
$X_1,X_2$.

Use two channels, both product given $G,F$. The first, $A$, replaces
$v$ by $v+\epsilon a(v)$, where $a(v)=-wv-t$ and
$$
 (w,t)=
 \begin{cases}
 (s_0+s_1,(s_0-s_1)y)&y=z,\\
 (s_2,0)&y\ne z.
 \end{cases}
$$
Here $s_j\ge0$, $\epsilon w\le1$. This is a physical flip of
probability $\epsilon(w+x t V_i)/2$ using only $G,C,V$. In particular
the exchange symmetry persists. The second channel, $B$, replaces
$v$ by $v+\epsilon e$ for any $G,F,i$-measurable velocity $e$.
Assume the means and the references below remain strictly interior.

For $q=q^*_{yz}$ with $q^*_{-y,-z}=-q^*_{yz}$, let
$T_q f(v)=f(q)+(v-q)f'(q)$. The physical reference $xq$ then
depends only on the two center signs. Define
$$
 \Phi(v)=-a(v)H(v),\quad
 \Lambda_A(v)=D_s(v+\epsilon a(v)\Vert v),\quad
 \Lambda_B(v,e)=D_s(v+\epsilon e\Vert v).
$$
Use the two old conditional informations and edge errors
$$
 \begin{aligned}
 j_1&=N^{-1}I(X_1;X_2\mid G,C,V),&
 j_2&=N^{-1}I(Y_1;Y_2\mid G,X_1,V),\\
 d_j(W)&=N^{-1}\mathbb E D\left(P_{W\mid G,E_j}
        \middle\Vert\prod_{i\in R} B(k(X_{1i}+Y_{ji}))\right),&
 \kappa&=H(2k)/2,\qquad \sigma=\kappa(2+y+z).
 \end{aligned}
$$
Let $V^A,V^B$ denote the two changed outputs. Define the signed quantity
$$
 E_0=j_1+2j_2+
  2\sum_{j=1}^2\{d_j(V)-d_j(V^B)\}
       +2\{h_{X_1}(V)-h_{X_1}(V^B)\}.
$$
No smallness assumption on $E_0$ is implicit. One may drop the negative
edge terms and use an upper bound on the entropy loss at $X_1$.
Alternatively, in the expression $j_2+h_{X_1}(V)-h_{X_1}(V^B)$ one
may replace both terms together by
$N^{-1}\mathsf H(D_1\mid G,V)+h_\varnothing(V)-h_\varnothing(V^B)$
as a sufficient upper charge in the proof below.

For a fixed ordering of $R$, let $\mathcal J_i$ consist of $G,D_1,i$
and all other outputs, using $B$ on preceding signs and $A$ on following
signs. Draw these outputs independently given $G,F$. Put
$b=\mathbb E[v\mid\mathcal J_i]$ and
$\bar e=\mathbb E[e\mid\mathcal J_i]$. Then
$$
\boxed{
 \begin{aligned}
 &[\Phi(v)+T_q\Phi(v)+2\sigma e-2\{wv+t+e\}H(b)]\\
 &\quad\le E_0/\epsilon+
    [\Lambda_A(v)-T_q\Lambda_A(v)+2\Lambda_B(v,e)]/\epsilon .
 \end{aligned}}                                                   \tag{1}
$$
The mixed history has the exact conditional mean property
$[f(\mathcal J_i)(v-b)]=0$ for every bounded $f$. In particular the
paper's mixture certificate applies unchanged. Its inequality is used
conditional on $\mathcal J_i$, which contains $y,z$. The construction
requires no stability of a posterior under simultaneous changes of
many signs.

### Proof

Write $\Delta^J h_D=h_D(V^J)-h_D(V)$ for $J=A,B$.
Expand the two conditional mutual informations at the old and changed
outputs, using nonnegativity at the changed outputs. Symmetry at $A$
gives
$$
 \begin{aligned}
 \Delta^A h_C+\Delta^A h_F-2\Delta^A h_{D_1}&\le j_1,\\
 \Delta^B h_{D_1}&\le j_2+\Delta^B h_{E_1}+\Delta^B h_{E_2}
                               -\Delta^B h_{X_1}.
 \end{aligned}
$$
The edge cross entropies have total change $-\epsilon[\sigma e]$.
Subtract the two changed edge divergences and add the old ones.
Adding twice the second inequality to the first now gives
$$
 \Delta^A h_C+\Delta^A h_F
    +2\{h_{D_1}(V^B)-h_{D_1}(V^A)\}+2\epsilon[\sigma e]\le E_0.        \tag{2}
$$
For the optional charge above, instead bound
$\mathsf H(D_1\mid G,V^B)$ by the sum of the two edge entropies
given $G,V^B$. Expanding these entropies gives the same second
inequality with the old conditional entropy difference
$\sum_j\mathsf H(E_j\mid G,V)-\mathsf H(D_1\mid G,V)$ in place of
$Nj_2$ and with $-\Delta^B h_\varnothing$ in place of
$-\Delta^B h_{X_1}$. That old difference is at most
$\mathsf H(D_1\mid G,V)$.

At $F$ the entropy change is exactly
$[\epsilon\Phi(v)-\Lambda_A(v)]$ by the sign entropy identity
$L(v+h)-L(v)=-hH(v)-D_s(v+h\Vert v)$.
At $C$, compare against the product of means $xq$ and its image
under $A$. Relative entropy cannot increase by data processing,
even for a completely dependent output at this conditioning.
Consequently $\Delta^A h_C$ is bounded below by the difference of
the two cross entropies. The sign cross entropy of mean $v$ against
$q$ equals $T_q L(v)$. As $v\mapsto v+\epsilon a(v)$ is affine, the
difference of cross entropies is exactly
$[T_q(\epsilon\Phi-\Lambda_A)(v)]$. In this computation the orientation
can use $x$ even though it is not given at $C$, because the physical
transition and reference are $C$-measurable.

Telescope the single difference $h_{D_1}(V^B)-h_{D_1}(V^A)$ by
replacing one sign at a time from $A$ directly to $B$. Other outputs
have the same joint law with the input at that step. The two
conditional oriented means are $b+\epsilon a(b)$ and
$b+\epsilon\bar e$. The sign entropy identity gives the exact difference
$$
 -\epsilon[(e-a(v))H(b)]+[\Lambda_A(b)-\Lambda_B(b,\bar e)] .
$$
Substitution in (2) proves (1) with the sharper numerator
$$
 [\Lambda_A(v)+T_q\Lambda_A(v)-2\Lambda_A(b)
                         +2\Lambda_B(b,\bar e)] .                 \tag{3}
$$
Joint convexity of divergence makes $\Lambda_A$ convex and
$\Lambda_B$ jointly convex in its two arguments. Thus
$[\Lambda_A(b)]\ge[T_q\Lambda_A(v)]$ and
$[\Lambda_B(b,\bar e)]\le[\Lambda_B(v,e)]$. This proves (1).

## Explicit constants for the paper's witness

For the original [field table](../../proof/field_square.dat)
and $0<\epsilon\le\tau=4\cdot10^{-5}$ the rational check gives
$$
 \frac{\Lambda_A(v)-T_q\Lambda_A(v)+2\Lambda_B(v,e)}{\epsilon^2}
 \le .497                                                        \tag{4}
$$
pointwise on its entire state space. Write $\ell=xX_{2i}$,
$q_{\ell y}=\tanh(\kappa(1+\ell)+(2\kappa-H(r))y)$,
$\mu_+=r/P$, $\mu_-=0$ and
$P=(1+r^2+(c-r^2)^2/(1-r^2))/2$. Here $r=.42,c=.36$,
$k=r/(1+c)$ and $v=\tanh(H(q_{\ell y})+H(q_{\ell z})-H(m))$
with $q_{\ell,-}\le m\le q_{\ell,+}$.
The table uses $e=u_{\ell y}-d_{\ell y}(m)(v-q_{\ell y})$.
If $p_{yz}(m)$ is the paper's conditional draw law, put
$$
 \delta_{\rm law}=\|P_{\ell,m,y,z}-P_{\ell,m}p_{yz}(m)\|_{\rm TV},
 \quad \delta_\ell=[1_{\{xX_{2i}=\ell\}}(m-\mu_\ell)].
$$
The laws use the site average in brackets. The average coefficient in
(4) is at most
$$
 .115+.008\,|\Pr(\ell=+)-P|
     +.9|\delta_+|+.119|\delta_-|+.497\delta_{\rm law}.            \tag{5}
$$
Indeed its average under $p_{yz}(m)$ at each $(\ell,m)$ is bounded
above by $.111-.9(m-\mu_+)$ in the positive class and
$.119+.119(m-\mu_-)$ in the negative class. The pointwise coefficient
is nonnegative by convexity, so the last term follows by the range
bound for total variation. Exact moments are not needed for (4).

For the three-vertex bridge in the paper, with $w_+=1,w_-=.76566$,
$\rho_+=.65443$ and $\rho_-=P(\mu_+-\rho_+)/((1-P)w_-)$, one has
$$
 D_s(m+\epsilon w_\ell(\rho_\ell-m)\Vert m)\le .04\epsilon^2.     \tag{6}
$$
Only the upper estimate on this divergence is charged. In fact at
the leaf pair, data processing relative to the product of its true
marginals lower bounds the entropy increment by the sum of marginal
increments. This part alone requires no product approximation.

For $\epsilon=4\cdot10^{-5}$, the combined loss from the two
finite perturbations after division by $\epsilon$ is below
$(.497+1.545\cdot.04)\epsilon<.00002236$. Compared to the
paper's scalar separation $.00003837$, this leaves more than
$.000016$ before charging any of the projection, recovery, and local
law errors. This arithmetic is not a rate separation on the source.

## How the rational checks work

Run `python3 -I -B verify_direct.py` in this directory. The script
uses the original table and no external modules. The output file
[verify_direct.txt](verify_direct.txt) gives decimal diagnostics.
Assertions use fractions. Each of the $2\cdot140\cdot4=1120$ cells
covers an entire closed interval of $m$ at fixed $\ell,y,z$.

For any velocity $f$,
$$
 \frac{D_s(v+\epsilon f\Vert v)}{\epsilon^2}
  =\int_0^1 (1-u)\frac{f^2}{1-(v+u\epsilon f)^2}\,du .
$$
Split the denominator into half the sum of reciprocal linear factors.
For $f=a(v)$ the tangent remainder of
$a(v)^2/(1+s(v+\theta a(v)))$, $s=\pm1$, is exactly
$$
 \frac{(v-q)^2(w-st)^2}
 {(1+s(v+\theta a(v)))(1+s(q+\theta a(q)))^2}.
$$
The calculation uses the tangent of a quadratic divided by an affine
function. The script takes the minimum of each positive denominator
factor over $0\le\theta\le\tau$ and the full cell using endpoints,
then weights each sign by $1/4$. For $B$ the bound is
$e_{\max}^2/(1-(|v|_{\max}+\tau e_{\max})^2)$ including its factor
two. Monotonicity of $v$ in $m$ and linear interpolation of $d$
justify bounding the bilinear velocity over the rectangle of endpoint
ranges. Formula (5) uses
$$
 p_{yz}(m)=\pi_y(m)\pi_z(m)
   \frac{1+q_{\ell y}q_{\ell z}-m(q_{\ell y}+q_{\ell z})}{1-m^2},
 \qquad \pi_+(m)=\frac{m-q_{\ell,-}}{q_{\ell,+}-q_{\ell,-}},
$$
with $\pi_-=1-\pi_+$, by bounding each nonnegative factor on the
cell. Formula (6) uses joint convexity and the two endpoint bounds.

### Validity of the contraction steps at positive time

The first comparison is the change conditional on both leaves
and the first center. Write $a=q_{\ell y}$, $u=u_{\ell y}$,
$d=d_{\ell y}(m)$. At time $h$ the row mean is $v_h=v+he$,
the reference is $a_h=a+hu$ and the velocity in the current mean
coordinate has slope $-d/(1-hd)$. In any mixture the derivative of
the row divergence has the sign of
$$
 u C(v_h,a_h)-d/(1-hd),\quad
 C(V,A)=\frac{A+\mathcal L(H(V)-H(A))}{1-A^2},\quad
 \mathcal L(t)=\coth(t)-1/t
$$
away from the reference, with $\mathcal L(0)=0$. This follows
by differentiation and factoring out the nonnegative
$(v_h-a_h)(H(v_h)-H(a_h))$. Monotonicity of $\mathcal L$ reduces
the comparison to the two endpoint rows, including a degenerate
reference. To pass from a scalar comparison to products, replace
one site at a time and expand divergence first on all other signs.
Their law is unchanged in that step, so the same conditional mixing
weights are used at both endpoints of the step.

For all real $t$, $0\le\mathcal L'(t)\le 1/3$ and
$|\mathcal L''(t)|\le2/3$. The first derivative is a variance under
exponential tilting of a uniform variable on $[-1,1]$. Its formula is
$1/t^2-1/\sinh^2 t$. For $|t|<\sqrt3$ use
$\sinh^2t\le t^2/(1-t^2/3)$ from the power series, since successive
coefficients have ratio at most $1/3$. Outside that range use
$1/t^2\le1/3$. The second derivative is the centered third moment,
bounded in absolute value by twice the variance.

At time zero $H(v)-H(a)=H(q_{\ell z})-H(m)$. On a cell $[m_0,m_1]$
with $M=\max|m|$, the chord error for $uC(v,a)$ is bounded by
$$
 \frac{|u|(1+M)(m_1-m_0)^2}{12(1-a^2)(1-M^2)^2}
$$
by the preceding first and second derivatives. For the time variation
use $|a_h|\le A$, $|v_h|\le V$, $|e|\le E$ as verified on that cell.
The field difference has derivative bounded by
$D=E/(1-V^2)+|u|/(1-A^2)$ and absolute value below $.6$, hence
$|\mathcal L|\le.2$. Thus the time derivative of $uC$ in absolute
value is at most
$$
 |u|\left\{\frac{|u|+D/3}{1-A^2}
       +\frac{2A|u|(A+.2)}{(1-A^2)^2}\right\}.
$$
The comparison slope $d/(1-hd)$ is increasing. Subtracting the
chord error and $\tau$ times the time derivative bound from the
smaller nodal slack proves the first comparison throughout.

The next comparison and the bridge use two fixed rows $v,a$ for
a row and its reference, with respective velocities $e,c_0$.
At time zero the derivative of their divergence is
$e(H(v)-H(a))-(v-a)c_0/(1-a^2)$. At time $h$ its second derivative is
$$
 \frac{e^2}{1-v_h^2}-\frac{2ec_0}{1-a_h^2}
       +c_0^2\frac{1+a_h^2-2a_hv_h}{(1-a_h^2)^2}.
$$
The script bounds the positive terms using the largest absolute
row means. It bounds the signed middle term by the larger of the
values at zero and at the largest absolute reference. The resulting
derivative stays negative at both endpoints. For an affine velocity
$f(x)=f_0+f_1x$ the second derivative, in mixture mean $x$, of the
time derivative of the divergence is $2(f_1+f_0x)/(1-x^2)^2$.
It has at most one sign change. At the reference the function and
its first derivative vanish. Negative endpoint values force negative
curvature there, so the tangent on the concave region and the chord on
any remaining convex region prove the desired sign on the whole
mixture interval.

The final effective velocities have opposite signs, negative on the
row of mean $2k$, positive on the zero row. Thus the affine map is
a physical random reset at rate equal to the difference of these
velocities divided by $2k$, using only the first leaf. The pooled
drift is exactly zero in the bridge and in $(-1.1\cdot10^{-7},0)$
in the square. These checks specify comparisons of exact product
channels. Any transfer costs from approximate projections remain
separate.

Field values use range reduction of $(1+x)/(1-x)$ to $[1,2]$ and
the first 37 odd powers of the corresponding inverse hyperbolic
tangent series. The tail is below $3^{-75}(9/8)/75$ and rounding
each half log to $10^{-35}$ gives total error below $10^{-32}$.
The only nonzero field difference inverted is checked to exceed
$.001$ in magnitude, so the nodal slack allowance $10^{-24}$
covers its error.
