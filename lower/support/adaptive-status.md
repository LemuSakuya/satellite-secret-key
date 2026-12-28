# Status costs that use the subproblem prior and public parity

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Choosing a slope for each auxiliary prior

Use the pattern totals $H_M(w)$ of the pooled proof, with the
same lower credits for odd splits. Write
$$
 g_w=\frac{H_M(w)}{\binom Mw},\qquad d_w=\lceil w/2\rceil,\qquad
 b_w=d_w\min_{1\le t\le w}\frac{g_t}{d_t}
$$
for $w\ge1$, with $b_0=0$. For a positive endpoint $s$ choose a
lower bound on
$$
 \alpha(s)=
 \frac{\mathbb E_{W\sim {\rm Bin}(M,s)} b_W}
      {\mathbb E_{W\sim {\rm Bin}(M,s)} d_W}.
$$
The quotient is nonincreasing in $s$. Indeed, on weights $w\ge1$
the probability measure proportional to
$d_w\binom Mw s^w(1-s)^{M-w}$ has an increasing likelihood ratio
as the parameter grows. Its expectation of the nonincreasing
function $b_w/d_w$ therefore decreases. Also $b_w\le g_w$.
It follows that this single endpoint supplies a slope valid for
all $0<r\le s$. The program can round the ratios down and take
their running minimum, including an initial cap of four.

At the current subproblem prior $r$, take $s$ to be the next
multiple of $1/4096$ at or above $r$. A positive certified slope
gives saving at least $(1-2^{-20})\alpha(s)r$ by the finite depth
argument in the pooled proof. The implementation rounds this down
again. A nonpositive certificate calls for ordinary one-way
compression, with saving zero.

## Three more auxiliary levels

The following improvement uses only the original two observation
channels of the test. Let $A_{n,m}(w)$ count, over all errors of
weight $w$ in length $n$, the singleton subcalls at size $m$ whose
selected error equals one. The call count is independent of the
state, since the sizes and statuses determine the splits. It
vanishes for $n=1$. At even weight use
$$
 A_{n,m}(w)=A_{n-1,m}(w)+A_{n-1,m}(w-1)
       +\mathbf 1_{\{m=n\}}\binom{n-1}{w-1}.
$$
At odd weight add the two child counts with the binomial multiplicities
of the opposite child, as in the odd recurrence of the pooled proof.
The program verifies
$\sum_m A_{n,m}(w)=\lfloor w/2\rfloor\binom nw$.

Set $t_j=j/1024$ and let $a_j$ be the preceding rounded depth-20
slope for all $r\le t_j$. Start with $\beta_j=a_j$. At the next
level use a hidden block of size $M$ at any prior $r$ in
$(t_{j-1},t_j]$. The singleton prior at size $m$ is bounded above by
$$
 s_m(t_j)=
 \frac{t_j[1-(1-2t_j)^{m-1}]}{1+(1-2t_j)^m}
 \le t_j.
$$
This follows by monotonicity of the numerator and denominator on
$[0,1/2]$. Put $k(j,m)=\lceil1024s_m(t_j)\rceil$. The previous
level's saving per incoming error is at least
$\beta_{k(j,m)}\ge a_j$ in that subproblem.

When $a_j>0$, the hidden primary saving before child improvements
is at least $a_j\,\mathbb E d_W$ for $W\sim{\rm Bin}(M,r)$.
Counting every singleton error at slope $a_j$ gives the remaining
$a_j\,\mathbb E\lfloor W/2\rfloor$. We can then credit
$\beta_{k(j,m)}-a_j$ per singleton error at size $m$.
A lower bound on that size's expected count divided by $Mr$ is
$$
 b_{j,m}=\frac1M\sum_{w=2}^M A_{M,m}(w)
    \min_{x\in\{t_{j-1},t_j\}} x^{w-1}(1-x)^{M-w}.
$$
The endpoint minimum suffices by unimodality. Hence an improved
slope on this interval is
$$
 a_j+\sum_{m:\ k(j,m)<j} b_{j,m}(\beta_{k(j,m)}-a_j).
$$
Contributions with $k(j,m)=j$ may be omitted since they are
nonnegative. At $a_j=0$ use zero for that interval. Taking a
running minimum from the first interval through $j$ gives a slope
valid for every prior up to $t_j$. Repeat three times. The program
uses the better of this result and the original depth-20 bound
on the finer grid. The construction always has finite depth.

## Extra observation in an even state with a public XOR

For primary nodes in state $U$ of even status and sizes two through
eight, there is another option for their first-position call.
The XOR on the node is publicly known. Retain it when bounding
that call's direct leakage. All primary direct answers can be
charged jointly first, and then the auxiliary disclosures
conditionally on those primary answers. At an address in this
queue use only the node's known XOR and the observations of its
members. The contributing nodes lie in distinct primary blocks.
Given the first position's error $z$, the remaining positions
have parity $z$ as well. The public XOR therefore supplies a
second observation of the selected fair bit through the remaining
positions' XOR. The two observations are independent given that
bit and the true statuses, with the first-position observation
independent of the remaining status pattern.

For sign means define $Z_{z,l}$ to be the $2l$-th moment from the
first observation and $Y_{z,l}$ the corresponding moment for the
remaining XOR conditional on its status $z$. The latter is the
conditional mean of the product of the constituent moments and
is computed by adding one position at a time. Let
$c_l=1/[2l(2l-1)\ln2]$. The combined entropy deficit is
$$
 \sum_{l\ge1} c_l
 \bigl[Z_{z,l}+(1-Z_{z,l})Y_{z,l}\bigr].
$$
Indeed conditional on the separate observations, the XOR of
the two independent input bits has a posterior sign mean equal
to their product. Subtract its entropy from the sum of the two
individual posterior entropies to obtain the posterior entropy
of one bit when their XOR is known. The displayed expression
is nondecreasing in both moment arguments.

To bound the clean combined second moment, write $x,y$ for lower
bounds on the separate second moments. Conditional on individual
absolute sign means $u,v$, the combined squared sign mean averaged
over orientations is
$$
 \frac{u^2+v^2-2u^2v^2}{1-u^2v^2}.
$$
This follows from the two posterior magnitudes
$|u\pm v|/(1\pm uv)$ with probabilities $(1\pm uv)/2$.
As a function of $u^2,v^2$ the fraction is separately convex
and nondecreasing. Independence and two uses of Jensen give the
lower bound $x+(1-x)^2y/(1-xy)$, with value one at $x=1$.
Each higher even moment is at least the corresponding power of
this bound and at least its old value by conditional Jensen.
The deficit of a clean XOR of length $j$ is also at least the
$j$-th power of the one-position deficit by Jensen with weights
$c_l$. These estimates yield improved inputs for the depth-20
slope at this address. The choice can always revert to the
previous bound.

## Primary recursion

Here use conditional savings per block at known status, before
charging the acquisition of the initial XOR in state $H$.
At size one take $H_1^0=H_1^1=0$ and $U_1^z=-e_z$.
Write $P_j,Q_j$ as in the pooled proof with prior $p$.
At an even node of size $m$ let $r=pQ_{m-1}/P_m$ and
$T=(1-r)H_{m-1}^0+rH_{m-1}^1$. With the applicable child
slopes $a$ for $H$ and $a'$ for $U$ use
$$
 H_m^0=T+ra,\qquad U_m^0=T+ra'-1+L_m^{\rm rem}.
$$
The last credit uses the XOR on the remaining set after subtracting
the maximal proper direct descendants. Only direct answers of the
primary call enter this calculation. For each moment order start
with $R_1^z=Z_{z,l}$. Then
$$
 R_m^0=(1-r)Z_{0,l}R_{m-1}^0+r Z_{1,l}R_{m-1}^1 .
$$
Use the first 32 positive terms of
$\sum_l c_l R_m^0$ or the all-clean lower bound
$(1-p)^m L_m/P_m$, whichever is larger.

At an odd node split into $i,k$ and let $t=P_iQ_k/Q_m$.
As in the [two-channel recursion](early-status.md), only the
second child of a hidden odd node contributes to its remaining set.
Thus
$$
\begin{aligned}
 R_m^1&=tR_k^1+(1-t)R_k^0,\\
 H_m^1&=h_2(t)+t(U_i^0+H_k^1)+(1-t)(U_i^1+H_k^0),\\
 U_m^1&=h_2(t)+t(U_i^0+U_k^1)+(1-t)(U_i^1+U_k^0).
\end{aligned}
$$
For the primary block maximize each of the two odd-state lower
endpoints separately. Try all $1\le i<m$ up to size 14 and the
four integers from $\lfloor m/2\rfloor-2$ through
$\lfloor m/2\rfloor+1$ thereafter, choosing the first maximizer.
Compute $R_m^1$ with the split selected for $H_m^1$.
These are savings against the chain rule for the error entropy.
In particular the odd split receives its actual split entropy
credit. For every primary size from two to $M$ compare
$$
 \frac{P_mH_m^0+Q_mH_m^1}{m},\qquad
 \frac{h_2(Q_m)+P_mU_m^0+Q_mU_m^1}{m}
$$
with zero. The retained lower bound on saving yields an upper cost
by subtraction from $h_2(p)$. The routine returns zero saving
when $p\ge1/2$.
