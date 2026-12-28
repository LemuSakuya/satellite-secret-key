# A uniform saving on intervals of the status prior

## The status problem

Use the [pooled protocol](pooled-status.md). On each input Alice
has a uniform bit $X$ and Bob has $X\oplus D$, with
$D\sim\operatorname{Bern}(p)$ independent of $X$. Both parties
learn both bits. The observer in the charge calculation knows the
errors and has a separate observation on each input. Direct XORs
cost their conditional entropy, compressed bins cost their full
lengths, and a saving is measured against $h_2(p)$ per input.
At a fixed queue address retain just the observations required
there. The [joint entropy argument](coding.md) allows the
charges for these different addresses to be added.

Write $P_m(p)=(1+(1-2p)^m)/2$ and $Q_m(p)=1-P_m(p)$ for the
probabilities of even and odd status on $m$ inputs. A node in state
$H$ has its two local XORs available to the parties with acquisition
charged elsewhere. In state $U$ the initial XOR is included in
the direct disclosures. The auxiliary blocks used below split an
odd node into halves, giving the first child state $U$ and the
second child the parent state. At an even node of size $m>1$ they
send a singleton to a further status call and keep the remaining
child in state $H$. The singleton prior is
$$
 s_m(p)=pQ_{m-1}(p)/P_m(p).
$$
It increases with $p$ on $[0,1/2]$ and is at most $p$.

For a size $n$ block with root $J\in\{H,U\}$ use the pattern
totals $J_n(w)$ of the [pooled proof](pooled-status.md) and
$A_{n,m}(w)$ of the [child count proof](adaptive-status.md).
The first total sums the savings over all weight $w$ patterns before
child savings and the root status entropy. The second counts singleton
errors equal to one sent from nodes of size $m$, summed over the
same patterns. In particular
$$
 J_n(w)\ge -n\binom nw,\qquad
 \sum_{m=2}^n A_{n,m}(w)=\lfloor w/2\rfloor\binom nw.
$$
The first inequality follows by induction since there are at most
$n$ direct charges of at most one bit per pattern. At an even
split one extra charge is allowed for a direct parent and the
remainder has size $n-1$. At an odd split the two child lengths sum
to $n$. At every odd split the credit $h_2(\lfloor m/2\rfloor/m)$
may be assigned uniformly to all visiting patterns, as in the
pooled proof.

## A finite system of lower bounds

Set $G=4096$. We seek nonincreasing nonnegative numbers
$\beta_j\le4$ for $1\le j\le\lceil Gp\rceil$ that give savings
per error uniformly for all priors up to $j/G$, with a specified
finite-depth loss below. Consider an input prior $x$ in
$((j-1)/G,j/G]$. For the singleton calls put
$$
 k_m=\lceil Gs_m(j/G)\rceil\le j.
$$
Temporarily credit their errors at $\beta_{k_m}$. For a candidate
auxiliary size $n$ and root $J$, the resulting block saving is
bounded below by
$$
 F_J(x)=\mathbf1_{\{J=U\}}h_2(Q_n(x))
 +\sum_{w=0}^n x^w(1-x)^{n-w}
 \left[J_n(w)+\sum_{m=2}^n A_{n,m}(w)\beta_{k_m}\right].       \tag{1}
$$
Indeed, each call's expected credited amount is its frequency
times its prior times the assigned slope. Summing the expected
number of ones over addresses gives precisely the terms in (1).
The $H$ root spends its initial entropy credit on a bin, while the
$U$ root has already included the direct XOR charge. It suffices
to certify $F_J(x)\ge nx\beta_j$ on this interval for one choice
of $n,J$, or to use a previously proved routine.

### Controlling the entire interval

Write $x=(j-1+\theta)/G$, $0\le\theta\le1$. In an auxiliary
calculation for (1), each error bit independently is a fixed one
with probability $(j-1)/G$, a fixed zero with probability
$(G-j)/G$, or an active $\operatorname{Bern}(\theta)$ bit with
probability $1/G$. These flags are used only to bound a polynomial.
No party has to know them.

Put $d=\min(5,n)$ and
$\tau=\Pr[\operatorname{Bin}(n,1/G)>d]$. For more than $d$ active
bits lower bound the contribution inside the expectation by $-n$
per pattern, using the direct charge bound and nonnegative child
slopes. For at most $d$ active bits fill in unused independent
$\operatorname{Bern}(\theta)$ trials to reach $d$. Conditional on
$t$ ones in those $d$ trials the order is uniform. The probability
of a particular pattern of weight $w$, restricted to at most $d$
active bits, has Bernstein coefficients
$$
 B_{t,w}=\frac{1}{G^n d!}
 \sum_{\substack{0\le r\le\min(t,w)\\
                  0\le s\le\min(d-t,n-w)}}
 \binom tr\binom{d-t}s(d-r-s)!\,
 (w)_r(n-w)_s
 (j-1)^{w-r}(G-j)^{n-w-s}.                             \tag{2}
$$
Here $(w)_r$ denotes the falling factorial. Choose $r$ active ones
and $s$ active zeros in the specified pattern. Their assigned
trials must realize that ordered string, of probability
$(t)_r(d-t)_s/(d)_{r+s}$. Multiplication by the remaining flag
probabilities gives (2). The basis weights are
$\binom dt\theta^t(1-\theta)^{d-t}$. For each $t$ the calculation
checks $\sum_w\binom nw B_{t,w}=1-\tau$ exactly.

The function $h_2(Q_n(x))$ is concave on $[0,1/2]$ since
$Q_n$ is concave with range there in $[0,1/2]$ and $h_2$ is
nondecreasing and concave on that range. Use the chord between
the two endpoints. Its coefficient at $t$ is its value $c_t$
at $x_t=(j-1+t/d)/G$. Define
$$
 \begin{aligned}
 g_{J,t}&=\sum_w B_{t,w}J_n(w)-n\tau+\mathbf1_{\{J=U\}}c_t,\\
 b_{t,k}&=\sum_{m:k_m=k}\sum_w B_{t,w} A_{n,m}(w).
 \end{aligned}
$$
For $j\ge2$ the program certifies each denominator below to be
positive. A sufficient bound on the candidate slope is
$$
 \beta_j\le\min_{0\le t\le d}
 \frac{g_{J,t}+\sum_{k<j}b_{t,k}\beta_k}{nx_t-b_{t,j}}.        \tag{3}
$$
This moves calls priced in the same interval to the left side
of the inequality. Multiplying (3) through and averaging with the
nonnegative basis weights proves the desired inequality for every
$x$ in the interval.

### Choosing the slopes and terminating the recursion

At each $j$ take the better of the two existing auxiliary bounds
at endpoints $j/4096$ and $\lceil j/4\rceil/1024$ from the
[prior-dependent calculation](adaptive-status.md). At $j=1$
keep this value. For $j>1$ compare it with (3) for both roots and
$n\in\{4,8,16,32,64,128,256\}$ satisfying $nj\le4G$. Cap the
maximum at four and at the preceding slope. All choices use only
the original channels and the prior. Equality between the best
certified value and the actual optimal slope is unnecessary.

With $a$ additional levels available, every prior $x\le j/G$
admits saving per input at least
$x(\beta_j-4\cdot2^{-a})$. At zero levels use ordinary compression.
For the induction step take the interval actually containing $x$.
The earlier routines already attain their certified lower bounds.
For an option from (3), the induction hypothesis loses at most
$4\cdot 2^{-(a-1)}$ per singleton error. Their expected count is
$\mathbb E\lfloor W/2\rfloor\le nx/2$ with
$W\sim\operatorname{Bin}(n,x)$. Divide by $n$ and use monotonicity
of the slopes. This proves the claim without an infinite protocol.
The primary calculation uses $a=40$, comparing again with the
two earlier routines.

## Additional primary options

Use the [primary recursion](adaptive-status.md) and
remaining XOR calculation with the new
singleton prices. The first three eligible singleton calls at a
small direct even node may still replace their individual prices
using the extra observation. The replacement compares with the
actual new price at that address. All hidden even nodes of sizes
through sixteen still split off a singleton, so these addresses
exist whenever the required preceding errors are zero.

For clarity let $R_m^z$ be the vector of lower even moments of
the remaining XOR for the chosen $H$ policy at size $m$ and
status $z$. Write $Z_z=R_1^z$ and
$L(R)=\sum_{\ell=1}^{32}R_\ell/[2\ell(2\ell-1)\ln2]$.
Products of vectors in the following rules are componentwise.

* On an odd node of size $m>2$ one can instead send a singleton
  to the old depth-20 auxiliary routine with its actual prior
  $s=pP_{m-1}/Q_m<1/2$. If its slope is $\alpha$, the hidden
  candidate has value
  $V=(1-s)H_{m-1}^1+sH_{m-1}^0+s\alpha$
  and moments
  $R=(1-s)Z_0R_{m-1}^1+sZ_1R_{m-1}^0$.
  The direct candidate is $V-1+L(R)$. Both keep the remainder
  hidden. The prior bound follows by subtracting
  $2pP_{m-1}$ from $Q_m$ to obtain
  $((1-2p)-(1-2p)^{m-1})/2$.
* At an even node of size $m>16$ also try the same splits
  $i+k=m$ as in the primary odd rule. Write $r=Q_iQ_k/P_m$.
  Both children have common status $z$, with probability $r$
  of one. Use expectation over this $z$. Direct disclosure on
  the first child gives $h_2(r)+\mathbb E[U_i^z+J_k^z]$
  for parent state $J$, and remaining moments
  $\mathbb E R_k^z$ for a hidden parent.
  Plain compression gives hidden value
  $V=\mathbb E[H_i^z+H_k^z]$ and
  $R=\mathbb E[R_i^z R_k^z]$. When this improves the current
  hidden choice, also try $V-1+L(R)$ for the direct choice.
* At a direct even node of size $m\in\{4,8,16\}$ one may use
  two hidden halves $i=k=m/2$ and the same $r,V,R$ from the
  preceding rule. Learn the first half's XOR by an auxiliary
  status call of prior $r$. If its certified slope is $\alpha$,
  the candidate is $V+r\alpha-1+L(R)$.

For the last rule, charge all primary direct answers first, and
then the auxiliary direct answers conditional on them. In each half
subtract the XORs of the maximal directly known proper subsets.
Their values are known to the observer. This changes the sign of
the posterior mean by a known factor and leaves its magnitude
unchanged. Before imposing the direct parent XOR, the two halves
are independent given their statuses. Each half supplies remaining
moments $R_i^z$. The known parent XOR converts the second half into
a second observation of the first half's XOR. Thus the
[two-observation estimate](adaptive-status.md) applies with
both inputs equal to $R_i^z$. The program uses its first 32
moments, then the old depth-20 slope on this channel. The later
primary answers used in the entropy estimate never enter an earlier
decoder. At each address the selected inputs come from distinct
parent blocks. Further grouping at that address uses the selected
errors alone. The conditional channel argument therefore repeats
at every level. All compressed messages retain their full charges.

Maximize the hidden and direct candidates separately. In a hidden
node each stored moment vector uses precisely the policy providing
the stored saving. At the outermost test the earlier discussion
remains available. The quotas, first-error coupling and joint
extraction are unchanged. In particular, the direct messages and
the ideal bin inputs are functions of the same absolute test values,
errors and public seeds already allowed in the
coordinate penalty. Its selection rates
and information debit are unchanged.
