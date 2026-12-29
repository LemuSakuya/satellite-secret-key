# Conditioning on the other observations in a public XOR

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## A binary observation that needs no further message

At one address let $A_i$ be independent fair test bits with independent
errors $D_i$ of prior $p$. A status call gives both parties both local
values and publicly reports the errors. In the entropy calculation
let $O_i$ denote the observation in cell $i$, including its final
discrepancy label. Before the direct status disclosures these experiments
are independent conditional on the error pattern. Use bits and write
$$
 \mu=\mathbb E\left[\left|\mathbb E[(-1)^{A_i}\mid O_i,D_i]\right|
                           \,\middle|\,D_i=0\right].
$$
Suppose the XOR of the $A_i$ in a group of size $n$ is directly public,
and every error in the group is zero. For any one member $i$ the
observer can estimate the other $n-1$ bits separately by maximum
posterior probability. Subtract these estimates from the public XOR.
This gives a binary observation of $A_i$ with sign correlation
$$
                         \mu^{n-1}.                              \tag{1}
$$
Indeed the errors of the estimates are independent across the other
cells. They are independent of the entire experiment in cell $i$
before using the public XOR. Each has mean sign $\mu$, giving (1).
For this upper bound on a future disclosure, one can discard the
original XOR and the other observations after forming the estimate.
One can degrade the estimate further by fresh independent flips.
All these operations concern the entropy calculation only. In
particular no terminal is given another cell's observation, and
no later protocol decision uses the value of the estimate.

Let $L(s)$ be an upper budget for the future tests on one successful
cell when the observer has such an additional observation of sign
correlation $s$. Take $L(0)$ from the earlier calculation in the
absence of this observation. Use a credit $b_1$ when the bit itself
is directly known, at most $[L(0)-L(1)]_+$ and with the clipping
from the [public-answer rule](public-status.md). For
$j\in\{2,3,4,6,8\}$ use
$$
 s_j=10^{-5}\lfloor 10^5\mu^{j-1}\rfloor .
$$
For a group of size $2\le n\le8$ take the largest available
$[L(0)-L(s_j)]_+$ for $j\ge n$, capped at $b_1$, and call this
$b_n$. Every selected $s_j$ is at most (1). These are differences
of certified future budgets. If the earlier budget is better the
additional observation can be ignored.

## How to assign the credits

Use the [primary recursion](bernstein-status.md) and the
remaining-set observation. The only new
option is at a primary even node in state $U$ of size $2\le n\le8$.
Its XOR is public from direct declarations. Use the rule that
peels one singleton and proceeds with the remaining child in
state $H$. Every even remainder of size at most eight in this
rule also peels a singleton. On the all-clean event the last
position ends in state $H$ of size one. This last bit has no
previous direct singleton credit, so grant it $b_n$.

Write $P_j=(1+(1-2p)^j)/2$ and $Q_j=1-P_j$. Conditional on even
status, the all-clean event has probability $g=(1-p)^n/P_n$.
Also consider the singleton call after $j$ clean predecessors, for
$0\le j\le\min(2,n-2)$, and put $m=n-j$. This call receives
inputs of prior $r=pQ_{m-1}/P_m$. Use $\alpha_m$ for its ordinary
certified saving per incoming error in $H_n^0$. There are two
options at this address.

* Keep the ordinary charge, including any previous single-position
  credit. Give no group credit to this peeled bit.
* Give this bit $b_n$ on the all-clean event. Use the enhanced
  observation of the remaining-set calculation
  in its auxiliary call, with additional credit $b_1-b_n$ for a
  clean input whose value is directly known. At $n=2$ take
  $2(b_1-b_2)$ instead.

For the second option insert the additional credit in the direct
clean singleton cost of the enhanced call, truncating this cost
at zero. Leave its other charges and moments unchanged. Let
$\widehat\alpha_{n,j}$ be the resulting depth-20 slope from the
[auxiliary calculation](adaptive-status.md). The credit is used only
when an individual answer is public. On the all-clean event this
brings the total to at most $b_1$ for that position. If the other
positions are not all clean it gives at most $b_1$ as well. At
$n=2$ a clean first position implies both are clean, and knowing
its answer also reveals the last answer via the public XOR.
Hence the two additional credits are then justified. Clipping a
credit down can only weaken the guaranteed saving.

The probability of $j$ clean predecessors followed by an error
conditional on even status is $(1-p)^j p Q_{m-1}/P_n$. Thus a
valid increment over the ordinary singleton terms in $H_n^0$
when calculating $U_n^0$ is
$$
 g b_n+\sum_{j=0}^{\min(2,n-2)}
 \left[g b_n+\frac{(1-p)^j p Q_{n-j-1}}{P_n}
                 (\widehat\alpha_{n,j}-\alpha_{n-j})\right]_+.     \tag{2}
$$
The choice inside each positive part is made before the call.
Each term concerns a different peeled position, and the initial
term is for the last position. On the clean path all remainders
are hidden nodes. After an error any new direct node lies off
that clean path. In particular a position cannot receive two
group credits. Compare (2) to the entire old bonus at this node,
using only the better one. Other options for the same node,
including a split into hidden halves, remain unchanged.

## Why the conditional observation applies to later queues

The selection rules in (2) depend only on prior status addresses
and the actual error flags. Whether a singleton became public
is calculated from these flags and the chosen rules. In the ideal
experiment, condition on the errors at this status stage, before
imposing its absolute direct answers or compressed bins. All
future discrepancy paths follow the same tests with and without
an additional observation. They are functions of the individual
cell experiments. Thus the choice of which estimate to use does
not select by its value or by any future discrepancy. In particular
the conditional laws used to compute the future budgets are unchanged.

Use separate later queues according to the preceding public address,
the continuation option and the position within the primary block
of this stage. Every queue and its descendants use at most one
member of any such primary block. This ensures independent
observation experiments for different entries, even when they
use (1). In a given queue the other members used for (1) are in
different positions and their future decisions are not used for
eligibility. Continuing to separate the queues by position preserves
this property after selecting publicly known earlier terminal bits.
For an individual entropy upper bound one keeps just the designated
observations and the earlier values needed in that queue. The
chain rule permits separate bounds for different queues even when
their estimates use each other's data. Charge the direct answers
of the preceding stage first, its auxiliary disclosures as in
the original remaining-set argument, then the future terminal
disclosures. All compressed bins keep their full charges. This
is the [joint entropy argument](coding.md) with finitely
many more addresses. Incomplete queues still have bounded total
loss at each fixed choice of depths.
