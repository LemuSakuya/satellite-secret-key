# Reusing the status protocol on singleton children

## A status coding problem

Take many independent pairs $X,Y=X\oplus D$ with $X$ fair,
$D$ independent of $X$ and $\Pr(D=1)=p<1/2$. The two parties
are to learn both words. The secrecy comparison gives the observer
the entire error pattern and a separate observation per position.
Write $e_z$ for the conditional entropy of $X$ under the observation
at $D=z$ and $V_z$ for the absolute posterior sign mean there. For $j$
clean positions set
$$
 L_j=\frac{1}{\ln 2}\sum_{l\ge1}
       \frac{(\mathbb E V_0^{2l})^j}{2l(2l-1)}.
$$
Their XOR has conditional entropy $1-L_j$. This follows from the
product posterior and the power series for binary entropy.

The cost in this problem is an upper bound on the conditional entropy
of directly announced XORs given the observations and errors, plus
the full lengths of any compressed bins. We use the same coding
interpretation as in the [original status argument](status-coding.md).
The public error reports themselves are included in the conditioning.
We measure a **saving** by subtracting the cost per position from
$h_2(p)$. One-way reconciliation at rate $h_2(p)$ followed by
announcing the errors has saving zero. A lower bound on the saving
can be used anywhere the preceding proofs pay this status cost.
When read as a net gain in key bits, the corresponding expression is
$(1-p)e_0+p e_1-h_2(p)$ plus the saving.

## A primary block and its auxiliary calls

For a subset the status is the XOR of its errors. Its two local XORs
are the XOR of Alice's bits and the XOR of Bob's bits. Every node
starts with both local values known to both parties. In state $U$
the two XORs are included in the direct disclosures for this
subtree. In state $H$ their acquisition is charged elsewhere.

On a primary block of size $n$ start either with direct disclosure
in state $U$, or learn the local XORs by compression in state $H$.
For the latter Alice bins her XOR and Bob decodes from his XOR
and reports their difference. This costs
$$
 h_2(Q_n),\qquad Q_n=\frac{1-(1-2p)^n}{2},\quad P_n=1-Q_n.
$$
Then apply the following rules.

1. At size one stop. The input and the error are already known
   to both parties.
2. At an odd node of size $m>1$, split into $i=\lfloor m/2\rfloor$
   and $k=m-i$. Announce the first child's two local XORs directly.
   Its state is $U$. The second child inherits the parent state.
   Its XORs follow by subtraction. Continue on both.
3. At an even node of size $m>1$, split off the first position.
   Its error probability given that status is
   $r_m=pQ_{m-1}/P_m$. Learn the singleton by a separate status
   protocol on many such first positions in parallel. Both parties
   now know the remaining $m-1$ local XORs by subtraction.
   Continue on that remainder in state $H$. The singleton needs
   no more work in this block.

Conditional on the current status, the earlier statuses of the
ancestors impose no additional restriction on the errors in this
node. This follows inductively from independence on disjoint
children given their statuses. The same argument gives the
conditional probability $P_iQ_k/Q_m$ that the first child of
an odd node is even.

At each even-node address collect the first positions in order
from distinct primary blocks reaching that address with even
status. Conditional on eligibility at that address the collected
positions have the indicated prior $r_m$ and the original two
observation channels. In particular $r_m\le p$ for $p\le1/2$.
For positive certified slope the auxiliary protocol uses a fixed
block size of 128 and state
$H$ at the root. It can again pool its own singleton calls across
distinct blocks at each address. Limit this recursion to 20 levels
of auxiliary blocks. At depth zero simply use one-way compression
at the input error entropy and announce the errors.

For one fixed address, membership depends in the ideal experiment
only on the relevant statuses of the original blocks. Use the
original block order, including when earlier calls were grouped
differently. A queue has at most one member from any given parent
block at that address. Conditional on its membership indicators,
the input laws in the queue factor. This statement is used
separately for each address and requires no independence between
queues. The same argument applies inductively inside an auxiliary
call. For incomplete blocks open the bits directly. At a fixed
depth there are finitely many addresses and their total tail loss
is bounded independently of the number of primary blocks.

When charging direct messages of one call, drop the other calls'
direct messages from the conditioning and retain the applicable
current observations and true error pattern. This gives an upper
bound by the chain rule. For decoding across independent repetitions
one may likewise ignore earlier absolute values when selecting the
bin rate, retaining the active mask, the relevant statuses and
Bob's XOR. Earlier auxiliary calls learn the true errors in the
ideal experiment, so their grouping adds no selection by absolute
values. One can code the finite list in parent-first order, completing
an auxiliary call before continuing on its parent's remainder.
This gives the independent repetition and first-error coupling
used in the previous status proofs.

## Integer forms for the saving

First charge every auxiliary call at its input error entropy.
Inside a primary block the chain rule decomposes the initial
$n h_2(p)$ into the entropy of its status and the conditional
entropies of all the subsequent splits. At an even node this split
entropy pays exactly for the singleton call at the baseline charge.
At an odd node the split entropy is a credit against the direct
disclosure. It is at least $h_2(i/m)$. Indeed, writing $a=1-2p$,
$$
 \frac{P_iQ_k}{Q_m}=\frac12+
                  \frac{a^i-a^k}{2(1-a^m)} .
$$
For equal halves the second term vanishes. If $k=i+1$, then
$\sum_{j=0}^{m-1}a^j\ge m a^i$ by the arithmetic-geometric
mean inequality. Thus the probability lies between $1/2$ and
$k/m$. These credits are lower bounds on the conditional entropies
at the nodes. We assign the same credit to each error pattern
visiting a node, so its expectation is the desired weighted credit.

Let $H_m(w),U_m(w)$ be sums over all $\binom mw$ patterns of weight
$w$ of the credits minus direct charges within the indicated state.
The initial status entropy at a root is handled separately.
For a singleton,
$$
 H_1(0)=H_1(1)=0,\qquad U_1(0)=-e_0,\quad U_1(1)=-e_1.
$$
For even $w$ the recurrence is
$$
 \begin{aligned}
 H_m(w)&=H_{m-1}(w)+H_{m-1}(w-1),\\
 U_m(w)&=H_m(w)-\binom mw+\mathbf 1_{\{w=0\}}L_m .
 \end{aligned}
$$
Terms outside their ranges are zero. At an even node the first
position either contributes one error or none. Its separate
status code has already been charged. The initial direct XOR
in state $U$ is charged at most one bit, tightened to $1-L_m$
when all positions are clean. Dropping the descendant disclosures
for this charge is valid by the conditional entropy inequality.

For odd $w$ and $J=H$ or $U$, use
$$
 J_m(w)=\binom mw h_2(i/m)
     +\sum_{v+u=w}\left[U_i(v)\binom ku+\binom iv J_k(u)\right].
$$
In state $U$ the initial and left direct XORs are equivalent to
the two child XORs, which is why the initial constraint receives
no separate charge at this odd node. In state $H$ only the left
child starts with a direct XOR. These formulas are linear in the
input entropy and moment bounds. Use upper estimates for $e_0,e_1$
and lower estimates for all $L_m$ and for the odd split credits.

For $W$ of law $\operatorname{Bin}(n,p)$ the resulting lower bound
on the block saving, before the extra auxiliary improvement, is
$$
 \mathbb E\left[\frac{J_n(W)}{\binom nW}\right]
       +\mathbf 1_{\{J=U\}}h_2(Q_n).                    \tag{1}
$$
The hidden root spends the initial status entropy on its bin.
For a direct root the initial XOR leakage is already charged in $U$,
so the entropy of the error parity remains as a credit.

## Making the auxiliary gain uniform in the prior

For any fixed pattern of weight $w$, exactly $\lfloor w/2\rfloor$
of the positions sent to singleton subproblems have error one.
Induct on the node size. The two parts of an odd split have opposite
parities, so their floor counts add. At an even split a first
error one leaves an odd remainder and increases the count by one.
This proves the claim including the singleton base case.

Fix the initial $p$ of one test type and write $M=128$,
$g_w=H_M(w)/\binom Mw$. The following finite calculation supplies
a positive $\alpha$ when the rounded minimum is positive. With
$W_j\sim\operatorname{Bin}(j,p)$ take a downward-rounded value of
$$
 \alpha\le\min_{1\le j\le M}
   \frac{\mathbb E g_{W_j}}{\mathbb E \lceil W_j/2\rceil}. \tag{2}
$$
If the minimum or its certified lower endpoint is nonpositive,
set $\alpha=0$. In this case skip the recursion and use ordinary
one-way compression at every auxiliary address, with saving zero.
The primary block can still be used if it improves the old cost.
Otherwise retain the old protocol.

For positive $\alpha$, every $0<r\le p$ and
$W\sim\operatorname{Bin}(M,r)$,
$$
 \mathbb E g_W\ge \alpha\,\mathbb E\lceil W/2\rceil .
$$
To see this, independently retain each of $M$ places with probability
$r/p$, then give each retained place an error with probability $p$.
Conditional on the number of retained places being $j$, the weight
has the law of $W_j$. At $j=0$ both sides vanish. Averaging (2)
establishes the asserted inequality without a continuum grid.

A depth-$d$ auxiliary protocol has saving at least
$(1-2^{-d})\alpha r$ per input of prior $r$. At depth zero this
is equality at the baseline charge. At the next depth, (1) for
the hidden root and the conditional laws of the new singleton
positions give a total saving at least
$$
 \alpha\,\mathbb E\lceil W/2\rceil
 +(1-2^{-(d-1)})\alpha\,\mathbb E\lfloor W/2\rfloor
 \ \ge\ (1-2^{-d})\alpha Mr .
$$
Here the subproblem contribution is its prior times its expected
number of positions, summed over the addresses. The pattern count
proved above identifies that sum. All priors stay in the interval
of validity of (2).

Consequently a primary block of size $n$ may add
$(1-2^{-20})\alpha\,\mathbb E\lfloor W/2\rfloor$ to (1) before
dividing by $n$. The certificate tries the listed primary sizes
and both root states. One may choose the largest certified saving
and retain the previous protocol whenever its budget is better.
Every choice uses only the two initial channels and the error prior
for that test type.
