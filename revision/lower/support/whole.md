# Separate joint tests on both kinds of successful match

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

For notation and frequencies use the [matching law](combined.md).
At a successful match the common discrepancy of the two
representatives is $\Theta$ with prior $q_e$. The following
are the local experiments before any substitution of open
quartets. The calculation uses the full channels of the actual
lower tree for the gross entropy. At a directly known representative,
[conditional substitution](levels.md) changes the lower charge.

## 3. The two choices of joint tests

First learn the two aligned representative values by the
status call of Section 4. Call the Alice representative $R$ here.
On $\Theta=1$ use no further tests. The representative entropy
is that of the two observations after using the initial rows.
On $\Theta=0$ continue as follows.

**Even match.** Use the [crossed tree](generation-crossed.md)
in [crossed.py](../crossed.py). Its five variables are the row-3
and row-5 values of each of the two quartets followed by $R$,
listed least significant first. Use its direct and coded tests and
all indicated terminal labels, including the additional direct row
on failure of the first test. The gross target includes both
private translations on the unique zero-discrepancy leaf.
Use the following extended pricing in [chain_price.py](../chain_price.py).

At each coded test, let $p'$ be its discrepancy prior on the
current address. Write $a_z$ for the downstream charge in branch
$z$ with the present information retained, and $d_z$ for that
charge when the actual tested value is also directly known.
Compute the charge backward as
$$
 (1-p')a_0+p'a_1+
 J\big(p',W_0,W_1;(a_0-d_0)_+,(a_1-d_1)_+\big).
$$
Here $J$ is the [two-credit singleton price](adaptive-residual.md).
The channels $W_z$ include the actual final event, the direct checks,
the known earlier values and the current external representative
observation. Both channels are computed, with no erasure assumption
for the coded test. The credit on failure uses the possibility
that the failed input is directly known. As with the clean
designation, one may ignore it if not beneficial. No correction
for removing a pending parity is needed at these nodes because
the earlier reading used for $W_z$ is unchanged by the designation.
The future prices are averages over the respective discrepancy
branches. Conditional on that discrepancy a designation depends
only on the other entries' statuses at the same address. Thus
it does not select by the later path in the current match.

**Odd match.** Use the [relative label calculation](generation-odd.md)
in [minority.py](../minority.py). The two direct tests compare the
row-3 values between the quartets and likewise the row-5 values.
Their discrepancy gives the relative minority location. After
the corresponding permutation of one quartet the two discrepancy
words are either equal or complementary. Apply the indicated
coded comparison of the first coordinates with both actual
observation channels. No additional private translation is made
on this branch.

## 4. Representative charge and normalization

For parity $e$ use [adaptive cancellation](adaptive-residual.md)
on primary groups of 16 representatives for $e=0$ and eight
for $e=1$. The charging observation at upper success is the
joint representative channel with the entire final lower event
visible. At upper failure drop the observation only for the
purpose of bounding the direct price. In the original target use
the actual conditional entropy $H_{e,1}$, which equals one
for $e=0$ but is smaller than one for $e=1$.

Compute the baseline lower charge $L$ on upper success with
the representative hidden. Use $L_1$ for the lower charge with
the representative public. For $2\le g\le8$ use $L_g$ with one
extra representative observation, supplied by the known XOR of
the $g$ remaining clean positions. Make the XOR powers by the
[64-bin rule](paired-partition.md)
and reduce the peer reading to eight reliability bins. At $g>8$
use no extra reading. For a peer likelihood pair $(x,y)$, sum
over the two representative hypotheses with respective weights
$x,y$. Repeat for the opposite orientation. This gives exactly
the external signal used in both subtrees in Section 3. It is
available for estimation from the direct upper XOR and the
other members' readings and final events. A later queue uses
one position per preceding primary block. The entropy bounds
of different queues can each drop the other queues' constraints.
They require no independence between these queues.

Use $b_g=(L-L_g)_+$ capped at $b_{g-1}$ for $2\le g\le8$,
$b_1=(L-L_1)_+$ and $b_g=0$ for $g>8$. Let $F_e$ be the
resulting primary price per representative after these credits.
If $G_e$ is the conditional gross on upper success, then
$$
 K_e=(1-q_e)(G_e-L)+q_eH_{e,1}-F_e
$$
is the matched lower budget. Its calculation uses the actual
terminal labels under every policy. The statuses change the
costs and the available observations, while leaving these
labels fixed.
