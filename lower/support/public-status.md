# Using an earlier directly known test in the next status calculation

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Which answers are available

The parties learn both local values at every status test. Some
individual values are also determined by the directly announced
XORs, without access to a decoded bin. The protocol can identify
such positions by the discrepancy pattern and the selected splits
alone. In particular a singleton in state $U$ is public. In a
direct split of a $U$ node the parent XOR and the first child XOR
give the second child XOR by addition. These flags are consequently
public in the ideal experiment. The same rule applies inside an
auxiliary call on a queue of single positions.

For a terminal test at address $i$, write
$$
 V_i=w_i\cdot X+c_iA,\qquad
 \delta_i=w_i\cdot D,\qquad D=X\oplus Y .
$$
The representative $A$ is present only in a marked role. We retain
at most one earlier terminal index $j$ for which $\delta_j=0$ and
$V_j$ is public. The index $-1$ means none is retained. One may
always forget a retained answer in the cost estimate. The known
answer can be retained through several subsequent tests. In a marked
role the public availability of $A$ supplies a separate flag.

The only use of these flags is to choose the grouping and the
pricing rule for later checks. The prescribed discrepancy path and
the final ordinary or marked outputs do not depend on them. In
particular if $A$ becomes public, the exact same terminal rows are
used. The term $c_i A$ can then be removed in calculating the
channel since the observer can align all the readings and subtract
the known offset.

## Why the conditioning is valid

Consider the [joint entropy calculation](refined-status.md) with
all compressed bins removed and their lengths charged separately.
Let $O$ contain the initial observations and ordinary public data,
$F$ all final discrepancy reports and $T_i$ the direct status
answers at a stage, in an order with each parent before its
descendants. For any selected list $B_i$ of earlier direct values,
recoverable from $(O,F,T_{<i})$, the joint direct charge satisfies
$$
 H((T_i)_i\mid O,F)
 =\sum_i H(T_i\mid O,F,T_{<i})
 \le\sum_i H(T_i\mid O,F,B_i).
$$
This allows the earlier public values in the current channel.
The same inequality allows dropping all other earlier constraints.

At a fixed test address the active cells have the same earlier
discrepancies. The positions identified as public in an earlier
status stage were selected using only the error patterns in that
stage and earlier stages. Conditional on these earlier patterns the
remaining discrepancies in distinct cells are independent with
their prescribed conditional laws. In particular, given the
current discrepancy, the public flag for the tested bit is
independent of the later discrepancies in its cell. Its grouping
may involve errors in other cells, which do not change that fact.
Use separate queues for the indicated histories and retained
indices. Choices never condition eligibility on the *value* of a
public bit. In the entropy bound above one may retain the selected
bits in the current queue and discard other observations and values.
This is the same single-address factorization as in the
[finite experiment](coding.md). It applies also to a
queue of terminal cells selected by the upper public flag. All
trees and auxiliary depths are finite and incomplete queues can
be opened with a bounded loss at each fixed address.

## Likelihood with one retained terminal bit

Use the linear test calculation. On a final
discrepancy coset write $n$ for the first observer error word and
$t$ for the XOR of the aligned error words, in the orientation
$A=0$. With $H$ the initial checks, a retained $V_j$ supplies an
additional binary syndrome. For a successful current test the
program forms the joint likelihood of
$$
 (t,Hn,w_j\cdot n,w_i\cdot n)
$$
from the transform on the full path. At a hidden representative,
switching hypotheses for $A$ toggles $t$ by the marked mask,
the additional syndrome by $c_j$ and the final test label by
$c_i$. Indeed, if $y$ is the first observation word then
$w_j\cdot n=w_j\cdot y+V_j+c_j A$. The analogous equation with
$i$ gives the two likelihoods for $V_i$. The Alice input is uniform
on its code before the directly known constraint and the relevant
rows are independent on that code. The syndrome likelihood thus
includes the correct posterior weights. In the calculation the new
row index consists of $t$ and the extra binary syndrome. The fixed
clean probes of the marked role are included as before. For an
open role there is no toggle and no extra representative probe.
Without a retained index this recovers the old likelihood.

For $\delta_i=1$, translation of $X$ by the actual $D$ preserves
the observation likelihood, flips $V_i$ and preserves $V_j$
because $\delta_j=0$. Thus the one-error observation remains
erased even after the additional conditioning. For a zero error,
average the entropy and moment bounds over the final discrepancy
cosets, keeping the coset label. This supplies the two channels
at each state of the recursion.

## A credit for a publicly identified clean input

Suppose a later calculation can save $b\ge0$ on an input of
error zero whenever its individual value is directly known.
Charge the current discussion net of this saving. In the
[interval status routine](bernstein-status.md) replace the
single-position cost $e_0$ at a clean direct singleton by
$e_0-b$. Clip the credit to the smaller of the available $b$,
the lower entropy endpoint and the direct singleton upper cost.
The parity moments and every multi-position cost remain unchanged.
The direct option disclosing each value may subtract $(1-q)b$
at error prior $q$, using the clipped credit. The old uncredited
options remain available.

This accounting follows by marking each leaf to which the credit
is assigned. When a direct split creates two child tasks their
positions are disjoint. When a singleton goes to an auxiliary call,
its only chance to be marked is within that call. The rest of the
parent uses the remaining positions. A call whose input is a
multi-position parity receives no single-position credit. The
extra two-observation options can also ignore the credit.
Consequently each credited position is a genuine public singleton
and each original position is credited at most once.

In particular the pattern totals for a pooled block have the
same recurrence with the new direct singleton cost. The
all-clean parity deficits still use the old observation moments.
The singleton-error counts are unchanged. The lower estimate of
$-n$ per pattern and the depth truncation argument for the
Bernstein bounds therefore still hold. The credit can change
the preferred block size or split. Taking it in the recursion
accounts for this change directly.

## Backward calculation

Let $L_i(j)$ be the remaining upper charge starting at test $i$
with retained index $j$, zero after stopping. In the zero and
one children denote the already computed charges by $x(j)$ and
$y(j)$. If $V_i$ becomes public on success, the smaller of
$x(j)$ and $x(i)$ can be used there. Set
$$
 b=(x(j)-x(i))_+ .
$$
Write $C(q,W_0,W_1;b)$ for the current charge net of the
eligible credit described above. A valid upper charge is
$$
 (1-q)x(j)+q y(j)+C(q,W_0,W_1;b).
$$
The current public flag on success is independent of the later
discrepancy path conditional on success, as shown above. Hence
the credit is the difference of conditional *average* future
budgets. This argument compares two valid upper costs for future
work. It requires no equality between these budgets and the
actual leakages. At any state one can also use the charge with
index $-1$.

At a marked terminal run this calculation with the representative
hidden, giving cost $L$, and aligned as public, giving $L'$.
The upper representative status call uses the same idea with
credit $(L-L')_+$ when its individual value is public and its
group error is zero. Since both versions use the same tests and
final reports, the representative's original observation channels
remain valid. If direct disclosure wins in the upper status
comparison, the representative entropy in that branch cancels
against its direct cost as in the preceding calculation.
