# Reallocating directly known halves and using representative peers

We use the [first-stage construction](fourfold.md) with its original
source, normalization, masks, queue ordering and joint extraction.
The source is an independent sequence of fair input bits observed
through independent binary symmetric channels with crossover
probabilities $1/5,1/5,3/20$. The first two terminals have
unrestricted authenticated public discussion. The third is a
passive observer. The following refinements give the lower bound
$$
 C_{\rm SK}\ge \frac{181117565335083927085}{10^{22}}=0.0181117565335083927085
$$
bits per original triple. The proof is for an achievable rate.
The exact capacity remains open.

## 1. A directly known half can change its continuation

For an open even quartet write $H=15X$, $A=3X$, $B=5X$.
Suppose $A$ has discrepancy zero and its unit mask lies in the
final span of direct answers in its eight-input procedure.
This is the actual class $h=1$ of
[Section 6](fourfold.md#6-guaranteed-supplies-and-final-allocation).
It includes all initial $g=1$ positions, which are known from
the mandatory primary rows alone. Only that smaller class supplies
the guaranteed quotas of Section 3. Other actual singletons may
use the fixed local replacement of this section.

The public values of $A$ and $H$ fix both half parities, at both
terminals. In either half the two physical discrepancies agree.
Conditioning on their agreement factors between halves. Within
each half the two equal discrepancies have common error probability
$$
 T=\frac{1024^2}{4624^2+1024^2}=\frac{4096}{87617}.
$$
The remaining bit of each half is fair. This is exactly the
one-half experiment called $C$ on an ordinary open odd quartet.
The two experiments are conditionally independent. In particular
their observation laws are the same as in
[the individual calculation](quartets.py), up to the public
alignment signs. The unused disagreeing half of an ordinary odd
quartet supplies no additional information on its agreeing half.

Instead of applying $B$ and its possible terminal continuation,
use these two $C$ inputs. Their discrepancies determine the former
$B$ discrepancy by XOR, so all earlier uses of that label remain
possible. A new label cannot leak information about the other
earlier targets through this value of $A$. More precisely, fix
the earlier activation data and primary direct answers. The
selected $A$ is a function of these data, and its local residual
experiment is independent of the remaining targets and readings
conditional on this value and the public offsets. Use the
[replacement identity](support/switched-representatives.md) at
the known $A$. If the quartet had already been opened by switching
an upper representative, that representative too is directly
known. The changes may first be performed conditionally on that
representative. Other minimal witnesses for unknown $A$ values
exclude this singleton, since deleting the known unit would give
a shorter witness. The continuation is chosen before either
half's remaining discrepancy is reported.

### The cost of one change

Let $V_1$ be the separate lower budget on an odd quartet. Let
$L_1,L_C$ be the separate charges on an initial class-1 $B$
and on a $C$. Write $G$ for the private-flip payoff of the first
stage. Conditional on $H,A$ and first success, the $B$ discrepancy
has prior $R=684204032/7676738689$. For a set of physical
discrepancy words $D$ let $H_D(W)$ be the entropy of the tie
vector and the projected observer noise on the rows in $W$.
Use $D_0=\{0,15\}$. The clean-branch entropy of $B$ is
$$
 H_{D_0}(15,3,5)-H_{D_0}(15,3).
$$
The other branch contributes at most one bit. An upper bound on
the separate net budget being removed is therefore
$$
 (1-R)\big[H_{D_0}(15,3,5)-H_{D_0}(15,3)+G\big]+R-L_1 .
$$
The new inputs earn $2V_1$ before mixing. The upper debit $D$ is
the displayed expression minus $2V_1$, evaluated with directed
endpoints. The program checks the original separate total
$8L_1+10L_C$ in the mixed calculation. Subtracting ten times
the upper estimate of $L_C$ gives the required lower bound on
$8L_1$. Specifically, the first-stage gross lower endpoint for
an odd quartet minus its printed net lower endpoint upper-bounds
the charged $L_C$. This gives
$$
 D<0.0006409988142081 .
$$
The last-discrepancy savings of the [terminal calculation](support/terminal.md)
belong to the mixed credit and are handled separately below.

### Changing the mix on an assigned singleton

Consider an assigned $B$ input whose first answer is directly
known by the end of the $A$ procedure. Every actual class-1
input qualifies, even when the unit is obtained through a later
accepted designation. The unit is determined by the direct record
and discrepancies of the $A$ procedure. The preceding replacement
argument applies with that whole record. No coded bin index is
used as an absolute value.

Twelve of the original mixed blocks together use $96$ such $B$
and $120$ inputs $C$. Converting $44$ of these $B$ into two $C$
each leaves $52$ inputs $B$ and $208$ inputs $C$, exactly thirteen
blocks with four $B$ and sixteen $C$. Thus the external demand of
the replacement is unchanged. For each new block use the
[76-state split schedule](four_sixteen.json), with the
[mixed recursion](support/pool-adaptive.md) and its
[class-1 terminal rule](support/terminal.md). All 76 states are
checked for reachability. The four $B$ and sixteen $C$ inputs
are taken from separate earlier experiments, by the same slot
separation used for the original blocks. In particular, send
the two halves of a converted quartet to separate addresses.

Let $\delta_{4,16}$ be the resulting saving per $C$ within this
new block, measured against $4L_1+16L_C$. Relative to the original
separate payment on the $96$ inputs $B$ and $120$ inputs $C$, the
new saving is at least $208\delta_{4,16}-44D$. Hence each initial
$C$ slot paired with an actual class-1 $B$ can be credited
$$
 \delta_* =\tfrac{26}{15}\delta_{4,16}-\tfrac{11}{30}D .
$$
The calculation verifies this is larger than the former class-1
saving, even allowing for the rounding at the first stage.

Reprice the $w$ reserved inputs using $\delta_*$ for every actual
class-1 singleton and the usual $\delta_j$ for each other class.
At this step assign $5/4$ inputs $C$ to **every** clean $B$.
Equivalently set all fractions $\psi_g$ of the first stage to one.
Call the resulting improvement $M_{\rm full}$. This is an accounting
device. The actual grouping takes place only after the adjustments
in Section 3, which guarantee enough $C$ positions.

The upper calculation in Section 3 removes some primary class-1
positions and reverses exactly their $5\delta_*/4$ budgets.
Physically, remove those positions first, then apply the 96-to-52
rule to the remaining actual singletons. No position undergoes
both conversions.

## 2. The unassigned O representatives

The symbols $E,O,P,U,V$ and the frequencies
$f_0,f_1,m_0,m_1,\lambda$ have the meanings in
[Sections 1 and 4](fourfold.md#1-supplies-before-the-new-status-codes).
Keep every $PUPU$, $PUUU$ and $OVOV$ packet. For the remaining
$O$ representatives apply the eight-input construction of
[Section 2](fourfold.md#2-open-even-quartets) at prior $q_1$ with
the actual successful $O$ observation. In its direct-charge
calculation erase the failed observation. The gross target
entropy still uses both true channels. At a clean position with a
shortest clean witness of size $j$ use the existing $O$ continuation
saving for $j$. For $j=1$ this switches to two open odd words.
For $2\le j\le8$ it uses the XOR reading of the other $j-1$
positions, followed by the eight-bin degradation. The nonincreasing
minorant of these savings is used just as in [whole.py](whole.py).
No new lower experiment is required.

Write $z_O$ for the earlier pure-$O$ primary clean singleton
fraction, $z'_O$ for its value in the new eight-input call and
$\Delta z=z'_O-z_O$. Put $\beta=z(OVOV)-z_O$ as before.
Direct enumeration gives
$$
 0<\Delta z<\beta,\qquad z'_O>0.10665617474315 .
$$
Keep the first-stage guaranteed amounts $w$ and $t$ of open even
and open odd quartets. Let $v$ be the actual frequency of $V$
and let $y$ be the frequency of switched odd $P$. In addition
to the initial $t$ odd positions, use exactly the following
limiting extra amount of $C$ inputs from opened odd words,
$$
 b=2\Delta z(m_1-v)+2\beta v+4y .
 \tag{1}
$$
There are $m_1-v$ pure $O$ positions and $v$ joint $O$ positions.
These two disjoint populations account for the first two terms
of (1). The last term uses the odd completions actually switched.

The program enumerates the unconditional fractions of failed
$P$ inputs whose unit masks lie in the primary direct span in
each of $PPPP,PUPU,PUUU$. They are respectively larger than
$0.14469999$, $0.17088396$ and $0.18472929$. Let $z_-$ be
their minimum. Every one of these failed primary singletons is
switched, including in the event of a zero net credit. No
optional designation has to be accepted for this guarantee.
Consequently $\lambda z_-\le y\le\lambda r$. With
$v_*=2\lambda(1-r-z_P)$ we have
$$
 b_{\min}=2\Delta z\,m_1+4\lambda z_-
 \ \le\ b\ \le\
 b_{\max}=2\Delta z(m_1-v_*)+2\beta v_*+4\lambda r .
$$
The lower endpoint exceeds $0.00195849565028$ and the upper
endpoint is below $0.00381691550892$.

## 3. Exact conversion quotas

Let $d$ be the actual open even frequency in excess of $w$.
The first-stage joint supply argument applies unchanged, since
the $E$ and $P$ primary direct spans have not changed. In
particular
$$
 0\le d\le d_{\max}
 =f_0+2m_0(1-q_0)+4\lambda(1-r)-w .
$$
Select the $w$ reserved and $d$ unreserved open words before
their $A$ tests. For the former, use the full assignment of
Section 1 in the $A$ recursion. On the latter, use the original
$A$ comparison with no mixed credit. The amount $t$ is now a
reference count of open odd words in (1). There is no separate
priority assignment to that count.

Let $s$ denote the unconditional frequency of a clean primary
singleton per first comparison, so that both populations have
this same fraction. Write
$$
 B_0=(1-\rho)w-\tfrac45t,\quad
 k=\frac{s w-\tfrac5{13}(B_0-\tfrac45 b_{\min})}{d_{\max}}.
$$
After the $A$ statuses and before any $B,C$ comparisons, convert
the following amounts of primary clean singletons,
$$
 x=\tfrac5{13}(B_0-\tfrac45 b)+kd
 \quad\text{in the reserved population},\qquad
 z=sd\quad\text{in the unreserved population}.
 \tag{2}
$$
The exact inequalities
$$
 B_0-\tfrac45 b_{\max}>0.00052544947726,\qquad
 k>0,\qquad \tfrac{13}5(k+s)\le1-\rho
$$
give feasibility. Since $d\le d_{\max}$ and $b\ge b_{\min}$,
we have $0\le x\le sw$. Hence even the maximum reserved
conversion count fits the class-1 supply.

The two populations together have $t+b+2x+2z$ available $C$
positions immediately after these conversions. Assign $5/4$ to
every unconverted $B$ in the reserved population. An actual
singleton undergoing the 96-to-52 rule uses the same external
quota, as shown in Section 1. The excess is
$$
\begin{aligned}
 L&=t+b+2x+2z-\tfrac54[(1-\rho)w-x]\\
  &=b+\tfrac{13}4 x+2z-\tfrac54 B_0
   =(\tfrac{13}4 k+2s)d\ge0 .
\end{aligned}
$$
There remain $(1-\rho)d-z$ unconverted $B$ positions in the
unreserved population. They suffice for all $L$ excess $C$
inputs, since $4L/5\le(1-\rho)d-z$ is exactly the inequality
$13(k+s)/5\le1-\rho$ when $d>0$. At $d=0$ both sides are zero.

Use separate lists by class, position, provenance and prior
activation history. Fill the excess demand using the ordinary
eight-by-ten schedules, with any remaining unreserved $B$ inputs
keeping their separate prices. Make group assignments before
testing any of the remaining half discrepancies. Use distinct
earlier experiments at each slot of any new group. The
[queue construction](fourfold.md#7-independence-decoding-and-secrecy)
implements this separation, including the two halves of a
converted quartet.

## 4. Repricing the upper continuations

Credit the excess $L$ inputs at a lower endpoint $\delta$ on
the minimum of the original eleven per-$C$ mixed savings. Each
of the $x$ reserved conversions withdraws $5\delta_*/4$ of the
assigned budget, including the terminal savings. Define
$$
 a=\tfrac{13}4\delta-\tfrac54\delta_*-D,\qquad
 c=2\delta-D,\qquad g=\tfrac5{13}a,\qquad
 h=sc+ka,\qquad \delta'=\delta-\tfrac45g.
$$
Here $h$ denotes an assigned amount per extra open even word.
Substitute (2) and the formula for $L$. The improvement over the
separate budgets is at least
$$
\begin{aligned}
 M_{\rm full}-(D+\tfrac54\delta_*)x-Dz+\delta L
 &=M_{\rm full}-\tfrac54\delta B_0+\delta b+ax+cz\\
 &=M_{\rm full}+(g-\tfrac54\delta)B_0+h d+\delta'b .
\end{aligned}
\tag{3}
$$
The calculation verifies that $a,c,g,h,\delta'$ are positive.
Numerically $k>0.09622420$, $h>0.00102584$ and
$\delta'>0.00184799$.

For the backward computation assign $V'_0=V_0+h$ in place of
$V_0$ at every open even word, including substitutions in $E$
and $P$. Set
$$
 M'=M_{\rm full}+(g-\tfrac54\delta)B_0-hw.
$$
There are $w+d$ actual even openings, so this shift of $h$ adds
exactly $hd$ after deducting $hw$. The quantity $V'_0$ is an
accounting value for the combined construction. It need not be
attained by an isolated open word.

Use $4(V_1+\delta')$ at each switched odd $P$. For a pure $O$
let $F_{O,8}$ denote the fee in Section 2 of this note and set
$F'_O=F_{O,8}-2\Delta z\,\delta'$. In every joint $OVOV$ block
use this same assigned $F'_O$ on both $O$ entries and
$$
 J'_V=(M_{OVOV}-2F'_O)/2-2\beta\delta'
$$
on each $V$. Thus the pure-$O$ discount applies only to the
$m_1-v$ pure entries, while the additional $OVOV$ discount
applies to the $v$ joint entries. This accounts exactly for
$\delta'b$ in (3). Compute the resulting pure-$P$ fee and both
$U$ packet fees as in the [first stage](fourfold.md#5-discussion-order-and-charging-across-levels).
The program verifies nonnegative switch credits throughout.
No count of successful optional designations is assumed.

## 5. One additional type of peer

At a terminal of a joint packet retain all first-stage peer
choices. If two representatives of the same type and status
are individually unknown but have a public pair XOR, allow
each representative to use the other as a peer. For successful
$O$ this uses the existing size-two witness credit. There is
no lower continuation for a failed $O$. For $P$ at either
status use precisely the two-peer observation calculation of
the pure-$P$ procedure, with one peer and one sibling pair.
More explicitly, for status $z$ let $W_z$ be the observation
from the other pair in the same $P$ and $T_z$ the two-pair
observation of the peer representative. With $L_z$ the lower
fee on one pair, use
$$
 2\left[L_z(W_z)-L_z\big(\operatorname{bin}_{16}
 (W_z\mathbin{\star}\operatorname{bin}_{64}(T_z))\big)\right]_+ ,
$$
where $\star$ denotes conditionally independent aligned readings
of the same bit. The public pair XOR provides the alignment.
The two cells are independent before imposing their direct
answers. Both peer directions may enter their respective conditional
entropy upper bounds by discarding the remaining constraints.
Only the largest available witness credit is taken at each input.

## 6. Interface between the two calculations

[verify.py](verify.py) recomputes the first stage from scratch.
It passes the newly generated output directly in memory to
[refine.py](refine.py). The stored records are for comparison
only. For each of the 16 crossed observation states, the first
stage prints the base lower-tree continuation charge, the two
individual designation savings and the two allowable row peer
savings. These quantities depend on the fixed physical channels,
the mask-10 option and the prescribed representative observations.
They do not use the upper cost assigned to the representative,
its switch reward or the packet fee. The same observation is
therefore admissible in the new packet calculation. The program
reconstructs the conditional channels and reprices the joint
packets. It discards the first stage's old allocated fees.

At the numerical interface the base charge is rounded up and
each usable credit is rounded down. The ordinary open budgets
and the ordinary per-class savings are rounded down. If a printed
lower endpoint with 22 decimals is $a_0$, then its underlying
rational budget is less than $a_0+10^{-22}+2^{-128}$. This gives
an upper endpoint when comparing the former class-1 credit with
its new budget.

For the new $A$ calculation let $N_j=8L_j+10L_C$ be the original
separate class totals. Use $(N_0^- - N_j^+)/8$ as a lower bound
on each individual improvement for $j>0$, and zero for $j=0$.
The superscripts are the recorded outward endpoints. Starting
from the same $w$ and using the full assignment, run the complete
first-test calculation with these improvements and the new $\delta_*$
on actual singletons. For the resulting upper fee $F_{A,*}$ use
$M_{\rm full}=w(F_A^- - F_{A,*})$, where $F_A^-$ is the lower endpoint
of the original assigned first-test charge. This preserves the
first stage's separate open-word budget even after interface
rounding. The calculations within
each stage use the directed bounds of
[Section 8](fourfold.md#8-integer-bounds-and-final-rate).

The final six assigned terms per original triple are as follows.

| Term | Lower endpoint |
|---|---:|
| $f_0V'_0$ | 0.0061404548525187876182 |
| $f_1V_1$ | 0.0022303087290816893039 |
| $M'$ | 0.0000521437999314101360 |
| $m_0K'_E$ | 0.0046203668761126019900 |
| $m_1K'_O$ | 0.0012686559446123217293 |
| $\lambda K'_P$ | 0.0037998263312515819310 |

The [record](verified.txt) adds all six terms before the last
downward rounding. All estimates are applied to a finite trial
with fixed quotas. As in the [coding argument](support/coding.md),
take independent repetitions of that trial for reconciliation
and joint hashing. At fixed finite depth there are finitely many
lists and every item has bounded cost. Within a trial of size $n$,
take a fixed tolerance for all normalized counts. Abort on a
deviation beyond that tolerance. On the other trials make complete
blocks from the available lists. If a limiting supply inequality is
tight, a deviation may leave a small unmatched fraction. Process
such items separately, dropping the corresponding mixed credits.
This also covers $d=0$, when the excess $L$ vanishes. Rounding to
multiples of 96, separate processing and incomplete last packets
have total normalized cost bounded by a constant times the
tolerance plus $O(1/n)$. The earlier designation rules have fixed
finite depth and use independent copies at each address. The law
of large numbers applies to each quota, so the abort probability
vanishes. Sending the tolerance and coding slacks to zero gives
every rate below the displayed lower bound.
