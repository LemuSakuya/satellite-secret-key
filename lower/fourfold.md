# Intersecting comparisons on four and eight status inputs

The source consists of independent triples of outputs of three
binary symmetric channels with the same fair binary input and
independent noises. The crossover probabilities to Alice, Bob
and the passive observer are $1/5,1/5,3/20$. Public discussion
is authenticated and has unrestricted length. The unit of rate
below is one original triple. All additions of bits are over
$\mathbb F_2$. A mask denotes the inner product with its binary
expansion, starting at the low bit.

The certified lower bound in bits per original triple is
$$
 C_{\rm SK}\ge \frac{180724134664912857974}{10^{22}}=0.0180724134664912857974.
$$

This construction uses the [grouping and conditional experiments](support/levels.md)
of the two-level calculation. It specifies the changes to those
experiments below. In particular, direct tests and compressed status
calls have different charges. A direct test announces the two local
answers. A coded status call teaches both answers to both terminals
and makes their discrepancy public. Its direct status messages
are charged by conditional entropy and its compressed bins by length.
The lower bound is for the joint secret target after accounting for
every one of these charges.

## 1. Supplies before the new status codes

A raw pair is good if its local parities agree. This occurs with
probability $s=0.5648$. Conditional on a good pair the first Alice
bit is uniform, independently of the first discrepancy and
observation errors. In the notation of [the source calculation](support/levels.md#1-inputs-and-matching),
the discrepancy $D$, first observation error $n$ and sum $t$
of the aligned reading errors have masses
$$
 \Pr(D,n,t)=\frac{1}{5648}
 \begin{pmatrix}3025&169&715&715\\256&256&256&256\end{pmatrix}_{D,n+2t}.
$$
A binary merge compares two child representatives by disclosing
their local sums. On an equal discrepancy keep one representative
and the public offsets to all others. Otherwise open both
representatives, return any good inputs to the appropriate stream
and retry. For an initial error $x$ define the two doublings
$$
 p_1=x,\quad c_1=1,\quad
 h_j=p_j^2+(1-p_j)^2,\quad
 p_{2j}=p_j^2/h_j,\quad c_{2j}=2c_j/h_j
 \qquad(j=1,2).
$$
Apply these to the raw pair parities with $x=1-s$,
writing $(p,c)=(p_4,c_4)$. Ordinary good positions from failed
merges have frequency $u=s/2-2(1-p)/c$ per original sample.

The completed groups announce row $H=15$ on the four first
coordinates. Match the representatives in pairs within each
class $e$ of the row discrepancy. Denote the two types of
successfully matched representatives by $E$ for $e=0$ and
$O$ for $e=1$. An unsuccessful match returns its single good
member as an open quartet. With
$$
 P_0=(1+(225/353)^4)/2,\quad P_1=1-P_0,\quad
 a_e=(1-p)P_e,\quad b=p/2
$$
the frequencies and priors in order $E,O$ are
$$
         m_e=\frac{a_e^2+b^2}{4c(a_e+b)},\qquad
         q_e=\frac{b^2}{a_e^2+b^2}.
$$
Separately, group the ordinary positions in fours and apply the
same two doublings to their row-$H$ parities at $x=P_1$.
Write $(r,d)$ for the resulting error prior and mean number of
input quartets. Denote this third type of representative by $P$.
It has frequency $\lambda=u/(4d)$ and error prior $r$.
The frequencies of open quartets of each parity are
$$
 f_e=\frac{uP_e}4-4\lambda Q_e+\frac{a_e b}{2c(a_e+b)},\qquad
                     (Q_0,Q_1)=(1-r,r).
$$
In particular $f_e+2m_e(1-q_e)+4\lambda Q_e=sP_e/8$.
The [renewal and normalization argument](support/combined.md#2-second-matching-on-ordinary-positions)
justifies these identities with four members in the second
completion. Use of status codes below leaves the categories fixed.

## 2. Open even quartets

For an open even quartet first test $A=3X$. When its discrepancy
is zero also test $B=5X$. On success at both tests retain the
remaining repetition bit with the [private flip](support/status-private-tail.md)
of probability $28261/10^8$ and one-way reconciliation.
On an open odd quartet disclose row 3 and test $C$, the first bit
of the half with agreeing local parities. Write $V_0,V_1$ for
the open budgets of the two parities before any $B,C$ mixing.

The prior $\rho$ of the discrepancy of $A$ is
$[2v(1-v)]^2/P_0$ where $v=64/353$. Use the following
[eight-input procedure](cube.py) on its status calls. Number the
positions by their unit masks $1,2,4,\ldots,128$. Start by
directly comparing row 255.

* For an odd discrepancy directly compare row 15 and finish on
  the two halves separately.
* For even discrepancy code row 15. If this row is odd, finish
  on the two halves separately.
* For even discrepancies on both rows, code row 51. Then compare
  row 3 directly when row 51 is odd, and by coding when it is even.
  The discrepancies on masks $3,12,48,192$ and both local answers
  for these masks now follow by linear combination. In each such
  two-position pair compare its first position directly for odd
  pair discrepancy and by coding for even pair discrepancy.

To finish one half, describe masks relative to its four positions.
The parties know both local total parities of the half. On an
odd half directly compare row 3 and disclose the first bit of the
odd pair. Code the first bit of the even pair. On an even half
code row 3. At discrepancy one disclose masks 1 and 4 directly.
Otherwise code row 5 and finish with mask 1, using a direct
comparison if row 5 was odd and a coded comparison otherwise.
These are the four-input comparisons of Section 3 below.
Every decision uses a discrepancy known before the comparison.
The program checks the resulting eight masks have rank eight
on all 256 patterns.

For a fixed discrepancy pattern, let $H_D$ be the span of all
direct rows of this primary procedure, excluding direct messages
inside its coded calls. Their minimal nonempty supports form a
disjoint partition, checked in [cube.py](cube.py). Charge the
corresponding XORs first. An XOR that contains an error can be
charged one bit. Otherwise use the observation of the XOR of the
clean inputs. The clean channel includes the actual later $B$
discrepancy, and the error channel is erased. Treat each previous
coded row made public by an accepted designation as another
known row, so the current known span is $K\supseteq H_D$.

For pricing a coded row $w$, all masks in $w+K$ give the same
answer up to known offsets. Drop coordinates known individually.
Merge coordinates when their difference mask belongs to $K$.
At a merged coordinate, align all clean readings by the public
differences. They are repeated readings on the same bit. For
each remaining mask use the parity of its intersection with
each merged class to reduce it to a mask on the classes.
Discard a mask that uses a class with no clean reading.
Among the surviving minimal masks select disjoint ones in
increasing order of the upper entropy estimates, breaking ties
by the integer masks on the classes. Combine their observations
as repeated readings of the tested bit. An empty selection uses
an erasure. These operations are valid because in computing this
single conditional entropy we can retain just the within-class
differences and the differences of the selected masks. Before
these differences the selected disjoint components use disjoint
independent inputs. Given the differences and the tested bit,
their noise observations remain independent.

A clean position $i$ of the first test is assigned the shortest
all-clean witness in the final known span,
$$
 h_i=\min\{\,|w|:w\in K,\ w_i=1,\ w\mathbin{\&}D=0\,\}.
$$
Use $h_i=0$ when the set is empty. At $h_i=1$ the first answer
is known directly. At $h_i>1$ its witness supplies an additional
reading from the other members through their XOR. Thus the
original nine individual $B$ prices $L_h$ still apply.
At a terminal the total later saving is
$\sum_{i:D_i=0}(L_0-L_{h_i})$. This is subtracted once.
Only answers recoverable from direct messages are designated.

Compute the remaining charge backwards at each node. For
discrepancy $z$ let $a_z$ be the future charge with the current
known span and $b_z$ the charge when the tested row is added.
Use the credit $(a_z-b_z)_+$ and ignore unhelpful designations.
At a coded node add the two-credit price with the actual prior
and both conditional observation laws to the weighted mean of
the $a_z$. At a direct node use that mean alone because its
disclosure was included in $H_D$. The observation law mixes the
complete status patterns with their conditional probabilities,
including the pattern label. It is an observation in an entropy
estimate. The terminals never need it to decide a test.
A designation at one address uses the discrepancies of its
entries at that address, and no later discrepancy in the
corresponding primary block. Thus the conditional expectations
used in these future charges are unchanged.

At the coded nodes 15 and 51 the [four-input rule](intersect.py)
is an additional option, keeping the two singleton credits and
giving zero other credits. The price used is the smaller of
this price and the ordinary binary status price. To construct the
input channels of that option, round each reliability down to a
multiple of $2^{-80}$. Also keep a fraction of each observation's
mass rounded down to this grid and assign the remainder to an
erasure. This is a degradation. One may independently thin
each reliability class, then flip the retained sign at the
probability that achieves its smaller reliability.

Before the additional options the price per first input is
$0.525023759465014\ldots$ to the precision displayed.
Using both options gives an upper price below
$0.524128929742782$. The resulting $V_0$ exceeds
$0.3100735842554136$. The final private flip is already included.

## 3. Four-input comparisons with different priors

For four independent fair input bits with independent discrepancy
probabilities $p_i$, start by directly comparing mask 15.

* At odd total, directly compare mask 3. Disclose the first
  position of the odd pair and code the first of the even pair.
* At even total, code mask 3. At discrepancy one directly disclose
  masks 1 and 4. At discrepancy zero code mask 5, then compare
  mask 1 directly if mask 5 was odd and by coding otherwise.

The [complete enumeration](intersect.py) checks full rank on all
16 outcomes and uses masses $\prod_i p_i^{d_i}(1-p_i)^{1-d_i}$.
The law may depend on the input position. Price the direct
span and coded rows in the order described in Section 2.
In the four-input case with two known disjoint pairs, a tested
row can be the sum of one bit from each pair. Combine the
individual readings within each pair, then take their parity.
In the other cases all minimal masks in the coset of the tested
row are disjoint. The program checks disjointness explicitly.

At a terminal use the known span of all primary direct rows and
all accepted coded rows. Give a singleton credit if the unit
mask is in this span. In estimating a nonsingleton's later saving,
a witness XOR may use only members whose unit masks are absent
from the span. Take the largest allowed saving among these
witnesses. Dropping any remaining constraints can only increase
the entropy charged. The input, XOR, and joint readings use
64, 64, and 128 reliability bins respectively as in
[the two-channel calculation](support/frontier.md#3-residual-groups-with-both-kinds-of-members).

## 4. Which lower tests are used

On first-level matches of types $E,O$ learn the aligned representative
and its discrepancy. At discrepancy one retain the representative
alone. At discrepancy zero and a direct singleton, process the
two words as ordinary open quartets with budget $2V_e$.
Otherwise apply the [even and odd paired rules](support/levels.md#3-first-level-matches-and-crossed-comparisons).
On a regrouped representative $P$ use the two pairs of words
described in [the hidden-parity construction](support/levels.md#4-regrouped-ordinary-quartets).
Use the two crossed even trees at discrepancy zero and the two
relative-minority comparisons at discrepancy one. A direct
singleton instead uses four ordinary open quartets, with budget
$4V_0$ or $4(V_1+\delta)$ as applicable. Here $\delta$ is the
smallest certified mixed saving in Section 6.

Switch each continuation before making any lower comparison.
The [conditional identity](support/levels.md#2-a-conditional-identity-for-a-change-of-tests)
justifies the switch. For a direct status record $T$, fixed
discrepancies and schedules $D'$, and ordinary observation
$Z$, the entropy of the joint representative vector $R$ after
the direct messages is
$$
            H(R\mid Z,D')-H(T\mid Z,D')=H(R\mid Z,D',T).
$$
At any switched position the representative value is already a
function of $D',T$. Its ordinary local observations can therefore
be replaced without changing the right side, by conditional
independence of different cells given their respective values.
Use the virtual old channels for that entropy estimate, then
condition all lower targets on the actual representatives. Every
lower witness excludes switched entries. For a first-level
substitution subtract an upper endpoint of the old conditional
gross and add $2V_e$. For a second-level substitution cancel
the particular assigned conditional lower budget and replace it
in full. The [conditional calculation](substitute.py) and
[odd observation tables](relay.py) evaluate these quantities.

Denote by $U$ the first coded comparison, mask 5 on a crossed
word, of an unswitched, successful $E$ experiment. Denote by
$V$ each of the two corresponding comparisons in an unswitched
even $P$ experiment. Both have discrepancy prior
$Q=2\rho(1-\rho)=0.2567977080658775\ldots$. Their observations
differ because the two representatives have different meanings.
The [lower comparison calculation](peer_rows.py) retains all
direct checks and final labels in both discrepancy outcomes.
It also allows the eight-input cancellation procedure at mask
10 with no preceding designated lower answer, retaining the
one applicable success credit.

## 5. Discussion order and charging across levels

Process the upper $E$ representatives first using blocks of 16
as in [the paired calculation](support/whole.md). This determines the
eligible $U$ entries. For each such queue assign $21/50$ of its
entries to packets in the order $P,U,P,U$ and $29/50$ to packets
in the order $P,U,U,U$. For either packet type the parties may
use separate calls if those are cheaper. Leftover $P$ positions
use a four-input call on $P$ alone. Now the eligible $V$ entries
are determined. Assign them to packets $O,V,O,V$, with the
same separate option. Leftover $O$ use the prior eight-input
representative call. In each joint packet use Section 3.
Finish the lower tests along their specified paths. Multiple
positions of a single parent are placed in separate queues.

The prices in [packet.py](packet.py) are evaluated in reverse
order of this description. Let $F_O$ be the separate upper
charge for an $O$, including future savings. At the first
comparison $V$ of a lower even tree, let $J_V$ be its separate
price and $M_{OVOV}$ the full four-position charge including
the applicable future savings. Assign the price
$$
                   J'_V=\min\{J_V,(M_{OVOV}-2F_O)/2\}
$$
to each of the two $V$ entries. This leaves the charge $F_O$
on every assigned $O$. All following lower calls retain their
own designated and undisclosed continuation prices.

Use this $V$ calculation in the two lower even fees of $P$,
including the fees with an additional peer reading. Let $F_P$
be the resulting separate upper charge for $P$. It uses
Section 3 on four $P$ inputs with mixed-status peer groups as
in [the two-channel calculation](support/frontier.md).
For an original separate price $J_U$ charge
$$
 \begin{split}
 J'_U={}&\tfrac{21}{50}\min\{J_U,(M_{PUPU}-2F_P)/2\}\\
 &+\tfrac{29}{50}\min\{J_U,(M_{PUUU}-F_P)/3\}.
 \end{split}
$$
This leaves the assigned $P$ charges unchanged. Use $J'_U$
in all prices of $E$, including the representative-dependent
continuations. The two charged limits sum to the actual packet
upper budget on every used joint block. The subtraction in each
formula is an assignment of a single budget across cells.

For a joint packet allow a further credit when two individually
unknown positions have a public XOR and both are clean.
On a pair of crossed rows, each can use the other's observation
for its later calls. On a crossed row paired with a representative,
both can use that same XOR in their respective estimates. The
representative receives the row's evidence in its basic
experiment, omitting external signals from preceding groups.
The row receives the representative's clean reading. Use the
same pair credit within separate four-input row calls. The
[three-coordinate likelihood table](peer_rows.py) combines
the tested row, the representative and the earlier row-5
answer. On the branch with this added peer reading, coarsen
the external representative observation to 16 bins and the
row reading to eight bins. An $O$ credit uses eight bins for
the $V$ reading. A $P$ credit uses 16 bins after combining the
$U$ reading with the other pair's observation. The two directions
use the actual data available for a particular entropy estimate.
The individual upper bounds can each discard the other's
direct message constraints, by the entropy chain rule.

## 6. Guaranteed supplies and final allocation

A guaranteed clean singleton of a representative procedure has
zero discrepancy and its own unit mask already in the primary
direct span, before any optional designations. Such a value
remains directly recoverable under all subsequent choices.
Write $z_E,z_O,z_P$ for lower bounds on the expected fractions
of these positions among representatives of the indicated type,
including errors in the denominator.

For an intersecting four-input block with schedule $\tau$,
let $J$ index the representatives, $p_i$ be the four priors and
$H_d$ the primary direct span of Section 3. Compute
$$
 z(\tau)=\sum_{d\in\{0,1\}^4}
 \left(\prod_i p_i^{d_i}(1-p_i)^{1-d_i}\right)
 \frac{1}{|J|}\sum_{j\in J}
 {\bf1}\{d_j=0,\ 2^j\in H_d\}.
$$
Here $j$ starts at zero. In the pure $P$ case the enumeration
reduces to $r(1-r)(r^2+(1-r)^2)+5r^2(1-r)^2/4$.

For the pure $E,O$ split of length $n$ at prior $q$, put
$P_k=[1+(1-2q)^k]/2$. Write $u(k,z),v(k,z)$ for the expected
counts of clean singleton groups conditional on parity $z$,
separately for the rightmost residual group and for all others.
For $k=1$ these are $1-z,0$. For an even node with $k>1$
the peeled first bit joins the last group, which can no longer
be a singleton. Thus $u(k,0)=0$ and $v(k,0)$ is the average
of $v(k-1,b)$ with $\Pr(b=1)=q(1-P_{k-1})/P_k$.
For an odd node let $i=\lfloor k/2\rfloor$, $j=k-i$.
Its first child's parity $b$ has probability
$(1-P_i)P_j/(1-P_k)$ of being one. Average
$u(j,1-b)$ for $u(k,1)$ and
$v(j,1-b)+u(i,b)+v(i,b)$ for $v(k,1)$.
The unconditional expected total divided by $n$ gives the
fraction $z_n(q)$. This counts singletons of the original
direct partition, so even a last member that is never peeled
can contribute. The [supply calculation](packet.py) uses
$$
\begin{aligned}
 z_E&=z_{16}(q_0),\\
 z_O&=\min\{z_8(q_1),z(OVOV)\},\\
 z_P&=\min\{z(PPPP),z(PUPU),z(PUUU)\}.
\end{aligned}
$$
The three values start with $0.05590627$, $0.09627930$ and
$0.14469999$, respectively. These bounds hold for each choice
of a separate or a joint calculation. At any address, this
choice depends on the prior and the channels, before the
discrepancies of the chosen entries have been revealed.

Let $u_*=m_0(1-q_0-z_E)$ and $v_*=2\lambda(1-r-z_P)$.
The numbers of eligible $U,V$ per original sample have these
as upper limits. Section 5 therefore needs at most
$(21/50+29/150)u_*$ positions of type $P$ and $v_*$ positions
of type $O$. The corresponding margins satisfy
$$
 \lambda-\frac{46}{75}u_*>0.00000661,\qquad
 m_1-v_*>0.00015168 .
$$
An assigned representative is used exactly once. A separate
procedure selected at a joint address can be implemented on
parallel copies of that address with the same input totals.

The open even stock and the initial open odd demand eligible
for the final mixed procedure are bounded by the selected quotas
$$
 w=f_0+2m_0z_E+4\lambda z_P,\qquad t=f_1+2m_1z_O .
$$
Only these guaranteed amounts are used at the first level.
There can be at most $4\lambda r$ additional open odd entries
at the second level. The supply of $B$ positions is adequate since
$$
     (1-\rho)w-\tfrac8{10}(t+4\lambda r)>0.00053095 .
$$

Use the [two mixed schedules](rules.json) and
[adaptive cancellation calculation](support/pool-adaptive.md).
At an actual class $h$ of Section 2 this replaces eight
separate $B$ calls and ten separate $C$ calls, including
their previous observation advantages. It saves at least
$\delta_h$ per $C$, evaluated by [mixed.py](mixed.py).
Write $\delta=\min_{0\le h\le8}\delta_h$.
Before any designation the original clean witness size $g$
is computable in the primary direct span. For $g>0$ the
final size satisfies $1\le h\le g$ since the span can only
increase. Use the guaranteed saving
$$
 b_g=\min_{1\le h\le g}\delta_h \quad(g>0),\qquad b_0=\delta .
$$
The [enumeration](cube.py) of the 256 patterns gives the mass
$s_g$ of clean positions of original class $g$ per first input.
It verifies $\sum_gs_g=1-\rho$. To serve the first $t$ entries
of type $C$, assign up to $10ws_g/8$ per class in decreasing
order of $b_g$, splitting each class into the actual classes
for coding. Write $M$ for the resulting lower saving.
Charge $\delta$ on the additional switched odd entries only
inside the $P$ budget of Section 4. This avoids counting an
entry in both $M$ and that budget. No mixed credit is assumed
for any other newly opened first-level positions.

## 7. Independence, decoding and secrecy

All grouping choices are made by fixed schedules, previous
discrepancies and position labels. For a given status call,
the direct record includes only the uncoded absolute answers
of that call. Its coded bin indices are charged at full length.
The [conditional observation argument](support/adaptive-residual.md)
uses a different chain order when estimating the entropy of
the direct record. The actual protocol always decodes in
chronological order.

In forming a new address, retain its complete relevant earlier
history, including the position inside each preceding group.
In particular, use distinct earlier $E$ blocks for the $U$
inputs to one packet. For the $V$ entries retain the position
of the lower pair in its $P$ block, the role of that $P$
in its earlier packet and the provenance of that packet's
$U$ entries. Take the $V$ entries in an $OVOV$ packet from
disjoint copies of that entire earlier experiment. This also
separates the other pairs used to observe their representatives.
Keep the $O$ entries independent of those copies. Apply the
same convention to coded comparisons inside a packet and
to the final $B,C$ allocation.

Here is one implementation of this separation. For each
fixed finite depth, repeat an earlier experiment in independent
batches. Split every output list by full address and position.
Each list contributes at most one item from an individual
predecessor block to a new call. If different lists could
reuse a predecessor, take them from independent batches by
cyclic permutation of the batch indices, with a distinct shift
for each slot of the new block. For several roles taken from
one list, divide that list into disjoint slot lists. Equivalently,
color the output slots of each of the finitely many preceding
types in a large array of independent copies. Use distinct
colors in any one new block and cycle the colors over all
blocks. This preserves every limiting frequency. Positions
at different addresses need not be independent of one another.
A charge on one address can drop constraints from all the
others. Condition only on the discrepancy information needed
to reach the address before imposing its absolute answers.
All earlier aggregate discrepancies of a completed call
are functions of the individual discrepancies already learned.
The remaining constraints on independent earlier experiments
thus separate. Each designation is independent of the later
local events given its earlier address and its current
discrepancy. This justifies both single-bit channel mixtures
and the expected future savings used in the recursions.

For the entropy accounting, first retain every ordinary
comparison, all final discrepancy labels, the observer's
readings and all public schedules. The joint target contains
the Alice inputs of the status calls and the selected final
residual bits. Direct answers inside the status calls are
functions of this target and the known discrepancy labels.
For a joint packet apply the replacement identity in Section 4
to the complete vector of packet inputs. A switched representative
is directly known, and its old and new local observations are
independent of the rest conditional on that representative.
The newly selected lower targets are handled conditional on
the actual representative. In particular one can account for
the last packet layer first, then the preceding $P,U$ layer
and finally the initial $E$ layer. Each use of a virtual old
law is limited to a representative already determined by
the corresponding direct record. No substituted local observation
supplies a witness at another unswitched entry. The gross
entropies and direct charges consequently combine as in
Sections 4 and 5.

Fix finite trial quotas, packet sizes and recursion depths.
Pad incomplete packets with separate direct procedures, or
discard them. Apply the [finite coding argument](support/coding.md)
to independent repetitions of this finite experiment.
Use Slepian–Wolf coding for each compressed message conditional
on the information held at that time by its decoder. For any
positive fixed coding slack the first decoding error probability
tends to zero by a finite union bound. In the ideal experiment
the joint target conditioned on the observer and the direct
record has the computed entropy lower bound. Conditional
typicality gives the corresponding smooth probability bound
up to arbitrarily small rate slack. The total bin length
subtracts at most that many bits from this bound. A public
independent two-universal hash of the entire target gives
vanishing variation distance from a uniform key independent of
the observer and discussion. The actual experiment differs
by at most the decoding error probability.

For each fixed depth the finite lists above obey the law of
large numbers. One can first use quotas slightly below the
available supplies, and slightly above the required raw input.
On a shortage abort with a fixed dummy output. The positive
margins and then the vanishing quota slacks give the limiting
frequencies above. In particular the recycling does not assume
a deterministic cost for a random matching tree. Finally let
the finite depth slacks in the [status estimates](support/bernstein-status.md)
go to zero. Every rate strictly below the resulting expression
is attainable.

## 8. Integer bounds and final rate

The [arithmetic module](arithmetic.py) uses rational numbers and
directed integer intervals on a grid of width $2^{-128}$.
The logarithm calculation reduces its argument to $[1,2]$
and encloses a convergent series. For an observation with posterior reliability $r$, write
$g(r)=h_2((1-r)/2)$. On each grid interval, concavity puts
$g$ above its chord and below its tangent at the midpoint.
Both affine averages are evaluated at the exact mean reliability
of that interval. Convexity of $r^{2k}$ gives the lower moment
bounds used to estimate XOR entropy deficits. Replacing a
reliability by its conditional mean within a bin corresponds to
dropping the finer bin label and retaining the aligned sign.
The status budget combines
the [pooled singleton rule](support/pooled-status.md),
the [adaptive auxiliary rule](support/adaptive-status.md)
and the [Bernstein inequalities](support/bernstein-status.md).
All acceptance and credit choices use the stated price bounds.

The short integer evaluation in [auxiliary.py](auxiliary.py)
can be verified as follows. Let $N=256$ and $S=2^{128}$.
Write $H_{vk}$ for the integer coefficients at weight $v$
and $C_v=\binom Nv$. Their parameters have magnitude at most
$S$ except for the first parameter, which is exactly one.
In the running minimum set $d_w=\lceil w/2\rceil$ and
$$
 t_w=d_w\min\left(4S,\ \min_{1\le v\le w}
 \left\lfloor\frac{\sum_k H_{vk}\theta_k}{C_vd_v}\right\rfloor\right).
$$
Set
$$
 B=\max\left(4S,\max_v
 \left\lceil\frac{|H_{v0}|+S\sum_{k>0}|H_{vk}|}{C_v}\right\rceil\right).
$$
Then $|t_w|\le NB$ and $\sum_w |t_w|\le N^2B$.
For a quotient $\sum_w a_w t_w/b$ with positive denominator
and nonnegative weights, take $u_w=\lfloor2^{184}a_w/b\rfloor$
and $D=\sum_wu_wt_w$. The true quotient is between
$(D-N^2B)/2^{184}$ and $(D+N^2B)/2^{184}$.
If the floors of these two endpoints agree, that integer
is exact. Otherwise the full integer quotient is evaluated.
Trailing zero terms of the reduced weights can be omitted
because each running minimum uses only preceding coefficients.

Let $K_E,K_O,K_P$ denote the respective net budgets of a
representative of each type under the assignments of Section 5.
The [source-to-rate computation](fourfold.py) gives the following
lower endpoints per original sample.

| Term | Lower endpoint |
|---|---:|
| $f_0V_0$ | 0.0061141770762304253656 |
| $f_1V_1$ | 0.0022303087290816893039 |
| $M$ | 0.0000656587880918636626 |
| $m_0K_E$ | 0.0046064545559859101247 |
| $m_1K_O$ | 0.0012615109953335258062 |
| $\lambda K_P$ | 0.0037943033217678715341 |

The [record](fourfold.txt) sums the unrounded budgets before
taking the last lower endpoint. Therefore
$$
 C_{\rm SK}\ \ge\ f_0V_0+f_1V_1+M+m_0K_E+m_1K_O+\lambda K_P
 \ \ge\ \frac{180724134664912857974}{10^{22}}.
$$
This conclusion is an achievable lower bound. Equality with
the capacity has not been established.
