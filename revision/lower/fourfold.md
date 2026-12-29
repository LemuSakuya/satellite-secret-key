# Joint status comparisons and conditional allocation

The source consists of independent triples of outputs of three
binary symmetric channels with the same fair binary input and
independent noises. The crossover probabilities to Alice, Bob
and the passive observer are $1/5,1/5,3/20$. Public discussion
is authenticated and has unrestricted length. The unit of rate
below is one original triple. All additions of bits are over
$\mathbb F_2$. A mask denotes the inner product with its binary
expansion, starting at the low bit.

The lower bound, in secret bits per original triple, is
$$
 C_{\rm SK}\ge \frac{181035432588071273428}{10^{22}}=0.0181035432588071273428.
$$
The observer sees the complete public discussion. The agreement
error and the variation distance from a uniform key independent
of the observer and discussion tend to zero. The argument concerns
asymptotic rates. Its finite computations use a fixed protocol,
with no search for an optimum during transmission.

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

One can derive the table before any matching. For a single triple
let $d=X\oplus Y$ and $n=X\oplus Z$. Summing over the fair hidden
bit and the three independent flips gives
$100\Pr(d,n)=((55,13),(16,16))$, with $X$ independent of $(d,n)$.
For two copies, the local parity discrepancy is $d_1\oplus d_2$
and the aligned tie is $n_1\oplus n_2$. Multiplying the single-copy
weights gives the displayed table on parity agreement and total
integer mass 4352 on disagreement. In the latter case $d_1$ is fair.
The [source enumerator](source.py) checks both tables directly.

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

Section 6 replaces this last operation on selected positions.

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

### Using overlapping observations

Keep the inclusion-minimal remaining masks. An empty family
gives an erasure. The [factorization procedure](factor.py) uses
all remaining masks, including witnesses that overlap. At each node
of the factorization, the XOR of any two masks in the family is
a known linear form. In the reduced coordinates a known form
includes the within-class offsets used for alignment. This property
holds at the root by construction.

* A single mask is the XOR of its distinct class coordinates. Use
  the XOR channel of those independent observations.
* Join coordinates by an edge if they occur in some common mask.
  If this graph is disconnected, each mask lies inside one component.
  Factor the components separately. Pick an anchor mask from each.
  Their values differ by known offsets, so the component channels
  are repeated readings of a single bit. Within each component
  the known-difference property is inherited by restriction.
* Otherwise take the connected components of the complement graph.
  Project the mask family onto each component and remove duplicates.
  The program checks that the original family is exactly the Cartesian
  product of these projections, with masks on disjoint components
  combined by XOR. Holding every other projection fixed shows that
  two choices in the same component again differ by a known form.
  Factor each projected family, then combine their anchors by XOR.

Repeated readings and XORs use 128 and 64 reliability bins respectively.
The program checks every split and solves every nonempty family in
this way. The [direct history check](source.py) also tests the public
offset property before merging, on 3,968 coded histories.

To justify the channel calculation, retain only the within-class
differences and the anchor differences actually used at repeated-reading
nodes. Before imposing such differences, disjoint components use
independent fair bits with independent local noises at a fixed
discrepancy pattern. Each anchor is fair conditional on its internal
differences. In a repeated-reading step the anchor offsets have
uniform signs independent of the common value and the noise. Aligning
the signs therefore gives independent noise experiments on that value.
In an XOR step the anchor bits in the disjoint components are independent
and fair before conditioning on their sum. These two statements prove
the indicated channels by induction. A known offset from the final
anchor to the requested bit completes the alignment. In each entropy
estimate one can discard additional public constraints. All sign
operations and degradations describe observations for the analysis.
The terminals use only their own data and the public schedule.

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

With the recursive comparison rule of Section 3 the resulting
first-test price $F_A$ is less than $0.523822130077715$. Before
mixed allocation the two budgets satisfy
$$
 V_0>0.3103803839204809,\qquad V_1>0.1147650318388497 .
$$
The first figure includes the private flip.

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

### Recursive substitutions

A comparison address has prior $p$, two labelled observation laws
and two conditional credits. As an alternative to the binary status
procedure at that address, draw four independent entries with that
same law and apply this section again. Charge the expected block
cost divided by four. At the terminal of this substituted block
give the original success or failure credit to each individual
entry whose unit mask is recoverable from direct rows. Give no
other credit at that terminal. Each entry is credited at most once.
This remains a valid substitution inside a packet of unlike types.
In that case the four copies are of one coded question at a fixed
address of the packet, with the proper conditional mixture for that
question.

Every outer application of this section starts with depth parameter
three. For an internal coded row at current depth $d>0$, take the
smaller of its usual charge and the specified substitute when one
of these rules applies.

* For mask 3 and $p<2/5$ use a block at depth $d-1$.
* For mask 5, if the preceding coded mask is directly available,
  $d=3$ and $p>17/100$, use one block at depth zero.

Depth zero applies the four-input rule once and uses ordinary
binary prices for its coded questions. These rules apply to pure
and joint packets as well as the four-input options on masks 15
and 51 of Section 2. In every substitution the mixture retains
its label before the dyadic degradation of Section 2. The program
checks the reduced law has total integer mass $2(2^{80})^2$.

For the conditional independence argument separate the queues
by earlier slot, relevant history and enclosing block. Each of
the four copies in one substitute comes from an independent
earlier experiment. Its own discrepancy and the other three
discrepancies can determine whether to use an individual credit.
Conditional on this entry's discrepancy, the other copies do not
affect its later local law. Thus a credit defined by an expected
continuation difference remains available. Induction over the
fixed depth gives the same claim for every nested block.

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

### A fixed alternative for the crossed mask 10

On the successive clean branches of masks 5 and 1, mask 10 has
discrepancy prior $p_{10}=2R(1-R)$, where
$R=684204032/7676738689$ is the conditional discrepancy probability
of $B$. A failure ends this branch. On success let $c$ be the
nonnegative continuation saving for a directly known answer to
mask 10. The [alternative](tenth.py) uses Section 2 on eight
copies of this comparison. It keeps only the mandatory observation
of the representative. An initial $U$ tree drops the outside
representative observation, and a regrouped $V$ tree keeps the
other pair's observation. The earlier designated masks inside
this tree remain in the law. The local failure observation is
erased. Both are allowed degradations in the entropy upper bound.

For each row of the following table, choose the indicated rational
credit $c_*$ for a directly determined clean singleton, and zero
other credits. The entries are numerators with denominator $100000$.

| Tree | No earlier designation | 1 only | 5 only | 5 then 1 |
|---|---:|---:|---:|---:|
| $U$ | 465 | 465 | 440 | 618 |
| $V$ | 328 | 353 | 335 | 508 |

These eight constants specify the policy. All eight prices are
computed from the laws. Let $J_*$ be a price at the chosen credit
and $\gamma$ the unconditional mass of clean unit masks already
present in the eight-input primary direct span, divided by eight.
The exact enumeration gives $\gamma>0.1119858859616627$.
Every such singleton is designated by the terminal rule. A given
implementation may designate a larger fraction $\sigma$. Its true
charge with continuation credit $c$ is bounded by
$$
 J_* - \sigma(c-c_*) \le J_* - \gamma(c-c_*).
$$
The program checks $c\ge c_*$ at every use, including all peer
observations. Only the incremental credit is applied in the last
subtraction. Take the smallest of this alternative and the available
ordinary charges, making the choice before observing any new status.

## 5. Discussion order and charging across levels

Process the upper $E$ representatives first using blocks of 16
as in [the paired calculation](support/whole.md). This determines the
eligible $U$ entries. For each such queue assign $21/50$ of its
entries to packets in the order $P,U,P,U$ and $29/50$ to packets
in the order $P,U,U,U$. Use all these joint packets. Leftover $P$
positions use a four-input call on $P$ alone. Each unswitched even
$P$ now gives two eligible $V$ entries. Assign every $V$ to an
$O,V,O,V$ packet, and use the eight-input representative call
on the remaining $O$ positions. In each joint packet use Section 3.
Finish the lower tests along their specified paths. Place different
positions of one parent in separate queues.

The prices in [packet.py](packet.py) are evaluated in reverse order.
Use $F_O,F_P$ for the separate upper charges, each including its
particular future savings. Let $M_{OVOV},M_{PUPU},M_{PUUU}$ denote
the full packet charges, including the applicable conditional
continuations. The value $M_{OVOV}$ excludes the additional
$4\beta\delta$ of Section 6 for that packet. The $P,U$ packet
fees use the resulting $V$ prices and the $P$ replacement credits,
which already include the applicable odd allocations.
Charge each $V$ the price
$$
 J'_V=(M_{OVOV}-2F_O)/2-2\beta\delta.
$$
The last term is the extra mixed saving proved in Section 6. An
$OVOV$ block has two $O$ and two $V$, so the packet cost is covered
exactly after including the savings on $4\beta$ additional odd
quartets. Retain $F_O$ on every assigned $O$.

Use this $V$ calculation in the two lower even fees of $P$, including
the fees with an additional peer reading. Compute $F_P$ on four pure
$P$ inputs using Section 3 and the peer readings of the
[two-channel comparison](support/frontier.md). Charge each $U$ the
weighted price
$$
 J'_U=\frac{21}{50}\frac{M_{PUPU}-2F_P}{2}
      +\frac{29}{50}\frac{M_{PUUU}-F_P}{3}.
$$
Retain $F_P$ on all assigned $P$ positions. These identities split a
single packet budget across its inputs. They hold at each observation
address, including the continuations where a representative has
additional evidence.

For a joint packet allow a further credit when two individually
unknown positions have a public XOR and both are clean.
On a pair of crossed rows, each can use the other's observation
for its later calls. On a crossed row paired with a representative,
both can use that same XOR in their respective estimates. The
representative receives the row's evidence in its basic
experiment, omitting external signals from preceding groups.
The row receives the representative's clean reading. The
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

The [observation enumerator](crossed_jobs.py) constructs the eight
$U$ observations from the unobserved case and residual group sizes
two through eight. For $V$ it constructs the mandatory other-pair
reading, all possible pure-$P$ peer multisets and the extra clean
$U$ reading. The program checks that precisely these 16 observations
are used, matching each by its complete integer law. This is a
parallel evaluation of the backward recursion.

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
 z_E=z_{16}(q_0),\quad z_O=z_8(q_1),\quad z_P=z(PPPP).
$$
The three values start with $0.05590627$, $0.09627930$ and
$0.14469999$, respectively. The joint fractions for $PUPU$,
$PUUU$ and $OVOV$ exceed the respective separate fractions.

### Joint accounting for the three populations

Write $a=21/50$ and define
$$
 \alpha=a[z(PUPU)-z_P]+\tfrac{1-a}{3}[z(PUUU)-z_P],\qquad
 \beta=z(OVOV)-z_O .
$$
Both are positive. The exact calculations give
$0.04999582<\alpha<0.05$ and $0.13392102<\beta<0.13392103$.
Use the upper counts $u_*=m_0(1-q_0-z_E)$ and
$v_*=2\lambda(1-r-z_P)$ per raw sample. In Section 5 at most
$[a+(1-a)/3]u_*$ representatives $P$ and $v_*$ representatives
$O$ are required. The margins satisfy
$$
 \lambda-\tfrac{46}{75}u_*>0.00000661,\qquad
 m_1-v_*>0.00015168 .
$$
All primary clean representative singletons are switched. The
estimates check the required continuation credits are nonnegative.

Let $u'\le u_*$ be the actual frequency of eligible $U$.
Every successful $E$ that remains unswitched gives exactly one
such entry. Hence the number of even quartets opened from this
population is $2[m_0(1-q_0)-u']$. The number of clean primary
$P$ singletons is at least $\lambda z_P+\alpha u'$, since the
two joint schedules consume $au'$ and $(1-a)u'/3$ representatives
$P$ respectively. Each opens four even words. The combined supply
is at least
$$
\begin{aligned}
 f_0+2[m_0(1-q_0)-u']+4(\lambda z_P+\alpha u')
 &= w+(2-4\alpha)(u_*-u') \ge w,\\
 w &= f_0+2m_0 z_E+4\lambda z_P+4\alpha u_* .
\end{aligned}
$$
Thus $w>0.0233205397490152$. The added guaranteed amount
$4\alpha u_*$ exceeds $0.0010505522229411$. The estimate holds
regardless of how many other $E$ positions were switched.

For any actual number $v'\le v_*$ of eligible $V$, the $OVOV$
packets use exactly $v'$ representatives $O$. This gives
$m_1 z_O+\beta v'$ clean primary $O$ singletons. Besides the
initial open odd quota $t=f_1+2m_1z_O$, we can assign $2\beta v'$
additional open odd inputs to mixed calls. The factor of two
is the number of words per clean $O$. Up to $4\lambda r$ more
odd inputs come from switched odd $P$ positions. Each open even
quartet yields a $B$ with probability $1-\rho$, independently
of the earlier selection given the opening. Even with maximal
demand the supply is adequate because
$$
 (1-\rho)w-\tfrac45(t+2\beta v_*+4\lambda r)
 >0.0005279679497121.
$$
Use disjoint $C$ lists for these three amounts. The last two
amounts receive the worst admissible per-$C$ gain $\delta$,
respectively in $J'_V$ and in the replacement budget of $P$.
Neither receives a second credit in the initial quota calculation.

### Mixed blocks and the last discrepancy

Reserve $w$ open even inputs before making their $A$ comparisons.
Their $A$ status procedure uses the same primary tree but the
modified terminal values below. The unreserved inputs use the
ordinary calculation of Section 2. At a fixed final observation
type $k$ combine eight $B$ entries and ten $C$ entries from
independent earlier experiments. The [two split schedules](rules.json)
are used in their listed order, the second only for $k=1$.
The [mixed recursion](support/pool-adaptive.md) cancels accepted
singletons and charges the correction for a removed peer observation.
For some clean $B$ entries we replace the private flip by a status
call on the residual bit. The [last-discrepancy proof](support/terminal.md)
charges both the information about earlier targets revealed by this
choice and the status messages themselves.

For types $0$ through $8$ use the Section 2 witness size $h$.
At $h=2$ there may be multiple clean peers whose pairwise XOR with
the selected bit is already known. Count the distinct clean $j\ne i$
for which $2^i\oplus2^j$ lies in the final direct span. If the count
is two or three take observation type $k=9$ or $10$ respectively.
Otherwise take $k=h$. The [terminal enumeration](cube.py) checks
the count is in $\{1,2,3\}$ at every size-two witness. The new
type keeps the two or three independent aligned readings of the
first answer. Use only the $A$ statuses and the final known span
to select the peers. Their $B$ statuses may label the observations
in the later entropy bound. At fixed $A$ data the same independence
and sign alignment as in Section 2 apply. A single mixed block
takes at most one entry from any such predecessor.

Let $L_k$ be the separate charge for a $B$ of this type, $L_C$
the separate charge for a $C$, and $D_k$ the mixed charge including
any terminal savings. The [integer computation](mixed.py) gives
$$
 \delta_k=(8L_k+10L_C-D_k)/10,\qquad
 \delta=\min_{0\le k\le10}\delta_k>0.00317871 .
$$
The program checks the separate budgets in the mixed recursion
match the individual prices used in the first comparison. In
particular, the difference between the separate totals at types
zero and $k$ is exactly $8(L_0-L_k)$.

### Pricing a class before and after designation

At the end of a primary $A$ block, let $g$ be the clean witness
size computed using only the original direct span $H_D$, and let
$h$ be the size after adding accepted designations. At $g>0$ one
has $1\le h\le g$. The [enumeration](cube.py) gives the mass $s_g$
per initial input with $\sum_gs_g=1-\rho$. For the ordinary
nine-type policy define
$$
 b_g=\min_{1\le h\le g}\delta_h\quad (g>0),\qquad b_0=\delta .
$$
In decreasing order of $b_g$, assign to class $g$ as many of
the first $t$ inputs $C$ as possible up to $(5/4)w s_g$.
Let $\psi_g\in[0,1]$ be the fraction filled of this class. The
[allocation calculation](combined.py) checks
$$
 \frac54 w\sum_gs_g\psi_g=t .
$$

For the ordinary policy one can use $M_0=(5/4)w\sum_g s_g\psi_g b_g$.
To use the actual final type, modify the charge at each terminal
of the reserved $A$ calculation. For each clean first answer,
subtract exactly
$$
     (L_0-L_k)+\tfrac54\psi_g\delta_k .
$$
Here $g$ is computed before designations and $k$ is computed after
them. The fraction is fixed for the original class. Once the $A$
reports are known, split every list of fixed $(g,k)$, slot and
history proportionally by $\psi_g$. Within each list the choice
uses no later $B$ status or absolute answer. The selected part
can therefore use the charge $D_k$, and the remainder still has
the original separate comparison available. Some of the remainder
will supply the extra $C$ allocations already charged at $\delta$.
The total reservation for $t$ is unchanged by any status
designations, since they do not alter the original $H_D$.

Apply the backward recursion of Section 2 with this terminal value
and call the new first-input price $F_A^*$. The open budget charged
the original $F_A$ and a separate $(1-\rho)L_0$, with the individual
witness improvements already accounted for inside $F_A$. The new
policy replaces exactly the former $F_A$ on $w$ inputs and includes
the mixed saving for the first $t$ inputs. The single mixed term is
$$
       M=\max\{M_0,\ w(F_A-F_A^*)\}.
$$
These are two complete policy choices. Select the higher lower
budget in advance. This comparison neither adds the two terms
nor assigns two mixed calls to any one item.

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

For the selective terminal operation, first apply this calculation
with its new final discrepancies withheld. Charge the extra
discrepancy information by [the actual conditional experiment](support/terminal.md)
before charging the new terminal status codes. The target for
the altered positions uses the unshifted residual bit.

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


In [arithmetic.py](arithmetic.py), multiplying and immediately
binning two likelihood tables gives exactly the grouped table
obtained by first reducing each atom by its common integer factor.
That factor cancels in the bin index, and both likelihood sums
include its multiplicity. The two endpoints of the positive
logarithm series propagate separately. For $1\le a/b\le2$
put $x=(a-b)/(a+b)$. Truncating
$2\sum_{j\ge0}x^{2j+1}/(2j+1)$ after 48 terms leaves a positive
remainder at most $2\cdot3^{-97}/[97(1-1/9)]<2^{-128}$.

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

The singleton error count table is computed in exact polynomial
arithmetic. For each block length $n$ and node size $m$, the digit
at position $j$ of a packed integer is the number of error-one
singleton calls of size $m$ summed over weight-$j$ words. The base
is $B_0=2^{N+\operatorname{bitlength}(N)+2}$. Every coefficient
is nonnegative and at most $N\binom nj<B_0$. A product by
$(1+B_0)^k$ sums over the unrestricted other $k$ positions.
At odd weights add the two child products. At even weights use
the remaining $n-1$ positions multiplied by $1+B_0$, and count the
current positive singleton by $B_0(1+B_0)^{n-1}$. The unrestricted
product and the sum of both child counts also obey the same bound,
so no digit carries. Selecting odd or even digits implements the
[ordinary child-count recurrence](support/adaptive-status.md).
The program checks the sum over all node sizes equals
$\lfloor j/2\rfloor\binom nj$ at every weight.

Let $K_E,K_O,K_P$ denote the respective net budgets of a
representative of each type under the assignments of Section 5.
The [source-to-rate computation](fourfold.py) gives the following
lower endpoints per original sample.

| Term | Lower endpoint |
|---|---:|
| $f_0V_0$ | 0.0061202266966250620735 |
| $f_1V_1$ | 0.0022303087290816893039 |
| $M$ | 0.0000676844854036370078 |
| $m_0K_E$ | 0.0046167236442327448533 |
| $m_1K_O$ | 0.0012615109953335258062 |
| $\lambda K_P$ | 0.0038070887081304682978 |

At the boundary between the individual profiles and the
representative calculation, round the two ordinary open budgets,
the minimum mixed credit and the assigned mixed total down to
22 decimals. Use the lower recorded endpoint of the additional
$V$ credit and the upper recorded endpoints of the eight
mask-10 alternatives, at 23 decimals. The printed intervals
enclose the corresponding rational choices. The
[record](fourfold.txt) sums the six resulting contributions before
taking the last lower endpoint. Therefore
$$
 C_{\rm SK}\ \ge\ f_0V_0+f_1V_1+M+m_0K_E+m_1K_O+\lambda K_P
 \ \ge\ \frac{181035432588071273428}{10^{22}}.
$$
This conclusion is an achievable lower bound. Equality with
the capacity has not been established.
