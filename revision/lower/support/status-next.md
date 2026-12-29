# A complete residual partition for the eight-input status discussion

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Inputs

On the even branch let $A,B$ denote Alice's row 3 and row 5 values,
respectively. Bob has corresponding values with discrepancies $D,F$.
Make the second test only on $D=0$. Write
$$
 E_0=\{0,3,12,15\},\quad E_1=\{5,6,9,10\},\quad
 E_{00}=\{0,15\},\quad E_{01}=\{3,12\}.
$$
With $M(L)=\sum_{d\in L}4624^{4-|d|}1024^{|d|}$ on these four-bit words,
define
$$
 q=\frac{M(E_1)}{M(E_0)+M(E_1)},\qquad r=\frac{M(E_{01})}{M(E_0)}.
$$
The inputs are independent fair Alice bits by independence of the
rows modulo row 15. Their discrepancies have first prior $q$ and
second prior $r$ conditional on first success. Each call gives both
values to both terminals and reports the discrepancy publicly.

Include the observer readings, the preliminary data and the
final event in $\{E_{00},E_{01},E_1\}$ in the observation.
On $D=0$ denote the observation of $A$ by $W$. The mixture retains
the label of the final event. On $D=1$ the observation of $A$ is
uninformative by translation by the actual discrepancy. The same
argument on $D=0,F=1$ shows $B$ is unobserved even with $A$ given.

Use the [joint charge convention](refined-status.md) with unchanged
targets and final events. Charge all bins at full lengths and the
direct answers at their joint entropy given the observations and
final events. For the chain rule, charge the primary first-row
direct answers first, then all auxiliary first-row direct answers,
then the second-row direct answers. These charges need not be
ordered chronologically.

## Disjoint primary groups

Take eight quartets on the even branch. Each party announces its XOR
of the eight first values. Use the following instructions whenever
both parties know the two local XORs, as in the [pooled rule](pooled-status.md).

* At a singleton, stop.
* At an odd discrepancy, split into a first half rounded down and
  its remainder. Directly announce both local XORs of the first half.
  The remaining XORs follow by subtraction. Recurse on both children.
* At an even discrepancy, take the first position to an auxiliary
  status call at the same address in independent blocks. The remaining
  local XORs follow by subtraction. Recurse only on the remainder.

An address specifies the ancestor path, its split choices and the
statuses used to reach this call. Call a position sent to an auxiliary
call a peeled position. The first errors and Alice's direct answers
specify Bob's direct answers.

Fix the complete vector $d$ of eight first discrepancies. The primary
direct masks form a laminar family containing the full set.
Subtracting the XORs of the maximal proper direct descendants from
each mask gives an equivalent disjoint partition $\mathcal G(d)$
of the eight positions. To see this, omit the initial XOR of a
subtree and retain the set remaining after removing maximal direct
subsets. A singleton leaves itself. At an even step add the first
position to the remainder of the child. At an odd step remove the
direct first half and retain the remainder in the second half.
Every remainder is thus nonempty with exactly one unpeeled position.
Inserting the initial XOR converts its remainder to a disjoint
direct group. The operation is reversible by taking unions.
Every $G\in\mathcal G(d)$ has exactly $|G|-1$ peeled members.

Before any absolute disclosures the individual experiments are
independent at this fixed error vector. Let $W_j$ be the observation
of the XOR of $j$ independent clean inputs through $W$, and let
$h_j$ be its conditional entropy. The primary direct charge in a
group of size $g$ is $h_g$ if every member is clean and one
otherwise. Charges add since the groups are disjoint.

## The actual auxiliary observations

For peeled position $i$ at address $a$, let $G$ be its group.
Set $g=|G|$ if all other positions in $G$ are clean, and $g=0$
otherwise. Denote by $\lambda_{a,z,g}$ the probability of reaching
this address with $D_i=z$ and this value of $g$. Write
$\lambda_a=\sum_{z,g}\lambda_{a,z,g}$ and
$p_a=\sum_g\lambda_{a,1,g}/\lambda_a$.

The observation channel for this call conditional on error $z$
is a mixture with weights proportional to $\lambda_{a,z,g}$.
Each component retains the label $g$, uses $W$ at $z=0$ and an
uninformative channel at $z=1$, and also uses an independent reading
of the selected input through $W_{g-1}$ if $g>0$. Here $g=1$ is
impossible for a peeled member.

Indeed the public XOR of $G$ converts the other members' readings
into a second observation. Before imposing this constraint their
bits are uniform independently of the current experiment.
Consequently their XOR is a fair pad whose observation has the
stated channel. This remains useful when the peeled position has
error one. The reliability of the additional reading is the product
of all peer reliabilities, retained with its actual distribution.

At one address the entries come from distinct primary blocks.
Condition only on the membership indicators of this queue in
the ideal experiment. Each indicator uses first discrepancies in
its own block. Thus the entries are independent with the required
prior and conditional channels. Future statuses within the block
can enter the entropy bound since the primary answers have already
been charged, but no auxiliary decoder requires these data.
Within the auxiliary procedure all decisions use the selected
discrepancies only. The [full price recursion](bernstein-status.md)
therefore applies. The direct charges of different addresses
can be summed by conditional subadditivity without independence
between the different queues.

## Paying for subsequent row-5 calls

Write $L$ for the ordinary row-5 price on $D=0$. Let $L_g$ be the
same price with an observation of $A$ through $W_{g-1}$, taking
$g=1$ to mean $A$ itself is public. In each case the row-5 prior
is $r$. The error-one channel remains uninformative.
Set $b_g=(L-L_g)_+$ and $b_0=0$.
On a clean group of size $g$, each member may use this extra
reading by retaining the group's public XOR. The conditional
entropy calculation allows credit $gb_g$ even though the readings
use each other's data. Use distinct row-5 queues for the different
primary positions, the credited policy and the membership conditions.

An auxiliary call can also make a clean individual $A_i$ public,
recognizable using its own discrepancy flags as in the
[public singleton rule](public-status.md). If $j$ of the $g$
members of a clean group receive this designation then the others
have a directly known XOR on the remaining $g-j$ positions.
They therefore have total credit
$$
 j b_1+(g-j)b_{g-j}
$$
including the designated members. In particular, in addition to
$g b_g$ we may allow each designation
$$
 c_g=\min_{1\le j\le g-1}
 \frac{j b_1+(g-j)b_{g-j}-g b_g}{j},\qquad g\ge2 .
$$
Only the $g-1$ peeled positions can receive a designation in an
auxiliary call. The final unpeeled position is excluded from $j$
even if the public XOR and the designated positions make it known.
The program checks $b_1\ge\cdots\ge b_8\ge0$, so each $c_g$ is
nonnegative. For a clean member of a group containing errors use
$c_0=b_1$ since the group received no initial credit.

Conditional on the address and on the peeled error being zero, the
designation event is independent of the remaining errors of this
primary block. The decision can use other inputs' errors from this
auxiliary queue, but there is no second entry from this primary
block there. The only first-error data outside this queue needed
to identify its membership are the address indicators. For each
participating entry, its own indicator is fixed by membership and
the others' indicators come from independent blocks. Hence use
the averaged credit
$$
 c_a=\frac{\sum_g\lambda_{a,0,g}c_g}{\sum_g\lambda_{a,0,g}}.
$$
Insert this at a directly identified clean singleton in the auxiliary
price and apply the clipping specified in the public singleton rule.
The individual gain need not equal this average in every block.

For the later row-5 bounds, condition on the first-error patterns
and designation decisions. The latter are functions of these
patterns and the fixed policies, without selection by absolute values.
Before imposing the absolute answers, experiments in different
primary blocks still factor. Retain only the specified individual
bit or the XOR of the remaining group and its observations.
Each row-5 queue uses at most one member per primary block.
Eligibility does not depend on the row-5 discrepancy of the member
or its peers. This verifies the row-5 channels above. The direct
charges of these queues may each drop the constraints of all the
other queues, exactly as in the [group argument](cue-status.md).
All protocols have finitely many addresses and fixed depths, so
the [finite-trial coding argument](coding.md) applies,
including incomplete tails, first decoding errors, and final
hashing. Truncating an incomplete queue can discard its credits
with bounded total loss at fixed depth.
