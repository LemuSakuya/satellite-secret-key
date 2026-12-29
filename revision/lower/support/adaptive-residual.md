# Removing designated positions before charging the remaining public XOR

## 1. Data and fixed primary masks

Alice has independent fair bits $X_i$. Bob has $X_i\oplus D_i$
where the $D_i$ are iid, independent of the Alice bits and have
prior $p\in(0,1/2)$. Each auxiliary status procedure is required to
teach both parties both local values and make all discrepancies public.
Conditional on the errors, the observation for each individual
input is a symmetric binary-input experiment. Use channel $W$ on
error zero and the uninformative channel on error one. If the
actual error-one observation gives information, drop it in this
upper bound on direct costs. Keep the original observation when
computing the target entropy before direct disclosures.

The only subsequent benefits used here are the following. A clean
individual position can save $b_1$ on later calls if its value is
directly public. A group of $g$ clean positions with a directly known
XOR can save $g b_g$ using the observation of each one's peers,
where $b_g\ge0$. Use separate future queues by position in the
primary block. No benefit is assigned to a group containing any
error. These benefits are reductions in certified later fees on
the same underlying tests and final events.

At the root of size $m$ announce both local XORs directly.
At any node the two terminals already know both local XORs. At
an odd discrepancy split off the first $\lfloor m/2\rfloor$
positions by direct declarations of their two XORs. Continue on
both children with their known parities. At even discrepancy
peel the first position by an auxiliary status call at its
address in independent blocks. The second child's XORs follow by
subtraction. As usual a singleton stops. Retain the full path
and the earlier error and designation history in the address.
Only the choice of auxiliary call and the use of the resulting
public information will depend on the designations. The primary
split masks depend on the errors alone.

## 2. Transformation of the direct answer list

The primary mask vector is equivalent to the XOR on each member of
a disjoint partition of the positions, as shown in the
[partition proof](status-next.md). There
is one group for each directly begun block. Follow its right
child at every odd split. At an even step append the peeled position
and continue on the rest. At the final singleton append it as
well. A directly split left child starts a fresh group.

An auxiliary call can designate individual values that follow from
its own direct answers and the discrepancy pattern. Accept such a
designation only according to the policy at that address. For each
group subtract the designated values from its primary XOR. Retain
a single XOR on the remaining members and the full auxiliary direct
answers. Given the discrepancies this transformation is reversible,
since a designation is computed from independent public seeds, the
address and the discrepancies, and the designated individual
value is recoverable from the applicable auxiliary direct answers.
At least the unpeeled final singleton remains.

For the entropy chain rule first charge the modified group XORs.
Each surviving clean group of size $g$ costs $h_g-gb_g$ net, where
$h_g$ is the conditional entropy of the XOR of $g$ independent
clean inputs observed through $W$. A remaining error allows
a charge of one on the group. The conditional entropy is bounded
by the sum of the charges before credits, because at fixed errors
and seeds both the partition and designations are fixed and all
input bits are independent before direct disclosures.

Next charge auxiliary direct answers in **reverse chronological
order** of the outer calls. Within each auxiliary call use the
ordinary price proof and its internal ordering. In bounding one
outer call keep only the specified side observation and earlier
terms of this entropy chain rule. If the currently peeled position
was not designated, the modified group XOR includes it. The
auxiliary direct answers for all later peelings in this group have
already been charged. Their designated members can therefore be
added back. This gives a known XOR of the following positions.

1. The earlier peeled positions which were not designated.
2. The current position.
3. All later positions in the same original residual group,
   before removing any later designations.

This XOR uses no earlier auxiliary answers. Ignoring any other
constraints gives the extra observation described below.
When the current position is designated, we instead ignore
the modified XOR for its auxiliary price.

## 3. The information cost of making a designation

At a fixed outer peeling address write $T$ for the auxiliary direct
answers from many independent entries, and $M$ for the set of their
accepted designations. Write $\mathcal D$ for the complete current
stage discrepancy patterns, fixed public seeds and relevant prior
addresses. Thus $M$ is a function of $\mathcal D$. For each entry
let $O_i$ be the retained basic observation of its bit. Let $L_i$
be the extra observation obtained from the three-part XOR above,
including its peers' observations. It is permissible to coarsen
these peer observations. If any peer has an error, discard the
entire extra observation. Define $L_i$ by the same formula even
for a designated entry, where the XOR is only a random variable
in the proof and need not be recoverable.

The experiments of distinct entries come from distinct primary
blocks. At fixed discrepancy pattern their retained data factor
across entries before the auxiliary direct answers are imposed.
For the single entropy being bounded we may discard other
observations, including any finer versions of coarsened readings.
In particular
$$
 H(T\mid O,\mathcal D,L_{M^c})
 =
 H(T\mid O,\mathcal D,L_{\rm all})
 +\mathbb E_{\mathcal D}\sum_{i\in M}
       I(X_i;L_i\mid O_i,\mathcal D=d).
 \tag{1}
$$
The expectation here is over $d$. To prove (1), fix $d$ and write
the difference of entropies as $I(T;L_M\mid O,L_{M^c},d)$.
Conditional on $(O,d)$ the additional observations factor.
Given $T$ the designated bits are known exactly. At fixed inputs
and $d$ the additional observations use only independent
peer experiments. Thus conditioning on $T$ changes their
individual entropy to $H(L_i\mid O_i,X_i,d)$ and they remain
conditionally independent. This proves the identity.

At one address, conditional on prior histories, $M$ is chosen
using the selected discrepancies across that auxiliary call.
It uses no later individual errors in the primary block of a
selected input. To see the conditional product explicitly, before
each outer call condition on all earlier **discrepancy** reports.
Every completed earlier auxiliary call reported each of its
selected discrepancies. All its internal status flags and
designations are therefore determined by those reports and
the public seeds. Its aggregate discrepancy tests impose no
further constraints. The remaining restrictions on input errors
are parities inside each primary block, separated by the earlier
splits. Thus the primary blocks still factor, and within a current
remainder the errors have their original product law restricted
to its parity. This also proves that a current designation at
a given input depends on that input's future peer errors only
through the current discrepancy and prior address.

Consequently, per designation at discrepancy $z$, the expected
correction in (1) is $e_z-\widetilde e_z$, where $e_z$ is the
conditional entropy before and $\widetilde e_z$ after the additional
reading. Both use the same retained local observation, including
the deliberate omission of error-one observations at the upper
call. The first term on the right of (1) can be priced with
the enhanced channels for **all** entries, irrespective of their
designations. The enhanced channel includes the applicable peer
pattern label.

If the future upper budget without a designation is $A_z$ and
that with a designation is $B_z$, request the auxiliary credit
$$
                c_z=[A_z-B_z-(e_z-\widetilde e_z)]_+ .
 \tag{2}
$$
Use an upper endpoint for $e_z-\widetilde e_z$. Ignore a designation
when its requested credit vanishes. Otherwise the difference of
future budgets covers both the assigned credit and the correction
in (1). No decision uses the numerical value of an observation.

## 4. A charge with two singleton credits

Write $J(\rho,V_0,V_1;c_0,c_1)$ for an upper charge at prior
$\rho$ with enhanced channels $V_z$. Apply the [public-singleton
rule](public-status.md), now also to directly designated
error-one singletons. Clip each credit to the smaller of its
request, the entropy lower endpoint and the singleton upper cost
from the moment estimate. The resulting credit is nonnegative
and each original position can earn it at most once. Retain
earlier policies with smaller or zero credits too.

In the [auxiliary slope calculation](bernstein-status.md)
replace both singleton costs by their net costs. The affine
pattern sums use those costs only for direct singleton leaves.
Multi-input XOR entropies use unchanged moments. In the enhanced
singleton subcalls the error-one cost bound $e$ can be sharpened
by an amount $d$ derived from additional moments. With the new
error-one credit $c$ use $\max(0,e-d-c)$. This upper bounds
the net direct charge since $e-d$ was an upper bound on its
entropy. Neither the additional moments nor the Jensen bounds
use $c$. Omit the credit on composite parity inputs and where
the earlier option is retained. Single-position costs in the
pattern estimates remain nonnegative. Thus the weight-count
identities, polynomial tail bound and finite-depth induction
still apply.

## 5. Finite recursion

Set $P_j=(1+(1-2p)^j)/2$, $Q_j=1-P_j$ and
$\gamma_j=(1-p)^j/P_j$. Write $C(n,z,k)$ for the remaining
budget when the current list has size $n$, known discrepancy
parity $z$ and $k$ unmarked clean positions carried along the
right path. The index $k=-1$ means that the pending XOR of
this group has already been charged one bit. It still remains
in the equivalent record. Do not use it for any further
observation at that state.

For a singleton set $C(1,z,-1)=0$ and, for $k\ge0$,
$$
 C(1,0,k)=h_{k+1}-(k+1)b_{k+1},\qquad C(1,1,k)=1 .
$$
For an odd list of size $n>1$ use $i=\lfloor n/2\rfloor$,
$j=n-i$ and $t=Q_iP_j/Q_n$. The direct left child starts a
new residual group. The right child continues the current one.
Therefore
$$
 C(n,1,k)=t[C(i,1,0)+C(j,0,k)]
            +(1-t)[C(i,0,0)+C(j,1,k)] .
$$
Let $R_n$ be the subprobability law of the size of the
**original**, entirely clean right-path remainder in an odd
list of size $n$. Its missing mass corresponds to a remainder
with an error. Then
$$
 R_1=0,\qquad R_n=t\,\gamma_j\,\delta_j+(1-t)R_j .
$$
Indeed if the left child is odd, its right sibling is even.
For an even list, having a clean remainder requires that the
entire list is clean, because the first error in the list
would be peeled and belong to that remainder. This explains
the point mass of size $j$.

At an even list of size $n>1$ let $j=n-1$ and
$\rho=pQ_j/P_n$. The first position has discrepancy one with
probability $\rho$. For $k=-1$ let $E$ denote an uninformative
channel and put
$$
 C(n,0,-1)=(1-\rho)C(j,0,-1)+\rho C(j,1,-1)
                          +J(\rho,W,E;b_1,0).
$$
A directly designated clean input still earns its own subsequent
credit even if the rest of the group is contaminated.

For $k\ge0$ let $W_a$ be the observation of an XOR through $a$
independent clean channels. A coarsening of this channel may be
used. Form $V_0,V_1$ as mixtures with label visible.

* $V_0$ uses $W$ throughout. With probability $\gamma_j$ it
  also has a reading through $W_{k+j}$ of the same input. These
  observations are independent given the input. The suffix
  has even status, so the other positions in the original
  remaining group are all clean exactly on a clean suffix.
* $V_1$ has no own reading. With probability $R_j(a)$ it has
  a reading through $W_{k+a}$. Use no reading for the remaining
  probability. The suffix has odd status in this case.

The hypothetical XOR used here is the one restored before
deleting later designated entries. Thus these laws do not
depend on the later designation decisions, even though the
later policies can depend on a present designation. For the
continuation charges use
$$
 \begin{array}{c|cc}
 z & A_z\ \text{without designation}& B_z\ \text{with designation}\\ \hline
 0&C(j,0,k+1)&C(j,0,k)-b_1\\
 1&1+C(j,1,-1)&C(j,1,k).
 \end{array}
$$
A designated clean position does not join the pending group.
Its own subsequent payoff is credited immediately. An unmarked
error contaminates the pending group irreversibly, so charge
the one bit now and move to $-1$. A designated error is
removed instead, so the $k$ previously unmarked clean positions
remain in the pending group. Compute (2) from the costs in
this table and use
$$
 C(n,0,k)=(1-\rho)A_0+\rho A_1+J(\rho,V_0,V_1;c_0,c_1).
$$
Each recursion uses smaller lists. The resulting primary cost
per input in a block of size $m$ is
$$
                       \frac{P_m C(m,0,0)+Q_m C(m,1,0)}m .
$$
All values are upper budgets on disclosure less subsequent
credits. The conditional correction proof gives these bounds
by backward induction. The actual protocol processes the
positions forward, selecting subcalls by the current public
state. The budgets include the initial XOR, so no other
charge is added at the root.
