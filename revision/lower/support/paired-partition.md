# Residual groups inside a hidden matched quartet

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Conditional channels

Call the upper representative $R$ here, to distinguish it from
the two tested values $A,B$ in the residual argument. Given
upper status zero, the other quartet in the same match supplies
an observation of $R$. Where applicable retain also the prescribed
observation from other matched pairs. These
observations are independent of the selected quartet given $R$
and the applicable flags. Write $(u,v)$ for their joint oriented
likelihoods. The availability flags use the earlier discrepancy
patterns and never the values of any observations.

For a specified final event, write $M_t(j)$ for the count table
of the tie vector $t$ and noise syndrome $j$ at $R=0$, with
rows as in the [matched calculation](matched-quartets.md).
For the two test likelihoods replace each entry by
$$
                  uM_t(j)+vM_{t\oplus 15}(j).
$$
Indeed the other hypothesis toggles all four ties. Use all
oriented observations, omitting the common factor for the fair
representative. For $A$ use rows $(15,3)$ on the two successful
events, retaining the event label. For $B$ use rows $(15,5,3)$
on the last success, so for fixed row-15 syndrome the four
masses in increasing index order have row $(3,5)$ syndromes
$00,01,10,11$. Failure of either test leaves the current bit
unobserved by translation, including with the extra data about $R$
and any successful earlier value.

## Coarsening and separation

Coarsen the first successful observation by the following rule.
For likelihood pair $(x,y)$ retain its more likely hypothesis,
breaking ties fairly, and
$$
                     \left\lfloor64\frac{|x-y|}{x+y}\right\rfloor .
$$
Within each bin sum the larger and smaller masses separately,
including multiplicities. This computes the conditional mean
reliability in the bin. Indeed reversing the first-bit hypothesis
and flipping the corresponding observed word interchanges the
likelihoods with equal multiplicity. Alternatively one can
independently randomize the two labels together with the bit,
keeping the randomization in the observation. The XOR reliability
law is unchanged by these known flips. Form the powers $W_j$ in
the residual partition by successively convolving with this
coarsened first channel and applying the same coarsening at
each step. Each is a function, with optional independent coins,
of the available observations. Discarding other details can only
increase direct entropy costs. The row-5 calls retain the
uncoarsened local table and use the coarsened XOR observation
from the other members of the applicable group.

For independence, retain the original two-level queue
separations. In forming an eight-input block,
use only one specified position of the upper primary block and
one side of the match. Thus all contributing matches have disjoint
sets of observations, including their additional evidence about $R$,
in each such queue. Given the upper discrepancy and availability
flags, the experiments before imposing the absolute disclosures
are independent in that queue. An observation obtained from an
upper direct XOR uses only the designated reading and the other
members' estimates in its upper block. It is included in the
lower experimental data, so the same separation persists when
the residual proof uses evidence from other first-row inputs.
The row-5 queues also separate positions of the eight-input
blocks. In bounding a single queue's direct answers we may
discard all earlier constraints beyond its stated observations.
The sum of such bounds is valid even where different queues
reuse observations. The other steps of the residual proof and
the preceding joint coding proof are unaltered.
