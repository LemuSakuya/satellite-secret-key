# Reporting the last discrepancy on selected clean words

This note proves the extra terminal credit used by
[the mixed recursion](../mixed.py). Its use in the full rate is
specified in [Section 6](../fourfold.md#6-guaranteed-supplies-and-final-allocation).

## 1. Which words can change

An open even quartet has public total parity $H=15X$. Its two
status calls test $A=3X$ and, after success, $B=5X$. Conditional
on two successes the remaining possible discrepancy words are
$0000$ and $1111$. Let $D$ be the indicator of the latter and let
$R$ be Alice's first bit. Then Bob has $R\oplus D$. Conditional
on this branch, $R$ is fair and independent of $D$, and
$$
 p=\Pr(D=1)=\frac{32^8}{68^8+32^8}.
$$
The ordinary continuation uses the [private translation](status-private-tail.md)
of probability $28261/10^8$. Write $G$ for its net payoff per
eligible word, including reconciliation. An alternative retains
the unshifted bit $R$ and uses a binary status call on $R,R\oplus D$.
This call makes $D$ public. The implementation below pays for
the resulting information about earlier targets.

## 2. A bound on information about earlier targets

Fix the ideal experiment before transmitting any of these final
statuses. Let $F$ include the earlier discrepancy information,
random scheduling data and selected set $S$. The selection uses
only earlier statuses, positions and accepted designations. Let
$T$ include the earlier direct answers, $Z$ all physical readings
and $U$ the earlier retained targets. In particular, $F,T,U$
determine the rows $A,B$ for every selected position. Compressed
bins are accounted for separately at full length. Let $E_i$ be
the eight aligned physical readings at word $i$. Set $D_S=(D_i)_{i\in S}$.

For the entropy upper bound at a selected word retain only its
needed selection address $F_i$, readings $E_i$ and an extra reading
$W_i$ obtainable from $Z,T,F$ with independent degradation coins.
The local address includes the public total parity and the fixed
alignment offsets. Equivalently, normalize their signs first.
The variable $W_i$ includes the directly known row as well as
the observation on the other row. It consists of $A_i$ and a
reading of $B_i$ in type 1, or $B_i$ and a reading of $A_i$ in
types 2, 9 and 10.
The chain rule and conditional subadditivity give
$$
 I(U;D_S\mid Z,T,F)
 \le \mathbb E\!\sum_{i\in S}
 \left[H(D_i\mid E_i,W_i,F_i)-H(D_i\mid E_i,A_i,B_i,F_i)\right].
 \tag{1}
$$
Here the sum averages over the selected addresses, including
their event of selection. For the first term one drops all conditions
besides the displayed local data, in particular any additional
observed statuses of the other words. Whenever a local estimate
uses randomized coarsening, adjoin independent coins to the full
conditioning before dropping information.

For the subtracted term, conditional on $F,T,U$, every selected
word has one remaining fair coordinate and the independent
discrepancy with prior $p$. The previous comparisons depend on
the word through $H,A,B$ and their discrepancies. They are
unchanged by complementing the entire word, and cannot distinguish
the discrepancy words $0000,1111$. The selection cannot condition on
which of these two discrepancies actually occurred. The residual
experiments therefore factor conditionally over selected positions.
Adding all observer readings conditions the residual variables by
their local likelihoods. This proves the product expression for
the subtracted term in (1). By the same factorization the remaining
ordinary final payoffs are unchanged conditional on $U$.

When $D=0$ and the two rows are known, the aligned observations of
$R$ are eight independent binary symmetric readings of crossover
$13/68$. Write $h_0$ for the posterior entropy. When $D=1$ these
readings are fair. Let $J(W)$ be the [status charge](bernstein-status.md)
at prior $p$ with the corresponding clean observation of $R$,
using $W$ in addition to the physical data, and an erasure on
failure. First deduct (1) from the earlier target entropy. Then
append all selected $R_i$ conditional on the earlier targets and
the new discrepancies, and charge the status direct answers by
conditioning only on the retained local observations. The available
credit per selected word is therefore
$$
 c(W)=\Big[(1-p)h_0+p-G-J(W)
        -H(D\mid E,W,F_i)+H(D\mid E,A,B,F_i)\Big]_+ .
 \tag{2}
$$
Choose the ordinary continuation at any address for which the
bound inside brackets is nonpositive. The choices depend only
on the public address. In particular, no realization of $R$,
$D$ or the observer data is used in deciding which code to apply.

## 3. Which observations are used

In type 1, $A$ is already directly known. If a clean remaining
mixed group has $a$ positions of type $B$ and $b$ positions of
type $C$, the public XOR gives each $B$ an extra reading through
the other $a-1$ and $b$ clean channels. Use this credit only for
$a+b\le 5$. A clean direct singleton or individually accepted
clean designation gives its own $B$ exactly. With $A$ known and
$B$ exact, the first and second discrepancy entropies in (1)
agree.

In types 2, 9 and 10 apply (2) only to an individually available
clean $B$, with one, two or three aligned clean peer observations
of $A$ respectively. The number of peers is determined from the
earlier $A$ reports and known span before their $B$ statuses.
Conditional on the selected $A$ value, the pair offsets align
independent copies of the clean first-answer experiment. Its
observation includes the later $B$ label. A mixed block draws
its eight $B$ entries from disjoint copies of complete earlier
experiments, so a selected entry's mixed status cannot depend
on the $B$ statuses of those peers. Discard irrelevant labels
in the first term of (1) before averaging these peer laws.
Interchanging the middle two physical positions exchanges
$A$ and $B$ and preserves the two-success event. This reduces
all these cases to a known $A$ and a channel on $B$.
Every other type keeps the ordinary terminal rule.

The final status code splits its queues by full required history,
selection event, slot and group composition. Each entry of a
single code block comes from an independent copy of the complete
parent experiment. Different such queues may use overlapping
observations for their separate entropy upper bounds.

## 4. Exact local table

The [calculation](../tail.py) enumerates the four tie flags
$t$ and the syndrome of the four first-reading errors $n$ in
bit order $(15n,3n,5n,n_0)$. At fixed final discrepancy $D=z$
the integer weights are the products
$$
  \prod_{i=0}^3 L_{z,n_i+2t_i},\qquad
  L=\begin{pmatrix}3025&169&715&715\\256&256&256&256\end{pmatrix}.
$$
Fix $t,15n,3n$. In order $(5n,n_0)=(0,0),(1,0),(0,1),(1,1)$,
call the four weights $a_z,b_z,c_z,d_z$. For each orientation
$(u,v)$ of the extra observation use
$$
 x_z=a_z u+b_z v,\qquad y_z=c_z u+d_z v .
$$
Use $(x_0,y_0)$ as the likelihood pair for the clean final bit.
The table checks $x_1=y_1$, so the failure channel is erased.
The pair $(x_0+y_0,x_1+y_1)$ gives the posterior on $D$.
These weights already include the two hypotheses' relative
prior masses. For exact knowledge of the other row take $(1,0)$
and its reverse. If the unnormalized observation mass is $V$,
the program checks the combined mass is $(4624^4+1024^4)V$ and
the contribution of $D=1$ is exactly $p$ times that quantity.
The directed endpoint of (2) subtracts the upper endpoint of
the original payoff and the discrepancy debit.

## 5. Insertion in the mixed charge

For a clean residual group with $a$ eligible $B$ positions, reduce
the direct XOR charge by $a\,c(W)$ whenever Section 3 permits this
observation. Use no group credit on a contaminated residual.
An accepted direct clean $B$ instead earns only its singleton
credit. Remove it from the group before evaluating any remaining
terminal credit. If a pending XOR has already been charged one
bit due to contamination, a later clean $B$ can still earn
its singleton credit upon individual designation. It does not
earn a group credit there.

In the [adaptive cancellation recursion](pool-adaptive.md)
this changes the terminal value and the clean removal alternative.
The correction for the hypothetical restored XOR is left intact,
since the hypothetical observation is used only to price the earlier
auxiliary charge. The final observation in (1) must be actually
available. In particular it uses actual accepted designations and
the actual clean residual XOR. A selected clean $B$ with another
credit source still changes its last operation only once.
