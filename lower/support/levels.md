# Switching the lower tests after the representative is known

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## 1. Inputs and matching

For a pair of original samples, compare local parity representatives.
The probability of equal local parities is $s=0.5648$. In a pair with
equal parities the first Alice bit is fair independently of its
discrepancy $D$ with Bob and of the two observer noise bits after
alignment. Writing $n$ for the first noise and $t$ for their sum, the
masses of $(D,n,t)$ in columns $n+2t$ are
$$
  \frac{1}{5648}
  \begin{pmatrix}3025&169&715&715\\256&256&256&256\end{pmatrix}.
$$
This follows from the raw joint discrepancy and observation masses
$(55,13)/100$ and $(16,16)/100$ in the two rows. Given different
parities, $D$ is fair. Use binary arithmetic and index the positions
from the low bit. A mask denotes a binary inner product.
A status call teaches both terminals both local answers and makes
the discrepancy public. It charges the conditional entropy of its
direct answers and the full lengths of its compressed bins.

The [two matching rules](frontier.md)
compare independent child groups using the two public local XORs of
their representatives. Mismatches open the representatives.
Equal discrepancies leave a common error and public offsets to
one fair representative. Given an initial prior $x$ define the
two doublings by
$$
 p_1=x,\quad c_1=1,\qquad h_j=p_j^2+(1-p_j)^2,\qquad
 (p_{2j},c_{2j})=(p_j^2/h_j,2c_j/h_j),\quad j=1,2.
$$
The costs count the original groups consumed including retries.
Use $(p,c)=(p_4,c_4)$ for $x=1-s$. This first application starts
with the local parity of each raw pair, before comparing its two
individual values. The failures supply $u=s/2-2(1-p)/c$ ordinary
equal-parity positions per original triple.

The completed groups of four announce row $H=15$ on their four
first bits. Pair them within the class of row discrepancy $e$.
On a mismatch of representatives return the one good member as
an open quartet. Set
$$
 P_0=\frac{1+(225/353)^4}{2},\quad P_1=1-P_0,\quad
 a_e=(1-p)P_e,\quad b=p/2 .
$$
A successful match in class $e$ occurs at frequency
$m_e=(a_e^2+b^2)/(4c(a_e+b))$ and has a representative error
$\Theta$ with prior $q_e=b^2/(a_e^2+b^2)$.

On the ordinary stream form quartets. Apply the two doublings
to their row-$H$ representatives with $x=P_1$ and denote the result
by $(r,d)$. All failed attempts return their quartets to the open
stream. Each completed group now contains four quartets with
representative $V$ and common error $E$ of prior $r$. The frequency
of completions and the two frequencies of open quartets are
$$
 \lambda=\frac{u}{4d},\qquad
 f_e=\frac{uP_e}{4}-4\lambda Q_e+\frac{a_e b}{2c(a_e+b)},\qquad
 (Q_0,Q_1)=(1-r,r).
$$
In particular $f_e+2m_e(1-q_e)+4\lambda Q_e=sP_e/8$.
A later change of lower tests leaves these categories unchanged.

On an open even quartet test row $A=3X$ and, on success, $B=5X$.
Use the [eight-input procedure](../fourfold.md#2-open-even-quartets)
on the first test. Keep the tested values. On two successes also
keep the residual word after a common private flip of probability
$28261/10^8$ with final one-way reconciliation. On an open odd
quartet directly disclose row 3 and test the first bit $C$ of
the half with agreeing parities. Denote the two budgets before
mixed calls by $V_0,V_1$, respectively. The [calculation](../residual.py)
and [private translation](status-private-tail.md) give
$V_0>0.3100735842554136$ and $V_1>0.1147650318388497$.

## 2. A conditional identity for a change of tests

Let $D'$ be all prior activation data, public schedules and upper
discrepancies at a stage. Let $R$ be the vector of representatives
being tested and $T$ all direct status answers at that stage.
Compressed bins are charged separately in full. At fixed $D'$,
$T$ is a function of $R$. Let $M=M(D')$ be a set of entries
whose values $R_M$ are determined by $(D',T)$. Let $O_i$ include
the readings and the ordinary public labels of the lower tree at
position $i$, including all final discrepancy events. Exclude
any direct and compressed status answers from the lower tree.

Suppose the observations have a product law given $(D',R)$
with the factor at $i$ depending on $R_i$ alone. Replace the
lower experiment on $M$ before making any of its tests, preserving
this factorization, and denote the new observations by $O'$.
Then
$$
 \begin{aligned}
 H(R\mid D',T,O')&=H(R_{M^c}\mid D',T,O_{M^c})
                  =H(R\mid D',T,O),\\
 H(R\mid D',O')-H(T\mid D',O')
    &=H(R\mid D',O)-H(T\mid D',O).
 \end{aligned}                                                    \tag{1}
$$
At fixed $D',T$ the known $R_M$ make the outputs on $M$
independent of the remaining representatives and observations.
That proves the first identity. The second follows by the chain
rule since $T$ is a function of $D',R$. In particular the two
individual entropies on the second line may change.

Thus the old experiment can be used in the estimate of the
representative entropy after the upper direct answers. In the
joint target put $R$ first and then condition the lower targets
on the actual $R$. For switched entries use the new conditional
budget. Keep a later peer reading at an unswitched entry only
when it uses other unswitched entries. The
[replacement argument](switched-representatives.md)
applies at accepted individual designations and at final residual
groups with a single member. Designated entries have been
subtracted from every surviving XOR. An unpeeled final member of
a singleton group is known from that group's XOR. The virtual
restoration of designated values used only in the upper estimate
remains legitimate by (1).

## 3. First-level matches and crossed comparisons

At the first level learn each successful match's representative
by the [joint procedure](whole.md). For a separate procedure use primary groups of
16 for $e=0$ and eight for $e=1$. At $\Theta=1$ keep the
representative alone. At $\Theta=0$, if the representative is
known as in Section 2, process the two quartets separately as
open inputs, paying the complete open charges. Any eligible
mixed savings are accounted for separately in the [supply calculation](../fourfold.md#6-guaranteed-supplies-and-final-allocation). At all other matches use the
original lower experiments as follows.

On an even pair form the word
$S=(3X_1,5X_1,3X_2,5X_2,R_i)$. On this word code mask 5.
If its discrepancy is zero continue with masks 1, 10 and 2,
stopping at the first discrepancy one. If mask 5 has discrepancy
one, directly disclose mask 15 on $S$ and finish with mask 3
or mask 8 according as that disclosure has discrepancy zero
or one. Retain all coded answers. If all four lower discrepancy
coordinates vanish, reconcile a privately translated residual
bit in each quartet. The
[crossed observation calculation](generation-crossed.md)
accounts for the direct row and all eight final leaves.

The [crossed charge](../peer_rows.py) uses the continuation fee
difference at each coded test as a credit for a directly known
value on either outcome. At mask 5 allow the
[four-input recursion](frontier.md)
with both observation types and both singleton credits.
Allow an additional credit for one clean peer as specified
in the [packet calculation](../fourfold.md#5-discussion-order-and-charging-across-levels). At mask
10 with no earlier lower coded row designated, the failure has
no further charge. Allow the eight-input recursion with the
error-one reading erased for pricing, the success singleton
credit and zero credit at larger groups. Use the least certified
price among these options and the usual status price separately
at each address. Each option discloses the same discrepancy
and teaches the same pair of answers.

On an odd pair directly compare rows 3 and 5 between the two
words. Their discrepancies give the relative locations of
the minority positions. Permute one word to align those
locations and code the XOR of the two first bits. Here the
row-$H$ answers are already public, so translation puts
both words in the even code for the observation calculation.
See the [odd experiment](../minority.py).

Let $\Gamma_e$ denote the conditional gross of the paired
lower targets given the true representative, including the
private residual reconciliation if present. Write $F_e$ for
the lower charge with no retained representative answer.
The effective fee at a known representative is
$\Gamma_e-2V_e$. In the [calculation](../substitute.py) use an
upper endpoint for $\Gamma_e$ and a lower endpoint for $V_e$.
The old joint gross included the representative, so evaluating
the separate conditional gross is needed for this subtraction.
Use $(F_e-\Gamma_e+2V_e)_+$ for the singleton credit.
On larger clean groups continue with the retained representative
XOR and its peer readings. Denote the resulting first-level
match budgets by $K_0,K_1$.

## 4. Regrouped ordinary quartets

For the second-level experiment use the common parity $V$ on a
completed group of four, pairing words 1 and 2, then 3 and 4.
On each even pair use the same crossed rows as in Section 3
with the [hidden parity observation](../parity_match.py). The direct
row-$H$ offset determines only the difference between the two
word parities. With $n_1,n_2,t_1,t_2$ the four-position noise
words, the sufficient test noise data are
$$
 (t_1,t_2,H(n_1+n_2)),\qquad
 (3n_1,5n_1,3n_2,5n_2,Hn_1).
$$
The final two reading coordinates are masked by the two
independent residual bits and are used again in the terminal
reconciliation calculation.

The odd case also uses two pairs. Put $Gx=(3x,5x)$ and let
$f=G(D_1+D_2)$, determined by publicly disclosing $G(X_1+X_2)$
and $G(Y_1+Y_2)$. Let $\pi_f$ add $f$ to the coordinate labels
$3,1,2,0$. The permutation is an involution satisfying
$G\pi_f x=Gx+fHx$. Test $L=X_{1,0}+(\pi_f X_2)_0$. The
discrepancy $J$ is one exactly when the two odd discrepancy
words have different weights. Their minority locations are
independent uniform, and
$$
     \Pr(f=i)=\tfrac14,\qquad
     \Pr(J=1\mid f)=2\alpha(1-\alpha),\qquad
     \alpha=\frac{1024^2}{4624^2+1024^2}.
$$
For the [observation](../relay.py) use
$$
 T=(t_1,t_2,H(n_1+n_2),G(n_1+n_2)),\quad
 u=Hn_1,\quad v=n_{1,0}+(\pi_f n_2)_0.
$$
All direct rows use the original coordinates. Permuting the
second word there would change the public comparison by $fV$.
The observer has $(T,V+u,L+v)$. Indeed the two parity rows,
two direct comparisons and $L$ have rank five. The remaining
three coordinates in a completion of that basis are independent
uniform masks. The conditional gross on $L$ is consequently
$H(T,u,v\mid f,J)-H(T,u\mid f,J)$ averaged over $f,J$.
The directed tables check the total weight for every $f,J$.
The parity channel is erased at $f=0$ and identical in spectrum
for all three nonzero $f$. The latter entropy is about $0.929$
per pair. The [relative label calculation](generation-relay.md)
gives the projection and both likelihood orientations.

For either parity let $U_e$ denote the observation of $V$
through one pair, $h_e$ the conditional entropy through both
pairs, $G_e$ the conditional lower gross per pair given $V$
and $L_e$ the lower fee using one other pair's reading.
Compute $B_e=2(G_e-L_e)$ using the gross lower budget.
Let $\delta$ be the minimum mixed saving in [Section 6 of the complete construction](../fourfold.md#6-guaranteed-supplies-and-final-allocation).
At either discrepancy, use four independent open continuations
if $V$ is recovered as in Section 2. In the four-input charge
on $V$, use singleton credits
$$
             b_0=4V_0-B_0,\qquad b_1=4(V_1+\delta)-B_1 .
$$
Here the same $B_e$ previously assigned is replaced in full.
For a larger surviving group, combine its peer XOR reading with
the other pair's reading of $V$, degrade to 16 bins and use twice
the positive decrease in the corresponding lower fee.
Let $F$ be the net charge from the [four-input calculation](../intersect.py) with the
two channels $U_e^{[2]}$. The total budget per completion is
$$
                   K_*=(1-r)(h_0+B_0)+r(h_1+B_1)-F .
$$
