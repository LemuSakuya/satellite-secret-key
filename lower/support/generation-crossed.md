# Joint tests on the two members of an even match

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Paired symbols

Use the [same matching rule](matched-quartets.md). The case of
interest consists of two quartets with equal upper error $\Theta$
and with **even** lower row-15 discrepancy in each quartet. As
before, the parties learn both local representative values by a
status call, with the discrepancy $\Theta$ announced publicly.
Let $A$ denote Alice's representative after using the public
offsets. At $\Theta=1$ do nothing further. The posterior of $A$
on this branch is fair. Indeed on toggling $A$, translate each
Alice word by its actual discrepancy word, an allowed translation
since the discrepancies have even parity. The only informative
reading in each marked position is unchanged, as in the
[matching calculation](combined.md).

At $\Theta=0$ translate each Alice word $X_j$, for $j=1,2$, into
the even code using the public row-15 answers. Apply the same
translation to Bob's word. Write $D_j$ for the four-bit discrepancy
and $H=15$, the binary mask of the all-ones row. Then $X_j$ is
uniform on the even code, independently in the two quartets and
independently of $A,D_1,D_2$. The discrepancies are independent
with probabilities proportional to
$$
                m(d)=4624^{4-|d|}1024^{|d|}\quad(Hd=0).
$$
In this notation $wd$ denotes a binary inner product.
Write $M=\sum_{d:Hd=0}m(d)$. Define $U_j=3X_j$, $V_j=5X_j$.
The five coordinates of Alice's test word, ordered from the
least significant bit, are
$$
                   S=(U_1,V_1,U_2,V_2,A).
$$
Bob has the corresponding local word $S+J$. At $\Theta=0$,
$J$ has most significant bit zero and the other four bits before
that one are $(3D_1,5D_1,3D_2,5D_2)$. The small word $S$ is uniform
and independent of the discrepancies. For each quartet the four
values of $3D_j+2(5D_j)$ in ordinary integer notation have fibers
$$
       \{0,15\},\qquad \{5,10\},\qquad \{3,12\},\qquad \{6,9\}.
$$
The representative call uses mask 16 on $S$.

## The rule at upper success

Use the following masks on the five-bit words. Each coded test
is a [binary status call](bernstein-status.md), so the parties
learn both local values and the discrepancy is public. A direct
test simply discloses both local values.

1. Make a coded test on row 5, the XOR $U_1+U_2$.
2. At discrepancy zero in step 1 make a coded test on row 1.
   If it is clean, test row 10 by coding. If that is also clean,
   test row 2 by coding. After a discrepancy one in this chain
   stop the chain.
3. At discrepancy one in step 1 disclose row 15 directly. If its
   discrepancy is zero, use row 3 as the final coded test.
   Otherwise use row 8 as the final coded test.

The direct row 15 in step 3 acts on $S$, distinct from the
preliminary row on each four-bit word. Keep all coded Alice values
on every path. The final public discrepancy sets for $J$ at
$\Theta=0$ are exactly
$$
 \{0\},\ \{10\},\ \{2,8\},\ \{5,7,13,15\},\
 \{3,12\},\ \{6,9\},\ \{1,4\},\ \{11,14\}.
$$
At $J=0$ also retain one more bit in each quartet. The tested
bits determine $U_j,V_j$. Together with $H X_j$ they determine
$X_j$ up to complementation. Bob's discrepancy is then either
0 or 15. Correcting the readings by the known offsets gives
the residual binary observation problem of the
[private shift calculation](status-private-tail.md). Use an
independent flip of probability $28261/10^8$ before reconciling
this bit in each quartet. The residual bits are reconciled by
binning across repetitions. At other leaves no remaining raw
symbols enter the target.

## Reduction of the ordered observations

Continue to condition on $\Theta=0$. In quartet $j$, write
$n_j$ for the first reading error word and $t_j$ for the XOR of
the two error words after alignment with the true pair parities.
The observer knows the public offsets to $A$. After correcting
them, the first reading is $y_j=X_j+n_j$ and its XOR with the
second reading is $t_j+A\mathbf1$. Let $b$ be the most significant
bit of $t_1$. Define
$$
 \begin{aligned}
 T&=(t_1+b\mathbf1,t_2+b\mathbf1,Hn_1,Hn_2),\\
 N&=(3n_1,5n_1,3n_2,5n_2,b).
 \end{aligned}
$$
The first component of $T$ has a fixed zero at the most significant
bit, so $T$ has nine free bits. The observer can compute
$(T,S+N)$ directly. The remaining two observation bits can be
taken as the first bits of $y_1,y_2$. They are independent fair
bits even given $S,N,T,D_1,D_2$, since each is masked by a
uniform residual first bit of $X_j$. Thus they can be omitted
for the test-value calculation. They are included for the
additional residual bits at $J=0$.

On each final discrepancy event $L$ for $J$, the source $S$
is uniform independently of $N,T$. Thus $S+N$ is uniform
independently of the noise data. For the matrices $G$ of coded
rows, including 16, and $B$ of direct rows on this path, the
conditional entropy of $GS$ before the direct status answers is
$$
     H(T,BN,GN\mid L)-H(T,BN\mid L).
$$
Indeed $B S$ is public and $B(S+N)$ is observed. This accounts
for row 15 wherever it is direct. The original discrepancy
reports are included by conditioning on $L$.
At $L=\{0\}$ the joint entropy chain rule first conditions the
residual targets on the representative and all the other tested
values. Their two remaining channels then factor. Add twice the
net shifted payoff, already including their final bin costs.
The [directed calculation](../crossed.py) computes
these entropies by projecting the integer law of $(T,N)$.
Each local table comes from the ordered likelihoods
of $(t_j,Hn_j,3n_j,5n_j)$ on the indicated fiber. The joint
normalization for the product on the full event is $64 M^2$ in
the Walsh convention of that calculation. Every leaf mass and
the independence of all rows along each path are checked.

## Direct costs and compressed bins

When charging a coded row $w$, keep any specified set $P$ of
earlier successful answers known directly. At a final event $L$
the two likelihoods of $wS$ are the joint masses of
$$
                       (T,BN,PN,wN)
$$
with the last component set to zero and one, up to a known flip.
This follows by subtracting the observed projection of $S+N$.
Compute these masses separately in the two outcomes of the
current test, retaining the final event as a label. This gives
two channels $W_0,W_1$ for the [general cost rule](public-status.md).
In particular a lower discrepancy one need not erase the current
observation on paths with direct row 15. Both channels are evaluated.

At a direct node take the probability-weighted mean of child
costs with the same $P$. At a coded node let $p$ be its error
probability, $a,b$ the continuation costs for errors zero and
one with the same $P$, and $a'$ the cost after success with $w$
added to $P$. Add the net status charge with the previous
single-answer credit $[a-a']_+$ to $(1-p)a+pb$. The clipping and
the classification of known answers are as in the cited rule.
The row order and kept values do not depend on whether a credit
was applied.

In the entropy bound first condition on the complete discrepancy
events and the direct row of step 3, then charge the direct status
answers in ancestor order. This order in the entropy chain rule
is allowed even though the decision to announce row 15 follows
a coded test. Its decision uses discrepancies only. Compressed
bins are charged at full lengths. At a fixed address, membership
before absolute answers depends only on earlier discrepancies
and designation flags. Given the needed earlier flags and errors,
inputs at distinct matches retain the prescribed conditional laws.
Use separate queues for the publicly available sets of earlier rows.
A decision between two continuations uses availability only and
never selects by the actual values of retained rows or observations.
The [finite repetition and joint extraction argument](coding.md)
therefore applies. There are finitely many addresses. Opening
incomplete tails, then passing to the quota and bin limits, has
vanishing normalized cost.
