# Two sets of four pairs matched by the parity of their first symbols

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Initial groups and matching

Form pairs of original samples. Alice and Bob's local parities differ
with probability $4352/10000$. Call this discrepancy the upper error.
Use the [binary merge rule](combined.md) twice, first from size
one to two and then to four. Each merge discloses both local XORs
of child representatives and succeeds when the two child errors are
equal. On failure open the representatives and keep all zero-error
pairs as ordinary positions. Repeat on fresh samples. Write
$$
 p_j=\frac{4352^j}{4352^j+5648^j},\qquad c_1=1,\qquad
 c_{2j}=\frac{2c_j}{(1-p_j)^2+p_j^2}.
$$
A completed group of four pairs, called a quartet, costs $c_4$ raw
pairs on average and has common upper error $\Theta$ of prior
$p=p_4$. It has a fair representative $A$ independent of $\Theta$
and public offsets from $A$ to the four Alice parities. Bob's
representative is $A+\Theta$. These statements follow by induction,
since the XOR of two independent fair representatives is independent
of either one and of both errors. All sums of bits are modulo two.

On the four first input symbols $X,Y$, publicly disclose the two
row-15 answers, using bit masks as in the four-position procedure.
Let $e$ be the discrepancy of this row. Write $P_0=P$ and
$P_1=1-P$ for the probabilities there. On $\Theta=0$ the row
discrepancy has distribution $P_e$. On $\Theta=1$ the four first
discrepancies are independent fair bits, so either outcome has
probability $1/2$. Consequently
$$
 a_e=\Pr(\Theta=0,e)=(1-p)P_e,\qquad b_e=\Pr(\Theta=1,e)=p/2 .
$$
The first symbols are fair and independent of the discrepancies,
offsets and representatives. The absolute first answers specify
a translate of the even code and give no further information about
$\Theta$ or $A$.

Match consecutive quartets with the same $e$, separately within
each of the two queues. Disclose both XORs of their representatives.

* If their upper errors differ, reveal the representatives directly.
  Use the good quartet in the ordinary procedure starting after
  its first row. Discard the other one.
* If the upper errors agree, the two representatives have a public
  difference and can be aligned. Call this a successful match.
  Run a [coded status call](bernstein-status.md) on one representative
  per match with error $\Theta$, separately for each $e$.
  On $\Theta=1$ stop. In particular **no additional row is disclosed
  within either quartet on this branch**. On $\Theta=0$ run the
  continuation for parity $e$ on both quartets. Use the same rows,
  discrepancy reports and terminal targets whether or not the
  representative becomes publicly known during the status call.

The frequency of successful matches of type $e$ per completed quartet,
and their upper error prior, are
$$
 \lambda_e=\frac{a_e^2+b_e^2}{2(a_e+b_e)},\qquad
 q_e=\frac{b_e^2}{a_e^2+b_e^2}.
$$
Indeed at fixed queue labels the upper errors are independent,
and each pair consumes two members of that queue. The upper bit of a
match remains fair at these priors. The coded call gives both parties
the two local values, hence also the public upper error. Before
learning it, all checks use only available local values and public
assignments.

## Observations of the representative

The target includes the Alice representative of each successful match,
even if a direct disclosure will later exhaust its entropy. Condition
on the initial answers, all final discrepancy events, and the
observer readings, before subtracting the direct status disclosures
and compressed lengths. First account for the entropy of this
representative, then condition on it to count the two lower targets.
The latter step aligns all parities and gives the same gross lower
entropy, including the final reconciliation cost, as two ordinary
continuations. The charges for their direct messages still have to
allow for a possibly unknown representative.

At $\Theta=0$ the final discrepancy sets $D$ in a single quartet,
with the direct check matrix $H$ written as a list of masks, are
$$
\begin{array}{c|c|l}
 e&H&D\\ \hline
 0&(15)&\{0,15\},\ \{3,12\},\ \{5,6,9,10\}\\
 1&(3,12)&\{4,8\},\ \{7,11\}.
\end{array}
$$
For $e=1$ the pair with even discrepancy is moved to the first two
positions. The two orders are equally likely and observationally
equivalent after this public permutation. This accounts for a factor
two in the mass check. The odd pair is retained in the observation
calculation although it contributes no lower target.

At $\Theta=0$ align the second readings by the public offsets.
In the hypothesis $A=0$ denote the aligned first reading by $y=X+n$
and the XOR of the two readings by $t$. Translate the word and
readings by the publicly specified coset representative, so $HX=0$.
Use the integer array
$$
 W_D(t,j)=\sum_{d\in D}\sum_{n:Hn=j}
             \prod_{i=1}^4 B_{d_i}(n_i,t_i),
\qquad
 B=\begin{pmatrix}3025&169&715&715\\256&256&256&256\end{pmatrix}
$$
in the column order $(0,0),(1,0),(0,1),(1,1)$.
The word $y$ is uniform in its coset conditional on $(t,Hn)$,
and $Hy=Hn$. Under $A=1$ all tie bits are toggled. Thus the
oriented likelihoods of the two hypotheses at a final event are
$(W_D(t,j),W_D(t+15,j))$ with bitwise XOR of the masks. The sums
over each array equal the discrepancy masses, so use the disjoint
union over the visible final events without normalizing each
separately.

At $\Theta=1$ only the initial row 15 has been disclosed on the
first symbols. Given a first discrepancy $d_i$, one of the two
readings is informative with crossover $13/68$, the other is fair.
The informative one is the first when $d_i=0$, the second otherwise.
The tie pattern is uniform. Under $A=0$ the aligned first word
is $X+(t\odot d)+V$ with $\odot$ coordinatewise multiplication and
$V$ iid noise of crossover $13/68$, as in the split calculation.
The first discrepancy word $d$ is uniform on parity $e$.
Consequently the analogous array is
$$
 U_e(t,j)=\sum_{d:\operatorname{par}(d)=e}
 \sum_{n:\operatorname{par}(n+t\odot d)=j}
                 55^{4-|n|}13^{|n|}.
$$
The same tie toggle gives the second likelihood.

At each fixed status and representative the quartets are independent
after their offsets are aligned. Hence for observations with likelihood
pairs $(x,y)$ and $(u,v)$ use $(xu,yv)$ on the match. Denote the
resulting representative channels by $W_0,W_1$ for the two statuses
within the current queue. The computation retains both orientations
until the posterior magnitudes are calculated.
