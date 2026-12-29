# Adaptive cancellation with two types of status input

## 1. Experiments at a primary block

Fix one of the eleven actual observation classes for $B$ and take its
eight entries from separate earlier primary blocks. As in the
[queue audit](proof-audit-whole.md), split all queues by the relevant
addresses and block positions. Do the same for the ten entries of
type $C$. In particular an entry taken from the four-member procedure
uses a separate queue for each position among the four. Given the
earlier reports, the tested bits are independent and fair, and the
independent discrepancies have probabilities
$$
       p_B=\frac{684204032}{7676738689},\qquad
       p_C=\frac{4096}{87617}.
$$
Each observation uses the relevant physical readings, earlier
retained answers and its own final status. A clean $B$ observation
is coarsened to 128 reliability bins at the start. A clean $C$
observation is kept unchanged. On error the charging channel
is erased. Let $W_{j,z}$ be these channels for type $j$ and
error $z$. All degradations in this note apply to entropy estimates
and never affect the actual observer or the target entropy.

A vector $t=(i,j)$ specifies the counts of the two types. Put
$$
 P_s(t)=\frac{1+(-1)^s(1-2p_B)^i(1-2p_C)^j}{2}.
$$
The root starts with both local XORs announced and flag $d=1$.
At each nonsingleton the table indexed by $(t,d,s)$, where $s$
is the known total error parity, specifies ordered children with
counts $a,b$, $a+b=t$. Their possible parities are $z,s\oplus z$
with probabilities
$$
                 w_z=\frac{P_z(a)P_{s\oplus z}(b)}{P_s(t)}.
$$
Choose the first $a_i$ available positions of each type. A
direct split announces both XORs of the first child and uses
flags $1,d$ on the children. A hidden split sends the first
child, necessarily a singleton, to an auxiliary status procedure
over independent blocks and gives the second child flag zero.
At every split the second child's XORs follow by subtraction.
The primary masks depend only on the discrepancies. The
auxiliary procedure can use either kind of directly designated
singleton. A designation is accepted only when its net credit
is positive. The choice of procedure at each address is made
before any future discrepancy in that entry is learned.

## 2. The restored peer observation

For a vector $g$ of clean peer counts let $Y_g$ be the reading of
their XOR. Take all $C$ members first, then $B$ members, coarsening
after every binary XOR to 64 reliability bins. At a singleton use
its starting observation. Write $h_g$ for the entropy in bits of
the fair peer XOR given $Y_g$. No empty vector occurs in this
definition.

Let $R(t,d,s)$ be the distribution of the original residual group
at the rightmost leaf. A symbol $\bot$ denotes a group containing
at least one error. The other symbols are the vectors of counts
in an all-clean group. At a singleton the distribution is the
point mass at $t$ if $s=0$, and at $\bot$ otherwise. At a direct
split take $\sum_z w_z R(b,d,s\oplus z)$. At a hidden split take
$w_0$ times $R(b,0,s)$ shifted by $a$, plus $w_1$ times the point
mass at $\bot$. A shift always leaves $\bot$ unchanged. These
rules follow by partitioning the directly announced masks into
disjoint groups, each obtained by following a rightmost path.
Use this distribution before any later removals, including
when later auxiliary choices depend on a current designation.

Let $k$ be the counts of earlier clean positions along the same
path still awaiting the final XOR. For an auxiliary singleton of
type $j$ and error $z$, draw $g$ from $R(b,0,s\oplus z)$ and
add $k$ to it. On result $\bot$ retain just $W_{j,z}$ and use
zero correction. Otherwise let $X$ be the current bit, $O$ its
own reading and $P$ the clean peers' XOR. The additional reading
is $(X\oplus P,Y_g)$, with $P,Y_g$ independent of $(X,O)$
at the fixed labels. For the auxiliary price coarsen the resulting
combined experiment to 128 bins. Retain the label of the mixture.
Call the resulting channel $V_z$.

The debit for a designated bit uses the fuller observation before
the last coarsening. It is
$$
 \begin{aligned}
 I(X;X\oplus P,Y_g\mid O)
  &=H(X\oplus P\mid O,Y_g)-H(P\mid Y_g).
 \end{aligned}                                                      \tag{1}
$$
On error the first entropy equals one. Otherwise upper bound
it with the entropy after coarsening the XOR of the two readings
to 128 bins. Subtract a lower endpoint for $h_g$. Let $u_z$
be the resulting upper debit averaged over the peer distribution
including its missing mass. Subtracting the entropy of a
coarsened joint reading directly from the own entropy might
underestimate the required debit. Equation (1) avoids that issue.

To verify why this is sufficient, fix all discrepancy reports and
public seeds. The direct answer list is equivalent to the residual
group XORs after subtracting the accepted designations, together
with the auxiliary direct answers. A designated member is recovered
from its auxiliary direct answers alone. Charge the modified XORs
first and the auxiliary direct answers in reverse primary order.
For a current unmarked member, add back the already charged later
designations on its path. This provides the XOR with exactly
the peers described above. For a marked member the current bit
is missing from the restored XOR. In bounding this auxiliary
charge one can supply the hypothetical additional observation on
every marked member and add back the sum of (1) over those members.
Indeed the increase in conditioning information about the direct
answers is the information about the marked bits, since those bits
are determined by the answers and their separate peer noises are
independent of the answers given the bits. Within an auxiliary
queue distinct entries use disjoint primary blocks. A designation
given the current discrepancy uses no later peer error, so its
average correction is bounded by $u_z$. The final coarsening only
increases the direct charge estimated with all observations present.
This argument changes the entropy chain order and leaves the
actual decoder's chronological order unchanged.

## 3. Recursion

Write $F(t,d,s,k)$ for the remaining charge, with $k=\bot$
when a contaminated pending XOR has already cost one bit.
Let $R(g)$ be the total eligible [terminal credit](terminal.md)
on a clean residual group, and let $r_j$ be the credit on a
directly designated clean singleton of type $j$. These values
can be zero. For a singleton take zero at $k=\bot$. For other
$k$, take $h_{k+t}-R(k+t)$ on success and one on error.
Use upper endpoints for all positive entropy charges. At a direct split take
$$
      \sum_z w_z\left[F(a,1,z,0)+F(b,d,s\oplus z,k)\right].
$$
The zero in the first summand denotes the zero count vector.
At a hidden split with $k=\bot$ take
$$
      J(w_1,W_{j,0},W_{j,1};r_j,0)
         +\sum_z w_z F(b,0,s\oplus z,\bot),
$$
where $J$ is the [two-credit price](adaptive-residual.md).
The old group charge is unchanged. An individual designation can
still use its terminal credit. At every other hidden split put
$$
 \begin{array}{c|cc}
 z & A_z\text{ if retained} & B_z\text{ if removed}\\ \hline
 0&F(b,0,s,k+a)&F(b,0,s,k)-r_j\\
 1&1+F(b,0,s\oplus1,\bot)&F(b,0,s\oplus1,k).
 \end{array}
$$
Take $c_z=[A_z-B_z-u_z]_+$ and charge
$$
                 \sum_z w_z A_z+J(w_1,V_0,V_1;c_0,c_1).
$$
The change from retaining to removing the bit pays for the
correction and every accepted credit. Clipping a credit or
discarding a designation is allowed. Backward induction proves
the bound at each state because the right children are smaller
and the mandatory primary masks do not depend on cancellations.

The total charge at original observation class $h$ is
$M_h=\sum_s P_s(t) F(t,1,s,0)$ at $t=(8,10)$.
Let $L_h,L_C$ be the individual pre-mixing prices on the original
observations. Then $(8L_h+10L_C-M_h)/10$ can be assigned as a
saving per $C$. The main proof uses $D_h$ for the group charge
$M_h$ in this note.
