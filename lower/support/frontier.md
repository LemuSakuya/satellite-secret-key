# Four-quartet regrouping with two informative status channels

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## 3. Residual groups with both kinds of members

Here is the general calculation used by [soft.py](../soft.py).
Let $X_i$ be independent fair bits with independent discrepancies
of prior $p'$, and let $U_z$ be the symmetric observation given
discrepancy $z$. Keep both observations throughout the direct
cost calculation. Use groups of four. Announce both root XORs,
split at the midpoint by a direct first-child comparison at
odd status and peel the first position by an auxiliary binary
status call at even status. In either split the two local
right-child XORs follow by subtraction. A singleton terminates.

The primary direct masks span the XORs of a partition. To obtain
one group, start at a directly begun node, follow the right child
at an odd split, retain the first position and continue on the
rest at an even peeling, and retain the terminal singleton.
Each directly split left child starts another group. Induction
shows that the initial XOR plus all direct split answers recover
these group XORs and conversely. The partition before removals
uses only the discrepancies.

Write $\epsilon_0=(1,0),\epsilon_1=(0,1)$. A count vector
$k=(a,b)$ counts unmarked members of types zero and one on a
pending path. For any nonempty $k$ let $L_k$ be a reading of
the XOR of these members and let $h_k$ be its conditional entropy.
The reading is computed by multiplying posterior signs of
independent inputs. A coarsening to $m$ bins retains the maximum
likelihood sign and the index $\lfloor m|x-y|/(x+y)\rfloor$
for a likelihood pair $(x,y)$. Use 64 bins on $U_z$ and after
each XOR. The recursion removes one type-zero entry if available,
recurses and combines it with the resulting reading. Otherwise it
removes a type-one entry. Each such operation is a degradation,
so that upper estimates for direct entropy remain valid.

For a singleton the terminal cost is $T(\epsilon_z)=h_{\epsilon_z}-b_z$.
For a larger surviving group use
$$
          T(k)=h_k-\sum_{z:k_z>0} k_z b_z(k-\epsilon_z).
$$
For each member, its XOR with all the others is public, so their
readings provide an extra observation $L_{k-\epsilon_z}$ on that
member. Combine this observation with $W_0$ from the other even
pair or $W_1^{[3]}$ from the other odd members of its own
completion. The two signals are independent conditional on
the current representative. Coarsen this joint observation
to 16 bins and recompute the lower fee, writing it as $F_z(k-\epsilon_z)$.
Use $b_0(g)=2(F_0-F_0(g))_+$ and
$b_1(g)=2(F_b-F_1(g))_+$. These are valid future savings since
the same observable final events are used on each branch.
Different future queues may reuse the same evidence within
their separate upper bounds on conditional disclosure.

Set $P_j=(1+(1-2p')^j)/2$ and $Q_j=1-P_j$. Let $R(n,s)$ denote
the distribution of the original group on the rightmost path
of a list of $n$ members with discrepancy parity $s$. At $n=1$
it is concentrated on $\epsilon_s$. At odd status put
$i=\lfloor n/2\rfloor,j=n-i,t=Q_iP_j/Q_n$. Then
$$
          R(n,1)=t R(j,0)+(1-t)R(j,1).
$$
At even status put $j=n-1,\ \rho=p'Q_j/P_n$.
Draw $z$ with probability $\rho$ of one, draw $g$ from $R(j,z)$
and return $g+\epsilon_z$. These rules follow by fixing the
discrepancy of the first child. They refer to the group before
any future designation.

Let $C(n,s,k)$ be the remaining disclosure less future savings.
Set $C(1,s,k)=T(k+\epsilon_s)$. For odd status use
$$
 C(n,1,k)=t[C(i,1,0)+C(j,0,k)]
                +(1-t)[C(i,0,0)+C(j,1,k)].
$$
At even status the future costs for type $z$ with the current
member retained and removed respectively are
$$
 A_z=C(j,z,k+\epsilon_z),\quad B_z=C(j,z,k)-b_z .
$$
To price the auxiliary comparison, draw $g$ from $R(j,z)$.
Along with the own reading $O$ on $X$, use the additional
observation $(X+Y,L_{k+g})$, where $Y$ is the peers' XOR.
Use the 128-bin coarsening of the combined reading in the price,
keeping the peer count label. Denote the resulting mixture by
$V_z$. For a designated member pay a correction $u_z$ using
$$
 I(X;X+Y,L_{k+g}\mid O)=H(X+Y\mid O,L_{k+g})-H(Y\mid L_{k+g}).
$$
Average this over $g$. For the first entropy use the upper
endpoint after degrading the XOR channel to 128 bins. For the
second use the lower endpoint for $h_{k+g}$. This bounds the
correction before coarsening the combined reading.

To justify the correction, subtract each accepted directly known
member from its group's XOR. Together with the auxiliary direct
answers these modified XORs recover the original list. Charge
the modified XORs first and the auxiliary direct answers in
reverse order of the primary peelings. At a current unmarked
member all later removals on its path can be added back, giving
the original suffix used above. At a designated member this
reading need only exist in the calculation. The direct auxiliary
answers determine the designated bit. Given this bit and its
own reading, the peers' noises are independent of the direct
answers. Thus the conditional mutual information between those
answers and the hypothetical readings equals the sum of the
displayed corrections for the designated entries of that queue.
The independence follows by taking distinct primary blocks for
its entries. The choice at a fixed address uses no later peer
errors after conditioning on the current discrepancy. This is
the [cancellation identity](adaptive-residual.md)
without the erasure assumption.

Write $\mathcal J$ for the [two-credit price](../pricing.py).
Accept a designation only when its credit is positive. The
backward recursion is
$$
 \begin{aligned}
 c_z&=(A_z-B_z-u_z)_+,\\
 C(n,0,k)&=(1-\rho)A_0+\rho A_1+\mathcal J(\rho,V_0,V_1;c_0,c_1),\\
 J&=\tfrac14\{P_4 C(4,0,0)+Q_4 C(4,1,0)\}.
 \end{aligned}
$$
At a positive credit, changing the continuation covers both the
correction and the credited saving. Otherwise the position stays
in the pending group. This proves the recursion by induction on
$n$. The mandatory splits and the actual decoding run forward.
