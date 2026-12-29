# Running the lower checks before reconciling the group errors

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Status protocol with two observation channels

Let $p$ be the prior of discrepancy one at the selected address.
For each split fix a first child of size $i$ and a second of size $n-i$
as specified by the local schedule.
Direct checks and compressed checks have the same interpretation as
in the [status proof](status-coding.md). For completeness, at the
root announce both local XORs, starting in state $U$. Stop at a
singleton. At an even node in either state Alice sends a compressed
bin for the first child's XOR. Bob decodes from his XOR and announces
that child's status. Both children use state $H$. At an odd node in
either state directly announce the first child's XORs, putting that
child in state $U$. By subtraction the parties know the second
child's XORs, and it inherits the parent's state.

For $\theta=0,1$ write $V_\theta$ for the absolute posterior sign
mean of $A$ given the observer, the class and the true error $\theta$.
Let $e_\theta=\mathbb E h_2((1-V_\theta)/2)$ and
$z_{\theta,l}=\mathbb E V_\theta^{2l}$. The observer is given
all true errors throughout the upper proof. Remove the compressed
bins for entropy accounting and charge their full lengths separately.
As in the status proof let $H_n^z$ omit the initial direct XOR
constraint and let $U_n^z$ include it, both conditional on the
subtree error parity $z$, and both net of later compression costs.
Use $H_1^z=e_z$ and $U_1^z=0$.

For the omitted-constraint state define $R_{n,l}^z$ to be the
conditional expectation of $\prod_{i\in B} z_{\Theta_i,l}$ on the
remaining set $B$ after removing the maximal proper subtrees whose
XORs are directly known. A direct constraint on the node is then a
constraint on $B$ up to a known constant. Given the individual
errors, the posterior sign mean of its XOR factors on $B$ by
independence. The entropy deficit of this XOR averaged over the
observations is
$$
 L_n^z=\frac1{\ln 2}\sum_{l\ge1}
 \frac{R_{n,l}^z}{2l(2l-1)} .
$$
Initially $R_{1,l}^z=z_{z,l}$. Both initial moments can contribute
because a fixed marked one can give information at error one.

Suppress $l$ in the recurrences. Write
$P_j=(1+(1-2q)^j)/2$, $Q_j=1-P_j$. For $i=\lfloor n/2\rfloor$,
$k=n-i$, put $r=Q_iQ_k/P_n$ and $t=P_iQ_k/Q_n$. The child laws
are independent given their statuses. An even split costs $h_2(r)$
in compressed bits, since the child statuses coincide and are odd
with probability $r$. The rules give
$$
\begin{aligned}
 H_n^0&=(1-r)(H_i^0+H_k^0)+r(H_i^1+H_k^1)-h_2(r),\\
 R_n^0&=(1-r)R_i^0 R_k^0+rR_i^1 R_k^1,\\
 U_n^0&=H_n^0-1+L_n^0,\\
 U_n^1&=t(U_i^0+U_k^1)+(1-t)(U_i^1+U_k^0).
\end{aligned}
$$
For $a=\max(1,\lfloor(n-b)/2\rfloor)$, $d'=n-a$ and
$u=P_a Q_{d'}/Q_n$, only the second child can contribute to the
remaining set at an odd omitted-constraint node. Hence
$$
 H_n^1=u(U_a^0+H_{d'}^1)+(1-u)(U_a^1+H_{d'}^0),
 \qquad R_n^1=u R_{d'}^1+(1-u)R_{d'}^0.
$$
A class contributes $(P_N U_N^0+Q_N U_N^1)/N$ per member, multiplied
by the probability of the class including its physical multiplicity.
Open classes contribute zero.
