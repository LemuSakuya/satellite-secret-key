# Compressing a check while announcing only its error status

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## What the parties learn about a subset of representatives

Fix an upper block of $N$ completed groups. Alice's representatives
$A_i$ are independent fair bits, and Bob has $B_i=A_i\oplus\Theta_i$.
The group errors $\Theta_i$ are iid with probability $p=p_m$ of
one and independent of Alice. For a subset of size $n$ call the XOR
of its errors the **status** $z$. Write $A(S),B(S)$ for the local
XORs of the representatives on $S$.

At every node the parties know both local XOR values and the status.
There are two accounting states:

* In state $U$ both local XORs were announced directly or follow from
  directly announced values.
* In state $H$ the local XORs are known to the parties but are omitted
  from the list of directly announced values in this subtree. They
  may have been obtained by compressed communication or subtraction.
  The compressed public messages are charged separately by their
  lengths. No assumption of secrecy of an individual check is made.

Start by directly announcing the two XORs on the full block, in state
$U$. At size one the status gives the individual error, and both
parties know Alice's representative. Stop without another message.
Otherwise use these rules.

1. At **even** status in either state, bisect into sizes
   $i=\lfloor n/2\rfloor$, $k=n-i$. Alice sends a compressed bin
   describing the first child's XOR to Bob. Bob decodes using his
   own XOR and announces the first child's status. Both children
   have that status. Their local XORs are now known on both sides.
   Continue on both children in state $H$. For a state $U$ parent
   the one initial public XOR constraint is still charged below.
2. At **odd** status in state $U$, use the same bisection and announce
   the first child's two local XORs directly. The other child's values
   follow from the parent. Continue in state $U$ on each child.
3. At **odd** status in state $H$, take
   $i=\max(1,\lfloor(n-(m-9))/2\rfloor)$ and $k=n-i$. Announce
   the first child's two XORs and continue in state $U$ on that
   child. Both parties infer the second child's values from their
   previously known parent values. Use state $H$ on the second child.

Splits, sizes and future decisions depend only on earlier statuses,
not on Alice's absolute parities. In the ideal experiment the public
statuses eventually give every $\Theta_i$. Each party then knows all
$A_i$. The additional key will be extracted from the full vector of
Alice's representatives. The direct Alice checks and all statuses
also specify every directly announced Bob check.

## Charging the compressed communication

Put
$$
 P_n=\Pr(z=0)=\tfrac12[1+(1-2p)^n],\qquad Q_n=1-P_n .
$$
At an even node the probability of both children being odd is
$r=Q_iQ_k/P_n$. Conditional on the parent status, earlier statuses
outside this subtree impose no further restriction. This follows by
independence on disjoint sets, since each known ancestor status is
the sum of the already known statuses on its children. Alice's
first-child XOR and Bob's differ by a bit with this law.

Across independent repetitions of the finite experiment, use
Slepian–Wolf coding for every potential compressed check, in
parent-first order. Place a public default at inactive occurrences
and condition on the already known active mask. One can condition
only on the relevant statuses and Bob's own XOR at this address.
Since Alice's representative vector is uniform independently of
the errors, the XOR error has its stated law even given Bob's XOR.
The required rate is at most the probability of this node being
active and even times $h_2(r)$, plus arbitrarily small slack.
There are finitely many addresses in one fixed experiment. In the
ideal experiment earlier answers are true. A union bound over
the first decoding failure couples this to the actual experiment
with vanishing error.

For the upper secrecy proof omit all compressed bins first, leaving
the true statuses and directly announced checks. These data and the
subsequent lower actions in the ideal experiment are defined without
using the bin values. For the omitted bins it suffices to subtract
the **sum of their lengths** before hashing. For example, on an iid
conditional typical set a target atom given the observer has mass
at most $2^{-\ell(H-\epsilon)}$ for $\ell$ repetitions. Intersecting
with the fibers of a deterministic public string of length $b$ gives
a sum of conditional maximum joint masses bounded by
$2^b2^{-\ell(H-\epsilon)}$ after averaging over the observer. The
conditional collision bound for universal hashing yields secrecy
at any rate below $H-b/\ell$ as the slack vanishes. The earlier
bin decoders can be fixed by averaging first. This charges even
a bin that later becomes partly inferable from direct checks.

## Accounting for the directly announced checks

In (1) of the marked proof take $R_b$ to be the
whole representative vector of upper block $b$. Give the observer
the full true error flags as before. The path of the present tree
is fixed once these flags are given. Before direct XOR constraints
are imposed, the single-representative observation channels in this
entropy calculation are independent after averaging the assigned
states in their distinct lower blocks. All the conditioning on
other upper blocks, lower affine paths and projection inputs is the
same as in that proof. For $\Theta_i=0$ the upgraded observation has
conditional entropy $e$ and posterior moments $z_l$ from that note.
For $\Theta_i=1$ the representative is unobserved and has entropy one.

For a set $S$ of $d$ indices with all errors zero, the conditional
entropy of its XOR given the individual observations is $1-L_d$,
where
$$
 L_d=\frac1{\ln 2}\sum_{l\ge1}\frac{z_l^d}{2l(2l-1)},\qquad L_0=1 .
$$
Indeed the posterior sign mean of the XOR is the product of the
individual posterior sign means. If $S$ contains any error one,
the XOR is completely unobserved and its entropy is one. Both
statements average over the observations conditional on the given
error pattern.

Let $H_n^z,U_n^z$ be the conditional entropy of the entire Alice
vector on a subtree of size $n$ given the observer and the direct
checks there, minus all later compression costs inside the subtree,
conditional on its status $z$. For $H$ omit the initial public
constraint on that node. This is a conditional accounting quantity
before any outside parity constraint is imposed. In all cases keep
the status and actual error flags in the observer's conditioning.
The initial values are
$$
 H_1^0=e,\qquad H_1^1=1,\qquad U_1^0=U_1^1=0.
$$

At an $H$ node let the **remaining set** consist of the coordinates
outside all strict descendant subsets whose XORs are directly
announced. Write
$$
 R_n^z(x)=\sum_{d=0}^n x^d
   \Pr(\text{remaining set has size }d
       \text{ and all its errors are zero}\mid z).
$$
The initialization is $R_1^0(x)=x,\ R_1^1(x)=0$. These polynomials
are subprobability generating functions. A node's own XOR after
accounting for descendant announcements differs from the XOR of its
remaining set by a known bit. To see this, take the maximal directly
announced strict descendant subsets. They are disjoint and each of
their XORs is known. No direct check strictly below the node touches
the remaining set. Since the check choices are functions of the
errors alone, conditioning on these other direct checks leaves the
remaining representatives with their separate observation channels.
Thus the extra cost of the node's own XOR is
$$
 1-\sum_d [x^d]R_n^z(x)\,L_d . \tag{1}
$$
This identity does not give credit for an XOR already charged to a
compressed bin. Those bins were removed for the entropy calculation,
with their full lengths subtracted independently.

At an even node of size $n>1$ take $i=\lfloor n/2\rfloor$, $k=n-i$
and $r=Q_iQ_k/P_n$. The two possible outcomes of the compressed step
give
$$
 \begin{aligned}
 H_n^0&=(1-r)(H_i^0+H_k^0)+r(H_i^1+H_k^1)-h_2(r),\\
 R_n^0&=(1-r)R_i^0 R_k^0+r R_i^1 R_k^1,\\
 U_n^0&=H_n^0-1+\sum_d [x^d]R_n^0(x)\,L_d .
 \end{aligned} \tag{2}
$$
The product comes from the union of the remaining sets of the two
independent children given their statuses. The last line applies
(1) because the direct and omitted initial XOR versions of the even
node use the very same later policy.

At an odd node in state $U$ take the same $i,k$ and let
$t=P_iQ_k/Q_n$ be the probability the first child is even. Both child
XORs are directly known or determined, and
$$
 U_n^1=t(U_i^0+U_k^1)+(1-t)(U_i^1+U_k^0). \tag{3}
$$
For odd state $H$ use the asymmetric size in rule 3 and recompute
$k=n-i$, $t=P_iQ_k/Q_n$. Only the second child can contribute to
the remaining set, so
$$
 \begin{aligned}
 H_n^1&=t(U_i^0+H_k^1)+(1-t)(U_i^1+H_k^0),\\
 R_n^1&=tR_k^1+(1-t)R_k^0 .
 \end{aligned} \tag{4}
$$
These recursions count the entropy of each direct check exactly
once. The initial block gain is
$$
 G_\lambda=P_N U_N^0+Q_N U_N^1. \tag{5}
$$
