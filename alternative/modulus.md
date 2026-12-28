# An explicit separation for the second certificate

This supplement uses the exact zero-drift certificate of
[score-quad.md](score-quad.md). Unprefixed equation numbers in parentheses
refer to that note. Write $C_0^{(2)}=I(X_1;Y_1\mid Z_1)$ in bits,
and write $C_0=(\ln2)C_0^{(2)}$ in nats. Set
$$
 B_2=2^{8200},\qquad B_1=2^{40B_2},\qquad \delta=2^{-100B_1}.
$$
Then the capacity in bits per original triple satisfies
$$
                 C_{\rm SK}^{(2)}\le C_0^{(2)}-\delta.
$$
The separation is extremely small. Its purpose is to give a
finite modulus for the strict inequality. All entropies and
divergences in the proof use natural logarithms.

We use the scalar certificate (12)–(13) and its checks in Section 7,
with the additional bounds in [margins.py](margins.py). In particular
both choices of $U_{ly}$ in (4) have exactly zero weighted drift,
$\bar U_0<0$, and endpoint derivatives at most $-10^{-10}$.
For (9) the difference $d_{ly}(x)-U_{ly}R(v,q_{ly})$ is at least
$10^{-10}$ for either endpoint. The rates $s_j$, multiplier
$\beta\ge0$, coefficients $A_l,B_l^*$ and functions
$U_{ly},d_{ly},K_{lyz},j_{yz}$ have absolute values below $10^3$
on the indicated domains. We use only a lower bound of $10^{-10}$
on $\sum_l p_l A_l$. The notation $B_1,B_2$ for the mask parameters
is separate from $B_l(m)$ in (5).

## 1. Finite recovery

For one protocol put
$$
 e_* = C_0-H(K\mid T,Z)/n
          +[2H(K\mid T,Y)+I(K;Z\mid T)]/n .
$$
Suppose $e_*\le\delta$. The first identity in Section 1 of the
certificate implies that $L_Z,I(X;Y\mid W,Z),H(K\mid T,Y)$ and
$I(K;Z\mid T)$ are individually bounded by $ne_*$. In the transcript
comparison there, $k'/k=3400/2941$. For $b=k'/k$,
$$
 D_s(m\Vert bm)\ge (b-1)^2 D_s(m\Vert0).
$$
Indeed for $m\ge0$ integrate $(s-m)/(1-s^2)$ from $m$ to $bm$
and bound the denominator by $1-m^2$. Conversely
$D_s(m\Vert0)\le m^2/[2(1-m^2)]$ by integrating the entropy
curvature. Reflection handles negative means. Thus
$I(T;Z)\le L_Z/(b-1)^2$. The identity involving $L_{\rm const}$
and private-coin factorization in the same section bound each of
$I(W;Z),I(W;Z\mid X),I(W;Z\mid Y)$ by $50ne_*$.
These are exactly the output divergences to the respective
product references at $W,(W,X),(W,Y)$.

Here is a finite bound for the recovery costs. Write
$A_i=(W,Y_{<i},Z_{>i})$ and set
$$
 d_i=I(A_i;Z_i\mid Y_i),\qquad j_i=I(X_i;Y_i\mid A_i,Z_i).
$$
Then $\sum_i(d_i+j_i)\le51ne_*$.
Indeed telescope $I(W;Y_{\le i},Z_{>i})$ and the same expression
conditional on $X$. The difference of increments is
$I(A_i;Y_i)-I(A_i;Z_i)-I(A_i,X_{-i};Y_i\mid X_i)
+I(A_i,X_{-i};Z_i\mid X_i)$ by the product source. The local
channel given $X_i,Y_i$ is unchanged, so this equals
$C_0-j_i-d_i-I(X_{-i};Y_i\mid A_i,X_i,Z_i)$.
The sum is $n C_0-I(X;Y\mid W,Z)-I(W;Z\mid Y)$ by the chain rule.

Put $\lambda=2/[k^2(1-c^2)]$ and $\sigma=2(c-r^2)/(1-r^2)$.
At fixed $A_i,Y_i$ let $u=E[X_i\mid A_i,Y_i]$. Pinsker applied
to the sign means $k(u+Y_i),rY_i$ and the chi squared bound at
$cY_i$ give
$$
 I(A_i;X_i\mid Y_i,Z_i)\le I(A_i;X_i\mid Y_i)
 \le E[(u-cY_i)^2]/(1-c^2)\le\lambda d_i .
$$
The first comparison uses the unchanged local channel.
Write $m^0=(cY_i+rZ_i)/(1+rY_iZ_i)$, $m_1=E[X_i\mid A_i,Y_i,Z_i]$,
$m_0=E[X_i\mid A_i,Z_i]$, and $\pi=\Pr(Y_i=1\mid A_i,Z_i)$.
The two values of $m^0$ differ by $\sigma$ at fixed $Z_i$.
Conditional variance, the squared triangle bound and Pinsker give
$$
 \sigma^2 E[\pi(1-\pi)]\le E[(m^0-m_0)^2]
 \le 2E[(m^0-m_1)^2]+2E[(m_1-m_0)^2]\le4(\lambda d_i+j_i).
$$
Since $\min(\pi,1-\pi)\le2\pi(1-\pi)$, the chain rule and
$H_{\rm bin}(z)\le2\sqrt z$ for $z\le1/2$ imply
$$
 H(Y\mid W,Z)\le\sum_i H(Y_i\mid A_i,Z_i)
 \le 2n\sqrt{8\lambda\cdot51e_*/\sigma^2}.
$$
Exchange the terminals to bound $H(X\mid W,Z)$. Since
$\lambda<25$ and $\sigma>.44$, the three product divergences
and the joint recovery entropy, divided by $n$, are at most
$d_0=10^6\sqrt\delta\le 2^{-32B_1}$.

Below use nats and normalize each entropy, divergence and expected
Hamming distance by the expected size $N$ of the current test set.
The set is included in all labels. Site means and variations are
averaged by summing on the set and dividing the expectation by $N$.
All product references used for comparisons have absolute means at
most $.96$, including the perturbed references. The original single,
edge and triple rows have absolute means below $.8$. From (6) of the certificate the full four-vertex means have absolute
value below $.93$, as can also be checked at the two endpoints of
$m$ using monotonicity and the rational tangent addition formulas.

Here are useful finite rules.

* An expected divergence at most $d$ to a conditional product permits
  a coupling to it at expected Hamming distance at most $\sqrt d$
  in normalized units. Use the chain rule, Pinsker, and
  Cauchy–Schwarz also over the random test length.
* At normalized distance $b\le1/2$, output entropies conditional
  on shared data change by at most $2\sqrt b$, by encoding the
  changes. The same estimate applies to recovering any common
  word with the output as side information. An expected conditional
  divergence against the same product reference changes by at
  most $10\sqrt b$, since every local log score changes by
  at most $\ln(49)<4$. This statement requires the product
  reference to be specified by the shared data.
* At binary means $x,z$ one has
  $d(x\Vert z)\le (x-z)^2/(1-z^2)$, and expected deviation of
  conditional means in absolute value is bounded by $\sqrt{2d}$
  from a divergence bound $d$.

## 2. The cost of two independent posterior draws

In this section only, $D$ denotes base data. The following estimate is used twice. Assume the regenerated means have magnitude at most $.93$ and $d>0$. Let $D$ be the current base
data and $A$ the branch to be duplicated. Conditional on $D,A$
the current observation has an exact product channel, with a
one-site mean $q_{a_i}$ using a sign of $A$ and possibly $D$.
The two row means are at most $.8$ in absolute value and separated
by at least $.3$. The means $m_i$ of the prior product reference at
$D$ are between the two rows. Suppose the normalized divergence
to this prior is at most $d\le2^{-1024}$. Also suppose each
inherited product comparison for a single branch and the recovery
entropy of the original vertex words are at most $d$.

Use smoothing of sign correlation $s=1-d^{1/4}$, and the posterior
duplication and final product regeneration of Sections 3 and 5 of the accompanying certificate. Each
inherited single-branch comparison and the joint recovery entropy
is then at most
$$
                          d^{1/16}.                               \tag{M1}
$$
The averaged variation error in using the scalar duplicate table
at $D$, including its dependence on the specified $m_i$, is bounded
by the same number. This is a joint comparison keeping the base
data and the tested site. There is no division by small probabilities
of particular means or mixtures.

For details let $b_i$ be the mean of the smoothed sign given the
base data and all other smoothed signs. For an independent subset of density $t$, the expected divergence of its old signs from the indicated product divided by $N$ has derivative equal to the normalized sum of one-site divergences conditioned on the other selected signs. This follows by toggling each inclusion. The derivative is nondecreasing by conditioning on more signs, hence at $s$ is at most $d/(1-s)$. Keeping the selected signs and replacing all others by fair signs simulates smoothing. Data processing and Pinsker give
$$
                           E(b_i-s m_i)^2\le 2d^{3/4}.
$$
The probability of a positive branch sign given these data is
therefore within $4|b_i-s m_i|$ of its prescribed value by solving
the two-row equation. Including the observed sign uses a factor
$(1\pm s q_a)/(1\pm b_i)$ with denominator at least $.2$.
The change in each conditional probability relative to the target
at $s=1$ is at most $200(|b_i-s m_i|+d^{1/4})$ by subtraction of
fractions. The two draws at the observed sign are independent
given the base and the smoothed word. Therefore the joint variation
error for the tested sign and the two draws is below $10^4 d^{1/4}$.

Given both full draws and all other smoothed signs, the posterior
field at the tested site is
$h(s q_{a_1})+h(s q_{a_2})-h(b_i)$. The limiting field uses the
two original row means and $m_i$. Since $h'\le3$ on $[-.8,.8]$
and the hyperbolic tangent is 1-Lipschitz, the mean squared
difference of the posterior means is below $10^3\sqrt d$.
The binary divergence bound and projection onto the preceding signs
give normalized divergence below $10^6\sqrt d$ to the regenerated
product. Thus one can couple the regeneration to the smoothed
observation at distance at most $10^3d^{1/4}$. Each single-branch
law at this smoothed observation is the old one with the smoothing,
so on that branch the distance to the old output is at most
$1001d^{1/4}$. Apply the preceding finite rules to every inherited
comparison. To recover the new tuple add the two single-branch
recovery costs. Even $10^5 d^{1/8}\le d^{1/16}$ on the indicated
range. This proves (M1).

For the first use take $D=(W,Y)$ and $A=X$, with $m_i=rY_i$.
The limiting scalar duplicate table is precisely the two-child
tree since its prior uses this mean. For the second use take
$D=(G,X_1,X_2)$ with the first restricted means and $A=Y$.
The row separation is then at least $.33$ by the two possible
triple rows. The table is (6).
In both uses the regenerated channel is an exact product given
the enlarged vertex list, and exchange of the two sampled
branches is exact.

## 3. Choosing the masks at finite accuracy

Let a fixed list of at most four vertices have the current test
output $V$ and base $G_0$. For a subset of vertices $A$ write $D_A$ for the list of their words and put
$$
 f_A(\lambda)=N^{-1}H(V_R\mid G_0,D_A,V_{R^c},R),
$$
where $R$ is an independent Bernoulli restriction of density
$\lambda$ inside the current test set. Toggling inclusions shows that $f_A'$ equals the average one-site entropy given the unselected other signs and the listed data. This derivative is nondecreasing by dropping conditioning. Hence $f_A$ is
convex and the expected divergence on the restricted set to the
product of its individual conditional laws, normalized by
$N\lambda$, is
$$
 f'_A(\lambda)-f_A(\lambda)/\lambda
 \le 2\{f_A(2\lambda)/(2\lambda)-f_A(\lambda)/\lambda\}
                   \qquad(0<\lambda\le1/2).
$$
Summing the right side over $\lambda=2^{-j}$, $1\le j\le B$,
telescopes to at most $2\ln2$ per subset. Thus one choice of
$\lambda$ gives all these normalized divergences at most $32/B$.
Any inherited comparison to an already specified product has
error at most its old error times $2^B$ by the divergence chain
rule. The same amplification bound holds for whole-word recovery,
since the omitted observation is included in the new base.
These are bounds in expectation even if the realized mask is empty.

Apply (M1) to $d_0$, then use this mask selection with $B=B_1$.
All current errors are bounded by
$$
 d_1=\max\{2^{-B_1},32/B_1\}\le 2^{-32 B_2}.
$$
The first restricted mean $m$ in (3) is the exact one-site
conditional mean at this stage. Apply (M1) again with $d_1$
and then select the second mask with $B=B_2$. All final
normalized divergences and the full recovery entropy are at most
$$
            \mathcal E=2^{-8192},                                         \tag{M2}
$$
since $32/B_2\le \mathcal E$ and $2^{-B_2}\le \mathcal E$. The same $\mathcal E$ is a
valid upper bound at the first restricted stage before drawing
the second center.

An independent further mask does not amplify a site-average
variation error in the original local table. In particular the
probabilities of $l$ have variation distance at most $\mathcal E$ to
$(p_0,p_1)$, and
$$
 |E[\mathbf1_{\{l=s\}}(m-\mu_s)]|\le 4\mathcal E\qquad(s=0,1).           \tag{M3}
$$
Indeed $m$ is the first restricted conditional mean, and the
one-site joint law of the original two children and observation
has the comparison in (M1), also after regeneration by its Hamming
bound. The conditional expectation identity then proves (M3).
The final local law with the parameters $(l,m)$ retained is
within variation $\mathcal E$ of its own $(l,m)$ law followed by
$P_{yz}(l,m)$, by the second application of (M1). No convergence
of a family of laws indexed by those parameters is required.

## 4. Perturbations with uniform error bounds

Use the fixed perturbation size (denoted by $\epsilon$ in the certificate)
$$
                            \tau=10^{-60}.                        \tag{M4}
$$
The exact estimates below are taken at this size. No derivative
of a block entropy is evaluated after an uncontrolled limit.

### Uniformity in the comparisons

For the first comparison of Section 6 in the certificate
the derivative of divergence at zero is at most
$-10^{-10}(x-q)^2$ by the condition on $R(x,q)$ and $h'\ge1$.
It suffices to divide the second derivative by $(x-q)^2$ and
bound its magnitude by $10^{20}$ on $[0,\tau]$. In fact use
$$
 \frac{d(x+t[g-d(x-q)]\Vert q+tg)}{(x-q)^2}
  =(1-td)^2\!\int_0^1
   \frac{1-s}{1-[q+tg+s(1-td)(x-q)]^2}\,ds .
$$
Here $x$ locally denotes the mixture mean, $g=U_{ly}$ and the unparenthesized $d$ is the row coefficient $d_{ly}$ at the interpolation coordinate from (3). The outer function $d$ is sign divergence. The integral formula extends through
$x=q$. The first two derivatives of $(1-x^2)^{-1}$ are bounded by
$10^5$ for $|x|\le .96$. Both affine velocities are bounded by
$3\cdot10^3$. The product rule gives the asserted estimate.

For the next binary comparison the endpoint derivatives at zero
are at most $-10^{-10}$. The same integral estimate with the two
affine endpoints gives a bound $10^{20}$ on each second derivative
through (M4), without dividing by their separation. Hence the endpoint
divergences have not increased, and their derivatives are still
negative. At each intermediate time the row map is affine and
invertible on the two rows, since their initial separation exceeds
$.3$. The affine velocity argument of Section 4 of the certificate therefore gives nonincrease
at every mixture for the whole interval. The scalar average of
the final velocity vanishes exactly and the positive-row velocity
is negative. Thus the last operation is a mixture with the
single-child reference as required.

The same estimates apply to the two-row comparisons of the
penalty test with $(\rho_l,w_l)$ in (5). Its endpoint margins
are at least $10^{-10}$ by the endpoint checks for (4). The
two scalar average and sign conditions there are exact.

### Transfer to the first child

In the square experiment, immediately after removing the second
center, the new output has divergence at most $\mathcal E$ to the changed
three-vertex product. This uses the exact full product and the
first comparison just verified. At the next step couple the old
and new channels to their respective three-vertex references
with distances at most $\sqrt{\mathcal E}$. At the level of the two-vertex
conditioning the old coupled product therefore has divergence
at most $\mathcal E+10\mathcal E^{1/4}$ to the old two-vertex reference. The second
comparison bounds the new product divergence by the same quantity.
Coupling back gives at most $\mathcal E+20\mathcal E^{1/4}$ for the actual changed
output. In all these comparisons the hidden word has an arbitrary
joint distribution at the shorter conditioning.

Now apply the last transition using only the first child and
the current base to the **old** output. Its conditional divergence
to the changed two-vertex reference is at most $\mathcal E$ by data
processing. Both changed versions couple to that reference, and
the last transition preserves the first-child reference.
Consequently the changed output and the old one, at fixed base
and first child, can be coupled with normalized distance at most
$10\mathcal E^{1/8}$. The same conclusion holds in the penalty experiment
with one fewer elimination. In either case the normalized output
entropy at the base, and the conditional entropy of the first
child given the base and the output, change by at most
$100\mathcal E^{1/16}$.


## 5. The three entropy comparisons at fixed size

For clarity use $\epsilon=10^{-60}$ for the perturbation size,
reserving $\tau$ in $\Psi$ for the oriented coefficient of Section 6
of the certificate. Use $\mathcal E=2^{-8192}$ as in (M2).

**First posterior penalty.** Before the second duplication apply
the resampling in (5). Conditional on $G,X_1,X_2$ the old product
of the actual marginal means goes to the new product of marginal
means by an independent transition. The old and new divergences
are at most $\mathcal E$ in normalized units. Thus the normalized
entropy change is within $2\mathcal E+10^5\epsilon^2$ of
$\epsilon E T_l(m)$. To bound it from above we may replace
conditioning on both children by the second alone, paying at most
the new first-child recovery entropy. This follows by expanding
both conditional entropies on adjoining the first child. The
transfer estimate in Section 4 above bounds that cost by
$\mathcal E+100\mathcal E^{1/16}$. At the second child use the old
product as reference for both cross entropies. This costs at most
another $\mathcal E$, and gives
$$
 \epsilon E T_l(m)\le
 \epsilon\eta E[e_lw_l(m-\rho_l)]
       +5\mathcal E+100\mathcal E^{1/16}+10^5\epsilon^2 .
$$
Use (M3) and $\sum_l p_l w_l(\rho_l-\mu_l)=0$ to obtain
$E B_l(m)\le 10^{-40}$ in the notation of (5).
Indeed eliminating terms linear in $m-\mu_l$ and the errors of
the two masses costs at most $10^4\mathcal E$, since
$|T_l'(\mu_l)|<100$. The remaining error after division is at most
$(5\mathcal E+100\mathcal E^{1/16})/\epsilon+10^5\epsilon$.

**The transition using the parent signs.** In (7) apply the
independent flip at the fixed size $\epsilon$. All four product
comparisons at $A=(G',Y_1,Y_2)$, with either child or both or
neither, have normalized divergence at most $\mathcal E$ before
and after by data processing. The change of a mean is at most
$4\cdot10^3\epsilon$. The absolute second derivative of sign
entropy is below $13$ throughout the range, so the normalized
Taylor remainder in each entropy is below $10^{10}\epsilon^2$.
The old conditional information is at most $\mathcal E$ in
normalized units. Consequently the right side in (7), after
division by the perturbation size, can be taken to be
$10^{11}\epsilon+10\mathcal E/\epsilon<10^{-40}$.
The tangent at $q^0_{yz}$ and Jensen's inequality remain exact.
The physical tangent point depends only on the two parents since
$q^0$ is odd. Swapping the children multiplies all oriented signs
and the oriented mean by $e_l$, leaving physical means unchanged.
The two middle terms therefore agree in expectation at finite length.

**The full perturbation.** For (8) the normalized entropy difference
at $G',X_1$ has absolute value at most $100\mathcal E^{1/16}$
by Section 4 above. Conditional information of the parents given
$G',X_1,V$ is bounded by the normalized recovery cost $\mathcal E$
after division by the length. Nonnegativity at the new output
therefore bounds the normalized change at $G',X_1,Y_1,Y_2$
from above by
$$
                -\epsilon E[gs]+3\mathcal E+100\mathcal E^{1/16}.
$$
Here we used the old edge cross entropies twice, as in (10).
For the lower estimate, telescope one coordinate at a time with
exactly the mixed histories of (11). The law of the other outputs
is fixed in that step. Since $|g|\le3000$, the Taylor error in
the normalized sum is below $10^{10}\epsilon^2$. Thus
$$
 E[g(s-h(b))]\le
 10^{10}\epsilon+(3\mathcal E+100\mathcal E^{1/16})/\epsilon
 <10^{-40}.
$$
The refinement used in (7) is valid for this very same $b$,
and $E[j_{yz}(b)(v-b)]=0$ holds exactly by conditional expectation.

## 6. Separation

Take expectations in (12). Its left side is at most
$3\cdot10^{-40}$ by the last two estimates. The remaining
variation error in substituting (6) in the expectation of
$K_{lyz}(x)$ is at most $2\cdot10^3\mathcal E$ by Section 3.
Averaging (13) and using (M3) costs at most another
$10^5\mathcal E$ in the affine terms. With (5) and $0\le\beta\le10^3$
this would imply
$$
 10^{-10}\le\sum_l p_l A_l
 \le (3+10^3)10^{-40}+2\cdot10^5\mathcal E,
$$
a contradiction. Hence $e_*>\delta$ at every finite length.
For any reliable, secret sequence the normalized entropic errors
vanish by Fano and entropy continuity as in Section 1 of the
certificate. Thus the rate in nats is at most $C_0-\delta$.
Division by $\ln2<1$ gives the stated, slightly weaker, bound
in bits. Almost surely terminating protocols can first be
truncated at each length with arbitrarily small changes to the
error probabilities and the entropic deficit.
