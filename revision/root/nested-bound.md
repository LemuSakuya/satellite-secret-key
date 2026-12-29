# An explicit bound using two nested sets and one posterior

The following strengthens the [single-restriction bound](one-mask.md).
Use its initial star construction and its definitions of the three-word
penalty, but omit the second smoothing and use the following finite
constants instead. As in that proof information is measured in nats
until the final conversion.

**Theorem.** At the crossover triple $(1/5,1/5,3/20)$, for unrestricted
public discussion,
$$
 \boxed{ C_{\rm SK}\le I(X;Y\mid Z)-2^{-10^{23}} }
$$
in bits per original triple.

## 1. Choice of scales

Let $B=3\cdot10^{22}$ and $\beta=2^{-(B+1000)}$.
Suppose the deficit $e_*$ in Section 1 of the single-restriction
proof is at most $2^{-10^{23}}\le\beta^3$. The first application of
its posterior lemma, with $\theta=\beta$ and $K_0=50e_*$, has
$h_*\le20\beta$ and scalar variation error before regeneration at
most $5500\beta$. The three inherited divergences before this draw
are at most $50\beta^3$ and the joint recovery cost is at most
$10^6\beta^{3/2}$. Thus the same normalized bounds $10^4\beta$
hold after this draw. For every independent restriction of density
at least $2^{-B}$ the projection and recovery bounds are at most
$d=10^{-100}$ as before. The errors in the class moments are also
at most $d$. Equation (6) of that proof gives the same penalty
estimate at every such density, and its (7) gives a dispersion
bound of $.000673$, keeping the displayed numeric constants before
the rounding to $.001$.

Write $f$ for the entropy profile of the two leaves. Use the
[nested-erasure lemma](../entropy/nested-erasure.md), with
$h_0=37$, $\theta=2^{-37}$ and $B_0=B-36$. The variation of
$f'$ on $[2^{-B},1]$ is at most $.000673$ by the dispersion
bound. There is a deterministic choice of $\lambda=2^{-j}$
for $0\le j<B_0$ such that
$$
 \Delta=f'(\lambda)-f'(\theta\lambda)
 \le \frac{37\cdot.000673}{B-36}<8.31\cdot10^{-25}.               \tag{1}
$$
Keep the notation $G,L,U,F,m,v,S$ of the nested-erasure lemma.
In particular $U$ is the tested word, $F$ consists of both leaves
and both centers, $m$ conditions on the leaves and the exposed
complement, and $xv$ is the physical mean computed using $m$.
We always divide by $N=\mathbb E|S|$. The full conditional
divergence of $U$ from the product of these means, denoted by
$D_*$ in normalized units, satisfies
$$
 D_*\le2.34\,\Delta<2\cdot10^{-24}.                                \tag{2}
$$
The site variation cost of using $p_{yz}(m)$ at the fixed class
and $m$ is bounded by $33\Delta<10^{-20}$. The original star
channel remains an exact product at each triple $(G,L,Y_j)$.
Each single-branch normalized recovery cost is at most
$(d+\theta\ln 2)/(1-\theta)$ and each edge or singleton
divergence is at most $d/(1-\theta)$.

## 2. Testing the regenerated word

Regenerate the product $O$ of means $xv$ given $G,F$. It couples
to $U$ with normalized distance at most $\sqrt{D_*/2}<10^{-12}$.
The entropy continuity estimates apply to $U$ as well. Indeed at
the full conditioning and the other output signs its one-site mean
is exactly $xv_{yz}(b)$ with the second posterior $b$ of the
nested-erasure lemma, in the same compact interval as $xv_{yz}(m)$.
Dropping labels preserves the bound. The three relevant quantities
for $O$ are therefore each at most
$$
 d'=1.4\cdot10^{-11}.                                             \tag{3}
$$
These are each of the old conditional informations $j_1,j_2$,
each edge divergence, and the absolute difference between the
normalized entropy at $G,X_1$ and the sign entropy of mean $r$.
For the first two conditional informations use the initial recovery
bound and $8\cdot10^{-12}$ for the change in a recovery entropy.
For the edge divergences use $8\cdot10^{-12}$ for the change in
each divergence. For the singleton entropy also couple to the
single-leaf product at additional distance at most $\sqrt d$.
The penalty and moment estimates apply without change because
the extra independent thinning leaves the distribution of
$(\ell,m)$ unchanged in site averages.

At each fixed $G,L,Y_1$, regard $Y_2$ as the row label and apply
the [fixed-weight transfer comparison](../entropy/fixed-transfer.md).
Use the actual $U$ before regeneration as the initial competitor.
Its output at the triple is exactly the product of means $xq_y$
and its normalized input-conditioned divergence to the product
of means $xv$ averages to $D_*$. At time $\epsilon=1/25000$ the
row product is the second channel $O^B$ of the direct comparison,
with mean $x(v+\epsilon e)$. The reference is now the product of
means $x(q_y+\epsilon u_{\ell y})$. The scalar check permits
$\eta_0=1/12500$ at every site. The terminal minimizer has row
divergence at most $D_*$ and output divergence at most
$D_*/\eta_0$ after averaging. Coupling through that minimizer
therefore costs at most
$$
 (1+\eta_0^{-1/2})\sqrt{D_*/2}<1.13\cdot10^{-10}.                  \tag{4}
$$
The minimizer is used to construct couplings. Entropy continuity
is applied directly between the two product-mixture laws at the
ends of the coupling, where the full-site odds are bounded.

Remove the second leaf as in Section 4 of the single-restriction
argument. The underlying comparison starts with the exact triple
channel of $U$ given $G,L,Y_1$. Its edge and singleton errors are
at most $d/(1-\theta)$. The effective reset changes the reference
mean at $X_1$ to $r+\epsilon x_0$ between zero and $r$. Using
(3), (4) and three couplings through product references,
$$
 h_{X_1}(O)-h_{X_1}(O^B)
 \le d'+4\bigl(1.13\cdot10^{-10}+3\sqrt d\bigr)
 <4.7\cdot10^{-10}.                                              \tag{5}
$$

## 3. Rate conclusion

In the [direct comparison](../network/direct-comparison.md) the
charge $E_0$ is bounded by
$7d'+2(4.7\cdot10^{-10})<1.04\cdot10^{-9}$. All variables in the
conditional mixture calculation are at the same histories. The
two leaf moments, site table, and the penalty estimate apply before
integrating the scalar inequalities as in Section 5 of the earlier
proof. The resulting inequality would be
$$
 .00003837 <\sum_\ell p_\ell a_\ell
 \le \frac{1.04\cdot10^{-9}}{\epsilon}+.116\epsilon
      +1.545(.04\epsilon+10^{-38})+100\cdot10^{-20}+10d
 <.000034 ,
$$
a contradiction. This excludes $e_*\le 2^{-10^{23}}$. The usual
finite truncation, reliability and secrecy limit, and division by
$\ln 2$ give the stated bound in bits.

The small positive separation arises at the scalar test.
The exponent in the rate inequality also accounts for the number
of candidate densities, the cost of revealing a complement, and
the transfer of the full output law. Neither the local scalar
separation nor a rounded approximation to it is itself a rate gap.
