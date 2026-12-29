# A single restriction and an explicit rate gap

All information quantities in the proof are in nats. The key rate
and the $C_0$ of the main paper are in bits. Use the notation of
the main paper's Sections 4–6, the [two-channel comparison](../network/direct-comparison.md)
and the [transfer inequality](transfer.md).

**Theorem.** For the binary satellite source with independent crossover
probabilities $(1/5,1/5,3/20)$ and unrestricted public discussion,
$$
 C_{\rm SK}\le C_0-2^{-10^{43}} .
$$

This result uses a single dyadic restriction. The exponent in the gap
is explicit, although this improvement still does not affect any of the
displayed decimal digits of the old upper bound. The proof has three
ingredients. First, the dispersion of the two-leaf posterior bounds the
cost of the restriction. Second, minimization over conditional laws
transfers the approximate four-word experiment in the needed direction.
Third, taking a direct entropy difference between the two test channels
removes the need for the second restriction.

## 1. The initial costs

Put $B=10^{42}$, $\beta=2^{-2B}$ and $\epsilon=1/25000$.
For a finite protocol let $T$ be its transcript, $K$ Alice's key,
$W=(T,K)$, and $C_{\rm e}=C_0\ln 2$. Write $X,Y,Z$ for words.
Suppose
$$
 e_* = C_{\rm e} -
 \mathsf H(K\mid T,Z)/n +
 [2\mathsf H(K\mid T,Y)+I(K;Z\mid T)]/n
 \le 2^{-10B}=\beta^5 .
$$
By the finite recovery proof in Part II, Section 1 of the supplement,
substituting the present $e_*$ for the upper threshold throughout,
the three conditional output divergences at $W$, $(W,X)$ and $(W,Y)$
are each at most $50ne_*$, and
$\mathsf H(X,Y\mid W,Z)\le10^6 n\sqrt{e_*}$. The observation channel
given $(W,X,Y)$ is the exact product of $B(k(X_i+Y_i))$.
Here $B(x)$ denotes a binary sign law, distinct from the integer $B$.

We record useful bounds for both posterior draws. When a random test set
is in the common label, divide block quantities by the **expected** test
size $N$, and let $[f]$ mean the expectation of the sum over the test
set divided by $N$. The estimates include empty realizations of the
mask. For any distributions close to a specified conditional product
at normalized divergence $D$, sequential maximal coupling costs at most
$\sqrt{D/2}$ in normalized expected Hamming distance by Pinsker and
Cauchy–Schwarz. This also holds for a random test size.

If two output laws coupled at fixed labels have every full one-site
conditional mean in $[-.93,.93]$, their normalized conditional
entropies differ by at most $4$ times the normalized expected Hamming
distance. Indeed the one-site odds are at most $1.93/.07$ and hence
a log likelihood changes by less than $4$ at a single flip.
Nonnegativity of relative entropy gives the bound by testing either
law against the other. Any mixture of product channels with bounded
means has these odds bounds, also after dropping labels. Against
a fixed product with this bound on the means, conditional divergence
changes by at most $8$ times the same distance. Recovery entropy of a
common word changes by at most $8$ times the distance, by writing it
as a difference of two output entropies plus a fixed input entropy.
Use only couplings retaining the common data in the comparison.

## 2. Posterior sampling at two scales

Consider a word $V$ with a product sign channel given $(D,A)$,
with row means $q_a$ at a site measured in an orientation known
under $D$. The row is indexed by a branch sign $a$, the two row
means lie in $[-.8,.8]$ and their difference in absolute value is
at least $.3$. Let $m$ be a $D$-measurable reference mean between
them and let the normalized product divergence given $D$ be $K_0$.
Throughout, data for a one-site formula include the site index.
Smooth the signs by independent sign multipliers of mean $s=1-\theta$
with $0<\theta\le .01$, and call the result $U$. Given $D,U$, draw
two independent copies of the whole branch $A$. Write
$b=\mathbb E[U_i\mid D,U_{-i}]$ in the selected orientation.
The smoothing proof of Lemma 4.5 of the main paper, with the derivative
estimate retained, gives
$$
 [(b-sm)^2]\le 2K_0/\theta .                                      \tag{1}
$$
Indeed one bounds the relative entropy of the sign given the other
noisy signs by the derivative of the expected divergence for an
independent subset of density $s$. The derivative is nondecreasing
and is at most the full divergence divided by $1-s$.

At fixed $D,U_{-i}$ the prior on the tested sign of a branch
is obtained by solving the two-row equation for $b$. Compared with
the prior giving mean $m$ before smoothing, its positive weight
changes by at most $4|b-sm|$. After observing the sign $z$ of $U_i$,
the weight for row $a$ is multiplied by $(1+zs q_a)/(1+zb)$.
The reference experiment uses $(1+zq_a)/(1+zm)$. The denominators
are at least $.2$. By subtracting fractions the resulting change
in either probability is at most $200(|b-sm|+\theta)$.
The posterior draws are independent given $D,U$. Therefore the
averaged variation distance for the observation and the two branch
signs from their scalar law at $m$ with $s=1$ is at most
$$
 500\left(\sqrt{2K_0/\theta}+\theta\right).                         \tag{2}
$$
This bound retains the distribution of $D$ and the site. In particular
one may use it for a reference depending on both complete leaves.

At the two whole draws and all other noisy output signs the conditional
field at the site is exactly
$$
 H(sq_y)+H(sq_z)-H(b),
$$
where $y,z$ now denote the two branch signs. This is Bayes' formula
for two independent posterior draws and $H=\operatorname{atanh}$.
Define the two product means
$$
 v_s=\tanh(H(sq_y)+H(sq_z)-H(sm)),\qquad v=v_1 .
$$
Since $H'\le3$ on the row range, the expected divergence of the
conditional law of $U$ from the product of the $v_s$ given the full
words is bounded in normalized units by
$$
 9K_0/\theta .                                                    \tag{3}
$$
In fact the divergence of sign laws of fields differing by $h$ is
at most $h^2/2$, using the second derivative of $\log\cosh$.
Apply (1) and drop the future signs by convexity in the divergence
chain rule. The product reference is measurable at the full words
and $D$. Also $|v_s-v|\le9\theta$. Regenerate the product of means
$v$, keeping the same input words and common label. At each single
branch, the regenerated output can be coupled to the original
unsmoothed output with normalized expected Hamming distance at most
$$
 h_*=\sqrt{9K_0/(2\theta)}+5\theta .                               \tag{4}
$$
This follows from (3), the product comparison of $v_s$ with $v$,
and the $\theta/2$ cost of the original smoothing on that branch.
The two couplings need not be simultaneous.

### First application

Use $D=(W,Y)$, $A=X$, orientation by $Y_i$,
$m=r$, row means $\alpha,0$, $K_0=50e_*$ and $\theta=\beta$.
The regenerated product is the star in the paper, with two leaves
$X_1,X_2$ and center $Y$. It is symmetric in the leaves. Keep the
notation $V$ for this star observation. The one-site law in this
orientation has a fixed scalar table irrespective of the center sign.
By (2)–(4) its variation error after regeneration is less than
$10^4\beta$. By the entropy comparisons of Section 1 and (4), every
normalized projection divergence in the star table of the paper is
at most $10^4\beta$ and the recovery entropy of all three words
has the same bound. For recovery use the two separate single-branch
bounds and the chain rule. The largest absolute product mean is
below $.8$.

Independently retain signs of $V$ with probability $\lambda$ and
add the complement and mask to $W$, obtaining $G$. For every
$\lambda\ge2^{-B}$ the stated divergences and recovery entropy
are now bounded in normalized units by
$$
 d=10^{-100},
$$
because they grow by a factor at most $1/\lambda$ by the chain rule.
The three-word product remains exact. Average one-site laws are
unchanged. Orient by $x=X_{1i}$, and put $\ell=xX_{2i}$ and
$y=xY_i$. Use $L=(X_1,X_2)$. Let $q_{\ell y}$ be the oriented star
mean of the paper, and set
$$
 m=\mathbb E[xV_i\mid G,L,i],\quad
 P=\Pr_*(\ell=+),\quad \mu_+=r/P,\quad \mu_-=0 .
$$
The asterisk denotes the scalar law. With $p_+=P,p_-=1-P$,
$$
 |[\mathbf1_{\{\ell=j\}}]-p_j|\le d,\qquad
 |[\mathbf1_{\{\ell=j\}}(m-\mu_j)]|\le d \quad(j=\pm).
                                                                    \tag{5}
$$
These follow from the one-site law and iterated expectation, using
the much smaller error $10^4\beta$. The same estimates apply if $m$
is refined by revealing preceding retained signs in any fixed order.

## 3. Selecting a single restriction

Use the three-vertex comparison of the main paper at the positive
step $\epsilon$. Put
$$
 (w_+,\rho_+)=(1,.65443),\quad
 (w_-,\rho_-)=(.76566,P(\mu_+-\rho_+)/((1-P)w_-)),
 \qquad T_\ell(v)=w_\ell(v-\rho_\ell)H(v).
$$
Use $J_\ell$ from the paper's (5.5) penalty test, explicitly
$$
 J_\ell(v)=T_\ell(v)-T_\ell(\mu_\ell)
   -T_\ell'(\mu_\ell)(v-\mu_\ell)
   -w_\ell(\rho_\ell-\mu_\ell)(H(\mu_\ell)-\eta(1+\ell)),
 \qquad \eta=H(r).
$$
The [finite-step calculation](../network/verify_direct.py) checks
the channel comparisons and the bound $.04\epsilon^2$ for the
one-site entropy remainder throughout the allowed range.

Write $m'$ for the refinement of $m$ by preceding signs. We claim
$$
 [J_\ell(m)]\le[J_\ell(m')]\le .04\epsilon+10^{-38}.                \tag{6}
$$
Indeed change each sign by a reset toward $\rho_\ell$ with probability
$\epsilon w_\ell$. The changed output given $G,X_1,Y$ is within
normalized divergence $d$ of the changed edge product by the two-row
comparison at that conditioning. The same edge product is obtained
by the effective reset using only the first leaf, with target $r$,
applied to the old edge reference. Applied to the old observation
that reset has divergence at most $d$ to this changed product at the
edge, and at most $d$ to the original single-leaf reference given
$G,X_1$. Coupling through the edge product and the single-leaf product
bounds the normalized expected distance from the changed to the old
observation, retaining $G,X_1$, by $4\sqrt d$. Thus the new first-leaf
recovery entropy is at most $d+32\sqrt d$ in normalized units.

The output entropy change at $G,L$ is at most the change at $G,X_2$
plus this last recovery cost, by the chain rule. At $G,X_2$ the
cross entropy against the old product bounds the increase above by
$\epsilon[\eta\ell w_\ell(m'-\rho_\ell)]+d$. For the reverse
bound, given $G,L$ the preceding changed signs are obtained from
the preceding old signs by a stochastic channel. Conditioning instead
on the latter can only lower each next entropy. Hence the normalized
increase is at least
$\epsilon[T_\ell(m')]-.04\epsilon^2$.
Apply (5), the identity $\sum_j p_jw_j(\rho_j-\mu_j)=0$, and
$|T_\ell'(\mu_\ell)|<100$ to get the second inequality in (6).
The first follows by Jensen. In fact
$$
 T_\ell''(v)\,(1-v^2)=\frac{2w_\ell(1-\rho_\ell v)}{1-v^2}
      \ge w_\ell(1+\sqrt{1-\rho_\ell^2})>1.52931 .
$$
Using this curvature against sign divergence at $\mu_\ell$, as well
as the directed checks in the paper's `field_bridge.py`, gives
$$
 [D_s(m'\Vert\mu_\ell)]
 \le \frac{P(\mu_+-\rho_+)(2\eta-H(\mu_+))+.04\epsilon+10^{-37}}{1.52931}
 <.001 .                                                         \tag{7}
$$
This is the full normalized divergence to the product with means
$x\mu_\ell$, by the chain rule.

Define $f(\lambda)=n^{-1}\mathsf H(V_R\mid W,L,V_{R^c},R)$ for the
independent Bernoulli restriction $R$ above. The cross entropy per
retained sign to the product in (7) is independent of $\lambda$.
Thus $f(1)-f(2^{-B})/2^{-B}\le.001$. Toggling an inclusion at
one site shows that $f'(\lambda)$ equals the mean entropy of a site
given $W,L$ and the unselected other signs, with their indices.
It is nondecreasing since increasing $\lambda$ drops conditioning.
The normalized divergence to the conditional product of means $xm$
on $R$ equals
$$
 f'(\lambda)-f(\lambda)/\lambda
 \le 2\{f(2\lambda)/(2\lambda)-f(\lambda)/\lambda\}.
$$
Sum over the $B$ densities $2^{-j}$ for $1\le j\le B$. The upper
bounds telescope to at most $.002$. Fix a density at which the
normalized divergence is therefore at most
$$
                         K_0=2\cdot10^{-45}.                       \tag{8}
$$
No selection on the realized data was made.

## 4. Generating the four words and comparing the two outputs

In the second application of Section 2 set
$D=(G,L)$, $A=Y$, $q_y=q_{\ell y}$ and
$\theta=5\cdot10^{-13}$. The first posterior mean $m$ is retained.
The two branch signs are $y=xY_{1i}$ and $z=xY_{2i}$. The input
words $F=(X_1,X_2,Y_1,Y_2)$, the smoothed observation $U$, and the
regenerated observation $O$ of mean $xv$ have the following properties.

* Conditional on $G,F$ the **regenerated** channel is exactly
  the product of means $xv$. The law is invariant under leaf exchange.
  This follows because in physical orientation the channel field
  is the sum of the two triple fields minus the field of the original
  conditional mean given both leaves. Each of these is symmetric.
* At each single branch $(G,L,Y_j)$ the smoothed observation
  has exactly the product of means $xs q_{\ell y}$ or $xs q_{\ell z}$.
  The regenerated observation can be coupled to the original star
  observation at either of these conditionings with normalized cost
  $h_*<3\cdot10^{-12}$ by (4).
* By (2) the averaged law of $(\ell,m,y,z)$ is within $10^{-9}$
  in total variation of its own $(\ell,m)$ law followed by
  $p_{yz}(m)$ from the paper. The latter is precisely the two-draw
  law at $s=1$.

For $O$ write $h_D(O)=\mathsf H(O\mid G,D)/N$ with the subscript
denoting any listed input words. Each edge divergence in the
two-channel comparison, the two initial conditional informations
$j_1,j_2$ there, and the error in replacing $h_{X_1}(O)$ by
the sign entropy of mean $r$, are bounded by
$$
 d'=3\cdot10^{-11}.                                               \tag{9}
$$
Indeed each edge divergence changes by at most $8h_*$ compared
to the star. For $j_1$ it suffices to bound the entropy of $X_1$
given $G,O$ and for $j_2$ that of $Y_1$ given $G,O$. These also
change by at most $8h_*$. At $X_1$ couple the star to its product
reference with additional cost at most $\sqrt d$, using Section 1.

Use the paper's first witness, with $u_{\ell y}$, $d_{\ell y}(m)$,
$s_0,s_1,s_2$ from its data file. Denote
$$
 e=u_{\ell y}-d_{\ell y}(m)(v-q_y).
$$
Test channels $A$ and $B$ of the two-channel comparison give product
observations $O^A,O^B$ at $G,F$, with oriented means
$v-\epsilon(w_{yz}v+t_{yz})$ and $v+\epsilon e$, respectively.
The main quantitative issue is the lower bound on $h_{X_1}(O^B)$.
Passing an approximate row channel through successive couplings can
lose a square root at each comparison. We instead use the original
smoothed law at the first comparison.

### From the full row to the first triple

Hold $G,L,Y_1$ fixed and use the actual conditional law of $Y_2$
as the row prior. For the transfer inequality use the means
$$
 v_s+t\{u_{\ell y}-d_{\ell y}(m)(v_s-sq_y)\},
       \qquad sq_y+t u_{\ell y},\qquad 0\le t\le\epsilon.          \tag{10}
$$
The first is the moving row, and the second is its reference.
The two possible $v_s$ bracket $sq_y$ since the two $q_z$ bracket
$m$. It is harmless if the actual prior gives one of the rows
zero mass. The bracket persists under the affine displacement.

Here are explicit bounds for the hypotheses of the transfer
inequality. The finite-step verifier checks that, for the original
rows at $s=1$, the divided-difference slack
$d_{\ell y}(m)/(1-td_{\ell y}(m))-u_{\ell y}C$ exceeds
$4.4\cdot10^{-7}$ at each endpoint throughout the horizon.
We have $|d_{\ell y}(m)|,|u_{\ell y}|<.3$. Changing $s$ moves the
reference by at most $\theta$ and the endpoints by at most
$10\theta$, since $|v_s-v|\le9\theta$. All means are in
$[-.93,.93]$ and references in $[-.8,.8]$.
Each partial derivative of $C$ on this rectangle has magnitude
less than $100$ by the formula in the transfer proof,
$|\mathcal L|\le1$, $0\le\mathcal L'\le1/3$ and the bounds on $H'$.
The shifted slack is therefore greater than $4.3\cdot10^{-7}$.
Use $b=.93$, $M=L=1$ as the velocity and slope bounds in that
proof, $g=(1-b^2)4.3\cdot10^{-7}$ and $\eta_0=4\cdot10^{-12}$.
These satisfy its inequality (2).

Take the actual $U$ before regeneration as competitor in the
transfer inequality. Its output at the triple is the initial
product reference exactly. By (3) its full-row divergence is at
most $9K_0/\theta$ in normalized units. Denote the product
experiment at the end of (10) by $O_s^B$. Averaging the resulting
transfer bounds gives
$$
 \frac1N \mathbb E D\left(P_{O_s^B\mid G,L,Y_1}
 \,\middle\Vert\,\prod_i B(x(sq_y+\epsilon u_{\ell y}))\right)
 \le\frac{9K_0}{\eta_0\theta}=9\cdot10^{-21}.                      \tag{11}
$$
The product comparison at the unsmoothed means now follows in
Hamming distance. At the full row the means differ from those
of $O^B$ by at most $10\theta$, so coupling the products costs
$5\theta$. Changing the reference from $sq_y$ to $q_y$ costs
at most $\theta/2$. Together with (11) this couples $O^B$ at the
first triple to the product with oriented means
$q_y+\epsilon u_{\ell y}$ at normalized distance at most
$$
 \frac{11}2\theta+\sqrt{9K_0/(2\eta_0\theta)}
           < 7.1\cdot10^{-11}.                                   \tag{12}
$$

### From the first triple to the first leaf

For the experiment at the end of (12) the triple channel is a
product, and the old star channel at the same triple is exactly
the product of the $q_y$. At $G,X_1,Y_1$, remove $X_2$ by the
ordinary product comparison of the main paper, now at the fixed
step verified by the finite-step calculation. Its divergence
to the shifted edge product is at most $d$. The shifted reference
means are $a_y+\epsilon u_y$, where $a_y=k(1+y)$ and $u_y$ is the
scalar average velocity at fixed $y$. This affine shift is a
stochastic reset using just $X_1$, as the two effective velocities
have opposite signs. Apply the same reset to the original star.
At the edge its divergence to the shifted edge product is at most
$d$ by data processing. At the first leaf its divergence to the
single-leaf product with oriented mean
$r+\epsilon x_0$, $x_0=p u_++(1-p)u_-$, is also at most $d$.
The drift is negative and $0<r+\epsilon x_0<r$.

Coupling through the two references costs at most another
$3\sqrt d$ after dropping $Y_1$. Since the sign entropy of mean
$r+\epsilon x_0$ is at least that of $r$, (9), (12) and the
entropy continuity estimate give
$$
 h_{X_1}(O)-h_{X_1}(O^B)\le d'+4(7.1\cdot10^{-11}+3\sqrt d)
                 <3.2\cdot10^{-10}.                              \tag{13}
$$

## 5. Contradiction

In the direct comparison, bound the initial conditional
informations and edge divergences by (9), discard the nonpositive
changed edge terms, and use (13). The total charge is
$$
 E_0\le 7d'+2(3.2\cdot10^{-10})=8.5\cdot 10^{-10}.
$$
By (5) and the conditional two-draw error in Section 4, the
moment-weighted remainder coefficient in (5) of the direct
comparison is below $.116$. Apply its inequality (1) and the
paper's mixture inequality to the very same interpolation history.
The positive charge on the right is at most
$$
                  E_0/\epsilon+.116\epsilon .
$$
The penalty in (6) has multiplier $1.544454490<1.545$.
In the paper's averaged scalar inequality the actual $y,z$ may
be replaced by their prescribed law at cost at most
$100\cdot 10^{-9}$. To see this, $|v|<.92$, $|q^*|<.8$,
$|H(v)|<2$, $|\sigma|<2$, $|e|<1$ and $|w|,|t|<1$.
The interpolated witness $K$ has magnitude below $5$ by the
nodal bounds and the interpolation formula. Thus
$|A_{yz}(v)+2\sigma e-K|<50$. The affine intercept and
centering errors in (5) of this note cost at most $10d$.

Consequently the weighted intercept would satisfy
$$
 .00003837
 < \sum_\ell p_\ell a_\ell
 \le\frac{8.5\cdot10^{-10}}\epsilon
       +.116\epsilon+1.545(.04\epsilon+10^{-38})
           +100\cdot10^{-9}+10d
 <.000029 .
$$
This contradiction gives $e_*>2^{-10B}$ at every finite length.
As in the paper, reliability and total variation secrecy make
the normalized entropy corrections vanish, by the preliminary
rate bound, Fano and a conditional coupling to a uniform key.
Truncation handles almost surely finite discussion. Dividing by
$\ln 2<1$ gives the claimed bound in bits.
