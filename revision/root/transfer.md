# Transferring a perturbed product comparison from an approximate channel

This is a finite entropy inequality for arbitrary dependent input words.
It uses the true joint law at time zero in the **first** argument of
a divergence to a product of row channels. The conclusion controls the
product channel at the other end of the interpolation. Only the
one-coordinate comparison needs to be checked. All logarithms are natural.

## A one-sided transfer inequality

Let $\pi$ be any distribution on a finite row set $A$. At site $i$ a row $a$
has a sign mean $x_i(a)$, and the output reference has mean $q_i$.
Let $B(x)$ denote a sign law of mean $x$, let $D_s(x\Vert q)$ denote
its relative entropy to $B(q)$, and put $H(x)=\operatorname{atanh}x$.
Consider product channels and product output laws
$$
 R_t(\,\cdot\mid a)=\prod_i B(x_i(a,t)),\qquad
 S_t=\prod_i B(q_i(t)),\qquad 0\le t\le T .
$$
Assume the means solve $\dot x_i=f_{it}(x_i)$ and
$\dot q_i=f_{it}(q_i)$ with the same affine function of the mean at
each site. Its coefficients are continuous in time. For all $t$
all means are in $[-b,b]$ for a fixed $b<1$. Write $M$ for a
bound on the absolute velocities at the rows and $L$ for a bound
on the absolute slopes. Assume $q_i(t)$ belongs to a specified
interval containing all row means at site $i$ and time $t$, contained
in $[-b,b]$. On this entire interval require
$$
 G_{it}(u)=f_{it}(u)\{H(u)-H(q_i(t))\}
         -\frac{(u-q_i(t)) f_{it}(q_i(t))}{1-q_i(t)^2}
 \le -g\{H(u)-H(q_i(t))\}^2                                     \tag{1}
$$
for a constant $g>0$ independent of the number of coordinates.
Choose $\eta_0>0$ such that
$$
 2\eta_0 H(b)\le 1/4,\qquad
 \eta_0(L+2M)+\eta_0/(2T)\le g .                                \tag{2}
$$
For any joint law $P$ on $(A,V)$ with row marginal $\pi$,
$$
 \boxed{D((\pi R_T)_V\Vert S_T)
 \le D(P_V\Vert S_0)+\eta_0^{-1}D(P\Vert\pi R_0).}               \tag{3}
$$
All variables may first be conditioned on a common label, with the row
and reference parameters depending on that label, and the inequality
averaged. The constants need to hold uniformly. The assertion for
an empty word is immediate.

### Proof

Set $\eta=\eta_0(1-t/T)$. For $0\le t<T$ consider the minimum
$$
 F(t)=\min_{Q:Q_A=\pi}
 \{D(Q_V\Vert S_t)+\eta^{-1}D(Q\Vert\pi R_t)\}.
$$
Strict convexity in the conditional law at supported rows implies
uniqueness. The minimum is attained by compactness and all conditional
probabilities are positive. Indeed mixing the row law with the
positive reference by a small fraction costs at most a linear change
in the first term by convexity and gains more than a linear amount in
the second if any supported entry is zero. Differentiating at fixed
row normalizations gives
$$
 Q(v\mid a)\ \propto\
 R_t(v\mid a)\bigg[\frac{S_t(v)}{Q_V(v)}\bigg]^\eta .
$$
The optimizer is continuous for $t<T$ by compactness and uniqueness.
Evaluating the objective at either of two neighboring minimizers
bounds its increment from the two sides. Thus $F'(t)$ is the partial
derivative at the optimizer with $Q$ held fixed.

Condition on all output signs other than the tested site, under this
optimizer. Suppress the index $i$ and time $t$. Denote the conditional
output mean by $u$, the row mean parameter by $x$, its conditional
average by $\bar x$, and the reference mean by $q$. Put
$d=H(u)-H(q)$. The sign conditional on the row and the other signs
has mean
$$
 \tilde x=\tanh(H(x)-\eta d).
$$
Since $u$ is the conditional average of $\tilde x$, it is between
$\bar x$ and $q$. For instance, if $d>0$, one has $q<u\le\bar x$.
In particular (1) applies and $|d|\le2H(b)$. Also
$|\bar x-u|\le\eta |d|$.

The contribution to the derivative from the two moving reference laws,
at these other output signs, is
$$
 -f(q)\frac{u-q}{1-q^2}
   +\mathbb E\left[
       f(x)\frac{\tanh(\eta d)}{\eta(1-x\tanh(\eta d))}
       \,\middle|\, V_{-i}\right].
$$
This follows by differentiating a sign log likelihood and using
$(x-\tilde x)/(1-x^2)=\tanh(\eta d)/(1-x\tanh(\eta d))$.
For $|v|\le1/4$ and $|x|\le1$,
$$
 \left|\frac{\tanh v}{1-x\tanh v}-v\right|\le2 v^2,
$$
by $|\tanh v-v|\le |v|^3/3$ and $1-|v|\ge3/4$. The conditional
expectation of $f(x)$ is $f(\bar x)$ by affinity. Therefore the
displayed derivative contribution is at most
$G_{it}(u)+(L+2M)\eta d^2$.

It remains to differentiate the multiplier. Expand
$D(Q\Vert\pi R_t)$ by the chain rule and enlarge each history to
all the other signs. This increases the upper bound by convexity,
since the reference is a product given the row. The resulting
one-sign divergence from the unshifted row is at most
$\eta^2 d^2/2$ by the curvature bound $(\log\cosh)''\le1$ in the
natural parameter. Consequently
$$
 F'(t)\le \sum_i \mathbb E
       [(-g+(L+2M)\eta+\eta_0/(2T))\,d_i^2]\le0 .
$$
At a fixed finite length, the limit as $t\uparrow T$ is
$D((\pi R_T)_V\Vert S_T)$. Indeed testing $Q=\pi R_t$ bounds the
objective and forces $D(Q\Vert\pi R_t)\to0$ at the minimizers.
This gives the lower limit by continuity and the same test gives
the upper limit. At zero use the competitor $P$. This proves (3).

## Verification for affine channel displacements

For a mean $q$ and a velocity $f(x)=u_0-d_0(x-q)$,
$$
 G(x)=(x-q)(H(x)-H(q))\{u_0 C(x,q)-d_0\},\qquad
 C(x,q)=\frac{1}{x-q}-\frac{1}{(H(x)-H(q))(1-q^2)} .
$$
Use the continuous value at equality. As in Section 5 of the
main paper, $C=(q+\mathcal L(H(x)-H(q)))/(1-q^2)$, with
$\mathcal L(z)=\coth z-1/z$, is increasing in $x$.
Thus it suffices to bound $d_0-u_0 C$ below by $\gamma$ at the
two endpoints. Equation (1) then holds with $g=(1-b^2)\gamma$.
For rows $x+t(u_0-d_0(x-q))$ and reference $q+t u_0$, the slope
parameter at time $t$ is $d_0/(1-td_0)$, and the velocity of the
reference is still $u_0$.

The gain in (3) comes from minimizing over the full conditional
law. A small forward divergence from a product does not by itself
control the reverse divergence with a dimension-free constant.
