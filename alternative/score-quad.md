# A second rational certificate for a strict converse

**Claim.** For independent copies of the binary sign triple with law
$$
 p(x,y,z)=\tfrac18(1+cxy+r(x+y)z),\qquad
 c=9/25,\quad r=21/50,
$$
the capacity under unrestricted authenticated public discussion is strictly
below $C_0=I(X_1;Y_1\mid Z_1)$. This note proves a strict separation.
Its numerical margin measures separation in an auxiliary inequality only.
The exact capacity remains undetermined by this argument.

Use natural logarithms and write $h(t)=\operatorname{atanh}t$,
$L(t)=H((1+t)/2,(1-t)/2)$, so $L'=-h$. A sign law of mean $t$ assigns
mass $(1+st)/2$ to $s$. Write $H_{\rm bin}$ for entropy of a Bernoulli law. Write $D_s(x\Vert y)$ for the divergence
between sign laws of means $x,y$. The executable [score_quad.py](score_quad.py)
and [recorded results](score_quad.txt) give all rational coefficients and
verify the scalar inequalities. Run `python3 -I -B score_quad.py` with assertions enabled.

## 1. Consequences of equality

Assume that rates approach $C_0$ with vanishing disagreement and vanishing
total variation from a uniform key independent of the transcript and
observer. Write $X,Y,Z$ for the length-$n$ words, $T$ for the transcript,
$K$ for Alice's key and $W=(T,K)$. For a fixed transcript the conditional
likelihood factors as $f_t(X)g_t(Y)$ by independence of the private
randomness and the separate consistency conditions on each party. This
also holds at every prefix. In particular $K$ is conditionally independent
of Bob's input, coins and $Z$ given $(X,T)$, and Bob's coins convey
no extra information about $K$ given $(Y,T)$. Randomized finite
discussions of arbitrary lengths and numbers of rounds are allowed.
An almost surely terminating discussion can first be truncated with
arbitrarily small exceptional probability for each block.

For $J=Z$ or a constant let $L_J=I(X;Y\mid J)-I(X;Y\mid J,T)$.
It is nonnegative by the message chain rule, since an Alice message
can only decrease the conditional information by its information about
$Y$ given the prefix and $J$, and conversely for a Bob message.
The identity
$$
 nC_0=L_Z+H(K\mid T,Z)-H(K\mid T,Y,Z)+I(X;Y\mid W,Z)
$$
follows by adjoining $K$. With alphabet size $M$, error $e$ and
secrecy distance $t$, the entropy difference is at least
$(1-e-t)\ln M-H_{\rm bin}(t)-H_{\rm bin}(e)$ by entropy continuity
and Fano's inequality. This proves the usual upper bound and forces
$L_Z+I(X;Y\mid W,Z)=o(n)$ under equality, with $\ln M=O(n)$.

Set $k=r/(1+c)$, $\alpha=2k$, $\eta=h(r)$, $\kappa=h(\alpha)/2$.
Let $P$ be the true joint law through $T$. Form $Q$ by keeping the
observer law and the transcript channel and making the inputs independent
given $Z$ with their original conditional marginals. Under $Q$ they are
also independent given $(T,Z)$ by factorization. For
$R=P_{TZ}P_{X\mid TZ}P_{Y\mid TZ}$ the divergence chain rule yields
$$
 nC_0=D(P\Vert Q)=I_P(X;Y\mid T,Z)+D(R\Vert Q).
$$
Given $(X,Y,T)$ the observer has product means $k(X_i+Y_i)$ under $P$
and $k'(X_i+Y_i)$ under $Q$, where $k'=r/(1+r^2)\ne k$.
Expand $D(R\Vert Q)$ first over $(X,Y,T)$, then one observer sign at
a time. Conditional convexity at $(T,Z_{<i})$ lower bounds the result
by $\sum_i E_P D_s(m_i\Vert k'm_i/k)$, with
$m_i=E_P[Z_i\mid T,Z_{<i}]$, since $R$ preserves both separate
marginals with $(T,Z)$. Pinsker's inequality implies
$\sum_i E m_i^2=o(n)$, hence $I(T;Z)=o(n)$ by $D_s(m\Vert0)\le m^2$.
The identity
$$
 L_{\rm const}+I(T;Z\mid X)+I(T;Z\mid Y)=L_Z+I(T;Z)
$$
uses $T-(X,Y)-Z$. Secrecy, reliability and the coin factorization
now imply
$$
 I(W;Z)+I(W;Z\mid X)+I(W;Z\mid Y)+I(X;Y\mid W,Z)=o(n).       \tag{1}
$$

We also need $H(X,Y\mid W,Z)=o(n)$. Put $A_i=(W,Y_{<i},Z_{>i})$.
Telescoping $I(W;Y_{\le i},Z_{>i})$ and its version conditional on $X$,
then subtracting the latter increments from the former, gives
$$
 I(X;Y\mid W,Z)+I(W;Z\mid Y)
 =\sum_i\big[I(X_i;Y_i\mid A_i,Z_i)+I(A_i;Z_i\mid Y_i)
       +I(X_{-i};Y_i\mid A_i,X_i,Z_i)\big].
$$
Indeed the unconditional increment is $I(A_i;Y_i)-I(A_i;Z_i)$,
the conditional one is
$I(A_i,X_{-i};Y_i\mid X_i)-I(A_i,X_{-i};Z_i\mid X_i)$.
The local observation channel is unchanged given $(A_i,X_i,Y_i)$.
For a uniform site, every limiting law of the conditional tables at
$A_i$ therefore has $X_i,Y_i$ independent given $Z_i$ in the table,
and the true $Z_i\mid Y_i$ channel on occupied rows. The second
property forces the true $X_i\mid Y_i$ channel by the nonzero slope $k$.
If both $Y_i$ values occur, then the conditional $X_i$ means given
$Y_i=y,Z_i=z$ would be $(cy+rz)/(1+ryz)$, distinct for the two rows,
contradicting the first property. Compactness and continuity give
$\sum_i H(Y_i\mid A_i)=o(n)$ and thus $H(Y\mid W,Z)=o(n)$.
Interchange the two terminals for $X$.

## 2. Three elementary reductions

For a sign word of length $N$, call a conditional law close to a stated
product when its expected divergence to that product is $o(N)$.
Products used as fixed channel references have all sign probabilities
bounded away from zero.

* **Replacement.** Sequential maximal coupling and Pinsker's inequality
  give an expected $o(N)$ sign changes to a close product at fixed
  conditioning data. Any such coupling changes conditional entropies by
  $o(N)$, by encoding the change pattern, and expected cross entropies
  against uniformly positive product references by $o(N)$. This
  transfers closeness to coarser conditioning when the reference there
  is specified and closeness at that conditioning is already known for
  one version. No triangle inequality for divergence is required.
* **Smoothing.** If $D$ given $A$ is close to a product with means
  $m_i(A)$, let $U$ retain each sign independently with probability
  $t<1$ and replace it otherwise by a fair sign. For uniform $i$ the
  law of $D_i$ given $(A,U_{-i})$ has mean $m_i(A)+o(1)$ in mean
  absolute error. Indeed the chain rule along a uniform permutation
  has expected divergence increments nondecreasing in the number of
  preceding signs, by conditioning. At $\lfloor vN\rfloor$ predecessors
  for fixed $t<v<1$ the expected increment is $o(1)$. The retained
  set outside $i$ is uniform given its size and has size above this
  threshold with vanishing probability. Conditioning on the retained
  signs suffices, and Pinsker concludes. Consequently the corresponding
  $U_i$ mean is $tm_i(A)+o(1)$.
* **Restriction.** Given a finite list of conditionings $A$ and a total
  error budget $o(N)$, choose an independent uniform subset $S$ of
  deterministic size $M=o(N)$, $M\to\infty$, dominating that budget
  in the sense that it is $o(M)$. One can arrange that the law of
  $D_S$ given $(A,S,D_{S^c})$ is close to the product of its own
  conditional one-site marginals for every listed $A$. Indeed let
  $a_j$ be the expected entropy of a uniform sign given $A$ and
  $N-j$ uniform other signs with their indices. It is nondecreasing
  in $j$, and the desired total correlation is
  $M a_M-\sum_{j=1}^M a_j$. Choose $\delta\downarrow0$ dominating
  the normalized budget and $1/N$, and $d=\lfloor\sqrt{\ln(1/\delta)}\rfloor$.
  Among successive sizes $\lfloor N\delta^{1/2-j/(4d)}\rfloor$,
  $0\le j\le d$, some pair has summed increase over the finite list
  $o(1)$ by bounded variation. The smaller size is $o(M)$ for the
  larger size $M$ of that pair. Splitting the sum there proves the
  assertion. Previously established product divergences on the whole
  word transfer to the restriction with the complement conditioned on
  by the chain rule, and recovery entropies transfer by retaining the
  complement in the label.

All restrictions below record the complement. Any fixed-noise limit
followed by removal of the noise can be taken on a slow diagonal,
choosing successively larger lengths for each fixed noise level
to make the finitely many normalized errors vanish.

## 3. Three words and a posterior mean

Smooth $Z$ as in Section 2, giving $U$. Conditional on $(W,U,Y)$
draw two independent copies $X_1,X_2$ of $X$ from the posterior.
From now on numbered vertices denote entire words. A site subscript
is added as needed. Each edge $(X_j,Y,W,U)$ has the original law.
By (1), $Z$ given $W$, $(W,Y)$ or $(W,X)$ is close to the product
with respective means $0,rY_i,rX_i$.

Here are details of the local limit. Holding $W,Y,U_{-i}$ fixed,
the conditional $Z_i$ mean is near $rY_i$ by smoothing, and equals
$k(Y_i+E[X_i\mid W,Y,U_{-i}])$. Thus the local child mean before
revealing $U_i$ is near $cY_i$. Averaging at $(W,U_{-i})$, the
near-zero $Z_i$ mean gives a near-zero $Y_i$ mean. Updating with
the positive $U_i$ likelihood and using conditional independence
of the two draws gives the scalar star law in the diagonal limit.
It uses the original $(Y_i,Z_i)$ marginal and two independent children
given that pair. All approximations here are in expectation at a
uniform site. The posterior odds of $U_i$ given all other observer
signs, the three words and $W$ equal the product of the two edge odds
divided by the parent odds. Indeed conditional independence gives the
identity by Bayes' rule. The edge likelihoods are the original products
with smoothed means, and the parent posterior mean is near $trY_i$
by smoothing. All these probabilities are uniformly positive.
The chain rule, dropping future observer signs by convexity, therefore
gives closeness of the full posterior to the product with fields
$$
 \kappa(X_{1i}+X_{2i})+(2\kappa-\eta)Y_i,
$$
where a field $a$ denotes mean $\tanh a$. Generate a fresh word $D$
from this exact product at fixed words and $W$. Replacement preserves
the scalar limit, the singleton and edge product estimates, and
$H(X_1,X_2,Y\mid W,D)=o(n)$. For recovery before replacement each
edge has the original law with smoothed observation and
$H(Z\mid U)=o(n)$ on the diagonal.

Orient a site by $X_{1i}$. Write $e_j=1-2j$ for $j=0,1$, and let
$e_l=X_{1i}X_{2i}$, $e_y=X_{1i}Y_i$. Define
$$
 \begin{aligned}
 u_* &= r^2+(c-r^2)^2/(1-r^2),&
 p_0&=(1+u_*)/2,\qquad p_1=1-p_0,\\
 \mu_0&=r/p_0,\qquad \mu_1=0,&
 q_{ly}&=\tanh(\kappa(1+e_l)+(2\kappa-\eta)e_y),\\
 a_y&=\alpha(1-y).&&
 \end{aligned}                                                    \tag{2}
$$
The scalar overlap $u_*=E[X_{1i}X_{2i}]$ follows by squaring
$E[X_i\mid Y_i,Z_i]$ and averaging, or binary regression at fixed
$Z_i$. Reflection and exchange give the scalar oriented observer
mean $\mu_l$ at fixed children. The full oriented mean is $q_{ly}$
and the edge mean given $X_1,Y$ is $a_y$ in scalar notation.

Apply the restriction of Section 2 with $A=(W,X_1,X_2)$ and the errors
above. On the retained block of length $N$, put
$G=(W,S,D_{S^c})$. We write $D$ also for the restricted word when
unambiguous. The product of its conditional marginal means oriented by
$X_{1i}$ has entries
$$
 m_i=E[X_{1i}D_i\mid G,X_1,X_2]\in[q_{l1},q_{l0}].
$$
The inclusion is exact by the product construction. At a uniform site
write $m=m_i$ and define
$$
 x=\frac{m-q_{l1}}{q_{l0}-q_{l1}},\qquad
 \pi_0(m)=x,\qquad \pi_1(m)=1-x,\qquad
 \lambda_{ly}=p_l\pi_y(\mu_l).                                  \tag{3}
$$
The dependence of $\pi$ on $l$ is implicit. Conditional on the two
children and $G$, the oriented parent row probabilities are $\pi_y(m)$
by binary interpolation. In the limit $\Pr(l)=p_l$,
$E[m\mid l]=\mu_l$ and $\Pr(l,y)=\lambda_{ly}$.
The singleton and edge products given the indicated words and $G$
have oriented means $r$ for $X_1$ and $a_y$ for $X_1,Y$.
Use orientation by $X_2$ for its singleton and edge.
All these products have expected divergence $o(N)$, and
$H(X_1,X_2,Y\mid G,D)=o(N)$.

## 4. Retaining the first child's product law

The following comparison will be used twice. Let $U_{ly}$ be four
velocities, $\bar U_y=\sum_l\lambda_{ly}U_{ly}/\sum_l\lambda_{ly}$.
Require
$$
 \begin{aligned}
 &\sum_{l,y}\lambda_{ly}U_{ly}=0,\qquad \bar U_0<0,\\
 &U_{ly}(h(q_{ly})-h(a_y))
   -\bar U_y(q_{ly}-a_y)/(1-a_y^2)<0\quad\text{for all }l,y .
 \end{aligned}                                                    \tag{4}
$$
Suppose the old and new sign words, given the label and three input
words, are close to products with respective oriented means
$q_{ly}$ and $q_{ly}+\epsilon U_{ly}$. Assume the old edge and
singleton products for $X_1$ hold as above. Then for all sufficiently
small fixed $\epsilon>0$, the new word given the label and $X_1$ is
close to the same product of oriented means $r$.

To prove this replace each law conditionally by its indicated product.
At fixed first child and parent, each coordinate has two possible rows
according to the other child. At fixed $y$ let $f$ be affine with
$f(q_{ly})=U_{ly}$. Then $f(a_y)=\bar U_y$ by (2) and (3).
For any mixture of the two rows of mean $t$, its divergence to the
reference $a_y$ has derivative under the joint shift
$t\mapsto t+\epsilon f(t)$, $a_y\mapsto a_y+\epsilon f(a_y)$ given by
$$
 J(t)=f(t)(h(t)-h(a_y))-(t-a_y)f(a_y)/(1-a_y^2).
$$
Both endpoints are strictly negative by (4). At the interior point
$a_y$, $J=J'=0$, and for $f(t)=a+bt$ one has
$J''(t)=2(b+at)/(1-t^2)^2$. Thus $J''(a_y)<0$, since otherwise
one whole side would be convex. On either side $J$ first decreases
with distance from $a_y$, and a possible terminal convex part has
negative endpoint values. The same proof works for the derivative
at small positive $\epsilon$ in the shifted coordinate by the affine
inverse and strict endpoint signs. Integration gives divergence
contraction for every mixture.

Apply this coordinate by coordinate, replacing the reference at the
same time. In a step expand divergence first on all the other outputs.
Their distribution and the conditional mixing weights of the two rows
are unchanged in that step, hence the scalar comparison applies.
The edge product therefore shifts from $a_y$ to
$a_y+\epsilon\bar U_y$ with $o(N)$ divergence. Since
$\sum_l\lambda_{l0}=r/\alpha$, (4) makes this shift exactly a common
small probability of resampling the old oriented sign to a fresh sign
of mean $r$ in both rows. That resampling independently applied to the
old word preserves the singleton product by data processing. Coupling
through the shifted edge product transfers this property to the new
word by Section 2. This argument works at any block size tending to
infinity with the corresponding normalized errors vanishing.

### A constraint on the first posterior

Use weights $w_0=1,w_1=0.76566$ and targets
$\rho_0=0.65443,\ \rho_1=p_0(\mu_0-\rho_0)/(p_1w_1)$.
Independently resample each oriented sign with probability
$\epsilon w_l$ to a fresh sign of mean $\rho_l$, obtaining $D'$.
The velocities $U_{ly}=w_l(\rho_l-q_{ly})$ satisfy (4), as checked
by the rational certificate. Thus the conditional entropy given
$G,X_1$ is unchanged up to $o(N)$, as is that given $G$ by coupling.

Write $\Delta H(A)=H(D'\mid G,A)-H(D\mid G,A)$. The chain rule and
nonnegativity of $I(X_1;X_2\mid G,D')$ give
$$
 \Delta H(X_1,X_2)\le \Delta H(X_1)+\Delta H(X_2)
     -\Delta H(\varnothing)+o(N),
$$
because $I(X_1;X_2\mid G,D)=o(N)$ by recovery. The left side divided by
$N$ equals $\epsilon E[w_l(m-\rho_l)h(m)]+O(\epsilon^2)+o(1)$
by the restricted product and data processing. On the right only
$\Delta H(X_2)$ remains. Using the old product of means $rX_{2i}$
for the new cross entropy gives the upper bound
$\epsilon\eta E[e_l w_l(m-\rho_l)]+o(1)$ per site.
Since $E[w_l(m-\rho_l)]\to0$, in every limiting law we obtain
$$
 E\,B_l(m)\le0,\qquad
 B_l(m)=T_l(m)-T_l(\mu_l)-T_l'(\mu_l)(m-\mu_l)
        -w_l(\rho_l-\mu_l)(h(\mu_l)-\eta(1+e_l)),                \tag{5}
$$
where $T_l(m)=w_l(m-\rho_l)h(m)$. This uses the conditional means
in (3), with the length limit taken before $\epsilon\downarrow0$.

## 5. The four-word experiment

Smooth the restricted $D$ at retention probability $t<1$, obtaining
$D^t$. Given $(G,X_1,X_2,D^t)$ draw two independent copies $Y_1,Y_2$
of $Y$ from the conditional law. Each triple has the original marginal
with the smoothed observation. At a uniform retained site use
$e_y=X_{1i}Y_{1i}$ and $e_z=X_{1i}Y_{2i}$. On a further slow diagonal
$t\uparrow1$, the limiting conditional mass of $y,z$ at $(l,m)$ and
the full posterior mean in our orientation are respectively
$$
 \begin{aligned}
 P_{yz}(l,m)&=\pi_y(m)\pi_z(m)
       \left(1+\frac{(q_{ly}-m)(q_{lz}-m)}{1-m^2}\right),\\
 v&=\tanh(h(q_{ly})+h(q_{lz})-h(m)).
 \end{aligned}                                                   \tag{6}
$$

For detail, condition on $(G,X_1,X_2,D^t_{-i})$. By smoothing and
the first restriction the conditional oriented mean of $D_i$ differs
from $m$ by $o(1)$ in mean absolute error at fixed $t$. Given also
the original parent word the mean is exactly $q_{ly}$ by the product
construction. Interpolation and Bayes' rule give, after revealing
$X_{1i}D_i^t=s$, row probabilities approaching
$\pi_y(m)(1+stq_{ly})/(1+stm)$, with denominators uniformly positive.
Multiply for the two independent draws and average over $s$ to obtain
(6) as $t\uparrow1$. The posterior odds given both parent words
multiply the two separate posterior odds and divide by the prior odds
at this conditioning. The resulting mean approaches $v$.
The chain rule and convexity then give closeness of $D^t$ given
$G$ and all four words to the product with oriented means $v$.
All convergence statements here hold when averaged against any bounded
continuous function of $l,m$, including at boundary masses.

Replace the observation by a fresh word $V$ using this exact product.
The original singleton, edge and triple references for either parent
remain valid by replacement, since the noise changes $o(N)$ expected
signs on the diagonal and each three-word marginal is the smoothed
original. Furthermore $H(X_1,X_2,Y_1,Y_2\mid G,V)=o(N)$ by recovery
on each triple. Interchangeability of $X_1,X_2$ is preserved. In
unoriented signs the two three-word fields are symmetric in the
children, as is their prior mean, so the replacement kernel is symmetric.

Apply Section 2's restriction again, now to $V$ and the three
conditionings consisting of $G,Y_1,Y_2$ with either child or neither.
Let $M$ be the new block size, $G'$ the old label with the new set
and complementary signs included. The errors just listed are $o(M)$
on the new block, and the full conditional product is still exact.
For a uniformly chosen site the marginal law in (6) and the averages
in (3) and (5) persist because the restriction is independent. No
claim about a posterior after dropping the complementary signs is used.

## 6. Two entropy comparisons on the second restriction

### A transition using the parent signs

In physical, unoriented signs take two rates specified by
$w=s_0+s_1,\ \tau=(s_0-s_1)Y_{1i}$ if $Y_{1i}=Y_{2i}$ and
$w=s_2,\ \tau=0$ otherwise. Here $s_0,s_1,s_2\ge0$ are rational
constants from the certificate. Since $w\ge|\tau|$, the independent
transition that flips sign $a$ with probability
$\epsilon(w+a\tau)/2$ is admissible for small $\epsilon>0$.
It sends a sign distribution of mean $a$ to one of mean $a-\epsilon(wa+\tau)$, with entropy derivative
$$
 \Psi(a)=(wa+\tau)h(a),\qquad
 \Psi''(a)=\frac{2(w+\tau a)}{(1-a^2)^2}\ge0 .
$$
Use the orientation by $X_{1i}$ hereafter, also multiplying $\tau$
by $X_{1i}$. Thus the oriented $\tau$ is $(s_0-s_1)e_y$ in the equal
case. Simultaneous reflection of the argument and $\tau$ preserves
the value of $\Psi$.

Write $A=(G',Y_1,Y_2)$ and let $Q,b_1,b_2$ be the one-site marginal
means of the observation given $A,(A,X_1),(A,X_2)$ respectively,
each multiplied by $X_{1i}$ **after** taking the physical conditional
expectation. By the restriction and data processing the block entropy
derivatives per site have expected values $\Psi(Q),\Psi(b_1)$,
$\Psi(b_2)$ and $\Psi(v)$ for the four respective conditionings,
up to an $O(\epsilon^2)+o(1)$ error in the entropy increments after
multiplying the leading terms by $\epsilon$. Indeed all means stay in
a compact subinterval of $(-1,1)$ and the product divergences after
the transition are $o(M)$. The change of the conditional mutual
information between the children given $A$ and the observation is
bounded below by $-o(M)$ by recovery before the transition.
Expanding it as in Section 4 and using exchangeability of the children
therefore gives
$$
 \limsup E[\Psi(v)+\Psi(Q)-2\Psi(b_1)]\le0 .                      \tag{7}
$$

Fix any odd center $q^0_{yz}$, meaning
$q^0_{1-y,1-z}=-q^0_{yz}$. The physical center $X_{1i}q^0_{yz}$
therefore depends only on the two parent signs. The convex tangent
bound at this center allows $\Psi(Q)$ in (7) to be replaced by
$\Psi(q^0_{yz})+(v-q^0_{yz})\Psi'(q^0_{yz})$ in expectation, since
in physical signs $Q$ before orientation is the corresponding
conditional average of the physical full mean. In addition we can
replace $b_1$ by any finer conditional mean $b$ of $v$ at a conditioning
containing $(A,X_1,i)$, by conditional Jensen and the minus sign.
Both replacements lower the expression. In the certificate we take
$$
 q^0_{yz}=
 \frac{\sum_{l,j}p_l P_{y\oplus j,z\oplus j}(l,\mu_l)
          e_j v(l,y\oplus j,z\oplus j,\mu_l)}
      {\sum_{l,j}p_l P_{y\oplus j,z\oplus j}(l,\mu_l)},
$$
where $\oplus$ denotes addition modulo two.

### A perturbation using all four words

Use a separate perturbation of the original product kernel with oriented
means
$$
 v+\epsilon g,\qquad
 g=U_{ly}-d_{ly}(x)(v-q_{ly}),\qquad
 s=\kappa(2+e_y+e_z).                                            \tag{8}
$$
The $U_{ly}$ are now the second set of velocities in the certificate,
and $d_{ly}$ are linear. Write $V'$ for this perturbed observation.
We prove that given $(G',X_1,X_2,Y_1)$ the perturbed law is close
to the product with oriented means $q_{ly}+\epsilon U_{ly}$.

At the stated conditioning $m$ and $q=q_{ly}$ are fixed at each
site. A mixture over the other parent row has some mean $a$ between
the two possible values of $v$. Its velocity is
$U_{ly}-d_{ly}(x)(a-q)$. The derivative of its divergence to the
simultaneously shifted reference $q+\epsilon U_{ly}$ is
$$
 (a-q)(h(a)-h(q))\big[U_{ly}R(a,q)-d_{ly}(x)\big],\qquad
 R(a,q)=\frac1{a-q}-\frac1{(h(a)-h(q))(1-q^2)}.                  \tag{9}
$$
Set $R(q,q)=q/(1-q^2)$ by continuity. The function $R$ is
nondecreasing in $a$, since
$(a-q)^2/[(1-a^2)(1-q^2)]=\sinh^2(h(a)-h(q))\ge(h(a)-h(q))^2$.
The certificate verifies the bracket is uniformly strictly negative
for every such mixture. For small positive $\epsilon$ the same sign
persists by compactness. Indeed, in the shifted coordinate the affine
slope is $-d_{ly}/(1-\epsilon d_{ly})$ and the velocity at the new
reference is still $U_{ly}$. Integration gives divergence contraction.
Replacing coordinates one at a time as in Section 4 proves the claim,
using the old triple product approximation. Applying (4) to these two
triple products then shows
$$
 H(V'\mid G',X_1)=H(V\mid G',X_1)+o(M).
$$

With $B=(G',X_1)$, use the chain rule once more, now for the two
parents. The baseline has $I(Y_1;Y_2\mid B,V)=o(M)$ and the perturbed
conditional information is nonnegative. The resulting upper bound
on the change of $H(V\mid B,Y_1,Y_2)$ is the sum of the changes of
$H(V\mid B,Y_j)$ plus $o(M)$. Use the old edge reference products for
the new cross entropies. Their two oriented fields add to $s$, giving
$$
 \frac{H(V'\mid B,Y_1,Y_2)-H(V\mid B,Y_1,Y_2)}M
       \le -\epsilon E[gs]+o(1).                                \tag{10}
$$

For the same entropy difference telescope over the sites in an arbitrary
fixed order. At step $i$ the other outputs have earlier sites perturbed
and later sites unperturbed, conditionally independent given all four
words and $G'$. Let $\mathcal H_i$ contain $B,Y_1,Y_2,i$ and these
other outputs. Their law is unchanged during that step. Set
$b=E[v\mid\mathcal H_i]$ in the orientation already known to
$\mathcal H_i$. The two conditional means are $b$ and
$b+\epsilon E[g\mid\mathcal H_i]$. Taylor's formula gives the left
side of (10) as $-\epsilon E[g h(b)]+O(\epsilon^2)$ uniformly.
Hence on taking the length limit then $\epsilon\downarrow0$, any
corresponding subsequential limit satisfies
$$
 E[g(s-h(b))]\le0,\qquad
 E[j_{yz}(b)(v-b)]=0                                           \tag{11}
$$
for every continuous $j_{yz}$, the equality already holding at
finite length. This $b$ is precisely an allowed refinement in (7).
The law of the original site variables does not change in the
telescoping comparison. One may take compact subsequential limits
first for each fixed $\epsilon$ and then as $\epsilon\downarrow0$.
All inequalities, the moment equalities and (6) pass to these limits by
continuity. No equality of the refined and unrefined means is needed.

## 7. Rational separation

The arrays at the start of [score_quad.py](score_quad.py) are part of
the certificate. Divide each raw integer by $10^8$. The entries of
$U$ use the array U_RAW, with $U_{11}$ fixed exactly by the first
equality in (4). The scalar multiplier $\beta$ uses W_RAW, and
$s_0,s_1,s_2,A_l,B_l^*$ use S_RAW, A_RAW, B_RAW. The arrays D_RAW
and K_RAW are Bernstein coefficients in $x$ of degrees one and five
for $d_{ly}$ and $K_{lyz}$ respectively. J_RAW specifies $j_{yz}$
of degree four in the affine coordinate mapping the indicated interval
of $b$ to $[0,1]$. Those intervals are
$$
 [0.26,0.92]\ (00),\quad [-0.27,0.77]\ (01,10),\quad
 [-0.68,0.43]\ (11).
$$
They contain the full possible ranges of $v$ for the corresponding
parent signs, hence also of the refined averages $b$. The verifier checks
these inclusions by monotonicity of $v$ in $m$.

For every $l,y,z$, $x\in[0,1]$ and $b$ in its stated interval the
following inequalities hold, where $q^0=q^0_{yz}$ and all functions
use the orientation of Section 6.
$$
 \begin{aligned}
 &\Psi(v)+\Psi(q^0)+(v-q^0)\Psi'(q^0)-2\Psi(b)\\
 &\qquad+2g(s-h(b))-j_{yz}(b)(v-b)\ \ge\ K_{lyz}(x),
 \end{aligned}                                                   \tag{12}
$$

$$
 \sum_{y,z}P_{yz}(l,m)K_{lyz}(x)+\beta B_l(m)
       \ \ge\ A_l+B_l^*(m-\mu_l).                               \tag{13}
$$
Take expectations in (12). By the refined (7) and (11) the left side
is at most zero. By (5), $\beta\ge0$, (6), (13) and (3) the right
side has expectation at least
$$
 \sum_l p_l A_l=\frac{174112587}{5147500000000}>\frac3{100000}.
$$
This contradiction excludes every sequence approaching $C_0$.
If the capacity equalled $C_0$, a diagonal choice of protocols of rates
tending to the supremum and errors tending to zero would give such a
sequence. The strict converse follows.

### Verification on continuous domains

The verifier uses rational arithmetic throughout. The following error
bounds justify the polynomial reductions.

1. For constant arguments of $h$, reduce the positive ratio
   $(1+|a|)/(1-|a|)$ by powers of two to $y\in[1,2]$. Half the
   logarithm of $y$ is $h((y-1)/(y+1))$. Its first 35 odd powers in
   the usual series have tail at most $3^{-71}(9/8)/71$. Rounding
   each half-log down to a multiple of $10^{-31}$ and using at most
   six powers of two gives absolute error below $10^{-28}$.
   The endpoint signs in (4) are tested with $10^{-6}$ slack for
   both choices of velocities. The coefficient (9) uses an outward
   shift of $10^{-26}$ on the difference of the two fields, with a
   separate exact check at equality. Its dependence on this difference
   is increasing away from zero, and nonzero denominators are checked
   before the shift. On each dyadic $x$ interval, monotonicity in
   (9) and monotonicity of $v$ in $m$ and the second parent row bound
   $U_{ly}R$ from above. The minimum of linear $d_{ly}$ is at an
   endpoint. Recursion stops only on a strict margin above $10^{-6}$.
2. Multiply (13) by $1-m^2$. For (12) put
   $T=(q_{ly}+q_{lz})/(1+q_{ly}q_{lz})$, write
   $v=(T-m)/(1-Tm)$ and multiply by $1-Tm$. Both factors are
   positive. Use $h(v)=h(q_{ly})+h(q_{lz})-h(m)$.
   Each variable field $h(a)$ on an interval of center $c_*$ and
   half-width $d_*$ is expanded through degree 24 at its center,
   splitting the interval until $z_*=d_* /(1-|c_*|)\le0.43$.
   The two log series defining $h$ give remainder at most
   $z_*^{25}/(25(1-z_*))$, below $10^{-9}$ including the constant
   approximation. In (12) the variable-field coefficients after
   multiplication have total absolute value at most
   $2(2+4+6)=24$, using $|w|,|\tau|,|d_{ly}|,|U_{ly}|\le1$,
   $|g|\le3$. For (13) the corresponding bound is $4$ since
   $\beta<2$. Constant-field errors are negligible even with a
   coefficient sum of $100$, which follows directly from the same
   bounds, $|q^0|,|\mu_l|<0.8$ and $|s|\le4|\kappa|$.
   The verifier subtracts $10^{-6}$ from each scaled polynomial
   before proving positivity.
3. Convert to Bernstein form on each unit interval, using the
   coefficient $\binom{i}{j}/\binom{d}{j}$ for the monomial $x^j$
   at degree $d$ and index $i\ge j$, zero otherwise. For two variables
   use products of these basis changes. Each contribution is rounded
   down after multiplication by $10^{18}$. Subdivide at midpoints by
   de Casteljau averaging with downward rounding. This preserves
   lower bounds on every coefficient because all averaging weights
   are nonnegative. Positive lower coefficients imply positivity on
   the entire closed box by the Bernstein partition of unity.
   The recorded run covers every box and both aggregate intervals.

The certificate is independent of any optimization routine that may
have been used to locate these coefficients.
