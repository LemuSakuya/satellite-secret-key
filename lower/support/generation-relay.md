# A relative minority label under a hidden common parity

## 1. Groups of four

A screened position consists of two raw samples with equal pair
parities at the two terminals, whose parity values are public.
Write $X$ for the first symbol, $D$ for its discrepancy with Bob
and $n,t$ for the first reading error and XOR of the two aligned
reading errors. Then $X$ is independent and fair. The probabilities
of $D,n,t$ in columns $n+2t$ are
$$
 \frac{1}{5648}
 \begin{pmatrix}3025&169&715&715\\256&256&256&256\end{pmatrix}.
$$
Use binary arithmetic and number coordinates from zero. A mask
denotes the inner product with its binary expansion. Set
$H=15$, $Gx=(3x,5x)$, and interpret the first component as the low bit.

Take the ordinary screened positions of frequency $u$ per input
sample from the [first matching](matched-quartets.md). Use the
parity matching rule on their four-position
words, stopping at four matched words. For $P=\Pr(HD=0)$ and
$i\in\{1,2\}$ the recurrence is
$$
 P=\frac{1+(225/353)^4}{2},\qquad
 q_i=\frac{(1-P)^i}{P^i+(1-P)^i},\quad
 d_1=1,\qquad d_{2i}=\frac{2d_i}{(1-q_i)^2+q_i^2}.
$$
Put $q=q_4=(1-P)^4/(P^4+(1-P)^4)$ and $\lambda=u/(4d_4)$.
The common parity discrepancy $E$ has probability $q$ of one.
The aligned four words obey $HX_i=V$ and $HY_i=V+E$ with a common
fair representative $V$. Given $V,E$, the four pairs of words and
their observations are independent. Each $X_i$ is uniform on its
parity class independently of $D_i=X_i+Y_i$, whose law is the
screened discrepancy law conditioned on parity $E$.

Use a status code for $V$ to make $E$ public and teach both local
parities to both terminals. We first describe the lower test trees
used before making any substitutions. At $E=0$ use the
even tree separately on
pairs of words $1,2$ and $3,4$. The observation of the representative
through the other pair now gives one independent reading on $V$.

## 2. Two words at odd discrepancy

At $E=1$ also form the same two pairs. In one pair publicly
declare $G(X_1+X_2)$ and $G(Y_1+Y_2)$, giving
$f=G(D_1+D_2)$. At an odd discrepancy word the value $Gd$ is the
column label of its minority position. The four labels are
$3,1,2,0$ in order. Let $\pi_f$ be the involution which adds $f$
to the column labels. Thus
$$
          G(\pi_f x)=Gx+fHx.
$$
Keep the bit $L=X_{1,0}+(\pi_f X_2)_0$ by a status call against
the corresponding Bob bit. Their discrepancy $J$ equals one
precisely when the two discrepancy words have different weights.
Indeed the two minority positions coincide after permuting the
second discrepancy word. Thus $D_1+\pi_f D_2$ is zero or all ones.

The location and weight of the minority are independent, and the
location is uniform. Write
$$
 r=\frac{1024^2}{4624^2+1024^2},\qquad p=2r(1-r).
$$
Each $f$ has probability $1/4$ and $\Pr(J=1\mid f)=p$.
The Alice direct answer is fair on two bits independently of all
discrepancies and $V$. Given that answer, $V$ and the discrepancy
words, $L$ is fair. For example, complementing the first Alice
word preserves all previous rows and toggles $L$.

The direct answer and the two-bit label of the sum after
permutation differ by $fV$.
Use the original coordinates in every direct row in the calculation
below. Only the new one-bit test uses the permuted coordinates.

## 3. The observation experiment

Let $n_i,t_i$ be the vectors of the screened noises. Define
$$
 T=(t_1,t_2,H(n_1+n_2),G(n_1+n_2)),\qquad
 b=Hn_1,\qquad N=n_{1,0}+(\pi_f n_2)_0.
$$
Given the direct answers and $f$, the sufficient observation
for the two targets is $(T,V+b,L+N)$. To verify this, apply
the rows $HX_1,HX_2,G(X_1+X_2),L$ to the two words of first
readings. These five linear forms are independent. The first
four are independent because $G$ has rank two on the even
subspace, and complementing the first word changes only the last
form. Complete them to a basis. The three remaining input
coordinates are uniform independently of the first five and
the noises given the discrepancies and direct values. Their
readings therefore supply no additional information. Replacing
one parity reading by the sum of the two gives the claimed form.

At fixed $f,J$ the gross conditional entropy of $L$ given $V$
is therefore
$$
              H(T,b,N\mid f,J)-H(T,b\mid f,J).
$$
Average over $f,J$ to obtain the odd quantity $\Gamma_1$ per
pair. The four likelihood masses of $(b,N)$ at each fixed
$T,f,J$ will be written $a,b',c,d$ in order $00,01,10,11$.
For the representative observation use the pair $(a+b',c+d)$,
including both $f$ and $J$ in the observation. Write $W_1$
for this binary-input channel. Its two independent copies
given the same $V$ provide the representative observation
for the group of four. For pricing $L$ use one further reading
on $V$ through the other pair. An additional likelihood pair
$(i,j)$ for $V$ gives the two orientations
$$
            (ai+cj,b'i+dj),\qquad(aj+ci,b'j+di).
$$
Any flips determined by the actual readings are known.
Use the [status price](bernstein-status.md) at prior $p$ for
each $f$, observing the two channels for $J=0,1$ separately.
The price $F_1$ is the average of these four fees.

For a direct check of the weights, let $m(d)=4624^{4-|d|}1024^{|d|}$
and let $M$ be its sum on the odd words. For each $f$ and
$J=z$, sum over $d_1$ and set
$d_2=\pi_f d_1+z\mathbf 1$. The four-mass tables have total
$M^2\Pr(J=z)/4$ before normalization. The program checks this
for all eight tables. At $f=0$ every representative likelihood
pair has equal components. At the three nonzero labels the
representative likelihood spectra coincide, and the conditional
entropy per pair is approximately $0.92898$. These checks would
fail if the permutation were applied to the direct rows while
omitting the parity term.
