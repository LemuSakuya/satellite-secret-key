# Aligning the minority positions in a pair of odd quartets

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## A relative location

If $\Theta=1$ there are no further announcements within the pair.
If $\Theta=0$, translate each Alice word $X_i$ to the even code
and apply the same translation to Bob's word $Y_i$.
The two discrepancies $D_i=X_i+Y_i$ have odd parity. They are
independent, with probabilities proportional to
$$
       m(d)=4624^{4-|d|}1024^{|d|},\qquad |d|\in\{1,3\}.
$$
The words $X_i$ are independent uniform even words and are
independent of $A,D_1,D_2$. Use binary arithmetic for words and
write $Gx=(3x,5x)$ for the two inner products with masks 3 and
5. The columns of $G$, interpreted as two-bit integers with the
first bit least significant, are $3,1,2,0$. Thus $Gd$ is the
column label of the unique minority position of the bits in $d$,
at either weight one or weight three.

Both parties publicly send the two bits of their respective
$G(X_1+X_2)$ and $G(Y_1+Y_2)$. Their difference is
$f=GD_1+GD_2$. Use the permutation of the four positions that
adds $f$ to each column label, and apply it to the second quartet,
including its observations for the calculation. It leaves $Gx$
unchanged at even words and adds $f$ to $Gx$ at odd words.
It preserves the distribution of either discrepancy. Thus the
law at each fixed $f$ becomes the law at zero relative label.
The individual positions of the two minorities have not been
announced. The absolute Alice answer is uniform independently of
the discrepancies. Hereafter all variables refer to the permuted
coordinates.

Now $GD_1=GD_2$ and $D_1+D_2$ is either zero or the all-ones word.
Let $J$ indicate the latter case. The label of a discrepancy is
uniform independently of its weight. It follows that
$$
 \Pr(J=1)=2r(1-r),\qquad
 r=\Pr(|D_i|=3)=\frac{1024^2}{4624^2+1024^2}=\frac{4096}{87617}.
$$
In both cases retain $L=X_{1,0}+X_{2,0}$ and test it against
$Y_{1,0}+Y_{2,0}=L+J$ by a single
[binary status call](bernstein-status.md). Given the public
Alice answer, $L$ is fair independently of $J$ and $A$. Indeed
parity, the two rows of $G$, and the first bit are a basis of
the four-bit linear forms. $X_1+X_2$ is uniform on the two words
consistent with its public parity and rows of $G$. The new joint
target is the representative, augmented by $L$ on upper success.

## Likelihoods and direct charges

At $\Theta=0$ write $n_i$ for the first observer error word and
$t_i$ for the XOR of the two error words in quartet $i$ after
alignment with the true pair parities. Correcting the second
observation by the known offsets gives the first readings
$y_i=X_i+n_i$ and the two observed tie vectors $t_i+A\mathbf 1$.
Use $H=15$ as a binary row and take $b$ to be the last bit of $t_1$.
Define
$$
 \begin{aligned}
 T&=(t_1+b\mathbf1,\ t_2+b\mathbf1,\ Hn_1,\ Hn_2,\ G(n_1+n_2)),\\
 N&=n_{1,0}+n_{2,0}.
 \end{aligned}
$$
The observations and direct answers give $T,A+b,L+N$.
Conversely these determine the observed ties and the whole
word $y_1+y_2$ because its parity, $G$ values and first bit
are fixed. The remaining reading $y_1$ is uniform on its known
parity coset even given the two target values and the noises.
This uses the uniformity of $X_1$ given $X_1+X_2$.
Hence no information for this calculation is lost by using
$(T,A+b,L+N)$.

The joint conditional entropy at upper success before the two
status costs is
$$
                 V=H(T,b,N\mid J)-H(T\mid J).
$$
This follows since $(A,L)$ consists of two independent fair
bits independent of the noise data and $J$. A table row at a
given $T,J$ contains four masses $u,v,x,y$ in order
$(b,N)=(0,0),(0,1),(1,0),(1,1)$. The representative likelihood
pair is $(u+v,x+y)$. The likelihood pair for $L$ is
$(u+x,v+y)$ when the representative is hidden and the two pairs
$(u,v)$ and $(x,y)$ when its value is directly known. All these
statements allow a known flip derived from the observed data.
For the lower call compute the channels separately at both
values of $J$. For the upper call retain $J$ as an observation
label at upper success. At $\Theta=1$ use both original odd
quartet likelihoods with only the two initial parity checks
from [the earlier calculation](matched-quartets.md).

The [integer calculation](../minority.py) uses the two local
ordered error counts for every position. It loops over odd
$d_1$ and sets $d_2=d_1+J\mathbf1$. Writing $M$ for the sum of
$m(d)$ over odd words, the combined table for a fixed relative
label has total $M^2/4$. The two subtotals, the permutation
identities and the two discrepancy probabilities are all checked.

Let $F_0,F_1$ be the lower charges with the representative hidden
and directly known, respectively. The representative charge $B$
uses the [public-answer credit](public-status.md) with amount at
most $[F_0-F_1]_+$. Use separate lower queues according to that
availability flag and the relative label. In the joint entropy
bound first condition on the direct rows and all final discrepancies,
then charge the direct answers of the representative call, and
finally those of the lower calls. The row decisions depend on
the upper discrepancy but not on the actual representative value.
No call requires $J$ before it is learned. The flags depend only
on upper discrepancy data, so the lower law at upper success is
unchanged by the flag. The same separate-address argument as in
the [even tree](generation-crossed.md) allows these conditional
charges, with all compressed bins paid at full length. There
are finitely many addresses at fixed coding depth. The
[finite-trial proof](coding.md) therefore handles tail
blocks, coding errors, final reconciliation and hashing.
