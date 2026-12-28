# Two levels of matching with a common supply of lower tests

## 1. First matching and the two streams

Use binary arithmetic and number the coordinates from the least
significant bit. A row $w$ denotes the binary inner product with
the bit mask $w$. For a raw triple, the joint probabilities of
Alice's discrepancy with Bob and her discrepancy with the observer
are the rows $(55,13)/100$ and $(16,16)/100$. Alice's bit is
uniform independently of both discrepancies.

Take disjoint pairs of samples. The two parties' pair parities
agree with probability $s=0.5648$. Call such a pair good.
Conditional on a good pair with known parity, retain its first
bit and align the second observation by that parity. Write $D$
for the first-bit discrepancy, $n$ for the first reading error
and $t$ for the XOR of the two aligned reading errors. The joint
masses of $(D,n,t)$, with column number $n+2t$, are
$$
       \frac1{5648}
       \begin{pmatrix}3025&169&715&715\\256&256&256&256\end{pmatrix}.
$$
Thus $\Pr(D=1)=64/353$. Given opposite pair parities, $D$ is fair.

For equal sizes $j=1,2$, match two groups by announcing the XORs
of their parity representatives at both terminals. On different
discrepancies disclose the representatives and pass the good
positions to the ordinary stream. On equal discrepancies retain
one representative and the public offsets to all others.
The mean cost in raw pairs and the common error probability obey
$$
 c_1=1,\quad p_1=1-s,\quad h_j=(1-p_j)^2+p_j^2,\quad
 c_{2j}=2c_j/h_j,\qquad p_{2j}=p_j^2/h_j.
$$
Use $p=p_4,c=c_4$. The number of ordinary positions per original
sample tends to $u=s/2-2(1-p)/c$. The first term counts all good
pairs. The second counts those in completed groups of four.
This count uses the stopped sum of the good-pair indicators.
Reading the next pair is decided before seeing it. The expected
cost of each attempted merge is the sum of the child costs, and a
failed attempt requires a fresh trial. These arguments permit
dependence between an attempt's length and its result.

The ordinary positions have the displayed screened law
independently given the earlier parity histories. They enter the
second matching in Section 2. Completed groups of four instead
announce the full row $H=15$ of their four first bits directly.
At row discrepancy $e$ pair completed groups in order of arrival.
Compare the two representatives as above. A mismatch gives one
open good quartet. A successful match has a common error and is
processed by the [joint procedure](whole.md).

Put $P_0=(1+(225/353)^4)/2$, $P_1=1-P_0$,
$a_e=(1-p)P_e$ and $b=p/2$. Among successfully matched pairs of
completed groups of parity $e$, the common error probability and
frequency per original sample are respectively
$$
                q_e=\frac{b^2}{a_e^2+b^2},\qquad
                m_e=\frac{a_e^2+b^2}{4c(a_e+b)}.
$$

## 2. Second matching on ordinary positions

Form quartets of ordinary positions and keep row $H$ as a new
representative. Its error is one with probability $P_1$. Merge
two singletons into a pair, then two pairs into four. A mismatch opens the representatives
and returns **all** the constituent quartets to the open stream.
An equal discrepancy retains the common error and the public
offsets. The second representative calculation
gives, for $(i,j)=(1,1),(2,2)$,
$$
 r_k=\frac{P_1^k}{P_0^k+P_1^k},\qquad
 d_1=1,\qquad d_{i+j}=\frac{d_i+d_j}{(1-r_i)(1-r_j)+r_ir_j}.
$$
Write $r=r_4$, $Q_0=1-r$, $Q_1=r$ and $\lambda=u/(4d_4)$.
A completed group of four has a fair common representative $V$
and common discrepancy $E$ of prior $r$. Its frequency is
$\lambda$. Conditional on $V,E$, each of the four words has
Alice parity $V$ and Bob parity $V+E$ after applying the public
offsets to the fourth coordinates. The discrepancy words are
independent with the screened law conditioned on parity $E$.

The frequency of open good quartets of parity $e$ is
$$
 f_e=\frac{uP_e}{4}-4\lambda Q_e+\frac{a_e b}{2c(a_e+b)} .
$$
Indeed the first two terms count ordinary quartets returned on
a failed second match. The last counts the good member on a
mismatch of completed groups. The exact check
$$
                 f_e+4\lambda Q_e+2m_e(1-q_e)=sP_e/8
$$
accounts for every good position once. A completed group that
later reveals its representative stays in its original category.
