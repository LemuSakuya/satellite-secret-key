# Changing the continuation after a directly recovered representative

## Conditional replacement lemma

Let $D$ consist of all upper activation information, reported
upper discrepancies and public seeds. Write $R=(R_i)$ for the
representatives and $U$ for the upper direct status answers.
Compressed bins will be charged by length separately. Suppose
that, at fixed $D$, $U$ is a function of $R$. A set $M=M(D)$
of positions is chosen before any lower tests are made.
Require that $R_M$ be a function of $D,U$.

Let $O_i$ contain the physical readings and the ordinary public
data of the lower experiment of cell $i$, including the complete
reported lower discrepancy event. Include no lower compressed
bits or direct status answers in $O_i$. Suppose that given
$D,R$ these observations have a product law
$\prod_i Q_i(O_i\mid D,R_i)$. Keep every channel outside $M$
unchanged. At $i\in M$ replace $Q_i$ by any other local channel
with the same factorization. Denote the new observations by $O'$.
Then
$$
 \boxed{\displaystyle
 H(R\mid D,U,O')=H(R\mid D,U,O)
      =H(R_{M^c}\mid D,U,O_{M^c}).}                              \tag{1}
$$
Indeed at fixed $D,U$ the vector $R_M$ is known, so the outputs
indexed by $M$ are independent of $R_{M^c},O_{M^c}$. The remaining
joint law is unchanged. This proves both equalities. Since
$H(U\mid R,D)=0$, the identity can also be written
$$
 H(R\mid D,O')-H(U\mid D,O')
   =H(R\mid D,O)-H(U\mid D,O).                                  \tag{2}
$$
Neither of the two individual terms need be unchanged. A direct
charge computed using the old channel does not by itself upper
bound the charge at the new one.

Suppose the ordinary lower events used here are fixed by local
test trees, independently of how the parties code their answers.
In particular the tree used after switching is decided by $D$
alone. In the joint secret target, place $R$ first in the entropy
chain. Its conditional entropy after the upper direct answers is
unchanged by (1). Estimate that term in the old experiment,
including any virtual observations and corrections needed for
adaptive cancellation. Now condition the lower target entropies
on $R$. The switched positions use their new conditional budgets.
Keep the lower prices for the other positions only if all of
their retained peer readings are still available. In particular
no switched member may occur in their final retained XOR evidence.
For the disclosure of their status answers keep the actual
available observations and drop unnecessary constraints by the
chain rule. All compressed bins keep their length charges.
