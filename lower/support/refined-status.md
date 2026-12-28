# Charging status checks with all final discrepancy reports

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Using the final stopping event in the entropy charge

The following is a refinement of the joint entropy calculation in
the nested proof. Fix a selected terminal of type
$(i,I,f)$ and use its original uniform code $C$. At any test let
$D$ be the current discrepancy coset and $D_0,D_1$ the two child
cosets. Denote the coset at an eventual stopping event by $L$.
Thus the final events below child $z$ partition $D_z$. Conditional
on that child their probabilities are $r(L)/r(D_z)$, where
$r(L)=\sum_{d\in L}1024^{|d|}4624^{k-|d|}$.

For a given $L$ use the original uniform law of $X$ on $C$ before
imposing direct answer constraints. Apply the likelihood calculation
of the nested proof with discrepancy restricted to $L$. For each
tested bit on the path, this gives its conditional entropy and even
posterior moments given the observation and $L$. Average those
quantities with the displayed probabilities under each child.
On $D_1$ the bit is still completely unobserved, since translation
by the actual $d\in L$ flips the bit and preserves the observation
law. This works for any linear mask with $w\cdot d=1$.
For a coded upper class at $\Theta=0$, use the same mixture over
final events for the representative $A$. Its error-one observation
still uses the ordinary and marked partial checks as specified in
the split proof.

These are mixtures with the component label given to the observer.
There is no requirement to know a future answer during an earlier
exchange. To see this, write $\mathcal F$ for all the final error
reports, $\mathcal O$ for the observer data before direct disclosures,
and $T_j$ for the direct masks in stage $j$. In the entropy bound
the target is already conditioned on $(\mathcal O,\mathcal F)$.
The joint loss from the direct disclosures is at most
$$
 H((T_j)_j\mid\mathcal O,\mathcal F)
 \le \sum_j H(T_j\mid\mathcal O,\mathcal F).
$$
For a given stage its grouping uses only its membership list and
the earlier error reports. The original observations and errors of
the separate inputs are independent before imposing the direct and
compressed disclosures, conditional on the histories that define that
stage. In particular a coded upper group supplies just one lower
terminal. Given each test's discrepancy, the later stopping event
and the observation in that cell form one memoryless observation
of the tested bit. The law is the displayed mixture. Thus one can
retain that later event when bounding the direct charge, while
dropping other constraints. Equivalently one first calculates the
conditional direct entropy for each complete list of final events
and then averages over the events. Each tested bit is fair before
disclosure, independently of the discrepancy events. The mask
decisions of the status protocol depend only on the current test
errors. This is precisely the product observation calculation used
in the status cost proof. Compressed messages are charged separately
at their full lengths.

For the joint target, first count the upper representative entropies
conditional on the final events as just described. Then count the
tested terminal coordinates conditional also on the representatives.
For each $L$, this latter entropy is
$$
 H(t,H_Ln\mid L)-H(t,Hn\mid L)
$$
in the notation of (1) of the nested proof. Add the net one-way
surplus when the rest of the word is retained. On a leaf inherited
from a failure continuation use its fixed choice of **full** or
**drop**. At a fully successful endpoint take the positive part
of the certified raw one-way gain. This order counts the entropy of
$A$ once. In particular the change of $A$'s entropy on learning the
final events has already been incorporated in the upper term.
