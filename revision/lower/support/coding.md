# Joint decoding and extraction


For a fixed finite trial write $G$ for all retained targets, including
coded Alice test values, retained representatives and privately
translated terminal bits. Write $Z$ for the complete observer record
before the protocol. Include in $D$ all public seeds, merge outcomes,
direct ordinary checks and all *reported* discrepancies in the ideal
experiment. A report of a row discrepancy need not disclose the
physical discrepancy word of that cell. Preserve the ambiguity
between $0$ and $15$ on a full leaf until and unless the
[selective terminal procedure](terminal.md) reports that
discrepancy. For that procedure apply the information debit in
its proof before charging the new status answers.
Write $U$ for the list of direct status answers. A length budget $B$
in bits covers all bin messages including the terminal reconciliation.

A valid budget per repetition of this trial is
$$
     H(G\mid Z,D)-\sum_j H(U_j\mid O_j,D_j)-B,
     \qquad (O_j,D_j)\text{ available from }(Z,D,U_{<j}).           \tag{1}
$$
One can also use stochastic degradations of the specified observations
with independent randomness. Indeed $I(G;U\mid Z,D)\le H(U\mid Z,D)$,
and the chain rule gives the displayed upper bound on that entropy.
A reversible change of the direct answer list given $D$ is allowed.
At a given error pattern Bob's corresponding direct answers follow
from Alice's answers and the discrepancies. Only the Alice entropies
have to be charged. A single joint hash is needed for (1).

The ordering in (1) can depend on the reports in $D$. In particular
a direct row on a failure branch can enter $D$ even if the decision
to send it occurs after an earlier bin. An actual bin decoder gets
only the side information available in chronological order. For a
binary status call the receiving party can decode the other bit
from a bin against its own bit, announce the discrepancy, and thereby
allow the sending party to recover the receiving party's bit. The
ideal public discrepancy is already in $D$. A whole queue of
independent repetitions uses Slepian–Wolf coding at its conditional
entropy rate plus slack. At a call of prior $p$, the side information
consisting of the other local bit and the activation flag suffices
for a cost $h_2(p)$ per active entry. A first-error union bound over
the finite addresses couples real decoding to the ideal trial.

For completeness, in $m$ independent trials, outside vanishing
probability the point masses of the conditional joint target given
$Z^m,D^m,U^m$ are at most
$2^{-m(H(G\mid Z,D,U)-\epsilon)}$ by the conditional law of large
numbers. Truncate the other atoms before bounding the average
guessing probability. The bin transcript has at most
$2^{m(B+\epsilon)}$ possibilities, multiplying the guessing bound by
at most that factor, even when its bits are dependent. Two-universal
hashing and the discarded probability give vanishing total variation
at any strictly smaller positive rate than (1). Taking the repetition
limit for a fixed trial avoids an assumption of asymptotic independence
between queues.



## Taking limits

For fixed large numbers of completed groups and ordinary blocks,
there are finitely many queue addresses. Incomplete groups can be
opened and omitted with bounded total loss independent of the
number of initial groups. Repeat this fixed experiment independently.
Each active bin is decoded by Slepian–Wolf coding across repetitions
in the original order, with defaults at inactive positions. It is
enough to use the public activation indicator and Bob's specified
side information. An error at any step is controlled by the union
bound on the first disagreement with the ideal experiment. All
public compressed bins are charged at their full lengths before
hashing. On the iid conditional typical set the mass of each target
atom given the retained data and direct messages is at most
$2^{-m(H-\delta)}$ for $m$ repetitions and the corresponding
conditional entropy $H$. A total of $B$ public bin bits multiplies
the bound on the sum of conditional maximum joint masses by at most
$2^B$. Universal hashing therefore gives vanishing variation error
at any rate below $H-B/m$ as the slack decreases. This use of
typicality needs only independent repetitions of the finite
experiment.
