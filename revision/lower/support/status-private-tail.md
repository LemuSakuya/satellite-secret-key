# Private translation of the final repetition bit

## A shift that preserves the previous answers

Given row 15 and the two tested Alice values, the four-bit word
lies in a translate of $\{0,15\}$. The two possible word
discrepancies are also $0,15$. Use a fresh private coin with
probability $\eta=28261/10^8$ of one per such leaf. Alice adds
the same coin to all four bits of her final word before the
last one-way reconciliation. The three earlier rows have even
weight, so they are unchanged. No new flag is sent.

In the joint entropy calculation condition on all earlier tested
values including the matched representatives where applicable.
Remove the known offsets and the common coset translation.
Write $X$ for the residual bit. It is fair, and Bob's corresponding
bit is $X\oplus D$ with independent error probability
$$
                         p=\frac{32^8}{68^8+32^8}.
$$
On $D=0$ the eight aligned readings are independent binary
symmetric observations of $X$ with crossover $13/68$.
On $D=1$ all eight are independently fair. The one-way stage
does not announce $D$. A specified ordered observation vector
at Hamming distance $j$ from the eight copies of $X$ has
conditional probability
$$
                       v_j=\frac{55^{8-j}13^j+16^8}{68^8+32^8}.
$$
After the shift the word is still fair. The observer's two
likelihoods become the corresponding mixtures of $v_j$ and
$v_{8-j}$, and Bob's error probability is $p+(1-2p)\eta$.
Thus the final contribution changes from $G(0)$ to $G(\eta)$, where
$$
 G(u)=\sum_{j=0}^8 {8\choose j}\frac{v_j+v_{8-j}}{2}
 h_2\left(\frac{(1-u)v_j+u v_{8-j}}{v_j+v_{8-j}}\right)
         -h_2\big(p+(1-2p)u\big).
$$
Earlier targets and disclosure costs are unaffected because
the original observations, the terminal event and all earlier
tests are unchanged. Bob's final bin length is chosen for the
new bit. As in the original calculation these conditional
experiments factor across the leaves given the preceding
absolute target values. The new coin is independent across
quartets and independent of those values.
