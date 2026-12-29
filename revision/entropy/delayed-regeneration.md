# Regenerating the star only after choosing a density

The [physical scale argument](physical-scales.md) works with an
initial finite deficit of \(2^{-2(B+2000)}\) at \(B\) dyadic scales.
In particular the same proof with \(B=795\,000\,000\) excludes
\(e_*\le2^{-1\,600\,000\,000}\). The change is to compute the
posterior martingale on the original star, regenerate only the
selected restriction, and then transfer the penalty by a conditional
information estimate. This lemma can also be used with fewer
scales when sharper projection estimates are available.

## First draw and conditional coupling

Set \(\beta=2^{-(B+2000)}\), assume \(e_*\le\beta^2\), and smooth
the original observer with correlation \(1-\beta\). Denote the
resulting word by \(V\). Draw the two leaves independently given
\(W,Y,V\), as in Section 2 of the
[single-restriction proof](../root/one-mask.md). Keep this actual
\(V\) for now. Write \(L=(X_1,X_2)\), \(x=X_{1i}\),
\(\ell=xX_{2i}\), \(y=xY_i\) in the sign convention used there.
The reference for the star, conditional on its three words, has
physical means \(xq_{\ell y}\).

The starting output divergences are at most \(50\beta^2\), and
the joint recovery entropy is at most \(10^6\beta\), in units
normalized by the original length. Each single branch with \(V\)
is exactly the smoothed original branch. Its conditional products
and recovery bounds transfer from the original word at cost at
most \(4\beta\) each, by coupling at distance \(\beta/2\) and
the bounded log likelihood estimate. Thus the recovery of all
three words with \(W,V\) costs at most \(3\cdot10^6\beta\).
The scalar first-draw variation error before regeneration is at
most \(5500\sqrt\beta\). These statements require no regeneration.

The first-draw estimate (3) in the single-restriction proof holds
before dropping any later signs. More explicitly, with \(v_s\)
its smoothed reference in the orientation by the original center
and \(s=1-\beta\),
\[
 n^{-1}\sum_i \mathbb E D_s\big(
     \mathbb E[Y_i V_i\mid W,L,Y,V_{-i}]\Vert v_s\big)
                         \le 450\beta .                            \tag{1}
\]
Indeed the prior divergence divided by \(1-s\) is at most
\(50\beta\) and the field calculation costs a factor \(9\).
The distance in means between the smoothed and unsmoothed rows
is at most \(9\beta\). In particular
\[
 n^{-1}\sum_i\mathbb E\left|
  \mathbb E[xV_i\mid W,L,Y,V_{-i}]-q_{\ell y}\right|
                       \le 30\sqrt\beta+9\beta.                   \tag{2}
\]
The full conditional means at the first draw are bounded by
\(\tanh(2H(\alpha))<.92\) in magnitude, since the two branch
fields and the prior field all lie between zero and \(H(\alpha)\)
in the center orientation.

Let \(R\) be independent Bernoulli at density
\(\lambda\ge2^{-B}\), and write \(G_0=(W,R,V_{R^c})\).
For this mask alone regenerate \(V'_R\) by the unsmoothed
product given \(G_0,L,Y\). To couple \(V_R,V'_R\) first expand
the full product divergence at the smoothed reference on \(R^c\)
and then \(R\). The full divergence is bounded by (1) after
dropping later signs. The expected divergence on \(R\), normalized
by \(n\lambda\), is at most \(450\beta/\lambda\).
Sequential coupling, followed by changing the reference means,
costs at most
\[
 \eta=17\cdot 2^{-1000}
 \ >\ 15\sqrt{\beta/\lambda}+4.5\beta
\]
in normalized expected Hamming distance. Apply the single-branch
costs on the original star to \(R\) by dividing by \(\lambda\),
then transfer to \(V'_R\) at cost at most \(8\eta\).
The resulting projection and recovery bounds are at most
\(d=10^{-100}\). The relative sign table before regeneration is
unchanged in site average by independent restriction, and after
regeneration its error increases by at most \(\eta\). The class
and first-moment errors are again below \(d\).

## A common martingale for the separate regenerations

Use the nested independent uniform marks from the
[weighted-scale argument](weighted-scales.md). At density
\(2^{-j}\) define
\[
                 m_j=\mathbb E[q_{\ell y}\mid G_0,L,i].
\]
The exposed complement in \(G_0\) always comes from the original
word \(V\). These \(m_j\) are a martingale since they condition
the same variable \(q_{\ell y}\) on increasing data. For the
separately regenerated word at this density they are exactly the
conditional means of \(xV'_i\) given \(G_0,L,i\). The bridge
inequality, moments and exact star channel therefore hold for
each of these \(m_j\), with the same costs as in (1) of the
physical scale argument. In particular its \(P_j,R_j,L_j\)
are valid with these new definitions. The regenerated words at
distinct densities need never be coupled to each other.

## Controlling the second prior

Fix a starting scale \(j\) and the coupling at that restriction.
Write \(E\) for the binary difference pattern between \(V_R\)
and \(V'_R\). Its conditional entropy given \(G_0,L\), normalized
by \(n\lambda\), is at most the binary entropy of \(\eta\)
by subadditivity and concavity. This is bounded by
\(2\sqrt\eta<10^{-140}\).

Use \(h=60,\theta=2^{-h}\) and thin \(R\) to a test set \(S\)
by erasing each retained sign independently with probability \(u\).
Before fixing \(u\) consider
\[
 I(u)=(n\lambda)^{-1}I(E;V_S\mid G_0,L,S).
\]
Differentiating by toggling each inclusion gives
\[
 -I'(u)=
 \left[I(E;V_i\mid G_0,L,S,V_{S\setminus\{i\}},i)\right]_u,        \tag{3}
\]
where the right side averages conditional information at a tested
site with normalization \(n\lambda(1-u)\). Equivalently, each
site of \(R\) is counted once, with the other sites thinned
independently. This is why there is no \(1-u\) factor in (3).
Since \(0\le I(u)\le10^{-140}\), some deterministic
\(u\in[\theta,1.1\theta]\) gives a right side at most
\(10^{-140}/(.1\theta)\). Select such a value for the chosen
starting scale.

At a tested site use the data sets
\[
 \begin{split}
 \mathcal H&=(G_0,L,S,V_{S\setminus\{i\}},i),\\
 \mathcal H'&=(G_0,L,S,V'_{S\setminus\{i\}},i).
 \end{split}
\]
The data \((\mathcal H,E)\) determine \(\mathcal H'\).
Put \(\tilde b=\mathbb E[q_{\ell y}\mid\mathcal H]\) and
\(b'=\mathbb E[xV'_i\mid\mathcal H']\). The latter is the
actual full prior in the second posterior experiment on the
regenerated word. We have
\[
 \begin{split}
 \left[\left|b'-\mathbb E[\tilde b\mid\mathcal H']\right|\right]_u
 &\le\left[\left|\mathbb E[xV'_i\mid\mathcal H,E]-\tilde b\right|\right]_u\\
 &\le 2\eta+\sqrt{2\cdot10^{-140}/(.1\theta)}
                         +30\sqrt\beta+9\beta <10^{-58}.           \tag{4}
 \end{split}
\]
The first term changes the tested sign, the second uses Pinsker
and (3) to remove the difference pattern in the conditioning of
\(xV_i\), and the last two terms are (2) after conditional averaging.
Equation (2) still uses its original normalization because membership
in \(R\) and then \(S\) is independent of the original experiment.
In applying the first term, thinning is independent of the fixed
coupling even though that coupling used the mask \(R\).

The means compared on the left of (4) lie in the two-row interval.
The derivative of \(\mathcal J_\ell\) has magnitude below \(10\)
there, by the formula for \(\mathcal T_\ell\) and the tangent
subtraction at \(\mu_\ell\). By (4) and conditional Jensen,
\[
 [\mathcal J_\ell(b')]_u
       \le [\mathcal J_\ell(\tilde b)]_u+10^{-57}
       \le P_{j+h}+10^{-57}.                                    \tag{5}
\]
For the last step the remaining unobserved other positions in
\(\mathcal H\) have independent density \(2^{-j}u\), which is
at least \(2^{-(j+h)}\). The extra division of the observed
positions into exposed and tested ones carries no further information
about \(q_{\ell y}\). Thus, by nested sampling and Jensen, the
original martingale at \(j+h\) gives at least as large an averaged
penalty. This comparison never identifies the two different words'
posteriors by pointwise closeness of their histories.

## Final budget

After the thinning, \(m_j\) still uses only the exposed complement.
Consequently the actual bridge increment for the second posterior
draw is at most \(L_j+10^{-57}\) by (5). The cost of this correction
in (5) of the physical scale proof is below \(10^{-27}\), since
\(u_{\rm coeff}=1.671\), \(c<4\cdot10^6\) and the square root is
subadditive. The erased fraction can be as high as \(1.1\theta\)
in the single-branch recovery and edge costs. The total
scale-independent expense is then below \(3\cdot10^{-8}\), which
still permits \(a=.00005029\). All other constants and the scale
integral are unchanged. With \(B=795\,000\,000\), the assumption
\(e_*\le2^{-1\,600\,000\,000}\) implies \(e_*\le\beta^2\), giving
the advertised improvement. The
[arithmetic check](verify_delayed.py) has [recorded output](verify_delayed.txt).
