# Selecting a scale using the remaining three-word penalty

The [nested bound](../root/nested-bound.md) uses a fixed lower
bound on the separation at every density. A larger separation is
available when the two-leaf posterior will become more variable
at a finer scale. Charging the actual increase at each step gives
the following strengthening, still in bits per independent source triple,
\[
 \boxed{C_{\rm SK}\le I(X;Y\mid Z)-2^{-10^{21}}.}
\]
All information quantities in the proof below use natural logarithms.
The arithmetic is checked by [verify_weighted.py](verify_weighted.py)
with [recorded output](verify_weighted.txt).

## A weighted telescoping inequality

Let \(B\ge h\ge1\) be integers and let
\(D_0\le D_1\le\cdots\le D_B\). Set \(R_j=D_B-D_j\). For \(a,g>0\)
some \(0\le j\le B-h\) satisfies
\[
 \frac{D_{j+h}-D_j}{(a+gR_j)^2}
        \le\frac{h}{(B-h+1)ag}.                                 \tag{1}
\]
Indeed the left side is bounded by the integral of
\((a+gx)^{-2}\) from \(R_{j+h}\) to \(R_j\). Grouping indices
by their residue modulo \(h\) gives \(h\) disjoint-interval sums,
each at most the integral over \([0,\infty)\), namely \(1/(ag)\).
The minimum is at most the average.

## Application to the posterior

Use the construction and notation in Sections 1–3 of the
[single-restriction proof](../root/one-mask.md) with
\[
 B=3\cdot10^{20},\quad \beta=2^{-(B+1000)},\quad
 \epsilon=1/25000,\quad d=10^{-100}.
\]
Assume \(e_*\le 2^{-10^{21}}\le\beta^3\) for a finite protocol.
The same first-draw bounds as in Section 1 of the nested bound apply
since \(3(B+1000)<10^{21}\). In particular the projection, recovery
and class-moment errors have the same bound \(d\) at every density
down to \(2^{-B}\).

For density \(\lambda_j=2^{-j}\) let \(m_j\) be the frozen mean at
a uniformly weighted retained site, as in the
[nested-erasure lemma](nested-erasure.md). Write
\[
 D_j=[D_s(m_j\Vert\mu_\ell)],\qquad
 R_j=D_B-D_j,\qquad \Delta_j=D_{j+h}-D_j.
\]
The brackets are the site averages at the respective densities.
The cross entropy against \(B(\mu_\ell)\) in the first-leaf
orientation is the same at every density. Thus
\(D_j=\mathrm{constant}-f'(\lambda_j)\) and the sequence is
nondecreasing. Its last value is at most \(.000673\) by the
dispersion bound in Section 1 of the nested bound. In particular
\(0\le R_j\le .000673\).

For clarity, couple the means by fixing the uniform test index and
using common independent uniform marks on all other sites, retaining
those with mark at most \(\lambda_j\). The exposed observations then
form an increasing sequence of data sets. Including all the marks
does not change the posterior, because conditional on the mask
they do not further restrict the original variables. In this
coupling \(m_j\) is the conditional expectation of \(m_B\)
given the coarser data, always including the two leaves and the
index. The divergence chain rule gives
\([D_s(m_B\Vert m_j)]=R_j\). The curvature bound of Section 3 of
the single-restriction proof is \(J_\ell''(t)\ge1.52931/(1-t^2)\)
on the row interval. The conditional mean identity cancels the
linear Taylor term at \(m_j\). Therefore the penalty at density
\(\lambda_j\) satisfies
\[
 \begin{split}
 [J_\ell(m_j)]&\le[J_\ell(m_B)]-1.52931R_j\\
              &\le .04\epsilon+10^{-38}-1.52931R_j.              \tag{2}
 \end{split}
\]
The subtraction uses the actual \(D_B\), not its numerical upper bound.

Choose \(h=37\), \(\theta=2^{-h}\), \(a=.000030\), \(g=2.35\).
Use (1) to fix a deterministic scale \(j\) with
\[
 \sqrt{\Delta_j}<4.19\cdot10^{-8}(a+gR_j),\qquad
                    \Delta_j<5\cdot10^{-21}.                     \tag{3}
\]
At this scale apply the nested-erasure lemma. Its \(\Delta\)
equals \(\Delta_j\). The extra independent thinning does not
change (2), including its \(R_j\) term. The scalar table error
is at most \(33\Delta_j<2\cdot10^{-19}\).

## Cost in the two-channel comparison

All subsequent channels and reference laws are those in Section 2
of the nested bound, using the [fixed-weight transfer](fixed-transfer.md).
Let \(U\) be the tested output, \(O\) its product regeneration and
\(O^B\) the second test channel. Write \(D_*\le2.34\Delta_j\)
for the normalized full-row divergence and set
\[
 u=\sqrt{D_*/2}\le1.082\sqrt{\Delta_j},\qquad
 \rho=\frac{d+.694\theta}{1-\theta}.
\]
The regeneration costs at most \(u\) in normalized Hamming distance.
All full conditional sign means of the tested and regenerated
channels used in entropy continuity have magnitude at most \(.93\),
also when labels are dropped. A sign flip changes a log likelihood
by at most \(2\operatorname{atanh}(.93)<3.4\). Thus the normalized
cost of coupling two such output entropies is at most \(3.4\)
times the distance. For recovery entropies and product divergences
one can use \(6.8\) times the distance. The auxiliary optimizer in
the transfer is used only to glue couplings.

It follows that the initial conditional informations \(j_1,j_2\)
of the [direct comparison](../network/direct-comparison.md) are each
at most \(\rho+6.8u\). Its two edge divergences are each at most
\(d/(1-\theta)+6.8u\). At the first leaf the change from the
first triple product reference to \(O^B\) costs at most \(112u\)
in normalized distance since \(\sqrt{12501}<112\). The three
further couplings and the original one-leaf coupling cost in total
at most \(4\sqrt d\), using \(\sqrt{d/(2(1-\theta))}\le\sqrt d\).
The effective reset on the first leaf increases the entropy of its
reference. Hence
\[
 h_{X_1}(O)-h_{X_1}(O^B)\le3.4(113u+4\sqrt d).
\]
The positive terms of the charge in the direct comparison now obey
\[
 E_0\le3\rho+816u+10^{-47},\qquad
       816u/\epsilon<.93(a+gR_j).                                \tag{4}
\]
Here \(816=6.8(7+113)\). The term \(10^{-47}\) covers
\(4d/(1-\theta)+27.2\sqrt d\).

## Contradiction

The multiplier of the three-word penalty is \(1.544454490\), and
\(1.544454490\cdot1.52931>g\). Applying the same continuous scalar
certificate as in the nested bound, now using (2)–(4), yields
\[
 \begin{split}
 .00003837
 &<\sum_\ell p_\ell a_\ell\\
 &\le \frac{3\rho+10^{-47}}{\epsilon}+.93(a+gR_j)
      +.116\epsilon+1.545(.04\epsilon+10^{-38})\\
 &\hspace{3em}{}-gR_j+100\cdot2\cdot10^{-19}+10d\\
 &<.0000375.
 \end{split}
\]
The last bound uses \(.93(a+gR_j)-gR_j\le a\).
This contradiction excludes the assumed finite deficit.
Truncation, the reliability and secrecy limits, and conversion from
nats to bits proceed exactly as in Section 5 of the single-restriction
proof. The bound quantifies the strict separation. Its displayed
decimal upper endpoint is still indistinguishable from the
conditional mutual information.
