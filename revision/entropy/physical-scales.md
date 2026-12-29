# Charging the projected divergences to increases in the bridge penalty

For the binary satellite source and unrestricted discussion, the
following finite bound follows from the [new scalar certificate](../root/sharp.md)
and [physical perturbation](../mixture/physical-projection.md):
\[
 \boxed{ C_{\rm SK}\le I(X;Y\mid Z)-2^{-2\,400\,000\,000} }
\]
in bits per original triple. This estimate uses the eight intervals in
<code>KTABLE</code> from [projection.py](../mixture/projection.py).
Two improvements are important. The full conditional squared error can
be charged directly to the increase of the bridge penalty. Moreover,
the cost of an error depends on both center signs and the frozen prior.
Averaging this cost with the actual posterior probabilities improves
the uniform projection bound.

## Setup

Use natural logarithms. Write \(H=\operatorname{atanh}\), and denote
the three-word penalty of the new witness by \(\mathcal J_\ell\), to
distinguish it from the polynomial \(J_{yz}\) at the mixed history.
All multipliers are already included in the weights
\(w_\ell\) of \(\mathcal J_\ell\).
Set
\[
 B=795\,000\,000,\quad h=60,\quad\theta=2^{-h},\quad
 \epsilon=10^{-10},\quad d=10^{-100}.
\]
Assume \(e_*\le2^{-2\,400\,000\,000}\) for a finite protocol.
With \(\beta=2^{-(B+1000)}\), this is at most \(\beta^3\).
The initial estimates of the [nested proof](../root/nested-bound.md)
therefore apply through the first regeneration. All inherited
projection, recovery and moment costs are at most \(d\) on each
independent restriction of density \(2^{-j}\) for \(0\le j\le B\).

Use the same nested coupling at the uniform site as in
[weighted-scales.md](weighted-scales.md). Its means \(m_j\)
are the conditional expectations of \(xV_i\) given the leaves, the
common label and the exposed complement at density \(2^{-j}\).
They form a martingale when the complements increase. Define
\[
 P_j=[\mathcal J_\ell(m_j)],\quad R_j=P_B-P_j,\quad
 L_j=P_{j+h}-P_j=R_j-R_{j+h}.
\]
Only \(0\le j\le B-h\) is used when \(j+h\) occurs.
The bridge estimate gives \(P_B\le\epsilon+10^{-37}\).
By the tangent at \(\mu_\ell\) and the class moment estimates,
\[
 P_0\ge -p_+w_+(\mu_+-\rho_+)
                   (2H(r)-H(\mu_+))-10^{-34}.
\]
The positive term after the minus sign is below \(.001514324\).
Convexity now gives
\[
    0\le R_j\le K=.00151433,\qquad
    P_j\le\epsilon+10^{-37}-R_j.                                \tag{1}
\]

At each starting scale \(j\) apply the [nested-erasure experiment](nested-erasure.md).
For this section \(m=m_j\) is the frozen prior and \(b=m_{j+h}\)
is the full prior given all other tested signs and the two leaves.
In particular \(b\) is not the mixed-history mean in the scalar
certificate. Write
\[
 \mathcal T_\ell(t)=w_\ell(t-\rho_\ell)H(t),\quad
 B_\ell(b,m)=\mathcal T_\ell(b)-\mathcal T_\ell(m)
                    -\mathcal T_\ell'(m)(b-m).
\]
The difference \(\mathcal J_\ell-\mathcal T_\ell\) is affine.
Conditional expectation therefore gives
\[
 [B_\ell(b,m)]=L_j,\qquad
 2.25\Delta_j=2.25[D_s(b\Vert m)]\le L_j .                      \tag{2}
\]
The last step uses the certified curvature
\(\mathcal T_\ell''(t)\ge2.25/(1-t^2)\).

## A posterior square estimate

Keep the notation \(p_{yz},v_{yz},q_y,\pi_y\) of the nested-erasure
lemma. At fixed \(\ell,b,m\) write \(W_{yz}\ge0\) for a table of
weights. We use two inequalities of the form
\[
 \sum_{y,z} p_{yz}(b) W_{yz}\{v_{yz}(b)-v_{yz}(m)\}^2
                          \le M B_\ell(b,m).                     \tag{3}
\]
The first uses \(W_{yz}=1\), \(M=.861\). The second uses the four
upper coefficients for the relevant interval of \(m\) from
<code>KTABLE</code> and \(M=1\,810\,000\). These weights correspond
to the projection multipliers \(132000,612\). The second estimate
uses the coefficient for each actual sign pair before averaging.

Here are the rational checks of (3). Both sides vanish at equality.
After division by \((b-m)^2\), the left side becomes
\[
 \frac{1}{1-b^2}\sum_{y,z}
  \pi_y(b)\pi_z(b)W_{yz}
  \frac{(1-q_y^2)^2(1-q_z^2)^2}
       {D_{yz}(b)D_{yz}(m)^2},\qquad
 D_{yz}(u)=1+q_yq_z-u(q_y+q_z).                                  \tag{4}
\]
Indeed \(v_{yz}(t)=(q_y+q_z-t(1+q_yq_z))/D_{yz}(t)\), and one
factor \(D_{yz}(b)\) cancels against \(p_{yz}(b)\).
The denominator \(D_{yz}\) is strictly positive on the row range.

On a rectangle in \(b,m\), bound each fraction in (4) above using
the smaller endpoint denominator in each argument. Let \(A_{yz}\)
be the resulting coefficient including the weight. The remaining
ratio is at most the maximum of
\[
            \frac{\sum_{y,z}A_{yz}\pi_y(s)\pi_z(t)}{1-st}
\]
over the four ordered pairs of endpoints \(s,t\) of the \(b\)
interval. To see this, take two independent copies of a random
endpoint with mean \(b\). The numerator and denominator average to
the corresponding quantities at \(s=t=b\), and all denominators
are positive.

For the right side of (3), the ratio
\(B_\ell(b,m)/(b-m)^2\) equals the average of
\[
       F_\ell(t)=\frac{\mathcal T_\ell''(t)}2
                =w_\ell\frac{1-\rho_\ell t}{(1-t^2)^2}
\]
at \(t=m+s(b-m)\) under density \(2(1-s)\) on \([0,1]\).
The function is convex because \(2F_\ell/w_\ell\) is the sum of
\[
 \frac{1-\rho_\ell}{2}
       \left(\frac1{(1-t)^2}+\frac1{1-t}\right)
 \quad\text{and}\quad
 \frac{1+\rho_\ell}{2}
       \left(\frac1{(1+t)^2}+\frac1{1+t}\right).
\]
Use conditional Jensen on 24 equal subintervals in \(s\), with
their exact masses and means. In the positive leaf class \(F_\ell\)
is increasing throughout the row interval since
\(4t-\rho_\ell(1+3t^2)>0\) at both endpoints and this quadratic
is concave. Use the lower endpoint of each resulting \(t\) interval.
In the other class bound the numerator below at the larger \(t\)
and the denominator above at the point closest to zero. All these
operations involve only rational numbers. The verifier bisects
both variables until the upper bound on (4) is below \(M\) times
the lower bound on the right-hand ratio. This proves (3) over the
closed rectangles, including the endpoints of each weight interval.

## Use in the physical perturbation

At fixed \(G,L,U_{-i},i\), the two center signs have law \(p_{yz}(b)\)
and the full conditional mean at given \(G,F,U_{-i},i\) is
\(v_{yz}(b)\). Hence the first case of (3) bounds the mean square
of the full conditional error by \(.861 L_j\). The second case bounds
its weighted square by \(1\,810\,000 L_j\).
The weights are known given \(G,F,i\), because the interval is
selected by \(m\), and the two center signs are also known there.
When the other signs are independently perturbed conditional on
the words, the new residual is the conditional expectation of the
old one, times a number of magnitude at most one. Conditional Jensen
therefore transfers both estimates to the histories used in the
physical comparison.

Consequently, in (2) of the physical perturbation proof the term
\(5400000\cdot4.68\Delta_j\) can be replaced by \(1\,810\,000 L_j\).
The factor \(4.68\Delta_j\) inside the square root can be replaced
by \(.861 L_j\). The separate term \(3000\Delta_j\) is at most
\((3000/2.25)L_j\). These changes only affect the two Jensen
estimates and the final arithmetic. The term from the initial
second divergence still has multiplier \(612\) or less, and
the initial first divergence is zero.

By the certificate intercept \(\sum_\ell p_\ell A_\ell>.00005032188\),
the class moment errors at most \(d\), and (1), at every starting
scale we would have
\[
               a+R_j\le u\sqrt{L_j}+cL_j,                        \tag{5}
\]
where
\[
   a=.00005029,\quad u=1.671,\quad c=2\cdot1\,810\,000+1334 .
\]
Indeed \(u>1.8\sqrt{.861}\), \(1334>3000/2.25\), and the
scale-independent expenses are at most
\[
 \frac{3(d+.694\theta)+(4+2\cdot612)d}
      {(1-\theta)\epsilon}
      +101\epsilon+10^{-35}+10^{-37}+10d
               < 2.82\cdot10^{-8}.
\]
In particular the increase in the left side from \(R_j\) is kept
throughout the scale selection.

## Integrated count of possible scales

Let \(s(r)>0\) solve \(u s+c s^2=a+r\).
By (5), \(L_j/s(R_j)^2\ge1\). Since \(s\) increases, this last
ratio is at most the integral of \(s(r)^{-2}\) from \(R_{j+h}\)
to \(R_j\). Sum by residues modulo \(h\) to obtain
\[
 B-h+1\le h\int_0^K\frac{dr}{s(r)^2}
  =h\left[
       u\left(\frac1{s(0)}-\frac1{s(K)}\right)
       +2c\ln\frac{s(K)}{s(0)}\right].                            \tag{6}
\]
The change of variables is \(dr=(u+2cs)\,ds\).
The right side is less than \(792\,728\,073\), contradicting
\(B=795\,000\,000\). For an outward bound the verifier rounds
the smaller square root in the quadratic formula down and the
larger one up. It uses \(\ln(y/x)=2H((y-x)/(y+x))\) and the
rational field enclosure of the scalar verifier.

This proves the finite deficit exclusion. Truncation, reliability,
secrecy and the conversion to bits are the same as in the first
nested argument. The separation does not resolve the exact capacity.

## Verification

The new checks are [verify_penalty.py](verify_penalty.py) for the
unweighted posterior square and
[verify_physical_scales.py](verify_physical_scales.py) for the
state-dependent table, scale-independent errors and integral.
Run both with <code>python3 -I -B</code> after separately checking
the scalar and projection data. Recorded outputs are
[the unweighted check](verify_penalty.txt) and
[the integrated calculation](verify_physical_scales.txt).
