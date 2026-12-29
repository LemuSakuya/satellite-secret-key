# A continuous four-word certificate with a weighted three-word penalty

All information quantities in this note use natural logarithms. Use the
three-word experiment in [the first two sections of the single-restriction
proof](one-mask.md), including the class-moment estimates (5). Below we
require errors at most \(d_*=10^{-100}\) in those estimates, the product
comparisons and the recovery bound. The normalization of a bracket is the
expected number of tested sites. Only the conditional channel given all
three words must be an exact product. The sign law of mean \(t\) is
\(B(t)\), \(H(t)=\operatorname{atanh}(t)\), and \(D_s(t\Vert u)\) is
the divergence of \(B(t)\) from \(B(u)\).

## Data and normalization

An index in the arrays \(\ell,y,z\) has value 0 for a positive sign and
1 for a negative sign. Put \(s_j=(-1)^j\). The reference orientation is
\(x=X_{1i}\). Thus \(s_\ell=xX_{2i}\), \(s_y=xY_{1i}\) and
\(s_z=xY_{2i}\) when both center words are present. Use
\[
 \begin{gathered}
 c=9/25,\quad r=21/50,\quad \alpha=21/34,\quad
 \eta=H(r),\quad \kappa=H(\alpha)/2,\quad a_y=\alpha(1-y),\\
 q_{\ell y}=\tanh\{\kappa(1+s_\ell)+(2\kappa-\eta)s_y\},\\
 P=\tfrac12(1+r^2+(c-r^2)^2/(1-r^2)),\quad
 (p_0,p_1)=(P,1-P),\quad(\mu_0,\mu_1)=(r/P,0).
 \end{gathered}
\]
At fixed \(\ell\) we abbreviate \(q_y=q_{\ell y}\). For
\(q_1\le m\le q_0\) put
\[
 \xi=\frac{m-q_1}{q_0-q_1},\quad (\pi_0,\pi_1)=(\xi,1-\xi),\quad
 \chi_{\ell y}=p_\ell\pi_y(\mu_\ell),\quad
 p_{yz}(m)=\pi_y(m)\pi_z(m)
       \left(1+\frac{(q_y-m)(q_z-m)}{1-m^2}\right).
\]
In particular \(\sum_z p_{yz}(m)=\pi_y(m)\). The prescribed weighted
mean of \(q_{\ell y}\) at fixed \(y\), with weights \(\chi_{\ell y}\),
is \(a_y\). The mean of \(a_y\) is \(r\).

The first integer in [sharp.dat](sharp.dat) is the denominator
\(10^{11}\). Divide the next 89 signed integers by it. The scalar
entries, in order, are
\[
 S_0,S_1,S_2,\ U_{00},U_{01},\ \gamma,\ W_0,W_1,R_0,\
 A_0,A_1,B_0,B_1 .
\]
Here \(W_\ell\) is a positive weight. Define
\[
 \rho_0=R_0/W_0,\quad
 \rho_1=(rW_0-PR_0)/((1-P)W_1),\qquad
 U_{1y}=\frac{\gamma(r-a_y)\sum_\ell\chi_{\ell y}
                           -\chi_{0y}U_{0y}}{\chi_{1y}},
 \quad \gamma=.001 .
\]
The remaining blocks are the Bernstein coefficients of \(d_{\ell y}\)
(degree 1, four pairs), \(j_{yz}\) (degree 4, four pairs) and
\(K_{\ell yz}\) (degree 5, eight triples). Tuples are in lexicographic
order, with each complete polynomial listed by increasing Bernstein
index. The argument of \(d\) and \(K\) is \(\xi\). The argument of \(j\)
is the affine rescaling of \(b\) from the following normalization interval
to \([0,1]\).

| \(y,z\) | Normalization interval | Interval required in the inequality |
| --- | --- | --- |
| 00 | \([.24,.94]\) | \([.24,.92]\) |
| 01, 10 | \([-.30,.80]\) | \([-.30,.80]\) |
| 11 | \([-.715,.455]\) | \([-.715,.455]\) |

For example the argument of \(j_{00}\) is \((b-.24)/.70\), even at
the right endpoint of the **required** interval. For either leaf class
\[
 v=v_{yz}(m)=\tanh\{H(q_y)+H(q_z)-H(m)\}
\]
belongs to the required interval. Indeed the map is decreasing and
the verifier checks both endpoints, with absolute value below \(.92\).
The same holds for any mixture of these rows at fixed \(y,z\).

## A finite three-word estimate

For \(W_\ell,\rho_\ell\) from the data define
\[
 \begin{split}
 T_\ell(t)&=W_\ell(t-\rho_\ell)H(t),\\
 J_\ell(t)&=T_\ell(t)-T_\ell(\mu_\ell)-T_\ell'(\mu_\ell)(t-\mu_\ell)
     -W_\ell(\rho_\ell-\mu_\ell)\{H(\mu_\ell)-\eta(1+s_\ell)\}.
 \end{split}                                                     \tag{1}
\]
The data satisfy \(\sum p_\ell W_\ell(\rho_\ell-\mu_\ell)=0\) and
\(0<\rho_\ell<1\). Direct differentiation gives
\[
 (1-t^2)J_\ell''(t)=\frac{2W_\ell(1-\rho_\ell t)}{1-t^2}
    \ge W_\ell(1+\sqrt{1-\rho_\ell^2})>2.25 .                    \tag{2}
\]
The first inequality follows by completing the square.

Let \(G\) include the retained set and exposed complement of the old
three-word observation \(V\). Write \(L=(X_1,X_2)\),
\(m=\mathbb E[xV_i\mid G,L,i]\), and let \(m'\) refine this conditional
mean by preceding retained signs in any fixed order. With
\(\epsilon=10^{-10}\) we claim
\[
 [J_\ell(m)]\le [J_\ell(m')]\le \epsilon+10^{-37},\qquad
 [D_s(m'\Vert\mu_\ell)]<.000673034 .                              \tag{3}
\]
For clarity the same symbol \(V\) denotes the retained observation here.

Independently replace \(xV_i\) by a sign with mean \(\rho_\ell\) with
probability \(\epsilon W_\ell\), then undo the orientation. At fixed
\(G,X_1,Y_1\), and site \(i\), this changes the two rows \(q_{\ell y}\)
with velocities \(f(q_{\ell y})=W_\ell(\rho_\ell-q_{\ell y})\), extended
affinely. Write \(\bar f=f(a_y)\). The check gives
\[
 f(q_{\ell y})\{H(q_{\ell y})-H(a_y)\}
          -\bar f(q_{\ell y}-a_y)/(1-a_y^2)<-9.5\cdot10^{-7}.
\]
The same test with \(U_{\ell y}\) has upper bound \(-.03\).
The constant-field enclosures below are much tighter than these
bounds. For either test the two velocities have magnitude below
\(.4\), the initial rows are separated by more than \(.4\), and both
the reference and endpoints stay within \([-.8,.8]\). At time \(t\)
insert \(q_{\ell y}+t f(q_{\ell y})\) and \(a_y+t\bar f\) in place of
the means while leaving the velocities unchanged. The derivative of
this expression is bounded in magnitude by 50 throughout the horizon,
by \(H'(v)\le 1/.36\) and \(|H''(v)|\le1.6/.36^2\).
Thus the two tests hold throughout and the affine map is invertible.

To see why this suffices, in the moving coordinate the derivative of
the divergence for a row mixture of mean \(s\) from the moving reference
of mean \(a\) is
\(G(s)=f(s)(H(s)-H(a))-f(a)(s-a)/(1-a^2)\). Its value and first
derivative vanish at \(a\). If \(f(s)=f_0+f_1s\), then
\(G''(s)=2(f_1+f_0s)/(1-s^2)^2\). The endpoint signs imply concavity
near \(a\), since otherwise convexity towards one endpoint would give
a nonnegative value there. Use the tangent through \(a\) on the concave
part and a chord to an endpoint on any remaining convex part. This
proves nonincrease for every mixture. For a whole word change the
rows one site at a time and condition first on all the other outputs.
Their law does not change in this step. The same bound applies to the
remaining conditional mixture without requiring independent input signs.

The new law at \(G,X_1,Y_1\) is therefore within normalized divergence
\(d_*\) of the shifted edge product. The two effective velocities
\(\bar f\) at \(a_0,a_1\) have opposite signs, are negative at \(a_0\)
and have weighted average zero. Thus they are also obtained by a
common reset towards \(r\) using only \(X_1\), applied to the old edge
product. This reset preserves the product at the first leaf. Applying
it to the actual observation, coupling through the two product references
as in [Section 3 of the single-restriction proof](one-mask.md), costs
at most \(4\sqrt{d_*}\) in normalized expected Hamming distance at
\(G,X_1\). At that conditioning we compare the original word with
the new word. The changed recovery cost for \(X_1\) is at most
\(d_*+32\sqrt{d_*}\) by the bounded likelihood ratios there and after
removing \(X_1\).

The entropy increase given \(G,L\) is at most the increase given
\(G,X_2\) plus the changed recovery cost. Cross entropy against the
old product at \(G,X_2\) bounds the former upper estimate by
\(\epsilon[\eta s_\ell W_\ell(m'-\rho_\ell)]+2d_*+32\sqrt{d_*}\)
including recovery. For the lower estimate, conditioning on preceding
old signs instead of preceding changed signs can only decrease each
conditional entropy given \(G,L\). The mean then moves by
\(\epsilon W_\ell(\rho_\ell-m')\). Its speed has magnitude below
\(.4\) by the two endpoint bounds. The entropy second derivative
has magnitude at most \(1/.36\), so the lower estimate is
\(\epsilon[T_\ell(m')]-\epsilon^2\).
Using the two class moments with error at most \(d_*\), \(|T_\ell'(\mu_\ell)|<100\)
and the zero weighted drift yields (3) for \(J\). The first inequality
in (3) also uses conditional Jensen. Finally (2) bounds the first
three terms in (1) below by \(2.25D_s(t\Vert\mu_\ell)\).
The mean of the subtracted constant is at most
\[
 P W_0(\mu_0-\rho_0)\{2\eta-H(\mu_0)\}+10d_*<
 .001514324+10d_*.
\]
This proves the last bound in (3). All these estimates hold at each
eligible retained density. Independent further thinning of the test
sites preserves the bracket for \(m\) as long as its conditioning
retains exactly the original exposed complement.

## Scalar inequalities for the second draw

Use \(u=U_{\ell y}\), \(e=u-d_{\ell y}(\xi)(v-q_y)\),
\(\sigma=\kappa(2+s_y+s_z)\), and put
\[
 (w,\tau,h_*)=
 \begin{cases}
 (S_0+S_1,(S_0-S_1)s_y,.66936s_y),& y=z,\\
 (S_2,0,0),&y\ne z .
 \end{cases}
\]
Define \(\Phi(t)=(wt+\tau)H(t)\) and
\(\mathcal A(v)=\Phi(v)+\Phi(h_*)+(v-h_*)\Phi'(h_*)\). The following
three inequalities hold jointly on their full closed intervals:
\[
 \begin{split}
 d_{\ell y}(\xi)-u C(v,q_y)&>.00595,                              \tag{4}\\
 \mathcal A(v)-2\Phi(b)+2e(\sigma-H(b))-(v-b)j_{yz}(b)
                          &\ge K_{\ell yz}(\xi),                 \tag{5}\\
 J_\ell(m)+\sum_{y,z}p_{yz}(m)K_{\ell yz}(\xi)
                          &\ge A_\ell+B_\ell(m-\mu_\ell),         \tag{6}\\
 \sum_\ell p_\ell A_\ell&=\frac{259031892391}{5147500000000000}
                              >.00005 .                         \tag{7}
 \end{split}
\]
Here \(C(v,q)=1/(v-q)-1/((1-q^2)(H(v)-H(q)))\) has continuous value
\(q/(1-q^2)\) at equality. Equation (4) holds for any mixture at fixed
\(\ell,y,m\). In (5), \(b\) varies independently of \(m\) within the
required interval above. When integrating (5), a conditional mean can
remove the \(j\) term only if it is the mean of \(v\) at the chosen
conditioning. The [physical comparison](../mixture/physical-projection.md)
keeps the extra residual when this identity is approximate.

## Exact verification

Run the following commands in this directory.

    python3 -I -B sharp.py
    python3 -I -B sharp.py | cmp - sharp.txt

The program performs rational operations. Its constant fields use
half the logarithm of \((1+t)/(1-t)\), reversing sign if necessary,
reducing the ratio by at most six factors of 2 and evaluating half
the logarithm of \(u\in[1,2]\) by 35 terms of the odd series with
argument \((u-1)/(u+1)\). Each truncation error is at most
\(3^{-71}(9/8)/71<10^{-34}\). Rounding each such half-log down to
a multiple of \(10^{-31}\) leaves absolute error below \(10^{-28}\)
in one returned field. For (4), write
\[
 C(v,q)=\frac{q+\mathcal L(H(v)-H(q))}{1-q^2},\qquad
 \mathcal L(t)=\coth t-1/t,\quad \mathcal L(0)=0 .
\]
The latter function is increasing because it is the derivative
of the log moment generating function of the uniform law on
\([-1,1]\). Choose the worst endpoint of \(v\) for the sign of
\(u\) on each dyadic interval of \(\xi\), and compare to the
minimum endpoint of the affine \(d\). At unequal means, the computed
difference of fields has magnitude above \(10^{-24}\); the program
moves it by \(10^{-26}\) in the required direction before taking
the reciprocal. The line segments used for the two velocities
are checked with the same constant-field precision.

For variable fields on an interval \([a,b]\), split as needed to
ensure \(z=(b-a)/(2-|a+b|)\le.43\). Expand \(H\) about the midpoint
through degree 24 using the two logarithms. The uniform remainder,
including the midpoint error, is bounded by
\(z^{25}/(25(1-z))+10^{-28}<10^{-9}\).
In (5) use \(H(v)=H(q_y)+H(q_z)-H(m)\) and multiply the difference
of the two sides by \(1-c'm\), where \(c'=(q_y+q_z)/(1+q_yq_z)\).
Then \(v(1-c'm)=c'-m\). In (6) multiply by \(1-m^2\). Both factors
are positive. A deduction of \(10^{-7}\) in each resulting polynomial
covers the approximation errors. In (5) the variable-field
coefficients have total magnitude below 24 using \(|w|,|\tau|\le1\),
\(|e|<1\), \(|v|,|b|<1\) and \(1-c'm<2\). In (6) the single
variable-field coefficient has magnitude below 3. The constant-field
coefficients in either polynomial have total magnitude below 100 by
the same bounds and \(|\mu_\ell|,|h_*|<.8\).

Convert each monomial \(x^j\) to the degree \(n\) Bernstein basis
using coefficients \(\binom{i}{j}/\binom{n}{j}\) at \(i\ge j\)
and zero elsewhere. For two variables take tensor products. Round
individual contributions **down** on the \(10^{-18}\) grid. If every
lower coefficient is positive this proves the polynomial positive
throughout the box by nonnegativity and partition of unity. Otherwise
bisect by de Casteljau subdivision, again rounding down. Averages
preserve the direction of the bounds even for negative coefficients.
Every branch terminates with strictly positive coefficients in the
recorded run. No grid interpolation, solver status or numerical
minimization is used as evidence of positivity.
