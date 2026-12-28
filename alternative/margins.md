# Scalar margins for the finite-modulus argument

The [alternative certificate](score-quad.md) satisfies the scalar hypotheses of the
[finite error analysis](modulus.md), with $\zeta=10^{-10}$. The verification below concerns
the scalar inputs of that implication. Its margin has no direct
interpretation as a key rate.

Run `python3 -I -B margins.py` in this directory. The
[checker](margins.py) imports [score_quad.py](score_quad.py) and
repeats every continuous-domain check. The [reference output](margins.txt)
uses only integers and fractions.

## Conventions and drift

Use index 0 for sign $+1$, index 1 for $-1$, and $e_j=1-2j$. For the comparison below use the following auxiliary notation.
$$
 \ell=e_l,\quad y=e_i,\quad z=e_j,\quad
 g_{\ell y}=U_{li},\quad d_{\ell y}(m)=d_{li}(x),\quad
 J_{yz}(t)=j_{ij}(t),\quad \omega=\beta,
 \qquad x=\frac{m-q_{l1}}{q_{l0}-q_{l1}}.
$$
The right sides use the alternative certificate. Its $\Psi$, $B_l$,
$B_l^*$ and $R$ are respectively $L_{yz}$, $\mathcal P_\ell$,
the affine slope $B_\ell$ and the divided difference $C$.
The full velocity denoted by $g$ in (8) of the alternative certificate
is $a$ in the finite-modulus hypothesis. The centers, rates, penalty
weights, targets and intercepts are identical.

Let $f$ be the one-copy sign law of the source. Direct enumeration
of the two-child star, using reflection, gives
$$
 \lambda_{li}=2\sum_{s=\pm1}
 \frac{f(1,e_i,s)f(e_l,e_i,s)}{(1+r e_i s)/4}.
$$
The checker verifies this formula against each entry of XZ, and
checks the conditional mean obtained by inserting $s$ into the
numerator and dividing the sum by $\lambda_{li}$ against $q_{li}$.
The column masses are $p=(1+c)/2$ and $1-p$.
Thus the means $\bar g_y$ use exactly the required row weights.
The last entry of $U$ is corrected in rational arithmetic so that
$p\bar g_++(1-p)\bar g_-=0$. Also $\bar g_+<-\zeta$.
The four quantities
$$
 g_{\ell y}\big(h(q_{\ell y})-h(a_y)\big)
    -(q_{\ell y}-a_y)\bar g_y/(1-a_y^2),\qquad a_y=k(1+y),
$$
are at most $-15829813447/500000000000$ after allowing for
the field approximation error. The analogous bridge margin is at
least $112357/50000000000$. The monotone divided-difference check
in Section 7 of the alternative certificate gives
$d_{\ell y}(m)-g_{\ell y}C(v,q)>10^{-6}$ uniformly, including
the removable singularity at $v=q$.

## Compact domains and lower estimates

The rates are nonnegative with sum one, $0<\omega<2$, and the
odd centers have magnitude below $0.8$. Each interval BOUNDS lies in
$[-0.92,0.92]$ and contains both children rows over the entire
$m$ range by monotonicity of $v$ and endpoint checks. Every $J$ is
a continuous polynomial of degree at most four in its rescaled
interval coordinate, and each $d$ is affine in $x$. The Bernstein
partition of unity bounds $|J|$ by the largest absolute coefficient,
$159732363/50000000<4$. The remaining quantities subject to the
$10^3$ bound have magnitude below two.

Write $\widehat K_{\ell yz}(m)$ for the degree-five polynomial
$K_{lij}(x)$ of the alternative certificate. In its (12) the left
side is precisely the expression minimized in the finite-modulus
hypothesis. That inequality holds for every $t$ in the specified
interval. Therefore $K_{\ell yz}(m)\ge\widehat K_{\ell yz}(m)$
for the exact minimum $K$. The nonnegative weights $P_{ij}(l,m)$
are exactly $w_{\ell yz}(m)$. Applying (13) gives the required
affine lower estimates, with
$$
 \sum_\ell P_\ell A_\ell
   =\frac{174112587}{5147500000000}>\frac{3}{100000}>\zeta.
$$

For clarity, both polynomial checks retain a uniform margin even
after accounting for the logarithms. The checker subtracts $10^{-6}$
after multiplying by $1-Tm$ in (12) and $1-m^2$ in (13), with
$T=(q_{li}+q_{lj})/(1+q_{li}q_{lj})$. Both factors lie in $(0,2]$.
The approximation errors per variable and constant field are below
$10^{-9}$ and $10^{-28}$ respectively. In (12), $|a|\le3$, and
the coefficient sum for the variable fields after scaling is at most
$2(2+4+6)=24$. The two row fields, the center field after combining
its tangent terms, and $h(\alpha)=2\kappa$ contribute at most
$8+4+24=36$ in absolute coefficient sum. In (13) the corresponding
bounds are 4 and 12 by the displayed penalty formula. Thus the slack
in each unscaled inequality is greater than
$$
 \tfrac12\big(10^{-6}-24\cdot10^{-9}-100\cdot10^{-28}\big)
       >4\cdot10^{-7}>\zeta.
$$
These estimates concern the full closed domains. The rational
Bernstein subdivision verifies positivity after reserving this error,
without relying on samples of the domains.
