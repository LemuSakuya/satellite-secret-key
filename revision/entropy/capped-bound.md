# A finite separation from the capped projection

At crossover probabilities \((1/5,1/5,3/20)\) and with unrestricted
public discussion, the following bound holds in bits per original triple,
\[
 \boxed{ C_{\rm SK}\le I(X;Y\mid Z)-2^{-740\,000\,000}. }
\]

Use [physical-scales.md](physical-scales.md) with
[delayed regeneration](delayed-regeneration.md) and replace the
eight-interval table by the two-prior refinement in the final section
of [physical-projection.md](../mixture/physical-projection.md).
The scale count is now \(B=365\,000\,000\). As
\(2(B+2000)<740\,000\,000\), the assumed finite deficit
\(e_*\le2^{-740\,000\,000}\) suffices in the delayed argument.

In the notation of the physical projection use
\(\lambda_1=88500,\lambda_2=569\).
Its [refinement calculation](../mixture/refine_projection.py)
defines <code>KTABLE3</code>. Use 64 equally spaced subintervals in
each argument, the frozen mean \(m\) and the original full prior
\(b=b_{\rm full}\) at the second posterior draw. With these data,
(3) of the physical scale proof holds with
\[
 W_{yz}=M_{\ell yz}(m,b),\qquad M=800000 .
\]
The [exact verifier](verify_capped.py) checks the partition of both
variables, all four coefficients on each rectangle, and the same
rational comparison with the bridge curvature used in (3). The check
covers the whole closed rectangles. For the unweighted bound
\(M=.861\), retain [verify_penalty.py](verify_penalty.py).

There is a difference in the order of the two conditional expectations.
With the two-prior coefficients one must first use the convex
function of the full conditional residual in the last section of the
physical projection proof. This puts the cost at the original
unperturbed observation. Only then choose the cell of \(b\).
The resulting squared error is
\((v_{yz}(b)-v_{yz}(m))^2\), with the coefficient from that cell.
Conditional on the data defining \(b\) the sign pair has law
\(p_{yz}(b)\), so (3) applies. No Jensen step with a
\(b\)-dependent weight on a perturbed history is used.

The initial second divergence multiplier decreases from \(612\) to
\(569\), and the numerical error bounds that used \(612\) continue
to hold. The linear coefficient of \(L_j\) in (5) of the physical
scale proof is now \(c=2\cdot800000+1334\). The correction for
delayed regeneration and the enlarged range of the erasure density
are already included in [verify_delayed.py](verify_delayed.py).
The remaining constants are \(a=.00005029\), \(u=1.671\),
\(h=60\), and \(K=.00151433\).
Equation (6) now requires
\[
             B-h+1<361\,313\,931,
\]
which is impossible. This proves the stated separation after the
same limit argument. It does not specify the exact capacity.

Run <code>python3 -I -B verify_capped.py</code> for the new checks.
The [recorded result](verify_capped.txt) is in this directory.
The upstream scalar, physical projection, unweighted curvature and
delayed regeneration proofs and checks remain part of the argument.
