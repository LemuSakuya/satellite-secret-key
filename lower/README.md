# Achievable key rate for a binary satellite source

[Construction and proof](fourfold.md) · [Computation](fourfold.py) · [Reference output](fourfold.txt)

A fair source bit passes through independent binary symmetric
channels to Alice, Bob and the passive observer, with crossover
probabilities $(1/5,1/5,3/20)$ respectively. Public discussion
is authenticated and unrestricted. The construction gives
$$
  C_{\rm SK}\ge \frac{180724134664912857974}{10^{22}}
       =0.0180724134664912857974
$$
secret bits per independent original triple. This is an
achievable rate. The exact capacity remains unresolved.

## Reproduce the lower bound

Copy this directory alone. In the copy, use Python 3.10 or later
with assertions enabled and run

~~~sh
python3 -B fourfold.py > replay.txt
diff -u fourfold.txt replay.txt
~~~

The only data input is [rules.json](rules.json), containing two
finite schedules for mixed calls. All imports use the standard
library and the local modules. The program reads no stored prices
or reference output. A complete isolated run took about 26 minutes,
using up to three worker processes for the nine mixed classes.
The expected last line is

~~~text
Combined lower bound 0.0180724134664912857974
~~~

All rate arithmetic uses exact rational numbers or directed integer
intervals. The program adds six unrounded terms, then rounds down
for display. An interval for a price encloses the chosen budget.
It does not assert optimality of that price. A separate floating-point
evaluation of the protocol gave 0.0180724134664943. Only the
directed calculation supplies the certified lower endpoint.

## Guide to the code and proofs

The [main proof](fourfold.md) specifies the complete protocol.
Files in the support directory describe local procedures, with
notation and purposes particular to those procedures. For choices
between them, assignment across different stages, and the total
budget, use Sections 4–8 of the main proof.

| Task | Mathematical details | Code |
|---|---|---|
| Input laws and matching frequencies | [Matching](support/combined.md), [conditional experiments](support/levels.md) | [quartets.py](quartets.py), [combined.py](combined.py) |
| Eight-input procedure and nested four-input comparisons | [Sections 2–3](fourfold.md#2-open-even-quartets) | [cube.py](cube.py), [intersect.py](intersect.py) |
| Representative charges and allowed substitutions | [Matched procedures](support/whole.md), [conditional replacement](support/switched-representatives.md) | [whole.py](whole.py), [substitute.py](substitute.py) |
| Even pairs and odd pairs | [Crossed masks](support/generation-crossed.md), [relative minority](support/generation-odd.md) | [crossed.py](crossed.py), [minority.py](minority.py), [chain_price.py](chain_price.py) |
| Matching the ordinary quartets | [Odd observations with hidden parity](support/generation-relay.md) | [parity_match.py](parity_match.py), [relay.py](relay.py) |
| Different priors in one call | [Section 5](fourfold.md#5-discussion-order-and-charging-across-levels), [peer observations](support/cue-status.md) | [packet.py](packet.py), [peer_rows.py](peer_rows.py) |
| Charges for individual and mixed calls | [Public answers](support/public-status.md), [mixed classes](support/generation-family.md), [mixed recursion](support/pool-adaptive.md) | [residual.py](residual.py), [pool.py](pool.py), [mixed.py](mixed.py) |
| Residual groups | [One informative channel](support/adaptive-residual.md), [two informative channels](support/frontier.md) | [adaptive.py](adaptive.py), [soft.py](soft.py) |
| Uniform binary status prices | [Pooled recursion](support/pooled-status.md), [adaptive choices](support/adaptive-status.md), [Bernstein coefficients](support/bernstein-status.md) | [auxiliary.py](auxiliary.py), [pricing.py](pricing.py) |
| Logarithms, interval bounds and final reconciliation | [Private translation](support/status-private-tail.md), [integer bounds](fourfold.md#8-integer-bounds-and-final-rate) | [arithmetic.py](arithmetic.py), [quartets.py](quartets.py) |
| Joint extraction and secrecy | [Independence](support/proof-audit-whole.md), [finite coding argument](support/coding.md) | [fourfold.py](fourfold.py) |

The certificate evaluates an asymptotic coding argument. It does
not simulate key generation or implement a finite-length deployment.
