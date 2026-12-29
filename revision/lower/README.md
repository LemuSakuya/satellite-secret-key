# Joint status comparisons for a binary satellite source

[Final construction](refinement.md) · [First-stage proof](fourfold.md) · [Last-discrepancy proof](support/terminal.md) · [Verifier](verify.py) · [Record](verified.txt) · [Changes](CHANGES.md)

A fair bit passes through independent binary symmetric channels to Alice,
Bob and a passive observer, with crossover probabilities
$(1/5,1/5,3/20)$. The parties have unlimited authenticated public
discussion. The construction gives
$$
 C_{\rm SK}\ge \frac{181117565335083927085}{10^{22}}=0.0181117565335083927085
$$
secret bits per independent original triple. The rate is asymptotic.
The exact capacity remains unresolved.

## Reproduction

Copy this directory alone. With Python 3.10 or later and assertions
enabled, run the following commands in the copy.

~~~sh
python3 -E -S -B quick.py
python3 -E -S -B -u verify.py > replay.txt
diff -u verified.txt replay.txt
~~~

The [first command](quick.py) checks the source law, the mask
factorizations, all three schedules, interval logarithms, grouped
likelihoods and conversion quotas. It also compares auxiliary
polynomial coefficients with direct pattern enumeration through
length ten. The second computes the full rate from scratch using two
worker processes by default. Append `--workers 1` to `verify.py`
for a sequential evaluation. The third command is an optional
byte-for-byte comparison. Removing the stored record leaves both
computation commands usable.

The main command first runs [fourfold.py](fourfold.py) in a fresh
interpreter and streams the generated record into memory. It then
uses [refine.py](refine.py) to apply the additional quotas and
recompute the affected upper comparisons. The intermediate
[record](fourfold.txt) can be reproduced separately with
`python3 -E -S -B -u fourfold.py`. The two stages each print a
combined lower bound. The last one includes the full refinement.

The program uses the standard library. Its two data inputs are
[rules.json](rules.json) and [four_sixteen.json](four_sixteen.json).
Together they specify three finite split schedules.
No previous channel prices, rate estimates or network resources
are read. The source-to-rate arithmetic uses rational numbers
and outward integer bounds. The recorded run completed in stages. Its individual-profile
calculation was followed by the matched and refined calculations
using the directed interface. The expected last line is

~~~text
Combined lower bound 0.0181117565335083927085
~~~

This is a computational verification of the finite estimates in the
proof. The coding and joint-secrecy arguments are given in the text.
The program does not simulate individual secret keys.

## How the rate changes

The schedule retains the matching rules and the separate private-flip
continuation of the earlier four-input and eight-input construction.
The [first stage](fourfold.md) determines how the supporting
procedures fit together. The [second stage](refinement.md)
specifies every subsequent change. Earlier component budgets
in the support notes do not enter the computation.

* Section 2 factors overlapping mask observations into sums and
  repeated readings, then charges the resulting coded questions.
* Section 3 allows finite recursion at selected coded rows, including
  the rows of packets with unequal priors.
* Section 4 adds an eight-input alternative at crossed mask 10.
  It reserves a specified singleton credit internally and charges
  only the remaining increment at the parent.
* Sections 5 and 6 count the clean positions opened by the actual
  joint packets and keep disjoint supplies for the three odd quotas.
* Section 6 reprices the assigned open-even inputs by their final
  witness classes. It includes aligned readings from two or three
  distinct peers, and [selective reporting](support/terminal.md)
  pays explicitly for the newly revealed discrepancy information.
* Sections 7 and 8 justify the joint extraction, finite arithmetic,
  normalization and final sum.

The second stage uses an eight-input test for unassigned odd
representatives and allows a further representative peer in joint
packets. In a quartet whose two half parities are already known
directly, it may trade the remaining comparison for two independent
half inputs. A four-by-sixteen mixed schedule also reassigns a
fraction of the words whose first value becomes directly known
during the protocol. The quotas adapt to the actual numbers of
open words. They provide enough partners for every remaining
reserved comparison without needing the first-stage priority order.
[Sections 3 and 4](refinement.md#3-exact-conversion-quotas) derive
a uniform payment for this change and prove that all increases
and deductions sum to the budget of one joint protocol.

## Computation map

| Quantity | Implementation | Supporting argument |
|---|---|---|
| Physical input, renewal counts and frequencies | [source.py](source.py), [quartets.py](quartets.py), [combined.py](combined.py) | [Matching](support/combined.md), [conditional experiments](support/levels.md) |
| Eight-input masks and their channel factorization | [cube.py](cube.py), [factor.py](factor.py) | [Section 2](fourfold.md#2-open-even-quartets) |
| Four-input calls and finite recursion | [intersect.py](intersect.py) | [Section 3](fourfold.md#3-four-input-comparisons-with-different-priors) |
| Paired trees, switched representatives and lower observations | [whole.py](whole.py), [substitute.py](substitute.py), [crossed.py](crossed.py), [minority.py](minority.py), [chain_price.py](chain_price.py) | [Matched comparisons](support/whole.md), [replacement identity](support/switched-representatives.md), [crossed masks](support/generation-crossed.md), [relative minority](support/generation-odd.md) |
| Regrouped quartets and mask 10 | [parity_match.py](parity_match.py), [relay.py](relay.py), [tenth.py](tenth.py) | [Regrouped observations](support/generation-relay.md), [Section 4](fourfold.md#4-which-lower-tests-are-used) |
| Joint payments and 16 crossed observation laws | [packet.py](packet.py), [peer_rows.py](peer_rows.py), [crossed_jobs.py](crossed_jobs.py) | [Section 5](fourfold.md#5-discussion-order-and-charging-across-levels), [peer observations](support/cue-status.md) |
| Mixed prices, last discrepancy and quotas | [residual.py](residual.py), [pool.py](pool.py), [mixed.py](mixed.py), [tail.py](tail.py) | [Section 6](fourfold.md#6-guaranteed-supplies-and-final-allocation), [mixed cancellation](support/pool-adaptive.md), [terminal credit](support/terminal.md) |
| Adaptive residuals, ordinary prices and auxiliary status blocks | [adaptive.py](adaptive.py), [auxiliary.py](auxiliary.py), [pricing.py](pricing.py) | [Residuals](support/adaptive-residual.md), [pooled recursion](support/pooled-status.md), [adaptive choices](support/adaptive-status.md), [Bernstein bounds](support/bernstein-status.md) |
| Directed numbers, reconciliation and extraction | [arithmetic.py](arithmetic.py), [fourfold.py](fourfold.py) | [Integer bounds](fourfold.md#8-integer-bounds-and-final-rate), [private translation](support/status-private-tail.md), [independence](support/proof-audit-whole.md), [coding](support/coding.md) |
| Additional quotas and final recomputation | [verify.py](verify.py), [refine.py](refine.py) | [Conversion argument](refinement.md), [directed interface](refinement.md#6-interface-between-the-two-calculations) |
