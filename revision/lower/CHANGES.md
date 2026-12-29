# Construction changes and verification scope

All numbers use one independent original output triple as the unit.
The earlier manuscript value is included for comparison. No step of
the revised computation reads a result from that manuscript.

| Protocol | Lower endpoint | Increase over preceding row |
|---|---:|---:|
| Earlier four-input and eight-input manuscript | 0.0180724134664912857974 | — |
| [Revised mixed and crossed comparisons](fourfold.md) | 0.0181035432588071273428 | 0.0000311297923158415454 |
| [Conversion and representative refinements](refinement.md) | 0.0181117565335083927085 | 0.0000082132747012653657 |

The total improvement over the manuscript is 0.0000393430670171069111 bits per
original triple. The two increments compare complete joint budgets.
They do not attribute the entire gain to any one local price.

## First stage

* Overlapping masks are factored into XORs and aligned repeated
  observations. Nested comparisons use depth three on the selected
  four-input questions, including packets with unequal priors.
* Eight alternatives at the crossed mask 10 reserve a rational
  singleton credit internally. The outer stage deducts just the
  incremental credit on guaranteed direct singletons.
* The two joint packet schedules are mandatory at their assigned
  addresses. Counting their actual guaranteed representative
  openings increases the open even stock.
* The ordinary mixed schedule now includes selective reporting
  of the final discrepancy. Its entropy debit is charged explicitly.
  The first comparison is repriced using the final witness class,
  including two new classes with repeated aligned observations.

## Second stage

* Remaining odd representatives use the eight-input procedure.
  Unmarked representatives can use a same-type peer inside a
  cross-level packet, subject to the same-status restriction.
* An eligible known first answer permits replacing a $B$ input
  by two independent $C$ inputs. Variable quotas account for
  actual open words and for both newly produced and displaced
  $C$ inputs.
* A fixed schedule of four $B$ and sixteen $C$ uses all assigned
  actual singleton classes. The reserved first comparison is
  recomputed with a full allocation to each potential $B$, and
  only the quotas proved feasible are executed.

## Computation

The [quick checks](quick.py) compare interval logarithms with
exact rational partial sums and upper remainders. They also
test singleton and fractional likelihood mixtures, compare
integer auxiliary coefficient tables with direct enumeration
through size ten, and check the conversion identities at all
corners of the supply rectangle.

The [full command](verify.py) computes both stages from the
source parameters and three split schedules. It propagates
upper charges and lower rewards at the interface. It does
not read either stored transcript. The [first record](fourfold.txt)
and [complete record](verified.txt) expose the intermediate
prices and the six final contributions in each stage.

This verification concerns finite arithmetic. The assumptions
on public communication, the conditional entropy arguments,
the coding theorem and the order of limits are specified in
the proofs. The result gives no equality with the unrestricted
secret-key capacity.
