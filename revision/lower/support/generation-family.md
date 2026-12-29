# Using every class of first-row information in a two-type block

This note describes a component procedure in its local notation. The [complete construction](../fourfold.md) specifies its uses, replacements and final budget.

## Available information on a type-$B$ input

Write $A$ for the row-3 value on an open even quartet and $B$
for the row-5 value on first success. Write $C$ for the retained
bit at odd parity. Use the [witness classification](../fourfold.md#2-open-even-quartets)
based on the final directly available span. The separate $B$
price is $L_g$ under the resulting observation of class $g$.

In class 0 use no earlier answer. In class 1 the first answer is
known. In classes $2\le g\le 8$ use the shortest clean witness XOR.
Its $g-1$ other members give independent readings. The observer
can predict their XOR, which gives a reading of the first answer.
Classes 9 and 10 are the refinements of a size-two witness
in [Section 6](../fourfold.md#6-guaranteed-supplies-and-final-allocation).
They use two or three distinct clean partners as aligned repeated
readings of the same first answer.
Every reading in this calculation is based on the first success
with the eventual second-test label included. The price of the
first test includes $L_0-L_g$ as the improvement over the
baseline $L_0$. Therefore replacing $L_g$ in a mixed call does
not count that improvement twice.

Use separate queues for each class, position in the first primary
group and preceding public address, as in the earlier proof.
Thus members of the same original primary group never occur together
in the same new queue or its descendants. Conditional on the first
error patterns and designations, cell experiments before absolute
direct answers are independent. In particular the reading through
the other witness members uses independent experiments in distinct
queue entries. Two different queues can use some of the same data.
The conditional entropy chain rule bounds the direct cost of each
queue by retaining just the readings needed there, with all compressed
bins charged separately. No later membership decision uses the
value of the reading. Thus the two-type argument
applies with the extra information, including on branches with
new designations.

## Policies and finite observation alphabets

Use the second policy on class 1 and the first policy on all other
classes. The flag, parity and first-child counts are those in the
two-type recursion. In each block all eight
$B$ inputs have the same class. The type-$C$ inputs can be drawn
from any open good odd quartets with their earlier queue separations.
A class assignment is made using earlier statuses alone. Consequently
the two error probabilities remain $684204032/7676738689$ and
$4096/87617$.

The following reduction limits the number of likelihoods to
compute. At an observation of a fair bit, retain the more likely
value and the interval containing the absolute posterior sign
mean. Use $m$ equal bins on $[0,1]$ with lower endpoints included.
All channels used here have positive likelihoods, so one is not
attained. Break ties by an independent fair sign. For each
likelihood pair $(x,y)$ with $x\ge y$ of multiplicity $n$, use bin
$$
                         \left\lfloor m\frac{x-y}{x+y}\right\rfloor .
$$
Merge all pairs in one bin to $(\sum n x,\sum n y)$. Indeed the
conditional probability of the more likely value is $x/(x+y)$,
and the mass in the average is proportional to $n(x+y)$.
Symmetry under flipping the input and the corresponding observations
preserves the two orientations. This is a stochastic degradation
performed in the entropy estimate. The same protocol with the
original observations has direct entropy charges no larger than
the ones computed with the reduced observations.

Use $m=128$ for the clean $B$ observation at the start.
Build clean XOR observations one member at a time, taking all $C$
members before the $B$ members, using $m=64$ after each binary
combination. The final combination of the current observation and
the peer XOR, when enabled by a clean set of peers, uses $m=128$.
One may use different reductions of the available data in different
conditional entropy upper bounds. Only the original unreduced
channels are used when evaluating the preceding individual prices.

## Joint charges and supply of type B

For the new policy and a given class $g$ the calculation subtracts
the new joint charge from $8L_g+10L_C$, where $L_C$ is the old
individual charge on an open odd quartet before any mixing.
