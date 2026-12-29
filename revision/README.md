# Research checkpoint · 30 December 2026

**ChatGPT and LemuSakuya** · [Updated manuscript, Section 8](../paper/main.pdf#page=34) · [Previous revision](https://github.com/LemuSakuya/satellite-secret-key/tree/92734d39fff2e7c2274f007ef0ee70207ee97a95)

For the fair binary satellite source with flip probabilities $(1/5,1/5,3/20)$ and unrestricted authenticated public discussion, the current manuscript gives the interval

$$
 0.0181117565335083927085\le C_{\rm SK}\le I(X;Y\mid Z)-2^{-740\,000\,000}.
$$

Rates are in secret bits per independent source triple. **The exact capacity remains open.** The separation from $I(X;Y\mid Z)=0.0343913087009891016155\ldots$ has no effect on the displayed decimal digits. This is a research manuscript without independent peer review.

## What changed

| Construction | Lower endpoint |
|---|---:|
| Previous manuscript | 0.0180724134664912857974 |
| Revised comparisons and accounting | 0.0181035432588071273428 |
| Conversion quotas and representative peers | 0.0181117565335083927085 |

The increase over the previous manuscript is 0.0000393430670171069111 bits per triple, approximately 0.2177%. The [construction guide](lower/README.md), [schedule changes](lower/CHANGES.md) and [directed calculation](lower/verified.txt) give the two stages. In the last stage a public first-half parity permits replacing an eligible input by two separate half experiments. Accounting for the displaced continuation is essential.

The converse uses the same finite protocol reduction as Section 7 and Part II of the [original supplement](../paper/supplement.pdf). Follow the proof notes in this order.

1. [First posterior draw and normalization](root/one-mask.md) describes the initial estimates in Sections 1–2. [Nested erasures](entropy/nested-erasure.md) give the second draw and its conditional law.
2. [Continuous scalar certificate](root/sharp.md) gives the three-word penalty and the strict intercept. [Physical projection](mixture/physical-projection.md) controls the three projected divergences on the actual observation.
3. [Integrated count of scales](entropy/physical-scales.md) converts a uniform inequality into a bound on the number of scales. [Delayed regeneration](entropy/delayed-regeneration.md) keeps the martingale on the original observations.
4. [Final estimate](entropy/capped-bound.md) uses a two-variable partition and the [outward arithmetic check](entropy/verify_capped.txt). Its assumed 364,999,941 admissible starting scales exceed the computed upper bound of 361,313,931. Earlier exponents in the intermediate notes are superseded.

## Reproduction and scope

From the repository root with Python 3.10 or later and assertions enabled, run

~~~sh
python3 -B revision/replay.py --audit
python3 -B revision/replay.py --full
~~~

The first command runs the structural construction checks and the finite converse checks, then recomputes the scalar and projection bounds by two separate implementations. The second command also rebuilds both lower-bound stages from the source and the three schedules. The latter computation is substantially slower. The baseline checks remain available through [verify.py](../verify.py).

At this checkpoint the directed lower calculation completed in stages, resuming from its own exact intermediates after a rational-weight normalization fix. A separate numerical calculation agreed to within $10^{-15}$ in the final rate. The combined lower-bound entry point was not run a second time from scratch. The revised structural checks, the converse verifiers and both independent scalar and projection checks passed in the release directory. The final scale count uses the primary rational verifier. The checks cover finite arithmetic. They do not constitute a formal proof of the coding or entropy arguments.

## Where to resume

The remaining task is a matching converse and construction. The main quantitative loss arises when the small scalar separation is transferred through many posterior scales. A useful next test is to bound the cumulative error directly under sequential changes of the observation while retaining the three-word product law. No such estimate is assumed in the theorem.
