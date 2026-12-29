# Secret-Key Generation in a Binary Satellite Model

**ChatGPT and LemuSakuya** · Research manuscript · Revised 30 December 2026

[Main paper (PDF)](paper/main.pdf) · [Supplementary proofs (PDF)](paper/supplement.pdf) · [LaTeX sources](paper/) · [Reproduction script](verify.py)

A fair bit passes through three independent binary symmetric channels with crossover probabilities $1/5$, $1/5$ and $3/20$. Alice and Bob can exchange authenticated public messages, use private randomness and choose arbitrarily many rounds. The passive observer receives the third output and the entire discussion. There is no initial shared key. The rate is measured in secret bits per independent source triple, using vanishing disagreement and total variation secrecy.

## Result and scope

Theorem 8.1 gives the following bounds in bits per source triple, with $C_0=I(X;Y\mid Z)$.

$$
\frac{181117565335083927085}{10^{22}}\ \le C_{\rm SK}\ \le C_0-2^{-740\,000\,000}.
$$

**The exact capacity remains unresolved.** The construction achieves a lower endpoint of $0.0181117565335083927085$. The upper endpoint still agrees with $C_0=0.0343913087009891016155\ldots$ to every displayed digit. This working paper has not undergone independent peer review.

The [30 December checkpoint](revision/README.md) lists the changes, proof dependencies and verification scope. Sections 1–7 retain the initial bounds and Section 8 establishes the revised interval.

| Question | Where to look |
|---|---|
| What is the baseline? | Section 1 evaluates the conditional mutual information and a two-round public parity scheme giving $0.00839617095719\ldots$. |
| How is the initial lower bound achieved? | Sections 2–3 and the [construction](lower/fourfold.md) specify the parity comparisons, their disclosure costs and one joint extraction. |
| How is equality excluded? | Sections 4–6 develop the posterior draws and a continuous [four-vertex certificate](proof/field_square.py). |
| How is the initial gap obtained? | Section 7 and [Part II of the supplement](alternative/modulus.md) propagate finite errors using a [second certificate](alternative/score-quad.md) with [exactly zero drift](alternative/margins.md). |

Section 8 uses a [revised construction](revision/lower/refinement.md) and a [new scale estimate](revision/entropy/capped-bound.md). The certificates use different coefficients. In particular, the positive intercepts of the scalar inequalities are auxiliary quantities. Neither intercept can be subtracted from the key rate. The finite error estimates are essential for the explicit bound.

## Reproduction

Use Python 3.10 or later with assertions enabled. All computations use the standard library and files in this repository. From the repository root, run

~~~sh
python3 -B revision/replay.py --audit
python3 -B revision/replay.py --full
python3 -B verify.py
python3 -B verify.py --full
~~~

The first command checks the revised construction structure, the new converse and two independent arithmetic checks. The second recomputes both stages of the revised lower bound. See [the revision notes](revision/README.md) for the distinction between the staged calculation and a fresh replay.

For the original certificates, the third command enumerates the source, encloses the two reference rates, checks both mixed schedules and their supply margins, checks the rounding of the recorded contributions, and replays all four converse programs. The fourth command additionally recomputes the lower bound from the source law and [two finite schedules](lower/rules.json). An isolated lower-bound run took about 26 minutes using up to three workers. The [construction guide](lower/README.md) lists the individual computations and their proofs. The [recorded output](lower/fourfold.txt) contains intermediate enclosures.

The checks use rational arithmetic and directed integer bounds. They verify the finite calculations underlying the arguments. The information-theoretic reductions and coding theorems are mathematical proofs in the paper. This repository contains no machine formalization of those proofs.

To rebuild the two PDFs, use a LaTeX distribution with pdfLaTeX and latexmk.

~~~sh
cd paper
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error supplement.tex
~~~

## Primary references

The model and classical converse are in [Maurer (1993)](https://crypto.ethz.ch/publications/files/Maurer93a.pdf). The numerical comparison uses one protocol in [Jost, Maurer and Ribeiro (2018)](https://crypto.ethz.ch/publications/files/JoMaRi18.pdf). The [2022 parity-bit scheme](https://doi.org/10.1109/ISIT50566.2022.9834762) provides related context for the treatment of redundancy. The comparison does not claim optimality over the literature.
