# Can the v6 arithmetic PIR proof be reused?

**Decision, 14 December 2026.** Prioritize a check of perfect three-party distributed point functions with prescribed cyclic prime-power outputs. The most discriminating test is $\mathbb Z/2^s$ with $2\le s\le a^2$, where $n=\lceil\log_2(N+1)\rceil$ and $a=\lceil\log_2(n+2)\rceil$. Require a **uniform polynomial-time evaluation algorithm** in domain size $N$, fixed-length fair coins, perfect privacy of each key, and exact additive reconstruction. The working argument gives the candidate bound

$$
\log_2(\text{maximum key length in bits})=O(a^2\log(a+2)).
$$

A direct construction using only the long probes of [Wang, §§8–10](https://hexagonmath.org/pdf/2612.01306v1) and the [BPP three-key split](https://arxiv.org/pdf/2612.15483v1) gives a derived $O(a^3)$ comparator in precisely this model. The shorter construction depends on replacing a finite nonperiodic table by a periodic one. This lets one party evaluate its own share without learning a cut determined by another party's masks. The useful v6 ingredients are adjugate elimination and integer-valued binomial interpolation. The choice of two complementary address moduli and the final Bézout combination are unnecessary for a single prescribed prime power. The Laurent rank input and the support recursion come from the newer paper.

**Reason for the time requirement.** If only key size is counted, a different lift of [Bhattacharyya's binary prefix](https://hexagonmath.org/pdf/2612.01538v1) already yields $O(a^2)$ log key length for $s\le a$, including modulus four. I do not have a polynomial-time evaluator for that lift. A size-only claim at modulus four would therefore be a poor target. The observed distinction is between available upper bounds. No lower bound separates the models.

**Dropped route.** The all-field, zero-error, $O(a^2)$ log-communication PIR problem remains worthwhile. Applying independent integer filters to the scalar moments of the fast large-characteristic construction fails uniformly in characteristic two. This obstruction survives arbitrary scalar extensions and changing the interpolation nodes within that interface. It does not exclude a different recursion.

## Evidence and reading order

| Note | What to check |
|---|---|
| [01. Original mechanism and exact filter criterion](01-mechanism.md) | Fixed v6 PDF, the two sample multipliers, complementary sieves, sampling, the newer preprint, a necessary and sufficient fixed-degree test |
| [02. Targets and primary literature](02-targets.md) | Comparisons by model, a Frobenius obstruction, a privacy counterexample and a necessary period test |
| [03. Periodic interpolation](03-periodic.md) | Unit extraction in a translated Laurent minor, nilpotent terms, the period bound, and the independent role of Vandermonde rank |
| [04. Reduction to three keys](04-three-party.md) | Cut-free recursion, exactness, evaluation cost, individual privacy and a one-layer example |
| [05. Competing lift and uniformity](05-comparisons.md) | Why to require polynomial evaluation, and the calculation when $s$ grows up to $a^2$ |

## Reproduction and limits

From the repository root, with Python 3.10 or later and assertions enabled, run

```sh
python research/check_periodic.py
python research/check_toy_dpf.py
```

The [local test](check_periodic.py) checks the v6 node example and exact periodic equations, including 98,304 mod-4 noise/deficit cases with low-frequency cancellations. The [one-layer test](check_toy_dpf.py) checks 12,582,912 primitive combinations, including dummy targets, and verifies the permutations underlying single-key privacy. These checks are finite. The second test implements a small complete DPF with a two-bit address, not the large-parameter evaluator.

The periodic lemma has a direct argument in note 03. The asymptotic reduction and the competing lift are research deductions for independent review. The main remaining check is the ordered evaluation of the modified recursion, including the uniform running time. A faster evaluation of the competing lift could change the ranking. The primary-source search covered the cited public preprints and adjacent PIR, DPF and three-query coding work on IACR ePrint, arXiv and Hexagon. It does not establish priority or exhaust unpublished work.
