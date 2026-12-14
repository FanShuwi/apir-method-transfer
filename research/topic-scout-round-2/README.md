# Topic scouting, round 2

15 December 2026 · Research notes and small falsification tests

## What survived

| Problem from the literature | Exact question screened | Evidence and decision |
|---|---|---|
| [Download rate and amortization in linear HSS](02-hss.md) | Can one integer decoder handle quadratic functions over every finite commutative ring at the field-optimal rate, with the binary-optimal number of symbols per server? | **Keep.** A signed 17-server example reaches the target. A common-basis unsigned lift fails there. The [general argument](02b-one-output.md) reaches one output below the target and explains where coprime minors stop helping. |
| [Norm loss in lattice extraction](03-challenges.md) | Can three accepting challenges with unit expansion and a set of size proportional to $p$ give Bézout coefficients of total multiplier norm $O(f^{5/6})$ for conductor $f=pq$? | **Keep as a separate norm problem.** Consecutive powers fail. A preliminary reduction relates the norm to the shortest three-point span under all unit dilations. A weaker asymptotic estimate is available. The finite rounding test only ties the pairwise cost after local optimization. |
| [Symmetric PIR over an opaque field](04-spir.md) | Can one protect a native record against arbitrary simultaneous queries with two servers, a common arithmetic circuit, and linear overhead in both communication and shared native randomness? | **Keep for a focused audit.** A candidate masking argument handles inconsistent targets, duplicate roles and invalid native inputs. The main dependence is on BPP and later arithmetic PIR. A fixed fair-bit server tape fails over unbounded fields. |
| [Exact threshold sharing with small integer witnesses](01-threshold.md) | Can near-linear total sharing size coexist with polynomial bounds on both reconstruction and privacy witnesses? | **Stop the fixed-grid proposal.** A single party's invariant contribution is exponentially large even after basis changes and combinations of copies on that grid. The broader secret-sharing question remains open here. |

These are different obstacles. The first concerns all-prime rank with a tight download budget. The second has units already and needs short solutions. The third needs simulation of a whole joint distribution. The last requires recovery and privacy witnesses to be small at the same time. The questions with additional quantifiers are proposals made in these notes. Each file gives the closest original results located, identifies any change of model and labels what was actually checked. No exhaustive priority search or independent review is claimed.

## Source and transfer audit

The fixed [APIR v6](https://github.com/FanShuwi/arithmetic-pir/blob/a67e801b348ff595922ce9fe0d9413407304c64d/arithmetic-pir-v6.pdf), §§2–3 and Appendix A, and [the earlier mechanism calculation](../01-mechanism.md) distinguish the following operations.

* On bit addresses, a binomial residue modulo $p$ removes all but the $P\mid T+1$ progression for $P=p^a$. A changed **bit** can be oriented to give a unit over arbitrary answer characteristics.
* On the remaining progression $T_u=P(u+1)-1$, $0\le u\le h$, the integer-valued coordinates $\binom{T}{d}$ implement the columns without division in the answer field. The zero constraints eliminate the nuisance rows. The Vandermonde determinant of the Newton evaluation matrix is $P^{h(h+1)/2}$, and an adjugate column gives an integral solution. A smaller primitive multiplier can exist.
* Swapping the two prime powers changes the bad characteristic. Bézout recovery needs a common target and a unit ideal of multipliers **after** the nuisance terms are gone.

[Wang, Hexagon 2612.01306v1](https://hexagonmath.org/pdf/2612.01306v1) separates Theorem 1 (full arithmetic, negligible error) from Theorem 2 (strict arithmetic, exact). The latter uses support recursion, integer tables and a rank argument in §11, with the common-target Bézout step in (48). The two-server symmetric question uses its specific query and decoder structure. Neither of the other surviving questions needs that recursion.

The strongest direct use of the old elimination method here is the [one-output HSS calculation](02b-one-output.md). It uses a Vandermonde determinant to isolate exceptional primes and complementary minors to reconstruct. The lattice question tests whether the freedom left after elimination can control norms. No candidate established a separate advantage from the original binomial address sieve or integer-valued interpolation alone. No change to the old APIR communication bound is being proposed.

## Reproduce

From this directory run the five scripts below with Python 3.10 or later. Only the challenge experiment needs NumPy. The checks are self-contained and use no network access.

| Command | What the script checks |
|---|---|
| `python3 check_lifts.py` | Common-basis search for $j\le4$, power basis at $j=5$, all 120 finite differences in the signed witness |
| `python3 check_one_short.py` | Exact gcd of maximal minors for 91 finite pairs, integer kernel and additional survivor ranks |
| `python3 check_challenges.py` | All 56 triples, exact integral identities, numerical estimates of multiplier norms |
| `python3 check_spir.py` | Pad ranks on 8,289 unordered pairs in a toy interface and a wrong-address counterexample |
| `python3 check_threshold.py` | Rational interpolation and privacy displacement for $2\le t\le64$ |

The algebraic arguments and the finite checks have different scopes. No test here is an end-to-end implementation of a cryptographic protocol.
