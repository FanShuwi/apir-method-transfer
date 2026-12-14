# 2. Download-optimal multiplication with a single integer decoder

## Starting point and precise gap

For $s\ge4$ servers, one-private linear homomorphic secret sharing (HSS) of independent degree-two computations has optimal download rate $(s-2)/s$ over a field. The batch size matters. At rate $(s-2)/s$, writing $j$ for the number of symbols downloaded per server, the binary case requires $j\ge\lceil\log_2(s-1)\rceil$ and attains equality.

* [Fosli, Ishai, Kolobov and Wootters, ITCS 2022](https://doi.org/10.4230/LIPIcs.ITCS.2022.71), Theorems 1–3, give the code-based and Shamir-based benchmarks and the linear rate upper bound. The construction in Theorem 1 makes the upload cost of replication explicit.
* [Blackwell and Wootters, ITCS 2024](https://doi.org/10.4230/LIPIcs.ITCS.2024.16), Definition 16, Lemma 23, Theorems 27, 30–31 and Corollary 33. Use $d=2,t=1$, $m\ge2$. Their generator-matrix criterion and extended Reed–Solomon construction are over a specified field. In the even-field exceptional case the lower bound $s-1$ still holds in this specialization.
* [Blackwell and Wootters, ITC 2024](https://doi.org/10.4230/LIPIcs.ITC.2024.7), [full version](https://arxiv.org/pdf/2403.08719), Theorems 10 and 12, treat arbitrary rates and the replicated-sharing construction. Giving up some download rate can lower amortization. The question here fixes the rate.
* [Cramer and Fehr, §1, pp. 273–274](https://homepages.cwi.nl/~fehr/mypapers/CF02.pdf) discuss extension rings of the integers and exceptional sets. [MPC over rings, 2024/837, §2.1](https://eprint.iacr.org/2024/837) describes why a **specified** Galois ring admits large exceptional sets using an extension whose definition depends on its residue field.

**Question.** Can the field-optimal high rate and binary-optimal batch size hold with exactly the same integer linear maps in every finite commutative ring with identity? Give a polynomial-time construction for all $s$ with $j=\lceil\log_2(s-1)\rceil$, batch $\ell=(s-2)j$, and total download $sj$. Even $j=O(\log s)$ would match the order. A procedure that selects coefficients according to the characteristic would already follow from field-specific techniques for many rings. Here the server algorithms can use addition, multiplication, integer scalars and replicated additive shares, with **no** test of the ring or its characteristic. This additional quantifier is a proposed strengthening, not an open problem attributed to the papers.

There is an unconditional same-model benchmark with $j=O(s)$ by the following application of the cyclotomic construction. Take a prime $p\ge s-1$ with $p<2(s-1)$ and $R_0=\mathbb Z[\zeta_p]$ of rank $p-1$. Multiplication by $(1-\zeta_p^a)/(1-\zeta_p)$ for $0\le a<p$ gives integer matrices. A difference is a root of unity times a ratio of associates of $1-\zeta_p$, so its determinant is a unit. Use the blocks below. This is a deduction from the cited ingredients. I did not identify a tight bound in the literature for fixed integer decoders.

## Why this becomes a two-block problem

Share each input as a sum of $s$ additive pieces, piece $i$ hidden only from server $i$. One server's view is independent of the input. Each expanded product term is known to at least $s-2$ servers. A fixed $\ell\times sj$ integer reconstruction matrix $G$ therefore suffices if **every** $s-2$ blocks of $j$ columns form a unimodular matrix. For each term choose such a set deterministically, solve for the corresponding output basis vector, and have each chosen server accumulate the term times its local part of that solution. This works for sums of terms, independent outputs, and lower degrees. The metric is download only. It says nothing about upload optimization, malicious security or function privacy.

Necessity for this fixed decoder follows already over each prime field by the field code criterion. Equivalently, for multiplication take the mixed difference in two pieces hidden from distinct servers. Those two servers contribute zero to the mixed difference. The remaining blocks must span every output coordinate. Thus no prime can divide their determinant.

A convenient dual form is a $2j\times sj$ parity check $H$ in blocks

$$
H_\infty=\binom{0}{I_j},\qquad H_a=\binom{I_j}{M_a}.
$$

Any two blocks are unimodular precisely when $\det(M_a-M_b)=\pm1$ for all distinct finite indices. To form $G$, put two parity blocks last and left-normalize $H$ to $[B\ I_{2j}]$. Use $G=[I_\ell\ {-B^T}]$. Maximal complementary minors agree up to sign by expanding along identity columns. Conversely, normalize a good $G$ in the same way and dualize. Two distinguished blocks of $H$ can be made coordinate blocks, then each remaining upper block is invertible and can be right-normalized. This gives the displayed form, including the zero slope. Modulo two, evaluating every finite slope on a fixed nonzero vector must give distinct results. Hence $s-1\le 2^j$.

The [one-output experiment](02b-one-output.md) gives a preliminary simultaneous construction at the same $j$ with $\ell=(s-2)j-1$. That argument uses rectangular minors. This file concerns the exact square case.

## What transfers and what fails

V6 §3.2 uses the adjugate to clear denominators. In the two-block parity check it suffices to invert a single **difference** for each missing pair, so the matrices need not commute. Start with a binary multiplication table. The mod-two sieve already ensures each determinant is odd. Try to remove every odd prime obstruction by changing the integer representatives inside the same blocks. For $|\det|=1$, the signed adjugate gives an integral inverse with no enlargement of the message. With bounded entries its bit length is polynomial. In contrast, two independently downloaded copies to supply coprime determinants for the same outputs halve the rate. At equality each square survivor matrix has only one maximal minor. The freedom to choose different minors in [the later APIR, §11](https://hexagonmath.org/pdf/2612.01306v1) is absent here.

## Small tests and a checkable witness

Run `python3 check_lifts.py`. Bit vectors represent increasing powers of $X$, in the indicated binary extension. Try the $0/1$ lift of all multiplication matrices in a **common** input and output basis. Normalize its first vector to 1 by field scaling and ignore permutations of the remaining vectors. Each operation preserves the test. Different normalized bases can still be equivalent.

| $j$ | irreducible polynomial | bad pairs in power basis | passing normalized bases / tested |
|---|---|---:|---:|
| 2 | $X^2+X+1$ | 0 | 2 / 2 |
| 3 | $X^3+X+1$ | 3 | 3 / 12 |
| 4 | $X^4+X+1$ | 29 | 0 / 224 |
| 5 | $X^5+X^2+1$ | 206 | power basis only |

For $j=4$, the difference for multipliers 1 and $X+X^2$ already has determinant $-9$ in the power basis. This excludes the common-basis unsigned recipe at $s=17$, including a search for a better common basis. It does not exclude independent bases or other spreads.

**Positive test.** Retain the $j=4$ power-basis zero pattern and permit each 1 to be lifted to either sign. Enumerate signings per slope compatible with $0,I$, branch on the slope with the fewest remaining signings, and filter future choices by the determinant condition. A witness is embedded as SIGNED in the script. The checker independently evaluates all 120 differences, 52 with determinant $-1$ and 68 with determinant $+1$ in the stored order. The 16 further pairs with infinity are automatic. This certifies a universal 17-server, 60-output, 68-download instance. Deleting slopes and using the smaller kernel also works. No priority claim is made for the small code.

**Verdict.** Keep the signed lift as a research question. The lower bound, unconditional larger-block comparison and small instance are separate from the missing general construction. The next falsifiable restriction is to retain the full binary power-basis support at $j=5$ and exhaust the allowed signings with a verifiable certificate if infeasible. The 206 failed unsigned pairs say nothing definitive about that search. A construction needs a rule that coordinates signs across all pairs as $j$ grows.
