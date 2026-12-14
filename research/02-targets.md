# Two targets from the literature and their first rejection tests

14 December 2026. Write $N$ for domain size, $n=\lceil\log_2 N\rceil$, $a=\Theta(\log(n+2))$. The two obstacles are different. One is a common bad characteristic in a scalar moment identity. The other is the need to evaluate an additive share locally, without a client holding both addresses.

## A. The exact quadratic exponent in uniform arithmetic PIR

**Baseline.** [Wang 2612.01306v1, Thms. 1–2 and §17](https://hexagonmath.org/pdf/2612.01306v1) separates two costs. In the uniform one-round, two-server, every-field, perfect-privacy, exact polynomial-gate model the strongest bound located is $\log C=O(a^2\log a)$. With division, zero checks, native sampling and error at most $2^{-N}$ it is $O(a^2)$. [Ball–Podolskii–Prior (BPP), Thms. 11 and 22](https://arxiv.org/pdf/2612.15483v1) and [Ragavan, Thm. 5.1](https://hexagonmath.org/pdf/2612.01006v2) give the latter scale for bits. Their choices of arithmetic are material to that comparison. Even the stronger of the two PIR lower bounds discussed in Wang §16 is far from matching the upper bound.

**Proposition to pursue.** Achieve $\log C=O(a^2)$ with all guarantees of Wang Thm. 2. A natural use of v6 is to replace the normalized forward difference of Wang §2, eq. (4), by several integer-valued interpolation formulas. Allow different probes and residues, clear denominators independently, then combine the resulting scales. This would avoid the native sample failure of §4.3 if each branch could run the required recursion.

**Rejection test and proof.** Keep the moment interface of eq. (1) on Boolean $q$. In one branch let $D=m+2d$, $d\ge1$, $m\ge0$, and let $z$ be any probe of Boolean polynomial degree at most $d$, even with coefficients in a commutative extension algebra. Write $L$ for the linear functional given by the weights. Require

$$
L(Qz^j)=0 \quad(\deg Q\le d,\ 0\le j<D-d),\qquad L(z^D)=c.
$$

In characteristic two choose $t$ the smallest power of two strictly larger than $d$. Then $d<t\le 2d\le D$. On Boolean points, Frobenius gives $\deg(z^t)\le d$ because every point coordinate is idempotent. Take $Q=z^t$ in its multilinear form and $j=D-t$. This is a required zero and also the target. Even if the equations are imposed only on base-ring monomials, taking their linear combinations gives the same conclusion for algebra-valued probes with algebra-linear weights. Thus $c=0$ in characteristic two. Any integer scalar witness with these equations is even. Arbitrarily many independently valid branches of this form still have a common factor two. The smallest instance is $d=1,D=2$ with $Q=z^2,j=0$. For $m>0$ take $D=3,j=1$ instead. More generally the obstruction applies in characteristic $p$ if $(d,D]$ contains a power of $p$.

This kills even the extension-algebra version of the proposed scalar repair. It is stronger than observing a factorial in one displayed denominator. It leaves open joint cancellation across branches, different test spaces, and the support-reduction architecture. The strict proof in §§7–15 never requires this scalar identity. In that architecture a multiplier improvement alone also leaves untouched the three costs in §17 (early dictionaries, late dictionaries, terminal enumeration).

## B. Perfect three-party distributed point functions for a prescribed output group

**Model.** A dealer shares $(i,\beta)$ with three noncommunicating evaluators. The distribution of each individual key must be independent of the pair. At every evaluation point $z$ and every honest key triple the three outputs must add in the specified group to $\beta[i=z]$. There is no decoding client. Count the longest key in bits. Require evaluation polynomial in the domain size. The smallest test group is $\mathbb Z/4$, which has an element of order four. Two independent XOR coordinates cannot implement its addition by an additive map onto the group.

**Baseline audit.** Here are the closest original results I could verify. The distinction between a named cyclic group and a field chosen as a function of $N$ is essential.

| Source | Guarantee relevant here |
|---|---|
| [Boyle–Gilboa–Ishai–Kolobov, ITC 2022, Thm. 4 and following paragraph, §5](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ITC.2022.17) | The Reed–Muller baseline gives perfect three-server keys of $O_G(\sqrt N)$ for a fixed group via the extension-ring observation. Their subpolynomial three-server construction is statistical. §5 asks about perfect three-server security and general groups. |
| [Li et al., ePrint 2023/625, Thm. 6](https://eprint.iacr.org/2023/625.pdf) | Perfect cyclic prime-power outputs, including $2^s$, with **four** servers and $2^{O_G(\sqrt{\log N\log\log N})}$ bits for fixed groups. [Deng–Zhang, Table I](https://arxiv.org/pdf/2604.24385) gives other server tradeoffs over prime groups. |
| [Ragavan, Cor. 10.8](https://hexagonmath.org/pdf/2612.01006v2) and [BPP, Thms. 27, 30](https://arxiv.org/pdf/2612.15483v1) | Perfect three-party keys of $2^{O(a^3)}$ for binary output. Ragavan permits binary vectors at linear overhead. BPP also gives $2^{O(a^2)}$ for a selected prime field. |
| [Bhattacharyya 2612.01538v1, Lemma 2 and §3](https://hexagonmath.org/pdf/2612.01538v1) | The exact three-block binary identity immediately gives perfect binary DPF keys of $2^{O(a^2)}$ by evaluating unit columns and adding a dummy address for a zero payload. This is a size implication. The paper counts table addresses and does not bound the cost of filling each cell by polynomial time in the domain. |

These sources do not give an explicit perfect three-party $\mathbb Z/4$ theorem at the target below. The elementary Reed–Muller comparison is too weak for judging a new result. A **derived same-model comparator** is available from Wang §§8–10 and BPP §5.4. For fixed $p^s$ choose $\ell=3$ if $p=2$, and $\ell=2$ otherwise. Run only Wang's initial stage for $O(a)$ rounds, with masks uniform modulo $p^s$ in each power-basis coordinate. No cuts are necessary for polynomial operations in that ring. The hidden masks decompose linearly into bits. $H_j$ grows by a constant per layer, so the requisite root order remains polynomial in $n$ and the physical block width is $O(a)$. The geometric character sums and Fourier inversion hold since $\ell$ is a unit. The seed grows by a factor $2^{O(a^2)}$ per round. This gives a cut-free prefix of length $2^{O(a^3)}$ with terminal support $O(a)$, and the BPP splitting below applies. Wang App. A.3 and A.5 charge $O(r+\log H_R)$ log-width per active parent of weight $r$, with $\sum r=O(n)$, giving polynomial evaluation. This is a deduction, not a quoted theorem. It already addresses existence for fixed cyclic prime powers. A new interpolation argument must beat this comparison.

**Proposition to pursue.** For every fixed finite abelian group obtain perfect three-party keys of $2^{O_G(a^2\log a)}$ bits, with evaluation polynomial in $N$. Start with $\mathbb Z/4$. The question is whether Wang's short-probe stage can retain its entire rate without the client-only cut. A bound for fixed groups does not give uniform dependence on the bit length of arbitrary growing groups.

**Test 1, giving the cut to the first party.** In Wang eq. (48) a public contribution depends on a cut selected using raw masks. Even for a single translated coordinate this information need not be safe. Take independent uniform $\alpha\in\{0,1\}$ and $\beta\in\mathbb Z/4$, $u=i\oplus\alpha$, $y=\beta+\alpha\bmod4$ (a probe equal to one). Let $c$ be the first of $0,1,2$ outside $\{\beta,\beta+1\bmod4\}$. The prefix $(u,y)$ is uniform. The event $(u,y,c)=(0,0,2)$ has probability $1/8$ for $i=0$ and zero for $i=1$. This refutes a generic disclosure rule. Wang's actual protocol keeps the choice local.

**Test 2, folding the table.** For a deficit table on a finite translation group of masks $B$, the zero-frequency equation requires

$$
\sum_g P_g(B+h v(g))=\ell^k\Delta[h=0].
$$

Sum over all $B$ and compare $h=0,1$. The left totals are the same. Over integers or a ring where the box cardinality and $\ell^k\Delta$ are units this is impossible (over the integers assume nonzero scale). For $\mathbb Z/4$ a dyadic period escapes this obstruction. Any period at most the largest allowed deficit immediately aliases a positive deficit with zero when it is a common scalar period. Neither test proves that a longer period works.

**What would suffice.** A genuine periodic table over $\mathbb Z/p^s$ with unit scale and the same low-group-weight zeros would give a single public value $A_z(\tau)$ and a correction $\langle C_z(\rho),m(u)\rangle$. Three keys then consist of $\tau$, $(\rho,h)$ and $(\rho,h+m(u))$ for uniform independent $h$. Use outputs $A_z,-\langle C_z,h\rangle,\langle C_z,h+m(u)\rangle$. Privacy needs both the entire prefix marginal and uniformity of the shifted pad conditional on $\rho$. Dealing with the payload also requires hiding it from the first party. A public bit decomposition into generators and independent dummy-address runs suffices for a fixed group.

These are literature-screened targets. Only a comparison in the stated model and a successful local identity can justify advancing B. The December preprints are treated as inputs to check, not as independently certified results.
