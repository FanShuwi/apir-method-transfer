# What can be moved from arithmetic PIR v6?

Research notes, 14 December 2026. The fixed inputs are [Wang v6, pp. 1–16](https://github.com/FanShuwi/arithmetic-pir/blob/a67e801b348ff595922ce9fe0d9413407304c64d/arithmetic-pir-v6.pdf) (PDF SHA-256 `71156a67cd2b9becfa33918a6b9ccd7c741a81b8ed927ed1dbfca54f0380875a`) and [Wang, Hexagon 2612.01306v1](https://hexagonmath.org/pdf/2612.01306v1). Claims below about preprints refer to the stated versions.

## One coefficient at a time

In the notation of v6 §§2–3, give record $j$ an $L$-subset $S_j$ and write $T=|S_i\cap S_j|$. In a branch, the coefficient of $x_j$ after decoding the reply difference factors as

$$
\big(w(b_j(r'))-w(b_j(r))\big)\sum_{d=0}^h c_d\binom{T}{d}.
$$

* The address calculation takes place on bits. With $P=p^a$ and nonzero shift scalar $\lambda$ the residue change is $\lambda\binom{T}{P-1}$ modulo $p$. The factorization $(1+y)^T=(1+y^P)^{\lfloor T/P\rfloor}(1+y)^{T\bmod P}$ in characteristic $p$ makes this zero unless $P\mid T+1$, and equal to $\lambda$ otherwise. Subtraction kills the unchanged terms in every reply characteristic. The antecedent is [Alon–Beimel–Lasri, ePrint 2024/1599](https://eprint.iacr.org/2024/1599.pdf). V6 cites §5.2. In the publicly indexed PDF consulted here, the matching formula is Protocol 4.3 and Lemma 4.5 of §4.2, pp. 18–19.
* The server sends a vector for **each** bit of the residue. On the target, the client selects one changing bit locally and orders subtraction to get $+1$. Scalar representatives alone can lose the target before interpolation. Querying a particular changing bit can reveal excluded targets (§6.1).
* Set $Q=q^b$, $p\ne q$, $L=PQ-1$. For the first branch the surviving nodes are $T_u=P(u+1)-1$, $0\le u\le h=Q-1$. The final one is the unique target. Each block of shared $d$-subset indicators realizes $\binom{T}{d}$ by an integer inner product. Thus a degree-$h$ integer-valued polynomial in the Newton basis costs $\sum_{d\le h}\binom md$ coordinates per weight. Dividing field elements by factorials would invalidate this implementation.
* For $A_{u,d}=\binom{T_u}{d}$, the column $\operatorname{adj}(A)e_h$ yields zeros at the first $h$ nodes. **The zero equations do the cancellation.** The Vandermonde calculation identifies the price of using this solution. Its determinant is $\prod_{u<v}(T_v-T_u)/\prod_{d=0}^h d!=P^{h(h+1)/2}$, since the consecutive index gaps cancel the factorials. This certifies a multiplier supported only on $p$. It need not be the least one.
* Run a second branch with $P,Q$ swapped. Each branch has removed **all** its own off-target terms. Each separately produces a multiple of the same native entry. Their prime supports are disjoint, so a fixed integer Bézout combination reconstructs the entry. Applying two successive sieves to the same answer would require a different protocol. In general the actual multipliers, including weight differences, must jointly generate the unit ideal for this recovery rule. If they have common divisor $>1$, reduce modulo a prime dividing it. If the gcd is one, integer addition and subtraction suffice even for a payload in an abelian group.

## A test for changing the nodes

Here is a useful exact form of the minimum-degree calculation. Let $R$ be any set of $h$ distinct unwanted integer nodes, $t\notin R$, and

$$
W(X)=\prod_{r\in R}(X-r),\qquad
b=\gcd_{0\le k\le h}|W(k)|.
$$

The attainable target values among all degree-at-most-$h$ filters with integer Newton coefficients form the ideal $(W(t)/b)\mathbb Z$. Indeed, over the rationals every such filter is a scalar multiple of $W$. The value vector at $0,\ldots,h$ and the Newton vector are related by an integer unitriangular Pascal matrix with integer inverse. Their contents agree. Dividing by that content gives a primitive vector, all of whose rational rescalings that remain integral are integer rescalings. If $h=0$ this gives multiplier one.

On the progression of v6 this recovers Appendix A **and proves minimality at this degree**. For $\ell\ne p$ the step is a unit modulo $\ell^k$, giving at least $\lfloor h/\ell^k\rfloor$ multiples in each list of differences. The target value $P^h h!$ attains the resulting valuation at every such prime. At $X=0$ all factors are units modulo $p$. Hence $b=h!/p^{v_p(h!)}$ and the minimum positive multiplier is $P^h p^{v_p(h!)}$. For $P=4,Q=3$ the determinant witnesses are $64,729$ and the primitive witnesses are $32,81$. The latter give $17\cdot81-43\cdot32=1$.

**Small rejection test.** Even thinning each progression can break transfer. At target 11 retain only the root 3 from the first branch and only 5 from the second. At degree one the best possible multipliers are 8 and 6. Both vanish modulo 2 despite the original coprime periods. Allowing the second filter degree two restores feasibility via $\binom{T-5}{2}$ with value 15. This tests the proposed node/degree choice, not all algorithms on these nodes. For arbitrary degree budgets a direct generalization is to map an integer kernel basis of the off-target evaluation matrix through the target row and take the gcd of the outputs. A rational nullspace basis without lattice saturation can exaggerate that gcd.

## Privacy and cost are independent obligations

In §4 the sampler maps equally likely dyadic slots to addresses of multiplicity one or two. Rotating by the maximum block length along each target line preserves the slots and never stays in an address block. Correctness for **every** nonzero scalar is what permits those permutations. Independent branch seeds give privacy of the whole query. A fixed translate of rounded samples need not do so.

In §6 the single-vector version uses weights $0,1,2$ at two growing odd primes. Both differences must be nonzero and at least one must have magnitude one. Otherwise a common factor two can reappear. The nine-color cycle and Hall argument produce a permutation of joint slots meeting those conditions. The proof uses a within-class count ratio below $5/4$ and is stated for $101\le p<q$. Packing changes the address representation. The one-vector change halves the total asymptotically for those parameters, without changing the communication exponent. With both periods of order $s$, the basic bound is $\log C=O(s\log s+\log N/s)$, giving $O(\sqrt{\log N\log\log N})$ after balancing. The dimensions, sampler and coefficient generation all have to be charged separately.

## Which comparison survives the newer paper?

Write $n=\lceil\log_2 N\rceil$, $a\asymp\log n$. Communication counts all four messages in native field elements. Both papers require a field-independent uniform polynomial-size family for the efficient bounds.

| Result | Guarantee and cost | Source of cancellation and field independence |
|---|---|---|
| v6 Thm. 1 | Perfect privacy, exact on all seeds, polynomial gates, $\log C=O(\sqrt{\log N\log\log N})$ | Incidence shift, two Newton filters, coprime scales |
| 2612.01306v1 Thm. 1, §§2–5 | Perfect privacy, error at most $2^{-N}$, full gates, $\log C=O(a^2)$ | Large-characteristic block Gram systems, carry correction and normalized forward differences. Small-characteristic native packing and a bounded Frobenius span, with a possible overflow on the exceptional sampling event |
| Thm. 2, §§7–15 and App. A | Perfect privacy, exact on all seeds, polynomial gates, $\log C=O(a^2\log a)$ | Fourier support reduction, probes and integer deficit tables. Lemma 6 uses Vandermonde independence of residue vectors and a primary cokernel. Final powers of 2 and 3 combine by Bézout |

In the strict theorem the auxiliary primes used to prove table rank are distinct from the two normalization characteristics. The new rank proof gives surjectivity away from one prime by allowing a **different** full-rank witness for each characteristic. The old square progression matrix had one determinant with controlled support. The new paper already exploits coprime recovery, so moving that last line alone supplies no advance. Thm. 3 removes the circuit-size restriction and allows error. It cannot substitute for either efficient exact construction. Section 16 gives a lower bound for the exact polynomial-gate case, with different quantifiers from Thm. 1.

A proposed transfer must identify a new source of low cost as well as an integral identity. A smaller primitive multiplier alone changes none of the message dimensions here.
