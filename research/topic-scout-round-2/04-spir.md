# 4. Two-server symmetric retrieval of a native field element

## The bottleneck and the missing intersection of models

The adversarial condition is simulation from **at most one physical record** for every pair of simultaneous queries. It must cover queries that could never have been produced together by an honest client.

* [Gertner, Ishai, Kushilevitz and Malkin, §3.3 Theorem 3 and §5.1 Theorem 5](https://www.freehaven.net/anonbib/cache/SPIR.pdf). The general reduction adds a server and uses $O(N+\text{download})$ shared random bits. The specific two-database construction has $O(N^{1/3})$ communication and shared randomness.
* [Ball, Podolskii and Prior, §5.3 Theorem 26 and (38)–(39)](https://arxiv.org/pdf/2612.15483v1). Perfect one-round two-server SPIR for **bits**, including dishonest simultaneous queries, with communication and shared randomness $2^{O((\log\log N)^2)}$ bits. A random consistency check and a uniform mask hide everything beyond a single decoded scalar.
* [Wang, Theorem 2, §§8, 10, 12–15](https://hexagonmath.org/pdf/2612.01306v1) provides zero-error native arithmetic PIR with common reply circuit, integer identities and bit queries. It requires only user privacy. Theorem 1 uses additional gates and permits error. The statistical preprocessing model of [2025/1313, Theorem 1](https://eprint.iacr.org/2025/1313) has different setup and security guarantees.

I did not locate a theorem with all the quantifiers below. A simple same-model starting point is included below to distinguish feasibility from improved communication.

**Target.** One round, two replicated servers, any finite field $F$, any $X\in F^N$. Perfect single-server user privacy and every-seed correctness. For any simultaneous pair of native query vectors, simulate the joint answers from those queries and at most one $X_i$. The same polynomial-size arithmetic circuit answers either role, with $0,1,+,-,\times$ gates, no field description and no zero-test gate. Give the two servers the **same fresh tape of independent uniform native field elements**. Count communication and tape length separately in native elements. Aim for both $O(U+W)$ given the $U$ query bits per role (excluding role tag) and $W$ padded answer elements in Wang §15, hence $2^{O(a^2\log a)}$ for $a\asymp\log\log N$.

### First elimination tests

* **Server coins matter.** A fixed number of shared fair bits depending only on $N$ cannot suffice over unbounded fields for $N\ge2$. For a fixed honest seed and query pair decoding $i$, and either server separately, its query also occurs for any different target by user privacy. Perfect database privacy on honest pairs and correctness force the marginal answer to depend only on $X_i$ and also only on that other record, hence on neither. With a server tape of $b$ bits and no other coins, each such marginal has database-independent support of size at most $2^b$. The joint support can encode at most $2^{2b}$ possible record values. This fails for large enough $F$. The proposed native tape is a real resource change from fair-bit-only arithmetic circuits.
* **Branchwise validity fails.** V6 §3.3 and Wang (48) need both scaled entries to refer to the same index. E.g. the Bézout identity $-2+3=1$ yields $-2X_i+3X_j$ if the branches have different addresses. Over $\mathbb F_5$ either record alone leaves five possible outputs. This is a counterexample to the proposed check, not a claim that ordinary PIR should meet symmetric privacy.
* **Per-role privacy is insufficient.** A common circuit cannot assume the client puts different role tags in the two requests. Two different requests to the same role must be covered too.

## Preliminary construction to audit

Here is a candidate argument for the target. The primary ingredients are the later APIR interface and BPP's consistency masking. V6 contributes the single-target invariant and the need to preserve individual changing bits across characteristics. This appears less dependent on the old interpolation argument than the other tests.

### Separate the local factors

Write $x$ for a role-zero query payload and $y$ for role one, each a bit string for now. The payloads are the masked prefix and the seed. Write $P(x),Q(y)$ for clear reply vectors with the database argument suppressed. By (48), (57) and (58) the decoder has the form

$$
d(y)^T P(x)+e(x)^T Q(y).
$$

The first coefficients select the seed-determined cuts, the second select signed terminal character coordinates from the shifted addresses. The two final Bézout scalars are already inside the replies. Pad with zeros and extend $d,e$ to a common length $D$ by adding a constant 1, all bits of the corresponding payload, and any features needed below. This keeps each feature vector nonzero and makes distinct same-role payloads linearly independent in pairs.

Consistency can be checked by $O(U)$ equations $g_k(x,y)=0$, each a sum of a constant number of products of local features.

1. Require the two bitwise XORs of shifted address and initial mask to agree. XOR on bits is $u+\alpha-2u\alpha$ in every characteristic. Include all padded indices and extend the database by zeros.
2. Check every masked bit in (22) and (35). For a coordinate of a probe let $I_j(x)$ be the Boolean indicator that its **integer** value is $j\in\{-1,0,1\}$. Let $b(y)$ be its old bit label, including seed-computed flags, and $\beta(y)$ its raw mask. For bit $r$ the expected value is

$$
\sum_{j=-1}^1 I_j(x)\,\operatorname{bit}_r\big((\beta(y)+j b(y))\bmod 2^w\big).
$$

Compute each side's bit functions by Boolean circuits translated to arithmetic. In particular compute the signed probe case from the public dictionary and the shifted address, before evaluating any integer sign as a field element. Testing the packed integer would lose information in small characteristic. Subtract the actual masked bit. Each violation has value $1$ or $-1$. All old labels and all cut flags are determined by the seed in §§8 and 15, so this comparison is local on the second side.

Thus zero syndrome means the pair is exactly generated from a common address and the supplied seed. A padded common address has known answer zero. For each separated summand $u(x)v(y)$ allocate an auxiliary coordinate in $d(y)$ equal to $v(y)$, with corresponding clear entry initially zero. A fresh independent uniform $\lambda_k$ multiplies $u(x)$ in that entry of the first reply, reusing the same $\lambda_k$ across summands of equation $k$. Call this vector of additions $L(x)$. Then $d(y)^TL(x)=\sum_k\lambda_k g_k(x,y)$. There are $D=O(W+U)$ entries.

### Hide the whole vector with linear shared randomness

Use a fresh random $D\times D$ matrix $R$ from the family below and send

$$
P(x)+L(x)+R e(x),\qquad Q(y)-R^T d(y).
$$

For opposite roles the two matrix products are uniform on the kernel of $(d(y)^T,e(x)^T)$, conditional on all $\lambda_k$. For a valid pair the joint distribution is uniform on the affine fiber determined by the one requested record. For an inconsistent pair a nonzero syndrome makes the fiber value uniform and the joint distribution uniform everywhere. For distinct payloads with the same role the two products are jointly uniform. Duplicate requests give one uniform answer twice. These distributions give explicit simulators, e.g. fill all but a unit coordinate uniformly and solve the one linear equation.

The relevant linear-algebra precedent is the use of bivariate restrictions to detect low-rank matrices, e.g. [Forbes and Guruswami, Appendix B, Proposition B.11](https://www.ias.edu/sites/default/files/math/csdm/14-15/ForbesGur.pdf) citing Forbes and Shpilka. That proposition uses an element of large order. The following rank-two special case uses formal substitution to work even over the binary field.

For an $n\times m$ matrix, index from zero and put

$$
R_{ij}=h_{i+j}+k_{i+2j}
$$

for independent uniform field entries of the two arrays. This costs $O(n+m)$ symbols. To verify the assertions, any matrix $T$ orthogonal to every such $R$ defines a polynomial $P_T(X,Y)$ with coefficient array $T$, vanishing identically at $(X,X)$ and $(X,X^2)$. A nonzero rank-one array cannot do this by the integral domain property. A rank-two array gives $a(X)b(Y)+c(X)d(Y)$ with both pairs independent. The two identities imply $b(X)/d(X)=b(X^2)/d(X^2)$, impossible since substitution doubles the degree of a nonconstant reduced rational function, including in characteristic two. These are formal identities.

A linear test on two products has a coefficient array of rank at most two. It can therefore vanish on this random family only if it vanishes on all matrices. For opposite roles such a test has coefficient $u e^T-d v^T$, zero exactly for $(u,v)$ proportional to $(d,e)$. For two products on the same side the two input vectors are independent, so only the zero test survives. Uniform linear images give the asserted distributions. A single array with index $i+j$ fails already on the polynomial $X-Y$.

### Handle nonbinary queries without branching

Let $z$ contain the entire raw query including role. Form the coefficient lists of $Z(T)=\sum_i z_iT^i$ and $G(T)=\sum_i z_i(z_i-1)T^i$. Add to the computed answer a **mask of the same width** $R'\,v(z)$ where $v$ concatenates the coefficient lists of $G$ and $G Z$, and $R'$ is an independent rectangular matrix of the above family. Use polynomial role selection even on malformed inputs. The extra mask is zero on bit strings. Over a field every nonbinary string gives a nonzero tag. Two distinct such strings give independent tags since proportionality of both lists would imply $G(Z-Z')=0$ up to a nonzero scalar. Thus any nonbinary request receives a uniform mask independent of a different request's corresponding mask. A duplicate is again simulated by a repeated uniform vector. This argument uses the field hypothesis.

For the finite exceptional sizes in Wang §14 the clear fallback returning the database needs replacement. A same-model linear-cost baseline for all $N$ is to send a uniform binary address $x$ to the first role and $y=x\oplus i$ to the second. Return the clear vector indexed by $b$ with entries $X_{x\oplus b}$ (padded by zero) from role zero, selected by the one-hot $d(y)$, and a zero vector from role one. Every opposite-role bit pair is valid. Apply the same pads and nonbinary guard. This costs $O(N)$ and handles all small cases.

### Reproducible check and limits

Run `python3 check_spir.py`. It enumerates **all** unordered pairs with repetition for one role bit and two payload bits over $\mathbb F_2,\mathbb F_3,\mathbb F_5$, totaling 36, 378 and 7875 pairs. The toy consistency equation equates two parities. The shared-pad ranks are 3 for duplicates, 5 for consistent opposite roles, and 6 otherwise. For an explicit distinct same-role pair one diagonal family gives rank 4 in place of 6. The script also checks the two-index counterexample.

This verifies the masking interface on small cases. It does not evaluate the full recursive PIR circuits. The argument above is a candidate reduction, without a priority claim or independent verification. The first further task would be to audit the precise interface against other SPIR and conditional disclosure compilers. This route is worth retaining for the joint privacy problem, with a weaker claim to reuse of the distinctive v6 mathematics.
