# 1. Exact thresholds with small integer witnesses

## The problem that motivates this test

[Chairattana-Apirom, Tessaro and Zhu, 2024/467](https://eprint.iacr.org/2024/467), §3, Definition 2, Lemmas 14–15 and §3.3, give a precise intermediate problem for lattice threshold signatures. Use the integer formulation, with secret coordinate first. Write $M_i$ for the rows held by player $i$, $L$ for total rows and $K$ for the number of random coordinates. For every authorized $A$ and forbidden $C$ one needs

$$
\sum_{i\in A}\lambda_{A,i}^{T} M_i=e_1^T,\qquad
(u_C)_1=1,\qquad M_Cu_C=0.
$$

Lemma 14 needs control of the change in the contribution of each individual signer under a change of secret. Thus recovery alone misses a constraint. Lemma 15 gives $L=O(n^{5.3})$ at majority via formulas, with entries of $M,\lambda,u$ bounded by 1 and logarithmic row sparsity. This is a concrete baseline under **all** those conditions. I have not established that this exponent is tight or the best when larger coefficients are allowed.

Related results have different guarantees.

* [Ball, Çakan and Malkin, ITC 2021](https://doi.org/10.4230/LIPIcs.ITC.2021.12), §1.1 and the binary reconstruction results, address reconstruction restrictions. A field construction in characteristic two does not certify integral privacy witnesses. Undirected contact networks also matter here. Taking differences of endpoint variables gives signed path recovery and a 0/1 separating cut for privacy. Any size comparison must allow this alternative.
* [Cramer and Xing, 2019/1134](https://eprint.iacr.org/2019/1134), §§1.2–1.3, recall the earlier Cramer–Fehr double sharing and supply a coding construction with logarithmic expansion at exact threshold. In the earlier construction two weak reconstructions have coprime multipliers, with Vandermonde determinants already doing denominator clearing. This leaves the sizes of the witnesses to control.
* [2025/1166](https://eprint.iacr.org/2025/1166), §§2.8, 3.1 and Appendix A.3, allows a different short-sharing security condition, including hints. [SEC](https://arxiv.org/abs/2611.16244) targets a ramp. A positive gap in the threshold or a different privacy condition would change the question below.

**Target for screening.** For every even $n=2t$ construct explicit $t$-out-of-$n$ integer matrices with $L,K=O(n\,\mathrm{polylog}\, n)$, $|M_{ij}|,\|\lambda_A\|_\infty,\|u_C\|_\infty\le n^{O(1)}$ and polynomial-time witness algorithms, with no gap. This would get close to ordinary black-box sharing size while controlling the individual contributions in Lemma 14. The polynomial bound here relaxes Lemma 15's unit bound. It does not by itself predict better signature parameters.

## Where the old argument would enter

The [fixed APIR v6](https://github.com/FanShuwi/arithmetic-pir/blob/a67e801b348ff595922ce9fe0d9413407304c64d/arithmetic-pir-v6.pdf), §3 and Appendix A, separates four operations. Integer-valued Newton coordinates keep the server coefficients integral. A prime-power binomial filter leaves an arithmetic progression of nuisance values. The adjugate of their evaluation matrix cancels those values while multiplying the desired one by a prime power. The complementary progression yields a coprime multiplier, hence exact Bézout recovery. A smaller multiplier can be found by taking the primitive integer-valued polynomial in the same vanishing line, as detailed in the [first-round calculation](../01-mechanism.md). This last normalization is a test to try on **both** sides of the sharing matrix. The [later APIR](https://hexagonmath.org/pdf/2612.01306v1), Theorems 1–2 and §11, also uses local rank and an integral lifting argument in its strict construction. Neither rank nor the gcd of determinants bounds real sizes.

## Elimination test for the scalar proposal

Take one rational degree-$<t$ Shamir block on nodes $1,\ldots,n$, with nonzero secret scale $s$, so $f(0)=s x$. Allow arbitrary invertible reparameterization of the hidden polynomial coefficients and nonzero player rescalings. Test the invariant

$$
D_i(A,C)=\lambda_{A,i}^T M_i u_C.
$$

In the stated target, $|D_i|\le L(K+1)\|M\|_{\max}\|\lambda_A\|_\infty\|u_C\|_\infty$ is polynomial. For $|A|=t$ and $|C|=t-1$, uniqueness of interpolation forces the recovery weight at $i$ to be $L_i^A(0)/s$ before player rescaling. Here $L_i^A$ is the ordinary Lagrange cardinal polynomial. The unique privacy displacement at $i$ is $s\prod_{j\in C}(1-i/j)$, also before rescaling. The two scale factors and the player rescalings cancel.

Choose $A=\{t+1,\ldots,2t\}$, $C=\{1,\ldots,t-1\}$ and $i=2t$. Both factors after removing the scale are $(-1)^{t-1}\binom{2t-1}{t-1}$. Consequently

$$
D_{2t}=\binom{2t-1}{t-1}^{\,2}.
$$

This survives taking several copies with the **same labeled nodes**, independent free masks for each polynomial and nonzero secret scales. On the rational polynomial space the contribution of copy $r$ to recovery must be $b_r x$, since its free masks occur only in that copy. Then $\sum_r b_r=1$ and each copy contributes $b_r$ times the same invariant. An invertible local change of basis among these copies preserves the dot product. This proof also covers copies on commonly dilated grids, as the relevant ratios are unchanged.

**Verdict.** Stop the fixed-grid Newton/adjugate repair, including Bézout combinations of copies of that geometry. For $n=8,16,32$ the magnitudes already reach $1225$, $41409225$ and $90324408810638025$ respectively (see the exact check below). This is a rational obstruction before integrality is imposed. It gives no lower bound against general span programs, different node geometries or coupled masks. Even a new geometry should be tested on $D_i$ before optimizing any determinant. There is no evidence yet that this target is accessible by the old construction.

Run `python3 check_threshold.py` from this directory. The check evaluates the two rational interpolation factors separately, including signed Bézout weights for multiples 8 and 9.
