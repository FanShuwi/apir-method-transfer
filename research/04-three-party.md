# From a periodic table to three local additive shares

14 December 2026. Working reduction and checks. The inputs are [Wang 2612.01306v1, §§8–15, App. A](https://hexagonmath.org/pdf/2612.01306v1), the [periodic interpolation argument](03-periodic.md) and the three-key interface of [Ball–Podolskii–Prior, Cor. 23 and §5.4](https://arxiv.org/pdf/2612.15483v1). The argument below describes the changes needed to compose these ingredients. Treat the resulting asymptotic claim as a candidate for independent checking.

## Target and dependence on parameters

Let $N$ be the domain size and put $n=\lceil\log_2(N+1)\rceil$, $a=\lceil\log_2(n+2)\rceil$. For each fixed finite abelian group $G$, the candidate bound on the maximum key length of a perfect one-private three-party DPF is

$$
2^{O_G(a^2\log(a+2))}\ \text{bits}.
$$

The dealer takes a hidden address and group value. Each key alone is independent of both. The three local evaluations add in $G$, with no final decoding information. The intended evaluation time per key and point, including generation of public tables if needed, is polynomial in $N$. One can sample exactly from public finite sets. For $G=\mathbb Z/4$ all random choices below are uniform fixed-length bit strings. For odd factors one can use rejection sampling with expected constant trials per residue. This is not a field-uniform fixed-fair-tape statement.

First handle $R=\mathbb Z/p^s$ and payload one. Reserve an unused binary address. Choose $\ell=3$ for $p=2$, $\ell=2$ otherwise. Use $K$ a power of $\ell$, $A'=R[Z]/(\Phi_K)$, $\zeta=Z\bmod\Phi_K$, $\omega=\zeta^{K/\ell}$, and $\pi$ projection to the constant power-basis coordinate. This free $R$-algebra contains $A=R[\omega]$ from the table argument, by the power bases. Fourier inversion on $\mathbb F_\ell^r$ is valid since $\ell$ is a unit and the required orthogonality identities already hold integrally. The same is true for the vanishing geometric sums over $K$ distinct exponents with nontrivial character, by reducing the cyclotomic identity. No field property of $A'$ is used.

## A prefix with no client-selected coefficient

We want, simultaneously for every unit column $z$,

$$
[i=z]=A_z(\tau)+\langle C_z(\rho),m(u)\rangle \quad\text{in }R. \tag{P}
$$

Here $\rho$ is the raw seed, beginning with uniform bits $\alpha$, $u=i\oplus\alpha$ and $\tau$ is the public prefix starting with $u$. The entire prefix must have an address-independent law. In Wang (48) the public terms have extra indices $c_j$ known from the seed. Handing the first key these cuts can break privacy, as the [one-coordinate example](02-targets.md) shows.

Start with the Fourier expansion of $[u=z\oplus\alpha]$ on $\mathbb F_\ell^n$, extending the indicator by zero. Its coefficient at $t$ is

$$
\ell^{-n}\prod_{j=1}^n
\left((1-\alpha_j)\omega^{-t_j z_j}+\alpha_j\omega^{-t_j(1-z_j)}\right).
$$

Represent coefficients as linear combinations of ordered words in hidden bit labels, with padding equal to one. At a layer, hold the seed fixed while the public argument varies. For each active parent word $W$ and frequency $t$, replace its product by a prefix expression $G_{t,W}$ and keep the Fourier expansion of $\chi_t(W-G_{t,W})$ on the parent support only. In this formula $W$ denotes the value of the hidden word, independent of the varying public argument. The retained terms use the ordered expansion of the residual described below. Inactive terms pass through. This is the normalized form of Wang (44)–(46), with the scale of the local table equal to one and Fourier normalization $\ell^{-r}$ on a parent of weight $r$. Public expressions are weighted by **formal word coefficients**, never by unknown honest word values. The residual equality need only hold on honest labels.

### Changes to the two kinds of layers

1. **Initial layers, Wang §10.** For every old bit $x_\gamma$ and each dictionary probe $\theta=\zeta^{\mathrm{ind}(g(u))}$, mask all its basis coordinates by independent uniforms in $R$. Thus $y=\beta+x_\gamma\theta$ in $A'$. The prefix uses $\theta^{-1}y$ directly and the formal replacement is $X_\gamma+\theta^{-1}\beta$. Decompose each canonical representative of a mask into binary digits with its ordinary powers-of-two weights. This is a linear form over $R$. There is no comparison flag. The hidden length therefore grows by the same constant factor per layer as in Wang. In one row all error terms are multiples of $\theta^{-j}$ for $1\le j<K$, so have zero mean. Lemma 3 cancels at least one eighth of the coordinates of that block per nonzero mode.
2. **Short layers, Wang §12.** Use the common period $M_0$ of (1)–(2) in [03-periodic](03-periodic.md). For each old bit and dictionary probe mask the $f=\ell-1$ integer coordinates of $\omega^{g_v(u)}$ separately by uniform residues modulo $M_0$. Given a selected subword, sum the vectors $v(g)-y_\gamma$ over all genuine visits, modulo $M_0$. This gives $B+h v(g)$, with $B=-\sum\beta_\gamma$ and $h=\sum(1-x_\gamma)$ counting occurrences. The notation $y_\gamma$ stacks the relevant coordinates of the row. The **whole concatenation** for a row takes one lookup. By the periodic identity its mean equals the product of the subword and the remaining Fourier modes touch at least $d$ logical groups. Products of separate estimates inside the row could reintroduce the zero mode. Each affected group cancels at least one eighth of its physical width by Lemma 3. The lookup is defined on every residue. No cut or enlarged boundary is needed.

The use of two moduli is important. Initial coordinates are in $R$. Short-layer addresses are in $\mathbb Z/M_0$, whereas the table values are in $A$. Reducing those addresses to $R$ too early can alias deficits. In particular the local mod-4 example fails with period four.

### Rows, expansion and truncation

Use the isolation subsets and the threshold polynomial in Wang Lemmas 4–5. With $m_0$ full rows, group the hidden word into $q=m_0\lceil\log_2(2m_0)\rceil$ pieces. In each ideal row take the product over its tests $S$ of $1-|S|+\sum_{j\in S}g_j$, where $g_j$ is the bit product of piece $j$. If all pieces are one, all rows are one. Otherwise at least half the rows are zero by isolation. The multilinear threshold at $\lceil3m_0/4\rceil$ recovers the AND, and any surviving error term has errors from at least $m_0/4$ separate rows. The proof uses integer polynomial identities, valid over $A'$. The rows occupy disjoint physical coordinates. With the block widths of Wang, the residual weight is at most $63r/64$ in an active initial layer, and $(1-d/(64J_0))r$ in an active short layer with $J_0$ groups per row. There are no new coordinates outside the parent support.

To define the next coefficients, take the Fourier transform of the formal residual and truncate to these permitted children. For a short-layer visit guess the old bit and all raw mask digits for the row at that occurrence. Use the indicator $X$ or $1-X$ per guess, accumulating the counter modulo $M_0$ and multiplying by the table entry at the end of that row. Digits representing an invalid residue can be interpreted by reduction modulo the period. Only the actual digits survive honest evaluation. Repeat visits have separate guesses and retain their prescribed order. The initial layers use linear forms instead. This gives fixed formal coefficients for the next layer, so each later public estimate is computable from the prefix without the seed. Truncation is correct at **every** honest seed by the support calculation. No probabilistic error bound is used.

Summing the layer identities telescopes. Apply $\pi$ to obtain (P). All prefix contributions combine into one $R$-valued function. For the terminal frequencies expand the remaining $A'$ coefficients in the power basis and take the corresponding coordinates of the functional $B\mapsto\pi(\chi_t(u) B)$ as $m(u)$. Even listing all $\varphi(K)$ coordinates costs only a polynomial factor in $n$. This decomposition is independent of any payload.

## Costs and the evaluation algorithm

Here are the bounds needed for the composition. They also specify how much of the original evaluation argument is being invoked.

* Take $H_0=n(a+2)$, grow it by $2^{16}$ per initial layer, and take $R_0=\lceil2048\log_2(a+2)\rceil$ such layers. Choose $K$ the least $\ell$-power strictly exceeding $H_{R_0}$. This dominates all row degrees, has $\log K=\Theta(a)$ and $K=n\,\mathrm{poly}(a)$. Active weights shrink geometrically. The initial inactivity threshold is $O(a)$, so the cap after these layers is at most $n/a^{10}$ for large $n$, using the same deterministic caps as Wang (49).
* Put $b=\lceil C a\log_2(a+2)\rceil$ with a sufficiently large fixed constant. Take the groups of Wang Lemma 6, with $k=\Theta(b)$, $J_0=\Theta(b/\log b)$, $d=\lfloor J_0/16\rfloor$ and $O(\log b)$ physical coordinates per group. Use $R_1=\lceil128aJ_0/d\rceil=O(a)$ short layers. The remaining support has size $O(b)$. Choose the period using the coarse bound in [03-periodic](03-periodic.md), replacing the column count by $\ell^k$ if convenient. The mask width $W=\lceil\log_2 M_0\rceil$ is $O_{p,s}(b)$. The dealer need not know a selected minor.
* In each short layer use $H_{j+1}=2^{16}(1+k f W) H_j$. Each of the $O(H_j)$ selected visits emits at most $1+k f W$ labels, by the same slot count as Wang (43). Thus $\log H_{\rm final}=O(a)+O(a)\log(O_{p,s}(b^2))\le b$ for large enough $C$. The leading coefficient of $a\log a$ on the left is independent of fixed $C$. Hence $h\le2^b$ in every call. The number of hidden labels multiplies by at most $1+W_j D_j$ per layer where $D_j$ is (54) and $W_j$ the corresponding mask width. The initial and late logarithms of $D_j$ are respectively $O(a^2)$ and $O(a\log a)$. Summing yields $O(a^2\log a)$ for log seed length. The same bound holds for log prefix length and for the logarithm of the terminal dimension by counting supports of size $O(b)$.
* A long ordered word sum cannot be expanded naively. Use the reverse matrix requests in Wang App. A, eq. (59). At a fixed parent and frequency point, a threshold monomial creates $O(m_0\log(2m_0))$ slots. The transition state holds the unassigned and current slots, the output pointer and the incoming matrix index. In an initial stage the log-width increase is $O(r+\log H_{\rm final})$. For short layers additionally store one vector of $kf$ residues per selected row. Each bit guess is a separate transition weighted by the requested matrix for a one, or the padding matrix minus that matrix for a zero. The log-width increase is $O(r(W+\log n)+b)$ since $m_0 k f=O(r)$. For a public estimate accumulate the actual offsets without guessing. Counter states now wrap modulo $M_0$ so their width cannot exceed this bound.
* Enforce the support caps **before** allocating states. On every retained path the sums of active parent weights are $O(n)$ initially and $O(n/a^{10})$ later. Total log-width is $O(n)$. A child, Fourier point, threshold subset and term type need $O(r)$ bits per active edge. Inactive edges are unique. Thus even counting partial reverse paths costs $2^{O(n)}$. Scanning possible parents per reverse node, working on the slot matrices, and generating isolation sets and dictionaries all fit in $2^{O(n)}$. Periodic tables cost $2^{O_{p,s}(b^2)}=2^{o(n)}$. The base request multiplies one linear combination of matrices per initial address position. This uses the order of the word, without commuting the matrices or merging repeated guesses. The resulting per-point bound is $2^{O(n)}=N^{O(1)}$.
* For finitely many small sizes one can use additive sharing of the point-function truth table. This convention does not convert the asymptotic parameters into practical ones.

## Keys, exactness and privacy

For each fixed $i$ the map from $\rho$ to $\tau$ is a bijection. Recover $\alpha$ from $u$ and $i$, then invert all fresh translations in layer order. Every old label is then known when needed. Uniformity is on the product of the actual residue sets, even if the bit encodings have unused strings. The first key therefore has a fixed law.

For a fresh uniform $h\in R^{\dim m}$, issue $\tau$, $(\rho,h)$ and $(\rho,h+m(u))$. Evaluate (P) using the three outputs specified in [02-targets](02-targets.md). The second key has a fixed law by construction. Conditional on each $\rho$, the third pad is uniform for every target. This proves single-key privacy. Any two keys may be correlated. For a payload bit use the true target for one and the reserved address for zero, evaluating only on genuine domain points. For a full residue take fresh independent runs per digit and add their shares with public powers of two. This hides the bits as well as the address. Decompose a fixed finite abelian group into cyclic prime-power factors and run independently in each component. No field representation of a database entry is involved.

## A concrete one-layer check

Run `python research/check_toy_dpf.py`. This is a complete small DPF, using a specialized one-layer reduction with no asymptotic row tests. It has three genuine addresses and a fourth dummy address, payloads in $\mathbb Z/4$, two hidden bits and four masks modulo 8. The script first checks that the 32-period table in the local test repeats every eight positions.

On $\mathbb F_3^2$ the two conjugate characters for direction $(1,j)$, $j=\pm1$, sum to 2 at phase zero and $-1$ otherwise. Expand this sum on $u-(z\oplus\alpha)$ in the two hidden bits. Mask them using the first coordinate of the ternary probe at $g=u_1-ju_2$. Replace each nonconstant product by a table lookup for the whole subword. Each error is mean zero in $g$. Adding either nonzero frequency on $(1,-j)$ to either sign of $(1,j)$ cancels a coordinate. The two axis directions and the constant need no estimate. The Fourier factor $1/9$ equals one modulo four. The residual on binary $u$ is therefore affine in $u_1,u_2$. The seed evaluator finds the three coefficients by hypothetical evaluation on the four possible public addresses, checking the mixed difference vanishes. This last enumeration is appropriate only for the toy size.

The run verified all four permutations of 16,384 prefixes and all four permutations of 64 pads. It checked all 12,582,912 primitive combinations of seed, pad, target (including dummy) and genuine evaluation point. It also exercised 36 full-payload cases with two fixed sample tapes. Full two-run correctness follows by addition, with fresh independent tapes required in actual key generation. The experiment does not test the full large-parameter recursion or its time bound.
