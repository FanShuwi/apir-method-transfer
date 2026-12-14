# How far the complementary-modulus argument goes in HSS

This is a preliminary algebraic check for [the same HSS question and literature](02-hss.md). It uses the arbitrary-rate formulation in [Blackwell–Wootters, full version, Theorems 10 and 12](https://arxiv.org/pdf/2403.08719) as motivation. The field results there do not supply the simultaneous integer matrix below. The local-to-global viewpoint also has precedent in [Cramer–Xing, §1.3](https://eprint.iacr.org/2019/1134). No novelty or optimality claim is intended.

**Candidate intermediate bound.** For every $s\ge4$ put $j=\lceil\log_2(s-1)\rceil$. A single integer decoder appears to suffice over all finite commutative unital rings for

$$
\ell=(s-2)j-1\quad\text{outputs from}\quad sj\quad\text{downloaded elements}.
$$

Use the same one-private replicated sharing and quadratic functions as in [02](02-hss.md). This loses **one output in the entire batch**, or $1/(sj)$ in rate. It does not attain the exact optimum. The integer descriptions below can be large, even when their bit lengths are polynomial. Arithmetic operation count and upload size are not optimized.

## Why one extra check row matters

Let $n=s-1$. Form a $(2j+1)\times sj$ check matrix $H$ from one infinite block and $n$ finite blocks indexed by $0\le i<n$,

$$
H_\infty=\begin{pmatrix}0\\I_j\\0\end{pmatrix},
\qquad H_i=\begin{pmatrix}I_j\\M_i\\ i\,r\end{pmatrix},
\qquad r=(1,\ldots,1).
$$

The columns of $H_0,H_\infty$ and the first column of $H_1$ give a unit maximal minor. Normalize on those columns and use the systematic integral kernel basis $G$ as in [02](02-hss.md), now with $\ell$ rows. If every pair of blocks has full column rank over every prime field, then $G$ on the other $s-2$ blocks has full row rank over each such field. Indeed a dependence would give a nonzero kernel vector supported on just that pair. Its survivor minors therefore have gcd 1 over the integers. A Bézout combination of embedded adjugates supplies an integer right inverse and implements every output basis vector. There are just $\ell+1$ maximal minors per survivor set.

Pairs with infinity are automatic. For finite $i\ne h$ the condition reduces by subtraction to full column rank for

$$
\begin{pmatrix} M_i-M_h\\(i-h)r\end{pmatrix}.
$$

This rectangle leaves room for different maximal minors to work at different primes. The square test in [02](02-hss.md) gives no such freedom.

## Construction to check

1. **Cover small primes.** Put $B=j\binom n2$ and let $P$ be the product of primes $\le B$. Choose $j\times j$ integer matrices $R_i$ by entrywise CRT so that every difference is invertible modulo every prime dividing $P$. For a prime $l\ge n$ take $iI$. For $l<n$ take multiplication by $n$ distinct elements in the degree-$j$ extension of $\mathbb F_l$ (one matrix per element). For polynomial-time enumeration one may instead partition $j$ into summands of sizes in $[a,2a-1]$, $a=\lceil\log_l n\rceil$, and use a direct sum of multiplication matrices. Allocate one block per full group of $a$ and add the remainder to the last block. Each field has size at least $n$ and below $l n^2$, so even brute-force search for an irreducible polynomial is polynomial in $s$.
2. **Make the exceptional primes finite.** Write $J=\operatorname{diag}(1,\ldots,j)$ and $C_i=R_i+iPtJ$. For $D=C_i-C_h$, use the integer
   $$
   \Delta(D)=\det\begin{pmatrix}r\\rD\\ \vdots\\ rD^{j-1}\end{pmatrix}.
   $$
   As a polynomial in $t$ its leading coefficient is $((i-h)P)^{j(j-1)/2}$ times the nonzero Vandermonde on $1,\ldots,j$. The product over pairs is nonzero. Try consecutive nonnegative $t$ up to its degree $\binom n2\binom j2$ to make all determinants nonzero over $\mathbb Z$.
3. **Repair those primes without disturbing the rest.** Set $M_i=C_i+iPxI$ with one integer $x$ still free. For $l>B$ with $\Delta(D)\ne0\bmod l$, a vector $v$ killed by the displayed rectangle would have $rv=0$ and $Dv=-(i-h)Pxv$. Thus $rD^a v=0$ for every $a$ and $v=0$. This works for **every** $x$. For $l>B$ dividing at least one $\Delta$, choose $x\bmod l$ so that
   $$
   F(x)=\prod_{i<h}\det(C_i-C_h+(i-h)PxI)
   $$
   is nonzero modulo $l$. Its degree is $B<l$ with nonzero leading coefficient, so one of $0,\ldots,B$ works. Combine these choices by CRT. All corrections vanish at the small primes.
4. **No factorization oracle is needed.** Take $K=|\prod_{i<h}\Delta(C_i-C_h)|$ and strip all factors supported on $P$ by repeated gcd. For each candidate $b=0,\ldots,B$, take the largest divisor $g$ of the still unassigned $K$ that is coprime to $F(b)$ by repeatedly removing common factors from a copy of $K$. Assign $x=b\bmod g$ and replace $K$ by $K/g$. Each prime power is assigned intact. The argument above exhausts them. The number of primes in the small-prime product, the matrix dimensions, the degrees, and the bit lengths of all integer products and CRT moduli are polynomial in $s$. Standard determinant and extended-gcd algorithms therefore suffice.

This is where both parts of v6 do work. Vandermonde isolates the bad characteristics for an auxiliary matrix, and the complementary prime tests certify a primitive image lattice. The adjugate/Bézout step reconstructs within **one** download. The old Newton grid and its prime-power binomial filter are not needed.

## Minimal falsifier and results

For each finite pair, compute the gcd of all $j+1$ signed $j$-minors of the difference rectangle. A single gcd larger than one refutes the proposed lift. Run `python3 check_one_short.py`. The script uses one extension block per small prime on the tested sizes.

| $s$ | $j$ | outputs | finite pairs | CRT representatives used |
|---:|---:|---:|---:|---|
| 4 | 2 | 3 | 3 | none |
| 5 | 2 | 5 | 6 | 0 |
| 6 | 3 | 11 | 10 | 0, 2 |
| 7 | 3 | 14 | 15 | 0 |
| 8 | 3 | 17 | 21 | 0, 1 |
| 10 | 4 | 31 | 36 | 0 |

All 91 finite pairs have gcd 1. In these runs **none** of their top square determinants is a unit. The extra row is doing real work in this construction. The script also builds $G$, checks $HG^T=0$ over the integers and verifies every survivor rank over the five fields of orders 2, 3, 5, 7 and 101. These last finite-field checks are supplementary. The all-prime test is the exact gcd calculation.

The unresolved target remains $\ell=(s-2)j$ for growing $s$. Removing the row requires unit determinants simultaneously, even though the preceding argument only needs coprime minors. This distinguishes a useful transfer from a solution of the original rate question.
