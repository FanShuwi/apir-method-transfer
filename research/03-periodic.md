# A periodic integer interpolation test for prescribed output rings

Research note, 14 December 2026. This is a local algebraic result. Its application still has to pass the recursion, privacy and cost checks. The starting matrix is the Laurent matrix of [Wang, 2612.01306v1, §11, (33)](https://hexagonmath.org/pdf/2612.01306v1). The finite-box inversion in that paper expressly keeps translated addresses outside the input box. Identifying those addresses modulo a period can destroy the argument.

## The translation problem

Fix $R=\mathbb Z/p^s$ for prime $p$ and $s\ge1$. Use $\ell=3$ for $p=2$ and $\ell=2$ otherwise. Put $A=R[\omega]=R[Z]/(\Phi_\ell(Z))$, with $\omega$ the class of $Z$. Then $A/pA$ is a field. For $p=2$ the polynomial $Z^2+Z+1$ is irreducible over $\mathbb F_2$; for odd $p$ we just have $\omega=-1$. An element nonzero modulo $p$ is a unit in $A$ since $p^s=0$.

More generally take any matrix $M$ with $r$ rows and $c$ columns whose entries have the form

$$
M_{g,j}(T)=a_{g,j}T^{v_{g,j}},\quad a_{g,j}\in A,\quad v_{g,j}\in[-H,H]^m\cap\mathbb Z^m.
$$

Assume full column rank over the rational function field of $A/pA$. For any constant target $t\in A^c$ we seek functions on a **common finite torus** satisfying

$$
\sum_g a_{g,j} P_g(B+v_{g,j})=t_j
\quad\text{for every }j,\ B\in(\mathbb Z/M_0)^m. \tag{1}
$$

The right side must be independent of $B$. Full Laurent rank alone would not imply invertibility of the whole matrix of periodic translates. We need only constant right sides.

## Construction by extraction of a Newton coefficient

Choose $c$ rows giving a nonsingular minor modulo $p$ over the function field. Use the Laurent determinant $D$ of this square matrix and its adjugate to obtain a row $W$ (padded with zeros off the chosen rows) with

$$
W M = D t^\top.
$$

Here $W$ on the chosen rows is $t^\top\operatorname{adj}(M_{\rm sub})$. Multiply both $W$ and $D$ by $\prod_i T_i^{cH}$ to make them polynomials. This leaves the equality intact. Call the new scalar polynomial $D$ again. Its total degree is at most $B_*=2mcH$. Substitute $T_i=1+X_i$ in both sides. Use graded lexicographic order, beginning with degree zero. The determinant stays nonzero modulo $p$ as translation of polynomial variables is invertible.

Let $\alpha$ index the first coefficient of $D(1+X)$ nonzero modulo $p$, with value $u$ in $A$. Split $D(1+X)=L+F$ into the terms **strictly before** $\alpha$ and all remaining terms. Every coefficient of $L$ is in $pA$. The following multiplier removes these earlier terms exactly, including over nonreduced rings.

$$
U=\sum_{j=0}^{s-1}(-L)^j F^{s-1-j},\qquad
U(L+F)=F^s-(-L)^s=F^s.
$$

The first monomial of $F^s$ is $X^{s\alpha}$ with unit coefficient $u^s$. For every integer vector $B$, even with negative coordinates, $(1+X)^B$ is a formal power series with constant term one. The order is compatible with multiplication. Consequently

$$
[X^{s\alpha}]\,(1+X)^B F^s=u^s .
$$

Now set

$$
P_g(Y)=u^{-s}[X^{s\alpha}]\,
  (1+X)^Y U(X) W_g(1+X). \tag{2}
$$

Inserting $Y=B+v_{g,j}$ and summing gives (1) on the integer lattice by the adjugate identity. Equivalently, (2) is an explicit linear combination over $A$ of $\prod_i\binom{Y_i}{j_i}$ with $\sum_i j_i\le s|\alpha|\le s B_*$. Evaluate these as integers before reduction. The denominator $j_i!$ need not be a unit. The only normalization here is the inverse of a certified unit. In particular there is no need to invert the determinant at $T=1$, where it can vanish.

**Period.** Let $J=\max(1,s B_*)$ and choose any $M_0=p^w$ with $w\ge s+\lfloor\log_p J\rfloor$. For $1\le j\le J$,

$$
v_p\binom{p^w}{j}
\ge w-v_p(j)\ge s
$$

by $j\binom{p^w}{j}=p^w\binom{p^w-1}{j-1}$. The binomial convolution for $Y_i+p^w$ now shows the difference vanishes modulo $p^s$ in every coordinate. Equations (1) therefore descend to the torus, for every wraparound. Using $J=\max(1,s|\alpha|)$ after selecting the minor suffices as well. Arbitrary cyclic periods, including those coprime to $p$, do not have this property.

**What came from v6.** The adjugate leaves a scalar to be normalized. Passing to integer-valued binomials prevents factorial primes from obstructing small characteristic. Here the scalar is a determinant **polynomial**, and the usable unit is a coefficient in its expansion at one, after removing nilpotent terms. This changes the address space on which an identity holds. Merely reducing Wang's finite table modulo the output ring does not accomplish that. There is no second Bézout branch for a single prescribed $p^s$.

## Applying the criterion to the deficit matrix

In (33) of Wang, $g\in\mathbb F_\ell^k$, $f=\ell-1$, $m=kf$, and $v(g)$ concatenates the integer power-basis coordinates of $\omega^{g_i}$. Columns are indexed by $(h,\eta)$ with $0\le h\le H=2^b$ and fewer than $d$ nonzero groups of $\eta$. Use $a_{g,j}=\omega^{-\eta\cdot g}$, $v_{g,j}=h v(g)$, $t_j=\ell^k[h=0][\eta=0]$. The scale in Wang (32) is now one.

For clarity, here is why the required rank is available. Use Lemma 6's $J_0=\Theta(b/\log b)$ groups of $e=\Theta(\log b)$ symbols each, $k=J_0e$, $d=\lfloor J_0/16\rfloor$, with the constants there. Over the algebraic closure of the residue field specialize a different auxiliary prime $q_j\in[1024b,2048b]$ to each group, omitting at most one that equals $p$. Inside a good group take a primitive $q_j$-th root $\xi$. In digit position $i$ starting at zero, put $c_i=\ell^i$. For $\ell=2$ specialize the variable to $\xi^{-c_i/2}$ (exponents modulo $q_j$). For $\ell=3$ specialize the two variables to $(\xi^{-c_i},1)$. In either case, up to a nonzero common scalar the group vector is $(\xi^{ht})_{0\le t<\ell^e}$. Distinct residues of $h$ give independent vectors by Vandermonde, so change basis to pin each one to a distinct coordinate. Two deficits differ on more than $2(d-1)$ good groups by the product bound on primes dividing their nonzero difference. Character modulation disturbs at most $d-1$ groups per column. Supports of the two transformed families are disjoint. At fixed $h$ the columns are independent characters times an invertible diagonal, since $p\ne\ell$. This proves the needed rank over the original function field by extension of scalars.

Here $c\le r=\ell^k=2^{O(b)}$, $H=2^b$, $m=O(b)$. For fixed $p,s$ the period has $O(b)$ bits. The table and a deterministic construction fit in $2^{O_{p,s}(b^2)}$ bit operations. One way to select rows is ordinary field elimination modulo $p$ after a grid evaluation in an extension of size exceeding the degree bound and avoiding zero coordinates. A nonzero cleared minor cannot vanish on the entire grid. Enumerate the grid until the rank is full, keeping its pivot rows. A finite extension of sufficient size can be constructed by exhaustive search at these parameters. Over $A$ compute the polynomial determinant and cofactors by division-free arithmetic (e.g. the Berkowitz characteristic-polynomial algorithm). Each coordinate degree is $2^{O(b)}$ and there are $O(b)$ variables. One may truncate intermediate products above the needed degree in the cleared polynomial computation, or first clear entries by $\prod_i T_i^H$ and account for its extra factor in the adjugate. The same bounds apply to (2) and filling all table entries. This cost concerns public generation, not key length.

## Exact small checks

Run `python research/check_periodic.py` from the repository root. The script uses integer arithmetic and no external packages.

* For a ternary logical symbol use slopes $(1,0,-1)$, i.e. keep just the first coordinate of $v$, and require deficits $0,1,2$. The scalar matrix is Vandermonde at $T,1,T^{-1}$. Its determinant has order 3 over the integers at $T=1$ but order 4 modulo 2. The test uses the Laurent series directly. The multiplier above handles the lower, even coefficient. Modulo 8 the script also checks that simply powering the determinant leaves a nonzero earlier term.
* Modulo 4 the Newton rows from (2), with trailing zeros suppressed, are $(2,2,0,3,2)$, $(2,1,1)$ and $(3,1,3,1,2)$. All 96 equations for period 32 pass. Folding the same entries to period 4 fails already at $h=1,B=0$, with row values $(0,2,0)$. The guaranteed period need not be minimal.
* To test nonconstant frequencies, take three independent ternary sites of one symbol, use the same $h$ at each site and combine the three local values by $xy+xz+yz-2xyz$. At a common ideal bit the linear error terms cancel. The script checks all $3\cdot32^3=98{,}304$ combinations of deficit and effective noise, summing over 27 symbols in each. The unused second coordinate of every symbol is irrelevant. The constant sum and all six weight-one Fourier zeros pass, the latter by equality of the three marginal sums on each site. The scalar tests also pass at moduli 2 and 8.

These are tests of a small local instance and of the thickening step from mod 2 to mod 4 and mod 8. The three-site check uses a separate product construction of the table. It does not instantiate the asymptotic prime-string matrix or an entire distributed point function.
