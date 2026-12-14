# Stress tests for the proposed DPF target

14 December 2026. Two checks change how the target in [04-three-party](04-three-party.md) should be evaluated. All logarithms are binary. Set $n=\lceil\log_2(N+1)\rceil$ and $a=\lceil\log_2(n+2)\rceil$.

## 1. A stronger size-only competitor

A direct lift of [Bhattacharyya 2612.01538v1, Lemmas 4–6](https://hexagonmath.org/pdf/2612.01538v1) gives a useful comparison. This is a deduction here, not a result stated in that paper. It is specific to powers of two. It gives no polynomial-time evaluation bound.

Work modulo $2^s$. Use binary $u=i\oplus\alpha$ and the same raw bits $g$ and fresh translated prefix bits $v_{pj}=b_{pj}\oplus ((1-u_p)g_j)$ as in that paper. The expression for a unit column starts as a multilinear polynomial in $u,\alpha$ over the ring (use $x\oplus y=x+y-2xy$). Each monomial has at most $n$ public and $n$ hidden variables. Keep terms separately along a path of substitutions.

For an active monomial $M=u^S\prod_{j\in I}g_j$, let $r=|S|$, $D=|I|$. Its nonzero scalar coefficient has valuation $t<s$. With the constant $K$ of the binary row lemma and $h=\lfloor r/(2K)\rfloor$, assume $K(h+\log(D+1))<r$. The binary construction supplies a public bit polynomial $H_M$ in $u_S$ and the prefix bits on $S\times I$. Its degree **in the prefix bits $v$** is at most $D+2h$. Indeed each set digit of a row exponent supplies at most one linear factor in $v$ after Frobenius expansion in the binary extension field. Taking the bit projection and multilinearizing retain this bound. The honest binary residual $M-H_M$ has public degree at most $r-h$ and hidden degree at most $D+2h$.

Lift this multilinear polynomial coefficientwise to zero and one and add the resulting ring-valued polynomial of the prefix to the public accumulator, with the old scalar coefficient. There is no need for its ring value to be a bit. Form the new residual by subtraction, using the **integer** expression

$$
v_{pj}=b_{pj}+(1-u_p)g_j-2b_{pj}(1-u_p)g_j.
$$

Collect and multilinearize within this substitution before splitting into its children. The following bounds apply.

* No new public variable enters. The hidden degree is at most $2(D+2h)$.
* A child with unchanged coefficient valuation survives after division of the parent coefficient by $2^t$ and reduction modulo two. The binary lemma therefore bounds its degrees by $r-h$ and $D+2h$.
* Every other nonzero child has valuation at least $t+1$. Such a step can occur at most $s-1$ times along a path. No division is implemented by the protocol.

Take $1\le s\le a$. The sum of $h$ on the unchanged-valuation steps along a path is at most $n$, since the public support never grows. On the remaining steps $h\le n$. Consequently $D\le 2^s(3n+2sn)$ is a common bound (apply the possible doublings to all additive increases). Its logarithm is $O(a)$. Choose a sufficiently large constant cutoff times $a$ so the binary lemma's hypothesis always holds above the cutoff. Terms with $D=0$ are public already. There are $O(a)$ constant-factor decreases of public support and at most $a$ other active steps. Use a fixed common array of fresh pads each round, for every public coordinate and every current hidden bit, independently of the column or actual terms. The raw seed length multiplies by $1+n$ per round. The full prefix is a permutation of the seed for each target. Listing the terminal public monomials incurs only $2^{O(a^2)}$ coordinates. The three-key splitting and dummy-address payload method of [04](04-three-party.md) thus give **size** $2^{O(a^2)}$ even at $s=2$.

This competitor rules out using the fixed-modulus key exponent alone as the case for periodic interpolation. Its table entries could cost much more than $N^{O(1)}$ to compute. In particular the argument gives no efficient ordered evaluation for the entire family of lifted row polynomials. It would be a mistake to infer that an efficient evaluation is impossible. For $s=a^2$ the same direct count allows $O(a+s)$ rounds and a cutoff $O(a+s)$, giving only a cubic bound on log key length.

## 2. Check a growing family without a hidden group constant

The periodic approach instead gives the following sharper target for verification. Require the **same** construction and constants for $2\le s\le a^2$, with output $\mathbb Z/2^s$, fixed-length fair bits, perfect one-party privacy, additive recovery for every tape, and evaluation in $N^{O(1)}$ bit time. The proposed key bound is $2^{O(a^2\log(a+2))}$ bits per party, including the payload. This particular range is a convenient test, not asserted to be maximal.

To check uniformity, in [03](03-periodic.md) take $\ell=3$ and $p=2$. The number of variables is $O(b)$, $b=\Theta(a\log(a+2))$, the cleared determinant degree is $2^{O(b)}$, and the thickened degree increases by a factor at most $s$. The initial mask width is $s$. A short mask needs only

$$
W=s+\lfloor\log_2\max(1,s B_*)\rfloor=O(a^2+b).
$$

Use $B_*=2m\ell^k2^b$ as a safe public upper bound in the notation of [03](03-periodic.md). All widths concern single residues here. The whole periodic table, including the grid search, polynomial arithmetic and enumeration of the torus, takes $2^{O(b(a^2+b))}=2^{o(n)}$ bit operations. Coefficient arithmetic on $s$ bits has polynomial overhead. There are $O(a)$ short stages and $\log(1+kfW)=O(\log(a+2))$. Thus the final log word length is still at most $b$ for a sufficiently large fixed constant in $b$. In the reverse evaluation, $O((n/a^{10})(W+\log n))=O(n)$ absorbs the late counter widths. Initial masks are linear forms in $s$ bits and require no such counters. The dictionary estimates of [04](04-three-party.md) continue to hold. The payload takes $s$ independent instances, with logarithmic cost increase $O(\log(a+2))$ in the log key bound.

There is a simple **same-model control** at these growing parameters. Keep only the initial polynomial probes for $O(a)$ rounds in the ring, as explained in [02](02-targets.md). Their root order remains polynomial in $n$, since word lengths still grow by a constant per layer. Charging $s$ per masked coordinate changes log dictionary growth by $O(\log a)$ per round. This gives log key length $O(a^3)$ and polynomial evaluation even when $s=a^2$. The candidate saving is from replacing most of those layers with small groups enabled by the periodic interpolation identity. Neither comparison is a lower bound.

## Decision rule

The first question for an independent check is whether a prefix evaluator can perform the reverse ordered-word requests in [04](04-three-party.md) with only its own key, and whether the support caps and generation costs apply for all $s\le a^2$. A superpolynomial evaluation overhead would remove the main advantage at fixed modulus. A different construction attaining the same or better rate with the same time and privacy guarantees would also change the priority. Published binary code length, or an odd prime selected by a construction, alone cannot settle either comparison.
