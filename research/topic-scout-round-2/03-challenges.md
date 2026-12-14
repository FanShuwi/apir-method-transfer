# 3. Short Bézout coefficients for three accepting challenges

## What the literature actually asks of extraction

[Albrecht and Lai, 2021/202](https://eprint.iacr.org/2021/202), §3, Definition 7, and §3.3, Lemma 3 and the paragraph after Theorem 4, already discuss weak subtractive sets and small combinations of challenge differences. Membership of 1 in the difference ideal is necessary for the unscaled algebraic identity. Residue-field obstructions persist even with several differences. Claiming novelty for using an extended gcd here would be unwarranted.

[Klooß, Lai, Nguyen and Osadnik, 2024/1972](https://eprint.iacr.org/2024/1972), §§2.1, 4.2, Definition 4 and Theorem 2, separate challenge size, expansion and inverse expansion. Their §5 uses the pairwise inverse in norm bounds. Fix distinct odd primes $p<q<2p$, conductor $f=pq$, $\zeta=\zeta_f$, and $R=\mathbb Z[\zeta]$. Write $|x|_*=\max_{\sigma}|\sigma(x)|$ over the complex embeddings. It is the multiplier norm for canonical Euclidean length. Theorem 2 supplies $p$ consecutive powers of $\zeta$ with expansion 1. For two different exponents whose difference is a unit modulo $f$, the difference of roots is a ring unit, and

$$
|(\zeta^a-\zeta^b)^{-1}|_*=(2\sin(\pi/f))^{-1}=\Theta(f).
$$

Indeed every unit residue appears under Galois conjugation. A nonunit exponent difference between distinct roots gives prime-power order and loses invertibility. Thus reordering or thinning the roots cannot improve this pairwise norm while keeping two-response unscaled extraction. These facts refer to the local extraction step. The cited paper has other mechanisms addressing end-to-end gaps.

## Proposed target with the transcript cost included

Find a polynomial-time constructible $E\subset\mathbb Z/f$ of size $\Omega(p)$ with injective reductions modulo both primes. For **every** three distinct $a,b,c\in E$ find $A,B\in R$ efficiently such that, writing $d=\zeta^a-\zeta^b$ and $e=\zeta^a-\zeta^c$,

$$
A d+B e=1,\qquad |A|_*+|B|_*=O(f^{5/6}).
$$

The exponent is a research target motivated by the four-response comparison below. The pairwise formula is also a fallback upper bound in this three-response model. I found no quantitatively tight benchmark for this exact strengthened norm question.

For example, consider the linear verification equation $Fz_x=t+\zeta^x v$ modulo an integer modulus, with common first message $t$ and $\|z_x\|_{\rm can}\le\beta$. Then $A(z_a-z_b)+B(z_a-z_c)$ maps to $v$ with canonical norm at most $2\beta(|A|_*+|B|_*)$ before modular reduction. This is extraction of a witness to the indicated linear equation. For uniform challenges and a fixed first message, needing three distinct accepting challenges changes the basic exceptional fraction from $1/|E|$ to $2/|E|$. Rewinding, additional checks, special soundness under composition, and reduction to a complete lattice protocol require separate work. In particular three transcripts cannot simply replace two in an existing proof.

The two differences cancel the common term, just as the old elimination step cancels a nuisance column. Their ideal is already the whole ring. The transferable optimization is to take the **whole family** of Bézout solutions after cancellation and control their size. This question tests archimedean size with fixed expansion, unlike the all-characteristics determinant test in HSS.

## Two inexpensive tests

1. In every unit dilation $uE$ modulo $f$, measure the shortest cyclic interval containing three points, in steps. Call the minimum over dilations $L$. If three points have span $L$, one embedding has both difference lengths at most $2\pi L/f$. Hence $|A|_*+|B|_*\ge f/(2\pi L)$. The consecutive challenge set has $L=2$. This rules it out even for three responses. It also rules out any family with $L=o(f^{1/6})$ for the stated target.
2. Run `python3 check_challenges.py` with NumPy. For $f=143$, the eight exponents $(0,1,109,81,80,139,115,85)$ have $L=5$, verified over all 120 embeddings. One way to search is to build a set greedily, rejecting repeated residues and every new triple lying in a forbidden short dilated interval. The script checks the witness without relying on the search. It verifies exact ring identities by integer reduction modulo $\Phi_{143}$ for all 56 triples (one ordering per triple). The worst numerical pair cost is 22.760988. Rounding the continuous correction to nearest integers gives worst sum 31.608340. Greedy single-coordinate changes on the solution line recover 22.760988. These floating-point figures give **no strict finite win**. They are not lower bounds on integral optima.

## Why the interval test nearly captures the algebra

Here is a preliminary reduction, independent of any protocol. In the product of archimedean embeddings the coordinatewise least Euclidean norm solution is

$$
(A_*,B_*)=(\bar d,\bar e)/(|d|^2+|e|^2).
$$

At each embedding at least one distance from the anchor is $\Omega(L/f)$, since otherwise the three points fit in a shorter interval around it. Consequently both coordinates are $O(f/L)$. Write the solution as $(d^{-1}-e w_*,d w_*)$ with $w_*=B_*/d$. Values at conjugate embeddings are conjugate, so $w_*$ has a **real** coefficient vector in the power basis of $R\otimes\mathbb R$. Round each real coefficient independently to a neighboring integer with the same expectation. At each embedding the error is a sum of at most $\varphi(f)$ independent centered bounded terms multiplied by roots of unity. Applying Hoeffding to real and imaginary parts and a union bound gives a simultaneous error $O(\sqrt{f\log f})$ with positive constant probability. Because $|d|_*,|e|_*\le2$, the resulting exact solution satisfies

$$
|A|_*+|B|_*=O(f/L+\sqrt{f\log f}).
$$

The real solution can also be computed inside the rational cyclotomic field using complex conjugation as an automorphism. For the finite experiment an inverse Fourier transform with zero coordinates at nonprimitive frequencies chooses a redundant real representation of length $f$ instead. Nearest rounding there is a heuristic. The concentration argument concerns unbiased rounding. It can be implemented by rounding rational power-basis coefficients. Norm estimates with additive slack suffice to select a trial because the exact identity survives every rounding.

**Why compare with four responses?** Start with the graph of a random injection from $\mathbb Z/p$ into $\mathbb Z/q$ in CRT coordinates. A prescribed four-point set is included with probability at most $1/(q(q-1)(q-2)(q-3))$. There are at most $f^2 H^3$ dilated four-point configurations of span below $H$ by choosing a dilation, start and three offsets. For $H=c p^{1/3}$ with small absolute $c$, deleting one vertex per occurrence leaves $\Omega(p)$ points. This gives the scale $H\asymp f^{1/6}$ for **four** points. The same rounding argument extends by using one unit pivot and two free coordinates. The elementary deletion estimate for triples is only $O(p H^2)$. It does not give growing $H$ at that density.

## A weaker asymptotic check for triples

There is some room between constant span and the target. The equal-radius layer is the classical Behrend idea. See [Abboud and Bodwin, Lemma A.1](https://www.weizmann.ac.il/math/AmirAbboud/sites/math.AmirAbboud/files/uploads/3088511.pdf) for the average-free version. Here one also has to avoid wraparound relations under unit dilations and collisions in two CRT projections. The following is a working argument, with no claim of priority. Take a box $\{0,\ldots,D-1\}^7$ with $D=\lceil p^{1/5}\rceil$. A common squared-radius layer has at least $D^7/(7D^2+1)$ points. Keep $m=\lfloor c_0 p\rfloor$ of them for a sufficiently small fixed $c_0$. Choose a uniform linear map $x\mapsto w\cdot x\bmod f$ with seven independent coefficients. Let $H=\lfloor c_1 p^{3/35}\rfloor$.

* Except with probability at most $(4HD+1)^7/f$, no nonzero integral vector of sup norm at most $2HD$ lies in its kernel. Each such vector has a unit coordinate for large $p$, and $7(3/35+1/5)=2$. Take $c_1$ small to make the bound less than $1/4$.
* The expected number of point pairs colliding modulo either prime is at most $\binom m2(1/p+1/q)$. By Markov's inequality with $c_0$ small there is simultaneous success with fewer than $m/2$ colliding pairs. Delete one endpoint per collision.
* Three distinct surviving images lying in a dilated interval of span at most $H$ would have successive gaps $r,s>0$ with $r+s\le H$. Their preimages $x,y,z$ then obey $s x-(s+r)y+r z=0$ modulo the linear map. The vector is in the tested box, so it is zero over the integers. This puts $y$ strictly between two other points of the same Euclidean sphere, a contradiction.

Thus the screen supports a weaker $L=\Omega(f^{3/70})$ and an algebraic $O(f^{67/70})$ bound by the preceding rounding estimate. Both random choices can be checked by enumeration in polynomial time in the conductor. This argument does not reach $5/6$ or give a new proof system. The next useful step is a denser construction avoiding short rational three-point relations in the CRT group, or an upper bound ruling it out. A full comparison with work on progression-free sets with varying coefficients and on short Bézout solutions would be needed before any novelty claim.
