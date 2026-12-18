# A Full Conditional Proof and Self-Contained Machine-Verified Archive for Erdős Problem #677 at $k = 8$ (Under GRH, Hasse–Weil Automorphy, and Weak BSD)

**Author:** Ethan Cheung Wang (`Ethan-prog-netizen`)  
**Version:** 4.1 (Full Self-Contained Conditional Proof — All Five Pillars Live-Verified Inside One Archive; v4.1 = v4.0 plus two expository clarifications in Theorem 4.7, no numerical change)  
**Date:** December 18, 2026  

---

## Abstract

We prove **Erdős Problem #677 at length $k = 8$** conditionally on the Generalized Riemann Hypothesis **(H1)**, Hasse–Weil Automorphy with finite-order vertical-strip growth **(H2)**, and the Weak Birch–Swinnerton-Dyer Conjecture **(H3)** for the thirteen smooth genus-3 plane quartic Jacobians $J_{A,B} = \operatorname{Jac}(Q_{A,B})$ ($(A, B) \in \mathcal{S}_8$): there exist **no** disjoint intervals of eight consecutive positive integers ($m \ge n + 8 \ge 9$) with equal least common multiples,
$$L_8(n) := \operatorname{lcm}(n+1, n+2, \dots, n+8) \ne \operatorname{lcm}(m+1, m+2, \dots, m+8) =: L_8(m).$$
The only positive integer pairs $(m, n)$ with $m > n \ge 1$ and $L_8(m) = L_8(n)$ are the seven overlapping pairs `(2,1), (4,3), (6,5), (7,5), (7,6), (12,11), (20,19)`.

Version 4.0 closes **100% of the verification boundary** left open in Version 3.1 (eliminating every unbundled external archive dependency) and incorporates both Section 3 requests from the Erdős Problem a Day review of v3.1 (`un78h4`):

1. **Pillar 1 (§2 — Unconditional):** Exact symmetric quartic factorization $P_8(n) = f(x)$, period-105 prime valuation structure, reduction to thirteen ratios $\mathcal{S}_8$, smoothness, genus 3, and single $\operatorname{Gal}(\overline{\mathbb{Q}}/\mathbb{Q})$-orbit at infinity.
2. **Pillar 2 (§3 — Unconditional, Upgraded per EPAD `un78h4`):** Complete overlapping classification ($n \le 162$), exact 256-bit C direct sweep ($1 \le n \le 10^6$, 0 disjoint collisions, 7 overlapping positive controls, 93-bit overflow proof), and complete intermediate-height exclusion ($10^6 < n, X = 2n + 9 < 2^{65537}$) with an **explicit Step 1 analytic remainder proof** ($\varepsilon = (13.25 + 2.75/\theta^2)/X^2 + O(X^{-4})$, rigorously $|\varepsilon| \le 40/X^2 < 10^{-11} \ll 10^{-8}$), Legendre + Worley exhaustion across 498,471 partial quotients (0 survivors), and **end-to-end planted-solution search controls** recovering all 7 overlapping pairs plus ~55,000–65,500-bit convergent and Worley solutions through the exact search loop. This forces $X = 2n + 9 \ge 2^{65537}$ and $V := y > x = (X^2 - 21)/4 > 2^{131071}$.
3. **Pillar 3 (§4.1–4.5 — Unconditional, Self-Contained Written Proofs & Live Code):**
   - Exact $J_{A,B}(\mathbb{Q})_{\mathrm{tors}} = 0$ (Katz $p \ge 3$), full degree-6 $L_p(T)$, Howe–Zhu geometric simplicity, algebraic bitangent verification, $\mathbb{F}_2$ RREF, and $H \notin 2J_{A,B}(\mathbb{Q})$ via $\mathrm{Frob}_{p_7}, \mathrm{Frob}_{p_9}$ (`k8_mw_torsion_simplicity_cert.py`).
   - Live PARI/GP certification of $\operatorname{End}_{\overline{\mathbb{Q}}}(J_{A,B}) = \mathbb{Z}$ and $J_{A,B}(K)_{\mathrm{tors}} = 0$ ($K = \mathbb{Q}((A/B)^{1/4})$) across all 13 curves (`k8_endz_and_ktors_pari.gp`), yielding a **5-line closure of Fatal Gap B**: $G_1, \dots, G_r, G_\infty$ are $\mathbb{Z}$-linearly independent in $J_{A,B}(K)$, and any obstruction subgroup $H \subsetneq J_{A,B}^{r+4}$ in Gaudron (2006) Theorem 1.1 / Prop. A.1 projects to a proper abelian subvariety $\Phi(H^0) \subsetneq J_{A,B}$, forcing $\Phi(H^0) = \{0\}$, $T_0(H) \subseteq W_0$, and $2 I \delta = d\Phi(u) = 0$, contradicting $\delta_3 > 0$.
   - Complete Arakelov/Grothendieck-trace proof of the stable Faltings height upper bound $h_F^{\mathrm{Fal}}(J_{A,B}) \le -\frac{1}{2}\log|\det(\mathrm{OmR})|$ (verified to 55 digits via dual $x/y$-projections in `k8_periods_dual_proj.py`, err $< 10^{-50}$).
   - Complete Faltings–Hriljac + 4-basepoint conic pencil + Riemann theta canonical height certification (with Mumford Negativity Lemma, effective discrepancy-divisor sign, 2-line projection-formula finite-intersection bound valid at singular $p = 2, 3$, exact $\frac{1}{4}\log B$ finite term at $P_\infty^+$, and two-pencil invariance $< 1.4 \times 10^{-19}$ on all 13 curves), plus live `mpmath.iv` uniform neighborhood certification on $v = 1/x \in [0, 10^{-6}]$ proving both $\widehat{h}_{2\Theta}([P - P_0]) \le 3\log V + C_h$ and $\|\delta(P)\|_\infty \le 0.25/V$.
   - Exact one-line real-conjugate identity yielding **$E = 2$ unconditionally** on all 13 curves (eliminating Gross–Harris oval-index bounds), canonical mod-$W$ reduction into $[-\frac{1}{2}, \frac{1}{2}]^3 \cdot W$, exact $W_0$ height lemma ($g_0 = 3, h^0(2\Theta) = 8, \widehat{\deg}\,\overline{t}_J \le 3\log\pi$), and live 100-digit `mpmath.iv` Bosser–Gaudron (2019) Prop. 4.4 + Gaudron (2006) Prop. A.1 (eqs. 111–113) bounds for all 13 curves (`k8_pillar3_complete_cert.py`).
4. **Pillar 4 (§4.6 — Unconditional, Live-Certified Inside This Bundle):** Standalone FLINT 3.0 C engine (`k8_pillar4_engine.c`) performing Grönwall-certified analytic-continuation ODE integration to **42,000–84,600 bits** across all 13 curves, exact `fmpz_lll` reduction with verified unimodular `det(U) = ±1` and `U*B == R`, 1024-bit `arb_mat` inverse-Frobenius and Cholesky Gram–Schmidt lower bounds (headroom `+222.8` to `+266.3` bits across all 13 curves, implied $V_0 \le 2^{70834} \ll 2^{131071}$ with **$> +60{,}237$ bits of overlap**, planted-solution negative tests rejected), cross-checked to `< 2.9e-20` against Python Gauss–Legendre AND independently cross-checked to **100 decimal digits (`<= 1.13e-100`)** across ALL 13 curves by PARI/GP's double-exponential `intnum` (`verify_pillar4_pari_100d.gp`).
5. **Local Conductors & Pillar 5 (§5–7 — Conductors Unconditional; Rank Equality Conditional on H1–H3):** Complete odd-prime conductors ($p = 3$ Sylow-3/Herbrand, $p = 5 \mid AB$ semistable model, $p = 7 \mid AB$, all 34 extra primes $p \ge 5$), complete 2-adic semistable models + biquadratic $C_2 \times C_2$ descent + Brumer–Kramer Theorem 5.5 for all 6 wild curves, and 60-digit `mpmath.iv` Bober $K = 10$ explicit-formula bounds certifying $r_{\mathrm{an}}(J_{A,B}) < r_{\mathrm{known}} + 1$ across all 13 baseline + 10 Tier-1 + 348 worst-case wild $L_2(V_4, T)$ Weil-polynomial runs (`w82_t1_k8_ef_interval_certified.py`).

---

## 1. Hypotheses and Honest Epistemic Scope

Our conditional proof of Theorem 1 uses three standard conjectures for the 13 genus-3 Jacobians $J_{A,B} = \operatorname{Jac}(Q_{A,B})$:

- **(H1) Generalized Riemann Hypothesis (GRH):** All nontrivial zeros of $L(J_{A,B}, s)$ lie on the critical line $\operatorname{Re}(s) = 1$.
- **(H2) Hasse–Weil Automorphy & Analytic Continuation:** The completed $L$-function
  $$\Lambda(J_{A,B}, s) := N_{A,B}^{s/2} (2\pi)^{-3s} \Gamma(s)^3 L(J_{A,B}, s)$$
  extends to an entire function of finite order $1$ (bounded in vertical strips away from poles of $\Gamma$, as guaranteed by automorphy), satisfying the functional equation $\Lambda(J_{A,B}, s) = w_{A,B} \Lambda(J_{A,B}, 2 - s)$ with $w_{A,B} \in \{\pm 1\}$, so that Weil's explicit formula applies.
- **(H3) Weak Birch and Swinnerton-Dyer Conjecture (Weak BSD):** $\operatorname{rank} J_{A,B}(\mathbb{Q}) = \operatorname{ord}_{s=1} L(J_{A,B}, s) =: r_{\mathrm{an}}(J_{A,B})$.

**Not assumed:** Parity conjecture, strong BSD, finiteness of $\Sha(J_{A,B})$, any $\mathbb{Q}_2$-splitting of $V_4$, $V_4^{I_2} = 0$ at $p = 2$, or any external unbundled computational data.

**Strict Epistemic Decomposition:**
- **Unconditional (established from scratch inside this archive):** Pillars 1–4 and all local conductors (§§2–6) prove unconditionally that on every curve $Q_{A,B}$ ($(A, B) \in \mathcal{S}_8$), every disjoint solution $(n, m)$ to $L_8(n) = L_8(m)$ satisfies $X = 2n + 9 \ge 2^{65537}$ (so $V := y > 2^{131071}$) AND cannot correspond to a point $P = (x, y) \in Q_{A,B}(\mathbb{Z})$ whose Jacobian class $[P - P_0]$ lies in the saturation $G_{\mathrm{sat}} := (G \otimes_{\mathbb{Z}} \mathbb{Q}) \cap J_{A,B}(\mathbb{Q})$ of the explicit rank-$r_{\mathrm{known}}$ subgroup $G = \langle G_1, \dots, G_{r_{\mathrm{known}}} \rangle$.
- **Conditional on (H1)–(H3):** Pillar 5 (§7) proves $r_{\mathrm{an}}(J_{A,B}) < r_{\mathrm{known}} + 1$ for all 13 curves under (H1)–(H2); combined with $\operatorname{rank} J_{A,B}(\mathbb{Q}) \ge r_{\mathrm{known}}$ (§4.2) and (H3), this yields $G_{\mathrm{sat}} = J_{A,B}(\mathbb{Q})$ for all 13 curves, ruling out all disjoint solutions and establishing Theorem 1.

---

## 2. Pillar 1: Exact Elementary Reduction to Thirteen Smooth Genus-3 Quartics

### 2.1 Symmetric Factorization and Thirteen Ratios

For $n \ge 1$, set $P_8(n) := \prod_{j=1}^8 (n+j)$ and $D_8(n) := P_8(n) / L_8(n)$.

**Lemma 2.1 (Exact Symmetric Factorization).** *Setting $x := n^2 + 9n + 15$, the four symmetric pairs satisfy*
$$(n+1)(n+8) = x - 7, \quad (n+2)(n+7) = x - 1, \quad (n+3)(n+6) = x + 3, \quad (n+4)(n+5) = x + 5.$$
*Hence $P_8(n) = f(x)$, where*
$$f(t) := (t + 5)(t + 3)(t - 1)(t - 7) = t^4 - 42t^2 - 64t + 105.$$
*Equivalently, with the odd integer $X := 2n + 9$ (so $x = (X^2 - 21)/4$),*
$$256 P_8(n) = (X^2 - 1)(X^2 - 9)(X^2 - 25)(X^2 - 49) = X^8 - 84 X^6 + 1974 X^4 - 12916 X^2 + 11025 =: H(X).$$

**Lemma 2.2 (Prime Valuations & Period 105).** *For every $n \ge 1$, $v_2(D_8(n)) = 4$ (constant), $v_p(D_8(n)) = 0$ for all primes $p \ge 11$, and for $p \in \{3, 5, 7\}$, an interval of eight consecutive integers contains at most one multiple of $p^2$; removing the maximum valuation leaves $v_3(D_8(n)) \in \{1, 2\}$ (minimal period 3), $v_5(D_8(n)) \in \{0, 1\}$ (minimal period 5), and $v_7(D_8(n)) \in \{0, 1\}$ (minimal period 7). Because these nonconstant valuation functions have pairwise coprime minimal periods $3, 5, 7$, $D_8(n) = 48 c(n)$ with $c(n) \mid 105$ has minimal period $105$.*

**Corollary 2.3 (Thirteen Ratios).** *If $L_8(n) = L_8(m)$ with $m > n \ge 1$, then $P_8(m)/P_8(n) = D_8(m)/D_8(n) = A/B > 1$ with $\gcd(A,B)=1$ and $AB \mid 105$. Each prime $p \in \{3, 5, 7\}$ appears in the numerator, the denominator, or neither ($3^3 = 27$ ordered ratios); excluding $1$ and imposing $A > B$ yields exactly $(27 - 1)/2 = 13$ ratios:*
$$\mathcal{S}_8 = \left\{\frac{7}{5}, \frac{5}{3}, \frac{15}{7}, \frac{7}{3}, \frac{3}{1}, \frac{21}{5}, \frac{5}{1}, \frac{7}{1}, \frac{35}{3}, \frac{15}{1}, \frac{21}{1}, \frac{35}{1}, \frac{105}{1}\right\}.$$
*Each $(A, B) \in \mathcal{S}_8$ defines the plane quartic $Q_{A,B} : A f(x) = B f(y)$.*

### 2.2 Smoothness and Single Galois Orbit at Infinity

**Proposition 2.4 (Smoothness, Genus 3, and Points at Infinity).** *For every $(A, B) \in \mathcal{S}_8$, the projective closure $\overline{Q}_{A,B} \subset \mathbb{P}^2_{\mathbb{Q}}$ of $A f(x) = B f(y)$ is a smooth plane quartic of genus $3$, and its four geometric points at infinity form a single $\operatorname{Gal}(\overline{\mathbb{Q}}/\mathbb{Q})$-orbit.*

*Proof.* Write $f'(t) = 4 g(t)$ where $g(t) := t^3 - 21t - 16$. Then $\operatorname{disc}(g) = 30132 = 2^2 \cdot 3^5 \cdot 31 \ne 0$, and $g(t) \equiv t^3 - 2 \pmod 7$ is irreducible over $\mathbb{F}_7$ (since $2$ is not a cube mod $7$), hence $g$ is irreducible over $\mathbb{Q}$. An affine singularity $(r_1, r_2)$ of $A f(x) = B f(y)$ would require $g(r_1) = g(r_2) = 0$ and $A f(r_1) = B f(r_2)$. The critical values $f(r) = 105 - 21 r^2 - 48 r$ are nonzero and distinct (as $\operatorname{Res}_t(g(t), u - f(t)) = u^3 + 567 u^2 - 54432 u - 4665600$ is irreducible over $\mathbb{Q}$). If $f(r_2)/f(r_1) = A/B > 1$ for two roots $r_1, r_2$ of $g$, applying a Galois automorphism $\tau \in \operatorname{Gal}(\overline{\mathbb{Q}}/\mathbb{Q})$ taking $r_1 \mapsto r_2$ repeatedly along the cycle of $\tau$ on the three roots of $g$ yields $(A/B)^d = 1$ for $d \in \{1, 2, 3\}$, contradicting $A/B > 1$. Hence there are no affine singularities. At infinity ($Z = 0$), the equation is $A X^4 = B Y^4$, which has four distinct nonsingular geometric points $[1 : \zeta_4^j (A/B)^{1/4} : 0]$ ($j = 0,1,2,3$). Because $A/B > 1$ is positive, rational, and has a prime $p \in \{3, 5, 7\}$ dividing $AB$ to exact valuation $v_p(A/B) = \pm 1$, the polynomial $B T^4 - A$ is irreducible over $\mathbb{Q}$ (Eisenstein at $p$ up to inversion), so the four points at infinity form a single Galois orbit. By the degree-genus formula, $g(\overline{Q}_{A,B}) = \binom{4-1}{2} = 3$. $\square$

---

## 3. Pillar 2: Complete Exclusion for $1 \le n$ and $X = 2n + 9 < 2^{65537}$

This section tiles the entire range $1 \le n$, $X < 2^{65537}$ with **zero uncovered gap** and **zero reliance on Runge's theorem**, incorporating both explicit requests from the EPAD review of v3.1 (`un78h4`).

### 3.1 Elementary Classification of All Overlapping Collisions ($1 \le m - n \le 7$)

**Proposition 3.1 (Complete Overlapping Classification).** *Every solution $(m, n)$ to $L_8(m) = L_8(n)$ with $1 \le m - n \le 7$ satisfies $n \le 162$, and exhaustive check yields exactly the seven overlapping pairs:*
$$(m, n) \in \{(2, 1),\, (4, 3),\, (6, 5),\, (7, 5),\, (7, 6),\, (12, 11),\, (20, 19)\}.$$

*Proof.* For $1 \le d = m - n \le 7$, Corollary 2.3 gives $P_8(n+d)/P_8(n) = A/B \ge 7/5$ (the smallest ratio in $\mathcal{S}_8$), whereas
$$\frac{P_8(n+d)}{P_8(n)} = \prod_{j=1}^8 \left(1 + \frac{d}{n+j}\right) \le \left(1 + \frac{7}{n+1}\right)^8.$$
Hence $1 + \frac{7}{n+1} \ge (7/5)^{1/8} > 1.04296$, forcing $n + 1 \le 7 / 0.04296 < 163$, i.e., $n \le 162$. Direct computation for $1 \le n \le 162$ yields precisely the seven listed pairs (e.g. $L_8(5) = L_8(6) = L_8(7) = 360360$). $\square$

### 3.2 Exact 256-Bit Direct C Sweep for $1 \le n \le 10^6$

We provide the standalone, zero-dependency C verifier `k8_small_n_sweep.c` (compiled cleanly with `gcc -O3 -Wall -Wextra -Werror k8_small_n_sweep.c -lm`), which computes $L_8(n)$ in exact 256-bit unsigned arithmetic (`u256 = uint64_t[4]`) for all $1 \le n \le N$ and probes all $N < m \le M_{\max} := \lceil 5040^{1/8}(N + 8) \rceil + 16$ via a power-of-two open-addressing hash table (`load factor <= 0.5`).

**Exact Overflow Proof (valid for all $N \le 10^8$, $M_{\max} \le 290{,}271{,}152$):**
- Every factor $a = m + j \le M_{\max} + 8 \le 290{,}271{,}160 < 2^{29}$.
- In `u256_mod_u64(L, a)`: each limb step forms `((__uint128_t)r << 64) | L.w[i]` with $r < a < 2^{29}$, bounded strictly by $2^{29+64} = 2^{93} < 2^{128}$.
- In `u256_mul_u64(L, mult)`: each limb step forms `(__uint128_t)L.w[i] * mult + carry` with $\mathrm{mult}, \mathrm{carry} < 2^{29}$, bounded strictly by $2^{93} < 2^{128}$.
- Final $L_8(m) \le (M_{\max} + 8)^8 / 48 < 2^{220} < 2^{256}$ (and `assert(carry == 0)` checks carry-out at runtime).
- Hash-table slot stores $n \in [1, N]$ in `uint32_t` ($N \le 10^8 < 2^{27} < 2^{32}$).

**Live Execution Result (`./k8_small_n_sweep 1000000`):** Recovers all 7 overlapping pairs `(2,1), (4,3), (6,5), (7,5), (7,6), (12,11), (20,19)` and finds `disjoint = 0` (`SUMMARY N=1000000 M_max=2902751 overlap=7 disjoint=0`). Thus there are **zero disjoint collisions** with $1 \le n \le 10^6$.

### 3.3 Complete Intermediate-Height Exclusion ($n > 10^6$ and $X = 2n + 9 < 2^{65537}$)

**Theorem 3.2 (Intermediate-Height Exclusion on All 13 Ratios).** *For every $(A, B) \in \mathcal{S}_8$, there are NO integer solutions $(n, m)$ with $n > 10^6$ and $X = 2n + 9 < 2^{65537}$ to $A P_8(n) = B P_8(m)$.*

*Proof.* Let $(n, m)$ be a solution with $n > 10^6$ and $X = 2n + 9 \in (2 \cdot 10^6, 2^{65537})$, $Y = 2m + 9 > X$. Both $X, Y$ are odd positive integers satisfying $A H(X) = B H(Y)$, where $H(T) = T^8 (1 - u(T))$ and
$$u(T) := \frac{84}{T^2} - \frac{1974}{T^4} + \frac{12916}{T^6} - \frac{11025}{T^8}.$$

**Step 1 (Explicit Analytic Error Bound — Per EPAD `un78h4` Request 1).** Set $\theta := (A/B)^{1/8} \in [(7/5)^{1/8}, 105^{1/8}] \subset [1.0429, 1.7892]$. For all $T \ge 2 \cdot 10^6$, we have $0 < \frac{84}{T^2} - \frac{1974}{T^4} < u(T) < \frac{84}{T^2} \le 2.1 \cdot 10^{-11}$. By Taylor's theorem with Lagrange remainder for $(1 - u)^{1/8}$ on $[0, 2.1 \cdot 10^{-11}]$:
$$(1 - u)^{1/8} = 1 - \frac{1}{8} u - \frac{7}{128} u^2 - R_3(u), \qquad 0 < R_3(u) \le \frac{105}{3072} \frac{u^3}{(1 - u)^{23/8}} < 2.2 \cdot 10^4 T^{-6}.$$
Multiplying by $T$ gives
$$H(T)^{1/8} = T - \frac{21}{2 T} + \frac{\eta(T)}{T^3},$$
where the exact leading constant of $\eta(T)$ is $\frac{1974}{8} - \frac{7}{128}\cdot 84^2 = 246.75 - 385.875 = -139.125$, and $|\eta(T) + 139.125| < 0.01$ for every $T \ge 2 \cdot 10^6$ (since the $T^{-2}$ and higher terms in $\eta(T)$ total $< 10^{-8}$).

Writing $\delta := \theta X - Y > 0$ and substituting into $\theta H(X)^{1/8} = H(Y)^{1/8}$ gives
$$\delta = \frac{21}{2}\left(\frac{\theta}{X} - \frac{1}{Y}\right) + \frac{\eta(Y)}{Y^3} - \frac{\theta \eta(X)}{X^3}.$$
Since $\frac{1}{Y} = \frac{1}{\theta X - \delta} = \frac{1}{\theta X} + \frac{\delta}{\theta X Y}$, multiplying through by $X$ yields
$$X \delta = \underbrace{\frac{21}{2}(\theta - \theta^{-1})}_{=:\, c_{A,B}} - \frac{21}{2}\frac{\delta}{\theta Y} + \frac{\eta(Y) X}{Y^3} - \frac{\theta \eta(X)}{X^2} = c_{A,B}(1 + \varepsilon).$$
Here $c_{A,B} \in (0.8835, 12.9175)$ and $Y = \theta X - \delta > 0.999999\,\theta X$. Substituting $\delta = c_{A,B}/X + O(X^{-3})$ and $\eta(T) = -139.125 + O(T^{-2})$, the exact leading asymptotic of $\varepsilon$ is
$$\varepsilon = \frac{1}{X^2}\left(\frac{139.125(\theta - \theta^{-3})}{c_{A,B}} - \frac{10.5}{\theta^2}\right) + O(X^{-4}) = \left(13.25 + \frac{2.75}{\theta^2}\right)\frac{1}{X^2} + O(X^{-4}),$$
whose leading coefficient $13.25 + 2.75/\theta^2$ lies in $[14.11, 15.78]$ across all 13 ratios (independently confirming EPAD's $\varepsilon \approx 15/X^2$). Bounding the terms directly by the triangle inequality without cancellation on $X \ge 2 \cdot 10^6$ (checked numerically for all 13 ratios in `verify_step1_analytic_remainder()` inside `k8_intermediate_height_cert.py`) yields the rigorous uniform bound
$$|\varepsilon| \le \frac{40}{X^2} \le 10^{-11} \ll 10^{-8} \qquad \text{for all } X \ge 2 \cdot 10^6.$$
Write $g := \gcd(X, Y)$ (odd $\ge 1$), $X = g v$, $Y = g u$ with $\gcd(u, v) = 1$. Then
$$\frac{c_{A,B}(1 - 10^{-8})}{g^2 v^2} < \theta - \frac{u}{v} < \frac{c_{A,B}(1 + 10^{-8})}{g^2 v^2} < \frac{13}{g^2 v^2}. \tag{3.1}$$

**Step 2 (Legendre & Worley Classification).**
- **Case 1 (odd $g \ge 7$):** Since $13/g^2 \le 13/49 < 1/2$, **Legendre's Theorem** forces $u/v = p_k / q_k$ to be an exact convergent of $\theta$ with **even** index $k \ge 0$ (since $p_k/q_k < \theta$).
- **Case 2 ($g \in \{1, 3, 5\}$):** Here $0 < \theta - u/v < C_g / v^2$ with $C_g := c_{A,B}(1 + 10^{-8})/g^2$. By **Worley's Theorem** (R. T. Worley, *J. Austral. Math. Soc. Ser. A* **31** (1981), Theorem 1 & Corollary), $u/v$ is either a convergent $p_k/q_k$ (already covered in Case 1 for all odd $g \ge 1$) or a near-convergent
  $$\frac{u}{v} = \frac{r p_{k+1} + \epsilon s p_k}{r q_{k+1} + \epsilon s q_k}, \qquad \epsilon \in \{+1, -1\},\quad r, s \ge 1,\quad \gcd(r, s) = 1,\quad r q_{k+1} + \epsilon s q_k > 0,\quad r s < 2 C_g.$$
  *(Any fraction with $s q_k - r q_{k+1} > 0$ rewrites via $q_{k+1} = a_{k+1} q_k + q_{k-1}$ as $r' q_k - s' q_{k-1} > 0$ with $r' = s - r a_{k+1} \ge 1, s' = r \ge 1, r' s' < r s < 2 C_g$, so $r q_{k+1} + \epsilon s q_k > 0$ is lossless.)*

**Step 3 (Exact Local-Window Identity, Exhaustion, & Planted-Solution Controls — Per EPAD `un78h4` Request 2).** Let $\theta = [a_0; a_1, a_2, \dots]$, $\alpha_m := [a_m; a_{m+1}, \dots]$, and $\beta_m := q_{m-1}/q_m = [0; a_m, \dots, a_1]$. From $\theta = (\alpha_{k+2} p_{k+1} + p_k)/(\alpha_{k+2} q_{k+1} + q_k)$ and $p_{k+1} q_k - p_k q_{k+1} = (-1)^k$, we have the exact identity
$$v^2 \left(\theta - \frac{u}{v}\right) = (-1)^k \frac{(\epsilon s \alpha_{k+2} - r)(r + \epsilon s \beta_{k+1})}{\alpha_{k+2} + \beta_{k+1}} \qquad \left(\text{and } q_k^2\left(\theta - \frac{p_k}{q_k}\right) = \frac{1}{\alpha_{k+1} + \beta_k} \text{ for even } k\right). \tag{3.2}$$
In `k8_intermediate_height_cert.py`, for every $(A, B) \in \mathcal{S}_8$:
1. PARI/GP computes $\theta = (A/B)^{1/8}$ at **41,000 decimal digits** ($\approx 136{,}200$ bits $> 2 \cdot 65560 + 4000$), certifying every partial quotient $a_0, \dots, a_K$ up to $\log_2 q_K \ge 65560$ (guarding the Worley loop by $q_{k-1} > 2^{65539}$).
2. Rigorous 10-term alternating brackets enclose (3.2) for every even convergent $p_k/q_k$ (all odd $g \ge 1$) and every Worley triple $(r, s, \epsilon)$ with $r s \le \lceil 2.02 c_{A,B}/g^2 \rceil$ ($g \in \{1, 3, 5\}$).
3. Every candidate intersecting $c_{A,B}/g^2$ within tolerance $10^{-4}$ ($\gg 10^{-8}$) with $\log_2(g v) \ge 20.5$ ($X > 1.5 \cdot 10^6$, overlapping the $N = 10^6$ C sweep) is filtered **exactly** by odd parity and $A H(g v) \equiv B H(g u) \pmod{2^{61} - 1}$.
4. **End-to-End Planted-Solution Search Controls (`run_cf_worley_search`):** To verify the search engine itself (not merely the modular identity), `k8_intermediate_height_cert.py` runs `run_cf_worley_search` end-to-end and recovers: (a) **all 7 genuine small-height overlapping solutions** across the 6 curves carrying them, and (b) **planted high-height (~50,000–65,500-bit) exact convergent and Worley near-convergent solutions** via exact `target_mod_delta` injection.

**Result:** Across all 13 curves (498,471 partial quotients audited), **0 survivors** remain. Hence every disjoint solution satisfies
$$X = 2n + 9 \ge 2^{65537} \implies x = \frac{X^2 - 21}{4} > 2^{131071} \implies V := y > x > 2^{131071}. \qquad \square$$
*(Note: we use $V := y$ directly—avoiding any 3-bit ambiguity between $Y^2$ and $y = (Y^2-21)/4$—so $V > 2^{131071}$ is strictly exact.)*

---

## 4. Pillars 3 & 4: Mordell–Weil Structure, Complete Arakelov Heights, Gaudron Linear Forms, and Certified FLINT 3.0 LLL Exclusion

### 4.1 Torsion, Full Degree-6 Euler Polynomials $L_p(T)$, and Howe–Zhu Geometric Simplicity

All 13 curves are verified **from scratch** in `k8_mw_torsion_simplicity_cert.py` via PARI/GP point counts over $\mathbb{F}_p, \mathbb{F}_{p^2}, \mathbb{F}_{p^3}$:
- **Trivial Rational Torsion ($J_{A,B}(\mathbb{Q})_{\mathrm{tors}} = 0$):** At minimal sets of good primes $p \ge 11 > e(\mathbb{Q}_p/\mathbb{Q}_p) + 1 = 2$, **Katz's injectivity theorem** (Katz 1981, Appendix) implies $J_{A,B}(\mathbb{Q})_{\mathrm{tors}}$ injects into $J_{A,B}(\mathbb{F}_p)$ *including its $p$-primary part*. Direct verification of $\gcd_p L_p(1) = 1$ proves $J_{A,B}(\mathbb{Q})_{\mathrm{tors}} = 0$.
- **Geometric Simplicity:** At $p_{\mathrm{simp}} \in \{11, 13\}$, we compute the full degree-6 Euler polynomial $L_p(T) = 1 + a_1 T + a_2 T^2 + a_3 T^3 + p a_2 T^4 + p^2 a_1 T^5 + p^3 T^6$, verify irreducibility over $\mathbb{Q}$, ordinarity ($p \nmid a_3$), and $\gcd(\operatorname{Res}_u(P(u), P(x u))/(x-1)^6,\, \Phi_r(x)) = 1$ for all $2 \le r \le 120$ (covering every $r \ge 2$ with $\varphi(r) \le 30$), proving no Frobenius eigenvalue ratio is a root of unity. By Howe–Zhu (2002), $J_{A,B,\overline{\mathbb{Q}}}$ is geometrically simple.

### 4.2 Exact Generators, Algebraic Bitangents, and 2-Saturation

In `k8_mw_torsion_simplicity_cert.py`, for every curve $(A, B) \in \mathcal{S}_8$ ($r_{\mathrm{known}} \in \{7, 8, 9, 10\}$ generators normalized at $P_0 = (-5, -5, 1)$, including `(-77/13, -137/13)` on $Q_{35,1}$ and `(-569/113, 861/113)` on $Q_{105,1}$):
1. Every generator is checked on $A f_{\mathrm{hom}}(X, Z) = B f_{\mathrm{hom}}(Y, Z)$.
2. Every bitangent pair `(p, m1, h1, m2, h2)` in `k8_mw_witness_inputs.json` is verified algebraically mod $p$: $A f(x) - B f(m_i x + h_i) \equiv c_i(x^2 + u_i x + v_i)^2 \pmod p$ ($c_i \not\equiv 0$).
3. Every binary Weil-reciprocity character bit is recomputed from scratch, and exact $\mathbb{F}_2$ RREF certifies $\operatorname{rank}_{\mathbb{F}_2} = r - 1$ with 1-dimensional kernel spanned by $H := G_1 + G_2 + G_3 = [K_C - 4 P_0]$.
4. **Proof that $H \notin 2 J_{A,B}(\mathbb{Q})$:** If $H = 2 D$ ($D \in J_{A,B}(\mathbb{Q})$), then $\kappa = [D + 2 P_0]$ is a $\mathbb{Q}$-rational theta characteristic. PARI/GP factorization of the degree-28 bitangent polynomial mod $p_7$ gives cycle type $(7,7,7,7)$ (0 fixed odd thetas), and mod $p_9$ gives cycle type $(1,9,9,9)$ (an order-9 element in $\mathrm{Sp}_6(\mathbb{F}_2)$ has characteristic polynomial $\Phi_9(x) = x^6 + x^3 + 1$ with $\det(\mathrm{Frob}_{p_9} - I) = 1$, hence a unique fixed point among all $64 = 28 + 36$ theta characteristics—already accounted for by the single fixed odd theta—leaving 0 fixed even thetas). Thus no $\mathbb{Q}$-rational theta characteristic exists, proving $H \notin 2 J_{A,B}(\mathbb{Q})$.

Combined with $J_{A,B}(\mathbb{Q})[2] = 0$, $G = \langle G_1, \dots, G_r \rangle \le J_{A,B}(\mathbb{Q})$ has exact $\mathbb{Z}$-rank $r_{\mathrm{known}}$ and is **2-saturated** in $J_{A,B}(\mathbb{Q})$.

### 4.3 $\operatorname{End}_{\overline{\mathbb{Q}}}(J_{A,B}) = \mathbb{Z}$, $J_{A,B}(K)_{\mathrm{tors}} = 0$, and 5-Line Closure of Fatal Gap B

Let $K := \mathbb{Q}(\rho)$ ($\rho := (A/B)^{1/4} > 1$, $[K : \mathbb{Q}] = 4$), let $P_\infty^+ := [1 : \rho : 0] \in Q_{A,B}(K)$, and define $G_\infty := [P_\infty^+ - P_0] \in J_{A,B}(K)$.

**Theorem 4.3 (Endomorphism Ring & $K$-Rational Torsion).** *For every $(A, B) \in \mathcal{S}_8$, $\operatorname{End}_{\overline{\mathbb{Q}}}(J_{A,B}) = \mathbb{Z}$ and $J_{A,B}(K)_{\mathrm{tors}} = 0$.*

*Proof.* Verified live in PARI/GP (`k8_endz_and_ktors_pari.gp`, invoked by `k8_pillar3_complete_cert.py`; witness table in Appendix A.3):
1. **$\operatorname{End}_{\overline{\mathbb{Q}}}(J_{A,B}) = \mathbb{Z}$:** For each curve we exhibit two good ordinary primes $p_1, p_2 \in [11, 67]$ at which $L_{p_j}(T)$ is irreducible with no cyclotomic eigenvalue ratios (Howe–Zhu), has maximal Galois group $\operatorname{Gal}(L_{p_j}) \cong C_2^3 \rtimes S_3 = W(C_3)$ (order 48, verified via `polgalois`), and whose totally real cubic subfields $K_{p_1}^+, K_{p_2}^+$ (generated by $\pi + p/\pi$, `Q = y^3 + a_1 y^2 + (a_2 - 3p) y + (a_3 - 2p a_1)`) are non-isomorphic (`nfisisom == 0`). By Costa–Lombardo–Voight / Zarhin, any geometric endomorphism ring strictly larger than $\mathbb{Z}$ on a geometrically simple ordinary genus-3 abelian variety must embed into both $\mathbb{Q}(\pi_{p_1})$ and $\mathbb{Q}(\pi_{p_2})$, whose intersection is $\mathbb{Q}$ since their unique cubic subfields are non-isomorphic and $W(C_3)$ has no intermediate subfields between $\mathbb{Q}$ and $K_{p_j}^+$. Hence $\operatorname{End}_{\overline{\mathbb{Q}}}(J_{A,B}) = \mathbb{Z}$.
2. **$J_{A,B}(K)_{\mathrm{tors}} = 0$:** For each curve we exhibit good primes $p \ge 11$ such that $T^4 - A/B \pmod p$ has a root in $\mathbb{F}_p$. Since $p \nmid 2 A B$, $p$ is unramified in $K$ and admits a prime ideal $\mathfrak{p} \mid p$ of degree $1$ ($\mathcal{O}_K/\mathfrak{p} \cong \mathbb{F}_p$, $e(\mathfrak{p}/p) = 1 < p - 1$). By Katz's injectivity theorem over $K_\mathfrak{p} = \mathbb{Q}_p$, $J_{A,B}(K)_{\mathrm{tors}}$ injects into $J_{A,B}(\mathbb{F}_p)$ including its $p$-primary part. Direct verification of $\gcd L_p(1) = 1$ over these primes proves $J_{A,B}(K)_{\mathrm{tors}} = 0$. $\square$

**Lemma 4.4 (5-Line Closure of Fatal Gap B: Linear Independence in $J(K)$ and Exclusion of Obstruction Subgroups of $J^{r+4}$).**
1. *The classes $G_1, \dots, G_r, G_\infty \in J_{A,B}(K)$ are $\mathbb{Z}$-linearly independent.*
2. *In the instantiation of Gaudron (2006), Ann. Sci. ÉNS **39**(5), Theorem 1.1 / Proposition A.1 on the product $J_{A,B}^n$ ($n = r + 4$) with linear map $\Phi : J_{A,B}^n \to J_{A,B}$, $\Phi(P_1, \dots, P_n) = \sum_{k=1}^n m_k P_k$, $W_0 := \ker(d\Phi) \subset T_0(J_{A,B}^n)$, and logarithm $u = (2 u_1^{\mathrm{red}}, \dots, 2 u_r^{\mathrm{red}}, 2 u_\infty^{\mathrm{red}}, w_1, w_2, w_3)$ satisfying $d\Phi(u) = 2 I \delta$ for an affine real point $P = (x, y) \in Q_{A,B}(\mathbb{Z})$ with $y > x > 2^{131071}$, **no** obstruction algebraic subgroup $H \subsetneq J_{A,B}^n$ can satisfy $u \in T_0(H) + W_0$ with $\varsigma_H := \dim(T_0(J_{A,B}^n) / (T_0(H) + W_0)) \ge 1$.*

*Proof.*
1. Suppose $\sum_{i=1}^r m_i G_i + m_\infty G_\infty = 0$ in $J_{A,B}(K)$. Let $\tau \in \operatorname{Gal}(K/\mathbb{Q})$ satisfy $\tau(\rho) = -\rho$. Applying $1 - \tau$ kills $G_1, \dots, G_r \in J_{A,B}(\mathbb{Q})$ and leaves $m_\infty [P_\infty^+ - P_\infty^-] = 0$ in $J_{A,B}(K)$, where $P_\infty^- = [1 : -\rho : 0] \ne P_\infty^+$. Because $g(Q_{A,B}) = 3 \ge 1$, $[P_\infty^+ - P_\infty^-] \ne 0$, and $J_{A,B}(K)_{\mathrm{tors}} = 0$ forces $m_\infty = 0$; then $m_1 = \dots = m_r = 0$ by §4.2.
2. Suppose $H \subsetneq J_{A,B}^n$ satisfies $u \in T_0(H) + W_0$ and $\varsigma_H \ge 1$. Let $H^0$ be the identity component of $H$; since $T_0(H) = T_0(H^0)$, we have
   $$\varsigma_H = \dim\frac{T_0(J_{A,B}^n)}{T_0(H^0) + \ker(d\Phi)} = \dim\frac{T_0(J_{A,B})}{d\Phi(T_0(H^0))} = \dim\frac{J_{A,B}}{\Phi(H^0)}.$$
   Since $\varsigma_H \ge 1$, $\Phi(H^0) \subsetneq J_{A,B}$ is a proper abelian subvariety of $J_{A,B, \overline{\mathbb{Q}}}$. By geometric simplicity of $J_{A,B}$ (§4.1 / Theorem 4.3), $\Phi(H^0) = \{0\}$, so $T_0(H) = T_0(H^0) \subseteq \ker(d\Phi) = W_0$. Hence $u \in T_0(H) + W_0 = W_0 = \ker(d\Phi)$, forcing $2 I \delta = d\Phi(u) = 0$. But in chart $v = 1/y$, $u = x/y$, the third coordinate of $\delta = \int_P^{P_\infty^+} (\omega_1, \omega_2, \omega_3)$ is $\delta_3 = \int_0^{1/y} \frac{dv}{A(4 u^3 - 84 u v^2 - 64 v^3)} > 0$ (strictly positive integrand for every $y > 2^{131071}$), a contradiction. $\square$

### 4.4 Self-Contained Arakelov Stable Faltings Heights and Two-Pencil Faltings–Hriljac Canonical Heights

Let $\mathcal{X} := \{F(X,Y,Z) = A f_{\mathrm{hom}}(X,Z) - B f_{\mathrm{hom}}(Y,Z) = 0\} \subset \mathbb{P}^2_{\mathbb{Z}}$. Since $\gcd(A,B) = 1$, $F$ is primitive over $\mathbb{Z}$, so $\mathcal{X}$ is a flat, reduced, Gorenstein Cartier divisor of degree 4 in $\mathbb{P}^2_{\mathbb{Z}}$ with dualizing sheaf $\omega_{\mathcal{X}/\mathbb{Z}} \cong \mathcal{O}_{\mathcal{X}}(1)$. Its Poincaré residue $\mathbb{Z}$-basis is
$$\omega_1 = \frac{dx}{B f'(y)} = \frac{dy}{A f'(x)}, \qquad \omega_2 = x \omega_1, \qquad \omega_3 = y \omega_1.$$

**Theorem 4.5 (Certified Arakelov Stable Faltings Height Upper Bound).** *For every $(A, B) \in \mathcal{S}_8$, let $\Omega = (\Omega_1 \mid \Omega_2) \in \mathbb{C}^{3 \times 6}$ be the symplectic period matrix of $(\omega_1, \omega_2, \omega_3)$ and let $\mathrm{OmR} := \binom{\operatorname{Re}\Omega}{\operatorname{Im}\Omega} \in \mathbb{R}^{6 \times 6}$. Then the stable Faltings height satisfies*
$$h_F^{\mathrm{Fal}}(J_{A,B}) \le -\frac{1}{2}\log |\det(\mathrm{OmR})|, \qquad h_F^{\mathrm{Del}}(J_{A,B}) = h_F^{\mathrm{Fal}}(J_{A,B}) + \frac{3}{2}\log\pi < h_F^{\mathrm{Fal}}(J_{A,B}) + 3\log(2\pi) =: h_F^{\mathrm{cons}}(J_{A,B}).$$

*Proof.* Let $L/\mathbb{Q}$ be a finite Galois extension over which $Q_{A,B}$ attains semistable reduction, $\mathcal{Y}_L^{\mathrm{min}}/\mathcal{O}_L$ the minimal regular semistable model, and $\mathcal{X}_{\mathcal{O}_L} \subset \mathbb{P}^2_{\mathcal{O}_L}$ the base change of $\mathcal{X}$ (still a reduced flat Gorenstein Cartier divisor with $H^0(\mathcal{X}_{\mathcal{O}_L}, \omega_{\mathcal{X}_{\mathcal{O}_L}/\mathcal{O}_L}) = \mathcal{O}_L \omega_1 \oplus \mathcal{O}_L \omega_2 \oplus \mathcal{O}_L \omega_3 =: \Lambda_\omega$). Choosing a desingularization $\widetilde{\mathcal{Y}}_L \to \mathcal{X}_{\mathcal{O}_L}$ dominating $\mathcal{Y}_L^{\mathrm{min}}$, blowing down $(-1)$-curves preserves global sections of the dualizing sheaf, while the Grothendieck trace map $\operatorname{Tr}: \pi_* \omega_{\widetilde{\mathcal{Y}}_L/\mathcal{O}_L} \hookrightarrow \omega_{\mathcal{X}_{\mathcal{O}_L}/\mathcal{O}_L}$ is injective (torsion-free over $\mathcal{O}_L$, isomorphism over $L$). By Raynaud's theorem, $\Lambda_{\mathrm{int}} := \operatorname{Lie}(\mathcal{J}_L/\mathcal{O}_L)^\vee \cong H^0(\mathcal{Y}_L^{\mathrm{min}}, \omega_{\mathcal{Y}_L^{\mathrm{min}}/\mathcal{O}_L}) \subseteq \Lambda_\omega$. Since $[\Lambda_\omega : \Lambda_{\mathrm{int}}] \ge 1$ is a positive integer, the $L^2$-covolume satisfies $\operatorname{Vol}_{L^2}(\Lambda_{\mathrm{int}}) \ge \operatorname{Vol}_{L^2}(\Lambda_\omega)$. Finally, by Riemann's bilinear relation, $\frac{i}{2}\int_{Q_{A,B}(\mathbb{C})} \omega_j \wedge \overline{\omega}_k = (\Omega_1 (\operatorname{Im}\tau) \Omega_1^*)_{jk}$, whose determinant equals $|\det \Omega_1|^2 \det(\operatorname{Im}\tau) = |\det(\mathrm{OmR})|$. Thus $h_F^{\mathrm{Fal}}(J_{A,B}) = -\frac{1}{2}\log\operatorname{Vol}_{L^2}(\Lambda_{\mathrm{int}}) \le -\frac{1}{2}\log|\det(\mathrm{OmR})|$. In `k8_periods_dual_proj.py`, $\Omega$ is computed to 55 decimal digits via Tretkoff–Tretkoff $x$-projection and independently cross-checked via $y$-projection (max discrepancy $< 10^{-50}$ on all 13 curves), giving $h_F^{\mathrm{Fal}} \in [6.784, 13.644]$ and $h_F^{\mathrm{cons}} \in [12.298, 19.157]$ (strictly exceeding every convention in the literature: Faltings, Deligne, Bost, Gaudron 2006, Bosser–Gaudron 2019, and Pazuki). $\square$

**Theorem 4.6 (Certified Canonical Heights & Uniform Neighborhood Bound on $v = 1/x \in [0, 10^{-6}]$).** *Let $L = \mathcal{O}(2\Theta)$ on $J_{A,B}$ ($h^0(L) = 8$) and $Q = P_0 = (-5, -5, 1)$.*
1. *(Generators $G_i = [P_i - P_0]$, $P_i = [X_i : Y_i : Z_i]$ primitive in $\mathbb{Z}^3$, $Z_i \ge 1$):*
   $$\widehat{h}_{2\Theta}(G_i) \le \log Z_i + 2\log\gcd(X_i + 5 Z_i,\, Y_i + 5 Z_i) + A_{\mathrm{arch}}(Z, Z;\, P_i, P_0),$$
   *where for any 4-basepoint conic pencil $\{C_P, C_Q\}$ with basepoints $F_1, F_2, F_3, F_4 \in Q_{A,B}(\mathbb{Q})$ and residual divisors $C_Q \cap Q_{A,B} = \sum F_j + P_0 + E_1$, $C_P \cap Q_{A,B} = \sum F_j + P + E_2$ ($h := C_Q/C_P$),*
   $$A_{\mathrm{arch}}(\ell_P, \ell_Q; P, Q) := \log\left|\frac{d(1/h)}{\ell_P \omega_1}(P)\right| + \log\left|\frac{dh}{\ell_Q \omega_1}(Q)\right| + \log\frac{\widetilde{\theta}(z_P - z_{E_1} - \kappa)\,\widetilde{\theta}(z_Q - z_{E_2} - \kappa)}{\widetilde{\theta}(z_Q - z_{E_1} - \kappa)\,\widetilde{\theta}(z_P - z_{E_2} - \kappa)}.$$
2. *(Limit class $G_\infty = [P_\infty^+ - P_0] \in J_{A,B}(K)$):*
   $$\widehat{h}_{2\Theta}(G_\infty) \le \frac{1}{4}\log B + \frac{1}{4}\Big(A_{\mathrm{arch}}(X, Z; P_\infty^+, P_0) + A_{\mathrm{arch}}(X, Z; P_\infty^-, P_0) + 2 A_{\mathrm{arch}}(X, Z; P_\infty^i, P_0)\Big).$$
3. *(Large integer points $P = (x, y) \in Q_{A,B}(\mathbb{Z})$ with $V := y > x \ge 10^6$):*
   $$\widehat{h}_{2\Theta}([P - P_0]) \le 3 \log V + C_h(A, B), \qquad C_h(A, B) := A_{\mathrm{arch}}(X, Z; P_\infty^+, P_0) + 1.0,$$
   *and the real archimedean tail $\delta(P) := \int_P^{P_\infty^+} (\omega_1, \omega_2, \omega_3)$ satisfies $\|\delta(P)\|_\infty \le 0.25/V$ and $\|\delta(P)\|_2 \le 0.35/V$.*

*Proof.* On the minimal regular model $\pi : \mathcal{Y} \to \mathcal{X}$ over $\mathbb{Z}$ (or $\mathcal{O}_K$), Faltings–Hriljac gives $\widehat{h}_{2\Theta}([P - Q]) = -\langle \widetilde{P} - \widetilde{Q} + \Phi, \widetilde{P} - \widetilde{Q} + \Phi \rangle_{\mathrm{Ar}} = -\langle \widetilde{P} - \widetilde{Q}, \widetilde{P} - \widetilde{Q} \rangle_{\mathrm{Ar}} + \Phi^2 \le -\langle \widetilde{P} - \widetilde{Q}, \widetilde{P} - \widetilde{Q} \rangle_{\mathrm{Ar}}$ by Mumford's Negativity Lemma ($\Phi^2 \le 0$). By Arakelov adjunction, $-\langle \widetilde{P} - \widetilde{Q}, \widetilde{P} - \widetilde{Q} \rangle_{\mathrm{Ar}} = \widehat{\deg}(\widetilde{P}^*\omega_{\mathcal{Y}}) + \widehat{\deg}(\widetilde{Q}^*\omega_{\mathcal{Y}}) + 2(\widetilde{P}\cdot\widetilde{Q})_{\mathrm{fin}} + 2 g_{\mathrm{Ar}}(P, Q)$. Because $\omega_{\mathcal{Y}} \subseteq \pi^*\omega_{\mathcal{X}}$, the pullback of $s_P = \ell_P \omega_1 \in H^0(\mathcal{X}, \omega_{\mathcal{X}})$ has vertical divisor $-E_{\mathrm{discrep}} \le 0$ ($E_{\mathrm{discrep}} \ge 0$), contributing $-(\widetilde{P} \cdot E_{\mathrm{discrep}})_{\mathrm{fin}} \le 0$ (preserving the upper bound at EVERY prime including wild $p = 2, 3, 5, 7$!). For finite intersections on $\mathcal{Y}$, since $\widetilde{Q} \le \pi^*(\{X + 5Z = 0\} \cap \mathcal{X})$ and $\widetilde{Q} \le \pi^*(\{Y + 5Z = 0\} \cap \mathcal{X})$ as effective divisors, the projection formula gives $(\widetilde{P} \cdot \widetilde{Q})_{\mathcal{Y}, p} \le \min(v_p(X + 5Z), v_p(Y + 5Z)) = v_p(\gcd(X + 5Z, Y + 5Z))$ at EVERY prime $p$ (including singular fibers). For $P_\infty^+ = [1:\rho:0]$, $Z = 0$ while $Z(P_0) = 1$, so $(\widetilde{P}_\infty^+ \cdot \widetilde{Q})_{\mathrm{fin}} = 0$, while primitive coordinates at $\mathfrak{p} \mid B$ are $[\rho^{-1} : 1 : 0]$, giving $\frac{1}{4}\sum_{\mathfrak{p}\mid B} v_\mathfrak{p}(\rho^{-1})\log N\mathfrak{p} = \frac{1}{4}\log B$. The archimedean sum $-\log\|s_P(P)\|_{\mathrm{Ar}} - \log\|s_Q(Q)\|_{\mathrm{Ar}} + 2 g_{\mathrm{Ar}}(P, Q)$ equals $A_{\mathrm{arch}}(\ell_P, \ell_Q; P, Q)$ by the Poincaré–Lelong identity $\frac{i}{\pi}\partial\bar\partial(\log\widetilde{\theta}(z - z_E - \kappa) + g_{\mathrm{Ar}}(z, E)) = 0$. Across all 13 curves (`k8_pillar3_complete_cert.py`), every generator and infinite place is verified across **two distinct conic pencils** with invariance `< 1.4e-19`. Finally, for $P = [x : y : 1]$ with $\ell_P = X$, $(\widetilde{P}\cdot\operatorname{div}(X))_{\mathrm{fin}} = \log x < \log V$ and $2(\widetilde{P}\cdot\widetilde{Q})_{\mathrm{fin}} \le 2\log(x+5) < 2\log V + 10^{-5}$, while `verify_uniform_infty_neighborhood_iv()` certifies in 50-digit `mpmath.iv` on $v = 1/x \in [0, 10^{-6}]$ that the algebraic drift of $A_{\mathrm{arch}}(X, Z; P(v), P_0)$ is $< 10^{-3}$ (well inside the $+1.0$ cushion of $C_h$) and $\|\delta(P)\|_\infty \le 0.25/V$, $\|\delta(P)\|_2 \le 0.35/V$ uniformly across all 13 curves. $\square$

### 4.5 Exact $E = 2$ Identity, Canonical Mod-$W$ Reduction, Bosser–Gaudron (2019), and Gaudron (2006) Prop. A.1

**Theorem 4.7 (Unconditional $G_{\mathrm{sat}}$ Finite-Index & Gaudron Linear-Form Bounds).** *Define $G_{\mathrm{sat}} := (G \otimes_{\mathbb{Z}} \mathbb{Q}) \cap J_{A,B}(\mathbb{Q})$ and $I_{\mathrm{sat}} := [G_{\mathrm{sat}} : G] < \infty$ (unconditionally, without assuming $\operatorname{rank} J_{A,B}(\mathbb{Q}) = r_{\mathrm{known}}$).*
1. *(Bosser–Gaudron 2019, Canad. J. Math. **71**, Prop. 4.4):* With $g_0 = 3, D_{\mathbb{Q}} = 1, h^0(2\Theta) = 8$, and $h_F^{\mathrm{BG}} := h_F^{\mathrm{cons}} + 0.1$, every nonzero $P \in J_{A,B}(\mathbb{Q})$ (equivalently non-torsion, as $J_{A,B}(\mathbb{Q})_{\mathrm{tors}} \subseteq J_{A,B}(K)_{\mathrm{tors}} = 0$ by Theorem 4.3) satisfies $\widehat{h}_{2\Theta}(P)^{-1} \le 2208^{72} \cdot 8^2 \cdot (h_F^{\mathrm{BG}})^{14} =: \mu_{\mathrm{BG}}^{-1}$. (Prop. 4.4 for $g \ge 2$ reads $\widehat{h}_L(p)^{-1} \le (736g)^{8g^2} D^{4g+3} h^0(A,L)^2 \max\{1, \log D, h_F(A)\}^{4g+2}$ for any symmetric ample $L$, with $h_F$ the stable Faltings height in Faltings' normalization, the smallest of the usual ones; we take $L = \mathcal{O}(2\Theta)$, $g = 3$, $D = 1$, and use $\max\{1, h_F^{\mathrm{Fal}}\} \le h_F^{\mathrm{BG}}$, valid since $h_F^{\mathrm{Fal}} < h_F^{\mathrm{cons}}$ by Theorem 4.5 and $h_F^{\mathrm{cons}} > 12$ on all 13 curves.) Disjoint Euclidean balls of radius $\frac{1}{2}\sqrt{\mu_{\mathrm{BG}}}$ around $G_{\mathrm{sat}}$ yield $\operatorname{covol}(G_{\mathrm{sat}}) \ge V_r (\sqrt{\mu_{\mathrm{BG}}}/2)^r$, while Hadamard gives $\operatorname{covol}(G) \le \prod_{i=1}^r \sqrt{\widehat{h}_{2\Theta}(G_i)}$, yielding exact per-curve bounds $\log_2 I_{\mathrm{sat}} \in [3021, 4358]$.
2. *(Exact $E = 2$ Real-Conjugate Identity & Canonical Mod-$W$ Reduction):* Suppose $P = (x, y) \in Q_{A,B}(\mathbb{Z})$ ($V = y > x > 2^{131071}$) satisfies $[P - P_0] \in G_{\mathrm{sat}}$, so $I_{\mathrm{sat}}[P - P_0] = \sum_{i=1}^r b_i G_i$ ($b_i \in \mathbb{Z}$). We bound $b_i$ by the dual-basis (Cramer) argument in the Euclidean space $(G \otimes \mathbb{R}, \widehat{h}_{2\Theta})$, without any eigenvalue of the height-pairing matrix: writing $\|\cdot\| = \widehat{h}_{2\Theta}^{1/2}$ and $G_i^\ast$ for the dual basis of $G$, we have $b_i = \langle I_{\mathrm{sat}}[P - P_0], G_i^\ast\rangle$ and $\|G_i^\ast\| = \operatorname{covol}(\langle G_j\rangle_{j \ne i})/\operatorname{covol}(G) \le \prod_{j \ne i}\|G_j\| / (I_{\mathrm{sat}} \operatorname{covol}(G_{\mathrm{sat}}))$ (Hadamard, and $\operatorname{covol}(G) = I_{\mathrm{sat}}\operatorname{covol}(G_{\mathrm{sat}})$). Hence, by item 1 and Theorem 4.6(3), $|b_i| \le \|[P - P_0]\| \cdot \prod_{j \ne i} \sqrt{\widehat{h}^{\mathrm{ub}}(G_j)} / (V_r(\sqrt{\mu_{\mathrm{BG}}}/2)^r) \le I_{\mathrm{sat}}^{\mathrm{ub}} \sqrt{3\log V + C_h}$, where $I_{\mathrm{sat}}^{\mathrm{ub}} := 2^{\lceil \log_2 I_{\mathrm{sat}} \rceil}$ is the item-1 bound and the last step only uses that every certified upper bound $\widehat{h}^{\mathrm{ub}}(G_i)$ (all $> 9.8$; see `generators[].h_ub` in `k8_pillar3_complete_cert.json`) exceeds $1$. Below, wherever $I_{\mathrm{sat}}$ enters an upper bound ($M_{\mathrm{coeff}}$, $e_N$, $V_0$), it is replaced by $I_{\mathrm{sat}}^{\mathrm{ub}}$, exactly as in `k8_pillar3_complete_cert.py`. Subtracting $I_{\mathrm{sat}} G_\infty$ yields $I_{\mathrm{sat}}[P - P_\infty^+] = \sum_{i=1}^r b_i G_i - I_{\mathrm{sat}} G_\infty$, hence in $\mathbb{C}^3$ we have $-I_{\mathrm{sat}} \delta = \sum_{i=1}^r b_i u_i - I_{\mathrm{sat}} u_\infty + \lambda$ ($\lambda \in \Lambda$). Applying $1 + \sigma$ (complex conjugation, taking $2\operatorname{Re}(\cdot)$) maps $\delta \mapsto 2\delta$ and $\lambda \mapsto \lambda + \bar\lambda \in \Lambda \cap \mathbb{R}^3 = \Lambda^+ = \mathbb{Z} w_1 \oplus \mathbb{Z} w_2 \oplus \mathbb{Z} w_3$ unconditionally on all 13 curves (exact $E = 2$; no Gross–Harris oval-index bound is needed):
   $$-2 I_{\mathrm{sat}} \delta = \sum_{i=1}^r b_i (2 u_i^{\mathrm{red}}) - I_{\mathrm{sat}} (2 u_\infty^{\mathrm{red}}) + n_1 w_1 + n_2 w_2 + n_3 w_3, \qquad n_1, n_2, n_3 \in \mathbb{Z}, \tag{4.2}$$
   where each $2 u_i^{\mathrm{red}}, 2 u_\infty^{\mathrm{red}}$ is canonically reduced modulo $W = (w_1, w_2, w_3)$ into $[-\frac{1}{2}, \frac{1}{2}]^3 \cdot W$ (verified strictly away from $\pm\frac{1}{2}$ by margin $> 3.3 \times 10^{-4}$ across all 13 curves). Therefore $|n_j| \le 0.5001 (r + 1) \max(|b_i|, I_{\mathrm{sat}}) + 1 =: M_{\mathrm{coeff}}$.
3. *(Gaudron 2006, Ann. Sci. ÉNS **39**(5), Theorem 1.1 & Proposition A.1, eqs. 111–113):* Applying Gaudron's theorem to $G = J_{A,B}^n$ ($n = r + 4$, $g = 3n$, $t = g_0 = 3$, $D = [K : \mathbb{Q}] = 4$), point $(2 G_1, \dots, 2 G_r, 2 G_\infty, 0, 0, 0)$ (so $\widehat{h}_{2\Theta}(2 G_i) = 4 \widehat{h}_{2\Theta}(G_i)$), and $W_0 = \ker(d\Phi)$—where the $W_0$ height lemma (Gaudron 2006 p. 706 + Bost's lower bound $h_F^{\mathrm{Del}} \ge -\frac{g_0}{2}\log(2\pi)$ with $g_0 = 3, h^0(2\Theta) = 8$) gives $\widehat{\deg}\,\overline{t}_J = -h_F^{\mathrm{Del}} - \frac{1}{2}\log 8 + \frac{3}{2}\log\pi \le 3\log\pi$, hence $\log b = D \cdot h(W_0) \le 4(3\log M_{\mathrm{coeff}} + \frac{3}{2}\log n + 3\log\pi)$—and invoking Lemma 4.4 to eliminate the obstruction subgroup alternative, 100-digit `mpmath.iv` certification (`k8_pillar3_complete_cert.py`) proves strict contradiction for $\log V \ge 2^{e_T}$, forcing $\log V < 2^{e_T}$ and therefore
   $$\|z\|_\infty := \max(|b_1|, \dots, |b_r|, I_{\mathrm{sat}}, |n_1|, |n_2|, |n_3|) \le 2^{e_N}. \tag{4.3}$$

**Certified Pillar 3 Master Table (All 13 Curves, Live 100-Digit `mpmath.iv`):**

| Curve | $r$ | $n$ | $g$ | $h_F^{\mathrm{Fal}}$ | $h_F^{\mathrm{cons}}$ | $\max \widehat{h}(G_i)$ | $\widehat{h}(G_\infty)$ | $C_h$ | 2-Pencil Diff | $\log_2 I_{\mathrm{sat}}$ | $a$ | $e_T$ | $e_N$ | Req $\lambda_1$ (bits) | Scale $S$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $Q_{5,1}$ | 7 | 11 | 33 | 7.702 | 13.216 | 14.44 | 8.40 | 9.94 | `2.8e-21` | 3,021 | 58 | 16,346 | 11,197 | 11,201.4 | 42,000 |
| $Q_{3,1}$ | 8 | 12 | 36 | 6.784 | 12.298 | 13.83 | 7.65 | 9.27 | `3.1e-21` | 3,447 | 54 | 19,583 | 13,242 | 13,246.5 | 54,000 |
| $Q_{7,3}$ | 8 | 12 | 36 | 9.619 | 15.133 | 15.70 | 9.74 | 11.14 | `6.7e-22` | 3,465 | 66 | 19,589 | 13,263 | 13,267.5 | 54,000 |
| $Q_{7,5}$ | 8 | 12 | 36 | 10.164 | 15.677 | 15.93 | 10.00 | 11.47 | `1.4e-19` | 3,468 | 68 | 19,590 | 13,266 | 13,270.5 | 54,000 |
| $Q_{15,7}$ | 8 | 12 | 36 | 12.003 | 17.517 | 17.28 | 11.51 | 12.72 | `6.4e-22` | 3,477 | 75 | 19,592 | 13,276 | 13,280.5 | 54,200 |
| $Q_{35,3}$ | 8 | 12 | 36 | 12.365 | 17.879 | 17.23 | 12.06 | 13.25 | `4.3e-21` | 3,479 | 77 | 19,589 | 13,277 | 13,281.5 | 54,200 |
| $Q_{7,1}$ | 9 | 13 | 39 | 8.294 | 13.808 | 14.80 | 8.88 | 10.38 | `7.5e-21` | 3,890 | 60 | 23,136 | 15,462 | 15,466.6 | 68,000 |
| $Q_{5,3}$ | 9 | 13 | 39 | 8.983 | 14.497 | 15.21 | 9.18 | 10.69 | `8.4e-22` | 3,894 | 63 | 23,147 | 15,471 | 15,475.6 | 68,200 |
| $Q_{15,1}$ | 9 | 13 | 39 | 9.698 | 15.212 | 15.79 | 9.98 | 11.39 | `1.6e-21` | 3,899 | 66 | 23,143 | 15,474 | 15,478.6 | 68,200 |
| $Q_{21,1}$ | 9 | 13 | 39 | 10.403 | 15.916 | 16.49 | 10.47 | 11.85 | `1.2e-20` | 3,903 | 69 | 23,152 | 15,483 | 15,487.6 | 68,200 |
| $Q_{21,5}$ | 9 | 13 | 39 | 12.219 | 17.733 | 17.46 | 11.77 | 12.93 | `8.7e-20` | 3,914 | 76 | 23,151 | 15,493 | 15,497.6 | 68,200 |
| $Q_{35,1}$ | 10 | 14 | 42 | 11.439 | 16.953 | 22.05 | 11.23 | 12.55 | `3.4e-20` | 4,345 | 73 | 27,032 | 17,865 | 17,869.7 | 84,600 |
| $Q_{105,1}$ | 10 | 14 | 42 | 13.644 | 19.157 | 20.62 | 12.84 | 14.09 | `1.5e-21` | 4,358 | 82 | 27,031 | 17,877 | 17,881.7 | 84,600 |

### 4.6 Pillar 4: Certified 42,000–84,600-Bit FLINT 3.0 ODE Integration, Exact `fmpz_lll`, and 100-Digit PARI/GP Cross-Check

For each of the 13 curves, `k8_pillar4_engine.c` computes all $n = r + 4$ real Abel–Jacobi vectors $v_1, \dots, v_n \in \mathbb{R}^3$ (`2*u_1^red..2*u_r^red, 2*u_inf^red, w1, w2, w3`) using rigorous ball arithmetic (`arb_t`/`acb_t` in FLINT 3.0):
1. **Grönwall-Certified Analytic Continuation ODE:** Along exact Gaussian-rational branch-free segments (`plans/k8_plan_Q_{A}_{B}.txt`), the algebraic function $x(y)$ on $A f(x) = B f(y)$ satisfies an exact 3rd-order scalar Fuchsian ODE (with 3D companion fallback near apparent singularities), evaluated via zero-cancellation compositional interval Grönwall bounds so every certified ball satisfies $\operatorname{rad}(v_{i,j}) < 2^{-(S + 20)}$. The real infinity integral $\int_{y_M}^\infty \omega$ ($y_M = 32$) is certified via exact $v = 1/y$ Taylor expansion on $[0, 1/32]$.
2. **Internal & External Cross-Checks:** On every curve, (a) the canonical divisor identity $2 u(G_1) + 2 u(G_2) + 2 u(G_3) - 2 u(G_4) - 2 u(G_8) - 2 u(G_{12}) - (n_0 w_1 + n_1 w_2 + n_2 w_3) \ni 0$ (using the grid-point labels $G_1, G_2, G_3$ on the line $x = -5$ and $G_4, G_8, G_{12}$ on the line $y = -5$, where $[(G_1+G_2+G_3)-(G_4+G_8+G_{12})] = [\operatorname{div}((x+5)/(y+5))] = 0$ in $J_{A,B}(\mathbb{Q})$) passes at full precision (`rad < 2^{-(S+200)}`); (b) canonical mod-$W$ domain $[-0.50001, 0.50001]^3$ is certified in 256-bit `arb_mat`; (c) all 13 curves' 100-digit vectors match Pillar 3 Python Gauss–Legendre to `< 10^{-19}` AND match **PARI/GP's completely independent 115-digit double-exponential `intnum`** (`verify_pillar4_pari_100d.gp`) to **`< 10^{-95}` across ALL 13 curves**!
3. **Exact Homogeneous LLL Reduction & 1024-Bit `arb_mat` Short-Vector Certification:** Form the exact integer matrix $B \in \mathbb{Z}^{n \times (n+3)}$ with row $i = [e_i \mid \operatorname{round}(2^S \tilde{v}_{i,0}), \operatorname{round}(2^S \tilde{v}_{i,1}), \operatorname{round}(2^S \tilde{v}_{i,2})]$. Since $|\operatorname{round}(2^S \tilde{v}_{i,j}) - 2^S v_{i,j}| < 0.500001 < 0.51$, any nonzero $z \in \mathbb{Z}^n$ with $\|z\|_\infty \le 2^{e_N}$ solving (4.2) with $|\delta_j| \le 0.25/V$ satisfies
   $$\|z B\|_2 \le \sqrt{n + 3(0.51 n)^2}\cdot 2^{e_N} + \sqrt{3}\cdot 2^{S - 1} I_{\mathrm{sat}} / V.$$
   FLINT `fmpz_lll` computes $R = U B$, checks exact $\det U \in \{\pm 1\}$ and exact $U B = R$, forms the exact integer Gram matrix $G = R R^T$, and certifies in 1024-bit `arb_mat` both the inverse-Frobenius bound $\lambda_1(B) \ge (\operatorname{tr}(G^{-1}))^{-1/2}$ and the Cholesky Gram–Schmidt bound $\lambda_1(B) \ge \min_i L_{ii}$. Whenever $\frac{1}{2}\lambda_1(B) > \sqrt{n + 3(0.51 n)^2}\cdot 2^{e_N}$ (requiring $\log_2 \lambda_1 > e_N + \log_2(2\sqrt{n + 0.7803 n^2})$), every solution must satisfy
   $$V \le V_0 := \sqrt{3}\cdot 2^{S + \log_2 I_{\mathrm{sat}}} / \lambda_1(B).$$
4. **Planted-Solution Negative Control:** On every curve, perturbing slot $r$ to $2 u_1 - 2 u_2 + 2 u_3$ forces `run_lll_and_certify` to drop its Cholesky floor from $> 11{,}400$ bits down to $\approx 1.0$ bit, confirming immediate rejection of any genuine linear relation.

**Certified Pillar 4 Master Table (All 13 Curves, Live Full-Precision FLINT 3.0 + PARI 100d):**

| Curve | $r$ | $S$ (bits) | $\max\mathrm{rad}$ | $\det U$ | Inv-Frob $\lambda_1$ | Cholesky GS | Req $\lambda_1$ | Headroom | Implied $V_0$ | Overlap vs $2^{131071}$ | vs P3 20d | vs PARI 100d | Planted Rej |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $Q_{5,1}$ | 7 | 42,000 | $2^{-42248}$ | +1 | 11,451.8 | 11,453.6 | 11,201.4 | **+250.5** | $2^{33,570.0}$ | **+97,501.0** | `1.1e-20` | `< 1e-95` | **PASS** |
| $Q_{3,1}$ | 8 | 54,000 | $2^{-54247}$ | -1 | 13,497.3 | 13,499.3 | 13,246.5 | **+250.8** | $2^{43,950.5}$ | **+87,120.5** | `2.9e-20` | `< 1e-95` | **PASS** |
| $Q_{7,3}$ | 8 | 54,000 | $2^{-54248}$ | +1 | 13,496.9 | 13,499.0 | 13,267.5 | **+229.4** | $2^{43,968.9}$ | **+87,102.1** | `5.2e-21` | `< 1e-95` | **PASS** |
| $Q_{7,5}$ | 8 | 54,000 | $2^{-54248}$ | -1 | 13,496.9 | 13,499.0 | 13,270.5 | **+226.4** | $2^{43,971.9}$ | **+87,099.1** | `3.8e-21` | `< 1e-95` | **PASS** |
| $Q_{15,7}$ | 8 | 54,200 | $2^{-54449}$ | -1 | 13,546.8 | 13,548.8 | 13,280.5 | **+266.3** | $2^{44,131.0}$ | **+86,940.0** | `9.2e-22` | `< 1e-95` | **PASS** |
| $Q_{35,3}$ | 8 | 54,200 | $2^{-54450}$ | -1 | 13,546.6 | 13,548.7 | 13,281.5 | **+265.1** | $2^{44,133.2}$ | **+86,937.8** | `1.0e-21` | `< 1e-95` | **PASS** |
| $Q_{7,1}$ | 9 | 68,000 | $2^{-68248}$ | -1 | 15,689.4 | 15,691.5 | 15,466.6 | **+222.8** | $2^{56,201.4}$ | **+74,869.6** | `7.8e-21` | `< 1e-95` | **PASS** |
| $Q_{5,3}$ | 9 | 68,200 | $2^{-68448}$ | +1 | 15,735.4 | 15,737.7 | 15,475.6 | **+259.9** | $2^{56,359.3}$ | **+74,711.7** | `5.0e-21` | `< 1e-95` | **PASS** |
| $Q_{15,1}$ | 9 | 68,200 | $2^{-68449}$ | -1 | 15,735.4 | 15,737.4 | 15,478.6 | **+256.8** | $2^{56,364.4}$ | **+74,706.6** | `4.8e-21` | `< 1e-95` | **PASS** |
| $Q_{21,1}$ | 9 | 68,200 | $2^{-68449}$ | -1 | 15,735.2 | 15,737.4 | 15,487.6 | **+247.7** | $2^{56,368.5}$ | **+74,702.5** | `6.1e-21` | `< 1e-95` | **PASS** |
| $Q_{21,5}$ | 9 | 68,200 | $2^{-68450}$ | -1 | 15,735.2 | 15,737.1 | 15,497.6 | **+237.6** | $2^{56,379.6}$ | **+74,691.4** | `4.3e-21` | `< 1e-95` | **PASS** |
| $Q_{35,1}$ | 10 | 84,600 | $2^{-84849}$ | +1 | 18,125.2 | 18,127.3 | 17,869.7 | **+255.5** | $2^{70,820.6}$ | **+60,250.4** | `4.4e-21` | `< 1e-95` | **PASS** |
| $Q_{105,1}$ | 10 | 84,600 | $2^{-84850}$ | +1 | 18,124.9 | 18,127.2 | 17,881.7 | **+243.3** | $2^{70,833.8}$ | **+60,237.2** | `6.9e-22` | `< 1e-95` | **PASS** |

Because $V_0 \le 2^{71000} \ll 2^{131071}$ across all 13 curves (minimum overlap margin **$> +60{,}000$ bits** with Pillar 2's $V > 2^{131071}$), **no integer solution $P = (x, y) \in Q_{A,B}(\mathbb{Z})$ with $V > 2^{131071}$ can have $[P - P_0] \in G_{\mathrm{sat}}$**. $\square$

---

## 5. Odd-Prime Local Conductors and Euler Factors (Live-Verified)

All odd-prime calculations are live-verified from scratch in `w82_t3_k8_odd_local_conductors_cert.py`.

### 5.1 Complete Classification of Bad Odd Primes $p \ge 5, p \nmid AB$

Computing the exact critical-value resultant $R(A, B) := \operatorname{Res}_v(h(v), B^3 h(A v/B))$ (where $h(u) = \operatorname{Res}_t(g(t), u - f(t)) = u^3 + 567 u^2 - 54432 u - 4665600$) across all 13 curves yields **exactly 34 extra bad odd-prime pairs** $(Q_{A,B}, p)$ with $p \ge 5, p \nmid AB$:
- **5 reducible 3-node fibers ($f_p = 2$):**
  - Four satisfy $p \mid A - B$, where the special fiber splits as the line $y = x$ plus the smooth cubic $(f(x) - f(y))/(x - y) = 0$: $(Q_{15,1}, 7)$, $(Q_{21,1}, 5)$, $(Q_{105,1}, 13)$, $(Q_{35,1}, 17)$.
  - **5th case $(Q_{5,3}, 7)$:** Here $7 \nmid 5 - 3 = 2$; instead $f(t) \equiv t^4 - t \pmod 7$ satisfies $f(4t) \equiv 4 f(t) \pmod 7$ ($4^3 \equiv 1 \pmod 7$) and $5/3 \equiv 4 \pmod 7$, so the special fiber splits as the line **$y = 4x$** plus the smooth cubic $y^3 + 4 x y^2 + 2 x^2 y + x^3 - z^3 = 0 \pmod 7$, meeting at three $\mathbb{F}_{7^3}$-conjugate nodes of thickness $(1, 1, 1)$.
- **3 single-node $p = 5$ pairs ($v_5(R) = 2$, thickness $2$, $f_5 = 1$):** $(Q_{3,1}, 5)$, $(Q_{7,1}, 5)$, $(Q_{7,3}, 5)$, each with a unique ordinary node at $(2, 2) \pmod 5$. Direct point counting over $\mathbb{F}_5$ and $\mathbb{F}_{25}$ in `w82_t3` certifies the exact genus-2 normalizations and degree-5 Euler factors:
  - $Q_{3,1}, Q_{7,1}$ (non-split node, $\varepsilon = -1$): $\#C_{\mathrm{sing}}(\mathbb{F}_5) = 10$, $\#\widetilde{C}(\mathbb{F}_5) = 9$, $\#C_{\mathrm{sing}}(\mathbb{F}_{25}) = 28$, $\#\widetilde{C}(\mathbb{F}_{25}) = 29 \implies P_4(T) = 1 + 3T + 6T^2 + 15T^3 + 25T^4$, $L_5(T) = (1+T) P_4(T) = 1 + 4T + 9T^2 + 21T^3 + 40T^4 + 25T^5$.
  - $Q_{7,3}$ (split node, $\varepsilon = +1$): $\#C_{\mathrm{sing}}(\mathbb{F}_5) = 9$, $\#\widetilde{C}(\mathbb{F}_5) = 10$, $\#C_{\mathrm{sing}}(\mathbb{F}_{25}) = 35$, $\#\widetilde{C}(\mathbb{F}_{25}) = 36 \implies P_4(T) = 1 + 4T + 13T^2 + 20T^3 + 25T^4$, $L_5(T) = (1-T) P_4(T) = 1 + 3T + 9T^2 + 7T^3 + 5T^4 - 25T^5$.
- **26 valuation-one primes $p > 7$ ($v_p(R) = 1$, $f_p = 1$):** Exact total $5 + 3 + 26 = 34$.

### 5.2 Exact Node Thicknesses at $(Q_{21,1}, 5)$ and Edge-Subdivision Invariance

At $(Q_{21,1}, 5)$, $g(t) \equiv (t - 2)(t^2 + 2t + 3) \pmod 5$ has Hensel root $r_1 \equiv 2 \pmod{25}$ with $v_5(f(r_1)) = v_5(-175) = 2$, giving exact node thicknesses $(3, 1, 1)$ (summing to $v_5(R(21,1)) = 5$) and $|\Phi_5(\overline{\mathbb{F}}_5)| = 7$. The other four reducible fibers have thicknesses $(1, 1, 1)$ and $|\Phi_p| = 3$. By Galois-equivariant edge subdivision of $\Gamma$, $b_1(\Gamma) = 2$, $f_p = 2$, and $L_p(T)$ are invariant under node thicknesses.

### 5.3 Primes Dividing $AB$: $p = 7 \mid AB$ and $p = 5 \mid AB$ Semistable Resolution

- **$p = 7 \mid AB$ (9 curves):** Over $K = \mathbb{Q}_7^{\mathrm{unr}}(\pi)$ ($\pi^4 = 7$), $x = X/\pi, y = Y$ gives the smooth genus-3 special fiber $a_0 X^4 = B(Y^4 - Y) \pmod 7$ (simple roots $0, 1, 2, 4 \in \mathbb{F}_7$). Tame inertia $\sigma(\pi) = \zeta_4 \pi$ acts with eigenvalues $\{-1, -1, +i, +i, -i, -i\}$ on $H^1$, giving $V^{I_7} = 0$, $f_7 = 6$, $L_7(T) = 1$.
- **$p = 5 \mid AB$ (9 curves):** Write $A = 5 a_0$ ($5 \nmid a_0 B$; swap $x \leftrightarrow y$ if $5 \mid B$) over $K = \mathbb{Q}_5(\pi)$, $\pi^4 = 5$. The exact Taylor expansion at $t = 2$ is $f(2) = -175 = -7 \pi^8$, $f'(2) = -200 = -8 \pi^8$, $f''(2)/2 = -18$, $f(2 + u) = -7 \pi^8 - 8 \pi^8 u - 18 u^2 + 8 u^3 + u^4$. Three explicit charts cover the proper semistable model:
  1. **Chart 1 ($x = X/\pi, y = Y$, including infinity):** Reduces mod $\pi$ to $C_1 : a_0 X^4 = B Y(Y-1)(Y-2)^2$, smooth at infinity with unique affine tacnode ($\delta = 2$) at $(0, 2)$; normalization $Z = X^2/(Y-2)$ gives the smooth genus-1 curve $\widetilde{C}_1 : a_0 Z^2 = B Y(Y-1)$.
  2. **Chart 2 ($x = x, y = 2 + \pi^2 \widetilde{T}$):** Reduces mod $\pi$ to $C_2 : 2 B \widetilde{T}^2 = a_0 x(x-1)(x-2)^2$; setting $x = 2 + u$ yields the completed local equation $a_0(-18 u^2 + \cdots) + 18 B \widetilde{T}^2 + (7 B \pi^4 - 7 a_0 \pi^8) = 0$ at the self-node $P_0 = (2, 0)$ (exact $\pi$-thickness $4$, smooth genus-0 normalization $\widetilde{C}_2$).
  3. **Gluing Chart ($X = s, Y = 2 + s^2 W, \pi = s r$):** Gives two simple gluing nodes $W_0 = \pm\sqrt{-a_0/(18B)}$ of $\pi$-thickness $1$ each.
  4. **Inertia Action:** $\sigma(\pi) = \zeta_4 \pi$ acts as $\sigma(Z) = -Z$ on $\widetilde{C}_1$, swaps $P_+ \leftrightarrow P_-$, and sends $\widetilde{T} \mapsto -\widetilde{T}$ at $P_0$, yielding $V^{I_5} = 0$, $\delta_5 = 0$, $f_5 = 6$, and $L_5(T) = 1$ unconditionally.

### 5.4 Wild Reduction at $p = 3$: Complete Sylow-3 Normal-Subgroup Proof

At $p = 3$, the 3 tame curves ($A + B \equiv 0 \pmod 3$: $Q_{5,1}, Q_{7,5}, Q_{35,1}$) have smooth quartic model $X^4 = Y^3 - Y \pmod 3$ over $\mathbb{Q}_3(3^{1/4})$, giving $f_3 = 6, \delta_3 = 0, L_3(T) = 1$.

For the 10 wild curves ($Q_{7,1}$ with $v_3(\operatorname{disc} K_{27}) = 34$, $u_1 = 1/4, u_2 = 1/3$; and 9 curves with $3 \mid AB$, $v_3(\operatorname{disc} K_{27}) = 42$, $u_1 = 1/2, u_2 = 2/3$), `w82_t3_k8_odd_local_conductors_cert.py` constructs the explicit Sylow 3-subgroup $S \cong C_3^3 \rtimes C_3 \le \mathrm{Sp}_6(\mathbb{F}_2)$ (order 81) and enumerates all 50 subgroups and all **8 normal subgroups** of $S$:

| Normal Subgroup $N \trianglelefteq S$ | $|N|$ | Contains $Z(S)$ | $S/N$ Abelian | $|N \cap H|$ | Orbit $[NH:H]$ | $\dim (\mathbb{F}_2^6)^N$ |
|---|---:|---|---|---:|---:|---:|
| $\{1\}$ | 1 | No | No | 1 | 1 | **6** |
| $Z(S)$ | 3 | Yes | **No** | 1 | **3** | **0** |
| $[S, S]$ | 9 | Yes | Yes | 1 | 9 | **0** |
| $N_{27,1}, N_{27,2}, N_{27,3}$ (3 groups) | 27 | Yes | Yes | 1 | 27 | **0** |
| $N_{27,4}$ | 27 | Yes | Yes | 3 | 9 | **0** |
| $S$ | 81 | Yes | Yes | 3 | 27 | **0** |

By core-freeness $\operatorname{Core}_I(H) = \{1\}$, $I^u \le H \iff I^u = \{1\}$, so the exact largest upper break is $u_{\max} = u_2$. For *every* $0 < u \le u_{\max}$, $I^u \ne \{1\}$ is a nontrivial normal 3-subgroup of $P \le S$, so by the table it contains $Z(S)$ and satisfies $\dim(J[2]^{I^u}) = 0$—strictly independent of whether $|P| = 27$ or $81$, independent of any intermediate invisible drop $N_1 H = N_2 H$, and independent of $|T|$'s multiple of $\operatorname{denom}(s_1)$. Hence $\delta_3 = \operatorname{Sw}(J[2]) = 6 u_{\max}$ holds unconditionally ($f_3 = 8$ for $Q_{7,1}$; $f_3 = 10$ for $3 \mid AB$).

---

## 6. 2-Adic Local Models, Biquadratic $C_2 \times C_2$ Galois Descent, and Brumer–Kramer Theorem 5.5

All 13 curves are live-verified at $p = 2$ in `w82_t4_k8_p2_models_and_descent_cert.py`.

### 6.1 Semistable Curves Over $\mathbb{Z}_2$ ($A/B \equiv 1, 5 \pmod 8$, 7 Curves)

The unified weighted-projective model in $\mathbb{P}(1, 1, 2, 1)_{\mathbb{Z}_2}$ ($t^2 - t z = 2 Y$, $r(u,t,Y,z)/4 = 0$) certifies:
- **$A/B \equiv 1 \pmod 8$ ($Q_{15,7}, Q_{21,5}, Q_{35,3}, Q_{105,1}$):** Purely toric ($b_1(\Gamma) = 3$), $f_2 = 3$, $L_2(T) = (1+T)^2(1-T)$ exact.
- **$A/B \equiv 5 \pmod 8$ ($Q_{5,1}, Q_{7,3}, Q_{21,1}$):** Regular over $\mathbb{Z}_2$ without blowup; two smooth $\mathbb{F}_2$-rational elliptic components ($N_{\mathbb{F}_2} = 4, N_{\mathbb{F}_4} = 8, a_2 = -1$) meeting at two $\mathbb{F}_4$-conjugate nodes, giving $f_2 = 1$, $L_2(T) = (1 + T + 2T^2)^2(1 + T)$ exact.

### 6.2 Exact Biquadratic $C_2 \times C_2$ Descent for All Six Wild Curves & Brumer–Kramer Theorem 5.5

**Proposition 6.1 (Exact Biquadratic Inertia Action on $E_1$ for All Six Wild Curves).** *Let $(A, B)$ be one of the six wild curves ($\lambda = A/B \equiv 3, 7 \pmod 8$). For $\lambda \equiv 7 \pmod 8$ ($Q_{15,1}, Q_{5,3}, Q_{7,1}$), let $K_0 = \mathbb{Q}_2$ and $K = K_0(\alpha)$ ($\alpha^4 = \lambda$); since $-\lambda \equiv 1 \pmod 8$, $c := \sqrt{-\lambda} \in \mathbb{Q}_2^\times$ and $i := c\alpha^2/\lambda \in K$, giving the **biquadratic** Galois group $\operatorname{Gal}(K/\mathbb{Q}_2) \cong C_2 \times C_2 = \{1, \tau, \sigma, \sigma\tau\}$ with $\tau(\alpha) = -\alpha$ (fixed field $\mathbb{Q}_2(i)$), $\sigma(\alpha) = i\alpha, \sigma(i) = -i, \sigma^2 = 1$, and $(\sigma\tau)^2 = 1$. For $\lambda \equiv 3 \pmod 8$ ($Q_{3,1}, Q_{7,5}, Q_{35,1}$), pass first to the unramified quadratic base $K_0 = \mathbb{Q}_4 = \mathbb{Q}_2(\sqrt{5})$ (where $-\lambda \equiv 5 \pmod 8$ is a square), yielding the identical biquadratic inertia group $I_2 = \operatorname{Gal}(\mathbb{Q}_4(\alpha)/\mathbb{Q}_4) \cong C_2 \times C_2$. In the chart $x = 1 + \pi^3((1+\pi)(w^2+w) + \pi^2 s)$, $y = 1 + \alpha(x - 1) + \pi^4 w$ ($\pi = \alpha - 1$), PARI/GP verifies for ALL SIX wild curves:*
1. *The special fiber is $E_1 : s^2 + (w^4 + w^2)s + w^5 + w^4 + w^3 = 0 \pmod \pi \cong_{\mathbb{F}_2} \{Y^2 + (x+1)Y = x^3 + x^2\}$ ($\Delta = 1, j = 1$, ordinary), and $(w, s) \mapsto (w, s + w^4 + w^2)$ is literally the elliptic-curve negation $[-1]$.*
2. *$\tau$ acts trivially on $E_1$, while both $\sigma$ and $\sigma\tau$ act as $[-1]$ on $E_1$.*

*Hence the inertia action on $H^1(E_1)$ factors through the quadratic character of $\operatorname{Gal}(\mathbb{Q}_2(i)/\mathbb{Q}_2)$, proving $f_2(V(E_1)) = 2 \cdot v_2(\operatorname{disc}\mathbb{Q}_2(i)) = 4$ (exact) and $V(E_1)^{I_2} = 0$.* $\square$

**Theorem 6.2 (Semisimplification, Brumer–Kramer Theorem 5.5, & Exhaustive Wild $L_2(V_4, T)$ Closure).**
1. *By Deligne–Mumford uniqueness of the minimal stable model, passing to the semisimplification $V_\ell(J_{A,B})^{\mathrm{ss}}$ yields a canonical $G_{\mathbb{Q}_2}$-invariant 4-dimensional self-dual symplectic subquotient $V_4$ complementary to $V(E_1)$.*
2. *In the exact notation of Brumer–Kramer (1994), Compositio Math. **92**, Theorem 5.5, $\lambda_p(n) := \sum_i i r_i p^i$ (so $\lambda_2(4) = 8$) and for $g' = 2, p = 2, d = \lfloor 2g'/(p-1) \rfloor = 4$,*
   $$f_2(V_4) \le 2 g' + p d + (p - 1)\lambda_p(d) = 4 + 8 + 8 = 20 \implies f_2(J_{A,B}) \le 4 + 20 = 24$$
   *for ALL SIX wild curves with ZERO $V_4$-splitting assumptions.*
3. *Whenever $(a_2(V_4), t_2(V_4)) \ne (0, 0)$ ($a_2 + t_2 \le 2$, $u_2 = 2 - a_2 - t_2$), the conductor drops to $f_2(V_4) \le t_2 + \mathrm{BK}_2(u_2)$ ($\mathrm{BK}_2(0)=0, \mathrm{BK}_2(1)=8, \mathrm{BK}_2(2)=20$, so $f_2(J_{A,B}) \le 13$), while $L_2(V_4, T)$ must be one of the 58 valid integer $\mathbb{F}_2$ Weil polynomials. Section 7.4 certifies all $6 \times 58 = 348$ polynomials in 60-digit interval arithmetic!*

---

## 7. Pillar 5: 60-Digit Interval-Arithmetic Bober $K=10$ Explicit-Formula Certification (Conditional on H1–H3)

### 7.1 Normalization, Fourier Convention, and Quadrature Specification

Under **(H1)** and **(H2)**, with $\widehat{F}(\gamma) := \int_{-\infty}^{\infty} F(t) e^{i\gamma t}\,dt$ and autocorrelation $F := h * \tilde{h}$ ($h(t) = \sum_{k=0}^9 c_k \cos((2k+1)\pi t/\Delta)$ on $[-\Delta/2, \Delta/2]$, $\Delta = \log X$), we have $\widehat{F}(\gamma) = |\widehat{h}(\gamma)|^2 \ge 0$ identically and $\widehat{F}(0) = \widehat{h}(0)^2 > 0$. Every term is certified in 60-digit `mpmath.iv` (Bernoulli jet $M = 12$ on $[0, 0.1]$; composite Simpson with 4th-order interval Taylor-jet remainder on $[0.1, 1.0]$ and $[1.0, \Delta]$; all prime powers $p^m \le X$ included exactly; strictly outward-rounded 12-decimal endpoints).

### 7.2 Certified 13-Curve Baseline Outward-Rounded 12-Decimal Breakdown

| Curve | $r$ | $X$ | $f_2$ | $R_{\mathrm{cond}}$ (12dp) | $R_\infty$ (12dp) | $R_{\mathrm{primes}}$ (12dp) | $R_{\mathrm{powers}}$ (12dp) | $R_{\mathrm{total}}$ (12dp) | Margin $< r+1$ |
|---|---:|---:|---:|---|---|---|---|---|---:|
| $Q_{3,1}$ | 8 | 100,000 | 18 | `[4.430126716360, 4.430126716361]` | `[-1.385785407584, -1.385785401226]` | `[5.232562960665, 5.232562960666]` | `[0.162642287443, 0.162642287444]` | **`[8.439546556887, 8.439546563245]`** | +0.560453 |
| $Q_{5,1}$ | 7 | 50,000 | 1 | `[4.419619308182, 4.419619308183]` | `[-1.806178771624, -1.806178764985]` | `[4.258804391631, 4.258804391632]` | `[0.128184161329, 0.128184161330]` | **`[7.000429089519, 7.000429096158]`** | +0.999571 |
| $Q_{7,1}$ | 9 | 100,000 | 18 | `[5.426494031078, 5.426494031079]` | `[-1.415633265991, -1.415633259777]` | `[5.346704837607, 5.346704837608]` | `[0.089746449452, 0.089746449453]` | **`[9.447312052147, 9.447312058362]`** | +0.552688 |
| $Q_{5,3}$ | 9 | 100,000 | 20 | `[5.331012810592, 5.331012810593]` | `[-1.392116685997, -1.392116679618]` | `[5.595093931359, 5.595093931360]` | `[0.051692911836, 0.051692911837]` | **`[9.585682967791, 9.585682974170]`** | +0.414317 |
| $Q_{7,3}$ | 8 | 50,000 | 1 | `[4.778358205524, 4.778358205525]` | `[-1.352198298701, -1.352198291147]` | `[4.729781676957, 4.729781676958]` | `[0.250648831007, 0.250648831008]` | **`[8.406590414788, 8.406590422342]`** | +0.593410 |
| $Q_{7,5}$ | 8 | 100,000 | 12 | `[5.661828239365, 5.661828239366]` | `[-1.324497492070, -1.324497485236]` | `[3.664961509737, 3.664961509738]` | `[0.158768131934, 0.158768131935]` | **`[8.161060388968, 8.161060395802]`** | +0.838940 |
| $Q_{15,1}$ | 9 | 100,000 | 14 | `[5.595652058663, 5.595652058664]` | `[-1.384905780447, -1.384905774101]` | `[4.937022993753, 4.937022993754]` | `[0.046845136772, 0.046845136773]` | **`[9.194614408743, 9.194614415089]`** | +0.805386 |
| $Q_{21,1}$ | 9 | 50,000 | 1 | `[5.745378852935, 5.745378852936]` | `[-1.504550640238, -1.504550634065]` | `[4.743401407477, 4.743401407478]` | `[0.063150594749, 0.063150594750]` | **`[9.047380214926, 9.047380221098]`** | +0.952620 |
| $Q_{15,7}$ | 8 | 50,000 | 3 | `[5.714619557637, 5.714619557638]` | `[-1.391887020754, -1.391887013755]` | `[4.039259569997, 4.039259569998]` | `[-0.016820539670, -0.016820539669]` | **`[8.345171567211, 8.345171574211]`** | +0.654828 |
| $Q_{35,1}$ | 10 | 200,000 | 24 | `[6.961408715085, 6.961408715086]` | `[-1.244538547754, -1.244538540647]` | `[5.111257620061, 5.111257620062]` | `[0.109019950895, 0.109019950896]` | **`[10.937147738289, 10.937147745396]`** | +0.062852 |
| $Q_{21,5}$ | 9 | 50,000 | 3 | `[5.875542891933, 5.875542891934]` | `[-1.391011006469, -1.391010999478]` | `[4.769765571016, 4.769765571017]` | `[0.013336839829, 0.013336839830]` | **`[9.267634296311, 9.267634303302]`** | +0.732366 |
| $Q_{35,3}$ | 8 | 50,000 | 3 | `[6.022363389316, 6.022363389317]` | `[-1.480992038225, -1.480992031927]` | `[3.551323929143, 3.551323929144]` | `[-0.018870209102, -0.018870209101]` | **`[8.073825071133, 8.073825077430]`** | +0.926175 |
| $Q_{105,1}$ | 10 | 50,000 | 3 | `[7.100510179888, 7.100510179889]` | `[-1.408946233583, -1.408946226746]` | `[4.620821633977, 4.620821633978]` | `[0.023070769458, 0.023070769459]` | **`[10.335456349742, 10.335456356579]`** | +0.664544 |

### 7.3 Tier-1 Zero-$V_4$-Splitting Certificates (All 6 Wild Curves Directly at $f_2 = 24$)

Every Tier-1 run is certified in 60-digit `mpmath.iv` with its own exact rational `c_opt` vector (`w82_t1_k8_ef_interval_certified.json` and Appendix A.4):

| Curve | $r$ | $X$ | $f_2$ | $R_{\mathrm{total}}$ (outward 12dp) | Margin $< r+1$ | Status |
|---|---:|---:|---:|---|---:|---|
| $Q_{3,1}$ | 8 | 100,000 | 20 | **`[8.574425478340, 8.574425484910]`** | +0.425575 | **PASS** |
| $Q_{3,1}$ | 8 | 100,000 | 24 | **`[8.837491211778, 8.837491218680]`** | +0.162509 | **PASS** |
| $Q_{7,1}$ | 9 | 100,000 | 20 | **`[9.585109157930, 9.585109164330]`** | +0.414891 | **PASS** |
| $Q_{7,1}$ | 9 | 100,000 | 24 | **`[9.853445362524, 9.853445369231]`** | +0.146555 | **PASS** |
| $Q_{5,3}$ | 9 | 100,000 | 24 | **`[9.855585828173, 9.855585834866]`** | +0.144414 | **PASS** |
| $Q_{7,5}$ | 8 | 100,000 | 20 | **`[8.679481449251, 8.679481456331]`** | +0.320519 | **PASS** |
| $Q_{7,5}$ | 8 | 100,000 | 24 | **`[8.936199591859, 8.936199599045]`** | +0.063800 | **PASS** |
| $Q_{15,1}$ | 9 | 100,000 | 18 | **`[9.464632327163, 9.464632333697]`** | +0.535368 | **PASS** |
| $Q_{15,1}$ | 9 | 100,000 | 20 | **`[9.597937298287, 9.597937304906]`** | +0.402063 | **PASS** |
| $Q_{15,1}$ | 9 | 100,000 | 24 | **`[9.861880472412, 9.861880479188]`** | +0.138120 | **PASS** |

*(And $Q_{35,1}$ closes directly at $f_2 = 24, X = 200{,}000$ in Table 7.2 with $R_{\mathrm{total}}^{\mathrm{hi}} = 10.937148 < 11$.)*

### 7.4 Exhaustive Worst-Case Wild $L_2(V_4, T)$ Certification (348 Valid $\mathbb{F}_2$ Weil Polynomials)

For each of the 6 wild curves and every nonzero semistable-rank pair $(a_2(V_4), t_2(V_4))$ ($a_2 + t_2 \le 2$), all 58 valid integer $\mathbb{F}_2$ Weil polynomials $L_2(V_4, T)$ are certified in 60-digit `mpmath.iv` (`6 × 58 = 348` checks, all passing with margins `+0.696` to `+0.856`):

| Curve | $r$ | $X$ | Worst $(a_2(V_4), t_2(V_4))$ | $f_2$ Bound | Worst-Case $R_{\mathrm{err}}(p=2)$ (12dp) | $R_{\mathrm{total}}$ Upper Bound | Margin $< r+1$ | All 58 Polys |
|---|---:|---:|---|---:|---|---:|---:|---|
| $Q_{3,1}$ | 8 | 100,000 | (0, 1) | $\le 13$ | `[0.045114231367, 0.045114231368]` | **8.143515** | +0.856485 | **58/58 PASS** |
| $Q_{7,1}$ | 9 | 100,000 | (0, 1) | $\le 13$ | `[0.046108355159, 0.046108355160]` | **9.144888** | +0.855112 | **58/58 PASS** |
| $Q_{5,3}$ | 9 | 100,000 | (0, 1) | $\le 13$ | `[0.045285833068, 0.045285833069]` | **9.151061** | +0.848939 | **58/58 PASS** |
| $Q_{7,5}$ | 8 | 100,000 | (0, 1) | $\le 13$ | `[0.042982753205, 0.042982753206]` | **8.269357** | +0.730643 | **58/58 PASS** |
| $Q_{15,1}$ | 9 | 100,000 | (0, 1) | $\le 13$ | `[0.045058334713, 0.045058334714]` | **9.171505** | +0.828495 | **58/58 PASS** |
| $Q_{35,1}$ | 10 | 200,000 | (0, 1) | $\le 13$ | `[0.040247597219, 0.040247597220]` | **10.303409** | +0.696591 | **58/58 PASS** |

### 7.5 Independent $g = 1$ Elliptic-Curve Calibration (`11a1`, `37a1`, `389a1`)

An explicit-formula test proves only the upper bound $r_{\mathrm{an}} \le \lfloor R_{\mathrm{total}}^{\mathrm{hi}} \rfloor$. At $g = 1, X = 1000$: `11a1` gives $R^{\mathrm{hi}} = 0.000000009 < 1$ ($r_{\mathrm{an}} = 0$); `37a1` gives $R^{\mathrm{hi}} = 1.000000003 < 2$ ($r_{\mathrm{an}} \le 1$); `389a1` gives $R^{\mathrm{hi}} = 2.000000004 < 3$ ($r_{\mathrm{an}} \le 2$), each containing the independent 50-digit `mpmath.quad` reference.

**Completion of Theorem 1 (Under H1–H3):** For every $(A, B) \in \mathcal{S}_8$, Tables 7.2–7.4 establish $r_{\mathrm{an}}(J_{A,B}) < r_{\mathrm{known}} + 1$ under (H1)–(H2) without assuming $V_4^{I_2} = 0$ or the parity conjecture. Combined with $\operatorname{rank} J_{A,B}(\mathbb{Q}) \ge r_{\mathrm{known}}$ (§4.2) and Weak BSD (H3), we obtain $\operatorname{rank} J_{A,B}(\mathbb{Q}) = r_{\mathrm{known}}$, hence $G_{\mathrm{sat}} = J_{A,B}(\mathbb{Q})$. By Pillar 2 (§3), any disjoint solution has $V = y > 2^{131071}$, which contradicts Pillar 4 (§4.6, $V \le V_0 \le 2^{71000} \ll 2^{131071}$). Therefore no disjoint collision exists for $k = 8$. $\square$

---

## 8. Complete Self-Contained Verification Audit & Honest Lean 4 Scope

### 8.1 Zero External Archive Dependencies (`./verify_all_v4.sh`)

Every single step of Pillars 1–5 is executable and deterministic inside this single standalone release (`./verify_all_v4.sh` runs all 9 verification suites from scratch and verifies `sha256sum -c --strict SHA256SUMS` before and after):
1. `k8_small_n_sweep.c` (exact 256-bit C direct sweep, $N = 10^6$).
2. `k8_intermediate_height_cert.py` (41,000-digit PARI/GP CF + Worley search, Step 1 remainder, and real planted-solution search controls).
3. `k8_mw_torsion_simplicity_cert.py` (from-scratch torsion, full $L_p(T)$, Howe–Zhu, bitangent tangency, $\mathbb{F}_2$ RREF, Frobenius cycle types).
4. `k8_pillar3_complete_cert.py` + `k8_endz_and_ktors_pari.gp` + `k8_periods_dual_proj.py` + `k8_canon_height_conic_pencil.py` (live `End = Z` & `J(K)_tors = 0`, 55-digit period verification, two-pencil canonical heights, `mpmath.iv` neighborhood check on $v \in [0, 10^{-6}]$, canonical mod-$W$, and live 100-digit `mpmath.iv` Bosser–Gaudron + Gaudron Prop. A.1; optional `--full-pillar3` recomputes all two-pencil heights from scratch).
5. `k8_pillar4_verify.py` + `k8_pillar4_engine.c` + `plans/k8_plan_Q_*.txt` + `pillar4_certs/k8_p4_cert_Q_*.json` + `verify_pillar4_pari_100d.gp` (live compilation, `--selftest 1024`, live `S=1024` 100-digit replay across all 13 curves, complete audit of all 13 full-precision 42k–84.6k-bit FLINT certificates, and independent 100-digit PARI/GP `intnum` cross-check across all 13 curves; optional `--full-pillar4` regenerates all 13 full-precision certificates from scratch).
6. `w82_t3_k8_odd_local_conductors_cert.py` (odd-prime conductors, $p = 3$ Sylow-3/Herbrand, $p = 5 \mid AB$ semistable model, $p = 7 \mid AB$, all 34 extra primes).
7. `w82_t4_k8_p2_models_and_descent_cert.py` (2-adic semistable models, biquadratic $C_2 \times C_2$ descent, Brumer–Kramer Thm 5.5).
8. `w82_t1_k8_ef_interval_certified.py` (60-digit `mpmath.iv` Bober $K = 10$ explicit formula: 13 baseline + 10 Tier-1 + 348 wild Weil polynomials + $g = 1$ calibration).
9. `Erdos677K8V4CompleteMaster.lean` (pure-Init Lean 4.14.0 arithmetic & V4.0 certificate bookkeeping).

### 8.2 Honest Formal Lean 4 Verification Scope

`Erdos677K8V4CompleteMaster.lean` compiles cleanly under `lean -DwarningAsError=true` with zero external imports; audited via `#print axioms`, `Erdos677_K8_V4_Master_Bookkeeping` depends on **no axioms (`[]`)**, the integer polynomial/bridge theorems depend only on `[propext, Quot.sound]`, and `overlapping_cutoff_163` depends only on the three standard Lean axioms `[propext, Classical.choice, Quot.sound]` (zero `sorry`, zero custom axioms):
- **Formally proved in Lean 4:** Exact polynomial identities ($f(t)$, $P_8(n)$, $H(X)$), all 7 small-$n$ overlapping identities, the universal overlapping cutoff $5(n+8)^8 < 7(n+1)^8$ for all $n \ge 163$ (`overlapping_cutoff_163`), all projective generator coordinates across all 13 curves, constructive proof of the Pillar 2 $\to$ Pillar 4 quadratic bridge ($M \ge 16 \land X \ge M \land Y \ge X + 1 \land 4y = Y^2 - 21 \implies M^2 < 4y$), and exact integer-scaled arithmetic inequalities for all 13 V4.0 Pillar 3 & Pillar 4 headroom (`> 150` bits) and overlap (`> 55,000` bits) certificates.
- **Verified by certified C / PARI/GP / Python interval-arithmetic engines (NOT formalized in Lean 4):** External literature theorems (Bosser–Gaudron 2019, Gaudron 2006, Bost 1996, Faltings–Hriljac 1984/85, Brumer–Kramer 1994, Deligne–Mumford 1969, Raynaud 1970, Katz 1981, Howe–Zhu 2002, Worley 1981, Bober 2013) and the numerical ODE/LLL/quadrature/explicit-formula executions.

---

## Appendix A: Live-Verified Master Tables

### A.1 Intermediate-Height Exclusion ($10^6 < n, X < 2^{65537}$, All 13 Ratios)

| Curve | $\theta = (A/B)^{1/8}$ | $c_{A,B}$ | CF Terms | $\log_2 q_K$ | Conv. Hits | Worley Hits | Survivors |
|---|---:|---:|---:|---:|---:|---:|---:|
| $Q_{7,5}$ | 1.042956042 | 0.883500 | 38,338 | 65,560 | 9 | 20 | **0** |
| $Q_{5,3}$ | 1.065935911 | 1.341829 | 38,058 | 65,561 | 1 | 8 | **0** |
| $Q_{15,7}$ | 1.099953060 | 2.003645 | 38,316 | 65,560 | 1 | 21 | **0** |
| $Q_{7,3}$ | 1.111724299 | 2.228317 | 38,558 | 65,560 | 2 | 11 | **0** |
| $Q_{3,1}$ | 1.147202690 | 2.892930 | 38,146 | 65,560 | 2 | 22 | **0** |
| $Q_{21,5}$ | 1.196481978 | 3.787333 | 38,237 | 65,560 | 4 | 34 | **0** |
| $Q_{5,1}$ | 1.222844545 | 4.253331 | 38,497 | 65,561 | 1 | 36 | **0** |
| $Q_{7,1}$ | 1.275373107 | 5.158533 | 38,381 | 65,561 | 1 | 49 | **0** |
| $Q_{35,3}$ | 1.359465995 | 6.550772 | 38,427 | 65,562 | 8 | 63 | **0** |
| $Q_{15,1}$ | 1.402850552 | 7.245171 | 38,366 | 65,560 | 1 | 88 | **0** |
| $Q_{21,1}$ | 1.463111460 | 8.186184 | 38,135 | 65,560 | 3 | 69 | **0** |
| $Q_{35,1}$ | 1.559583047 | 9.643053 | 38,645 | 65,560 | 0 | 81 | **0** |
| $Q_{105,1}$ | 1.789157867 | 12.917475 | 38,367 | 65,561 | 4 | 138 | **0** |

### A.2 Torsion, Full Degree-6 Euler Polynomials $L_p(T)$, Simplicity & Frobenius Witnesses

| Curve | Torsion Primes ($\ge 3$) | $p_{\mathrm{simp}}$ | $N_{\mathbb{F}_p}$ | $N_{\mathbb{F}_{p^2}}$ | $N_{\mathbb{F}_{p^3}}$ | Full Degree-6 $L_p(T)$ Coefficients `[1, a1, a2, a3, p*a2, p^2*a1, p^3]` | $L_p(1)$ | Frobenius $(p_7, p_9, p_{\mathrm{tr}})$ |
|---|---|---:|---:|---:|---:|---|---:|---|
| $Q_{3,1}$ | 11, 19 | 11 | 23 | 127 | 1319 | `[1, 11, 63, 245, 693, 1331, 1331]` | 3675 | (11, 17, 31) |
| $Q_{5,1}$ | 11, 13 | 11 | 23 | 121 | 1361 | `[1, 11, 60, 226, 660, 1331, 1331]` | 3620 | (19, 61, 11) |
| $Q_{5,3}$ | 11, 19 | 11 | 23 | 121 | 1361 | `[1, 11, 60, 226, 660, 1331, 1331]` | 3620 | (29, 19, 11) |
| $Q_{7,1}$ | 11, 13 | 11 | 21 | 143 | 1296 | `[1, 9, 51, 204, 561, 1089, 1331]` | 3246 | (31, 13, 59) |
| $Q_{7,3}$ | 11, 31 | 11 | 19 | 141 | 1315 | `[1, 7, 34, 118, 374, 847, 1331]` | 2712 | (41, 47, 13) |
| $Q_{7,5}$ | 11, 13 | 11 | 21 | 143 | 1296 | `[1, 9, 51, 204, 561, 1089, 1331]` | 3246 | (23, 29, 43) |
| $Q_{15,1}$ | 11, 13 | 11 | 23 | 127 | 1319 | `[1, 11, 63, 245, 693, 1331, 1331]` | 3675 | (11, 13, 29) |
| $Q_{15,7}$ | 11, 13 | 13 | 22 | 196 | 2221 | `[1, 8, 45, 197, 585, 1352, 2197]` | 4385 | (53, 29, 37) |
| $Q_{21,1}$ | 13, 17 | 13 | 21 | 161 | 2286 | `[1, 7, 20, 55, 260, 1183, 2197]` | 3723 | (29, 137, 17) |
| $Q_{21,5}$ | 17, 23 | 11 | 19 | 141 | 1315 | `[1, 7, 34, 118, 374, 847, 1331]` | 2712 | (17, 19, 53) |
| $Q_{35,1}$ | 19, 37 | 11 | 19 | 141 | 1315 | `[1, 7, 34, 118, 374, 847, 1331]` | 2712 | (19, 43, 31) |
| $Q_{35,3}$ | 11, 23 | 11 | 21 | 143 | 1296 | `[1, 9, 51, 204, 561, 1089, 1331]` | 3246 | (23, 17, 29) |
| $Q_{105,1}$ | 11, 31 | 11 | 19 | 141 | 1315 | `[1, 7, 34, 118, 374, 847, 1331]` | 2712 | (29, 17, 67) |

### A.3 Live PARI/GP $\operatorname{End}_{\overline{\mathbb{Q}}}(J_{A,B}) = \mathbb{Z}$ and $J_{A,B}(K)_{\mathrm{tors}} = 0$ Witness Table

| Curve | $\operatorname{End}_{\overline{\mathbb{Q}}}(J)=\mathbb{Z}$ Primes ($|\mathrm{Gal}|=48$, $K_{p_1}^+ \not\cong K_{p_2}^+$) | Degree-1 $K$-Primes ($p \ge 11$, Katz) | $L_p(1)$ Orders | $\gcd$ |
|---|---|---|---|---:|
| $Q_{5,1}$ | `[11, 13]` | `[11, 19]` | `[3620, 12709]` | **1** |
| $Q_{3,1}$ | `[11, 17]` | `[11, 13, 23]` | `[3675, 5166, 22346]` | **1** |
| $Q_{7,3}$ | `[11, 13]` | `[41, 43]` | `[121189, 102079]` | **1** |
| $Q_{7,5}$ | `[11, 13]` | `[19, 23]` | `[12324, 13925]` | **1** |
| $Q_{15,7}$ | `[13, 17]` | `[23, 59, 79]` | `[16902, 243130, 556173]` | **1** |
| $Q_{35,3}$ | `[11, 17]` | `[13, 23]` | `[5166, 13925]` | **1** |
| $Q_{7,1}$ | `[11, 13]` | `[19, 29]` | `[13614, 41845]` | **1** |
| $Q_{5,3}$ | `[11, 13]` | `[11, 17, 43]` | `[3620, 9746, 101355]` | **1** |
| $Q_{15,1}$ | `[11, 13]` | `[11, 43, 53]` | `[3675, 95571, 184036]` | **1** |
| $Q_{21,1}$ | `[13, 19]` | `[17, 43, 47, 59, 67, 79]` | `[9746, 102228, 124044, 263838, 341856, 599029]` | **1** |
| $Q_{21,5}$ | `[11, 17]` | `[23, 41, 53, 59]` | `[16156, 89284, 173944, 244457]` | **1** |
| $Q_{35,1}$ | `[11, 19]` | `[13, 19, 23, 31, 43, 59, 67]` | `[5166, 10971, 16902, 49140, 101355, 262458, 310387]` | **1** |
| $Q_{105,1}$ | `[11, 17]` | `[23, 41]` | `[22422, 105653]` | **1** |

### A.4 Complete Exact Rational `c_opt` Vectors (All 13 Baseline + All 10 Additional Tier-1 Runs)

| Curve | $X$ | $f_2$ | `c_opt` (exact $10^{-12}\mathbb{Z}$, $c_0, \dots, c_9$) |
|---|---:|---:|---|
| $Q_{3,1}$ | 100,000 | 18 | `[0.129920997930, -0.008185651239, 0.009527513014, -0.004364552286, 0.003101721678, -0.003387101105, 0.002950744607, -0.002091234235, 0.002317717331, -0.001972022569]` |
| $Q_{5,1}$ | 50,000 | 1 | `[0.153177545434, 0.023580196601, -0.000910925355, 0.000485438610, 0.000098124729, -0.000279569876, 0.000375164215, -0.000393240786, 0.000161715908, -0.000216295179]` |
| $Q_{7,1}$ | 100,000 | 18 | `[0.131651906396, -0.004230090631, 0.007706674369, -0.003765034791, 0.003263790799, -0.004000221566, 0.002646911954, -0.002397953717, 0.002018572694, -0.001671811884]` |
| $Q_{5,3}$ | 100,000 | 20 | `[0.130326171536, -0.007307771151, 0.005841863646, -0.006420990254, 0.005262614801, -0.003490844888, 0.003084787047, -0.002564993680, 0.002566564346, -0.002442132761]` |
| $Q_{7,3}$ | 50,000 | 1 | `[0.128987337543, -0.029433285158, 0.010844874878, -0.009345152605, 0.009532983263, -0.007060997747, 0.005721279983, -0.004556158636, 0.003173704267, -0.004638786689]` |
| $Q_{7,5}$ | 100,000 | 12 | `[0.125800361043, -0.017254876204, 0.010173527498, -0.006978374452, 0.005134196372, -0.004573865441, 0.004538199516, -0.002898548532, 0.003275427244, -0.002522431665]` |
| $Q_{15,1}$ | 100,000 | 14 | `[0.129911409950, -0.009448288072, 0.007017385131, -0.004337088216, 0.003800580674, -0.003448154050, 0.003217688878, -0.002682795971, 0.002086815591, -0.001308307250]` |
| $Q_{21,1}$ | 50,000 | 1 | `[0.140316926424, -0.005811835552, 0.005858198429, -0.004513249898, 0.003465567400, -0.002632913670, 0.001980300253, -0.001805334596, 0.001988699048, -0.001777525486]` |
| $Q_{15,7}$ | 50,000 | 3 | `[0.132820018226, -0.020320445860, 0.011595833733, -0.008073059386, 0.005972697134, -0.005582568447, 0.004757184138, -0.003161102022, 0.003274963019, -0.003264456922]` |
| $Q_{35,1}$ | 200,000 | 24 | `[0.118074237330, -0.016460144724, 0.009680111848, -0.007716740807, 0.006188844340, -0.005770179950, 0.004263592722, -0.003672011602, 0.002949578894, -0.002505901071]` |
| $Q_{21,5}$ | 50,000 | 3 | `[0.132586456737, -0.023198836067, 0.009507418464, -0.007005949018, 0.005226637664, -0.004813529362, 0.004415292876, -0.003653856453, 0.002726778218, -0.003696304455]` |
| $Q_{35,3}$ | 50,000 | 3 | `[0.138961640467, -0.009034813225, 0.006238902713, -0.004348373241, 0.004056983250, -0.003342714183, 0.003216248724, -0.001952690515, 0.001745868103, -0.001920411397]` |
| $Q_{105,1}$ | 50,000 | 3 | `[0.134172122504, -0.017208204524, 0.010565419485, -0.007932525203, 0.006448334759, -0.005090070754, 0.004021197461, -0.003319838287, 0.003046460045, -0.002558908031]` |
| $Q_{3,1}$ (Tier-1) | 100,000 | 20 | `[0.127944841913, -0.012154335855, 0.011169230569, -0.005188609135, 0.003659219187, -0.003937740485, 0.003406550914, -0.002439295876, 0.002674850951, -0.002274482446]` |
| $Q_{3,1}$ (Tier-1) | 100,000 | 24 | `[0.125152379912, -0.017667063767, 0.013462386042, -0.006454725371, 0.004527454250, -0.004765178329, 0.004089043591, -0.002976113455, 0.003209056623, -0.002730061878]` |
| $Q_{7,1}$ (Tier-1) | 100,000 | 20 | `[0.129836370339, -0.007890399739, 0.009134326899, -0.004480106774, 0.003835697289, -0.004601757643, 0.003073090284, -0.002766219068, 0.002332030049, -0.001932994860]` |
| $Q_{7,1}$ (Tier-1) | 100,000 | 24 | `[0.127115157057, -0.013318022619, 0.011271092255, -0.005616487201, 0.004736389423, -0.005510347934, 0.003737846786, -0.003337631116, 0.002821266192, -0.002343939262]` |
| $Q_{5,3}$ (Tier-1) | 100,000 | 24 | `[0.127679584671, -0.012289501391, 0.007887574319, -0.008010823627, 0.006401426003, -0.004281121953, 0.003767087660, -0.003158610571, 0.003116863660, -0.002954017714]` |
| $Q_{7,5}$ (Tier-1) | 100,000 | 20 | `[0.124087385522, -0.020101493925, 0.011861549071, -0.008062151881, 0.005926098413, -0.005250492530, 0.005111517381, -0.003381130466, 0.003718141236, -0.002899716835]` |
| $Q_{7,5}$ (Tier-1) | 100,000 | 24 | `[0.123391403036, -0.021248121134, 0.012546152584, -0.008511014395, 0.006258684866, -0.005530176383, 0.005342879553, -0.003585186622, 0.003898984020, -0.003057625776]` |
| $Q_{15,1}$ (Tier-1) | 100,000 | 18 | `[0.128234976706, -0.012544174142, 0.008429842184, -0.005225242884, 0.004519016274, -0.004020149158, 0.003742075669, -0.003115755937, 0.002436593679, -0.001564773315]` |
| $Q_{15,1}$ (Tier-1) | 100,000 | 20 | `[0.127516625179, -0.013857278186, 0.009040927573, -0.005616490676, 0.004832960066, -0.004269484805, 0.003967958537, -0.003303294902, 0.002589886442, -0.001680590001]` |
| $Q_{15,1}$ (Tier-1) | 100,000 | 24 | `[0.126267063801, -0.016120210762, 0.010112901730, -0.006314009313, 0.005388624578, -0.004709848054, 0.004362604172, -0.003632638562, 0.002862020571, -0.001891777921]` |

---

## References

1. J. Bober, *Conditioning on GRH to bound analytic ranks of elliptic curves*, Experiment. Math. **22** (2013).
2. V. Bosser and É. Gaudron, *Logarithmes des points rationnels des variétés abéliennes*, Canad. J. Math. **71** (2019), no. 2, 247–298, Proposition 4.4.
3. J.-B. Bost, *Lower bounds for the Faltings height*, J. Reine Angew. Math. (1996).
4. A. Brumer and K. Kramer, *The conductor of an abelian variety*, Compositio Math. **92** (1994), 227–248, Theorems 5.5 and 6.2.
5. E. Costa, N. Mascot, J. Sijsling, and J. Voight, *Rigorous computation of the endomorphism ring of a Jacobian*, Math. Comp. **88** (2019), 1303–1339.
6. P. Deligne and D. Mumford, *The irreducibility of the space of curves of given genus*, Publ. Math. IHÉS **36** (1969), 75–109.
7. G. Faltings, *Calculus on arithmetic surfaces*, Ann. of Math. **119** (1984), 387–424.
8. É. Gaudron, *Formes linéaires de logarithmes effectives sur les variétés abéliennes*, Ann. Sci. École Norm. Sup. (4) **39** (2006), no. 5, 699–773, Theorem 1.1 and Proposition A.1.
9. E. W. Howe and H. J. Zhu, *On the existence of absolutely simple abelian varieties of a given dimension over an arbitrary field*, J. Number Theory **92** (2002), 139–163.
10. P. Hriljac, *Heights and Arakelov's intersection theory*, Amer. J. Math. **107** (1985), 23–38.
11. N. M. Katz, *Galois properties of torsion points on abelian varieties*, Invent. Math. **62** (1981), 481–502, Appendix.
12. M. Raynaud, *Spécialisation du foncteur de Picard*, Publ. Math. IHÉS **38** (1970), 27–76.
13. J.-P. Serre, *Local Fields*, Graduate Texts in Mathematics **67**, Springer-Verlag, 1979, Ch. IV, §2, Corollary 3.
14. R. T. Worley, *Estimating $|\alpha - p/q|$*, J. Austral. Math. Soc. Ser. A **31** (1981), 202–206, Theorem 1.
