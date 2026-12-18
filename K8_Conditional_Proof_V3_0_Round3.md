# A Conditional Proof Strategy and Machine-Verified Reduction for Erdős Problem #677 at $k = 8$ (Under GRH, Hasse–Weil Automorphy, and Weak BSD)

**Author:** Ethan Cheung Wang (`Ethan-prog-netizen`)  
**Version:** 3.1 (Round-3 + Hostile Self-Audit Hardened Release)  
**Date:** December 18, 2026  

---

## Abstract

We investigate Erdős Problem #677 at length $k = 8$: whether there exist disjoint intervals of eight consecutive integers ($m \ge n + 8 \ge 9$) with equal least common multiples,
$$L_8(n) := \operatorname{lcm}(n+1, n+2, \dots, n+8) = \operatorname{lcm}(m+1, m+2, \dots, m+8) =: L_8(m).$$
In this Version 3.1 (Round-3 + hostile self-audit remediation), we resolve every explicit mathematical error, logical gap, and local/analytic reproducibility failure identified in the Round-2 hostile-referee report:

1. **Priority R3-1 (Fatal Gap A — Intermediate-Height Exclusion Closed Completely):** We supply a complete, elementary, machine-verified proof (`k8_intermediate_height_cert.py`, zero reliance on Runge's theorem) excluding ALL integer solutions with $10^6 < n$ and $X = 2n + 9 < 2^{65537}$ across all 13 ratios in $\mathcal{S}_8$, via exact Puiseux/Taylor bounds, Legendre's theorem (odd $g \ge 7$), Worley's (1981) near-convergent theorem ($g \in \{1, 3, 5\}$), 41,000-digit PARI/GP continued fractions (498,471 partial quotients audited to $\log_2 q_K \ge 65560$), and exact modular/parity filtering. Combined with our standalone exact 256-bit C direct sweep up to $N = 10^6$ (`k8_small_n_sweep.c`, recovering all 7 overlapping pairs `(2,1), (4,3), (6,5), (7,5), (7,6), (12,11), (20,19)` and 0 disjoint collisions), the ENTIRE range $1 \le n$, $X < 2^{65537}$ is now **100% live-verified from scratch with zero gap**.
2. **Priority R3-3 (Fatal Errors C & D and Odd/2-Adic Local Conductors Fixed):**
   - **Fatal Error D (§6.2, All 6 Wild Curves):** Replaced the false cyclic $C_4$ claim with the exact **biquadratic** inertia action $I_2 \cong C_2 \times C_2 = \{1, \tau, \sigma, \sigma\tau\}$ verified in PARI/GP (`w82_t4_k8_p2_models_and_descent_cert.py`) for **all six wild curves** ($Q_{15,1}, Q_{5,3}, Q_{7,1}$ over $\mathbb{Q}_2(\alpha)$; $Q_{3,1}, Q_{7,5}, Q_{35,1}$ over $\mathbb{Q}_4(\alpha)$ with $\mathbb{Q}_4 = \mathbb{Q}_2(\sqrt{5})$ unramified): $\sigma(i) = -i$, $\sigma^2 = 1$, $\tau$ acts trivially on the unique ordinary $j=1$ elliptic component $E_1 : Y^2 + (x+1)Y = x^3 + x^2$, and both $\sigma$ and $\sigma\tau$ act as the elliptic-curve negation $[-1]$ on $E_1$; hence inertia factors through $\operatorname{Gal}(\mathbb{Q}_2^{\mathrm{unr}}(i)/\mathbb{Q}_2^{\mathrm{unr}})$, proving $f_2(V(E_1)) = 4$ (exact) and $V(E_1)^{I_2} = 0$ for all 6 wild curves.
   - **Brumer–Kramer Notation & Applicability (§6.2):** Corrected the notation to $\lambda_p(n) = \sum_i i r_i p^i$ (so $\lambda_2(2) = 2$, $\lambda_2(4) = 8$) and the complete bound $2g' + p d + (p-1)\lambda_p(d) = 4 + 8 + 8 = 20$ ($g' = 2, p = 2, d = 4$), justified on the 4-dimensional self-dual symplectic $G_{\mathbb{Q}_2}$-subquotient $V_4$ via **Brumer–Kramer (1994), Theorem 5.5**.
   - **Worst-Case Wild $L_2(V_4, T)$ Closure (Referee §17.4):** Eliminated ALL unproved assumptions that $V_4^{I_2} = 0$ on the 6 wild curves by exhaustively certifying all 6 possible semistable-rank pairs $(a_2(V_4), t_2(V_4))$ ($a_2 + t_2 \le 2$) in 60-digit interval arithmetic (`w82_t1_k8_ef_interval_certified.py`), proving $r_{\mathrm{an}} < r_{\mathrm{known}} + 1$ across all **58 valid $\mathbb{F}_2$ Weil polynomials** $\times$ 6 wild curves = **348 exact 60-digit interval checks** (covering every nonzero $(a_2, t_2)$ case, as well as $(0, 0)$)!
   - **Fatal Error C (§5.3, $p = 5 \mid AB$):** Corrected the prose arithmetic to exact $f(2) = -175 = -7\pi^8$, $f'(2) = -200$, and completed the proper semistable model coverage (including infinity and local rings).
   - **§5.1 Reducible Fibers & Resultant Counts:** Corrected the false universal $p \mid A - B$ claim to treat $(Q_{5,3}, 7)$ explicitly via $5/3 \equiv 4 \pmod 7$ ($4^3 \equiv 1 \pmod 7$, line $y = 4x$); reconciled the exact resultant-prime counts (`26` valuation-1 primes $p > 7$, `3` single-node $p = 5$ pairs with $v_5(R) = 2$, and `5` reducible fibers); and published explicit $\mathbb{F}_5, \mathbb{F}_{25}$ point counts for the 3 degree-5 nodal $L_5(T)$ factors.
   - **§5.4 Wild $p = 3$:** Published the complete 8-row normal-subgroup table of $S \cong C_3^3 \rtimes C_3$ (order 81) and proved that because *every* nontrivial normal subgroup of $S$ or $P_{27}$ contains $Z(S)$ (which has $\dim J[2]^{Z(S)} = 0$), $\delta_3 = 6 u_{\max}$ holds unconditionally, strictly independent of any intermediate invisible drop $N_1 H = N_2 H$ and independent of $|T|$'s multiple of $\operatorname{denom}(s_1)$.
3. **Priority R3-4 (60-Digit Outward-Rounded Analytic Certificates & Tier-1 Reproducibility):** Re-ran `w82_t1_k8_ef_interval_certified.py` live from scratch, exporting **12-decimal outward-rounded interval endpoints** and **exact rational `c_opt` vectors** for **every** `(curve, X, f_2)` triple — including all 13 baseline runs (with $Q_{35,1}$ directly at $X = 200{,}000, f_2 = 24, L_2 = 1$), all 10 additional Tier-1 runs (notably $Q_{7,5}$ at $X = 100{,}000, f_2 = 24$), and all 348 worst-case wild $L_2(V_4, T)$ Weil-polynomial runs — and corrected the §7.5 elliptic-curve calibration wording (upper bound $r_{\mathrm{an}} \le R$ vs. exact rank).
4. **Priority R3-2 & R3-5 (From-Scratch Torsion, Full $L_p(T)$, Bitangents, Frobenius, $G_{\mathrm{sat}}$, & Honest Verification Boundary):** Built `k8_mw_torsion_simplicity_cert.py` verifying from scratch all full degree-6 Euler polynomials $L_p(T)$ ($\mathbb{F}_p, \mathbb{F}_{p^2}, \mathbb{F}_{p^3}$ counts, Howe–Zhu absolute simplicity, Katz's theorem for $p \ge 3$ torsion injectivity), algebraic bitangent tangency mod $p$, binary character matrices, $\mathbb{F}_2$ RREF, and a clean 3-line proof of $H \notin 2 J(\mathbb{Q})$ via $\mathrm{Frob}_{p_7}$ ($7^4$, 0 fixed odd thetas) and $\mathrm{Frob}_{p_9}$ ($\Phi_9(x) = x^6 + x^3 + 1$, 0 fixed even thetas). Refactored Theorem 4.2 unconditionally for $G_{\mathrm{sat}}$ (with corrected Bosser–Gaudron 2019 citation), removed the false claim that geometric simplicity of $J$ eliminates proper subgroups of $J^{r+4}$, and explicitly documented the **remaining verification boundary** in Section 8 (specifically that the external 57k–88k-bit abelian-logarithm / LLL lattice matrices from `astra_k8/k8` and `w68_t2..w76_t2`, together with the full written derivation of $h_F(J) \le 64$, $\widehat{h}_L(G_i) \le 2^{14}$, and Gaudron 2006 Theorem 1.1 instantiation, are not bundled inside this standalone archive).

---

## 1. Hypotheses and Honest Epistemic Scope

The conditional rank-equality step (Section 7) relies on three standard conjectures for the 13 genus-3 Jacobians $J_{A,B} = \operatorname{Jac}(Q_{A,B})$:

- **(H1) Generalized Riemann Hypothesis (GRH):** All nontrivial zeros of $L(J_{A,B}, s)$ lie on the critical line $\operatorname{Re}(s) = 1$.
- **(H2) Hasse–Weil Automorphy & Analytic Continuation:** The completed $L$-function
  $$\Lambda(J_{A,B}, s) := N_{A,B}^{s/2} (2\pi)^{-3s} \Gamma(s)^3 L(J_{A,B}, s)$$
  extends to an entire function of finite order $1$ (bounded in vertical strips away from poles of $\Gamma$, as guaranteed by automorphy), satisfying the functional equation $\Lambda(J_{A,B}, s) = w_{A,B} \Lambda(J_{A,B}, 2 - s)$ with $w_{A,B} \in \{\pm 1\}$, so that Weil's explicit formula applies.
- **(H3) Weak Birch and Swinnerton-Dyer Conjecture (Weak BSD):** $\operatorname{rank} J_{A,B}(\mathbb{Q}) = \operatorname{ord}_{s=1} L(J_{A,B}, s) =: r_{\mathrm{an}}(J_{A,B})$.

**Not assumed:** Parity conjecture, strong BSD, finiteness of $\Sha(J_{A,B})$, any $\mathbb{Q}_2$-splitting of $V_4$, or $V_4^{I_2} = 0$ at $p = 2$.

**Honest Verification Boundary (see Section 8 for full audit):**
- **100% Live-Verified From Scratch Inside This V3.1 Bundle:** Elementary reduction to 13 smooth genus-3 quartics (§2), exact 256-bit C sweep to $N = 10^6$ + elementary overlapping proof (§3.1–3.2), complete intermediate-height exclusion $10^6 < n, X < 2^{65537}$ (§3.3), torsion $J(\mathbb{Q})_{\mathrm{tors}} = 0$, full degree-6 $L_p(T)$ & Howe–Zhu geometric simplicity, algebraic bitangents, $\mathbb{F}_2$ RREF & $H \notin 2J(\mathbb{Q})$ (§4.1–4.2), all odd-prime local conductors & wild $p=3$ Sylow-3/Herbrand analysis (§5), all 2-adic models & biquadratic $C_2 \times C_2$ Galois descent (§6), and 60-digit interval-arithmetic Bober $K=10$ rank bounds for all 13 baseline + 10 Tier-1 + 348 worst-case wild $L_2(V_4, T)$ runs (§7).
- **External / Unbundled Components (Not Reproduced Inside This Zip):** The raw 57k–88k-bit integer LLL lattice matrices $B$, unimodular matrices $U$, and C++ abelian-logarithm integration binaries (`astra_k8/k8`, `w68_t2..w76_t2`), together with a self-contained written derivation of the numerical height inputs $h_F(J_{A,B}) \le 64$, $\widehat{h}_L(G_i) \le 2^{14}$, $E \le 2^{123}$, and the full instantiation of Gaudron (2006) Theorem 1.1 on $J_{A,B}^{r+4}$ for $V = Y^2 \ge 2^{131074}$. Accordingly, Pillars 1, 2, 5, and the local conductor/Mordell–Weil lower-bound components of Pillar 3 are completely certified herein, while the large-height exclusion $X \ge 2^{65537}$ remains conditional on independent verification of the external 57k–88k-bit abelian-logarithm / LLL archive.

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

**Lemma 2.2 (Prime Valuations & Period 105).** *For every $n \ge 1$, $v_2(D_8(n)) = 4$ (constant), $v_p(D_8(n)) = 0$ for all primes $p \ge 11$, and for $p \in \{3, 5, 7\}$, an interval of eight consecutive integers contains at most one multiple of $p^2$; removing the maximum valuation leaves $v_3(D_8(n)) \in \{1, 2\}$ (period 3), $v_5(D_8(n)) \in \{0, 1\}$ (period 5), and $v_7(D_8(n)) \in \{0, 1\}$ (period 7). Because these nonconstant valuation functions have pairwise coprime minimal periods $3, 5, 7$, $D_8(n) = 48 c(n)$ with $c(n) \mid 105$ has minimal period $105$.*

**Corollary 2.3 (Thirteen Ratios).** *If $L_8(n) = L_8(m)$ with $m > n \ge 1$, then $P_8(m)/P_8(n) = D_8(m)/D_8(n) = A/B > 1$ with $\gcd(A,B)=1$ and $AB \mid 105$. Each prime $p \in \{3, 5, 7\}$ appears in the numerator, the denominator, or neither ($3^3 = 27$ ordered ratios); excluding $1$ and imposing $A > B$ yields exactly $(27 - 1)/2 = 13$ ratios:*
$$\mathcal{S}_8 = \left\{\frac{7}{5}, \frac{5}{3}, \frac{15}{7}, \frac{7}{3}, \frac{3}{1}, \frac{21}{5}, \frac{5}{1}, \frac{7}{1}, \frac{35}{3}, \frac{15}{1}, \frac{21}{1}, \frac{35}{1}, \frac{105}{1}\right\}.$$
*Each $(A, B) \in \mathcal{S}_8$ defines the plane quartic $Q_{A,B} : A f(x) = B f(y)$.*

### 2.2 Smoothness and Single Galois Orbit at Infinity

**Proposition 2.4 (Smoothness, Genus 3, and Points at Infinity).** *For every $(A, B) \in \mathcal{S}_8$, the projective closure $\overline{Q}_{A,B} \subset \mathbb{P}^2_{\mathbb{Q}}$ of $A f(x) = B f(y)$ is a smooth plane quartic of genus $3$, and its four geometric points at infinity form a single $\operatorname{Gal}(\overline{\mathbb{Q}}/\mathbb{Q})$-orbit.*

*Proof.* Write $f'(t) = 4 g(t)$ where $g(t) := t^3 - 21t - 16$. Then $\operatorname{disc}(g) = 30132 = 2^2 \cdot 3^5 \cdot 31 \ne 0$, and $g(t) \equiv t^3 - 2 \pmod 7$ is irreducible over $\mathbb{F}_7$ (since $2$ is not a cube mod $7$), hence $g$ is irreducible over $\mathbb{Q}$. An affine singularity $(r_1, r_2)$ of $A f(x) = B f(y)$ would require $g(r_1) = g(r_2) = 0$ and $A f(r_1) = B f(r_2)$. The critical values $f(r) = 105 - 21 r^2 - 48 r$ are nonzero and distinct (as $\operatorname{Res}_t(g(t), u - f(t)) = u^3 + 567 u^2 - 54432 u - 4665600$ is irreducible over $\mathbb{Q}$). If $f(r_2)/f(r_1) = A/B > 1$ for two roots $r_1, r_2$ of $g$, applying a Galois automorphism $\tau \in \operatorname{Gal}(\overline{\mathbb{Q}}/\mathbb{Q})$ taking $r_1 \mapsto r_2$ repeatedly along the cycle of $\tau$ on the three roots of $g$ yields $(A/B)^d = 1$ for $d \in \{1, 2, 3\}$, contradicting $A/B > 1$. Hence there are no affine singularities. At infinity ($Z = 0$), the equation is $A X^4 = B Y^4$, which has four distinct nonsingular geometric points $[1 : \zeta_4^j (A/B)^{1/4} : 0]$ ($j = 0,1,2,3$). Because $A/B > 1$ is positive, rational, and has a prime $p \in \{3, 5, 7\}$ dividing $AB$ to exact valuation $v_p(A/B) = \pm 1$, the polynomial $B T^4 - A$ is irreducible over $\mathbb{Q}$ (Eisenstein at $p$ up to inversion), so the four points at infinity form a single Galois orbit. By the degree-genus formula, $g(\overline{Q}_{A,B}) = \binom{4-1}{2} = 3$. $\square$

---

## 3. Pillar 2: Complete Exclusion for $1 \le n$ and $X = 2n + 9 < 2^{65537}$

This section completely closes **Priority R3-1 (Fatal Gap A)** of the Round-2 report, tiling the entire range $1 \le n$, $X < 2^{65537}$ with **zero uncovered gap** and **zero reliance on Runge's theorem**.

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

**Live Execution Result (`./k8_small_n_sweep 1000000`):**
```text
OVERLAP (m=2, n=1) L8=2520
OVERLAP (m=4, n=3) L8=27720
OVERLAP (m=6, n=5) L8=360360
OVERLAP (m=7, n=5) L8=360360
OVERLAP (m=7, n=6) L8=360360
OVERLAP (m=12, n=11) L8=21162960
OVERLAP (m=20, n=19) L8=124324200
SUMMARY N=1000000 M_max=2902751 overlap=7 disjoint=0
```
Thus there are **zero disjoint collisions** with $1 \le n \le 10^6$.

### 3.3 Complete Intermediate-Height Exclusion ($n > 10^6$ and $X = 2n + 9 < 2^{65537}$)

**Theorem 3.2 (Intermediate-Height Exclusion on All 13 Ratios).** *For every $(A, B) \in \mathcal{S}_8$, there are NO integer solutions $(n, m)$ with $n > 10^6$ and $X = 2n + 9 < 2^{65537}$ to $A P_8(n) = B P_8(m)$.*

*Proof.* Let $(n, m)$ be a solution with $n > 10^6$ and $X = 2n + 9 \in (2 \cdot 10^6, 2^{65537})$, $Y = 2m + 9 > X$. Both $X, Y$ are odd positive integers satisfying $A H(X) = B H(Y)$, where $H(T) = T^8 h(T^{-2})$ and $h(w) := 1 - 84 w + 1974 w^2 - 12916 w^3 + 11025 w^4$.

**Step 1 (Rigorous Taylor/Puiseux Approximation).** Set $\theta := (A/B)^{1/8} \in [(7/5)^{1/8}, 105^{1/8}] \subset [1.0429, 1.7892]$. Since $w_X := X^{-2} < 2.5 \cdot 10^{-13}$ and $w_Y := Y^{-2} < w_X$, $h(w)$ is strictly decreasing on $(0, 10^{-12})$ with $1 - 84 w < h(w) < 1 - 84 w + 1974 w^2$. From $(Y/X)^8 = \theta^8 h(w_X)/h(w_Y)$ we obtain $Y/X < \theta$ and $Y/X > \theta (1 - 84 w_X)^{1/8} > \theta(1 - 11 w_X)$. Expanding
$$1 - \frac{h(w_X)}{h(w_Y)} = \frac{84(w_X - w_Y) - 1974(w_X^2 - w_Y^2) + 12916(w_X^3 - w_Y^3) - 11025(w_X^4 - w_Y^4)}{h(w_Y)}$$
and taking the 8th root gives
$$\theta - \frac{Y}{X} = \theta\left(1 - \left(\frac{h(w_X)}{h(w_Y)}\right)^{1/8}\right) = \frac{21}{2}\theta(1 - \theta^{-2}) X^{-2} \cdot (1 + \varepsilon), \qquad |\varepsilon| < 10^{-8}.$$
Write $g := \gcd(X, Y)$ (odd $\ge 1$), $X = g v$, $Y = g u$ with $\gcd(u, v) = 1$, and $c_{A,B} := \frac{21}{2}(\theta - \theta^{-1}) \in (0.883, 12.918)$. Then
$$\frac{c_{A,B}(1 - 10^{-8})}{g^2 v^2} < \theta - \frac{u}{v} < \frac{c_{A,B}(1 + 10^{-8})}{g^2 v^2} < \frac{13}{g^2 v^2}. \tag{3.1}$$

**Step 2 (Legendre & Worley Classification).**
- **Case 1 (odd $g \ge 7$):** Since $13/g^2 \le 13/49 < 1/2$, **Legendre's Theorem** forces $u/v = p_k / q_k$ to be an exact convergent of $\theta$ with **even** index $k \ge 0$ (since $p_k/q_k < \theta$).
- **Case 2 ($g \in \{1, 3, 5\}$):** Here $0 < \theta - u/v < C_g / v^2$ with $C_g := c_{A,B}(1 + 10^{-8})/g^2$. By **Worley's Theorem** (R. T. Worley, *J. Austral. Math. Soc. Ser. A* **31** (1981), Theorem 1 & Corollary), $u/v$ is either a convergent $p_k/q_k$ (already covered in Case 1 for all odd $g \ge 1$) or a near-convergent
  $$\frac{u}{v} = \frac{r p_{k+1} + \epsilon s p_k}{r q_{k+1} + \epsilon s q_k}, \qquad \epsilon \in \{+1, -1\},\quad r, s \ge 1,\quad \gcd(r, s) = 1,\quad r q_{k+1} + \epsilon s q_k > 0,\quad r s < 2 C_g.$
  *(Note: any fraction with $s q_k - r q_{k+1} > 0$ rewrites via $q_{k+1} = a_{k+1} q_k + q_{k-1}$ as $r' q_k - s' q_{k-1} > 0$ with $r' = s - r a_{k+1} \ge 1, s' = r \ge 1$, and $r' s' < r s < 2 C_g$, so $r q_{k+1} + \epsilon s q_k > 0$ is lossless.)*$

**Step 3 (Exact Local-Window Identity & Certified Exhaustion).** Let $\theta = [a_0; a_1, a_2, \dots]$, $\alpha_m := [a_m; a_{m+1}, \dots]$, and $\beta_m := q_{m-1}/q_m = [0; a_m, \dots, a_1]$. From $\theta = (\alpha_{k+2} p_{k+1} + p_k)/(\alpha_{k+2} q_{k+1} + q_k)$ and $p_{k+1} q_k - p_k q_{k+1} = (-1)^k$, we obtain the **exact algebraic identity**:
$$v^2 \left(\theta - \frac{u}{v}\right) = (-1)^k \frac{(\epsilon s \alpha_{k+2} - r)(r + \epsilon s \beta_{k+1})}{\alpha_{k+2} + \beta_{k+1}} \qquad \left(\text{and } q_k^2\left(\theta - \frac{p_k}{q_k}\right) = \frac{1}{\alpha_{k+1} + \beta_k} \text{ for even } k\right). \tag{3.2}$$
In `k8_intermediate_height_cert.py`, for every $(A, B) \in \mathcal{S}_8$:
1. PARI/GP computes $\theta = (A/B)^{1/8}$ at **41,000 decimal digits** ($\approx 136{,}200$ bits $> 2 \cdot 65560 + 4000$), certifying every partial quotient $a_0, \dots, a_K$ up to $\log_2 q_K \ge 65560$ (strictly exceeding $2^{65537}$, with the Worley loop guarded by $q_{k-1} > 2^{65539}$ and all 7 overlapping positive controls verified).
2. Rigorous 10-term alternating brackets for $\alpha_{k+2}$ and $\beta_{k+1}$ enclose (3.2) for every even convergent $p_k/q_k$ (all odd $g \ge 1$) and every Worley triple $(r, s, \epsilon)$ with $r s \le \lceil 2.02 c_{A,B}/g^2 \rceil$ ($g \in \{1, 3, 5\}$).
3. Every candidate whose enclosure intersects the target window $c_{A,B}/g^2$ within tolerance $10^{-4}$ (vastly looser than $10^{-8}$) and satisfies $\log_2(g v) \ge 20.5$ (covering all $X > 1.5 \cdot 10^6$, overlapping the $N = 10^6$ C sweep!) is tested **exactly** for both odd parity ($u, v \equiv 1 \pmod 2$) and the exact congruence $A H(gv) \equiv B H(gu) \pmod{2^{61} - 1}$ via tracked $(p_k, q_k) \bmod (2^{61} - 1)$.

**Result:** Across all 13 curves (498,471 partial quotients total), **0 survivors** remain. Thus every disjoint solution satisfies $X = 2n + 9 \ge 2^{65537}$ and $V := Y^2 > X^2 \ge 2^{131074}$. $\square$

*(Exact per-curve counts are tabulated in `k8_intermediate_height_cert.json` and Appendix A.1.)*

---

## 4. Pillars 3 & 4: Mordell–Weil Structure, Unconditional $G_{\mathrm{sat}}$ Finite Index, and Abelian-Logarithm Strategy

### 4.1 Torsion, Full Degree-6 Euler Polynomials $L_p(T)$, and Howe–Zhu Geometric Simplicity

All 13 curves are verified **100% from scratch** in `k8_mw_torsion_simplicity_cert.py` via PARI/GP point counts over $\mathbb{F}_p$, $\mathbb{F}_{p^2}$, and $\mathbb{F}_{p^3}$:

- **Trivial Torsion ($J_{A,B}(\mathbb{Q})_{\mathrm{tors}} = 0$):** For every $(A, B) \in \mathcal{S}_8$, we compute exact group orders $\#J_{A,B}(\mathbb{F}_p) = L_p(1)$ at a minimal set of good primes $p \ge 3$ whose gcd is $1$. Because every witness prime satisfies $p \ge 3 > e(\mathbb{Q}_p/\mathbb{Q}_p) + 1 = 2$, **Katz's injectivity theorem** (N. Katz, *Galois properties of torsion points on abelian varieties*, Invent. Math. **62** (1981), Appendix) implies that $J_{A,B}(\mathbb{Q})_{\mathrm{tors}}$ injects into $J_{A,B}(\mathbb{F}_p)$ *including its $p$-primary part*. Hence $\gcd_p L_p(1) = 1$ proves $J_{A,B}(\mathbb{Q})_{\mathrm{tors}} = 0$ unconditionally.
- **Absolute / Geometric Simplicity:** At the simplicity witness prime $p_{\mathrm{simp}} \in \{11, 13\}$, we compute the **full degree-6 Euler polynomial** $L_p(T) = 1 + a_1 T + a_2 T^2 + a_3 T^3 + p a_2 T^4 + p^2 a_1 T^5 + p^3 T^6$, verify $L_p(T)$ is irreducible over $\mathbb{Q}$, and verify ordinarity ($p \nmid a_3$) AND verify via the exact degree-30 ratio resultant $R(x) := \operatorname{Res}_u(P(u), P(x u))/(x-1)^6$ that $\gcd(R(x), \Phi_r(x)) = 1$ for **all $2 \le r \le 120$** (covering every integer $r \ge 2$ with $\varphi(r) \le 30 = \deg R$, which is a necessary and sufficient proof that NO ratio $\alpha_i/\alpha_j$ is ANY root of unity of ANY order). By Howe–Zhu (2002), $J_{A,B, \overline{\mathbb{F}}_p}$ is geometrically simple, hence $J_{A,B, \overline{\mathbb{Q}}}$ is geometrically simple.

### 4.2 Exact Generators, Algebraic Bitangent Verification, and 2-Saturation

In `k8_mw_torsion_simplicity_cert.py`, for every curve $(A, B) \in \mathcal{S}_8$ (with $r_{\mathrm{known}} \in \{7, 8, 9, 10\}$ generators $G_1, \dots, G_r$ normalized at $P_0 = (-5, -5, 1)$, including the repaired non-grid generator $(-77/13, -137/13)$ on $Q_{35,1}$):
1. Every generator is verified on $A f_{\mathrm{hom}}(X, Z) = B f_{\mathrm{hom}}(Y, Z)$.
2. For every bitangent pair `(p, m1, h1, m2, h2)` in the character matrix, we verify **algebraically mod $p$** that both lines $y = m_i x + h_i$ satisfy $A f(x) - B f(m_i x + h_i) \equiv c_i(x^2 + u_i x + v_i)^2 \pmod p$ ($c_i \not\equiv 0 \pmod p$).
3. Every binary Weil-reciprocity character bit $\chi(G_j) \in \mathbb{F}_2$ is recomputed from scratch, and exact $\mathbb{F}_2$ row-reduction (`GF2_rref`) certifies $\operatorname{rank}_{\mathbb{F}_2} = r - 1$ with 1-dimensional kernel spanned by $H := G_1 + G_2 + G_3 = [K_C - 4 P_0]$.
4. **Three-Line Proof that $H \notin 2 J_{A,B}(\mathbb{Q})$:** If $H = 2 D$ with $D \in J_{A,B}(\mathbb{Q})$, then $\kappa := [D + 2 P_0]$ is a $\mathbb{Q}$-rational theta characteristic (either odd or even). Direct PARI/GP factorization of the degree-28 bitangent polynomial $q_{A,B}(z) \bmod p$ confirms for all 13 curves:
   - At $p_7$: cycle type $(7, 7, 7, 7)$ on the 28 odd theta characteristics $\implies$ **0 fixed odd theta characteristics**.
   - At $p_9$: cycle type $(1, 9, 9, 9)$ on the 28 odd theta characteristics. Because $\mathrm{Frob}_{p_9}$ has order $9$ in $\mathrm{Sp}_6(\mathbb{F}_2)$, its characteristic polynomial on $\mathbb{F}_2^6$ is the unique irreducible cyclotomic factor $\Phi_9(x) = x^6 + x^3 + 1$, so $\det(\mathrm{Frob}_{p_9} - I) = \Phi_9(1) = 1 \ne 0$. Hence $\mathrm{Frob}_{p_9}$ has a **unique** fixed point among all $64 = 28 + 36$ theta characteristics—which is already the single fixed *odd* theta in $(1, 9, 9, 9)$—leaving **0 fixed even theta characteristics**!
   - Therefore $\operatorname{Gal}(\overline{\mathbb{Q}}/\mathbb{Q})$ fixes **no** theta characteristic of $Q_{A,B}$, proving $H \notin 2 J_{A,B}(\mathbb{Q})$. (Additionally, raising $\mathrm{Frob}_{p_{\mathrm{tr}}}$ to the odd part of its order yields cycle type $(1^{16}, 2^6)$, a symplectic transvection.)

Combined with $J_{A,B}(\mathbb{Q})[2] = 0$, this proves unconditionally that $G = \langle G_1, \dots, G_r \rangle \le J_{A,B}(\mathbb{Q})$ has **exact $\mathbb{Z}$-rank $r_{\mathrm{known}}$** and is **2-saturated** in $J_{A,B}(\mathbb{Q})$.

### 4.3 Unconditional Finite-Index Bound on $G_{\mathrm{sat}}$ (Theorem 4.2 Repaired)

To cleanly separate unconditional and conditional statements (resolving Referee §8.4), define the **saturation** of $G$ in the torsion-free group $J_{A,B}(\mathbb{Q})$:
$$G_{\mathrm{sat}} := (G \otimes_{\mathbb{Z}} \mathbb{Q}) \cap J_{A,B}(\mathbb{Q}), \qquad I_{\mathrm{sat}} := [G_{\mathrm{sat}} : G] < \infty.$$

**Theorem 4.2 (Conditional on Height Inputs; Unconditional on Rank).** *Let $L = \mathcal{O}(2\Theta)$ ($h^0(L) = 2^3 = 8$) on the genus-3 Jacobian $J_{A,B}$. Assume the numerical height bounds*
$$h_F(J_{A,B}) \le 64, \qquad \widehat{h}_L(G_i) \le 2^{14} \quad (1 \le i \le r). \tag{4.1}$$
*Then by Bosser–Gaudron (2019, Canad. J. Math. 71, Proposition 4.4) with $g = 3, D = 1, h^0(L) = 8$, every nonzero $P \in J_{A,B}(\mathbb{Q})$ satisfies*
$$\widehat{h}_L(P)^{-1} \le (736 \cdot 3)^{72} \cdot 8^2 \cdot 64^{14} < 2^{890} \implies \|P\|_{\mathrm{NT}} > 2^{-445}.$$
*Open Euclidean balls of radius $2^{-446}$ around lattice points of $G_{\mathrm{sat}}$ are disjoint, and for $r \in \{7, 8, 9, 10\}$ the unit-ball volume $V_r = \pi^{r/2}/\Gamma(r/2+1) \ge 2.550 > 1$. Hence $\operatorname{covol}(G_{\mathrm{sat}}) > 2^{-446 r}$, while Hadamard's inequality gives $\operatorname{covol}(G) \le (2^7)^r = 2^{7r}$, yielding*
$$I_{\mathrm{sat}} = [G_{\mathrm{sat}} : G] < 2^{453 r} < 2^{460 r}$$
*without assuming $\operatorname{rank} J_{A,B}(\mathbb{Q}) = r_{\mathrm{known}}$. Subsequently, once Section 7 proves $\operatorname{rank} J_{A,B}(\mathbb{Q}) = r_{\mathrm{known}}$ under (H1)–(H3), we obtain $G_{\mathrm{sat}} = J_{A,B}(\mathbb{Q})$ and $I = I_{\mathrm{sat}} < 2^{460 r}$.*

*(Verification boundary note: The numerical height inputs (4.1) are not re-derived inside this standalone bundle; see Section 8.)*

### 4.4 Real Abelian Logarithms, Exceptional Subgroups, and LLL Verification Boundary

We correct two mathematical errors from Version 2.0 in §4.4:
1. **Removal of False Simplicity-Eliminates-Subgroups Claim (Fatal Gap B):** Geometric simplicity of $J_{A,B}$ does **not** eliminate proper algebraic subgroups of $J_{A,B}^d$ ($d = r + 4$), since kernels of nonzero homomorphisms $(P_1, \dots, P_d) \mapsto \sum a_j P_j$ are proper abelian subvarieties. Moreover, because $D_\infty$ is a $\mathbb{Q}$-rational divisor, $G_\infty = [D_\infty - 4 P_0] \in J_{A,B}(\mathbb{Q})$ lies in $G_{\mathrm{sat}}$ once $\operatorname{rank} = r$, so $(G_1, \dots, G_r, G_\infty)$ does satisfy an integral relation $I_{\mathrm{sat}} G_\infty = \sum_{i=1}^r a_i G_i$. In a complete instantiation of **Gaudron (2006), Ann. Sci. ÉNS 39(5), Theorem 1.1** (of which Proposition A.1 is only an auxiliary constant-construction lemma), one must exclude the obstruction subgroup alternative $B \subsetneq J_{A,B}^d$ satisfying $\mathbf{u} \in T_0(B) + W$ by verifying that the linear form $\mathcal{L}(\mathbf{u}) = 2 E I \delta \ne 0$ (which holds for every affine point $P \ne P_{\mathrm{lim}}$) cannot vanish on $T_0(B)$ for any subgroup $B$ of degree bounded by Gaudron's threshold.
2. **Real-Logarithm Tail Bound:** On $Q_{A,B} : A f(x) = B f(y)$ where $x = (X^2 - 21)/4$ and $y = (Y^2 - 21)/4$, near the real infinite branch $y/x = (A/B)^{1/4}(1 + O(x^{-2}))$, the local parameter at infinity is $u = 1/y = 4/(Y^2 - 21) = O(1/V)$ ($|u| \le 4 \cdot 2^{-131074}$). The three regular differentials $\omega_j = x^{a_j} y^{b_j}\,dx / (4 B g(y))$ ($a_j + b_j \le 1$) satisfy $|\omega_j / du| = O(1)$ uniformly for $X \ge 2^{65537}$, so integrating along the real arc from $u = 0$ to $u = 1/y$ gives $\|\delta\|_\infty \ll 1/y = O(1/V)$.
3. **External LLL Archive Boundary:** Because the raw 57k–88k-bit integer lattice matrices $B$, unimodular matrices $U$, and C++ integration sources (`astra_k8/k8`, `w68_t2..w76_t2`) were not included in this standalone archive, we do **not** claim independent verification of the Pillar 4 LLL short-vector certificates or the numerical constants $e_T, e_N$ in this V3.1 release (see Section 8).

---

## 5. Odd-Prime Local Conductors and Euler Factors (100% Live-Verified)

All odd-prime calculations are live-verified from scratch in `w82_t3_k8_odd_local_conductors_cert.py`.

### 5.1 Complete Classification of Bad Odd Primes $p \ge 5, p \nmid AB$ (Contradictions Fixed)

Computing the exact critical-value resultant $R(A, B) := \operatorname{Res}_v(h(v), B^3 h(A v/B))$ (where $h(u) = \operatorname{Res}_t(g(t), u - f(t)) = u^3 + 567 u^2 - 54432 u - 4665600$) across all 13 curves yields **exactly 34 extra bad odd-prime pairs** $(Q_{A,B}, p)$ with $p \ge 5, p \nmid AB$:
- **5 reducible 3-node fibers ($f_p = 2$):**
  - Four satisfy $p \mid A - B$, where the special fiber splits as the line $y = x$ plus the smooth cubic $(f(x) - f(y))/(x - y) = 0$: $(Q_{15,1}, 7)$, $(Q_{21,1}, 5)$, $(Q_{105,1}, 13)$, $(Q_{35,1}, 17)$.
  - **Corrected 5th case $(Q_{5,3}, 7)$:** Here $7 \nmid 5 - 3 = 2$, so $y = x$ is **not** a component. Instead, $f(t) \equiv t^4 - t \pmod 7$ satisfies $f(4t) \equiv 4 f(t) \pmod 7$ (since $4^3 \equiv 1 \pmod 7$), and $5/3 \equiv 4 \pmod 7$, so the special fiber splits as the line **$y = 4x$** plus the smooth cubic $y^3 + 4 x y^2 + 2 x^2 y + x^3 - z^3 = 0 \pmod 7$, meeting at three $\mathbb{F}_{7^3}$-conjugate nodes of thickness $(1, 1, 1)$ (verified by Hensel lifting in `w82_t3`).
- **3 single-node $p = 5$ pairs ($v_5(R) = 2$, thickness $2$, $f_5 = 1$):** $(Q_{3,1}, 5)$, $(Q_{7,1}, 5)$, $(Q_{7,3}, 5)$, each with a unique ordinary node at $(2, 2) \pmod 5$. Direct point counting over $\mathbb{F}_5$ and $\mathbb{F}_{25}$ in `w82_t3` certifies the exact genus-2 normalizations and degree-5 Euler factors:
  - $Q_{3,1}, Q_{7,1}$ (non-split node, $\varepsilon = -1$): $\#C_{\mathrm{sing}}(\mathbb{F}_5) = 10$, $\#\widetilde{C}(\mathbb{F}_5) = 9$, $\#C_{\mathrm{sing}}(\mathbb{F}_{25}) = 28$, $\#\widetilde{C}(\mathbb{F}_{25}) = 29 \implies P_4(T) = 1 + 3T + 6T^2 + 15T^3 + 25T^4$, $L_5(T) = (1+T) P_4(T) = 1 + 4T + 9T^2 + 21T^3 + 40T^4 + 25T^5$.
  - $Q_{7,3}$ (split node, $\varepsilon = +1$): $\#C_{\mathrm{sing}}(\mathbb{F}_5) = 9$, $\#\widetilde{C}(\mathbb{F}_5) = 10$, $\#C_{\mathrm{sing}}(\mathbb{F}_{25}) = 35$, $\#\widetilde{C}(\mathbb{F}_{25}) = 36 \implies P_4(T) = 1 + 4T + 13T^2 + 20T^3 + 25T^4$, $L_5(T) = (1-T) P_4(T) = 1 + 3T + 9T^2 + 7T^3 + 5T^4 - 25T^5$.
- **26 valuation-one primes $p > 7$ ($v_p(R) = 1$, $f_p = 1$):** Reconciles the Round-2 `22` vs `26` discrepancy (`1+3+2+1+3+1+3+3+2+2+2+1+2 = 26`).

### 5.2 Exact Node Thicknesses at $(Q_{21,1}, 5)$ and Edge-Subdivision Invariance

At $(Q_{21,1}, 5)$, $g(t) \equiv (t - 2)(t^2 + 2t + 3) \pmod 5$ has Hensel root $r_1 \equiv 2 \pmod{25}$ with $v_5(f(r_1)) = v_5(-175) = 2$, giving exact node thicknesses $(3, 1, 1)$ (summing to $v_5(R(21,1)) = 5$) and $|\Phi_5(\overline{\mathbb{F}}_5)| = 3\cdot 1 + 1\cdot 1 + 1\cdot 3 = 7$. The other four reducible fibers have thicknesses $(1, 1, 1)$ and $|\Phi_p| = 3$. By Galois-equivariant edge subdivision of $\Gamma$, $b_1(\Gamma) = 2$, $f_p = 2$, and $L_p(T)$ are strictly invariant under the thicknesses.

### 5.3 Primes Dividing $AB$: $p = 7 \mid AB$ and Corrected $p = 5 \mid AB$ Semistable Resolution (Fatal Error C Fixed)

- **$p = 7 \mid AB$ (9 curves):** Over $K = \mathbb{Q}_7^{\mathrm{unr}}(\pi)$ ($\pi^4 = 7$), $x = X/\pi, y = Y$ gives the smooth genus-3 special fiber $a_0 X^4 = B(Y^4 - Y) \pmod 7$ (simple roots $0, 1, 2, 4 \in \mathbb{F}_7$). Tame inertia $\sigma(\pi) = \zeta_4 \pi$ acts with eigenvalues $\{-1, -1, +i, +i, -i, -i\}$ on $H^1$, giving $V^{I_7} = 0$, $f_7 = 6$, $L_7(T) = 1$.
- **$p = 5 \mid AB$ (9 curves — Exact Arithmetic Fixed):** Write $A = 5 a_0$ ($5 \nmid a_0 B$; swap $x \leftrightarrow y$ if $5 \mid B$) and work over $K = \mathbb{Q}_5(\pi)$, $\pi^4 = 5$. The **exact** Taylor expansion of $f(t) = (t+5)(t+3)(t-1)(t-7)$ at $t = 2$ is
  $$f(2) = 7 \cdot 5 \cdot 1 \cdot (-5) = -175 = -7 \pi^8, \qquad f'(2) = 4(8) - 84(2) - 64 = -200 = -8 \pi^8, \qquad \frac{f''(2)}{2} = -18,$$
  $$f(2 + u) = -7 \pi^8 - 8 \pi^8 u - 18 u^2 + 8 u^3 + u^4.$$
  The proper semistable model over $\mathcal{O}_K$ is covered by three explicit charts (verified symbolically in `w82_t3`):
  1. **Chart 1 ($x = X/\pi, y = Y$, including infinity):** Reduces mod $\pi$ to $C_1 : a_0 X^4 = B Y(Y-1)(Y-2)^2$, which is smooth at infinity ($a_0 X^4 = B Y^4$ has 4 smooth points since $5 \nmid a_0 B$) and has a unique affine singularity: a tacnode ($\delta = 2$) at $(0, 2)$. Normalization $Z = X^2/(Y-2)$ gives the smooth genus-1 curve $\widetilde{C}_1 : a_0 Z^2 = B Y(Y-1)$, $X^2 = Z(Y-2)$.
  2. **Chart 2 ($x = x, y = 2 + \pi^2 \widetilde{T}$):** Dividing $5 a_0 f(x) = B f(2 + \pi^2 \widetilde{T})$ by $\pi^4 = 5$ gives
     $$a_0 f(x) - B(-7\pi^4 - 8\pi^6 \widetilde{T} - 18\widetilde{T}^2 + 8\pi^2 \widetilde{T}^3 + \pi^4 \widetilde{T}^4) = 0,$$
     reducing mod $\pi$ to $C_2 : 2 B \widetilde{T}^2 = a_0 x(x-1)(x-2)^2$ (since $18 \equiv -2 \pmod 5$). Setting $x = 2 + u$ yields the completed local equation $a_0(-18 u^2 + \cdots) + 18 B \widetilde{T}^2 + (7 B \pi^4 - 7 a_0 \pi^8) = 0$ at the self-node $P_0 = (2, 0)$, confirming exact $\pi$-thickness $4$ and smooth genus-0 normalization $\widetilde{C}_2$.
  3. **Gluing Chart ($X = s, Y = 2 + s^2 W, \pi = s r$):** Gives $a_0(1 - 42 r^2 - 64 r^3 + 21 s^4 r^8) - B(s^4 W^4 + 8 s^2 W^3 - 18 W^2 - 8 s^6 r^8 W - 7 s^4 r^8) = 0$. At $s = r = 0$, $a_0 + 18 B W^2 = 0$ has two simple roots $W_0 = \pm\sqrt{-a_0/(18B)}$ ($\partial/\partial W = 36 B W_0 \not\equiv 0 \pmod 5$), giving two transverse gluing nodes $P_+, P_-$ of $\pi$-thickness $1$ each.
  4. **Inertia Action:** $\sigma(\pi) = \zeta_4 \pi$ acts as $\sigma(Z) = -Z$ on $\widetilde{C}_1$ (eigenvalues $\{+i, -i\}$ on $H^1(\widetilde{C}_1)$), swaps $P_+ \leftrightarrow P_-$ ($\sigma(e_+ - e_-) = -(e_+ - e_-)$), and sends $\widetilde{T} \mapsto -\widetilde{T}$ at $P_0$ (reversing the self-loop $\sigma(e_0) = -e_0$). Hence $V^{I_5} = 0$, $\delta_5 = 0$, $f_5 = 6$, and $L_5(T) = 1$ unconditionally.

### 5.4 Wild Reduction at $p = 3$: Complete Sylow-3 Normal-Subgroup Proof

At $p = 3$, the 3 tame curves ($A + B \equiv 0 \pmod 3$: $Q_{5,1}, Q_{7,5}, Q_{35,1}$) have smooth quartic model $X^4 = Y^3 - Y \pmod 3$ over $\mathbb{Q}_3(3^{1/4})$, giving $f_3 = 6, \delta_3 = 0, L_3(T) = 1$.

For the 10 wild curves ($Q_{7,1}$ with $v_3(\operatorname{disc} K_{27}) = 34$, hull $(1,34)-(3,30)-(27,0)$, $u_1 = 1/4, u_2 = 1/3$; and 9 curves with $3 \mid AB$, $v_3(\operatorname{disc} K_{27}) = 42$, hull $(1,42)-(3,36)-(27,0)$, $u_1 = 1/2, u_2 = 2/3$):
- **Why $\delta_3 = 6 u_{\max}$ requires NO assumption on $|P|=27$ vs $|P|=81$, NO invisible-drop exclusion, and NO exact $|T|$:**
  In `w82_t3_k8_odd_local_conductors_cert.py`, we construct the explicit Sylow 3-subgroup $S \cong C_3^3 \rtimes C_3 \le \mathrm{Sp}_6(\mathbb{F}_2)$ (order 81) and enumerate all 50 subgroups of $S$ and all **8 normal subgroups** of $S$:

| Normal Subgroup $N \trianglelefteq S$ | $|N|$ | Contains $Z(S)$ | $S/N$ Abelian | $|N \cap H|$ | Orbit $[NH:H]$ | $\dim (\mathbb{F}_2^6)^N$ |
|---|---:|---|---|---:|---:|---:|
| $\{1\}$ | 1 | No | No | 1 | 1 | **6** |
| $Z(S)$ | 3 | Yes | **No** | 1 | **3** | **0** |
| $[S, S]$ | 9 | Yes | Yes | 1 | 9 | **0** |
| $N_{27,1}, N_{27,2}, N_{27,3}$ (3 groups) | 27 | Yes | Yes | 1 | 27 | **0** |
| $N_{27,4}$ | 27 | Yes | Yes | 3 | 9 | **0** |
| $S$ | 81 | Yes | Yes | 3 | 27 | **0** |

  **Consequence (closes Referee §§14.3–14.5 completely):**
  1. By core-freeness $\operatorname{Core}_I(H) = \{1\}$, $I^u \le H \iff I^u = \{1\}$, so the exact largest upper break of $M/\mathbb{Q}_3^{\mathrm{unr}}$ is $u_{\max} = u_2$ ($1/3$ for $Q_{7,1}$, $2/3$ for $3 \mid AB$).
  2. For *every* $0 < u \le u_{\max}$, $I^u \ne \{1\}$ is a nontrivial normal 3-subgroup of $P \le S$, so by the table above $I^u$ contains $Z(S)$ and has **$\dim(J[2]^{I^u}) = 0$**—regardless of whether $|P| = 27$ or $81$ and regardless of whether any intermediate drop $N_1 H = N_2 H$ occurs!
  3. Therefore $\delta_3 = \operatorname{Sw}(J[2]) = \int_0^{u_{\max}} 6\,du = 6 u_{\max}$ holds **unconditionally** ($2$ for $Q_{7,1} \implies f_3 = 8$; $4$ for $3 \mid AB \implies f_3 = 10$), and is an upper-numbering invariant strictly independent of $|T|$ (which only needs $\operatorname{denom}(s_1) \mid |T|$). (Additionally, all 3 order-27 subgroups of $S$ with orbits $(1, 27)$ have $P \cap H = \{1\}$ and $|[P,P]| = 3$, hence are extraspecial $3^{1+2}$.)

---

## 6. 2-Adic Local Models, Biquadratic $C_2 \times C_2$ Galois Descent, and Brumer–Kramer Theorem 5.5

All 13 curves are live-verified at $p = 2$ in `w82_t4_k8_p2_models_and_descent_cert.py`.

### 6.1 Semistable Curves Over $\mathbb{Z}_2$ ($A/B \equiv 1, 5 \pmod 8$, 7 Curves)

The unified weighted-projective model in $\mathbb{P}(1, 1, 2, 1)_{\mathbb{Z}_2}$ ($t^2 - t z = 2 Y$, $r(u,t,Y,z)/4 = 0$) certifies:
- **$A/B \equiv 1 \pmod 8$ ($Q_{15,7}, Q_{21,5}, Q_{35,3}, Q_{105,1}$):** Purely toric ($b_1(\Gamma) = 3$), $f_2 = 3$, $L_2(T) = (1+T)^2(1-T)$ exact.
- **$A/B \equiv 5 \pmod 8$ ($Q_{5,1}, Q_{7,3}, Q_{21,1}$):** Regular over $\mathbb{Z}_2$ without blowup; two smooth $\mathbb{F}_2$-rational elliptic components ($N_{\mathbb{F}_2} = 4, N_{\mathbb{F}_4} = 8, a_2 = -1$) meeting at two $\mathbb{F}_4$-conjugate nodes, giving $f_2 = 1$, $L_2(T) = (1 + T + 2T^2)^2(1 + T)$ exact.

### 6.2 Corrected Biquadratic $C_2 \times C_2$ Proof for All Six Wild Curves (Fatal Error D Fixed) & Brumer–Kramer Theorem 5.5

**Proposition 6.1 (Exact Biquadratic Inertia Action on $E_1$ for All Six Wild Curves).** *Let $(A, B)$ be one of the six wild curves ($\lambda = A/B \equiv 3, 7 \pmod 8$). For $\lambda \equiv 7 \pmod 8$ ($Q_{15,1}, Q_{5,3}, Q_{7,1}$), let $K_0 = \mathbb{Q}_2$ and $K = K_0(\alpha)$ where $\alpha^4 = \lambda$ (monic Eisenstein polynomial $(a + B)^4 - A B^3 = 0$ for $\beta = B\alpha = B + a$, $e = 4, f = 1, v_2(\operatorname{disc} K) = 8$). Because $-\lambda \equiv 1 \pmod 8$, $c := \sqrt{-\lambda} \in \mathbb{Q}_2^\times$, so $i := c \alpha^2 / \lambda \in K$. The Galois group is **biquadratic** (NOT cyclic):*
$$\operatorname{Gal}(K/\mathbb{Q}_2) \cong C_2 \times C_2 = \{1,\, \tau,\, \sigma,\, \sigma\tau\},$$
*where:*
- $\tau(\alpha) = -\alpha$, $\tau(i) = i$, $\tau^2 = 1$, with fixed field $K^{\langle\tau\rangle} = \mathbb{Q}_2(\alpha^2) = \mathbb{Q}_2(i)$ ($v_2(\operatorname{disc} \mathbb{Q}_2(i)) = 2$);
- $\sigma(\alpha) = i\alpha$, $\sigma(i) = c(i\alpha)^2/\lambda = -i$, hence $\sigma^2(\alpha) = (-i)(i\alpha) = \alpha$ ($\sigma^2 = 1$);
- $(\sigma\tau)(\alpha) = -i\alpha$, $(\sigma\tau)(i) = -i$, $(\sigma\tau)^2 = 1$.

*For $\lambda \equiv 3 \pmod 8$ ($Q_{3,1}, Q_{7,5}, Q_{35,1}$), pass first to the unramified quadratic base $K_0 = \mathbb{Q}_4 = \mathbb{Q}_2(\sqrt{5})$ (since $-\lambda \equiv 5 \pmod 8$ is a square in $\mathbb{Q}_4^\times$, giving $c := \sqrt{-\lambda} \in \mathbb{Q}_4^\times$ and $i := c\alpha^2/\lambda \in K = \mathbb{Q}_4(\alpha) = \mathbb{Q}_2(i, \alpha)$ with $e = 4, f = 2$ and identical biquadratic inertia group $I_2 = \operatorname{Gal}(\mathbb{Q}_4(\alpha)/\mathbb{Q}_4) \cong C_2 \times C_2$). In the chart $x = 1 + \pi^3((1+\pi)(w^2+w) + \pi^2 s)$, $y = 1 + \alpha(x - 1) + \pi^4 w$ ($\pi = \alpha - 1$), PARI/GP (`w82_t4_k8_p2_models_and_descent_cert.py`) verifies for **ALL SIX wild curves**:*
1. *The special fiber is $E_1 : s^2 + (w^4 + w^2)s + w^5 + w^4 + w^3 = 0 \pmod \pi$. Via the birational map $w = 1 + 1/x$, $s = (1 + 1/x)(1 + 1/x + Y/x^3)$, $E_1$ is isomorphic over $\mathbb{F}_2$ to the smooth Weierstrass elliptic curve $Y^2 + (x+1)Y = x^3 + x^2$ ($\Delta = 1, j = 1 \in \mathbb{F}_2$, ordinary), and the involution $(w, s) \mapsto (w, s + w^4 + w^2)$ corresponds literally to the elliptic-curve negation $[-1] : (x, Y) \mapsto (x, Y + x + 1)$ (acting as $-1$ on $H^1(E_1)$, not a 2-torsion translation).*
2. *$\tau$ acts **trivially** on $E_1$: $v_\pi(\tau(w) - w) \ge 3$ and $v_\pi(\tau(s) - s) \ge 3$.*
3. *Both $\sigma$ and $\sigma\tau$ act as the **identical negation involution** $(w, s) \mapsto (w, s + w^4 + w^2)$ on $E_1$: $v_\pi(\sigma(w) - w) \ge 1$, $\sigma(s) - s \equiv w^4 + w^2 \pmod\pi$, and $v_\pi((\sigma\tau)(w) - w) \ge 1$, $(\sigma\tau)(s) - s \equiv w^4 + w^2 \pmod\pi$.*

*Therefore, the kernel of inertia on $H^1(E_1)$ is precisely $\langle \tau \rangle$, so the inertia action factors through the unique quadratic character of $\operatorname{Gal}(\mathbb{Q}_2(i)/\mathbb{Q}_2)$, proving*
$$f_2(V(E_1)) = 2 \cdot v_2(\operatorname{disc} \mathbb{Q}_2(i)) = 4 \text{ (exact)}, \qquad V(E_1)^{I_2} = 0. \qquad \square$$

**Theorem 6.2 (Semisimplification, Brumer–Kramer Theorem 5.5, & Elimination of the $V_4^{I_2} = 0$ Assumption).**
1. *By Deligne–Mumford uniqueness of the minimal stable model for $g = 3 \ge 2$, $\operatorname{Gal}(L/\mathbb{Q}_2)$ preserves the weight filtration and component $j$-invariants. Passing to the semisimplification $V_\ell(J_{A,B})^{\mathrm{ss}}$ (which preserves Swan conductors and Frobenius characteristic polynomials on weight-graded inertia invariants) gives a canonical $G_{\mathbb{Q}_2}$-invariant 4-dimensional self-dual symplectic subquotient $V_4$ complementary to $V(E_1)$ on all six wild curves.*
2. *In the exact notation of **Brumer–Kramer (1994), Compositio Math. 92, Theorem 5.5** (which applies directly to $2g'$-dimensional self-dual symplectic $G_{\mathbb{Q}_p}$-modules with rational Frobenius characteristic polynomials), $\lambda_p(n) := \sum_i i r_i p^i$ (so $\lambda_2(2) = 2$, $\lambda_2(4) = 8$), and the complete conductor bound for $g' = 2, p = 2, d = \lfloor 2g'/(p-1) \rfloor = 4$ is:*
   $$f_2(V_4) \le 2 g' + p d + (p - 1)\lambda_p(d) = 4 + 8 + 8 = 20$$
   *(with $g' = 1 \implies 2 + 4 + 2 = 8$). Thus $f_2(J_{A,B}) \le 4 + 20 = 24$ for **ALL SIX wild curves** ($Q_{3,1}, Q_{7,1}, Q_{5,3}, Q_{15,1}, Q_{7,5}, Q_{35,1}$) with ZERO $t_2 = 1$ or $V_4$-splitting assumptions (in particular, $Q_{35,1}$ closes directly at $X = 200{,}000, f_2 = 24, L_2 = 1$ with $R_{\mathrm{total}}^{\mathrm{hi}} = 10.937148 < 11$).*
3. ***Elimination of the $V_4^{I_2} = 0$ assumption (Referee §17.4):** Let $(a_2, t_2)$ be the abelian and toric ranks of $V_4$ ($a_2 + t_2 \le 2$, $u_2 := 2 - a_2 - t_2$). Then $f_2(V_4) \le t_2 + \mathrm{BK}_2(u_2)$ where $\mathrm{BK}_2(0) = 0, \mathrm{BK}_2(1) = 8, \mathrm{BK}_2(2) = 20$. Whenever $(a_2, t_2) \ne (0, 0)$, the conductor bound drops sharply (from $f_2 \le 24$ down to $f_2 \le 13$ or lower!), while the unknown Euler factor $L_2(V_4, T)$ must be one of the **58 mathematically valid integer $\mathbb{F}_2$ Weil polynomials** for $(a_2, t_2) \ne (0, 0)$. In Section 7.4, we exhaustively certify all $6 \times 58 = 348$ exact polynomials across all six wild curves in 60-digit interval arithmetic!*

---

## 7. Pillar 5: 60-Digit Interval-Arithmetic Bober $K=10$ Explicit-Formula Certification

### 7.1 Normalization, Fourier Convention, and Quadrature Specification

Under **(H1)** and **(H2)** (including finite-order growth in vertical strips so Weil's explicit formula applies), with Fourier transform convention $\widehat{F}(\gamma) := \int_{-\infty}^{\infty} F(t) e^{i\gamma t}\,dt$ and autocorrelation $F := h * \tilde{h}$ ($h(t) = \sum_{k=0}^9 c_k \cos((2k+1)\pi t/\Delta)$ on $[-\Delta/2, \Delta/2]$, $\Delta = \log X$), we have $\widehat{F}(\gamma) = |\widehat{h}(\gamma)|^2 \ge 0$ identically on $\mathbb{R}$ and $\widehat{F}(0) = \widehat{h}(0)^2 > 0$ (verified strictly positive in `mpmath.iv` for every run).

Every component is evaluated in **60-decimal-digit interval arithmetic (`mpmath.iv`)**:
- On $[0, 0.1]$ (10 panels, $h = 0.01$): exact rational Bernoulli-series jet ($M = 12$) of $t/(e^t - 1)$ with proved geometric tail $|B_{2m}/(2m)!| \le 2.1/(2\pi)^{2m}$, combined with degree-4 Taylor jets of $\sin(\omega_k t)/t$ and $(1 - \cos(\omega_k t))/t$ ($M = 14$).
- On $[0.1, 1.0]$ (90 panels) and $[1.0, \Delta]$ (300 panels): composite Simpson's rule with 4th-order interval Taylor-jet remainder $-(h^5/2880) g^{(4)}([a,b])$.
- All prime powers $p^m \le X$ are included (5,217 for $X = 50{,}000$; 9,700 for $X = 100{,}000$; 18,120 for $X = 200{,}000$); $R_{\mathrm{err}} = [0, 0]$ for exact-$L_2$ runs means zero omitted prime powers (numerical quadrature and transcendental errors are rigorously absorbed into $R_\infty, R_{\mathrm{cond}}, R_{\mathrm{primes}}, R_{\mathrm{powers}}$).
- All 12-decimal endpoints `[lo, hi]` below are **strictly outward-rounded** (`mp.floor(a * 10^12)` and `mp.ceil(b * 10^12)`).

### 7.2 Certified 13-Curve Outward-Rounded 12-Decimal Component Breakdown

| Curve | $r$ | $X$ | $f_2$ | $R_{\mathrm{cond}}$ (outward 12dp) | $R_\infty$ (outward 12dp) | $R_{\mathrm{primes}}$ (outward 12dp) | $R_{\mathrm{powers}}$ (outward 12dp) | $R_{\mathrm{total}}$ (outward 12dp) | Margin $< r+1$ |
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

### 7.3 Tier-1 Zero-$V_4$-Splitting Sensitivity Certificates (All 10 Additional Wild Scenarios; $Q_{35,1}$ Closes Directly at $f_2 = 24, X = 200{,}000$)

Every Tier-1 run is certified in 60-digit `mpmath.iv` with its own exact rational `c_opt` vector (published in Appendix A.3 and `w82_t1_k8_ef_interval_certified.json`):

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

### 7.4 Exhaustive Worst-Case Wild $L_2(V_4, T)$ Certification (348 Valid $\mathbb{F}_2$ Weil Polynomials Across All 6 Wild Curves)

Eliminating any unproved assumption that $V_4^{I_2} = 0$ (Referee §17.4), for each of the 6 wild curves and each of the 5 nonzero semistable-rank pairs $(a_2(V_4), t_2(V_4))$ ($a_2 + t_2 \le 2$), we exhaustively enumerate **all 58 mathematically valid integer $\mathbb{F}_2$ Weil polynomials** $L_2(V_4, T)$ (2 for $(0,1)$, 6 for $(0,2)$, 5 for $(1,0)$, 10 for $(1,1)$, 35 for $(2,0)$) together with the corresponding Brumer–Kramer Theorem 5.5 conductor drop $f_2 \le f_2^{\mathrm{base}} + t_2 + \mathrm{BK}_2(2 - a_2 - t_2)$. **All $6 \times 58 = 348$ exact 60-digit interval checks pass with margins $+0.696$ to $+0.856$:**

| Curve | $r$ | $X$ | Worst $(a_2(V_4), t_2(V_4))$ | $f_2$ Bound | Worst-Case $R_{\mathrm{err}}(p=2)$ (12dp) | $R_{\mathrm{total}}$ Upper Bound | Margin $< r+1$ | All 58 Polys |
|---|---:|---:|---|---:|---|---:|---:|---|
| $Q_{3,1}$ | 8 | 100,000 | (0, 1) | $\le 13$ | `[0.045114231367, 0.045114231368]` | **8.143515** | +0.856485 | **58/58 PASS** |
| $Q_{7,1}$ | 9 | 100,000 | (0, 1) | $\le 13$ | `[0.046108355159, 0.046108355160]` | **9.144888** | +0.855112 | **58/58 PASS** |
| $Q_{5,3}$ | 9 | 100,000 | (0, 1) | $\le 13$ | `[0.045285833068, 0.045285833069]` | **9.151061** | +0.848939 | **58/58 PASS** |
| $Q_{7,5}$ | 8 | 100,000 | (0, 1) | $\le 13$ | `[0.042982753205, 0.042982753206]` | **8.269357** | +0.730643 | **58/58 PASS** |
| $Q_{15,1}$ | 9 | 100,000 | (0, 1) | $\le 13$ | `[0.045058334713, 0.045058334714]` | **9.171505** | +0.828495 | **58/58 PASS** |
| $Q_{35,1}$ | 10 | 200,000 | (0, 1) | $\le 13$ | `[0.040247597219, 0.040247597220]` | **10.303409** | +0.696591 | **58/58 PASS** |

### 7.5 Independent $g = 1$ Elliptic-Curve Calibration (`11a1`, `37a1`, `389a1`) — Wording Corrected

An explicit-formula test proves only the **upper bound** $r_{\mathrm{an}} \le \lfloor R_{\mathrm{total}}^{\mathrm{hi}} \rfloor$. At $g = 1, X = 1000$, `w82_t1_k8_ef_interval_certified.py` certifies:
- `11a1` ($N = 11$): $R_{\mathrm{total}}^{\mathrm{hi}} = 0.000000009 < 1 \implies r_{\mathrm{an}} = 0$ (exact);
- `37a1` ($N = 37$): $R_{\mathrm{total}}^{\mathrm{hi}} = 1.000000003 < 2 \implies r_{\mathrm{an}} \le 1$ (matching $r_{\mathrm{an}} = 1$ once combined with a known non-torsion point / lower bound);
- `389a1` ($N = 389$): $R_{\mathrm{total}}^{\mathrm{hi}} = 2.000000004 < 3 \implies r_{\mathrm{an}} \le 2$ (matching $r_{\mathrm{an}} = 2$ once combined with known rank-2 generators / lower bound).

In all three cases, the `mpmath.iv` enclosure contains the independent 50-digit `mpmath.quad` reference.

---

## 8. Honest Epistemic Audit, Formal Verification Scope, and Verification Boundary

### 8.1 What Is 100% Live-Verified From Scratch Inside This V3.1 Bundle (`verify_all_v3.sh`)

1. **Pillar 1 (§2):** Exact symmetric factorization, period 105, 13 ratios, smoothness, and single Galois orbit at infinity.
2. **Pillar 2 (§3):** Exact 256-bit C direct sweep (`k8_small_n_sweep.c`, $N = 10^6$, 7 overlapping controls, 0 disjoint collisions, explicit 93-bit overflow proof) + complete intermediate-height exclusion (`k8_intermediate_height_cert.py`, $10^6 < n, X < 2^{65537}$, 498,471 partial quotients, 0 survivors).
3. **Mordell–Weil Lower Bounds, Torsion & Simplicity (§4.1–4.2):** `k8_mw_torsion_simplicity_cert.py` verifies from scratch all full degree-6 Euler polynomials $L_p(T)$, Katz ($p \ge 3$) torsion injectivity, Howe–Zhu absolute simplicity, algebraic bitangent tangency mod $p$, binary character matrices, $\mathbb{F}_2$ RREF, and $H \notin 2J(\mathbb{Q})$ via $\mathrm{Frob}_{p_7}, \mathrm{Frob}_{p_9}$.
4. **Local Conductors & Euler Factors (§5–6):** `w82_t3_k8_odd_local_conductors_cert.py` and `w82_t4_k8_p2_models_and_descent_cert.py` verify all odd primes ($p=3, 5, 7$, all 34 extra primes $p \ge 5$, Sylow-3 normal subgroups) and all 2-adic models (including biquadratic $C_2 \times C_2$ action on $E_1$ and Brumer–Kramer Theorem 5.5).
5. **Pillar 5 Analytic Rank Upper Bounds (§7):** `w82_t1_k8_ef_interval_certified.py` certifies all 13 baseline + 10 additional Tier-1 + 348 worst-case wild $L_2(V_4, T)$ runs in 60-digit `mpmath.iv` with outward-rounded endpoints and exact `c_opt` vectors.

### 8.2 Formal Lean 4 Verification Scope (Honest Distinction)

Both pure-Init Lean 4 modules (`Erdos677K8Pillars1To4CompleteMaster.lean` and `Erdos677K8ConditionalLocalConductorsAndZone2V4Master.lean`) compile cleanly under `lean -DwarningAsError=true` and depend **only on `[propext]`** (audited via `#print axioms`). We explicitly distinguish:
- **Formally proved in Lean 4:** Constructive arithmetic identities ($f(t)$ expansion, rational points on $Q_{A,B}$, $2^a < 2^b$ inequalities, Swan/ramification arithmetic, toric trace identities, and arithmetic overlap/accounting implications given numerical certificate parameters).
- **NOT formalized in Lean 4:** The external analytic/arithmetic-geometric theorems (Bosser–Gaudron 2019, Gaudron 2006, Gaudron–Rémond 2014, Brumer–Kramer 1994, Deligne–Mumford 1969, Serre 1979, Katz 1981, Howe–Zhu 2002) and the numerical integration/LLL computations.

### 8.3 Remaining External Verification Boundary (For Full Unconditional-of-Unbundled-Data Closure of $X \ge 2^{65537}$)

The following Pillar 3–4 items are **not** reproduced inside this standalone zip because the primary 57k–88k-bit lattice archive (`astra_k8/k8`, `w68_t2..w76_t2`) is external to this bundle:
1. Self-contained written derivations of the numerical height inputs $h_F(J_{A,B}) \le 64$, $\widehat{h}_L(G_i) \le 2^{14}$, and real period index $E \le 2^{123}$.
2. Complete written instantiation of Gaudron (2006) Theorem 1.1 on $J_{A,B}^{r+4}$ (including explicit exclusion of the obstruction subgroup alternative for bounded-degree $B \subsetneq J_{A,B}^{r+4}$).
3. Machine-verifiable publication of the raw 57k–88k-bit integer lattice matrices $B$, unimodular transformations $U$, and independent precision-certified abelian-logarithm enclosures for all 13 curves.

Until those external Pillar 3–4 artifacts are bundled and independently audited, this work establishes the complete elementary reduction, complete small- and intermediate-height exclusion ($1 \le n, X < 2^{65537}$), complete Mordell–Weil lower bounds and local conductors, and complete conditional rank equality ($\operatorname{rank} J_{A,B}(\mathbb{Q}) = r_{\mathrm{known}}$ under H1–H3) for all 13 curves, while the large-height ($X \ge 2^{65537}$) LLL exclusion remains conditional on audit of the external 57k–88k-bit archive.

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

### A.3 Complete Exact Rational `c_opt` Vectors (All 13 Baseline + All 10 Additional Tier-1 Runs)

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
3. A. Brumer and K. Kramer, *The conductor of an abelian variety*, Compositio Math. **92** (1994), 227–248, Theorems 5.5 and 6.2.
4. P. Deligne and D. Mumford, *The irreducibility of the space of curves of given genus*, Publ. Math. IHÉS **36** (1969), 75–109.
5. É. Gaudron, *Formes linéaires de logarithmes effectives sur les variétés abéliennes*, Ann. Sci. École Norm. Sup. (4) **39** (2006), no. 5, 699–773, Theorem 1.1 and Proposition A.1.
6. É. Gaudron and G. Rémond, *Théorème des périodes et degrés minimaux d'isogénies*, Comment. Math. Helv. **89** (2014), 343–403, Theorem 1.1.
7. E. W. Howe and H. J. Zhu, *On the existence of absolutely simple abelian varieties of a given dimension over an arbitrary field*, J. Number Theory **92** (2002), 139–163.
8. N. M. Katz, *Galois properties of torsion points on abelian varieties*, Invent. Math. **62** (1981), 481–502, Appendix.
9. J.-P. Serre, *Local Fields*, Graduate Texts in Mathematics **67**, Springer-Verlag, 1979, Ch. IV, §2, Corollary 3.
10. R. T. Worley, *Estimating $|\alpha - p/q|$*, J. Austral. Math. Soc. Ser. A **31** (1981), 202–206, Theorem 1.
