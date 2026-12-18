# Erdős Problem #677 ($k = 8$) — Version 3.1 (Round-3 + Hostile Self-Audit Remediation Bundle)

- **Author:** Ethan Cheung Wang (`Ethan-prog-netizen`)
- **Date:** 2026-12-18 (Version 3.1 / Round-3 + EPAD-Criteria Hardened Release)
- **Archive:** `k8_conditional_v3_0_complete_bundle.zip`
- **Manuscript:** `K8_Conditional_Proof_V3_0_Round3.md`

## One-Command Standalone Verification (All 7 Live Suites + Byte-for-Byte Checksum Replay)

Every standalone verifier in this bundle runs with **zero hardcoded paths** and **zero external unbundled dependencies** (requires `python3` with `mpmath`, `sympy`, `numpy`, plus `gcc`, `gp` (PARI/GP), and `lean` 4). All JSON certificates are **100% deterministic (zero wall-clock timestamps)**, so `sha256sum -c --strict SHA256SUMS` passes **both before and after** running `verify_all_v3.sh`:

```bash
unzip k8_conditional_v3_0_complete_bundle.zip -d k8_cond_v3_1
cd k8_cond_v3_1
sha256sum -c --strict SHA256SUMS
bash verify_all_v3.sh
sha256sum -c --strict SHA256SUMS
```

## What Is 100% Live-Verified From Scratch Inside This Bundle

1. **Exact 256-bit C Direct Sweep (`k8_small_n_sweep.c`):** Compiles cleanly with `-O3 -Wall -Wextra -Werror`; verifies $1 \le n \le 10^6$ ($M_{\max} = 2{,}902{,}751$), finding all 7 overlapping pairs `(2,1), (4,3), (6,5), (7,5), (7,6), (12,11), (20,19)` and **0 disjoint collisions**, with explicit 93-bit intermediate-width overflow proof valid up to $N = 10^8$.
2. **Complete Intermediate-Height Exclusion (`k8_intermediate_height_cert.py`):** Excludes ALL integer solutions with $10^6 < n$ and $X = 2n+9 < 2^{65537}$ across all 13 ratios in $\mathcal{S}_8$ (498,471 partial quotients computed at 41,000 decimal digits in PARI/GP to $\log_2 q_K \ge 65560$, Worley loop guarded by $q_{k-1} > 2^{65539}$, Legendre for odd $g \ge 7$, Worley 1981 for $g \in \{1, 3, 5\}$, 7 overlapping positive controls, exact parity & mod $2^{61}-1$ filter, 0 survivors). Together with `k8_small_n_sweep.c`, tiles $1 \le n, X < 2^{65537}$ with **zero gap**.
3. **From-Scratch Torsion, Full Degree-6 $L_p(T)$, Howe–Zhu Simplicity, Bitangents & Frobenius (`k8_mw_torsion_simplicity_cert.py`):** Recomputes exact $\mathbb{F}_p, \mathbb{F}_{p^2}, \mathbb{F}_{p^3}$ point counts, full degree-6 Euler polynomials $L_p(T)$, ordinarity ($p \nmid a_3$), complete necessary-and-sufficient cyclotomic resultant check $\gcd(\operatorname{Res}_u(P(u), P(xu))/(x-1)^6, \Phi_r(x)) = 1$ for **all $2 \le r \le 120$** (Howe–Zhu geometric simplicity), Katz ($p \ge 3$) torsion injectivity, algebraic bitangent tangency mod $p$, binary character matrices, $\mathbb{F}_2$ RREF (rank $r-1$, kernel $\langle H \rangle$), and PARI/GP Frobenius cycle types at $p_7$ (`7^4`), $p_9$ (`1+9^3`, $\Phi_9(x) = x^6+x^3+1 \implies 0$ fixed even thetas $\implies H \notin 2J(\mathbb{Q})$), and $p_{\mathrm{tr}}$ (odd power $= (1^{16}, 2^6)$).
4. **Odd-Prime Local Conductors (`w82_t3_k8_odd_local_conductors_cert.py`):** Exact reducible fibers (including $(Q_{5,3}, 7)$ via $y = 4x$ and $(Q_{21,1}, 5)$ thicknesses $(3,1,1)$), reconciled extra-prime counts (`26` valuation-1 primes $p > 7$, `3` single-node $p = 5$ pairs with $\mathbb{F}_5, \mathbb{F}_{25}$ counts, `5` reducible fibers), corrected $p = 5 \mid AB$ 2-component semistable model ($f(2) = -175, f'(2) = -200$), and complete 8-row normal-subgroup audit of $S \cong C_3^3 \rtimes C_3$ proving $\delta_3 = 6 u_{\max}$ unconditionally.
5. **2-Adic Local Models & Biquadratic $C_2 \times C_2$ Galois Descent (`w82_t4_k8_p2_models_and_descent_cert.py`):** Semistable $\mathbb{P}(1,1,2,1)_{\mathbb{Z}_2}$ models for all 7 curves with $A/B \equiv 1, 5 \pmod 8$, corrected biquadratic inertia $I_2 \cong C_2 \times C_2$ action of all three involutions ($\tau, \sigma, \sigma\tau$) on the ordinary $j = 1$ elliptic component $E_1 : Y^2 + (x+1)Y = x^3 + x^2$ for **all six wild curves** ($Q_{15,1}, Q_{5,3}, Q_{7,1}$ over $\mathbb{Q}_2(\alpha)$; $Q_{3,1}, Q_{7,5}, Q_{35,1}$ over $\mathbb{Q}_4(\alpha)$ with $\mathbb{Q}_4 = \mathbb{Q}_2(\sqrt{5})$ unramified), proving $f_2(V(E_1)) = 4$ (exact) and $V(E_1)^{I_2} = 0$, and Brumer–Kramer (1994) Theorem 5.5 ($\lambda_2(2) = 2, \lambda_2(4) = 8$, $2g'+pd+(p-1)\lambda_p(d) = 20$).
6. **60-Digit Interval-Arithmetic Bober $K=10$ Explicit Formula (`w82_t1_k8_ef_interval_certified.py`):** Certifies all 13 baseline runs (including $Q_{35,1}$ directly at $X = 200{,}000, f_2 = 24, L_2 = 1$ with zero $t_2 = 1$ assumption), all 10 additional Tier-1 runs (including $Q_{7,5}$ at $X = 100{,}000, f_2 = 24$), and all **58 mathematically valid integer $\mathbb{F}_2$ Weil polynomials** $\times$ 6 wild curves = **348 exact 60-digit interval checks** (eliminating any $V_4^{I_2} = 0$ assumption) with guaranteed 12-decimal outward-rounded endpoints and exact rational `c_opt` vectors, plus $g=1$ elliptic-curve calibration (`11a1`, `37a1`, `389a1`).
7. **Pure-Init Lean 4 Certificate Modules:** `Erdos677K8Pillars1To4CompleteMaster.lean` and `Erdos677K8ConditionalLocalConductorsAndZone2V4Master.lean` both compile cleanly under `lean -DwarningAsError=true` with axiom dependency `[propext]` only (verifying arithmetic certificate consequences; see Section 8 of the manuscript for exact formal-verification scope).

## Honest Verification Boundary (External / Unbundled Components)

The archived scripts `w82_t2_k8_pillars1to4_audit.py` and `w77_t4_k8_pillars1to4_replay.py` (retained for provenance) reference the external 57k–88k-bit abelian-logarithm and LLL lattice archive (`astra_k8/k8` and `w68_t2..w76_t2`), which is **not** included in this standalone zip. Accordingly, independent verification of the large-height ($X \ge 2^{65537}$) LLL short-vector certificates, the numerical height inputs ($h_F(J) \le 64$, $\widehat{h}_L(G_i) \le 2^{14}$, $E \le 2^{123}$), and the full Gaudron (2006) Theorem 1.1 instantiation remains outside this bundle's self-contained verification boundary.
