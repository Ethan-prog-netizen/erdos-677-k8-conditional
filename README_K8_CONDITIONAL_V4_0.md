# Erdős Problem #677 at $k = 8$: Full Conditional Proof & Machine-Verified Standalone Release (v4.1)

**Author:** Ethan Cheung Wang (`Ethan-prog-netizen`)  
**Version:** 4.1 (Full Self-Contained Conditional Proof — All 5 Pillars Certified From Scratch Inside One Archive)  
**Date:** December 18, 2026  

---

## v4.1 changes (text only: no certificate, JSON or number changed; only the manuscript, the READMEs and one explanatory comment in `k8_pillar3_complete_cert.py`)

1. Theorem 4.7(2): the one-line "Cramer's rule" bound on the Mordell–Weil coefficients $|b_i|$ is replaced by the full dual-basis argument ($\|G_i^\ast\| \le \prod_{j\ne i}\|G_j\|/(I_{\mathrm{sat}}\operatorname{covol}(G_{\mathrm{sat}}))$ plus the Minkowski covolume bound from item 1). It gives exactly the bound $|b_i| \le I_{\mathrm{sat}}^{\mathrm{ub}}\sqrt{3\log V + C_h}$ already used by `k8_pillar3_complete_cert.py`, and needs no eigenvalue bound for the height-pairing matrix.
2. Theorem 4.7(1): Bosser–Gaudron (2019) Prop. 4.4 is now quoted verbatim for $g \ge 2$, $\widehat{h}_L(p)^{-1} \le (736g)^{8g^2} D^{4g+3} h^0(A,L)^2 \max\{1,\log D,h_F(A)\}^{4g+2}$, with the specialisation $g=3$, $D=1$, $L=\mathcal{O}(2\Theta)$ and the Faltings-normalisation check spelled out.
3. Wording: removed promotional phrasing ("100%", exclamation marks, "ALL 13/13") from the manuscript; no mathematical content changed.

## Theorem & Epistemic Scope

**Main Conditional Theorem (Theorem 1).** *Assume the Generalized Riemann Hypothesis (H1), Hasse–Weil Automorphy & Analytic Continuation with vertical-strip finite-order growth (H2), and the Weak Birch–Swinnerton-Dyer Conjecture (H3) for the thirteen smooth genus-3 plane quartic Jacobians $J_{A,B} = \operatorname{Jac}(Q_{A,B})$ ($(A, B) \in \mathcal{S}_8$). Then Erdős Problem #677 holds for $k = 8$: there are NO disjoint intervals of eight consecutive integers ($m \ge n + 8 \ge 9$) with equal least common multiples,*
$$\operatorname{lcm}(n+1, \dots, n+8) \ne \operatorname{lcm}(m+1, \dots, m+8).$$
*The only positive integer pairs $(m, n)$ with $m > n \ge 1$ and $L_8(m) = L_8(n)$ are the seven overlapping pairs* `(2,1), (4,3), (6,5), (7,5), (7,6), (12,11), (20,19)`.

### Strict Separation of Unconditional vs. Conditional Results
- **100% Unconditional & Live-Verified From Scratch Inside This Archive:**
  - **Pillar 1 (§2):** Exact symmetric quartic factorization $P_8(n) = f(x)$, period 105, 13 ratios $\mathcal{S}_8$, smoothness, genus 3, and single Galois orbit at infinity.
  - **Pillar 2 (§3):** Complete overlapping classification ($n \le 162$), exact 256-bit C direct sweep ($1 \le n \le 10^6$, 0 disjoint collisions, 7 overlapping positive controls), and complete intermediate-height exclusion ($10^6 < n, X = 2n + 9 < 2^{65537}$, explicit Step 1 error bound $|\varepsilon| \le 40/X^2 \le 10^{-11}$, Legendre + Worley near-convergent exhaustion across 498,471 partial quotients, and end-to-end planted-solution search controls recovering all 7 overlapping pairs plus ~55k–65k-bit convergent and Worley solutions).
  - **Pillar 3 (§4.1–4.5):** Exact torsion $J_{A,B}(\mathbb{Q})_{\mathrm{tors}} = 0$ (Katz $p \ge 3$), full degree-6 $L_p(T)$ & Howe–Zhu absolute simplicity, $\operatorname{End}_{\overline{\mathbb{Q}}}(J_{A,B}) = \mathbb{Z}$ & $J_{A,B}(K)_{\mathrm{tors}} = 0$ (closing Fatal Gap B: exclusion of exceptional subgroups of $J^{r+4}$ and $\mathbb{Z}$-independence of $G_1, \dots, G_r, G_\infty$), algebraic bitangent verification, $\mathbb{F}_2$ RREF, $H \notin 2J(\mathbb{Q})$, 55-digit dual-projection period matrices, Arakelov stable Faltings heights, two-pencil Faltings–Hriljac canonical heights ($< 10^{-18}$ invariance), `mpmath.iv` uniform neighborhood bounds on $v = 1/x \in [0, 10^{-6}]$ (proving both $\widehat{h}_{2\Theta}([P-P_0]) \le 3\log V + C_h$ and $\|\delta\|_\infty \le 0.25/V$), exact $E = 2$ real-conjugate identity, canonical mod-$W$ reduction, and 100-digit `mpmath.iv` Bosser–Gaudron (2019) Prop. 4.4 + Gaudron (2006) Prop. A.1 instantiation yielding $I_{\mathrm{sat}}, e_T, e_N$ on all 13 curves.
  - **Pillar 4 (§4.6):** Full-precision (42,000–84,600-bit) Grönwall-certified FLINT 3.0 ODE abelian-logarithm integration (`k8_pillar4_engine.c`), exact `fmpz_lll` + unimodular `U*B == R` + 1024-bit `arb_mat` Inv-Frob/Cholesky short-vector bounds (all 13 curves: headroom `+222.8` to `+266.3` bits, implied $V_0 \le 2^{70834} \ll 2^{131071}$, overlap `> +60,237` bits, planted-solution negative tests rejected), plus independent 100-digit PARI/GP `intnum` cross-check (`verify_pillar4_pari_100d.gp`, agreement `<= 1.13e-100` across all 13 curves).
  - **Local Conductors (§5–6):** Complete odd-prime conductors ($p = 3$ Sylow-3/Herbrand, $p = 5 \mid AB$ semistable model, $p = 7 \mid AB$, all 34 extra bad primes $p \ge 5$) and 2-adic conductors (weighted-projective semistable models for $A/B \equiv 1, 5 \pmod 8$; exact biquadratic $C_2 \times C_2$ inertia descent on $E_1$ + Brumer–Kramer Theorem 5.5 for all 6 wild curves).
- **Conditional on (H1) GRH, (H2) Hasse–Weil Automorphy, and (H3) Weak BSD:**
  - **Pillar 5 (§7):** 60-digit interval-arithmetic Bober $K = 10$ explicit-formula rank upper bounds $r_{\mathrm{an}}(J_{A,B}) < r_{\mathrm{known}} + 1$ across all 13 baseline runs, all 10 additional Tier-1 zero-$V_4$-splitting runs, and all 348 worst-case wild $L_2(V_4, T)$ Weil-polynomial runs (eliminating any assumption that $V_4^{I_2} = 0$, with no parity conjecture assumed). Together with §4.2 ($\operatorname{rank} J_{A,B}(\mathbb{Q}) \ge r_{\mathrm{known}}$), (H3) yields $G_{\mathrm{sat}} = J_{A,B}(\mathbb{Q})$, completing Theorem 1.

---

## Quick Reproduction

### Prerequisites
- `gcc` (with OpenMP, FLINT 3.0 `-lflint`, GMP `-lgmp`, `-lm`)
- `python3` (with `mpmath`, `sympy`, `numpy`)
- `gp` (PARI/GP $\ge$ 2.15)
- `lean` (Lean 4.14.0, pure `Init`, zero Mathlib dependencies)

### Run the Complete Standalone Audit
```bash
./verify_all_v4.sh
```
Default mode (~11–12 minutes on 2 cores; Step `[8/9]` 60-digit interval-arithmetic explicit formula accounts for ~7 minutes) runs all 9 verification suites from scratch, including:
- Exact 256-bit C sweep ($N = 10^6$),
- Full 41,000-digit PARI/GP CF + Worley search ($X < 2^{65537}$) with Step 1 remainder & planted controls,
- Full from-scratch torsion, $L_p(T)$, Howe–Zhu, bitangent, RREF, and Frobenius audit,
- Live `End = Z` & `J(K)_tors = 0` PARI/GP audit, 55-digit period check, `mpmath.iv` neighborhood check, and 100-digit `mpmath.iv` Bosser–Gaudron + Gaudron Prop. A.1 certification,
- Live FLINT 3.0 `k8_pillar4_engine` compilation, `--selftest 1024`, live `S=1024` 100-digit replay across all 13 curves, complete audit of all 13 full-precision (42k–84.6k-bit) `pillar4_certs/` JSONs, and independent 100-digit PARI/GP `intnum` cross-check (`< 1e-95`),
- Complete odd-prime & 2-adic local conductor suites,
- Complete 60-digit `mpmath.iv` Bober $K = 10$ explicit-formula suite (all 13 baseline + 10 Tier-1 + 348 wild Weil polynomials),
- Pure-Init Lean 4 compilation (`lean -DwarningAsError=true Erdos677K8V4CompleteMaster.lean`),
- Strict `sha256sum -c --strict SHA256SUMS` verification.

Optional full from-scratch regeneration flags:
- `./verify_all_v4.sh --full-pillar3` — also recomputes all 13 two-pencil canonical heights from scratch (~15 min).
- `./verify_all_v4.sh --full-pillar4` — also regenerates all 13 full-precision (42,000–84,600-bit) Pillar 4 FLINT ODE + LLL certificates from scratch (~2.5–3 hours on 2 cores).
- `./verify_all_v4.sh --full-all` — regenerates everything from scratch.

---

## Repository Manifest

| File / Directory | Role |
|---|---|
| `K8_Conditional_Proof_V4_0.md` | Complete self-contained manuscript (Pillars 1–5, all written proofs, tables, honest Lean scope) |
| `verify_all_v4.sh` | Master zero-trust reproduction & audit script |
| `SHA256SUMS` | Strict deterministic checksum manifest (verified before and after `./verify_all_v4.sh`) |
| `k8_small_n_sweep.c` | Exact 256-bit C direct sweep ($N = 10^6$, 93-bit overflow proof) |
| `k8_intermediate_height_cert.py` / `.json` | Pillar 2b intermediate-height exclusion ($10^6 < n, X < 2^{65537}$) + Step 1 remainder + planted controls |
| `k8_mw_witness_inputs.json` | Clean witness inputs (generators, bitangent pairs, torsion/simplicity/Frobenius primes) |
| `k8_mw_torsion_simplicity_cert.py` / `.json` | Pillar 3a from-scratch torsion, full $L_p(T)$, Howe–Zhu, bitangents, RREF, Frobenius audit |
| `k8_endz_and_ktors_pari.gp` | Live PARI/GP certification of $\operatorname{End}_{\overline{\mathbb{Q}}}(J_{A,B}) = \mathbb{Z}$ and $J_{A,B}(K)_{\mathrm{tors}} = 0$ |
| `k8_periods_dual_proj.py` / `k8_all13_periods_55d.json` | 55-digit dual $x/y$-projection symplectic period matrices |
| `k8_canon_height_conic_pencil.py` | 4-basepoint conic-pencil + Riemann theta canonical height engine |
| `k8_pillar3_complete_cert.py` / `.json` | Pillar 3b complete certifier (End=$\mathbb{Z}$, $K$-torsion, heights, `mpmath.iv` neighborhood, 100d Gaudron) |
| `k8_pillar4_plan.py` & `plans/k8_plan_Q_*.txt` | Exact Gaussian-rational contour plans for all 13 curves |
| `k8_pillar4_engine.c` | Grönwall-certified FLINT 3.0 ODE + exact `fmpz_lll` + 1024-bit `arb_mat` C engine |
| `pillar4_certs/k8_p4_cert_Q_*.json` | Full-precision (42,000–84,600-bit) Pillar 4 certificates for all 13 curves |
| `verify_pillar4_pari_100d.gp` | Independent 100-digit PARI/GP `intnum` cross-check of all 13 Pillar 4 certificates |
| `k8_pillar4_verify.py` / `k8_pillar4_all13_summary.json` | Pillar 4 master verifier and deterministic 13-curve summary |
| `w82_t3_k8_odd_local_conductors_cert.py` / `.json` | Odd-prime local conductors ($p = 3, 5, 7$, all 34 extra primes) |
| `w82_t4_k8_p2_models_and_descent_cert.py` / `.json` | 2-adic semistable models, biquadratic $C_2 \times C_2$ descent, Brumer–Kramer Thm 5.5 |
| `w82_t1_k8_ef_interval_certified.py` / `.json` | 60-digit `mpmath.iv` Bober $K = 10$ explicit formula (13 baseline + 10 Tier-1 + 348 wild Weil polys) |
| `Erdos677K8V4CompleteMaster.lean` | Pure-Init Lean 4.14.0 formal arithmetic & certificate-bookkeeping module (standard axioms only, zero `sorry`) |
