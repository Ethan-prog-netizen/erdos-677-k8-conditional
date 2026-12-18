#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1

FULL_P4=0
FULL_P3=0
for arg in "$@"; do
  case "$arg" in
    --full-pillar4) FULL_P4=1 ;;
    --full-pillar3) FULL_P3=1 ;;
    --full-all) FULL_P3=1; FULL_P4=1 ;;
    *) echo "Unknown flag: $arg (supported: --full-pillar3, --full-pillar4, --full-all)"; exit 1 ;;
  esac
done

echo "========================================================================"
echo "Erdos Problem #677 (k = 8) — Version 4.0 Full Conditional Proof Audit"
echo "========================================================================"

echo ""
echo "[1/9] Pillar 2a: Compiling & running exact 256-bit C small-n sweep (N = 1,000,000)..."
gcc -O3 -Wall -Wextra -Werror k8_small_n_sweep.c -lm -o /tmp/k8_small_n_sweep_v4_$$
/tmp/k8_small_n_sweep_v4_$$ 1000000
rm -f /tmp/k8_small_n_sweep_v4_$$

echo ""
echo "[2/9] Pillar 2b: Intermediate-Height Exclusion (10^6 < n, X < 2^65537 + Step 1 remainder + planted controls)..."
python3 k8_intermediate_height_cert.py

echo ""
echo "[3/9] Pillar 3a: From-Scratch Torsion, Full L_p(T), Howe-Zhu Simplicity, Bitangents & Frobenius Audit..."
python3 k8_mw_torsion_simplicity_cert.py

echo ""
if [ "$FULL_P3" -eq 1 ]; then
  echo "[4/9] Pillar 3b (FULL REGEN): End=Z, K-torsion, 55d periods, two-pencil canonical heights, mpmath.iv nbhd, 100d Gaudron..."
  python3 k8_pillar3_complete_cert.py --recompute-all
else
  echo "[4/9] Pillar 3b: End=Z, K-torsion, 55d period check, mpmath.iv v in [0,1e-6] nbhd, mod-W, & 100d mpmath.iv Bosser-Gaudron + Gaudron..."
  python3 k8_pillar3_complete_cert.py
fi

echo ""
if [ "$FULL_P4" -eq 1 ]; then
  echo "[5/9] Pillar 4 (FULL REGEN 42k-84.6k bits): FLINT 3.0 Grönwall ODE + fmpz_lll + 1024-bit arb_mat + PARI 100d cross-check..."
  python3 k8_pillar4_verify.py --full-regen
else
  echo "[5/9] Pillar 4: FLINT 3.0 selftest + live S=1024 100d replay + full-precision cert audit + PARI 100d intnum cross-check..."
  python3 k8_pillar4_verify.py
fi

echo ""
echo "[6/9] Local Conductors (Odd Primes): p=3 Sylow-3/Herbrand, p=5|AB semistable, p=7|AB, all 34 extra primes..."
python3 w82_t3_k8_odd_local_conductors_cert.py

echo ""
echo "[7/9] Local Conductors (p = 2): Weighted-projective semistable models, biquadratic C_2 x C_2 descent, Brumer-Kramer Thm 5.5..."
python3 w82_t4_k8_p2_models_and_descent_cert.py

echo ""
echo "[8/9] Pillar 5: 60-Digit Interval-Arithmetic Bober K=10 Explicit Formula (13 Baseline + 10 Tier-1 + 348 Wild Weil Polys)..."
python3 w82_t1_k8_ef_interval_certified.py

echo ""
echo "[9/9] Pure-Init Lean 4.14.0 Arithmetic & Certificate-Bookkeeping Module (-DwarningAsError=true)..."
lean -DwarningAsError=true Erdos677K8V4CompleteMaster.lean

echo ""
echo "[Check] Verifying byte-for-byte SHA256SUMS match after full audit..."
sha256sum -c --strict SHA256SUMS

echo ""
echo "========================================================================"
echo "ALL 9 STANDALONE VERIFICATION SUITES + BYTE-FOR-BYTE SHA256SUMS PASSED!"
echo "========================================================================"
