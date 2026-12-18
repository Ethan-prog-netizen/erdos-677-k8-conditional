#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1

echo "========================================================================"
echo "Erdos Problem #677 (k = 8) — Version 3.1 (EPAD-Hardened) Master Audit"
echo "========================================================================"

echo ""
echo "[1/7] Compiling and running exact 256-bit C small-n sweep (N = 1,000,000)..."
gcc -O3 -Wall -Wextra -Werror k8_small_n_sweep.c -lm -o /tmp/k8_small_n_sweep_v3
/tmp/k8_small_n_sweep_v3 1000000
rm -f /tmp/k8_small_n_sweep_v3

echo ""
echo "[2/7] Running Intermediate-Height Exclusion (10^6 < n, X < 2^65537, all 13 ratios)..."
python3 k8_intermediate_height_cert.py

echo ""
echo "[3/7] Running From-Scratch Torsion, Full L_p(T), Howe-Zhu Simplicity, Bitangents & Frobenius Audit..."
python3 k8_mw_torsion_simplicity_cert.py

echo ""
echo "[4/7] Running Odd-Prime Local Conductors, p=5|AB Semistable Model & Wild p=3 Sylow-3 Audit..."
python3 w82_t3_k8_odd_local_conductors_cert.py

echo ""
echo "[5/7] Running 2-Adic Local Models, Biquadratic C_2 x C_2 Galois Descent & Brumer-Kramer Thm 5.5 Audit..."
python3 w82_t4_k8_p2_models_and_descent_cert.py

echo ""
echo "[6/7] Running 60-Digit Interval-Arithmetic Bober K=10 Explicit-Formula Audit (Baseline + Tier-1 + 348 Wild Weil Polys)..."
python3 w82_t1_k8_ef_interval_certified.py

echo ""
echo "[7/7] Compiling both pure-Init Lean 4 certificate modules under -DwarningAsError=true..."
lean -DwarningAsError=true Erdos677K8Pillars1To4CompleteMaster.lean
lean -DwarningAsError=true Erdos677K8ConditionalLocalConductorsAndZone2V4Master.lean

echo ""
echo "[Check] Verifying byte-for-byte SHA256SUMS match after full regeneration..."
sha256sum -c --strict SHA256SUMS

echo ""
echo "========================================================================"
echo "ALL 7 STANDALONE VERIFICATION SUITES + BYTE-FOR-BYTE SHA256SUMS PASSED!"
echo "========================================================================"
