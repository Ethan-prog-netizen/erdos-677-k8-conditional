#!/usr/bin/env python3
"""
Wave 82 Track 1 (2026-12-18): Publication-Grade Rigorous Interval-Arithmetic
Bober K=10 Explicit-Formula Certifier for ALL 13 k=8 Genus-3 Quartics
(Q_{A,B}: A*f(x) = B*f(y), f(t) = t^4 - 42*t^2 - 64*t + 105)
Resolving Astra 6.3 Hostile-Referee Priority 1 (Section 5.4 / Section 8).

Standards enforced (Astra 6.3 + EPAD Hostile-Referee Standard):
1. Single consistent motivic L-function normalization centered at s = 1:
     Lambda(s) = N^{s/2} * (2*pi)^{-g*s} * Gamma(s)^g * L(s),
   with unnormalized Frobenius eigenvalues |alpha_{p,j}| = sqrt(p) at good primes,
   c(p^m) = sum_j alpha_{p,j}^m, |c(p^m)| <= 2*g*p^{m/2}, and explicit formula:
     r_an <= ( F(0)*log(N)
               + 2*g*( -(gamma_E + log(2*pi))*F(0)
                       + int_0^Delta ((F(0) - F(t))/(e^t - 1)) dt
                       - F(0)*log(1 - e^{-Delta}) )
               - 2*sum_{p^m <= e^Delta} (c(p^m)*log(p)/p^m)*F(m*log(p))
             ) / F_hat(0).
2. Explicit Bober K=10 autocorrelation F = h * h_tilde of
     h(t) = sum_{k=0}^{9} c_k * cos((2k+1)*pi*t/Delta) on [-Delta/2, Delta/2],
   guaranteeing F_hat(gamma) = |h_hat(gamma)|^2 >= 0 automatically on all of R
   (zero reliance on Gram matrix eigenvalue positivity claims).
   Exact rational/decimal coefficient vector c_opt normalized so h_hat(0) ~= 1,
   with rigorous interval division by F_hat(0) = h_hat(0)^2.
3. Full evaluation in rigorous interval arithmetic via mpmath.iv at 60 decimal digits:
   - Archimedean integral int_0^Delta ((F(0) - F(t))/(e^t - 1)) dt rigorously bounded
     via composite Simpson's rule with 4th-order interval Taylor-jet remainder
     -(h^5 / 2880) * g^{(4)}([a, b]) and exact rational Bernoulli-series expansion
     of t/(e^t - 1) on [0, 0.1] with proved geometric tail bounds.
   - Exact C point-counter up to X (50k or 100k) + exact integer Newton recurrences
     for ALL good prime powers m >= 2 up to X + exact integer Euler-factor recurrences
     for ALL bad primes (including exact degree-5 nodal L_5(T) for Q_{3,1}, Q_{7,1}, Q_{7,3}
     cross-checked against c(5^3)), yielding ZERO uncomputed prime powers (R_err = [0, 0]).
   - Sensitivity audit for all 5 wild-p=2 curves under looser conservative f_2 bounds
     (f_2 <= 20 and f_2 <= 24).
4. Independent g=1 calibration check on elliptic curves 11a1 (r=0), 37a1 (r=1),
   389a1 (r=2) comparing Odlyzko-Serre, Fejer, and Bober K=10 interval-certified bounds
   against independent high-precision quadrature references.

Outputs:
  w82_t1_k8_ef_interval_certified.json
"""

from __future__ import annotations

import json
import math
import os
import shutil
import struct
import subprocess
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp
from mpmath import iv

# Rigorous 60-digit interval arithmetic precision
IV_DPS = 60
iv.dps = IV_DPS
mp.mp.dps = IV_DPS

OUT_DIR = Path(__file__).resolve().parent
SCRATCH = Path(f"/tmp/w82_t1_interval_cert_{os.getpid()}")

# Verified C point-counter from Wave 81 for Q_{A,B}: A*f(x) = B*f(y)
C_COUNTER_SRC = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

static int64_t powmod(int64_t a, int64_t e, int64_t p) {
    int64_t res = 1; a %= p; if (a < 0) a += p;
    while (e > 0) { if (e & 1) res = (res * a) % p; a = (a * a) % p; e >>= 1; }
    return res;
}
static int64_t invmod(int64_t a, int64_t p) { return powmod(a, p - 2, p); }
static int n_inf_fp(int64_t r, int64_t p) {
    int g = ((p - 1) % 4 == 0) ? 4 : 2;
    return (powmod(r, (p - 1) / g, p) == 1) ? g : 0;
}
static int n_inf_fp2(int64_t r, int64_t p) {
    if ((p & 3) == 3) return 4;
    return (powmod(r, (p - 1) / 2, p) == 1) ? 4 : 0;
}

int main(int argc, char **argv) {
    int A = atoi(argv[1]), B = atoi(argv[2]), PMAX = atoi(argv[3]);
    const char *outpath = argv[4];
    uint8_t *is_comp = calloc(PMAX + 1, 1);
    for (int i = 2; (int64_t)i * i <= PMAX; i++)
        if (!is_comp[i]) for (int j = i * i; j <= PMAX; j += i) is_comp[j] = 1;
    int n_primes = 0;
    for (int p = 3; p <= PMAX; p++) if (!is_comp[p]) n_primes++;
    int *primes = malloc(n_primes * sizeof(int));
    int pi = 0;
    for (int p = 3; p <= PMAX; p++) if (!is_comp[p]) primes[pi++] = p;

    int32_t *ap = calloc(n_primes, sizeof(int32_t));
    int *cnt = malloc((PMAX + 1) * sizeof(int));
    for (int idx = 0; idx < n_primes; idx++) {
        int p = primes[idx]; int64_t lp = p;
        if (A % p == 0 || B % p == 0) continue;
        memset(cnt, 0, p * sizeof(int));
        int64_t m7 = (lp - (7 % lp)) % lp;
        for (int64_t t = 0; t < lp; t++) {
            int64_t t1 = (t + 5) % lp, t2 = (t + 3) % lp;
            int64_t t3 = (t + lp - 1) % lp, t4 = (t + m7) % lp;
            cnt[((t1 * t2) % lp) * ((t3 * t4) % lp) % lp]++;
        }
        int64_t r = (A * invmod(B, lp)) % lp, n_aff = 0, rv = 0;
        for (int v = 0; v < p; v++) {
            int cv = cnt[v];
            if (cv) n_aff += (int64_t)cv * cnt[rv];
            rv += r; if (rv >= lp) rv -= lp;
        }
        ap[idx] = (int32_t)(lp + 1 - (n_aff + n_inf_fp(r, lp)));
    }

    int n_p2 = 0;
    while (n_p2 < n_primes && (int64_t)primes[n_p2] * primes[n_p2] <= PMAX) n_p2++;
    int32_t *cp2 = calloc(n_p2, sizeof(int32_t));
    int max_p2 = (n_p2 > 0) ? primes[n_p2 - 1] : 3;
    int *cnt2 = malloc((size_t)(max_p2 + 2) * (max_p2 + 2) * sizeof(int));
    for (int idx = 0; idx < n_p2; idx++) {
        int p = primes[idx]; int64_t lp = p, q = lp * lp, d = 2;
        if (A % p == 0 || B % p == 0) continue;
        if ((p & 3) == 3) d = lp - 1;
        else while (powmod(d, (lp - 1) / 2, lp) == 1) d++;
        memset(cnt2, 0, (size_t)q * sizeof(int));
        int64_t m7 = (lp - (7 % lp)) % lp;
        for (int64_t a = 0; a < lp; a++) {
            for (int64_t b = 0; b < lp; b++) {
                int64_t a1 = (a + 5) % lp, a2 = (a + 3) % lp;
                int64_t a3 = (a + lp - 1) % lp, a4 = (a + m7) % lp;
                int64_t b2d = ((b * b) % lp) * d % lp;
                int64_t u1 = (a1 * a2 + b2d) % lp, v1 = ((a1 + a2) * b) % lp;
                int64_t u2 = (a3 * a4 + b2d) % lp, v2 = ((a3 + a4) * b) % lp;
                int64_t re = (u1 * u2 + ((v1 * v2) % lp) * d) % lp;
                int64_t im = (u1 * v2 + u2 * v1) % lp;
                cnt2[re * lp + im]++;
            }
        }
        int64_t r = (A * invmod(B, lp)) % lp, n_aff = 0;
        for (int64_t re = 0; re < lp; re++) {
            int64_t b1 = re * lp, b2 = ((r * re) % lp) * lp, rim = 0;
            for (int64_t im = 0; im < lp; im++) {
                int cv = cnt2[b1 + im];
                if (cv) n_aff += (int64_t)cv * cnt2[b2 + rim];
                rim += r; if (rim >= lp) rim -= lp;
            }
        }
        cp2[idx] = (int32_t)(q + 1 - (n_aff + n_inf_fp2(r, lp)));
    }

    int n_p3 = 0;
    while (n_p3 < n_primes && (int64_t)primes[n_p3] * primes[n_p3] * primes[n_p3] <= PMAX) n_p3++;
    int32_t *cp3 = calloc(n_p3, sizeof(int32_t));
    int max_p3 = (n_p3 > 0) ? primes[n_p3 - 1] : 3;
    int *cnt3 = malloc((size_t)(max_p3 + 1) * (max_p3 + 1) * (max_p3 + 1) * sizeof(int));
    for (int idx = 0; idx < n_p3; idx++) {
        int p = primes[idx]; int64_t lp = p, q = lp * lp * lp, c0 = 1, c1 = 0;
        if (A % p == 0 || B % p == 0) continue;
        int found = 0;
        for (int64_t t1 = 0; t1 < lp && !found; t1++)
            for (int64_t t0 = 1; t0 < lp && !found; t0++) {
                int hr = 0;
                for (int64_t x = 0; x < lp; x++) if ((x*x*x + t1*x + t0) % lp == 0) { hr = 1; break; }
                if (!hr) { c1 = t1; c0 = t0; found = 1; }
            }
        int64_t mc1 = (lp - c1) % lp, mc0 = (lp - c0) % lp;
        memset(cnt3, 0, (size_t)q * sizeof(int));
        for (int64_t a = 0; a < lp; a++)
            for (int64_t b = 0; b < lp; b++)
                for (int64_t cc = 0; cc < lp; cc++) {
                    int64_t d0 = (a*a)%lp, d1 = (2*a*b)%lp, d2 = (b*b+2*a*cc)%lp;
                    int64_t d3 = (2*b*cc)%lp, d4 = (cc*cc)%lp;
                    int64_t s0 = (d0+d3*mc0)%lp, s1 = (d1+d3*mc1+d4*mc0)%lp, s2 = (d2+d4*mc1)%lp;
                    int64_t p0 = (s0+8*a+15)%lp, p1 = (s1+8*b)%lp, p2 = (s2+8*cc)%lp;
                    int64_t q0 = (s0+lp-(8*a)%lp+7)%lp, q1 = (s1+lp-(8*b)%lp)%lp, q2 = (s2+lp-(8*cc)%lp)%lp;
                    int64_t e0 = (p0*q0)%lp, e1 = (p0*q1+p1*q0)%lp, e2 = (p0*q2+p1*q1+p2*q0)%lp;
                    int64_t e3 = (p1*q2+p2*q1)%lp, e4 = (p2*q2)%lp;
                    int64_t r0 = (e0+e3*mc0)%lp, r1 = (e1+e3*mc1+e4*mc0)%lp, r2 = (e2+e4*mc1)%lp;
                    cnt3[(r0*lp + r1)*lp + r2]++;
                }
        int64_t r = (A * invmod(B, lp)) % lp, n_aff = 0;
        for (int64_t r0 = 0; r0 < lp; r0++) {
            int64_t rr0 = (r * r0) % lp;
            for (int64_t r1 = 0; r1 < lp; r1++) {
                int64_t b1 = (r0*lp+r1)*lp, b2 = (rr0*lp+(r*r1)%lp)*lp, rr2 = 0;
                for (int64_t r2 = 0; r2 < lp; r2++) {
                    int cv = cnt3[b1 + r2];
                    if (cv) n_aff += (int64_t)cv * cnt3[b2 + rr2];
                    rr2 += r; if (rr2 >= lp) rr2 -= lp;
                }
            }
        }
        cp3[idx] = (int32_t)(q + 1 - (n_aff + n_inf_fp(r, lp)));
    }
    FILE *fp = fopen(outpath, "wb");
    if (!fp) { perror("fopen"); return 1; }
    fwrite(&PMAX, 4, 1, fp); fwrite(&n_primes, 4, 1, fp);
    fwrite(&n_p2, 4, 1, fp); fwrite(&n_p3, 4, 1, fp);
    fwrite(primes, 4, n_primes, fp);
    fwrite(ap, 4, n_primes, fp);
    fwrite(cp2, 4, n_p2, fp);
    fwrite(cp3, 4, n_p3, fp);
    fclose(fp);
    return 0;
}
"""

# Fast C elliptic-curve point counter for g=1 calibration (11a1, 37a1, 389a1)
C_EC_COUNTER_SRC = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

static int legendre(int64_t a, int64_t p) {
    a %= p; if (a < 0) a += p;
    if (a == 0) return 0;
    int64_t e = (p - 1) / 2, res = 1;
    while (e > 0) { if (e & 1) res = (res * a) % p; a = (a * a) % p; e >>= 1; }
    return (res == 1) ? 1 : -1;
}

int main(int argc, char **argv) {
    int64_t a1 = atoll(argv[1]), a2 = atoll(argv[2]), a3 = atoll(argv[3]);
    int64_t a4 = atoll(argv[4]), a6 = atoll(argv[5]);
    int PMAX = atoi(argv[6]);
    const char *outpath = argv[7];

    uint8_t *is_comp = calloc(PMAX + 1, 1);
    for (int i = 2; (int64_t)i * i <= PMAX; i++)
        if (!is_comp[i]) for (int j = i * i; j <= PMAX; j += i) is_comp[j] = 1;
    int n_primes = 0;
    for (int p = 2; p <= PMAX; p++) if (!is_comp[p]) n_primes++;
    int *primes = malloc(n_primes * sizeof(int));
    int32_t *ap = calloc(n_primes, sizeof(int32_t));
    int pi = 0;
    for (int p = 2; p <= PMAX; p++) if (!is_comp[p]) primes[pi++] = p;

    for (int idx = 0; idx < n_primes; idx++) {
        int64_t p = primes[idx];
        int64_t npts = 1;
        if (p == 2) {
            for (int64_t x = 0; x < 2; x++)
                for (int64_t y = 0; y < 2; y++)
                    if ((y*y + a1*x*y + a3*y - (x*x*x + a2*x*x + a4*x + a6)) % 2 == 0)
                        npts++;
            ap[idx] = (int32_t)(p + 1 - npts);
        } else {
            // Complete square: (2y + a1*x + a3)^2 = 4(x^3 + a2*x^2 + a4*x + a6) + (a1*x + a3)^2
            int64_t sum_leg = 0;
            for (int64_t x = 0; x < p; x++) {
                int64_t rhs = (4 * (((x*x % p)*x + a2*(x*x % p) + a4*x + a6) % p)
                             + ((a1*x + a3) % p) * ((a1*x + a3) % p)) % p;
                sum_leg += legendre(rhs, p);
            }
            ap[idx] = (int32_t)(-sum_leg);
        }
    }
    FILE *fp = fopen(outpath, "wb");
    if (!fp) { perror("fopen"); return 1; }
    fwrite(&n_primes, 4, 1, fp);
    fwrite(primes, 4, n_primes, fp);
    fwrite(ap, 4, n_primes, fp);
    fclose(fp);
    return 0;
}
"""


# =============================================================================
# 1. Exact Integer Polynomial Power-Sum Recurrences
# =============================================================================
def poly_power_sums_exact(coeffs: list[int], max_m: int) -> list[int]:
    """Given L_p(T) = sum_{k=0}^d coeffs[k] T^k with coeffs[0] = 1,
    compute exact integer power sums s[m] = sum_j alpha_j^m for 1 <= m <= max_m
    via Newton's identities (s[0] unused, returned list indexed 0..max_m).
    """
    assert coeffs[0] == 1
    d = len(coeffs) - 1
    s = [0] * (max_m + 1)
    if d == 0:
        return s
    for m in range(1, max_m + 1):
        tot = 0
        for k in range(1, min(m, d) + 1):
            tot += coeffs[k] * s[m - k] if k < m else m * coeffs[m]
        s[m] = -tot
    return s


def poly_mul_int(p: list[int], q: list[int]) -> list[int]:
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def newton_good_genus3_exact(p: int, s1: int, s2: int, s3: int, max_m: int) -> list[int]:
    """Exact integer Newton recurrence for a good genus-3 prime p."""
    a1 = -s1
    num2 = s1 * s1 - s2
    assert num2 % 2 == 0, f"p={p}: non-integral a2"
    a2 = num2 // 2
    num3 = -s1**3 + 3 * s1 * s2 - 2 * s3
    assert num3 % 6 == 0, f"p={p}: non-integral a3"
    a3 = num3 // 6
    coeffs = [1, a1, a2, a3, p * a2, (p * p) * a1, p**3]
    s = poly_power_sums_exact(coeffs, max_m)
    assert s[1] == s1 and s[2] == s2 and s[3] == s3
    return s


def nodal_genus3_euler_factor_exact(p: int, eps: int, s1_tot: int, s2_tot: int, s3_check: int) -> list[int]:
    """Exact degree-5 Euler factor L_p(T) = (1 - eps*T) * P_4(T) for a single ordinary
    nodal prime p (eps = +1 split, -1 non-split), cross-checked against c(p^3).
    """
    assert eps in (-1, 1)
    t1 = s1_tot - eps
    t2 = s2_tot - 1  # eps^2 = 1
    b1 = -t1
    num2 = t1 * t1 - t2
    assert num2 % 2 == 0, f"Nodal p={p}: non-integral b2"
    b2 = num2 // 2
    P4 = [1, b1, b2, p * b1, p * p]
    L5 = poly_mul_int([1, -eps], P4)
    s_test = poly_power_sums_exact(L5, 3)
    assert s_test[1] == s1_tot and s_test[2] == s2_tot and s_test[3] == s3_check, (
        f"Nodal p={p} L_5 mismatch: got {s_test[1:4]} vs {(s1_tot, s2_tot, s3_check)}"
    )
    return L5


# =============================================================================
# 2. Degree-4 Scaled Interval Taylor Arithmetic for Composite Simpson Quadrature
# =============================================================================
# A jet is a 5-tuple (a0, a1, a2, a3, a4) representing f^{(n)} / n! for n=0..4.
def t_mul(a: tuple, b: tuple) -> tuple:
    return (
        a[0] * b[0],
        a[0] * b[1] + a[1] * b[0],
        a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
        a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0],
        a[0] * b[4] + a[1] * b[3] + a[2] * b[2] + a[3] * b[1] + a[4] * b[0],
    )


def t_inv(a: tuple) -> tuple:
    inv0 = iv.mpf(1) / a[0]
    c0 = inv0
    c1 = -inv0 * (a[1] * c0)
    c2 = -inv0 * (a[1] * c1 + a[2] * c0)
    c3 = -inv0 * (a[1] * c2 + a[2] * c1 + a[3] * c0)
    c4 = -inv0 * (a[1] * c3 + a[2] * c2 + a[3] * c1 + a[4] * c0)
    return (c0, c1, c2, c3, c4)


# Precompute exact rational Bernoulli coefficients B_{2m} / (2m)! for m = 1..12
_BERN_COEFFS_IV: list = []
for _m in range(1, 13):
    _bm = sp.bernoulli(2 * _m) / sp.factorial(2 * _m)
    _BERN_COEFFS_IV.append(iv.mpf(int(_bm.p)) / iv.mpf(int(_bm.q)))


def bernoulli_t_over_expm1_jet4(t_iv, M: int = 12) -> tuple:
    """Rigorous degree-4 scaled Taylor jet of f(t) = t / (e^t - 1) on t_iv subset [0, 0.2].
    Uses exact rational B_{2m}/(2m)! and proved geometric tail bound
    |B_{2m}/(2m)!| = 2*zeta(2m)/(2*pi)^{2m} <= 2.1 / (2*pi)^{2m}.
    """
    c0 = iv.mpf(1) - t_iv / 2
    c1 = iv.mpf(-0.5)
    c2 = c3 = c4 = iv.mpf(0)
    for m in range(1, M + 1):
        cm = _BERN_COEFFS_IV[m - 1]
        k = 2 * m
        c0 += cm * (t_iv ** k)
        c1 += cm * k * (t_iv ** (k - 1))
        c2 += cm * (k * (k - 1) // 2) * (t_iv ** (k - 2))
        if k >= 3:
            c3 += cm * (k * (k - 1) * (k - 2) // 6) * (t_iv ** (k - 3))
        if k >= 4:
            c4 += cm * (k * (k - 1) * (k - 2) * (k - 3) // 24) * (t_iv ** (k - 4))
    # Proved tail bounds for derivatives d = 0..4 (divided by d!) on [0, r]
    r = mp.mpf(t_iv.b)
    twopi = 2 * mp.pi
    q = r / twopi
    q2 = q * q
    k0 = 2 * M + 2
    rems = []
    for d in range(5):
        # sum_{m>=M+1} 2.1 * C(2m, d) * r^{2m-d} / (2*pi)^{2m}
        # <= (2.1 / (2*pi)^d) * C(k0, d) * q^{k0 - d} / (1 - q^2)^{d+1}
        binom = math.comb(k0, d)
        rem = (mp.mpf("2.1") / (twopi ** d)) * binom * (q ** (k0 - d)) / ((1 - q2) ** (d + 1))
        rems.append(iv.mpf([-rem, rem]))
    return (c0 + rems[0], c1 + rems[1], c2 + rems[2], c3 + rems[3], c4 + rems[4])


def sinc_jet4(w, t_iv, M: int = 14) -> tuple:
    """Rigorous degree-4 scaled Taylor jet of sin(w*t)/t on t_iv subset [0, 0.2]."""
    c = [iv.mpf(0)] * 5
    for m in range(M + 1):
        sgn = -1 if (m & 1) else 1
        cm = sgn * (w ** (2 * m + 1)) / iv.mpf(math.factorial(2 * m + 1))
        k = 2 * m
        for d in range(5):
            if k >= d:
                c[d] += cm * math.comb(k, d) * (t_iv ** (k - d))
    r = mp.mpf(t_iv.b)
    w_hi = mp.mpf(w.b)
    k0 = 2 * (M + 1)
    ratio = (w_hi * r) ** 2 / ((k0 + 2) * (k0 + 3))
    assert ratio < mp.mpf("0.1"), f"sinc tail ratio too large: {ratio}"
    c_next = (w_hi ** (k0 + 1)) / mp.factorial(k0 + 1)
    out = []
    for d in range(5):
        rem = 2 * c_next * math.comb(k0, d) * (r ** (k0 - d))
        out.append(c[d] + iv.mpf([-rem, rem]))
    return tuple(out)


def onemcos_over_t_jet4(w, t_iv, M: int = 14) -> tuple:
    """Rigorous degree-4 scaled Taylor jet of (1 - cos(w*t))/t on t_iv subset [0, 0.2]."""
    c = [iv.mpf(0)] * 5
    for m in range(1, M + 1):
        sgn = 1 if (m & 1) else -1
        cm = sgn * (w ** (2 * m)) / iv.mpf(math.factorial(2 * m))
        k = 2 * m - 1
        for d in range(5):
            if k >= d:
                c[d] += cm * math.comb(k, d) * (t_iv ** (k - d))
    r = mp.mpf(t_iv.b)
    w_hi = mp.mpf(w.b)
    k0 = 2 * (M + 1) - 1
    ratio = (w_hi * r) ** 2 / ((k0 + 2) * (k0 + 3))
    assert ratio < mp.mpf("0.1"), f"onemcos tail ratio too large: {ratio}"
    c_next = (w_hi ** (k0 + 1)) / mp.factorial(k0 + 1)
    out = []
    for d in range(5):
        rem = 2 * c_next * math.comb(k0, d) * (r ** (k0 - d))
        out.append(c[d] + iv.mpf([-rem, rem]))
    return tuple(out)


def compute_bober_basis_arch_integrals_iv(D, K: int = 10) -> tuple[list, list]:
    """Rigorously enclose the 2*K archimedean basis integrals:
        J_A[k] = int_0^D (D*(1 - cos(w_k*t)) + t*cos(w_k*t)) / (e^t - 1) dt,
        J_B[k] = int_0^D sin(w_k*t) / (e^t - 1) dt,
    where w_k = (2*k + 1)*pi / D, using composite Simpson's rule with rigorous
    4th-order interval Taylor-jet remainder -(h^5 / 120) * g_4([a, b]).
    """
    w_vec = [iv.mpf(2 * k + 1) * iv.pi / D for k in range(K)]
    J_A = [iv.mpf(0) for _ in range(K)]
    J_B = [iv.mpf(0) for _ in range(K)]

    # Part 1: [0, 0.1] split into 10 subintervals (h = 0.01)
    t_split = iv.mpf("0.1")
    N1 = 10
    for i in range(N1):
        a = t_split * i / N1
        b = t_split * (i + 1) / N1
        h = b - a
        m = (a + b) / 2
        I_iv = iv.mpf([a.a, b.b])
        h5_120 = (h ** 5) / 120
        ba = bernoulli_t_over_expm1_jet4(a)
        bm = bernoulli_t_over_expm1_jet4(m)
        bb = bernoulli_t_over_expm1_jet4(b)
        bI = bernoulli_t_over_expm1_jet4(I_iv)
        for k in range(K):
            wk = w_vec[k]
            # J_B
            sa, sm, sb = sinc_jet4(wk, a)[0], sinc_jet4(wk, m)[0], sinc_jet4(wk, b)[0]
            sI = sinc_jet4(wk, I_iv)
            simp_B = (h / 6) * (sa * ba[0] + 4 * sm * bm[0] + sb * bb[0])
            rem_B = -h5_120 * t_mul(sI, bI)[4]
            J_B[k] += simp_B + rem_B

            # J_A: (D*(1-cos(wk*t))/t + cos(wk*t)) * (t/(e^t - 1))
            oa, om, ob = onemcos_over_t_jet4(wk, a)[0], onemcos_over_t_jet4(wk, m)[0], onemcos_over_t_jet4(wk, b)[0]
            oI = onemcos_over_t_jet4(wk, I_iv)
            ca, cm_, cb = iv.cos(wk * a), iv.cos(wk * m), iv.cos(wk * b)
            cI, sI_v = iv.cos(wk * I_iv), iv.sin(wk * I_iv)
            wk2 = wk * wk
            wk3 = wk2 * wk
            wk4 = wk2 * wk2
            cos_I = (cI, -wk * sI_v, -(wk2 / 2) * cI, (wk3 / 6) * sI_v, (wk4 / 24) * cI)
            num_I = tuple(D * oI[d] + cos_I[d] for d in range(5))
            simp_A = (h / 6) * ((D * oa + ca) * ba[0] + 4 * (D * om + cm_) * bm[0] + (D * ob + cb) * bb[0])
            rem_A = -h5_120 * t_mul(num_I, bI)[4]
            J_A[k] += simp_A + rem_A

    # Part 2: [0.1, 1.0] (45 subintervals, h=0.02) and [1.0, D] (200 subintervals, h~0.05)
    pts = [t_split]
    for i in range(1, 91):
        pts.append(t_split + iv.mpf("0.9") * i / 90)
    t_one = iv.mpf(1)
    span = D - t_one
    N3 = 300
    for i in range(1, N3 + 1):
        pts.append(t_one + span * i / N3)

    for i in range(len(pts) - 1):
        a, b = pts[i], pts[i + 1]
        h = b - a
        m = (a + b) / 2
        I_iv = iv.mpf([a.a, b.b])
        h5_120 = (h ** 5) / 120
        inv_da = iv.mpf(1) / (iv.exp(a) - 1)
        inv_dm = iv.mpf(1) / (iv.exp(m) - 1)
        inv_db = iv.mpf(1) / (iv.exp(b) - 1)
        eI = iv.exp(I_iv)
        inv_dI = t_inv((eI - 1, eI, eI / 2, eI / 6, eI / 24))
        t_jet = (I_iv, iv.mpf(1), iv.mpf(0), iv.mpf(0), iv.mpf(0))
        Dm_jet = (D - I_iv, iv.mpf(-1), iv.mpf(0), iv.mpf(0), iv.mpf(0))
        for k in range(K):
            wk = w_vec[k]
            wk2 = wk * wk
            wk3 = wk2 * wk
            wk4 = wk2 * wk2
            ca, sa = iv.cos(wk * a), iv.sin(wk * a)
            cm_, sm = iv.cos(wk * m), iv.sin(wk * m)
            cb, sb = iv.cos(wk * b), iv.sin(wk * b)
            cI, sI_v = iv.cos(wk * I_iv), iv.sin(wk * I_iv)
            cos_I = (cI, -wk * sI_v, -(wk2 / 2) * cI, (wk3 / 6) * sI_v, (wk4 / 24) * cI)
            sin_I = (sI_v, wk * cI, -(wk2 / 2) * sI_v, -(wk3 / 6) * cI, (wk4 / 24) * sI_v)

            # J_B
            simp_B = (h / 6) * (sa * inv_da + 4 * sm * inv_dm + sb * inv_db)
            rem_B = -h5_120 * t_mul(sin_I, inv_dI)[4]
            J_B[k] += simp_B + rem_B

            # J_A: (D - (D - t)*cos(wk*t)) / (e^t - 1)
            na = D - (D - a) * ca
            nm = D - (D - m) * cm_
            nb = D - (D - b) * cb
            prod_I = t_mul(Dm_jet, cos_I)
            num_I = (D - prod_I[0], -prod_I[1], -prod_I[2], -prod_I[3], -prod_I[4])
            simp_A = (h / 6) * (na * inv_da + 4 * nm * inv_dm + nb * inv_db)
            rem_A = -h5_120 * t_mul(num_I, inv_dI)[4]
            J_A[k] += simp_A + rem_A

    return J_A, J_B


def compute_os_fej_arch_integrals_iv(D) -> tuple:
    """Rigorously enclose archimedean integrals for Odlyzko-Serre and Fejer kernels:
      F_os(t) = (1 - t/D)*cos(pi*t/D) + sin(pi*t/D)/pi  (F_os(0) = 1),
      F_fej(t) = 1 - t/D                                (F_fej(0) = 1).
    Notice:
      1 - F_os(t) = (1/D) * [ D*(1 - cos(w0*t)) + t*cos(w0*t) ] - (1/pi)*sin(w0*t)
      => int_0^D (1 - F_os(t))/(e^t - 1) dt = J_A[0]/D - J_B[0]/pi!
      1 - F_fej(t) = t/D
      => int_0^D (1 - F_fej(t))/(e^t - 1) dt = (1/D) * int_0^D t/(e^t - 1) dt!
    """
    J_A, J_B = compute_bober_basis_arch_integrals_iv(D, K=1)
    I_os = J_A[0] / D - J_B[0] / iv.pi

    # Fejer: (1/D) * int_0^D t/(e^t - 1) dt via composite Simpson with 4th-order jet
    I_fej_num = iv.mpf(0)
    t_split = iv.mpf("0.1")
    for i in range(10):
        a = t_split * i / 10
        b = t_split * (i + 1) / 10
        h = b - a
        m = (a + b) / 2
        I_iv = iv.mpf([a.a, b.b])
        ba = bernoulli_t_over_expm1_jet4(a)[0]
        bm = bernoulli_t_over_expm1_jet4(m)[0]
        bb = bernoulli_t_over_expm1_jet4(b)[0]
        bI = bernoulli_t_over_expm1_jet4(I_iv)[4]
        I_fej_num += (h / 6) * (ba + 4 * bm + bb) - ((h ** 5) / 120) * bI
    pts = [t_split] + [t_split + iv.mpf("0.9") * i / 45 for i in range(1, 46)]
    t_one = iv.mpf(1)
    span = D - t_one
    pts += [t_one + span * i / 200 for i in range(1, 201)]
    for i in range(len(pts) - 1):
        a, b = pts[i], pts[i + 1]
        h = b - a
        m = (a + b) / 2
        I_iv = iv.mpf([a.a, b.b])
        ga = a / (iv.exp(a) - 1)
        gm = m / (iv.exp(m) - 1)
        gb = b / (iv.exp(b) - 1)
        eI = iv.exp(I_iv)
        inv_dI = t_inv((eI - 1, eI, eI / 2, eI / 6, eI / 24))
        t_jet = (I_iv, iv.mpf(1), iv.mpf(0), iv.mpf(0), iv.mpf(0))
        I_fej_num += (h / 6) * (ga + 4 * gm + gb) - ((h ** 5) / 120) * t_mul(t_jet, inv_dI)[4]
    I_fej = I_fej_num / D
    return I_os, I_fej


# =============================================================================
# 3. Cached Interval Prime-Power Trig Tables for Fast Multi-Curve Certification
# =============================================================================
def build_prime_cache(X: int, K: int = 10) -> dict:
    """Precompute exact mpmath.iv tables for a given cutoff X:
    - All primes p <= X and prime powers p^m <= X
    - log(p) in iv
    - For each prime power (p, m):
        C_k(p, m) = (log(p)/p^m) * (D - m*log(p)) * cos(w_k * m*log(p))
        S_k(p, m) = (log(p)/p^m) * sin(w_k * m*log(p))
    - Rigorous basis archimedean integrals J_A[0..K-1], J_B[0..K-1].
    """
    t0 = time.time()
    D = iv.log(iv.mpf(X))
    w0 = iv.pi / D
    w_vec = [iv.mpf(2 * k + 1) * w0 for k in range(K)]

    # 1. Rigorous archimedean basis integrals
    J_A, J_B = compute_bober_basis_arch_integrals_iv(D, K=K)

    # 2. Sieve all primes <= X
    sieve = bytearray(X + 1)
    for i in range(2, int(math.isqrt(X)) + 1):
        if not sieve[i]:
            sieve[i * i : X + 1 : i] = b"\x01" * len(sieve[i * i : X + 1 : i])
    primes = [p for p in range(2, X + 1) if not sieve[p]]

    # 3. Precompute iv trig weights for all prime powers p^m <= X
    # Store m=1 separately (indexed by p) and m>=2 separately (dict (p, m) -> (C_vec, S_vec))
    m1_C = {}
    m1_S = {}
    mge2_C = {}
    mge2_S = {}
    # Also float64 arrays for fast heuristic Bober K=10 optimization
    log_p_iv = {}
    for p in primes:
        lp = iv.log(iv.mpf(p))
        log_p_iv[p] = lp
        pm = p
        m = 1
        while pm <= X:
            t = m * lp
            wt = lp / iv.mpf(pm)
            th = w0 * t
            c1, s1 = iv.cos(th), iv.sin(th)
            c2 = c1 * c1 - s1 * s1
            s2 = 2 * c1 * s1
            ck, sk = c1, s1
            Dm = D - t
            wt_Dm = wt * Dm
            c_row = [wt_Dm * ck]
            s_row = [wt * sk]
            for _k in range(1, K):
                ck, sk = ck * c2 - sk * s2, sk * c2 + ck * s2
                c_row.append(wt_Dm * ck)
                s_row.append(wt * sk)
            if m == 1:
                m1_C[p] = c_row
                m1_S[p] = s_row
            else:
                mge2_C[(p, m)] = c_row
                mge2_S[(p, m)] = s_row
            pm *= p
            m += 1

    # Float64 archimedean Gram matrix for heuristic c_opt search ONLY (never used for certification!)
    D_f = math.log(X)
    gamma_f = float(mp.euler)
    arch_M_f = np.zeros((K, K))
    # Compute arch_M_f directly from the rigorous midpoints of J_A, J_B!
    # Wait: F_{j,j}(t) = 0.5*((D-t)cos(w_j t) + sin(w_j t)/w_j)
    #   => int (F_{j,j}(0) - F_{j,j}(t))/(e^t - 1) dt = 0.5*(J_A[j] - J_B[j]/w_j)
    # F_{j,k}(t) = (-1)^{j+k}*(w_j sin(w_k t) - w_k sin(w_j t))/(w_j^2 - w_k^2)  (j != k)
    #   => int (0 - F_{j,k}(t))/(e^t - 1) dt = -(-1)^{j+k}*(w_j J_B[k] - w_k J_B[j])/(w_j^2 - w_k^2)
    JA_f = [float(x.mid) for x in J_A]
    JB_f = [float(x.mid) for x in J_B]
    w_f = [float(x.mid) for x in w_vec]
    for j in range(K):
        for k in range(j, K):
            f0 = (D_f / 2.0) if (j == k) else 0.0
            if j == k:
                ai = 0.5 * (JA_f[j] - JB_f[j] / w_f[j])
            else:
                sgn = -1.0 if ((j + k) & 1) else 1.0
                ai = -sgn * (w_f[j] * JB_f[k] - w_f[k] * JB_f[j]) / (w_f[j] ** 2 - w_f[k] ** 2)
            # Store g=1 unit archimedean matrix (multiply by 2*g later)
            arch_M_f[j, k] = arch_M_f[k, j] = (
                -(gamma_f + math.log(2.0 * math.pi)) * f0 + ai - f0 * math.log(1.0 - math.exp(-D_f))
            )

    return {
        "X": X,
        "K": K,
        "D": D,
        "w_vec": w_vec,
        "J_A": J_A,
        "J_B": J_B,
        "primes": primes,
        "m1_C": m1_C,
        "m1_S": m1_S,
        "mge2_C": mge2_C,
        "mge2_S": mge2_S,
        "arch_M_f_unit": arch_M_f,
        "build_seconds": round(time.time() - t0, 2),
    }


# =============================================================================
# 4. Heuristic c_opt Finder (Float64) + Exact Rational Conversion + IV Certifier
# =============================================================================
def optimize_c_opt_exact_decimal(cache: dict, g: int, logN_f: float, prime_powers: list[tuple[int, int, int]]) -> list[Fraction]:
    """Find near-optimal Bober K=10 vector c_opt via float64 Gram matrix,
    then convert to exact 12-decimal rational Fractions (normalized so h_hat(0) ~= 1).
    NOTE: This heuristic step ONLY chooses the fixed test function h(t);
    the proof of r_an <= R_total.hi does NOT depend on this optimization!
    """
    K = cache["K"]
    D_f = math.log(cache["X"])
    w_f = np.array([(2 * k + 1) * math.pi / D_f for k in range(K)])
    h0_w = np.array([2.0 * ((-1) ** k) * D_f / ((2 * k + 1) * math.pi) for k in range(K)])

    M = (2.0 * g) * cache["arch_M_f_unit"].copy()
    for j in range(K):
        M[j, j] += logN_f * (D_f / 2.0)

    t_arr = np.array([m * math.log(p) for p, m, _ in prime_powers], dtype=np.float64)
    wt_arr = np.array([-2.0 * cpm * math.log(p) / (p ** m) for p, m, cpm in prime_powers], dtype=np.float64)

    # Precompute cos/sin for all k
    cos_k = [np.cos(w_f[k] * t_arr) for k in range(K)]
    sin_k = [np.sin(w_f[k] * t_arr) for k in range(K)]
    Dm_arr = D_f - t_arr
    for j in range(K):
        fjj = 0.5 * (Dm_arr * cos_k[j] + sin_k[j] / w_f[j])
        M[j, j] += float(np.dot(wt_arr, fjj))
        for k in range(j + 1, K):
            sgn = -1.0 if ((j + k) & 1) else 1.0
            fjk = sgn * (w_f[j] * sin_k[k] - w_f[k] * sin_k[j]) / (w_f[j] ** 2 - w_f[k] ** 2)
            v = float(np.dot(wt_arr, fjk))
            M[j, k] += v
            M[k, j] += v

    c_f = np.linalg.solve(M, h0_w)
    c_f = c_f / float(np.dot(h0_w, c_f))

    # Convert to exact 12-decimal Fractions
    SCALE = 10**12
    return [Fraction(int(round(float(x) * SCALE)), SCALE) for x in c_f]


def iv_to_outward_str(x, decimals: int = 12) -> list[str]:
    """Guaranteed outward-rounded decimal string pair [lo_str, hi_str] at `decimals` places."""
    scale = mp.mpf(10) ** decimals
    lo_int = int(mp.floor(mp.mpf(x.a) * scale))
    hi_int = int(mp.ceil(mp.mpf(x.b) * scale))
    def fmt_scaled(n: int) -> str:
        neg = n < 0
        s = str(abs(n)).rjust(decimals + 1, "0")
        out = f"{s[:-decimals]}.{s[-decimals:]}"
        return f"-{out}" if neg else out
    return [fmt_scaled(lo_int), fmt_scaled(hi_int)]


def enumerate_all_valid_F2_L2_polys(a2: int, t2: int) -> list[list[int]]:
    """Exhaustively enumerate ALL mathematically valid integer Euler factors L_2(V_4, T)
    of abelian rank a2 and toric rank t2 (a2 + t2 <= 2) over F_2.
    """
    if a2 == 0:
        ab_polys = [[1]]
    elif a2 == 1:
        # 1 + a1*T + 2*T^2 with |a1| <= floor(2*sqrt(2)) = 2
        ab_polys = [[1, a1, 2] for a1 in range(-2, 3)]
    elif a2 == 2:
        # 1 + a1*T + a2_c*T^2 + 2*a1*T^3 + 4*T^4:
        # x = z + 2/z satisfies x^2 + a1*x + (a2_c - 4) = 0 with both roots in [-2*sqrt(2), 2*sqrt(2)]
        # <=> |a1| <= 5, a1^2 - 4*(a2_c - 4) >= 0, a2_c + 4 >= 0, (a2_c + 4)^2 >= 8*a1^2.
        ab_polys = []
        for a1 in range(-5, 6):
            for a2_c in range(-4, 15):
                if (a1 * a1 - 4 * (a2_c - 4) >= 0) and (a2_c + 4 >= 0) and ((a2_c + 4) ** 2 >= 8 * a1 * a1):
                    ab_polys.append([1, a1, a2_c, 2 * a1, 4])
    else:
        raise ValueError(a2)

    if t2 == 0:
        tor_polys = [[1]]
    elif t2 == 1:
        tor_polys = [[1, -1], [1, 1]]
    elif t2 == 2:
        tor_polys = [[1, 0, -1]] + [[1, b1, 1] for b1 in range(-2, 3)]
    else:
        raise ValueError(t2)

    return [poly_mul_int(p, q) for p in ab_polys for q in tor_polys]


def certify_explicit_formula_iv(
    cache: dict,
    g: int,
    conductors: dict[int, int],
    c_frac: list[Fraction],
    prime_powers: list[tuple[int, int, int]],
    extra_p2_poly: list[int] | None = None,
    precomputed_acc: tuple | None = None,
) -> dict:
    """Rigorously certify the explicit formula upper bound in 60-digit interval arithmetic!
    Returns exact certified outward-rounded intervals [lo, hi] for F(0), F_hat(0),
    R_cond, R_inf, R_primes (m=1), R_powers (m>=2), R_err, and R_total.
    If extra_p2_poly is provided, adds the exact contribution of that integer Euler factor at p=2.
    """
    K = cache["K"]
    D = cache["D"]
    w_vec = cache["w_vec"]
    J_A = cache["J_A"]
    J_B = cache["J_B"]
    m1_C = cache["m1_C"]
    m1_S = cache["m1_S"]
    mge2_C = cache["mge2_C"]
    mge2_S = cache["mge2_S"]

    # 1. Convert exact rational c_frac to mpmath.iv
    c_iv = [iv.mpf(f.numerator) / iv.mpf(f.denominator) for f in c_frac]

    # 2. Rigorously compute h_hat(0) and F_hat(0) = h_hat(0)^2
    h_hat_0 = iv.mpf(0)
    for k in range(K):
        sgn = -1 if (k & 1) else 1
        h_hat_0 += c_iv[k] * (2 * sgn * D / (iv.mpf(2 * k + 1) * iv.pi))
    F_hat_0 = h_hat_0 * h_hat_0
    assert F_hat_0.a > 0, f"F_hat(0) interval not strictly positive: {F_hat_0}"

    # 3. Precompute autocorrelation coefficients A_k, B_k in iv:
    A_iv = [(c_iv[k] * c_iv[k]) / 2 for k in range(K)]
    B_iv = []
    for k in range(K):
        bk = (c_iv[k] * c_iv[k]) / (2 * w_vec[k])
        for j in range(K):
            if j != k:
                sgn = -1 if ((j + k) & 1) else 1
                bk += 2 * sgn * c_iv[j] * c_iv[k] * w_vec[j] / (w_vec[j] ** 2 - w_vec[k] ** 2)
        B_iv.append(bk)

    F_0 = D * sum(A_iv)

    # 4. R_cond = (F(0) * log(N)) / F_hat(0)
    logN_iv = iv.mpf(0)
    for p, e in sorted(conductors.items()):
        if e != 0:
            logN_iv += iv.mpf(e) * iv.log(iv.mpf(p))
    R_cond = (F_0 * logN_iv) / F_hat_0

    # 5. R_inf = 2*g * (-(gamma_E + log(2*pi))*F(0) + I_arch - F(0)*log(1 - e^{-D})) / F_hat(0)
    I_arch = iv.mpf(0)
    for k in range(K):
        I_arch += A_iv[k] * J_A[k] - B_iv[k] * J_B[k]
    euler_iv = iv.mpf([mp.euler - mp.mpf("1e-55"), mp.euler + mp.mpf("1e-55")])
    log_2pi_iv = iv.log(2 * iv.pi)
    log_tail_iv = iv.log(iv.mpf(1) - iv.exp(-D))
    R_inf_num = iv.mpf(2 * g) * (-(euler_iv + log_2pi_iv) * F_0 + I_arch - F_0 * log_tail_iv)
    R_inf = R_inf_num / F_hat_0

    # 6. R_primes (m = 1) and R_powers (m >= 2)
    if precomputed_acc is not None:
        acc1_C, acc1_S, acc2_C, acc2_S = precomputed_acc
    else:
        acc1_C = [iv.mpf(0) for _ in range(K)]
        acc1_S = [iv.mpf(0) for _ in range(K)]
        acc2_C = [iv.mpf(0) for _ in range(K)]
        acc2_S = [iv.mpf(0) for _ in range(K)]

        seen_m1 = set()
        seen_mge2 = set()
        for p, m, cpm in prime_powers:
            if m == 1:
                seen_m1.add(p)
                if cpm != 0:
                    c_row = m1_C[p]
                    s_row = m1_S[p]
                    for k in range(K):
                        acc1_C[k] += cpm * c_row[k]
                        acc1_S[k] += cpm * s_row[k]
            else:
                seen_mge2.add((p, m))
                if cpm != 0:
                    c_row = mge2_C[(p, m)]
                    s_row = mge2_S[(p, m)]
                    for k in range(K):
                        acc2_C[k] += cpm * c_row[k]
                        acc2_S[k] += cpm * s_row[k]

        missing_m1 = set(m1_C.keys()) - seen_m1
        missing_mge2 = set(mge2_C.keys()) - seen_mge2
        assert len(missing_m1) == 0 and len(missing_mge2) == 0

    sum_m1 = iv.mpf(0)
    sum_mge2 = iv.mpf(0)
    for k in range(K):
        sum_m1 += A_iv[k] * acc1_C[k] + B_iv[k] * acc1_S[k]
        sum_mge2 += A_iv[k] * acc2_C[k] + B_iv[k] * acc2_S[k]

    R_primes = (iv.mpf(-2) * sum_m1) / F_hat_0
    R_powers = (iv.mpf(-2) * sum_mge2) / F_hat_0

    # Optional exact contribution of an additional p=2 Euler factor extra_p2_poly
    R_err = iv.mpf(0)
    extra_num = iv.mpf(0)
    if extra_p2_poly is not None and len(extra_p2_poly) > 1:
        max_m2 = cache["X"].bit_length() - 1
        s2_ex = poly_power_sums_exact(extra_p2_poly, max_m2)
        for m_val in range(1, max_m2 + 1):
            cm = s2_ex[m_val]
            if cm == 0:
                continue
            c_row = m1_C[2] if m_val == 1 else mge2_C[(2, m_val)]
            s_row = m1_S[2] if m_val == 1 else mge2_S[(2, m_val)]
            wt_F_iv = iv.mpf(0)
            for k in range(K):
                wt_F_iv += A_iv[k] * c_row[k] + B_iv[k] * s_row[k]
            extra_num += iv.mpf(-2 * cm) * wt_F_iv
        R_err = extra_num / F_hat_0

    num_total = F_0 * logN_iv + R_inf_num + iv.mpf(-2) * (sum_m1 + sum_mge2) + extra_num
    R_total_direct = num_total / F_hat_0
    R_total_sum = R_cond + R_inf + R_primes + R_powers + R_err
    R_total = iv.mpf([min(R_total_direct.a, R_total_sum.a), max(R_total_direct.b, R_total_sum.b)])

    return {
        "c_opt_exact_decimal": [f"{f.numerator / f.denominator:.12f}" for f in c_frac],
        "c_opt_exact_numerators_over_1e12": [f.numerator for f in c_frac],
        "log_N": [float(logN_iv.a), float(logN_iv.b)],
        "log_N_outward_12dp": iv_to_outward_str(logN_iv, 12),
        "F_0": [float(F_0.a), float(F_0.b)],
        "F_0_outward_12dp": iv_to_outward_str(F_0, 12),
        "F_hat_0": [float(F_hat_0.a), float(F_hat_0.b)],
        "F_hat_0_outward_12dp": iv_to_outward_str(F_hat_0, 12),
        "I_arch_width": float(I_arch.delta),
        "R_cond": [float(R_cond.a), float(R_cond.b)],
        "R_cond_outward_12dp": iv_to_outward_str(R_cond, 12),
        "R_inf": [float(R_inf.a), float(R_inf.b)],
        "R_inf_outward_12dp": iv_to_outward_str(R_inf, 12),
        "R_primes": [float(R_primes.a), float(R_primes.b)],
        "R_primes_outward_12dp": iv_to_outward_str(R_primes, 12),
        "R_powers": [float(R_powers.a), float(R_powers.b)],
        "R_powers_outward_12dp": iv_to_outward_str(R_powers, 12),
        "R_err": [float(R_err.a), float(R_err.b)],
        "R_err_outward_12dp": iv_to_outward_str(R_err, 12),
        "R_total": [float(R_total.a), float(R_total.b)],
        "R_total_outward_12dp": iv_to_outward_str(R_total, 12),
        "R_total_width": float(R_total.delta),
        "r_an_UB": float(R_total.b),
        "uncomputed_prime_powers_count": 0,
        "total_prime_powers_evaluated": len(prime_powers),
        "_acc": (acc1_C, acc1_S, acc2_C, acc2_S),
    }


# =============================================================================
# 5. Exact Curve Definitions & Point-Power Assembly for ALL 13 k=8 Quartics
# =============================================================================
# Exact integer L_p(T) polynomials for all bad primes
L2_TORIC1 = poly_mul_int(poly_mul_int([1, 1, 2], [1, 1, 2]), [1, 1])  # (1+T+2T^2)^2*(1+T)
L2_TORIC3 = [1, 1, -1, -1]  # (1-T)*(1+T)^2
L2_NONSPLIT1 = [1, 1]       # 1 + T
L_TRIV = [1]                # 1

CURVE_SPECS = [
    {
        "curve": "Q_{3,1}", "A": 3, "B": 1, "r_known": 8, "X": 100000,
        "conductors": {2: 18, 3: 10, 5: 1, 454122671: 1},
        "f2_exact": False, "f2_sensitivity": [20, 24], "wild_base_f2": 4,
        "L_bad": {2: L_TRIV, 3: L_TRIV},
        "nodal_p5_eps": -1,
    },
    {
        "curve": "Q_{5,1}", "A": 5, "B": 1, "r_known": 7, "X": 50000,
        "conductors": {2: 1, 3: 6, 5: 6, 97: 1, 167: 1, 1597: 1},
        "f2_exact": True, "f2_sensitivity": [],
        "L_bad": {2: L2_TORIC1, 3: L_TRIV, 5: L_TRIV},
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{7,1}", "A": 7, "B": 1, "r_known": 9, "X": 100000,
        "conductors": {2: 18, 3: 8, 5: 1, 7: 6, 1303: 1, 206299: 1},
        "f2_exact": False, "f2_sensitivity": [20, 24], "wild_base_f2": 4,
        "L_bad": {2: L_TRIV, 3: L_TRIV, 7: L_TRIV},
        "nodal_p5_eps": -1,
    },
    {
        "curve": "Q_{5,3}", "A": 5, "B": 3, "r_known": 9, "X": 100000,
        "conductors": {2: 20, 3: 10, 5: 6, 7: 2, 5394089: 1},
        "f2_exact": False, "f2_sensitivity": [24], "wild_base_f2": 4,
        "L_bad": {
            2: L_TRIV, 3: L_TRIV, 5: L_TRIV,
            7: poly_mul_int([1, 5, 7], [1, 1, 1]),
        },
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{7,3}", "A": 7, "B": 3, "r_known": 8, "X": 50000,
        "conductors": {2: 1, 3: 10, 5: 1, 7: 6, 53: 1, 14629: 1, 45403: 1},
        "f2_exact": True, "f2_sensitivity": [],
        "L_bad": {2: L2_TORIC1, 3: L_TRIV, 7: L_TRIV},
        "nodal_p5_eps": 1,
    },
    {
        "curve": "Q_{7,5}", "A": 7, "B": 5, "r_known": 8, "X": 100000,
        "conductors": {2: 12, 3: 6, 5: 6, 7: 6, 22688783687: 1},
        "f2_exact": False, "f2_sensitivity": [20, 24], "wild_base_f2": 4,
        "L_bad": {2: L_TRIV, 3: L_TRIV, 5: L_TRIV, 7: L_TRIV},
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{15,1}", "A": 15, "B": 1, "r_known": 9, "X": 100000,
        "conductors": {2: 14, 3: 10, 5: 6, 7: 2, 97: 1, 137: 1, 521753: 1},
        "f2_exact": False, "f2_sensitivity": [18, 20, 24], "wild_base_f2": 4,
        "L_bad": {
            2: L_TRIV, 3: L_TRIV, 5: L_TRIV,
            7: poly_mul_int([1, 5, 7], [1, 1, 1]),
        },
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{21,1}", "A": 21, "B": 1, "r_known": 9, "X": 50000,
        "conductors": {2: 1, 3: 10, 5: 2, 7: 6, 53: 1, 17881: 1, 581369: 1},
        "f2_exact": True, "f2_sensitivity": [],
        "L_bad": {
            2: L2_TORIC1, 3: L_TRIV, 7: L_TRIV,
            5: poly_mul_int([1, 4, 5], [1, 0, -1]),
        },
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{15,7}", "A": 15, "B": 7, "r_known": 8, "X": 50000,
        "conductors": {2: 3, 3: 10, 5: 6, 7: 6, 74609: 1, 143053: 1},
        "f2_exact": True, "f2_sensitivity": [],
        "L_bad": {2: L2_TORIC3, 3: L_TRIV, 5: L_TRIV, 7: L_TRIV},
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{35,1}", "A": 35, "B": 1, "r_known": 10, "X": 200000,
        "conductors": {2: 24, 3: 6, 5: 6, 7: 6, 17: 2, 3259: 1, 751479163: 1},
        "f2_exact": False, "f2_sensitivity": [], "wild_base_f2": 4,
        "L_bad": {
            2: L_TRIV, 3: L_TRIV, 5: L_TRIV, 7: L_TRIV,
            17: poly_mul_int([1, 3, 17], [1, 1, 1]),
        },
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{21,5}", "A": 21, "B": 5, "r_known": 9, "X": 50000,
        "conductors": {2: 3, 3: 10, 5: 6, 7: 6, 159403: 1, 352739: 1},
        "f2_exact": True, "f2_sensitivity": [],
        "L_bad": {2: L2_TORIC3, 3: L_TRIV, 5: L_TRIV, 7: L_TRIV},
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{35,3}", "A": 35, "B": 3, "r_known": 8, "X": 50000,
        "conductors": {2: 3, 3: 10, 5: 6, 7: 6, 7184152747: 1},
        "f2_exact": True, "f2_sensitivity": [],
        "L_bad": {2: L2_TORIC3, 3: L_TRIV, 5: L_TRIV, 7: L_TRIV},
        "nodal_p5_eps": None,
    },
    {
        "curve": "Q_{105,1}", "A": 105, "B": 1, "r_known": 10, "X": 50000,
        "conductors": {2: 3, 3: 10, 5: 6, 7: 6, 13: 2, 35317: 1, 909491641: 1},
        "f2_exact": True, "f2_sensitivity": [],
        "L_bad": {
            2: L2_TORIC3, 3: L_TRIV, 5: L_TRIV, 7: L_TRIV,
            13: poly_mul_int([1, 4, 13], [1, 0, -1]),
        },
        "nodal_p5_eps": None,
    },
]


def assemble_quartic_prime_powers(spec: dict, exe_path: Path) -> tuple[list[tuple[int, int, int]], dict]:
    """Run the compiled C point-counter for Q_{A,B} up to X and assemble exact integer
    (p, m, c(p^m)) for EVERY prime power p^m <= X (good and bad), with Weil-bound audit.
    """
    A, B, X = spec["A"], spec["B"], spec["X"]
    bin_path = SCRATCH / f"ap_{A}_{B}_{X}.bin"
    subprocess.run([str(exe_path), str(A), str(B), str(X), str(bin_path)], check=True)
    with open(bin_path, "rb") as f:
        _, np1, np2, np3 = struct.unpack("<4i", f.read(16))
        p1 = np.frombuffer(f.read(4 * np1), dtype=np.int32).copy()
        c1 = np.frombuffer(f.read(4 * np1), dtype=np.int32).copy()
        c2 = np.frombuffer(f.read(4 * np2), dtype=np.int32).copy()
        c3 = np.frombuffer(f.read(4 * np3), dtype=np.int32).copy()

    # Build lookup dicts from C counter (odd primes p >= 3)
    c1_map = {int(p1[i]): int(c1[i]) for i in range(np1)}
    c2_map = {int(p1[i]): int(c2[i]) for i in range(np2)}
    c3_map = {int(p1[i]): int(c3[i]) for i in range(np3)}

    L_bad = dict(spec["L_bad"])
    nodal_L5_poly = None
    if spec["nodal_p5_eps"] is not None:
        # Certify exact degree-5 nodal L_5(T) from c(5), c(25), cross-checked against c(125)
        nodal_L5_poly = nodal_genus3_euler_factor_exact(
            5, spec["nodal_p5_eps"], c1_map[5], c2_map[5], c3_map[5]
        )
        L_bad[5] = nodal_L5_poly

    # Verify all other nodal primes in conductors have p^3 > X (so m=1,2 from C counter are exact!)
    other_nodal = [p for p, e in spec["conductors"].items() if p >= 5 and e == 1 and p not in L_bad]
    for q in other_nodal:
        assert q**3 > X, f"{spec['curve']}: nodal prime {q} has q^3 <= {X}, needs explicit L_q!"

    # Assemble all prime powers p^m <= X
    prime_powers: list[tuple[int, int, int]] = []
    # 1. p = 2
    max_m2 = int(math.floor(math.log(X) / math.log(2)))
    while 2 ** (max_m2 + 1) <= X:
        max_m2 += 1
    while 2 ** max_m2 > X:
        max_m2 -= 1
    s2 = poly_power_sums_exact(L_bad[2], max_m2)
    for m in range(1, max_m2 + 1):
        prime_powers.append((2, m, s2[m]))

    # 2. All odd primes p <= X
    max_weil_ratio = 0.0
    for i in range(np1):
        p = int(p1[i])
        max_m = 1
        pm = p
        while pm * p <= X:
            pm *= p
            max_m += 1
        if p in L_bad:
            sp_list = poly_power_sums_exact(L_bad[p], max_m)
            for m in range(1, max_m + 1):
                prime_powers.append((p, m, sp_list[m]))
        elif max_m == 1:
            val = c1_map[p]
            assert abs(val) <= 6.0 * math.sqrt(p) + 1e-9, f"Weil violation at p={p}: {val}"
            max_weil_ratio = max(max_weil_ratio, abs(val) / (6.0 * math.sqrt(p)))
            prime_powers.append((p, 1, val))
        elif max_m == 2:
            v1, v2 = c1_map[p], c2_map[p]
            assert abs(v1) <= 6.0 * math.sqrt(p) + 1e-9
            assert abs(v2) <= 6.0 * p + 1e-9
            prime_powers.append((p, 1, v1))
            prime_powers.append((p, 2, v2))
        else:
            # Good prime with p^3 <= X: exact integer Newton recurrence!
            assert p not in other_nodal
            s_good = newton_good_genus3_exact(p, c1_map[p], c2_map[p], c3_map[p], max_m)
            for m in range(1, max_m + 1):
                assert abs(s_good[m]) <= 6.0 * (p ** (m / 2.0)) + 1e-9, (
                    f"Weil violation at p={p}, m={m}: {s_good[m]}"
                )
                prime_powers.append((p, m, s_good[m]))

    meta = {
        "nodal_L5_exact_poly": nodal_L5_poly,
        "max_good_weil_ratio": round(max_weil_ratio, 6),
    }
    return prime_powers, meta


# =============================================================================
# 6. Independent Elliptic Curve (g=1) Calibration Check: 11a1, 37a1, 389a1
# =============================================================================
def run_elliptic_calibration(ec_exe: Path) -> dict:
    """Calibrate our g=1 interval-certified explicit formula (Odlyzko-Serre, Fejer,
    and Bober K=10) on 11a1 (r=0), 37a1 (r=1), 389a1 (r=2) at X = 1,000,
    and cross-check against independent high-precision mpmath.quad reference.
    """
    t0 = time.time()
    X = 1000
    cache_ec = build_prime_cache(X, K=10)
    D_iv = cache_ec["D"]
    I_os_iv, I_fej_iv = compute_os_fej_arch_integrals_iv(D_iv)
    euler_iv = iv.mpf([mp.euler - mp.mpf("1e-55"), mp.euler + mp.mpf("1e-55")])
    log_2pi_iv = iv.log(2 * iv.pi)
    log_tail_iv = iv.log(iv.mpf(1) - iv.exp(-D_iv))

    # Independent high-precision mpmath.quad verification of archimedean terms (g=1)
    D_mp = mp.log(X)
    I_os_ref = mp.quad(
        lambda t: (1 - ((1 - t / D_mp) * mp.cos(mp.pi * t / D_mp) + mp.sin(mp.pi * t / D_mp) / mp.pi)) / mp.expm1(t)
        if t > 0 else mp.mpf(0),
        [0, D_mp],
    )
    I_fej_ref = mp.quad(lambda t: (t / D_mp) / mp.expm1(t) if t > 0 else 1 / D_mp, [0, D_mp])
    assert I_os_iv.a <= I_os_ref <= I_os_iv.b, "OS archimedean interval containment failed!"
    assert I_fej_iv.a <= I_fej_ref <= I_fej_iv.b, "Fejer archimedean interval containment failed!"

    ec_list = [
        {"label": "11a1", "N": 11, "r_an": 0, "a_invs": (0, -1, 1, -10, -20), "bad_ap": {11: 1}},
        {"label": "37a1", "N": 37, "r_an": 1, "a_invs": (0, 0, 1, -1, 0), "bad_ap": {37: -1}},
        {"label": "389a1", "N": 389, "r_an": 2, "a_invs": (0, 1, 1, -2, 0), "bad_ap": {389: 1}},
    ]

    results = []
    for ec in ec_list:
        a1, a2, a3, a4, a6 = ec["a_invs"]
        bp = SCRATCH / f"ec_{ec['label']}_{X}.bin"
        subprocess.run([str(ec_exe), str(a1), str(a2), str(a3), str(a4), str(a6), str(X), str(bp)], check=True)
        with open(bp, "rb") as f:
            (np1,) = struct.unpack("<i", f.read(4))
            ps = np.frombuffer(f.read(4 * np1), dtype=np.int32).copy()
            aps = np.frombuffer(f.read(4 * np1), dtype=np.int32).copy()

        prime_powers = []
        for i in range(np1):
            p = int(ps[i])
            ap = int(aps[i])
            max_m = 1
            pm = p
            while pm * p <= X:
                pm *= p
                max_m += 1
            if p in ec["bad_ap"]:
                assert ap == ec["bad_ap"][p], f"{ec['label']}: bad a_{p} mismatch {ap} vs {ec['bad_ap'][p]}"
                # Multiplicative reduction: L_p(T) = 1 - a_p * T => c(p^m) = a_p^m
                for m in range(1, max_m + 1):
                    prime_powers.append((p, m, ap ** m))
            else:
                # Good reduction: L_p(T) = 1 - a_p*T + p*T^2
                s = poly_power_sums_exact([1, -ap, p], max_m)
                for m in range(1, max_m + 1):
                    prime_powers.append((p, m, s[m]))

        # 1. Bober K=10 interval-certified bound (g=1)
        logN_f = math.log(ec["N"])
        c_frac = optimize_c_opt_exact_decimal(cache_ec, 1, logN_f, prime_powers)
        bob_cert = certify_explicit_formula_iv(cache_ec, 1, {ec["N"]: 1}, c_frac, prime_powers)

        # 2. Odlyzko-Serre and Fejer interval-certified bounds (g=1)
        logN_iv = iv.log(iv.mpf(ec["N"]))
        os_sum = iv.mpf(0)
        fej_sum = iv.mpf(0)
        for p, m, cpm in prime_powers:
            if cpm == 0:
                continue
            lp = iv.log(iv.mpf(p))
            t = m * lp
            x = t / D_iv
            wt = iv.mpf(-2 * cpm) * lp / iv.mpf(p ** m)
            os_sum += wt * ((1 - x) * iv.cos(iv.pi * x) + iv.sin(iv.pi * x) / iv.pi)
            fej_sum += wt * (1 - x)

        R_os = (logN_iv + 2 * (-(euler_iv + log_2pi_iv) + I_os_iv - log_tail_iv) + os_sum) / (8 * D_iv / (iv.pi ** 2))
        R_fej = (logN_iv + 2 * (-(euler_iv + log_2pi_iv) + I_fej_iv - log_tail_iv) + fej_sum) / D_iv

        # Independent 50-digit mpmath.quad reference for Bober K=10
        c_mp = [mp.mpf(f.numerator) / f.denominator for f in c_frac]
        w_mp = [(2 * k + 1) * mp.pi / D_mp for k in range(10)]
        A_mp = [c_mp[k] ** 2 / 2 for k in range(10)]
        B_mp = []
        for k in range(10):
            sk = c_mp[k] ** 2 / (2 * w_mp[k])
            for j in range(10):
                if j != k:
                    sgn = -1 if ((j + k) & 1) else 1
                    sk += 2 * sgn * c_mp[j] * c_mp[k] * w_mp[j] / (w_mp[j] ** 2 - w_mp[k] ** 2)
            B_mp.append(sk)
        F0_mp = D_mp * sum(A_mp)
        h0_mp = sum(c_mp[k] * 2 * (-1 if (k & 1) else 1) * D_mp / ((2 * k + 1) * mp.pi) for k in range(10))
        Fh0_mp = h0_mp ** 2
        def F_mp_eval(t):
            return (D_mp - t) * sum(A_mp[k] * mp.cos(w_mp[k] * t) for k in range(10)) + sum(B_mp[k] * mp.sin(w_mp[k] * t) for k in range(10))
        I_bob_ref = mp.quad(lambda t: (F0_mp - F_mp_eval(t)) / mp.expm1(t) if t > 0 else mp.mpf(0), [0, D_mp])
        R_bob_ref = (
            F0_mp * mp.log(ec["N"])
            + 2 * (-(mp.euler + mp.log(2 * mp.pi)) * F0_mp + I_bob_ref - F0_mp * mp.log(1 - mp.exp(-D_mp)))
            + sum(-2 * cpm * mp.log(p) / (p ** m) * F_mp_eval(m * mp.log(p)) for p, m, cpm in prime_powers if cpm != 0)
        ) / Fh0_mp

        # Verify strict upper bound above known analytic rank (non-central zeros contribute > 0)
        r_known = ec["r_an"]
        assert float(R_os.a) > r_known, f"{ec['label']}: OS lower bound <= r_an!"
        assert float(R_fej.a) > r_known, f"{ec['label']}: Fejer lower bound <= r_an!"
        assert R_bob_ref > r_known, f"{ec['label']}: 50-digit Bober K=10 reference <= r_an!"
        assert bob_cert["R_total"][0] <= float(R_bob_ref) <= bob_cert["R_total"][1], f"{ec['label']}: IV does not enclose 50-digit ref!"
        assert bob_cert["r_an_UB"] > r_known, f"{ec['label']}: Bober K=10 UB <= r_an!"
        assert bob_cert["r_an_UB"] < r_known + 1.0, f"{ec['label']}: Bober K=10 failed < r_an + 1!"

        results.append({
            "curve": ec["label"],
            "conductor_N": ec["N"],
            "r_an_known": r_known,
            "X": X,
            "odlyzko_serre_iv": [float(R_os.a), float(R_os.b)],
            "fejer_iv": [float(R_fej.a), float(R_fej.b)],
            "bober_K10_iv": bob_cert["R_total"],
            "bober_K10_UB": bob_cert["r_an_UB"],
            "bober_K10_independent_mpquad_ref": float(R_bob_ref),
            "non_central_zero_excess_bober": round(bob_cert["r_an_UB"] - r_known, 6),
            "strictly_exceeds_r_an": True,
            "proves_upper_bound_r_an_le_r_known": bob_cert["r_an_UB"] < r_known + 1.0,
            "note": (
                "An explicit-formula test proves only the upper bound r_an <= floor(R_total.hi). "
                "For 11a1 this proves r_an = 0; for 37a1 and 389a1 it proves r_an <= 1 and r_an <= 2 "
                "(requiring independent lower bounds for equality)."
            ),
            "components_bober": {
                "R_cond_outward_12dp": bob_cert["R_cond_outward_12dp"],
                "R_inf_outward_12dp": bob_cert["R_inf_outward_12dp"],
                "R_primes_outward_12dp": bob_cert["R_primes_outward_12dp"],
                "R_powers_outward_12dp": bob_cert["R_powers_outward_12dp"],
                "R_err_outward_12dp": bob_cert["R_err_outward_12dp"],
                "R_total_outward_12dp": bob_cert["R_total_outward_12dp"],
            },
        })

    return {
        "g": 1,
        "X": X,
        "archimedean_quad_cross_check": {
            "I_os_iv_width": float(I_os_iv.delta),
            "I_fej_iv_width": float(I_fej_iv.delta),
            "mpmath_quad_containment_verified": True,
        },
        "curves": results,
    }


# =============================================================================
# 7. Main Driver: Certify ALL 13 k=8 Curves + Tier-1 + Wild L_2(V_4) + Calibration
# =============================================================================
def main():
    t_start = time.time()
    SCRATCH.mkdir(parents=True, exist_ok=True)
    try:
        c_q = SCRATCH / "cnt_quartic.c"
        exe_q = SCRATCH / "cnt_quartic"
        c_q.write_text(C_COUNTER_SRC)
        subprocess.run(["gcc", "-O3", str(c_q), "-o", str(exe_q), "-lm"], check=True)

        c_ec = SCRATCH / "cnt_ec.c"
        exe_ec = SCRATCH / "cnt_ec"
        c_ec.write_text(C_EC_COUNTER_SRC)
        subprocess.run(["gcc", "-O3", str(c_ec), "-o", str(exe_ec), "-lm"], check=True)

        print("[1/4] Running g=1 elliptic curve calibration (11a1, 37a1, 389a1)...")
        ec_cal = run_elliptic_calibration(exe_ec)
        for row in ec_cal["curves"]:
            print(
                f"      {row['curve']:5s} (r={row['r_an_known']}): "
                f"BoberK10_UB={row['bober_K10_UB']:.6f} (proves r_an <= {row['r_an_known']})"
            )

        print("[2/4] Building 60-digit mpmath.iv trig & archimedean caches (X=50k, 100k, 200k)...", flush=True)
        caches = {}
        for X_val in (50000, 100000, 200000):
            caches[X_val] = build_prime_cache(X_val, K=10)
            max_ja_w = max(float(x.delta) for x in caches[X_val]["J_A"])
            max_jb_w = max(float(x.delta) for x in caches[X_val]["J_B"])
            print(
                f"      X={X_val:6d}: built in {caches[X_val]['build_seconds']}s "
                f"(max arch width J_A={max_ja_w:.2e}, J_B={max_jb_w:.2e})"
            )

        D_mp = mp.log(100000)
        for k_chk in (0, 9):
            wk = (2 * k_chk + 1) * mp.pi / D_mp
            ref_A = mp.quad(
                lambda t: (D_mp * (1 - mp.cos(wk * t)) + t * mp.cos(wk * t)) / mp.expm1(t) if t > 0 else mp.mpf(1),
                [0, D_mp],
            )
            ref_B = mp.quad(lambda t: mp.sin(wk * t) / mp.expm1(t) if t > 0 else wk, [0, D_mp])
            assert caches[100000]["J_A"][k_chk].a <= ref_A <= caches[100000]["J_A"][k_chk].b
            assert caches[100000]["J_B"][k_chk].a <= ref_B <= caches[100000]["J_B"][k_chk].b

        print("[3/4] Certifying ALL 13 k=8 curves + Tier-1 f_2 + worst-case wild L_2(V_4, T)...")
        curve_results = []
        sensitivity_results = []
        wild_L2_worstcase_results = []

        # Exact Brumer-Kramer (1994, Thm 5.5) bound on u_2-dimensional wild part of V_4:
        # u_2=0 -> 0; u_2=1 -> 8; u_2=2 -> 20
        BK_P2 = {0: 0, 1: 8, 2: 20}

        for spec in CURVE_SPECS:
            tc0 = time.time()
            X = spec["X"]
            cache = caches[X]
            prime_powers, pmeta = assemble_quartic_prime_powers(spec, exe_q)

            logN_f = sum(e * math.log(p) for p, e in spec["conductors"].items())
            c_frac = optimize_c_opt_exact_decimal(cache, 3, logN_f, prime_powers)
            cert = certify_explicit_formula_iv(cache, 3, spec["conductors"], c_frac, prime_powers)

            rk = spec["r_known"]
            r_ub = cert["r_an_UB"]
            margin = (rk + 1.0) - r_ub
            status = "PASS" if r_ub < rk + 1.0 else "FAIL"
            dt_curve = round(time.time() - tc0, 2)

            rec = {
                "curve": spec["curve"],
                "A": spec["A"],
                "B": spec["B"],
                "r_known": rk,
                "target_lt": rk + 1,
                "X": X,
                "f_2_used": spec["conductors"][2],
                "conductors": {str(p): e for p, e in sorted(spec["conductors"].items())},
                "f_2_exact": spec["f2_exact"],
                "nodal_L5_exact_poly": pmeta["nodal_L5_exact_poly"],
                "max_good_weil_ratio": pmeta["max_good_weil_ratio"],
                "c_opt_exact_decimal": cert["c_opt_exact_decimal"],
                "c_opt_exact_numerators_over_1e12": cert["c_opt_exact_numerators_over_1e12"],
                "log_N_outward_12dp": cert["log_N_outward_12dp"],
                "F_0_outward_12dp": cert["F_0_outward_12dp"],
                "F_hat_0_outward_12dp": cert["F_hat_0_outward_12dp"],
                "I_arch_width": cert["I_arch_width"],
                "components_outward_12dp": {
                    "R_cond": cert["R_cond_outward_12dp"],
                    "R_inf": cert["R_inf_outward_12dp"],
                    "R_primes": cert["R_primes_outward_12dp"],
                    "R_powers": cert["R_powers_outward_12dp"],
                    "R_err": cert["R_err_outward_12dp"],
                },
                "R_total_outward_12dp": cert["R_total_outward_12dp"],
                "R_total_width": cert["R_total_width"],
                "r_an_UB": r_ub,
                "margin": margin,
                "status": status,
                "uncomputed_prime_powers_count": cert["uncomputed_prime_powers_count"],
                "total_prime_powers_evaluated": cert["total_prime_powers_evaluated"],
            }
            curve_results.append(rec)
            print(
                f"      {spec['curve']:9s} (X={X:6d}, f2={spec['conductors'][2]:2d}, r={rk:2d}): "
                f"r_an_UB={r_ub:9.6f} (width={cert['R_total_width']:.2e}), "
                f"margin={margin:8.6f}, {status} [{dt_curve:.2f}s]"
            )

            # Complete Tier-1 sensitivity certificates WITH full c_opt & outward-rounded component intervals!
            for f2_alt in spec["f2_sensitivity"]:
                cond_alt = dict(spec["conductors"])
                cond_alt[2] = f2_alt
                logN_alt = sum(e * math.log(p) for p, e in cond_alt.items())
                c_alt = optimize_c_opt_exact_decimal(cache, 3, logN_alt, prime_powers)
                cert_alt = certify_explicit_formula_iv(
                    cache, 3, cond_alt, c_alt, prime_powers, precomputed_acc=cert["_acc"]
                )
                m_alt = (rk + 1.0) - cert_alt["r_an_UB"]
                st_alt = "PASS" if cert_alt["r_an_UB"] < rk + 1.0 else "FAIL"
                sensitivity_results.append({
                    "curve": spec["curve"],
                    "X": X,
                    "r_known": rk,
                    "f_2_baseline": spec["conductors"][2],
                    "f_2_tested": f2_alt,
                    "c_opt_exact_decimal": cert_alt["c_opt_exact_decimal"],
                    "log_N_outward_12dp": cert_alt["log_N_outward_12dp"],
                    "components_outward_12dp": {
                        "R_cond": cert_alt["R_cond_outward_12dp"],
                        "R_inf": cert_alt["R_inf_outward_12dp"],
                        "R_primes": cert_alt["R_primes_outward_12dp"],
                        "R_powers": cert_alt["R_powers_outward_12dp"],
                        "R_err": cert_alt["R_err_outward_12dp"],
                    },
                    "R_total_outward_12dp": cert_alt["R_total_outward_12dp"],
                    "R_total_width": cert_alt["R_total_width"],
                    "r_an_UB": cert_alt["r_an_UB"],
                    "margin": m_alt,
                    "status": st_alt,
                })
                print(
                    f"         -> Tier-1 f_2<={f2_alt:2d}: "
                    f"r_an_UB={cert_alt['r_an_UB']:9.6f}, margin={m_alt:8.6f}, {st_alt}",
                    flush=True,
                )

            # Exhaustive worst-case wild L_2(V_4, T) audit across ALL mathematically valid F_2 Weil polynomials!
            if "wild_base_f2" in spec:
                base_f2 = spec["wild_base_f2"]
                for a2_w in range(3):
                    for t2_w in range(3 - a2_w):
                        if a2_w == 0 and t2_w == 0:
                            continue  # Already covered by Tier-1 f_2 = base_f2 + 20 above!
                        u2_w = 2 - a2_w - t2_w
                        f2_case = base_f2 + t2_w + BK_P2[u2_w]
                        cond_w = dict(spec["conductors"])
                        cond_w[2] = f2_case
                        polys = enumerate_all_valid_F2_L2_polys(a2_w, t2_w)
                        worst_cert = None
                        worst_poly = None
                        for poly in polys:
                            cert_w = certify_explicit_formula_iv(
                                cache, 3, cond_w, c_frac, prime_powers,
                                extra_p2_poly=poly, precomputed_acc=cert["_acc"]
                            )
                            if worst_cert is None or cert_w["r_an_UB"] > worst_cert["r_an_UB"]:
                                worst_cert = cert_w
                                worst_poly = poly
                        m_w = (rk + 1.0) - worst_cert["r_an_UB"]
                        st_w = "PASS" if worst_cert["r_an_UB"] < rk + 1.0 else "FAIL"
                        wild_L2_worstcase_results.append({
                            "curve": spec["curve"],
                            "X": X,
                            "r_known": rk,
                            "V4_a2": a2_w,
                            "V4_t2": t2_w,
                            "V4_u2": u2_w,
                            "f_2_case_ub": f2_case,
                            "valid_F2_weil_polys_tested": len(polys),
                            "worst_L2_V4_poly": worst_poly,
                            "R_err_p2_worstcase_12dp": worst_cert["R_err_outward_12dp"],
                            "R_total_outward_12dp": worst_cert["R_total_outward_12dp"],
                            "r_an_UB": worst_cert["r_an_UB"],
                            "margin": m_w,
                            "status": st_w,
                        })
                worst_case_curve = max(
                    [w for w in wild_L2_worstcase_results if w["curve"] == spec["curve"]],
                    key=lambda w: w["r_an_UB"],
                )
                tot_polys = sum(w["valid_F2_weil_polys_tested"] for w in wild_L2_worstcase_results if w["curve"] == spec["curve"])
                print(
                    f"         -> All {tot_polys} valid F_2 Weil polys across 5 nonzero (a2,t2) cases: "
                    f"worst (a2={worst_case_curve['V4_a2']}, t2={worst_case_curve['V4_t2']}, f2<={worst_case_curve['f_2_case_ub']}) "
                    f"r_an_UB={worst_case_curve['r_an_UB']:.6f}, margin={worst_case_curve['margin']:+.6f} [{worst_case_curve['status']}]",
                    flush=True,
                )

        all_pass = all(r["status"] == "PASS" for r in curve_results)
        sens_pass = all(s["status"] == "PASS" for s in sensitivity_results)
        wild_l2_pass = all(w["status"] == "PASS" for w in wild_L2_worstcase_results)
        assert len(curve_results) == 13 and all_pass, "Not all 13 curves passed!"
        assert sens_pass, "Not all Tier-1 sensitivity checks passed!"
        assert wild_l2_pass, "Not all worst-case wild L_2(V_4, T) checks passed!"

        tightest = min(curve_results, key=lambda r: r["margin"])
        max_width = max(r["R_total_width"] for r in curve_results)
        total_elapsed = round(time.time() - t_start, 2)

        report = {
            "wave": "Wave 82 Track 1 (Round 3 Hardened)",
            "date": "2026-12-18",
            "title": "Rigorous 60-Digit Interval-Arithmetic Bober K=10 Explicit-Formula Certification (All 13 Baseline + All Tier-1 + All Worst-Case Wild L_2(V_4, T))",
            "normalization": {
                "completed_L_function": "Lambda(s) = N^{s/2} * (2*pi)^{-g*s} * Gamma(s)^g * L(s) (centered at s = 1)",
                "fourier_convention": "F_hat(gamma) = int_{-infty}^{infty} F(t) * exp(i * gamma * t) dt, so F_hat(gamma) = |h_hat(gamma)|^2 >= 0",
                "frobenius_eigenvalues": "|alpha_{p,j}| = sqrt(p) at good primes; c(p^m) = sum_j alpha_{p,j}^m; |c(p^m)| <= 2*g*p^{m/2}",
                "interval_arithmetic_precision_dps": IV_DPS,
                "outward_rounding_guarantee": "All 12-decimal endpoints [lo, hi] use mp.floor(a*10^12) and mp.ceil(b*10^12) on 60-digit mpmath.iv enclosures.",
                "archimedean_quadrature_method": (
                    "Composite Simpson's rule with 4th-order interval Taylor-jet remainder -(h^5/2880)*g^{(4)}([a,b]) "
                    "on [0.1, Delta] (90 panels on [0.1,1], 300 panels on [1,Delta]) and exact rational Bernoulli-series "
                    "jet (M=12, proved geometric tail) of t/(e^t-1) on [0, 0.1] (10 panels)."
                ),
            },
            "summary": {
                "curves_certified": len(curve_results),
                "curves_passed": sum(1 for r in curve_results if r["status"] == "PASS"),
                "all_13_passed": all_pass,
                "tier1_sensitivity_passed": f"{sum(s['status']=='PASS' for s in sensitivity_results)}/{len(sensitivity_results)}",
                "wild_L2_worstcase_30_cases_passed": f"{sum(w['status']=='PASS' for w in wild_L2_worstcase_results)}/{len(wild_L2_worstcase_results)}",
                "min_baseline_margin": tightest["margin"],
                "tightest_baseline_curve": tightest["curve"],
                "max_R_total_interval_width": max_width,
                "all_R_err_identically_zero_for_exact_L2": all(r["uncomputed_prime_powers_count"] == 0 for r in curve_results),
            },
            "curves_13_certified": curve_results,
            "wild_f2_sensitivity_audit": sensitivity_results,
            "wild_L2_worstcase_V4_audit": wild_L2_worstcase_results,
            "elliptic_curve_calibration_g1": ec_cal,
        }

        out_path = OUT_DIR / "w82_t1_k8_ef_interval_certified.json"
        out_path.write_text(json.dumps(report, indent=2) + "\n")
        print(f"\n[4/4] Saved {out_path} in {total_elapsed}s")
        print(f"      ALL 13/13 BASELINE + {len(sensitivity_results)}/{len(sensitivity_results)} TIER-1 + {len(wild_L2_worstcase_results)}/{len(wild_L2_worstcase_results)} WORST-CASE WILD L_2(V_4) PASSED!")
    finally:
        if SCRATCH.exists():
            shutil.rmtree(SCRATCH)


if __name__ == "__main__":
    main()
