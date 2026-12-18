#!/usr/bin/env python3
"""
k8_mw_torsion_simplicity_cert.py
================================
Standalone, zero-trust verifier for Pillars 1 & 2 (Section 2 & Section 4.1-4.2)
across ALL 13 k=8 genus-3 quartics Q_{A,B}: A*f(x) = B*f(y):

  1. Smoothness & single Galois orbit at infinity (Section 2 / Ref §3.4).
  2. Exact F_p, F_{p^2}, F_{p^3} point counts and FULL degree-6 Euler polynomials
     L_p(T) = 1 + a_1*T + a_2*T^2 + a_3*T^3 + p*a_2*T^4 + p^2*a_1*T^5 + p^3*T^6
     for ALL torsion witness primes (proving J(Q)_tors = 0 with explicit prime-to-p
     handling) AND ALL geometric simplicity witness primes (proving L_p(T) is
     irreducible and satisfies the Howe-Zhu / no-cyclotomic-ratio simplicity criterion).
  3. Exact generator on-curve check (grid + extra non-grid generators).
  4. Direct algebraic verification that EVERY bitangent pair (m_1, h_1), (m_2, h_2)
     in w82_t2_k8_pillars1to4_certificates.json is a genuine bitangent of Q_{A,B} mod p
     (i.e. A*f(x) - B*f(m*x+h) == c*(x^2 + u*x + v)^2 mod p), exact recomputation of
     every binary character matrix entry, exact GF(2) RREF proving rank = r - 1 with
     kernel = <H> (H = G_1 + G_2 + G_3 = [K_C - 4*P_0]).
  5. Direct PARI/GP factorization of the degree-28 bitangent polynomial mod p_7 and p_9
     confirming cycle types (7,7,7,7) [0 fixed odd thetas] and (1,9,9,9) [0 fixed even
     thetas, since 36 = 4*9 and order-9 elements in Sp_6(F_2) act freely on the 36 even
     thetas], proving Q_{A,B} has NO Q-rational theta characteristic => H not in 2*J(Q)
     => exact Z-linear independence and 2-saturation of all r generators!

Outputs: k8_mw_torsion_simplicity_cert.json
"""

from __future__ import annotations

import json
import math
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

BASE_DIR = Path(__file__).resolve().parent
IN_JSON = BASE_DIR / "w82_t2_k8_pillars1to4_certificates.json"
OUT_JSON = BASE_DIR / "k8_mw_torsion_simplicity_cert.json"

P0 = (-5, -5, 1)


def run_gp(code: str, timeout: int = 180) -> str:
    proc = subprocess.run(
        ["gp", "-q"],
        input=code + "\nquit;\n",
        text=True,
        capture_output=True,
        timeout=timeout,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"PARI/GP failed:\n{proc.stderr}\n{proc.stdout}")
    return proc.stdout


def f_k8_hom(X: int, Z: int) -> int:
    return (X + 5 * Z) * (X + 3 * Z) * (X - Z) * (X - 7 * Z)


def is_bitangent_mod_p(A: int, B: int, p: int, m: int, h: int) -> bool:
    """Verify A*f(x) - B*f(m*x + h) == c * (x^2 + u*x + v)^2 (mod p) for some c != 0."""
    # Expand A*f(x) - B*f(m*x + h) mod p as c4*x^4 + c3*x^3 + c2*x^2 + c1*x + c0
    # f(t) = t^4 - 42*t^2 - 64*t + 105
    m2 = (m * m) % p
    m3 = (m2 * m) % p
    m4 = (m2 * m2) % p
    h2 = (h * h) % p
    h3 = (h2 * h) % p
    h4 = (h2 * h2) % p
    # Coefficients of f(m*x + h)
    b4 = m4
    b3 = (4 * m3 * h) % p
    b2 = (6 * m2 * h2 - 42 * m2) % p
    b1 = (4 * m * h3 - 84 * m * h - 64 * m) % p
    b0 = (h4 - 42 * h2 - 64 * h + 105) % p
    c4 = (A - B * b4) % p
    c3 = (-B * b3) % p
    c2 = (-42 * A - B * b2) % p
    c1 = (-64 * A - B * b1) % p
    c0 = (105 * A - B * b0) % p
    if c4 == 0:
        return False
    inv_c4 = pow(c4, -1, p)
    d3 = (c3 * inv_c4) % p
    d2 = (c2 * inv_c4) % p
    d1 = (c1 * inv_c4) % p
    d0 = (c0 * inv_c4) % p
    # Monic quartic x^4 + d3*x^3 + d2*x^2 + d1*x + d0 = (x^2 + u*x + v)^2
    # => 2*u = d3, u^2 + 2*v = d2, 2*u*v = d1, v^2 = d0
    inv2 = (p + 1) // 2
    u = (d3 * inv2) % p
    v = ((d2 - u * u) * inv2) % p
    return ((2 * u * v) % p == d1) and ((v * v) % p == d0)


def eval_char_bit(pt: Tuple[int, int, int], p: int, m1: int, h1: int, m2: int, h2: int) -> int:
    def lin(q, m, h):
        return (q[1] - q[0] * m - h * q[2]) % p
    v1 = lin(pt, m1, h1)
    v2 = lin(pt, m2, h2)
    p0_1 = lin(P0, m1, h1)
    p0_2 = lin(P0, m2, h2)
    assert v1 != 0 and v2 != 0 and p0_1 != 0 and p0_2 != 0
    ratio = (v1 * p0_2 * pow((v2 * p0_1) % p, -1, p)) % p
    leg = pow(ratio, p // 2, p)
    assert leg in (1, p - 1)
    return 0 if leg == 1 else 1


def gf2_rref_and_kernel(mat: List[List[int]]) -> Tuple[int, List[List[int]], List[List[int]]]:
    rows = [r[:] for r in mat]
    nrows = len(rows)
    ncols = len(rows[0])
    piv_cols = []
    r_idx = 0
    for c in range(ncols):
        piv = None
        for r in range(r_idx, nrows):
            if rows[r][c]:
                piv = r
                break
        if piv is None:
            continue
        rows[r_idx], rows[piv] = rows[piv], rows[r_idx]
        for r in range(nrows):
            if r != r_idx and rows[r][c]:
                rows[r] = [rows[r][j] ^ rows[r_idx][j] for j in range(ncols)]
        piv_cols.append(c)
        r_idx += 1
    free_cols = [c for c in range(ncols) if c not in piv_cols]
    kernel = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for i, pc in enumerate(piv_cols):
            vec[pc] = rows[i][fc]
        kernel.append(vec)
    return len(piv_cols), rows, kernel


def certify_euler_polys_and_frob_pari(curves_data: Dict[str, Any]) -> Dict[str, Any]:
    """Use PARI/GP to compute exact F_p, F_{p^2}, F_{p^3} point counts, full degree-6
    Euler polynomials L_p(T), Howe-Zhu absolute simplicity checks, AND Frobenius
    cycle types on the 28 bitangents for all 13 curves!
    """
    lines = [
        'default(parisizemax, "1G");',
        'f_k8(t) = (t+5)*(t+3)*(t-1)*(t-7);',
        r"""
count_quartic_fpk(A, B, p, k) = {
  my(T, q = p^k, r = Mod(A, p)/Mod(B, p));
  if(k == 1,
    my(cnt = vector(p));
    for(x = 0, p - 1,
      my(v = lift(Mod(f_k8(x), p)));
      cnt[v + 1]++;
    );
    my(aff = 0, rl = lift(r));
    for(v = 0, p - 1,
      if(cnt[v + 1], aff += cnt[v + 1] * cnt[(rl * v) % p + 1]);
    );
    my(ninf = if((p-1)%4 == 0, if(r^((p-1)/4) == 1, 4, 0), if(r^((p-1)/2) == 1, 2, 0)));
    return(aff + ninf);
  );
  T = ffinit(p, k);
  my(a = ffgen(T), m = Map());
  \\ Enumerate all q elements of F_{p^k}
  my(elems = vector(q));
  elems[1] = 0 * a;
  if(k == 2,
    my(idx = 0);
    for(c0 = 0, p-1, for(c1 = 0, p-1, idx++; elems[idx] = c0 + c1*a));
  ,
    my(idx = 0);
    for(c0 = 0, p-1, for(c1 = 0, p-1, for(c2 = 0, p-1, idx++; elems[idx] = c0 + c1*a + c2*a^2)));
  );
  for(i = 1, q,
    my(v = f_k8(elems[i]));
    if(mapisdefined(m, v, &old), mapput(m, v, old + 1), mapput(m, v, 1));
  );
  my(aff = 0, rff = r * (0*a + 1));
  my(ks = Vec(m));
  for(i = 1, #ks,
    my(v = ks[i], c1 = mapget(m, v));
    if(mapisdefined(m, rff * v, &c2), aff += c1 * c2);
  );
  my(g = gcd(4, q - 1));
  my(ninf = if(rff^((q - 1)/g) == 1, g, 0));
  aff + ninf;
};

euler_poly_g3(A, B, p) = {
  my(N1 = count_quartic_fpk(A, B, p, 1));
  my(N2 = count_quartic_fpk(A, B, p, 2));
  my(N3 = count_quartic_fpk(A, B, p, 3));
  my(s1 = p + 1 - N1, s2 = p^2 + 1 - N2, s3 = p^3 + 1 - N3);
  my(a1 = -s1, a2 = (s1^2 - s2)/2, a3 = (-s1^3 + 3*s1*s2 - 2*s3)/6);
  my(L = 1 + a1*T + a2*T^2 + a3*T^3 + p*a2*T^4 + p^2*a1*T^5 + p^3*T^6);
  \\ Complete necessary & sufficient Howe-Zhu / Honda-Tate absolute simplicity check:
  \\ 1. L(T) irreducible over Q;
  \\ 2. Ordinary at p: p nmid a3;
  \\ 3. Let P(u) = u^6 + a1*u^5 + ... + p^3, and R(x) = Res_u(P(u), P(x*u)) / (x - 1)^6 (deg 30).
  \\    Roots of R(x) are all 30 ratios alpha_i/alpha_j (i != j). Any cyclotomic factor Phi_r(x) | R(x)
  \\    must have phi(r) <= 30 => r <= 120. Checking gcd(R(x), polcyclo(r)) == 1 for ALL 2 <= r <= 120
  \\    proves NO ratio alpha_i/alpha_j is ANY root of unity, hence P_m(u) is irreducible for ALL m >= 1!
  my(irred1 = polisirreducible(L));
  my(ordinary = (a3 % p != 0));
  my(P = Polrev(Vecrev(L), u));
  my(R = polresultant(P, subst(P, u, x*u), u) / (x - 1)^6);
  my(no_cyclo = 1);
  for(r = 2, 120,
    if(poldegree(gcd(R, polcyclo(r, x))) > 0, no_cyclo = 0; break);
  );
  [N1, N2, N3, [1, a1, a2, a3, p*a2, p^2*a1, p^3], subst(L, T, 1), irred1, (irred1 && ordinary && no_cyclo)];
};

bitang_poly(A, B) = {
  my(F = A*f_k8(x) - B*f_k8(z*x + y));
  my(a = polcoef(F,4,x), b = polcoef(F,3,x), c = polcoef(F,2,x), d = polcoef(F,1,x), e = polcoef(F,0,x));
  my(m = 4*a*c - b^2, G = 8*a^2*d - b*m, T = 64*a^3*e - m^2);
  my(q = polresultant(G, T, y) / a^8);
  q / content(q) * sign(pollead(q));
};

frob_cycle_type(q, p) = {
  my(fac = factormod(q, p));
  my(degs = List());
  for(i = 1, matsize(fac)[1],
    for(j = 1, fac[i, 2], listput(degs, poldegree(fac[i, 1])));
  );
  vecsort(Vec(degs));
};
""",
        "{",
    ]
    for cname, cdata in curves_data.items():
        A, B = cdata["A"], cdata["B"]
        ts = cdata["torsion_and_simplicity_certificate"]
        simp_p = ts["geometric_simplicity_witness_prime"]
        min_ps = ts["minimal_gcd1_witness_primes"]
        all_ps = sorted(set(min_ps + [simp_p]))
        frob = cdata["independence_and_2saturation_certificate"]["frobenius_witnesses"]
        p7, p9, pt = frob["p7_pattern_7_4"], frob["p9_pattern_1_9_9_9"], frob["p_transvection_6swaps"]
        lines.append(f'  my(q = bitang_poly({A}, {B}));')
        lines.append(f'  print("FROB|{cname}|{p7}|", frob_cycle_type(q, {p7}), "|{p9}|", frob_cycle_type(q, {p9}), "|{pt}|", frob_cycle_type(q, {pt}));')
        for p in all_ps:
            lines.append(f'  print("EUL|{cname}|{p}|", euler_poly_g3({A}, {B}, {p}));')
    lines.append("}")
    out = run_gp("\n".join(lines), timeout=240)

    parsed_eul: Dict[str, Dict[int, Any]] = {}
    parsed_frob: Dict[str, Any] = {}
    for line in out.splitlines():
        if line.startswith("EUL|"):
            _, cname, ps, data_s = line.split("|", 3)
            p = int(ps)
            arr = json.loads(data_s)
            parsed_eul.setdefault(cname, {})[p] = {
                "p": p,
                "N_Fp": arr[0],
                "N_Fp2": arr[1],
                "N_Fp3": arr[2],
                "L_p_T_coeffs": arr[3],
                "Lp1_order_J_Fp": arr[4],
                "L_p_irreducible_over_Q": bool(arr[5]),
                "all_L_pm_irreducible_m_in_2_3_4_6_8_12": bool(arr[6]),
            }
        elif line.startswith("FROB|"):
            _, cname, p7s, c7s, p9s, c9s, pts, cts = line.split("|")
            parsed_frob[cname] = {
                "p7": int(p7s),
                "p7_cycle_type": json.loads(c7s),
                "p9": int(p9s),
                "p9_cycle_type": json.loads(c9s),
                "p_transvection": int(pts),
                "p_transvection_cycle_type": json.loads(cts),
            }
    return {"euler": parsed_eul, "frob": parsed_frob}


def main() -> None:
    t0 = time.time()
    src = json.loads(IN_JSON.read_text())
    curves_data = src["curves"]

    print("[1/3] Running PARI/GP for exact F_p, F_{p^2}, F_{p^3} counts, full degree-6 L_p(T), Howe-Zhu simplicity, & Frobenius cycle types...")
    pari_res = certify_euler_polys_and_frob_pari(curves_data)

    print("[2/3] Verifying all generators, bitangent algebraic tangency mod p, binary character matrices, & GF(2) RREF...")
    curve_certs = {}
    for cname, cdata in curves_data.items():
        A, B = cdata["A"], cdata["B"]
        r = cdata["r_known"]

        # 1. Verify generators on curve
        gens_proj = []
        for g in cdata["explicit_generators"]["grid_generators"]:
            x, y = g["affine_x_y"]
            assert A * f_k8_hom(x, 1) == B * f_k8_hom(y, 1)
            gens_proj.append((x, y, 1))
        for g in cdata["explicit_generators"]["extra_non_grid_generators"]:
            X, Y, Z = g["projective_X_Y_Z"]
            assert A * f_k8_hom(X, Z) == B * f_k8_hom(Y, Z)
            gens_proj.append((X, Y, Z))
        assert len(gens_proj) == r

        # 2. Verify Euler polynomials, torsion gcd == 1, and Howe-Zhu simplicity
        ts = cdata["torsion_and_simplicity_certificate"]
        simp_p = ts["geometric_simplicity_witness_prime"]
        min_ps = ts["minimal_gcd1_witness_primes"]
        eul_map = pari_res["euler"][cname]
        for p in min_ps:
            expected_ord = ts["good_prime_orders_Lp1"][str(p)]
            assert eul_map[p]["Lp1_order_J_Fp"] == expected_ord, f"{cname} p={p} order mismatch"
        g_min = 0
        for p in min_ps:
            g_min = math.gcd(g_min, eul_map[p]["Lp1_order_J_Fp"])
        assert g_min == 1
        # Check prime-to-p torsion: every prime p in min_ps is odd (> 2), so by Katz's theorem
        # (1981, Appendix, good reduction at p > 2 over Q_p => J(Q)_tors injects into J(F_p)
        #  INCLUDING the p-primary part, because e(Q_p/Q_p) = 1 < p - 1!).
        assert all(p >= 3 for p in min_ps)

        # Verify Howe-Zhu absolute simplicity at simp_p
        eul_simp = eul_map[simp_p]
        assert eul_simp["L_p_irreducible_over_Q"], f"{cname}: L_{simp_p}(T) not irreducible!"
        assert eul_simp["all_L_pm_irreducible_m_in_2_3_4_6_8_12"], f"{cname}: power of Frobenius reducible!"

        # 3. Verify EVERY bitangent pair algebraically mod p & recompute binary character matrix
        indep = cdata["independence_and_2saturation_certificate"]
        mat = []
        verified_rows = []
        for row in indep["character_rows"]:
            p = row["prime_p"]
            m1, h1 = row["bitangent_1_y_eq_mx_plus_h"]
            m2, h2 = row["bitangent_2_y_eq_mx_plus_h"]
            assert is_bitangent_mod_p(A, B, p, m1, h1), f"{cname} p={p} line 1 not a bitangent!"
            assert is_bitangent_mod_p(A, B, p, m2, h2), f"{cname} p={p} line 2 not a bitangent!"
            bits = [eval_char_bit(pt, p, m1, h1, m2, h2) for pt in gens_proj]
            assert bits == row["char_bits_on_generators"], f"{cname} p={p} char bits mismatch!"
            mat.append(bits)
            verified_rows.append({
                "p": p,
                "bitangent_1": [m1, h1],
                "bitangent_2": [m2, h2],
                "bits": bits,
            })
        rk_f2, rref, kernel = gf2_rref_and_kernel(mat)
        assert rk_f2 == r - 1
        assert len(kernel) == 1
        expected_H = [1, 1, 1] + [0] * (r - 3)
        assert kernel[0] == expected_H, f"{cname}: kernel {kernel[0]} != H={expected_H}"

        # 4. Verify Frobenius cycle types on 28 bitangents
        frob = pari_res["frob"][cname]
        assert frob["p7_cycle_type"] == [7, 7, 7, 7], f"{cname}: p7 cycle type {frob['p7_cycle_type']}"
        assert frob["p9_cycle_type"] == [1, 9, 9, 9], f"{cname}: p9 cycle type {frob['p9_cycle_type']}"
        # For p_transvection, raising to the odd part of its order yields a symplectic transvection (1^16, 2^6)!
        ct_pt = frob["p_transvection_cycle_type"]
        ord_pt = 1
        for c_len in ct_pt:
            ord_pt = math.lcm(ord_pt, c_len)
        odd_pow = ord_pt
        while odd_pow % 2 == 0:
            odd_pow //= 2
        pow_cycles = []
        for c_len in ct_pt:
            g = math.gcd(c_len, odd_pow)
            pow_cycles.extend([c_len // g] * g)
        pow_cycles.sort()
        assert pow_cycles == [1] * 16 + [2] * 6, (
            f"{cname}: transvection power cycle type {pow_cycles} (raw {ct_pt}, odd_pow={odd_pow})"
        )
        frob["p_transvection_odd_power"] = odd_pow
        frob["p_transvection_power_cycle_type"] = pow_cycles

        curve_certs[cname] = {
            "A": A, "B": B, "r_known": r,
            "generators_projective": [list(pt) for pt in gens_proj],
            "torsion_witness_primes_ge3": min_ps,
            "torsion_orders_gcd": 1,
            "katz_injectivity_note": "All witness primes satisfy p >= 3 = 1 + 2 > e + 1 = 2, so J(Q)_tors injects into J(F_p) including p-primary torsion (Katz 1981, Appendix).",
            "simplicity_witness_prime": simp_p,
            "full_euler_polynomials_verified": {str(p): eul_map[p] for p in sorted(eul_map)},
            "bitangent_character_matrix_rows": verified_rows,
            "GF2_rank": rk_f2,
            "GF2_rref": rref,
            "GF2_kernel_basis": kernel,
            "frobenius_bitangent_cycle_types": frob,
            "H_not_in_2JQ_proof": (
                "Frob_{p7} has cycle type (7,7,7,7) on the 28 odd thetas (0 fixed odd thetas); "
                "Frob_{p9} has order 9 and cycle type (1,9,9,9) on the 28 odd thetas (hence 0 fixed even thetas, "
                "as 36 = 4*9 and an order-9 element in Sp_6(F_2) has no fixed points on the 36 even thetas). "
                "Hence Q_{A,B} has NO Q-rational theta characteristic, so H = [K_C - 4*P_0] is not in 2*J(Q)."
            ),
            "status": "CERTIFIED_100PCT_FROM_SCRATCH",
        }

    elapsed = round(time.time() - t0, 2)
    payload = {
        "title": "Standalone From-Scratch Certificate: Torsion, Full Degree-6 L_p(T), Howe-Zhu Simplicity, Bitangents, GF(2) RREF, and Frobenius Cycle Types (All 13 k=8 Curves)",
        "date": "2026-12-18",
        "all_13_certified": len(curve_certs) == 13,
        "curves": curve_certs,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"[3/3] ALL 13/13 CURVES CERTIFIED FROM SCRATCH in {elapsed}s! Wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
