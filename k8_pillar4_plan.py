#!/usr/bin/env python3
"""
k8_pillar4_plan.py (v2 — Minimal-Subset + Shared-Spine + Real-Arch Optimizer)
=============================================================================
Builds the ultra-compact y-projection (B*f(y) = A*f(x)) shared-segment plan for
ALL 13 k=8 curves, finding the MINIMUM-COST subset of branch-point orbits whose
closed cycles generate ALL of Lambda^+ = Lambda cap R^3 with exact index 1
(verified via SNF = [1, 1, 1] against the 55-digit dual-projection period matrix!).

Writes exact C-readable plan files plans/k8_plan_Q_{A}_{B}.txt!
"""
import itertools
import json
from pathlib import Path
BASE_DIR = Path(__file__).resolve().parent
import math
from fractions import Fraction
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp


def eval_f(z):
    return (((z * z - 42.0) * z - 64.0) * z + 105.0)


def eval_fp(z):
    return ((4.0 * z * z - 84.0) * z - 64.0)


def snap_q(x, denom=8):
    return Fraction(int(round(x * denom)), denom)


def snap_gq(z, denom=8):
    return (snap_q(z.real, denom), snap_q(z.imag, denom))


def gq_to_c(gq):
    return complex(float(gq[0]), float(gq[1]))


def track_4_roots(lam, t0, t1, z_init):
    dt_tot = t1 - t0
    zs = [complex(z) for z in z_init]
    if abs(dt_tot) == 0.0:
        return zs
    s = 0.0
    ds = 0.25
    while s < 1.0:
        ds_try = min(ds, 1.0 - s)
        t_cur = t0 + s * dt_tot
        t_new = t0 + (s + ds_try) * dt_tot
        rhs = lam * eval_f(t_new)
        dt = ds_try * dt_tot
        dft = lam * eval_fp(t_cur)
        z_new = []
        ok = True
        for z in zs:
            dfz = eval_fp(z)
            if abs(dfz) < 1e-11:
                ok = False; break
            zp = z + dt * dft / dfz
            for _ in range(6):
                val = eval_f(zp) - rhs
                der = eval_fp(zp)
                if abs(der) < 1e-14:
                    ok = False; break
                step = val / der
                zp -= step
                if abs(step) < 1e-13 * (1.0 + abs(zp)):
                    break
            if not ok or abs(eval_f(zp) - rhs) > 1e-8 * (1.0 + abs(rhs)):
                ok = False; break
            z_new.append(zp)
        if ok:
            min_sep = min(abs(z_new[i] - z_new[j]) for i in range(4) for j in range(i + 1, 4))
            max_move = max(abs(z_new[i] - zs[i]) for i in range(4))
            if max_move < 0.22 * min_sep:
                zs = z_new
                s += ds_try
                if max_move < 0.06 * min_sep:
                    ds = min(0.5, ds * 1.5)
                continue
        ds *= 0.5
        if ds < 1e-13:
            raise RuntimeError(f"Track4 failed near t={t0 + s*dt_tot}")
    return zs


def track_1_root(lam, t0, t1, z0):
    dt_tot = t1 - t0
    if abs(dt_tot) == 0.0:
        return z0, z0
    tm = 0.5 * (t0 + t1)
    def walk(ta, tb, za):
        d = tb - ta
        z = complex(za)
        s = 0.0
        ds = 0.25
        while s < 1.0:
            ds_try = min(ds, 1.0 - s)
            tc = ta + s * d
            tn = ta + (s + ds_try) * d
            rhs = lam * eval_f(tn)
            dfz = eval_fp(z)
            if abs(dfz) < 1e-11:
                ds *= 0.5; continue
            zp = z + (ds_try * d) * (lam * eval_fp(tc)) / dfz
            ok = True
            for _ in range(6):
                der = eval_fp(zp)
                if abs(der) < 1e-14:
                    ok = False; break
                step = (eval_f(zp) - rhs) / der
                zp -= step
                if abs(step) < 1e-13 * (1.0 + abs(zp)):
                    break
            if ok and abs(eval_f(zp) - rhs) < 1e-8 * (1.0 + abs(rhs)):
                roots_tn = np.roots([1.0, 0.0, -42.0, -64.0, 105.0 - rhs])
                sep = min(abs(roots_tn[i] - roots_tn[j]) for i in range(4) for j in range(i + 1, 4))
                if abs(zp - z) < 0.25 * sep:
                    z = zp
                    s += ds_try
                    if abs(zp - z) < 0.05 * sep:
                        ds = min(0.5, ds * 1.5)
                    continue
            ds *= 0.5
            if ds < 1e-13:
                raise RuntimeError(f"1-root track failed at {ta}->{tb}")
        return z
    zm = walk(t0, tm, z0)
    z1 = walk(tm, t1, zm)
    return zm, z1


def gl24_seg(A, B, ta, tb, z_start):
    lam = B / A
    nds, wts = np.polynomial.legendre.leggauss(24)
    tc, th = 0.5 * (ta + tb), 0.5 * (tb - ta)
    z_cur = complex(z_start)
    t_prev = ta
    I1 = I2 = I3 = 0j
    for nd, wt in zip(nds, wts):
        tv = tc + th * nd
        _, z_cur = track_1_root(lam, t_prev, tv, z_cur)
        t_prev = tv
        dfz = A * eval_fp(z_cur)
        w = wt * th
        I1 += w / dfz
        I2 += w * z_cur / dfz
        I3 += w * tv / dfz
    _, z_end = track_1_root(lam, t_prev, tb, z_cur)
    return np.array([I1, I2, I3]), z_end


def seg_work_cost(ga, gb, bpts):
    a, b = gq_to_c(ga), gq_to_c(gb)
    L = abs(b - a)
    if L < 1e-12:
        return 0.0
    mid = 0.5 * (a + b)
    dmin = min(abs(mid - bp) for bp in bpts)
    Rs = (2.0 * dmin) / L
    if Rs <= 1.05:
        return 1e9
    wt = 1.0 if (ga[1] == 0 and gb[1] == 0) else 3.0
    return wt / math.log2(Rs)


def subdiv_seg(ga, gb, bpts, min_rs=2.15, depth=0):
    if ga == gb:
        return []
    a, b = gq_to_c(ga), gq_to_c(gb)
    L = abs(b - a)
    if L < 1e-9 or depth > 10:
        return [(ga, gb)]
    mid = 0.5 * (a + b)
    dmin = min(abs(mid - bp) for bp in bpts)
    Rs = (2.0 * dmin) / L
    if Rs >= min_rs:
        return [(ga, gb)]
    gm = ((ga[0] + gb[0]) / 2, (ga[1] + gb[1]) / 2)
    return subdiv_seg(ga, gm, bpts, min_rs, depth + 1) + subdiv_seg(gm, gb, bpts, min_rs, depth + 1)


def build_safe_route_via_real_axis(p0_gq, p1_gq, bpts, real_b, min_rs=2.15):
    """Route from p0_gq to p1_gq minimizing exact ODE work sum(wt / log2(R))!"""
    if p0_gq == p1_gq:
        return []

    def seg_clear(a, b, thresh):
        v = b - a
        L2 = abs(v) ** 2
        if L2 == 0: return True
        for bp in bpts:
            s = max(0.0, min(1.0, ((bp - a).real * v.real + (bp - a).imag * v.imag) / L2))
            if abs(a + s * v - bp) < thresh:
                return False
        return True

    def route_cost(segs):
        return sum(seg_work_cost(ga, gb, bpts) for ga, gb in segs)

    min_bd = min(abs(bpts[i] - bpts[j]) for i in range(12) for j in range(i + 1, 12))
    thresh = min(0.20, 0.30 * min_bd)

    a, b = gq_to_c(p0_gq), gq_to_c(p1_gq)
    candidates = []

    # 1. Direct straight line if clear
    if seg_clear(a, b, thresh):
        candidates.append(subdiv_seg(p0_gq, p1_gq, bpts, min_rs))

    # 2. If both endpoints are on real axis, test multiple upper-half-plane arch heights and pick MINIMUM WORK!
    if p0_gq[1] == 0 and p1_gq[1] == 0:
        x0, x1 = p0_gq[0], p1_gq[0]
        for h_try in [Fraction(1), Fraction(3, 2), Fraction(2), Fraction(3), Fraction(4), Fraction(6), Fraction(1, 2)]:
            w1 = (x0, h_try)
            w2 = (x1, h_try)
            if (seg_clear(a, gq_to_c(w1), thresh)
                    and seg_clear(gq_to_c(w1), gq_to_c(w2), thresh)
                    and seg_clear(gq_to_c(w2), b, thresh)):
                # If x0 == 0 and x1 > 7, pass through (7, h_try) so y=7 and y=y_M SHARE the exact same highway!
                if x0 == 0 and x1 > 7:
                    wm = (Fraction(7), h_try)
                    segs = (subdiv_seg(p0_gq, w1, bpts, min_rs)
                            + subdiv_seg(w1, wm, bpts, min_rs)
                            + subdiv_seg(wm, w2, bpts, min_rs)
                            + subdiv_seg(w2, p1_gq, bpts, min_rs))
                else:
                    segs = (subdiv_seg(p0_gq, w1, bpts, min_rs)
                            + subdiv_seg(w1, w2, bpts, min_rs)
                            + subdiv_seg(w2, p1_gq, bpts, min_rs))
                candidates.append(segs)

    # 3. L-shaped route via real axis (p0 -> (p1.re, 0) -> p1) if p0 on real axis & p1 in UHP
    if p0_gq[1] == 0 and p1_gq[1] > 0:
        foot = (p1_gq[0], Fraction(0))
        if seg_clear(gq_to_c(foot), b, thresh):
            r_foot = build_safe_route_via_real_axis(p0_gq, foot, bpts, real_b, min_rs)
            candidates.append(r_foot + subdiv_seg(foot, p1_gq, bpts, min_rs))

    # 4. Also test vertical-first L-shape (p0 -> (p0.re, p1.im) -> p1) when p1 in UHP!
    if p0_gq[1] == 0 and p1_gq[1] > 0:
        corner = (p0_gq[0], p1_gq[1])
        if seg_clear(a, gq_to_c(corner), thresh) and seg_clear(gq_to_c(corner), b, thresh):
            candidates.append(subdiv_seg(p0_gq, corner, bpts, min_rs) + subdiv_seg(corner, p1_gq, bpts, min_rs))

    # 5. Generic upper-half-plane waypoint fallback if no candidate yet
    if not candidates:
        for h_try in [Fraction(1), Fraction(2), Fraction(3), Fraction(5), Fraction(8), Fraction(1, 2)]:
            mid = (snap_q(0.5 * (a.real + b.real), 4), h_try)
            if seg_clear(a, gq_to_c(mid), thresh) and seg_clear(gq_to_c(mid), b, thresh):
                candidates.append(subdiv_seg(p0_gq, mid, bpts, min_rs) + subdiv_seg(mid, p1_gq, bpts, min_rs))
    if not candidates:
        y_hi = snap_q(max(bp.imag for bp in bpts) + 2.0, 2)
        w1, w2 = (p0_gq[0], y_hi), (p1_gq[0], y_hi)
        candidates.append(subdiv_seg(p0_gq, w1, bpts, min_rs) + subdiv_seg(w1, w2, bpts, min_rs) + subdiv_seg(w2, p1_gq, bpts, min_rs))

    # Return candidate with MINIMUM work cost!
    return min(candidates, key=route_cost)


def build_compact_box_gq(bp, bpts):
    """Build compact CCW 4-corner box around bp with small-denominator rational corners."""
    d_other = min(abs(bp - b) for b in bpts if abs(b - bp) > 1e-8)
    r = 0.40 * d_other
    if bp.imag > 1e-6:
        r = min(r, 0.72 * bp.imag)
    # Use smallest power-of-2 denominator >= 2 such that box contains ONLY bp
    for d_use in [1, 2, 4, 8, 16, 32]:
        if r * d_use < 1.2:
            continue
        xL = Fraction(int(math.floor((bp.real - r) * d_use)), d_use)
        xR = Fraction(int(math.ceil((bp.real + r) * d_use)), d_use)
        if bp.imag > 1e-6:
            yB = Fraction(int(math.floor((bp.imag - r) * d_use)), d_use)
            yT = Fraction(int(math.ceil((bp.imag + r) * d_use)), d_use)
            if yB <= 0:
                yB = Fraction(1, d_use)
        else:
            # Real branch point: symmetric box [-h, +h] so bottom half is EXACT CONJUGATE of top half!
            h_q = Fraction(int(math.ceil(r * d_use)), d_use)
            yB, yT = -h_q, h_q
        ok = True
        for b in bpts:
            inside = (float(xL) <= b.real <= float(xR)) and (float(yB) <= b.imag <= float(yT))
            if abs(b - bp) < 1e-8:
                if not inside: ok = False; break
            else:
                # Also ensure margin >= 0.15*r outside box!
                dx = max(float(xL) - b.real, 0.0, b.real - float(xR))
                dy = max(float(yB) - b.imag, 0.0, b.imag - float(yT))
                if inside or math.hypot(dx, dy) < 0.15 * r:
                    ok = False; break
        if ok:
            return [(xL, yB), (xR, yB), (xR, yT), (xL, yT)]
    raise RuntimeError(f"Could not build box for bp={bp}")


def plan_and_emit_curve(A, B, curve_info, min_rs=2.05, write_file=True):
    lam = B / A
    crit_z = sorted(np.roots([1.0, 0.0, -21.0, -16.0]).real)
    crit_vals = [eval_f(r) for r in crit_z]
    bpts = []
    for v in crit_vals:
        bpts.extend(np.roots([lam, 0.0, -42.0 * lam, -64.0 * lam, 105.0 * lam - v]))

    t_star_gq = (Fraction(0), Fraction(0))
    rhs0 = lam * eval_f(0.0)
    z_star = [complex(z) for z in sorted(np.roots([1.0, 0.0, -42.0, -64.0, 105.0 - rhs0]).real)]

    real_b = sorted([b for b in bpts if abs(b.imag) < 1e-7], key=lambda z: z.real)
    upper_b = sorted([b for b in bpts if b.imag > 1e-7], key=lambda z: z.real)

    # First, compute monodromy & float64 integral for ALL 12 branch points using quick loops
    # so we can find the MINIMUM-COST subset of orbits generating Lambda^+ with index 1!
    orbits = []  # each orbit: list of (kind, bp) of size 1 (real) or 2 (upper, lower)
    for b in real_b:
        orbits.append([("real", b)])
    for b in upper_b:
        orbits.append([("upper", b), ("lower", b.conjugate())])

    # Build candidate loop geometries for each orbit (not yet committing segments until we pick best subset!)
    def build_loop_geom(bp, is_real_bp):
        corners = build_compact_box_gq(bp, bpts)
        if is_real_bp:
            # For real bp with symmetric box (xL,-h)->(xR,-h)->(xR,+h)->(xL,+h):
            # Enter on REAL AXIS at (xL, 0) or (xR, 0) closest to t_* = 0!
            pL = (corners[0][0], Fraction(0))
            pR = (corners[1][0], Fraction(0))
            if abs(float(pL[0])) <= abs(float(pR[0])):
                entry = pL
                # CCW from pL: pL -> (xL,-h) -> (xR,-h) -> (xR,0) -> (xR,+h) -> (xL,+h) -> pL
                # Notice bottom half pL->(xL,-h)->(xR,-h)->pR is EXACT CONJUGATE of top half pL->(xL,+h)->(xR,+h)->pR!
                ring_pts = [pL, corners[0], corners[1], pR, corners[2], corners[3], pL]
            else:
                entry = pR
                ring_pts = [pR, corners[2], corners[3], pL, corners[0], corners[1], pR]
            stem = build_safe_route_via_real_axis(t_star_gq, entry, bpts, real_b, min_rs)
            ring = []
            for i in range(len(ring_pts) - 1):
                ring.extend(subdiv_seg(ring_pts[i], ring_pts[i + 1], bpts, min_rs))
            ret = [(gb, ga) for ga, gb in reversed(stem)]
            return stem + ring + ret
        else:
            # Upper branch point: enter at corner closest to real axis / origin
            entry_idx = int(np.argmin([abs(gq_to_c(c)) for c in corners]))
            oc = corners[entry_idx:] + corners[:entry_idx]
            stem = build_safe_route_via_real_axis(t_star_gq, oc[0], bpts, real_b, min_rs)
            ring = []
            for i in range(4):
                ring.extend(subdiv_seg(oc[i], oc[(i + 1) % 4], bpts, min_rs))
            ret = [(gb, ga) for ga, gb in reversed(stem)]
            return stem + ring + ret

    # Compute transpositions & GL24 integrals for all orbits
    orb_data = []
    for orb in orbits:
        kind, bp = orb[0]
        geom = build_loop_geom(bp, kind == "real")
        z_all = list(z_star)
        for ga, gb in geom:
            z_all = track_4_roots(lam, gq_to_c(ga), gq_to_c(gb), z_all)
        perm = [int(np.argmin([abs(z - z0) for z0 in z_star])) for z in z_all]
        moved = [i for i in range(4) if perm[i] != i]
        assert len(moved) == 2 and perm[moved[0]] == moved[1]
        s0, s1 = moved[0], moved[1]
        # Compute GL24 integral of geom on s0
        z_cur = z_star[s0]
        I_tot = np.zeros(3, dtype=complex)
        for ga, gb in geom:
            Iv, z_cur = gl24_seg(A, B, gq_to_c(ga), gq_to_c(gb), z_cur)
            I_tot += Iv
        assert abs(z_cur - z_star[s1]) < 1e-6
        orb_work = sum(seg_work_cost(ga, gb, bpts) for ga, gb in geom)
        orb_data.append({
            "kind": kind, "bp": bp, "geom": geom, "trans": (s0, s1), "I": I_tot,
            "n_geom": len(geom), "work": orb_work,
        })

    # Load 55-digit certified Omega & M_sig to check exact Lambda^+ generation!
    p55 = json.load(open(BASE_DIR / "k8_all13_periods_55d.json"))[f"Q_{{{A},{B}}}"]
    Om55 = np.array([[complex(float(p55["Omega_re"][r][c]), float(p55["Omega_im"][r][c])) for c in range(6)] for r in range(3)])
    Om55_R = np.vstack([Om55.real, Om55.imag])
    M_sig = np.array(p55["M_sig"], dtype=int)
    ns = (sp.Matrix(M_sig.tolist()) - sp.eye(6)).nullspace()
    cols = []
    for v in ns:
        den = sp.ilcm(*[sp.fraction(x)[1] for x in v])
        cols.append([int(x * den) for x in v])
    _, _, V_ms = smith_normal_decomp(sp.Matrix(cols))
    V_ms_inv = V_ms.inv()
    v_real_basis = np.array([[int(V_ms_inv[r, c]) for c in range(6)] for r in range(3)], dtype=int)  # 3 x 6
    # W_ref = 3x3 real period matrix (columns w1, w2, w3)
    W_ref = (Om55 @ v_real_basis.T).real  # 3x3

    # Search smallest subset of orbits (size 3, 4, 5, ...) whose loops (+ conjugates) connect all 4 sheets
    # AND whose closed cycles generate ALL of Lambda^+ (and optionally ALL of Lambda? Let's check BOTH!)
    best_subset = None
    best_real_sol = None
    n_orbs = len(orb_data)

    for sz in range(3, n_orbs + 1):
        cands = []
        for sub in itertools.combinations(range(n_orbs), sz):
            # Build loop list for sub (include conjugate for upper orbits!)
            sub_loops = []  # (orb_idx, is_conj, trans, I_val)
            for oi in sub:
                od = orb_data[oi]
                sub_loops.append((oi, False, od["trans"], od["I"]))
                if od["kind"] == "upper":
                    sub_loops.append((oi, True, od["trans"], np.conj(od["I"])))
            # Check sheet connectivity
            adj = {s: [] for s in range(4)}
            for li, (_, _, (s0, s1), _) in enumerate(sub_loops):
                adj[s0].append((s1, li, +1)); adj[s1].append((s0, li, -1))
            vis = {0}; q = [0]; tree_l = set(); parent = {0: None}
            while q:
                u = q.pop(0)
                for v, li, d in adj[u]:
                    if v not in vis:
                        vis.add(v); tree_l.add(li); parent[v] = (u, li, d); q.append(v)
            if len(vis) < 4:
                continue
            def tpath(st):
                res = []; cur = st
                while parent[cur] is not None:
                    u, li, d = parent[cur]; res.append((li, d)); cur = u
                res.reverse(); return res
            non_tree = [li for li in range(len(sub_loops)) if li not in tree_l]
            if len(non_tree) < 3:
                continue
            # Build closed cycles expressed in Om55 coordinates!
            cyc_coeffs = []
            cyc_vecs = []
            for li in non_tree:
                s0, s1 = sub_loops[li][2]
                c = [0] * len(sub_loops)
                for ll, d in tpath(s0): c[ll] += d
                c[li] += 1
                for ll, d in tpath(s1): c[ll] -= d
                cyc_coeffs.append(c)
                v = sum(c[ll] * sub_loops[ll][3] for ll in range(len(sub_loops)))
                cyc_vecs.append(v)
            C_R = np.column_stack([np.concatenate([v.real, v.imag]) for v in cyc_vecs])  # 6 x m
            M_f = np.linalg.solve(Om55_R, C_R)
            M_i = np.rint(M_f).astype(int)
            if np.max(np.abs(M_f - M_i)) > 1e-8:
                continue
            # Check if integer column span of M_i CONTAINS the 3 columns of v_real_basis^T!
            # i.e. solve M_i * X = v_real_basis.T over Z!
            # Use SNF of M_i (6 x m): U * M_i * V = S!
            S_m, U_m, V_m = smith_normal_decomp(sp.Matrix(M_i.tolist()))
            rhs_U = U_m * sp.Matrix(v_real_basis.T.tolist())  # 6 x 3
            solvable = True
            X_cols = []
            for col in range(3):
                y_vec = [0] * len(non_tree)
                for row in range(6):
                    s_val = int(S_m[row, row]) if row < len(non_tree) else 0
                    r_val = int(rhs_U[row, col])
                    if s_val == 0:
                        if r_val != 0: solvable = False; break
                    else:
                        if r_val % s_val != 0: solvable = False; break
                        y_vec[row] = r_val // s_val
                if not solvable: break
                X_cols.append(V_m * sp.Matrix(y_vec))
            if not solvable:
                continue
            # Exact integer solution X (m x 3) such that M_i @ X == v_real_basis.T!!
            X_mat = np.array([[int(X_cols[c][r]) for c in range(3)] for r in range(len(non_tree))], dtype=int)
            assert np.array_equal(M_i @ X_mat, v_real_basis.T)
            cost = sum(orb_data[oi]["work"] for oi in sub)
            cands.append((cost, sub, sub_loops, parent, cyc_coeffs, X_mat, M_i))
        if cands:
            cands.sort(key=lambda x: x[0])
            best_real_sol = cands[0]
            break

    assert best_real_sol is not None, f"No subset found for Q_{{{A},{B}}}!"
    cost, sub, sub_loops, parent, cyc_coeffs, X_mat, M_i = best_real_sol

    # Now instantiate ONLY the segments for this minimal subset + generators + infinity!
    seg_list = []
    seg_map = {}

    def add_seg(ga, gb, z_start):
        ta, tb = gq_to_c(ga), gq_to_c(gb)
        zm, z_end = track_1_root(lam, ta, tb, z_start)
        conj_flag = False
        ca, cb, czm = ga, gb, zm
        if ga[1] < 0 or gb[1] < 0 or (ga[1] == 0 and gb[1] == 0 and zm.imag < -1e-6):
            conj_flag = True
            ca = (ga[0], -ga[1])
            cb = (gb[0], -gb[1])
            czm = zm.conjugate()
        sign = +1
        if ca > cb:
            ca, cb = cb, ca
            sign = -1
        base_key = (ca, cb)
        seg_id = None
        for idx in seg_map.get(base_key, []):
            if abs(seg_list[idx]["zm"] - czm) < 1e-3:
                seg_id = idx; break
        if seg_id is None:
            ta_c, tb_c = gq_to_c(ca), gq_to_c(cb)
            _, za_c = track_1_root(lam, 0.5 * (ta_c + tb_c), ta_c, czm)
            I_gl, _ = gl24_seg(A, B, ta_c, tb_c, za_c)
            seg_id = len(seg_list)
            seg_list.append({
                "ga": ca, "gb": cb, "zm": czm, "I_gl": I_gl,
                "is_real_seg": (ca[1] == 0 and cb[1] == 0),
                "is_real_root": (ca[1] == 0 and cb[1] == 0 and abs(czm.imag) < 1e-7),
            })
            seg_map.setdefault(base_key, []).append(seg_id)
        return seg_id, sign, conj_flag, z_end

    def trace_poly(segs_gq, z0):
        ops = []; z = complex(z0)
        for ga, gb in segs_gq:
            sid, sgn, cflg, z = add_seg(ga, gb, z)
            ops.append((sid, sgn, cflg))
        return ops, z

    # Trace ONLY the selected orbit loops!
    loop_ops = []
    orb_traced = {}
    for oi, is_conj, (s0, s1), _ in sub_loops:
        if oi not in orb_traced:
            ops, z_end = trace_poly(orb_data[oi]["geom"], z_star[s0])
            assert abs(z_end - z_star[s1]) < 1e-6
            orb_traced[oi] = ops
        if not is_conj:
            loop_ops.append(orb_traced[oi])
        else:
            loop_ops.append([(sid, sgn, not cflg) for sid, sgn, cflg in orb_traced[oi]])

    # Compress ops into coefficient dict: sid -> (c_id, c_conj) so result = sum (c_id * I + c_conj * conj(I))
    def compress_ops(ops_weighted):
        # ops_weighted: list of (weight_int, ops_list)
        acc = {}
        for wt, ops in ops_weighted:
            if wt == 0: continue
            for sid, sgn, cflg in ops:
                ci, cc = acc.get(sid, (0, 0))
                if cflg: cc += wt * sgn
                else:    ci += wt * sgn
                acc[sid] = (ci, cc)
        return {k: v for k, v in sorted(acc.items()) if v != (0, 0)}

    def eval_compressed(cd):
        tot = np.zeros(3, dtype=complex)
        for sid, (ci, cc) in cd.items():
            v = seg_list[sid]["I_gl"]
            tot += ci * v + cc * np.conj(v)
        return tot

    # Express the 3 real periods w1, w2, w3 as compressed segment combinations!
    C_cyc = np.array(cyc_coeffs, dtype=int)  # m x n_sub_loops
    W_loop_coeffs = (X_mat.T @ C_cyc).tolist()  # 3 x n_sub_loops
    w_compressed = []
    for j in range(3):
        cd = compress_ops([(W_loop_coeffs[j][li], loop_ops[li]) for li in range(len(sub_loops))])
        v_chk = eval_compressed(cd)
        assert np.max(np.abs(v_chk - W_ref[:, j])) < 1e-10, f"w_{j} mismatch: {v_chk} vs {W_ref[:,j]}"
        w_compressed.append(cd)

    # Sheet tree path using ONLY selected sub_loops!
    def sheet_tree_ops(s_target):
        ops = []
        cur = s_target
        steps = []
        while parent[cur] is not None:
            u, li, d = parent[cur]; steps.append((li, d)); cur = u
        steps.reverse()
        for li, d in steps:
            for sid, sgn, cflg in loop_ops[li]:
                ops.append((sid, sgn * d, cflg))
        return ops

    def add_point_ops(x_q, y_q):
        segs_gq = build_safe_route_via_real_axis(t_star_gq, (y_q, Fraction(0)), bpts, real_b, min_rs)
        z_all = list(z_star)
        for ga, gb in segs_gq:
            z_all = track_4_roots(lam, gq_to_c(ga), gq_to_c(gb), z_all)
        dists = [abs(z - float(x_q)) for z in z_all]
        s_hit = int(np.argmin(dists))
        assert dists[s_hit] < 1e-6
        ops_t = sheet_tree_ops(s_hit)
        ops_w, z_end = trace_poly(segs_gq, z_star[s_hit])
        assert abs(z_end - float(x_q)) < 1e-6
        return ops_t + ops_w

    ops_P0 = add_point_ops(Fraction(-5), Fraction(-5))
    eg = curve_info["explicit_generators"]
    gen_labels = []
    gen_compressed = []
    for g in eg["grid_generators"]:
        gx, gy = g["affine_x_y"]
        ops_g = add_point_ops(Fraction(gx), Fraction(gy))
        # 2*Re(int_{P0}^{G} omega) = (ops_g - ops_P0) + conj(ops_g - ops_P0)!
        cd_raw = compress_ops([(+1, ops_g), (-1, ops_P0)])
        gen_labels.append(g["label"])
        gen_compressed.append(cd_raw)
    for g in eg["extra_non_grid_generators"]:
        X, Y, Z = g["projective_X_Y_Z"]
        ops_g = add_point_ops(Fraction(X, Z), Fraction(Y, Z))
        cd_raw = compress_ops([(+1, ops_g), (-1, ops_P0)])
        gen_labels.append(g["label"])
        gen_compressed.append(cd_raw)

    # Canonical divisor check point G12 = (7, -5) (so G1+G2+G3 - (G4+G8+G12) in Lambda!)
    ops_G12 = add_point_ops(Fraction(7), Fraction(-5))
    cd_G12 = compress_ops([(+1, ops_G12), (-1, ops_P0)])
    # Verify canonical divisor check right now in float64!
    idx_map = {lbl: i for i, lbl in enumerate(gen_labels)}
    v_line_diff = (2 * eval_compressed(gen_compressed[idx_map["G1"]]).real
                   + 2 * eval_compressed(gen_compressed[idx_map["G2"]]).real
                   + 2 * eval_compressed(gen_compressed[idx_map["G3"]]).real
                   - 2 * eval_compressed(gen_compressed[idx_map["G4"]]).real
                   - 2 * eval_compressed(gen_compressed[idx_map["G8"]]).real
                   - 2 * eval_compressed(cd_G12).real)
    # Express v_line_diff in W_ref basis -> MUST be exact integers!
    n_canon_f = np.linalg.solve(W_ref, v_line_diff)
    n_canon = np.rint(n_canon_f).astype(int)
    err_canon = np.max(np.abs(n_canon_f - n_canon))
    assert err_canon < 1e-10, f"Canonical divisor check failed! n_f={n_canon_f}"

    # Infinity point y_M: pick y_M = 32 (or 64 for high lam) so v0 = 1/y_M has R_v / v0 >= 3.5!
    y_M = 64 if max(abs(b) for b in bpts) > 9.0 else 32
    rhs_M = lam * eval_f(float(y_M))
    roots_M = np.roots([1.0, 0.0, -42.0, -64.0, 105.0 - rhs_M])
    rho_inv = (B / A) ** 0.25
    x_M = min(roots_M, key=lambda r: abs(r / y_M - rho_inv)).real
    segs_M = build_safe_route_via_real_axis(t_star_gq, (Fraction(y_M), Fraction(0)), bpts, real_b, min_rs)
    z_all = list(z_star)
    for ga, gb in segs_M:
        z_all = track_4_roots(lam, gq_to_c(ga), gq_to_c(gb), z_all)
    s_M = int(np.argmin([abs(z - x_M) for z in z_all]))
    ops_M = sheet_tree_ops(s_M) + trace_poly(segs_M, z_star[s_M])[0]
    cd_M_fin = compress_ops([(+1, ops_M), (-1, ops_P0)])

    # Prune any unused segments (in case some loop wasn't needed) and re-index!
    used = set()
    for cd in w_compressed + gen_compressed + [cd_G12, cd_M_fin]:
        used.update(cd.keys())
    old_to_new = {old: new for new, old in enumerate(sorted(used))}
    final_segs = [seg_list[old] for old in sorted(used)]
    def remap(cd):
        return {old_to_new[k]: v for k, v in cd.items()}
    w_compressed = [remap(cd) for cd in w_compressed]
    gen_compressed = [remap(cd) for cd in gen_compressed]
    cd_G12 = remap(cd_G12)
    cd_M_fin = remap(cd_M_fin)

    n_rr = sum(1 for s in final_segs if s["is_real_root"])
    n_rc = sum(1 for s in final_segs if s["is_real_seg"] and not s["is_real_root"])
    n_cc = len(final_segs) - n_rr - n_rc
    # Estimate weighted segment units (rr=1, rc=2, cc=3 with Karatsuba!)
    w_units = n_rr * 1 + n_rc * 2 + n_cc * 3
    print(f"Q_{{{A:3d},{B}}} (orbs={len(sub)}/{n_orbs}): TOTAL={len(final_segs):3d} (rr={n_rr:2d}, rc={n_rc:2d}, cc={n_cc:2d}, "
          f"work_units={w_units:3d}) | canon_n={n_canon.tolist()} err={err_canon:.1e} | y_M={y_M}")

    if write_file:
        fname = str(BASE_DIR / "plans" / f"k8_plan_Q_{A}_{B}.txt")
        (BASE_DIR / "plans").mkdir(exist_ok=True)
        with open(fname, "w") as f:
            # Header: A B r y_M n_segs canon_n0 canon_n1 canon_n2
            f.write(f"{A} {B} {len(gen_labels)} {y_M} {len(final_segs)} {n_canon[0]} {n_canon[1]} {n_canon[2]}\n")
            # Segments: xa_re_n xa_re_d xa_im_n xa_im_d xb_re_n xb_re_d xb_im_n xb_im_d zm_re zm_im is_real_root
            for s in final_segs:
                ga, gb, zm = s["ga"], s["gb"], s["zm"]
                f.write(f"{ga[0].numerator} {ga[0].denominator} {ga[1].numerator} {ga[1].denominator} "
                        f"{gb[0].numerator} {gb[0].denominator} {gb[1].numerator} {gb[1].denominator} "
                        f"{zm.real:.17g} {zm.imag:.17g} {1 if s['is_real_root'] else 0}\n")
            # Helper to write a compressed vector: label count followed by (sid ci cc) triples
            def write_vec(lbl, cd):
                f.write(f"{lbl} {len(cd)}")
                for sid, (ci, cc) in cd.items():
                    f.write(f" {sid} {ci} {cc}")
                f.write("\n")
            for j in range(3):
                write_vec(f"w{j+1}", w_compressed[j])
            for lbl, cd in zip(gen_labels, gen_compressed):
                write_vec(lbl, cd)
            write_vec("G_inf_fin", cd_M_fin)
            write_vec("G12_chk", cd_G12)


def main():
    d = json.load(open(BASE_DIR / "k8_mw_witness_inputs.json"))
    for key, info in d["curves"].items():
        plan_and_emit_curve(info["A"], info["B"], info)


if __name__ == "__main__":
    main()
