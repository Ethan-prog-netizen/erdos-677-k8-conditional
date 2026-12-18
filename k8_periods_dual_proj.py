#!/usr/bin/env python3
"""
Exact 55-digit Tretkoff-Tretkoff symplectic period matrix computation + dual x/y-projection
cross-check for ALL 13 k=8 genus-3 quartics Q_{A,B}: A*f(x) = B*f(y).
"""
import json
from pathlib import Path
import math
import time
import mpmath as mp
import numpy as np

mp.mp.dps = 55


def poly_roots_hp(coeffs):
    return mp.polyroots(coeffs, maxsteps=500, extraprec=40)


def eval_poly(coeffs, z):
    res = mp.mpc(0)
    for c in coeffs:
        res = res * z + c
    return res


def eval_poly_deriv(coeffs, z):
    n = len(coeffs) - 1
    res = mp.mpc(0)
    for i, c in enumerate(coeffs[:-1]):
        res = res * z + c * (n - i)
    return res


def eval_poly_c(fc, z):
    res = 0j
    for c in fc:
        res = res * z + c
    return res


def eval_poly_deriv_c(fc, z):
    n = len(fc) - 1
    res = 0j
    for i in range(n):
        res = res * z + fc[i] * (n - i)
    return res


def track_roots_along_segment(f_coeffs, lam, x0, x1, y_init):
    fc = [float(c) for c in f_coeffs]
    lam_f = float(lam)
    x0c = complex(x0)
    x1c = complex(x1)
    dx_tot = x1c - x0c
    ys = [complex(y) for y in y_init]
    if abs(dx_tot) == 0.0:
        return ys
    t = 0.0
    dt = 0.25
    while t < 1.0:
        dt_try = min(dt, 1.0 - t)
        x_cur = x0c + t * dx_tot
        x_new = x0c + (t + dt_try) * dx_tot
        rhs = lam_f * eval_poly_c(fc, x_new)
        dx = dt_try * dx_tot
        dfx = lam_f * eval_poly_deriv_c(fc, x_cur)
        y_new = []
        ok = True
        for y in ys:
            dfy = eval_poly_deriv_c(fc, y)
            if abs(dfy) < 1e-11:
                ok = False
                break
            yp = y + dx * dfx / dfy
            for _ in range(6):
                val = eval_poly_c(fc, yp) - rhs
                der = eval_poly_deriv_c(fc, yp)
                if abs(der) < 1e-14:
                    ok = False
                    break
                step = val / der
                yp -= step
                if abs(step) < 1e-13 * (1.0 + abs(yp)):
                    break
            if not ok or abs(eval_poly_c(fc, yp) - rhs) > 1e-8 * (1.0 + abs(rhs)):
                ok = False
                break
            y_new.append(yp)
        if ok:
            min_sep = min(abs(y_new[i] - y_new[j]) for i in range(4) for j in range(i + 1, 4))
            max_move = max(abs(y_new[i] - ys[i]) for i in range(4))
            if max_move < 0.22 * min_sep:
                ys = y_new
                t += dt_try
                if max_move < 0.06 * min_sep:
                    dt = min(0.5, dt * 1.5)
                continue
        dt *= 0.5
        if dt < 1e-13:
            raise RuntimeError(f"Tracking failed near t={t}, x={x0c + t*dx_tot}")
    return ys


def monodromy_around_branch(f_coeffs, lam, x_star, b_pt, y_star, r_loop):
    xs = complex(x_star)
    bp = complex(b_pt)
    rl = float(r_loop)
    u = (bp - xs) / abs(bp - xs)
    p0 = bp - rl * u
    ys = track_roots_along_segment(f_coeffs, lam, xs, p0, y_star)
    n_arc = 16
    pts = [bp - rl * u * complex(math.cos(2 * math.pi * k / n_arc), math.sin(2 * math.pi * k / n_arc)) for k in range(n_arc + 1)]
    for k in range(n_arc):
        ys = track_roots_along_segment(f_coeffs, lam, pts[k], pts[k + 1], ys)
    ys = track_roots_along_segment(f_coeffs, lam, p0, xs, ys)
    y0c = [complex(y) for y in y_star]
    perm = []
    for y in ys:
        dists = [abs(y - y0) for y0 in y0c]
        idx = int(np.argmin(dists))
        assert dists[idx] < 1e-8, f"Monodromy match error: {dists[idx]}"
        perm.append(idx)
    assert sorted(perm) == [0, 1, 2, 3], f"Not a permutation: {perm}"
    return perm


_GL_CACHE = {}
def get_gl_nodes_weights(N):
    key = (N, mp.mp.dps)
    if key not in _GL_CACHE:
        nodes, weights = [], []
        m = (N + 1) // 2
        for i in range(1, m + 1):
            x = mp.cos(mp.pi * (i - mp.mpf("0.25")) / (N + mp.mpf("0.5")))
            for _ in range(14):
                p0 = mp.mpf(1)
                p1 = x
                for k in range(2, N + 1):
                    pk = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                    p0, p1 = p1, pk
                dp = N * (x * p1 - p0) / (x * x - 1)
                dx = p1 / dp
                x -= dx
                if abs(dx) < mp.mpf(10) ** (-(mp.mp.dps - 2)):
                    break
            w = 2 / ((1 - x * x) * dp * dp)
            nodes.append(-x)
            weights.append(w)
            if not (N % 2 == 1 and i == m):
                nodes.append(x)
                weights.append(w)
        pairs = sorted(zip(nodes, weights), key=lambda p: p[0])
        _GL_CACHE[key] = ([p[0] for p in pairs], [p[1] for p in pairs])
    return _GL_CACHE[key]


def adaptive_subdivide(xa, xb, other_bpts):
    """Recursively split [xa, xb] until segment length <= 0.55 * min distance from midpoint to any branch point."""
    xc = 0.5 * (xa + xb)
    L = abs(xb - xa)
    dmin = min(abs(xc - b) for b in other_bpts)
    if L <= 0.55 * dmin or L < 1e-6:
        return [(xa, xb)]
    return adaptive_subdivide(xa, xc, other_bpts) + adaptive_subdivide(xc, xb, other_bpts)


def integrate_ray_pair_hp(f_coeffs, A, B, x_star, b_pt, all_bpts, b_idx, y_star, s1, s2):
    lam = mp.mpf(A) / mp.mpf(B)
    xs = mp.mpc(x_star)
    bp = mp.mpc(b_pt)
    other_bpts_c = [complex(all_bpts[j]) for j in range(len(all_bpts)) if j != b_idx]
    all_bpts_c = [complex(b) for b in all_bpts]
    d_nearest_other = min(abs(complex(bp) - b) for b in other_bpts_c)
    d_tot = abs(bp - xs)
    # Keep x_mid well inside the disk of radius 0.25 * d_nearest_other around bp so u^2 map has huge analyticity ellipse!
    r_split = min(mp.mpf("0.20") * mp.mpf(d_nearest_other), mp.mpf("0.25") * d_tot)
    x_mid = bp + (r_split / d_tot) * (xs - bp)

    # Adaptive subdivision of [xs, x_mid] away from ALL 12 branch points!
    segs_c = adaptive_subdivide(complex(xs), complex(x_mid), all_bpts_c)
    # Convert segment fractions back to exact mp.mpc along the ray
    seg_ts = [mp.mpf(0)]
    for sa, sb in segs_c:
        t_val = abs(sb - complex(xs)) / abs(complex(x_mid) - complex(xs))
        seg_ts.append(mp.mpf(t_val))
    seg_ts[-1] = mp.mpf(1)

    def refine_root(x_val, y_guess):
        rhs = lam * eval_poly(f_coeffs, x_val)
        y = mp.mpc(y_guess)
        for _ in range(12):
            val = eval_poly(f_coeffs, y) - rhs
            der = eval_poly_deriv(f_coeffs, y)
            step = val / der
            y -= step
            if abs(step) < mp.mpf(10) ** (-(mp.mp.dps - 3)):
                break
        assert abs(eval_poly(f_coeffs, y) - rhs) < mp.mpf(10) ** (-(mp.mp.dps - 8)), "Newton refinement failed!"
        return y

    # With L <= 0.55 * dmin, Bernstein ellipse semi-axis sum rho >= 4.0 => (4.0)^(-2*N) ~ 10^(-1.2*N)
    # So N = 64 gives > 75 digits of accuracy on EVERY segment!
    N_gl = 68
    nodes, weights = get_gl_nodes_weights(N_gl)

    I_tot = [mp.mpc(0), mp.mpc(0), mp.mpc(0)]
    y_cur = [complex(y) for y in y_star]

    for i in range(len(seg_ts) - 1):
        xa = xs + (x_mid - xs) * seg_ts[i]
        xb = xs + (x_mid - xs) * seg_ts[i + 1]
        xc = (xa + xb) / 2
        xh = (xb - xa) / 2
        y_walk = y_cur
        x_prev = complex(xa)
        for nd, wt in zip(nodes, weights):
            x_val = xc + xh * nd
            x_val_c = complex(x_val)
            y_walk = track_roots_along_segment(f_coeffs, lam, x_prev, x_val_c, y_walk)
            x_prev = x_val_c
            y1 = refine_root(x_val, y_walk[s1])
            y2 = refine_root(x_val, y_walk[s2])
            dfy1 = mp.mpf(B) * eval_poly_deriv(f_coeffs, y1)
            dfy2 = mp.mpf(B) * eval_poly_deriv(f_coeffs, y2)
            w_dx = wt * xh
            I_tot[0] += w_dx * (1 / dfy1 - 1 / dfy2)
            I_tot[1] += w_dx * x_val * (1 / dfy1 - 1 / dfy2)
            I_tot[2] += w_dx * (y1 / dfy1 - y2 / dfy2)
        y_cur = track_roots_along_segment(f_coeffs, lam, x_prev, complex(xb), y_walk)

    # Integrate [x_mid, bp] using x(u) = bp + (x_mid - bp) * u^2, u from 1 down to 0
    # Nearest singularity in u-plane is at |u|^2 = d_nearest_other / r_split >= 5 => |u| >= 2.23!
    # Map [-1, 1] -> u in [0, 1] has ellipse rho >= 4.5 => N_gl=68 gives > 80 digits!
    y_walk = y_cur
    x_prev = complex(x_mid)
    for nd, wt in zip(nodes, weights):
        u = (1 - nd) / 2
        x_val = bp + (x_mid - bp) * (u * u)
        x_val_c = complex(x_val)
        y_walk = track_roots_along_segment(f_coeffs, lam, x_prev, x_val_c, y_walk)
        x_prev = x_val_c
        y1 = refine_root(x_val, y_walk[s1])
        y2 = refine_root(x_val, y_walk[s2])
        dfy1 = mp.mpf(B) * eval_poly_deriv(f_coeffs, y1)
        dfy2 = mp.mpf(B) * eval_poly_deriv(f_coeffs, y2)
        w_dx = -wt * (x_mid - bp) * u
        I_tot[0] += w_dx * (1 / dfy1 - 1 / dfy2)
        I_tot[1] += w_dx * x_val * (1 / dfy1 - 1 / dfy2)
        I_tot[2] += w_dx * (y1 / dfy1 - y2 / dfy2)

    return I_tot


def symplectic_normal_form(K_in):
    m = len(K_in)
    K = [[int(x) for x in row] for row in K_in]
    T = [[1 if i == j else 0 for j in range(m)] for i in range(m)]

    def swap(i, j):
        if i == j:
            return
        K[i], K[j] = K[j], K[i]
        for r in range(m):
            K[r][i], K[r][j] = K[r][j], K[r][i]
        T[i], T[j] = T[j], T[i]

    def add_row(dst, src, q):
        if q == 0:
            return
        for c in range(m):
            K[dst][c] += q * K[src][c]
        for r in range(m):
            K[r][dst] += q * K[r][src]
        for c in range(m):
            T[dst][c] += q * T[src][c]

    def neg_row(i):
        for c in range(m):
            K[i][c] = -K[i][c]
        for r in range(m):
            K[r][i] = -K[r][i]
        for c in range(m):
            T[i][c] = -T[i][c]

    p = 0
    while p < m:
        best = None
        for i in range(p, m):
            for j in range(i + 1, m):
                v = abs(K[i][j])
                if v > 0 and (best is None or v < best[0]):
                    best = (v, i, j)
        if best is None:
            break
        _, i0, j0 = best
        swap(p, i0)
        if j0 == p:
            j0 = i0
        swap(p + 1, j0)
        if K[p][p + 1] < 0:
            neg_row(p + 1)
        changed = True
        while changed:
            changed = False
            piv = K[p][p + 1]
            for j in range(p + 2, m):
                if K[p][j] != 0:
                    q = K[p][j] // piv
                    if q != 0:
                        add_row(j, p + 1, -q)
                    if K[p][j] != 0:
                        swap(p + 1, j)
                        if K[p][p + 1] < 0:
                            neg_row(p + 1)
                        changed = True
                        break
            if changed:
                continue
            piv = K[p][p + 1]
            for j in range(p + 2, m):
                if K[p + 1][j] != 0:
                    q = K[p + 1][j] // piv
                    if q != 0:
                        add_row(j, p, q)
                    if K[p + 1][j] != 0:
                        swap(p, j)
                        if K[p][p + 1] < 0:
                            neg_row(p + 1)
                        changed = True
                        break
        assert K[p][p + 1] == 1
        p += 2

    g = p // 2
    order = [2 * i for i in range(g)] + [2 * i + 1 for i in range(g)] + list(range(2 * g, m))
    T_out = [T[i] for i in order]
    return T_out, g


def pick_good_x_star(b_pts):
    """Pick x_star in upper half-plane maximizing min angular separation and ray-to-other-branch distance."""
    b_c = [complex(b) for b in b_pts]
    best_x = None
    best_score = -1.0
    for rx in [-2.3, -0.7, 0.13, 1.4, 2.7]:
        for ry in [1.7, 2.9, 4.3]:
            xs = complex(rx, ry)
            angs = sorted(math.atan2((b - xs).imag, (b - xs).real) for b in b_c)
            min_dang = min((angs[(i + 1) % 12] - angs[i]) % (2 * math.pi) for i in range(12))
            # Min distance from any other branch point to segment [xs, b_k]
            min_ray_dist = 1e9
            for k, bk in enumerate(b_c):
                v = bk - xs
                L2 = abs(v) ** 2
                for j, bj in enumerate(b_c):
                    if j == k:
                        continue
                    t = max(0.0, min(1.0, ((bj - xs).real * v.real + (bj - xs).imag * v.imag) / L2))
                    d = abs((xs + t * v) - bj)
                    if d < min_ray_dist:
                        min_ray_dist = d
            score = min_ray_dist * min(min_dang, 0.2)
            if score > best_score:
                best_score = score
                best_x = xs
    return mp.mpc(str(best_x.real), str(best_x.imag))


def compute_period_matrix(f_coeffs, A, B, label="curve"):
    lam = mp.mpf(A) / mp.mpf(B)
    df_coeffs = [f_coeffs[i] * (len(f_coeffs) - 1 - i) for i in range(len(f_coeffs) - 1)]
    crit_y = poly_roots_hp(df_coeffs)
    crit_vals = [eval_poly(f_coeffs, r) for r in crit_y]

    b_pts = []
    for v in crit_vals:
        poly_x = [lam * c for c in f_coeffs[:-1]] + [lam * f_coeffs[-1] - v]
        b_pts.extend(poly_roots_hp(poly_x))
    assert len(b_pts) == 12

    x_star = pick_good_x_star(b_pts)
    b_pts.sort(key=lambda z: float(mp.arg(z - x_star)))

    min_bdist = min(abs(b_pts[i] - b_pts[j]) for i in range(12) for j in range(i + 1, 12))
    min_sdist = min(abs(b_pts[i] - x_star) for i in range(12))
    r_loop = min(min_bdist, min_sdist) * mp.mpf("0.15")

    rhs_star = lam * eval_poly(f_coeffs, x_star)
    y_star = poly_roots_hp(f_coeffs[:-1] + [f_coeffs[-1] - rhs_star])

    transpositions = []
    prod_perm = [0, 1, 2, 3]
    for k, bp in enumerate(b_pts):
        perm = monodromy_around_branch(f_coeffs, lam, x_star, bp, y_star, r_loop)
        moved = [i for i in range(4) if perm[i] != i]
        assert len(moved) == 2 and perm[moved[0]] == moved[1]
        transpositions.append((moved[0], moved[1]))
        prod_perm = [perm[p] for p in prod_perm]
    assert prod_perm == [0, 1, 2, 3]

    edges = []
    adj_S = {s: [] for s in range(4)}
    adj_B = {k: [] for k in range(12)}
    for k, (s0, s1) in enumerate(transpositions):
        e0 = len(edges); edges.append((s0, k)); adj_S[s0].append(e0); adj_B[k].append(e0)
        e1 = len(edges); edges.append((s1, k)); adj_S[s1].append(e1); adj_B[k].append(e1)

    visited = {('S', 0)}
    tree_edges = set()
    queue = [('S', 0)]
    while queue:
        v = queue.pop(0)
        if v[0] == 'S':
            for e in adj_S[v[1]]:
                u = ('B', edges[e][1])
                if u not in visited:
                    visited.add(u); tree_edges.add(e); queue.append(u)
        else:
            for e in adj_B[v[1]]:
                u = ('S', edges[e][0])
                if u not in visited:
                    visited.add(u); tree_edges.add(e); queue.append(u)

    non_tree = [e for e in range(len(edges)) if e not in tree_edges]
    nt_idx = {e: idx for idx, e in enumerate(non_tree)}

    first_te = next(e for e in adj_S[0] if e in tree_edges)
    start_state = (('B', edges[first_te][1]), first_te)
    v, e_in = start_state
    boundary = []
    while True:
        inc = adj_S[v[1]] if v[0] == 'S' else adj_B[v[1]]
        pos = inc.index(e_in)
        step = 1
        while True:
            e_next = inc[(pos + step) % len(inc)]
            if e_next in tree_edges:
                v_next = ('B', edges[e_next][1]) if v[0] == 'S' else ('S', edges[e_next][0])
                v, e_in = v_next, e_next
                break
            else:
                boundary.append((nt_idx[e_next], +1 if v[0] == 'S' else -1))
                step += 1
        if (v, e_in) == start_state:
            break

    pos_plus = {ci: idx for idx, (ci, sgn) in enumerate(boundary) if sgn == +1}
    pos_minus = {ci: idx for idx, (ci, sgn) in enumerate(boundary) if sgn == -1}
    K = [[0] * 9 for _ in range(9)]
    for i in range(9):
        for j in range(9):
            if i == j:
                continue
            p0 = pos_plus[i]
            mi = (pos_minus[i] - p0) % 18
            pj = (pos_plus[j] - p0) % 18
            mj = (pos_minus[j] - p0) % 18
            if (0 < pj < mi) and (mi < mj < 18):
                K[i][j] = 1
            elif (0 < mj < mi) and (mi < pj < 18):
                K[i][j] = -1

    T_symp, g = symplectic_normal_form(K)
    assert g == 3

    tree_adj = {}
    for e in tree_edges:
        s, k = edges[e]
        tree_adj.setdefault(('S', s), []).append((('B', k), e, +1))
        tree_adj.setdefault(('B', k), []).append((('S', s), e, -1))

    def tree_path_edges(src, dst):
        parent = {src: None}
        q = [src]
        while q:
            u = q.pop(0)
            if u == dst:
                break
            for w, e, d in tree_adj[u]:
                if w not in parent:
                    parent[w] = (u, e, d)
                    q.append(w)
        res = []
        cur = dst
        while parent[cur] is not None:
            u, e, d = parent[cur]
            res.append((e, d))
            cur = u
        return res

    cycle_pair_coeffs = []
    for e in non_tree:
        s, k = edges[e]
        edge_list = [(e, +1)] + tree_path_edges(('B', k), ('S', s))
        e_cnt = [0] * 24
        for ee, dd in edge_list:
            e_cnt[ee] += dd
        pair_c = [e_cnt[2 * kk] for kk in range(12)]
        cycle_pair_coeffs.append(pair_c)

    I_pair = []
    for k, bp in enumerate(b_pts):
        s0, s1 = transpositions[k]
        I_k = integrate_ray_pair_hp(f_coeffs, A, B, x_star, bp, b_pts, k, y_star, s0, s1)
        I_pair.append(I_k)

    I_fund = []
    for c_row in cycle_pair_coeffs:
        v = [mp.mpc(0), mp.mpc(0), mp.mpc(0)]
        for k in range(12):
            if c_row[k]:
                for j in range(3):
                    v[j] += c_row[k] * I_pair[k][j]
        I_fund.append(v)

    I_symp = []
    for row in T_symp:
        v = [mp.mpc(0), mp.mpc(0), mp.mpc(0)]
        for idx in range(9):
            if row[idx]:
                for j in range(3):
                    v[j] += row[idx] * I_fund[idx][j]
        I_symp.append(v)

    max_ker_err = max(abs(I_symp[i][j]) for i in range(6, 9) for j in range(3))

    Omega = mp.matrix(3, 6)
    for col in range(6):
        for row in range(3):
            Omega[row, col] = I_symp[col][row]

    Om1 = Omega[:, 0:3]
    Om2 = Omega[:, 3:6]
    tau = Om1 ** (-1) * Om2
    im_tau = mp.matrix([[mp.im(tau[i, j]) for j in range(3)] for i in range(3)])
    eigs_im = np.linalg.eigvalsh(np.array([[float(im_tau[i, j]) for j in range(3)] for i in range(3)]))
    if eigs_im[0] < 0 and eigs_im[-1] < 0:
        for col in range(3, 6):
            for row in range(3):
                Omega[row, col] = -Omega[row, col]
        Om2 = Omega[:, 3:6]
        tau = Om1 ** (-1) * Om2
        im_tau = mp.matrix([[mp.im(tau[i, j]) for j in range(3)] for i in range(3)])
        eigs_im = np.linalg.eigvalsh(np.array([[float(im_tau[i, j]) for j in range(3)] for i in range(3)]))

    tau_sym_err = max(abs(tau[i, j] - tau[j, i]) for i in range(3) for j in range(i + 1, 3))

    OmR = mp.matrix(6, 6)
    OmR_conj = mp.matrix(6, 6)
    for r in range(3):
        for c in range(6):
            OmR[r, c] = mp.re(Omega[r, c])
            OmR[r + 3, c] = mp.im(Omega[r, c])
            OmR_conj[r, c] = mp.re(Omega[r, c])
            OmR_conj[r + 3, c] = -mp.im(Omega[r, c])

    M_sig_f = OmR ** (-1) * OmR_conj
    M_sig = [[int(mp.nint(M_sig_f[i, j])) for j in range(6)] for i in range(6)]
    M_sig_err = max(abs(M_sig_f[i, j] - M_sig[i][j]) for i in range(6) for j in range(6))

    Ms = np.array(M_sig, dtype=int)
    J = np.block([[np.zeros((3, 3), dtype=int), np.eye(3, dtype=int)],
                  [-np.eye(3, dtype=int), np.zeros((3, 3), dtype=int)]])
    assert np.array_equal(Ms @ Ms, np.eye(6, dtype=int)), "M_sig^2 != I!"
    assert np.array_equal(Ms.T @ J @ Ms, -J), "M_sig^T J M_sig != -J!"

    vol = abs(mp.det(OmR))
    hF_fal = -mp.mpf("0.5") * mp.log(vol)
    hF_del = hF_fal + mp.mpf("1.5") * mp.log(mp.pi)

    assert max_ker_err < mp.mpf("1e-45"), f"ker_err too large: {max_ker_err}"
    assert tau_sym_err < mp.mpf("1e-45"), f"tau_sym_err too large: {tau_sym_err}"
    assert M_sig_err < mp.mpf("1e-45"), f"M_sig_err too large: {M_sig_err}"
    assert eigs_im[0] > 0

    return {
        "Omega": Omega, "tau": tau, "M_sig": M_sig,
        "vol": vol, "hF_fal": hF_fal, "hF_del": hF_del,
        "ker_err": float(max_ker_err), "tau_sym_err": float(tau_sym_err),
        "M_sig_err": float(M_sig_err), "min_eig": float(eigs_im[0]),
    }


def main():
    f_k8 = [mp.mpf(1), mp.mpf(0), mp.mpf(-42), mp.mpf(-64), mp.mpf(105)]
    ratios = [(3,1),(5,1),(5,3),(7,1),(7,3),(7,5),(15,1),(15,7),(21,1),(21,5),(35,1),(35,3),(105,1)]
    J = np.block([[np.zeros((3, 3), dtype=int), np.eye(3, dtype=int)],
                  [-np.eye(3, dtype=int), np.zeros((3, 3), dtype=int)]])

    def to_real6(Om):
        M = mp.matrix(6, 6)
        for r in range(3):
            for c in range(6):
                M[r, c] = mp.re(Om[r, c])
                M[r + 3, c] = mp.im(Om[r, c])
        return M

    t0 = time.time()
    out = {}
    for A, B in ratios:
        rx = compute_period_matrix(f_k8, A, B, label=f"Q_{{{A},{B}}}(x)")
        # Dual y-projection cross-check!
        ry = compute_period_matrix(f_k8, B, A, label=f"Q_{{{A},{B}}}(y)")
        Om_y = mp.matrix(3, 6)
        for c in range(6):
            Om_y[0, c] = ry["Omega"][0, c]
            Om_y[1, c] = ry["Omega"][2, c]
            Om_y[2, c] = ry["Omega"][1, c]
        U_f = to_real6(rx["Omega"]) ** (-1) * to_real6(Om_y)
        U_int = np.array([[int(mp.nint(U_f[i, j])) for j in range(6)] for i in range(6)], dtype=int)
        U_err = float(max(abs(U_f[i, j] - U_int[i, j]) for i in range(6) for j in range(6)))
        is_sp = bool(np.array_equal(U_int.T @ J @ U_int, J))
        assert U_err < 1e-45 and is_sp, f"Dual-proj check failed for Q_{{{A},{B}}}: U_err={U_err}, sp={is_sp}"

        key = f"Q_{{{A},{B}}}"
        print(f"{key:8s}: ker={rx['ker_err']:.1e} sym={rx['tau_sym_err']:.1e} Ms={rx['M_sig_err']:.1e} "
              f"dualU={U_err:.1e} sp={is_sp} Vol={mp.nstr(rx['vol'], 10)} "
              f"hF_Fal<={mp.nstr(rx['hF_fal'], 7)} hF_Del<={mp.nstr(rx['hF_del'], 7)}")
        out[key] = {
            "A": A, "B": B,
            "Omega_re": [[mp.nstr(mp.re(rx["Omega"][r, c]), 52) for c in range(6)] for r in range(3)],
            "Omega_im": [[mp.nstr(mp.im(rx["Omega"][r, c]), 52) for c in range(6)] for r in range(3)],
            "M_sig": rx["M_sig"],
            "vol": mp.nstr(rx["vol"], 52),
            "hF_fal": mp.nstr(rx["hF_fal"], 20),
            "hF_del": mp.nstr(rx["hF_del"], 20),
            "dual_proj_U_err": U_err,
        }
    with open(str(Path(__file__).resolve().parent / "k8_all13_periods_55d.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"ALL 13/13 CURVES DUAL-PROJECTION CERTIFIED TO >45 DIGITS in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
