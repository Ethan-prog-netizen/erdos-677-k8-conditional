#!/usr/bin/env python3
"""
Test & verify our Faltings-Hriljac + Pencil-of-Conics + Riemann Theta canonical height
upper bound formula on Q_{3,1} (with Two-Conic 45-digit invariance check!).
"""
import math
import mpmath as mp
import numpy as np
from k8_periods_dual_proj import (
    poly_roots_hp, eval_poly, eval_poly_deriv,
    track_roots_along_segment, monodromy_around_branch,
    integrate_ray_pair_hp, symplectic_normal_form,
    pick_good_x_star, get_gl_nodes_weights, adaptive_subdivide,
)

mp.mp.dps = 50
F_COEFFS = [mp.mpf(1), mp.mpf(0), mp.mpf(-42), mp.mpf(-64), mp.mpf(105)]


class CurveAnalyticContext:
    """Holds Tretkoff-Tretkoff period matrix, spanning tree, and fast Abel-Jacobi integrator
    from P0 = (-5, -5) to ANY point P = [X : Y : Z] in Q_{A,B}(C)."""
    def __init__(self, A, B):
        self.A = A
        self.B = B
        self.lam = mp.mpf(A) / mp.mpf(B)
        df_coeffs = [F_COEFFS[i] * (4 - i) for i in range(4)]
        crit_y = poly_roots_hp(df_coeffs)
        crit_vals = [eval_poly(F_COEFFS, r) for r in crit_y]
        b_pts = []
        for v in crit_vals:
            poly_x = [self.lam * c for c in F_COEFFS[:-1]] + [self.lam * F_COEFFS[-1] - v]
            b_pts.extend(poly_roots_hp(poly_x))
        self.x_star = pick_good_x_star(b_pts)
        b_pts.sort(key=lambda z: float(mp.arg(z - self.x_star)))
        self.b_pts = b_pts
        self.b_pts_c = [complex(b) for b in b_pts]

        min_bdist = min(abs(b_pts[i] - b_pts[j]) for i in range(12) for j in range(i + 1, 12))
        min_sdist = min(abs(b_pts[i] - self.x_star) for i in range(12))
        r_loop = min(min_bdist, min_sdist) * mp.mpf("0.15")
        rhs_star = self.lam * eval_poly(F_COEFFS, self.x_star)
        self.y_star = poly_roots_hp(F_COEFFS[:-1] + [F_COEFFS[-1] - rhs_star])

        transpositions = []
        for k, bp in enumerate(b_pts):
            perm = monodromy_around_branch(F_COEFFS, self.lam, self.x_star, bp, self.y_star, r_loop)
            moved = [i for i in range(4) if perm[i] != i]
            transpositions.append((moved[0], moved[1]))
        self.transpositions = transpositions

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
                if i == j: continue
                p0 = pos_plus[i]
                mi = (pos_minus[i] - p0) % 18
                pj = (pos_plus[j] - p0) % 18
                mj = (pos_minus[j] - p0) % 18
                if (0 < pj < mi) and (mi < mj < 18): K[i][j] = 1
                elif (0 < mj < mi) and (mi < pj < 18): K[i][j] = -1

        T_symp, g = symplectic_normal_form(K)
        assert g == 3

        self.tree_adj = {}
        for e in tree_edges:
            s, k = edges[e]
            self.tree_adj.setdefault(('S', s), []).append((('B', k), e, +1))
            self.tree_adj.setdefault(('B', k), []).append((('S', s), e, -1))

        # Compute 12 ray-pair integrals I_pair[k] = int_{x_*}^{b_k} (sheet s0 - sheet s1)
        self.I_pair = []
        for k, bp in enumerate(b_pts):
            s0, s1 = transpositions[k]
            self.I_pair.append(integrate_ray_pair_hp(F_COEFFS, A, B, self.x_star, bp, b_pts, k, self.y_star, s0, s1))

        # Precompute sheet-to-sheet tree integrals I_sheet[s] = int_{(x_*, y_*[0])}^{(x_*, y_*[s])} omega!
        self.I_sheet = {}
        for s in range(4):
            self.I_sheet[s] = self._tree_integral(('S', 0), ('S', s))

        # Compute Omega = (Omega1 | Omega2) and tau
        I_fund = []
        for e in non_tree:
            s, k = edges[e]
            edge_list = [(e, +1)] + self._tree_path(('B', k), ('S', s))
            e_cnt = [0] * 24
            for ee, dd in edge_list: e_cnt[ee] += dd
            v = [mp.mpc(0)] * 3
            for kk in range(12):
                if e_cnt[2 * kk]:
                    for j in range(3): v[j] += e_cnt[2 * kk] * self.I_pair[kk][j]
            I_fund.append(v)

        Omega = mp.matrix(3, 6)
        for col in range(6):
            for idx in range(9):
                if T_symp[col][idx]:
                    for j in range(3):
                        Omega[j, col] += T_symp[col][idx] * I_fund[idx][j]

        Om1, Om2 = Omega[:, 0:3], Omega[:, 3:6]
        tau = Om1 ** (-1) * Om2
        im_tau = np.array([[float(mp.im(tau[i, j])) for j in range(3)] for i in range(3)])
        if np.linalg.eigvalsh(im_tau)[0] < 0:
            for col in range(3, 6):
                for j in range(3): Omega[j, col] = -Omega[j, col]
            Om2 = Omega[:, 3:6]
            tau = Om1 ** (-1) * Om2
        self.Omega = Omega
        self.Om1 = Om1
        self.Om1_inv = Om1 ** (-1)
        self.tau = tau
        self.Re_tau = mp.matrix([[mp.re(tau[i, j]) for j in range(3)] for i in range(3)])
        self.Im_tau = mp.matrix([[mp.im(tau[i, j]) for j in range(3)] for i in range(3)])
        self.Im_tau_inv = self.Im_tau ** (-1)

        # Precompute Cholesky factor L of Im_tau (Im_tau = L * L^T) for fast ellipsoid theta sum
        Y_np = np.array([[float(self.Im_tau[i, j]) for j in range(3)] for i in range(3)])
        self.L_chol = np.linalg.cholesky(Y_np)  # lower triangular: Y = L L^T
        self.L_chol_inv = np.linalg.inv(self.L_chol)

        # Base point P0 = (-5, -5) integral from (x_*, y_*[0])
        self.z_P0 = self._int_from_base_affine(mp.mpc(-5), mp.mpc(-5))

        # Find exact Riemann constant kappa_{P0} using 2*kappa = -AJ(K_C - 4*P0) = -AJ(G1+G2+G3)!
        zG1 = self.aj_nu_affine(mp.mpc(-5), mp.mpc(-3))
        zG2 = self.aj_nu_affine(mp.mpc(-5), mp.mpc(1))
        zG3 = self.aj_nu_affine(mp.mpc(-5), mp.mpc(7))
        half_KC = -mp.mpf("0.5") * (zG1 + zG2 + zG3)

        # Pick 3 test pairs (Q1, Q2) on Q_{A,B} (e.g. grid points!) to uniquely identify kappa_{P0} among 64 half-periods!
        test_pts = [(-5, -3), (-5, 1), (-3, -5), (-3, -3), (1, 7), (7, 1)]
        test_z = [self.aj_nu_affine(mp.mpc(x), mp.mpc(y)) for x, y in test_pts]
        pair_sums = [test_z[0] + test_z[2], test_z[1] + test_z[3], test_z[2] + test_z[4], test_z[0] + test_z[5]]

        best_kap = None
        best_err = mp.mpf("1e9")
        for mask in range(64):
            a = mp.matrix([(mask >> i) & 1 for i in range(3)])
            b = mp.matrix([(mask >> (i + 3)) & 1 for i in range(3)])
            kap = half_KC + mp.mpf("0.5") * (a + self.tau * b)
            # Quick check at 25 dps
            with mp.workdps(25):
                err = max(self.theta_tilde(ps + kap, R2_bound=22.0) for ps in pair_sums)
            if err < best_err:
                best_err = err
                best_kap = kap
        # Verify best_kap at full precision!
        full_err = max(self.theta_tilde(ps + best_kap) for ps in pair_sums)
        assert full_err < mp.mpf("1e-20"), f"Failed to identify kappa_P0! full_err={full_err}"
        self.kappa = best_kap
        print(f"Identified exact Riemann constant kappa_P0: theta vanishing err = {float(full_err):.2e}")

    def _tree_path(self, src, dst):
        parent = {src: None}
        q = [src]
        while q:
            u = q.pop(0)
            if u == dst: break
            for w, e, d in self.tree_adj[u]:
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

    def _tree_integral(self, src, dst):
        edge_list = self._tree_path(src, dst)
        e_cnt = [0] * 24
        for ee, dd in edge_list: e_cnt[ee] += dd
        v = [mp.mpc(0)] * 3
        for kk in range(12):
            assert e_cnt[2 * kk] + e_cnt[2 * kk + 1] == 0
            if e_cnt[2 * kk]:
                for j in range(3): v[j] += e_cnt[2 * kk] * self.I_pair[kk][j]
        return v

    def _safe_polyline(self, x0_c, x1_c):
        """Return a short polyline from x0_c to x1_c staying well clear of all 12 branch points."""
        def seg_clear(a, b):
            v = b - a
            L2 = abs(v) ** 2
            if L2 == 0: return True
            for bp in self.b_pts_c:
                t = max(0.0, min(1.0, ((bp - a).real * v.real + (bp - a).imag * v.imag) / L2))
                if abs(a + t * v - bp) < 0.08:
                    return False
            return True
        if seg_clear(x0_c, x1_c):
            return [x0_c, x1_c]
        # Try single waypoint above or below
        for y_off in [2.5, -2.5, 5.0, -5.0, 1.2, -1.2]:
            mid = 0.5 * (x0_c + x1_c) + complex(0, y_off)
            if seg_clear(x0_c, mid) and seg_clear(mid, x1_c):
                return [x0_c, mid, x1_c]
        # Two-waypoint bridge above all branch points
        y_hi = max(abs(b.imag) for b in self.b_pts_c) + 3.0
        w1 = complex(x0_c.real, y_hi)
        w2 = complex(x1_c.real, y_hi)
        return [x0_c, w1, w2, x1_c]

    def _int_segment_single_sheet(self, xa, xb, y_start_all, sheet_idx):
        """Integrate omega along [xa, xb] on sheet_idx, returning (I[3], y_end_all)."""
        segs_c = adaptive_subdivide(complex(xa), complex(xb), self.b_pts_c)
        seg_ts = [mp.mpf(0)]
        L = abs(complex(xb) - complex(xa))
        for sa, sb in segs_c:
            seg_ts.append(mp.mpf(abs(sb - complex(xa)) / L) if L > 0 else mp.mpf(1))
        seg_ts[-1] = mp.mpf(1)

        N_gl = 68
        nodes, weights = get_gl_nodes_weights(N_gl)
        I_tot = [mp.mpc(0)] * 3
        y_cur = [complex(y) for y in y_start_all]

        def refine(xv, yg):
            rhs = self.lam * eval_poly(F_COEFFS, xv)
            y = mp.mpc(yg)
            for _ in range(12):
                step = (eval_poly(F_COEFFS, y) - rhs) / eval_poly_deriv(F_COEFFS, y)
                y -= step
                if abs(step) < mp.mpf(10) ** (-(mp.mp.dps - 3)):
                    break
            return y

        for i in range(len(seg_ts) - 1):
            p0 = xa + (xb - xa) * seg_ts[i]
            p1 = xa + (xb - xa) * seg_ts[i + 1]
            xc, xh = (p0 + p1) / 2, (p1 - p0) / 2
            y_walk = y_cur
            x_prev = complex(p0)
            for nd, wt in zip(nodes, weights):
                xv = xc + xh * nd
                xvc = complex(xv)
                y_walk = track_roots_along_segment(F_COEFFS, self.lam, x_prev, xvc, y_walk)
                x_prev = xvc
                y1 = refine(xv, y_walk[sheet_idx])
                dfy1 = mp.mpf(self.B) * eval_poly_deriv(F_COEFFS, y1)
                w_dx = wt * xh
                I_tot[0] += w_dx / dfy1
                I_tot[1] += w_dx * xv / dfy1
                I_tot[2] += w_dx * y1 / dfy1
            y_cur = track_roots_along_segment(F_COEFFS, self.lam, x_prev, complex(p1), y_walk)
        return I_tot, y_cur

    def _int_from_base_affine(self, x1, y1):
        """Integrate omega from (x_*, y_*[0]) to affine point (x1, y1) on Q_{A,B}(C)."""
        poly_c = self._safe_polyline(complex(self.x_star), complex(x1))
        # First track all 4 sheets forward along polyline to see which sheet lands on y1!
        y_walk = [complex(y) for y in self.y_star]
        for k in range(len(poly_c) - 1):
            y_walk = track_roots_along_segment(F_COEFFS, self.lam, poly_c[k], poly_c[k + 1], y_walk)
        dists = [abs(y - complex(y1)) for y in y_walk]
        s_hit = int(np.argmin(dists))
        assert dists[s_hit] < 1e-6, f"Point ({x1},{y1}) did not match any sheet! dists={dists}"

        # Now integrate along polyline on sheet s_hit, starting from (x_*, y_*[s_hit])!
        pts_hp = [self.x_star] + [mp.mpc(p.real, p.imag) for p in poly_c[1:-1]] + [mp.mpc(x1)]
        I_tot = list(self.I_sheet[s_hit])
        y_cur = [complex(y) for y in self.y_star]
        for k in range(len(pts_hp) - 1):
            I_seg, y_cur = self._int_segment_single_sheet(pts_hp[k], pts_hp[k + 1], y_cur, s_hit)
            for j in range(3): I_tot[j] += I_seg[j]
        return mp.matrix(I_tot)

    def _int_from_base_infty(self, zeta):
        """Integrate omega from (x_*, y_*[0]) to P_inf = [1 : zeta : 0] (zeta^4 = A/B)."""
        # Go to x_M = 25 on the sheet where y/x -> zeta, then integrate v = 1/x from 1/25 to 0!
        xM = mp.mpc(25)
        rhsM = self.lam * eval_poly(F_COEFFS, xM)
        rootsM = poly_roots_hp(F_COEFFS[:-1] + [F_COEFFS[-1] - rhsM])
        # Pick root closest to zeta * xM
        yM = min(rootsM, key=lambda r: abs(r / xM - zeta))
        I_base = self._int_from_base_affine(xM, yM)
        # Integrate v = 1/x from v = 1/25 down to 0, where y = u(v)/v and f_hom(u, v) = lam * f_hom(1, v)!
        # Note: omega_1 = dx/(B f'(y)) = (-dv/v^2) / (B * v^{-3} * df_u(u, v)) = -v dv / (B df_u(u, v))
        # omega_2 = x omega_1 = -dv / (B df_u(u, v)), omega_3 = y omega_1 = -u dv / (B df_u(u, v))!
        # Wait: CHECK! f_hom(u, v) = u^4 - 42 u^2 v^2 - 64 u v^3 + 105 v^4,
        # so df_u(u, v) = 4 u^3 - 84 u v^2 - 64 v^3 = v^3 f'(u/v)!
        # So dx/(B f'(y)) = (-dv/v^2) / (B * df_u(u,v) / v^3) = -v dv / (B df_u(u, v))! YES!!
        N_gl = 68
        nodes, weights = get_gl_nodes_weights(N_gl)
        v_max = mp.mpf(1) / 25
        # v goes from v_max down to 0: v = v_max * (1 - nd) / 2, dv = -v_max/2 * d(nd)
        # So -dv = +(v_max / 2) * d(nd)!
        I_inf = [mp.mpc(0)] * 3
        u_cur = yM / xM
        for nd, wt in zip(nodes, weights):
            v = v_max * (1 - nd) / 2
            rhs = self.lam * (1 - 42 * v**2 - 64 * v**3 + 105 * v**4)
            u = u_cur
            for _ in range(12):
                val = u**4 - 42 * u**2 * v**2 - 64 * u * v**3 + 105 * v**4 - rhs
                der = 4 * u**3 - 84 * u * v**2 - 64 * v**3
                step = val / der
                u -= step
                if abs(step) < mp.mpf(10) ** (-(mp.mp.dps - 3)): break
            u_cur = u
            dfu = mp.mpf(self.B) * (4 * u**3 - 84 * u * v**2 - 64 * v**3)
            w_mdv = wt * (v_max / 2)  # represents -dv along v: v_max -> 0
            I_inf[0] += w_mdv * v / dfu
            I_inf[1] += w_mdv / dfu
            I_inf[2] += w_mdv * u / dfu
        return I_base + mp.matrix(I_inf)

    def aj_nu_affine(self, x1, y1):
        return self.Om1_inv * (self._int_from_base_affine(x1, y1) - self.z_P0)

    def aj_nu_infty(self, zeta):
        return self.Om1_inv * (self._int_from_base_infty(zeta) - self.z_P0)

    def theta_tilde(self, z_vec, R2_bound=42.0):
        """Evaluate invariant |theta_tilde(z, tau)| = exp(-pi Im(z)^T Y^{-1} Im(z)) |theta(z, tau)|
        using exact Cholesky ellipsoid enumeration with tail < exp(-pi * R2_bound)!"""
        # Reduce z modulo Z^3 + tau Z^3 so y = Y^{-1} Im(z) in [-1/2, 1/2]^3
        im_z = mp.matrix([mp.im(z_vec[i]) for i in range(3)])
        y_raw = self.Im_tau_inv * im_z
        k_shift = mp.matrix([mp.nint(y_raw[i]) for i in range(3)])
        z_red = z_vec - self.tau * k_shift
        re_z = mp.matrix([mp.re(z_red[i]) - mp.nint(mp.re(z_red[i])) for i in range(3)])
        im_z = mp.matrix([mp.im(z_red[i]) for i in range(3)])
        y = self.Im_tau_inv * im_z

        # Enumerate integer n in Z^3 such that (n + y)^T Y (n + y) <= R2_bound
        # Since Y = L L^T, ||L^T (n + y)||_2^2 <= R2_bound!
        # Let R = sqrt(R2_bound); bound each n_i via max |(L^{-T}) e_i| * R
        y_f = np.array([float(y[i]) for i in range(3)])
        R = math.sqrt(R2_bound)
        # Rows of L_chol_inv^T: ||v|| <= R => |n_i + y_i| <= R * ||row_i(L^{-T})||_2
        LT_inv = self.L_chol_inv.T
        n_bounds = [int(math.ceil(R * np.linalg.norm(LT_inv[i, :]))) + 1 for i in range(3)]
        Y_f = self.L_chol @ self.L_chol.T

        pi = mp.pi
        two_pi = 2 * pi
        S = mp.mpc(0)
        X00, X01, X02 = self.Re_tau[0, 0], self.Re_tau[0, 1], self.Re_tau[0, 2]
        X11, X12, X22 = self.Re_tau[1, 1], self.Re_tau[1, 2], self.Re_tau[2, 2]
        Y00, Y01, Y02 = self.Im_tau[0, 0], self.Im_tau[0, 1], self.Im_tau[0, 2]
        Y11, Y12, Y22 = self.Im_tau[1, 1], self.Im_tau[1, 2], self.Im_tau[2, 2]
        x0, x1, x2 = re_z[0], re_z[1], re_z[2]
        y0, y1, y2 = y[0], y[1], y[2]

        for n0 in range(-n_bounds[0], n_bounds[0] + 1):
            v0f = n0 + y_f[0]
            for n1 in range(-n_bounds[1], n_bounds[1] + 1):
                v1f = n1 + y_f[1]
                for n2 in range(-n_bounds[2], n_bounds[2] + 1):
                    v2f = n2 + y_f[2]
                    qf = (v0f * (Y_f[0, 0] * v0f + 2 * Y_f[0, 1] * v1f + 2 * Y_f[0, 2] * v2f)
                          + v1f * (Y_f[1, 1] * v1f + 2 * Y_f[1, 2] * v2f) + Y_f[2, 2] * v2f * v2f)
                    if qf > R2_bound:
                        continue
                    v0, v1, v2 = n0 + y0, n1 + y1, n2 + y2
                    q_hp = (v0 * (Y00 * v0 + 2 * Y01 * v1 + 2 * Y02 * v2)
                            + v1 * (Y11 * v1 + 2 * Y12 * v2) + Y22 * v2 * v2)
                    ph_hp = (n0 * (X00 * n0 + 2 * X01 * n1 + 2 * X02 * n2)
                             + n1 * (X11 * n1 + 2 * X12 * n2) + X22 * n2 * n2)
                    lin_hp = n0 * x0 + n1 * x1 + n2 * x2
                    S += mp.exp(-pi * q_hp + 1j * (pi * ph_hp + two_pi * lin_hp))
        return abs(S)


def conic_pencil_archimedean(ctx, P_aff, Q_aff, ell_P_coeffs, ell_Q_coeffs, F_pts):
    """Compute archimedean quantity A(P, Q; s_P, s_Q) = -log||s_P(P)|| - log||s_Q(Q)|| + 2 g_Ar(P, Q)
    using conic pencil through 4 base points F_pts = [F1, F2, F3, F4] on Q_{A,B}!
    ell_coeffs = (a, b, c) for linear form a*X + b*Y + c*Z.
    """
    F1, F2, F3, F4 = [tuple(mp.mpc(c) for c in pt) for pt in F_pts]
    # Line through A=(xA, yA) and B=(xB, yB): (yA - yB)*x + (xB - xA)*y + (xA*yB - xB*yA)
    def line_coeffs(pA, pB):
        return (pA[1] - pB[1], pB[0] - pA[0], pA[0] * pB[1] - pB[0] * pA[1])

    def mul_lines(L1, L2):
        # Returns dict (i, j) -> coeff of x^i y^j
        a1, b1, c1 = L1
        a2, b2, c2 = L2
        return {
            (2, 0): a1 * a2, (1, 1): a1 * b2 + b1 * a2, (0, 2): b1 * b2,
            (1, 0): a1 * c2 + c1 * a2, (0, 1): b1 * c2 + c1 * b2, (0, 0): c1 * c2,
        }

    def eval_conic(C, x, y):
        return (C[(2, 0)] * x * x + C[(1, 1)] * x * y + C[(0, 2)] * y * y
                + C[(1, 0)] * x + C[(0, 1)] * y + C[(0, 0)])

    def grad_conic(C, x, y):
        return (2 * C[(2, 0)] * x + C[(1, 1)] * y + C[(1, 0)],
                C[(1, 1)] * x + 2 * C[(0, 2)] * y + C[(0, 1)])

    C1 = mul_lines(line_coeffs(F1, F2), line_coeffs(F3, F4))
    C2 = mul_lines(line_coeffs(F1, F3), line_coeffs(F2, F4))

    xP, yP = mp.mpc(P_aff[0]), mp.mpc(P_aff[1])
    xQ, yQ = mp.mpc(Q_aff[0]), mp.mpc(Q_aff[1])
    c1Q, c2Q = eval_conic(C1, xQ, yQ), eval_conic(C2, xQ, yQ)
    c1P, c2P = eval_conic(C1, xP, yP), eval_conic(C2, xP, yP)
    CQ = {k: c2Q * C1[k] - c1Q * C2[k] for k in C1}
    CP = {k: c2P * C1[k] - c1P * C2[k] for k in C1}

    # Find residual 3 points of C(x, y) = 0 cap A*f(x) = B*f(y) outside {F1, F2, F3, F4, pt0}
    # Parametrize conic C through F1 = (x1, y1) via y = y1 + t * (x - x1)!
    def residual_3_points(C, known_pts):
        x1, y1 = F1
        # Plug x = x1 + u, y = y1 + t*u into C(x, y) = 0:
        # Since C(x1, y1) = 0, C(x1+u, y1+t*u) = u * [ (C_x(F1) + t*C_y(F1)) + u * (C20 + C11*t + C02*t^2) ] = 0
        # => u(t) = -(Cx1 + Cy1*t) / (C20 + C11*t + C02*t^2)
        # Homogeneous in P^2: X(t) = x1*D(t) + N(t), Y(t) = y1*D(t) + t*N(t), Z(t) = D(t)
        # where D(t) = C20 + C11*t + C02*t^2, N(t) = -(Cx1 + Cy1*t)!
        Cx1, Cy1 = grad_conic(C, x1, y1)
        D = [C[(0, 2)], C[(1, 1)], C[(2, 0)]]  # highest deg first: t^2, t, 1
        N = [-Cy1, -Cx1]  # t, 1

        def poly_add(p, q):
            m = max(len(p), len(q))
            p = [mp.mpc(0)] * (m - len(p)) + p
            q = [mp.mpc(0)] * (m - len(q)) + q
            return [a + b for a, b in zip(p, q)]

        def poly_mul(p, q):
            res = [mp.mpc(0)] * (len(p) + len(q) - 1)
            for i, a in enumerate(p):
                for j, b in enumerate(q):
                    res[i + j] += a * b
            return res

        def poly_scale(p, s):
            return [a * s for a in p]

        X = poly_add(poly_scale(D, x1), N)
        Y = poly_add(poly_scale(D, y1), poly_mul([mp.mpc(1), mp.mpc(0)], N))
        Z = D

        def f_hom_poly(U, Zp):
            # (U + 5Z)(U + 3Z)(U - Z)(U - 7Z)
            f1 = poly_add(U, poly_scale(Zp, 5))
            f2 = poly_add(U, poly_scale(Zp, 3))
            f3 = poly_add(U, poly_scale(Zp, -1))
            f4 = poly_add(U, poly_scale(Zp, -7))
            return poly_mul(poly_mul(f1, f2), poly_mul(f3, f4))

        P8 = poly_add(poly_scale(f_hom_poly(X, Z), ctx.A), poly_scale(f_hom_poly(Y, Z), -ctx.B))
        # Strip tiny leading zeros
        while len(P8) > 1 and abs(P8[0]) < mp.mpf("1e-35"):
            P8.pop(0)
        # Known t values: for F1, t = -Cx1 / Cy1 (tangent at F1); for other known (xk, yk), t = (yk - y1)/(xk - x1)
        t_known = [-Cx1 / Cy1]
        for pt in known_pts:
            if pt == F1: continue
            t_known.append((pt[1] - y1) / (pt[0] - x1))

        # Deflate P8 by the 5 known roots using synthetic division!
        P_rem = list(P8)
        for tk in t_known:
            val_chk = eval_poly(P_rem, tk)
            assert abs(val_chk) < mp.mpf("1e-30") * max(abs(c) for c in P_rem), f"Root check failed: {val_chk}"
            # Divide by (t - tk)
            q_poly = [P_rem[0]]
            for c in P_rem[1:-1]:
                q_poly.append(q_poly[-1] * tk + c)
            P_rem = q_poly
        assert len(P_rem) == 4, f"Expected cubic remainder, got deg {len(P_rem)-1}"
        t_roots = poly_roots_hp(P_rem)
        pts_out = []
        for tr in t_roots:
            # Refine tr on P8!
            for _ in range(8):
                step = eval_poly(P8, tr) / eval_poly_deriv(P8, tr)
                tr -= step
            xv = eval_poly(X, tr) / eval_poly(Z, tr)
            yv = eval_poly(Y, tr) / eval_poly(Z, tr)
            # Check on curve!
            err_c = abs(ctx.A * eval_poly(F_COEFFS, xv) - ctx.B * eval_poly(F_COEFFS, yv))
            assert err_c < mp.mpf("1e-35") * (1 + abs(xv)**4 + abs(yv)**4), f"Residual point off curve: {err_c}"
            pts_out.append((xv, yv))
        return pts_out

    E1 = residual_3_points(CQ, [F1, F2, F3, F4, (xQ, yQ)])
    E2 = residual_3_points(CP, [F1, F2, F3, F4, (xP, yP)])

    # Compute Jacobian derivative ratios at Q and P!
    # F(x, y) = A*f(x) - B*f(y) => Fx = A*f'(x), Fy = -B*f'(y)
    # Note: our omega_1 = dx/(B f'(y)) = -dx/Fy = -eta_1; |dh/s| is invariant under sign!
    FxQ, FyQ = ctx.A * eval_poly_deriv(F_COEFFS, xQ), -ctx.B * eval_poly_deriv(F_COEFFS, yQ)
    FxP, FyP = ctx.A * eval_poly_deriv(F_COEFFS, xP), -ctx.B * eval_poly_deriv(F_COEFFS, yP)
    CQx, CQy = grad_conic(CQ, xQ, yQ)
    CPx, CPy = grad_conic(CP, xP, yP)

    ellQ = ell_Q_coeffs[0] * xQ + ell_Q_coeffs[1] * yQ + ell_Q_coeffs[2]
    ellP = ell_P_coeffs[0] * xP + ell_P_coeffs[1] * yP + ell_P_coeffs[2]

    dh_sQ = abs((CQx * FyQ - CQy * FxQ) / (eval_conic(CP, xQ, yQ) * ellQ))
    d1h_sP = abs((CPx * FyP - CPy * FxP) / (eval_conic(CQ, xP, yP) * ellP))

    # Compute AJ images in normalized coordinates!
    zP = ctx.aj_nu_affine(xP, yP)
    zQ = ctx.aj_nu_affine(xQ, yQ)  # 0 if Q = P0
    zE1 = sum((ctx.aj_nu_affine(ex, ey) for ex, ey in E1), mp.matrix([0, 0, 0]))
    zE2 = sum((ctx.aj_nu_affine(ex, ey) for ex, ey in E2), mp.matrix([0, 0, 0]))

    # Theta tilde arguments: z - E_k - kappa
    t_P_E1 = ctx.theta_tilde(zP - zE1 - ctx.kappa)
    t_Q_E1 = ctx.theta_tilde(zQ - zE1 - ctx.kappa)
    t_P_E2 = ctx.theta_tilde(zP - zE2 - ctx.kappa)
    t_Q_E2 = ctx.theta_tilde(zQ - zE2 - ctx.kappa)

    A_val = mp.log(d1h_sP) + mp.log(dh_sQ) + mp.log((t_P_E1 * t_Q_E2) / (t_Q_E1 * t_P_E2))
    return A_val, (t_P_E1, t_Q_E1, t_P_E2, t_Q_E2)


if __name__ == "__main__":
    ctx = CurveAnalyticContext(3, 1)
    # Test TWO COMPLETELY DIFFERENT conic pencils on Q_{3,1} for G1 = [(-5, -3) - (-5, -5)]!
    P = (-5, -3)
    Q = (-5, -5)
    ell_P = (0, 0, 1)  # Z = 1 (s_P = eta_1)
    ell_Q = (0, 0, 1)  # Z = 1 (s_Q = eta_1)
    pencil1 = [(7, -3), (-3, -5), (-3, 1), (1, 7)]
    pencil2 = [(7, 1), (-3, 7), (1, -5), (-5, 1)]
    A1, th1 = conic_pencil_archimedean(ctx, P, Q, ell_P, ell_Q, pencil1)
    A2, th2 = conic_pencil_archimedean(ctx, P, Q, ell_P, ell_Q, pencil2)
    print(f"G1 = (-5,-3) on Q_{{3,1}}:")
    print(f"  Pencil 1: A = {mp.nstr(A1, 45)}")
    print(f"  Pencil 2: A = {mp.nstr(A2, 45)}")
    print(f"  |A1 - A2|   = {float(abs(A1 - A2)):.2e}")
    # Also test G10 = (1, 1) with two pencils!
    P2 = (1, 1)
    A3, _ = conic_pencil_archimedean(ctx, P2, Q, ell_P, ell_Q, pencil1)
    A4, _ = conic_pencil_archimedean(ctx, P2, Q, ell_P, ell_Q, pencil2)
    print(f"G10 = (1,1) on Q_{{3,1}}:")
    print(f"  Pencil 1: A = {mp.nstr(A3, 45)}")
    print(f"  Pencil 2: A = {mp.nstr(A4, 45)}")
    print(f"  |A3 - A4|   = {float(abs(A3 - A4)):.2e}")
