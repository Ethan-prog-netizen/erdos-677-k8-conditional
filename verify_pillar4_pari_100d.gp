/*
 * verify_pillar4_pari_100d.gp
 * ===========================
 * Independent 100-decimal-digit PARI/GP double-exponential (intnum) cross-check
 * of the FLINT 3.0 Taylor-ODE Pillar 4 certificates (pillar4_certs/k8_p4_cert_Q_*.json).
 *
 * Uses ZERO FLINT code, ZERO Taylor-series ODEs, and ZERO Python Gauss-Legendre code:
 * reads the exact Gaussian-rational contour segments from plans/k8_plan_Q_{A}_{B}.txt,
 * integrates every segment independently with PARI/GP's 115-digit intnum + Newton sheet
 * continuation, integrates the real infinity chart v = 1/y in [0, 1/y_M] via intnum,
 * assembles the real period matrix W = (w1, w2, w3), all r generators 2*u_1..2*u_r,
 * and 2*u_inf, applies canonical mod-W reduction into [-1/2, 1/2]^3 * W, and verifies
 * < 1e-95 agreement against EVERY certified_vectors_100d entry in the FLINT certificate!
 */

default(realprecision, 115);
default(parisizemax, "512M");

f_poly(t) = (t + 5)*(t + 3)*(t - 1)*(t - 7);
df_poly(t) = 4*t^3 - 84*t - 64;

refine_x(A, B, yv, x0) =
{
  my(yvf = yv * 1., rhs = (B/A)*f_poly(yvf), x = x0 * 1.);
  for(k = 1, 12,
    my(val = f_poly(x) - rhs, der = df_poly(x), step = val/der);
    x -= step;
    if(abs(step) < 1e-110*(1 + abs(x)), break);
  );
  if(abs(f_poly(x) - rhs) > 1e-98*(1 + abs(x)^4 + abs(rhs)),
    error("PARI Newton refinement failed!"));
  x;
};

eval_seg_pt(s, A, B, tm, dt, M, Xgrid) =
{
  my(u = (s + 1)*M + 1, idx = floor(u));
  if(idx < 1, idx = 1);
  if(idx > 2*M, idx = 2*M);
  my(frac = u - idx, x0 = Xgrid[idx]*(1 - frac) + Xgrid[idx+1]*frac);
  my(yv = tm + (dt/2)*s, xv = refine_x(A, B, yv, x0));
  my(inv_d = (dt/2) / (A * df_poly(xv)));
  [inv_d, xv * inv_d, yv * inv_d];
};

integrate_seg_pari(A, B, ta, tb, zm, tab) =
{
  my(tm = (ta + tb)/2., dt = (tb - ta)*1., M = 24);
  my(Xgrid = vector(2*M + 1));
  my(xm = refine_x(A, B, tm, zm));
  Xgrid[M + 1] = xm;
  my(xc = xm);
  for(j = 1, M,
    my(s = j / M, yv = tm + (dt/2)*s);
    xc = refine_x(A, B, yv, xc);
    Xgrid[M + 1 + j] = xc;
  );
  xc = xm;
  for(j = 1, M,
    my(s = -j / M, yv = tm + (dt/2)*s);
    xc = refine_x(A, B, yv, xc);
    Xgrid[M + 1 - j] = xc;
  );
  intnum(s = -1, 1, eval_seg_pt(s, A, B, tm, dt, M, Xgrid), tab);
};

eval_inf_pt(v, A, B, rho_inv) =
{
  my(vf = v * 1., v2 = vf*vf, v3 = v2*vf, v4 = v2*v2);
  my(rhs = (B/A)*(1 - 42*v2 - 64*v3 + 105*v4));
  my(u = rho_inv * 1.);
  for(k = 1, 12,
    my(val = u^4 - 42*u^2*v2 - 64*u*v3 + 105*v4 - rhs);
    my(der = 4*u^3 - 84*u*v2 - 64*v3);
    my(step = val/der);
    u -= step;
    if(abs(step) < 1e-110, break);
  );
  my(den = A * (4*u^3 - 84*u*v2 - 64*v3));
  [vf / den, u / den, 1 / den];
};

integrate_inf_pari(A, B, y_M) =
{
  my(rho_inv = (B/A)^(1/4));
  intnum(v = 0, 1/y_M, eval_inf_pt(v, A, B, rho_inv));
};

eval_spec_line(lines, line_idx, seg_I) =
{
  my(tok = strsplit(lines[line_idx], " "), cnt = eval(tok[2]), acc = [0, 0, 0]);
  for(k = 1, cnt,
    my(sid = eval(tok[3 + 3*(k-1)]) + 1);
    my(ci = eval(tok[4 + 3*(k-1)]), cc = eval(tok[5 + 3*(k-1)]));
    if(ci, acc += ci * seg_I[sid]);
    if(cc, acc += cc * conj(seg_I[sid]));
  );
  acc;
};

read_cert_vecs(path) =
{
  my(lines = readstr(path), out = List());
  for(i = 1, #lines,
    my(L = lines[i]);
    if(#strsplit(L, "\"vec\": [\"") >= 2,
      my(p1 = strsplit(L, "\"vec\": [\"")[2]);
      my(p2 = strsplit(p1, "\"]}")[1]);
      my(parts = strsplit(p2, "\", \""));
      listput(out, [eval(parts[1]), eval(parts[2]), eval(parts[3])]);
    );
  );
  Vec(out);
};

verify_curve(A, B, tab) =
{
  my(plan_path = Str("plans/k8_plan_Q_", A, "_", B, ".txt"));
  my(cert_path = Str("pillar4_certs/k8_p4_cert_Q_", A, "_", B, ".json"));
  my(lines = readstr(plan_path));
  my(hdr = apply(eval, strsplit(lines[1], " ")));
  my(r = hdr[3], y_M = hdr[4], n_segs = hdr[5]);

  my(seg_I = vector(n_segs));
  for(i = 1, n_segs,
    my(tok = apply(eval, strsplit(lines[1 + i], " ")));
    my(ta = tok[1]/tok[2] + I*(tok[3]/tok[4]));
    my(tb = tok[5]/tok[6] + I*(tok[7]/tok[8]));
    my(zm = tok[9] + I*tok[10]);
    seg_I[i] = integrate_seg_pari(A, B, ta, tb, zm, tab);
  );
  my(inf_I = integrate_inf_pari(A, B, y_M));

  my(base = 1 + n_segs);
  my(W_cols = vector(3));
  for(k = 1, 3,
    my(v = eval_spec_line(lines, base + k, seg_I));
    if(vecmax(abs(imag(v))) > 1e-95, error("PARI real period imag != 0!"));
    W_cols[k] = real(v);
  );
  my(Wmat = matconcat([W_cols[1]~, W_cols[2]~, W_cols[3]~]));
  my(Winv = Wmat^(-1));

  my(pari_vecs = vector(r + 4));
  for(i = 1, r,
    my(v = 2 * real(eval_spec_line(lines, base + 3 + i, seg_I)));
    my(c = Winv * v~);
    my(sh = [round(c[1]), round(c[2]), round(c[3])]);
    pari_vecs[i] = v - sh[1]*W_cols[1] - sh[2]*W_cols[2] - sh[3]*W_cols[3];
  );
  my(vinf = 2 * (real(eval_spec_line(lines, base + 3 + r + 1, seg_I)) + inf_I));
  my(cinf = Winv * vinf~);
  my(shinf = [round(cinf[1]), round(cinf[2]), round(cinf[3])]);
  pari_vecs[r + 1] = vinf - shinf[1]*W_cols[1] - shinf[2]*W_cols[2] - shinf[3]*W_cols[3];
  for(k = 1, 3, pari_vecs[r + 1 + k] = W_cols[k]);

  my(flint_vecs = read_cert_vecs(cert_path));
  if(#flint_vecs != r + 4, error("Vector count mismatch!"));
  my(max_err = 0.0);
  for(i = 1, r + 4,
    for(j = 1, 3,
      my(e = abs(pari_vecs[i][j] - flint_vecs[i][j]));
      if(e > max_err, max_err = e);
    );
  );
  if(max_err > 1e-95, error(Str("PARI vs FLINT 100d mismatch on Q_{", A, ",", B, "}: ", max_err)));
  printf("  [PARI 100d intnum] Q_{%d,%d} (r=%d, %d vecs): max |PARI - FLINT| = %.3e < 1e-95 PASS\n",
         A, B, r, r + 4, max_err);
};

{
  my(tab = intnuminit(-1, 1));
  my(curves = [[5,1], [3,1], [7,3], [7,5], [15,7], [35,3], [7,1], [5,3], [15,1], [21,1], [21,5], [35,1], [105,1]]);
  for(ci = 1, #curves,
    verify_curve(curves[ci][1], curves[ci][2], tab);
  );
  print("ALL PARI/GP 100-DIGIT CROSS-CHECKS PASSED (13/13 CURVES, < 1e-95)!");
}
quit;
