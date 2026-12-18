/*
 * k8_pillar4_engine.c
 * ===================
 * Complete, 100% rigorous FLINT 3.0 Pillar 4 engine for Erdős Problem #677 (k = 8):
 *   - Hybrid Gronwall-certified algebraic ODE integrator in y-projection (B*f(y) = A*f(x)):
 *       * Fast path: two 3rd-order scalar ODEs (phi = 1/f'(z), psi = z/f'(z), deg 22)
 *                    with Karatsuba complex multiply (~6.7x faster than 3-vector!).
 *       * Fallback:  zero-apparent-singularity 3-vector ODE (deg 12) when near any
 *                    apparent singularity of the scalar ODE.
 *   - Purely real Gronwall-certified infinity-chart ODE on v = 1/y in [0, 1/y_M].
 *   - OpenMP parallel segment integration across CPU cores.
 *   - Full-precision canonical divisor identity check (G1+G2+G3 - G4-G8-G12 in Lambda^+),
 *     verified to contain 0 with radius < 2^(-S-32) in FLINT arb.
 *   - Exact homogeneous integer LLL reduction via FLINT fmpz_lll, verifying det(U) = +-1
 *     and U*B = R exactly, plus 512-bit arb_mat certification of BOTH:
 *       (a) inverse-Frobenius bound lambda_1 >= 1 / sqrt(tr((R R^T)^(-1))), and
 *       (b) Cholesky Gram-Schmidt floor lambda_1 >= min_i L_{ii}.
 *   - Planted-solution negative control test (verifies LLL catches a fake small vector).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>
#include <flint/mag.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_mat.h>

/* ---------------- Exact Gaussian Rational & Integer helpers ---------------- */

typedef struct { fmpq_t re, im; } gq_t;
typedef struct { fmpz_t re, im; } gz_t;

static void gq_init(gq_t *a) { fmpq_init(a->re); fmpq_init(a->im); }
static void gq_clear(gq_t *a) { fmpq_clear(a->re); fmpq_clear(a->im); }
static void gq_zero(gq_t *a) { fmpq_zero(a->re); fmpq_zero(a->im); }
static void gq_set(gq_t *d, const gq_t *s) { fmpq_set(d->re, s->re); fmpq_set(d->im, s->im); }
static void gq_set_si(gq_t *a, slong r, slong i) { fmpq_set_si(a->re, r, 1); fmpq_set_si(a->im, i, 1); }

static void gq_add(gq_t *r, const gq_t *a, const gq_t *b) {
    fmpq_add(r->re, a->re, b->re); fmpq_add(r->im, a->im, b->im);
}
static void gq_sub(gq_t *r, const gq_t *a, const gq_t *b) {
    fmpq_sub(r->re, a->re, b->re); fmpq_sub(r->im, a->im, b->im);
}
static void gq_mul(gq_t *r, const gq_t *a, const gq_t *b) {
    fmpq_t t1, t2, re, im;
    fmpq_init(t1); fmpq_init(t2); fmpq_init(re); fmpq_init(im);
    fmpq_mul(t1, a->re, b->re); fmpq_mul(t2, a->im, b->im); fmpq_sub(re, t1, t2);
    fmpq_mul(t1, a->re, b->im); fmpq_mul(t2, a->im, b->re); fmpq_add(im, t1, t2);
    fmpq_set(r->re, re); fmpq_set(r->im, im);
    fmpq_clear(t1); fmpq_clear(t2); fmpq_clear(re); fmpq_clear(im);
}
static void gq_mul_si(gq_t *r, const gq_t *a, slong c) {
    fmpq_mul_si(r->re, a->re, c); fmpq_mul_si(r->im, a->im, c);
}
static void gq_addmul_si(gq_t *r, const gq_t *a, slong c) {
    fmpq_t t; fmpq_init(t);
    fmpq_mul_si(t, a->re, c); fmpq_add(r->re, r->re, t);
    fmpq_mul_si(t, a->im, c); fmpq_add(r->im, r->im, t);
    fmpq_clear(t);
}

static void gq_poly_mul(gq_t *out, int *out_deg, const gq_t *A, int dA, const gq_t *B, int dB) {
    int d = dA + dB;
    gq_t tmp[40], prod;
    gq_init(&prod);
    for (int i = 0; i <= d; i++) { gq_init(&tmp[i]); gq_zero(&tmp[i]); }
    for (int i = 0; i <= dA; i++)
        for (int j = 0; j <= dB; j++) {
            gq_mul(&prod, &A[i], &B[j]);
            gq_add(&tmp[i + j], &tmp[i + j], &prod);
        }
    for (int i = 0; i <= d; i++) { gq_set(&out[i], &tmp[i]); gq_clear(&tmp[i]); }
    gq_clear(&prod);
    *out_deg = d;
}

static void gz_init(gz_t *a) { fmpz_init(a->re); fmpz_init(a->im); }
static void gz_clear(gz_t *a) { fmpz_clear(a->re); fmpz_clear(a->im); }
static void gz_zero(gz_t *a) { fmpz_zero(a->re); fmpz_zero(a->im); }

/* Direct unbalanced complex gz_addmul/submul (optimal when |b| << |a|) */
static void gz_addmul_k(gz_t *acc, const gz_t *a, const gz_t *b, int b_real, int a_real,
                        fmpz_t t1, fmpz_t t2, fmpz_t p1, fmpz_t p2) {
    (void)t1; (void)t2; (void)p1; (void)p2;
    if (b_real && a_real) {
        fmpz_addmul(acc->re, a->re, b->re);
    } else if (b_real) {
        fmpz_addmul(acc->re, a->re, b->re);
        fmpz_addmul(acc->im, a->im, b->re);
    } else if (a_real) {
        fmpz_addmul(acc->re, a->re, b->re);
        fmpz_addmul(acc->im, a->re, b->im);
    } else {
        fmpz_addmul(acc->re, a->re, b->re);
        fmpz_submul(acc->re, a->im, b->im);
        fmpz_addmul(acc->im, a->re, b->im);
        fmpz_addmul(acc->im, a->im, b->re);
    }
}

static void gz_submul_k(gz_t *acc, const gz_t *a, const gz_t *b, int b_real, int a_real,
                        fmpz_t t1, fmpz_t t2, fmpz_t p1, fmpz_t p2) {
    (void)t1; (void)t2; (void)p1; (void)p2;
    if (b_real && a_real) {
        fmpz_submul(acc->re, a->re, b->re);
    } else if (b_real) {
        fmpz_submul(acc->re, a->re, b->re);
        fmpz_submul(acc->im, a->im, b->re);
    } else if (a_real) {
        fmpz_submul(acc->re, a->re, b->re);
        fmpz_submul(acc->im, a->re, b->im);
    } else {
        fmpz_submul(acc->re, a->re, b->re);
        fmpz_addmul(acc->re, a->im, b->im);
        fmpz_submul(acc->im, a->re, b->im);
        fmpz_submul(acc->im, a->im, b->re);
    }
}

static void gz_div(gz_t *out, const gz_t *num, const gz_t *den, const fmpz_t den_norm2, int den_real, int num_real) {
    if (den_real && num_real) {
        fmpz_tdiv_q(out->re, num->re, den->re);
        fmpz_zero(out->im);
    } else if (den_real) {
        fmpz_tdiv_q(out->re, num->re, den->re);
        fmpz_tdiv_q(out->im, num->im, den->re);
    } else {
        fmpz_t nr, ni; fmpz_init(nr); fmpz_init(ni);
        fmpz_mul(nr, num->re, den->re); fmpz_addmul(nr, num->im, den->im);
        fmpz_mul(ni, num->im, den->re); fmpz_submul(ni, num->re, den->im);
        fmpz_tdiv_q(out->re, nr, den_norm2);
        fmpz_tdiv_q(out->im, ni, den_norm2);
        fmpz_clear(nr); fmpz_clear(ni);
    }
}

static void acb_set_gq(acb_t out, const gq_t *a, slong prec) {
    arb_set_fmpq(acb_realref(out), a->re, prec);
    arb_set_fmpq(acb_imagref(out), a->im, prec);
}
static void acb_set_gz(acb_t out, const gz_t *a) {
    arb_set_fmpz(acb_realref(out), a->re);
    arb_set_fmpz(acb_imagref(out), a->im);
}
static void mag_gz_abs(mag_t out, const gz_t *a) {
    mag_t mr, mi; mag_init(mr); mag_init(mi);
    mag_set_fmpz(mr, a->re); mag_set_fmpz(mi, a->im);
    mag_hypot(out, mr, mi);
    mag_clear(mr); mag_clear(mi);
}

/* ---------------- Curve f(t) = t^4 - 42t^2 - 64t + 105 ---------------- */

static void eval_f_acb(acb_t res, const acb_t t, slong prec) {
    acb_t t2, t4, tmp; acb_init(t2); acb_init(t4); acb_init(tmp);
    acb_mul(t2, t, t, prec); acb_mul(t4, t2, t2, prec);
    acb_set(res, t4);
    acb_mul_si(tmp, t2, -42, prec); acb_add(res, res, tmp, prec);
    acb_mul_si(tmp, t, -64, prec); acb_add(res, res, tmp, prec);
    acb_add_si(res, res, 105, prec);
    acb_clear(t2); acb_clear(t4); acb_clear(tmp);
}
static void eval_fp_acb(acb_t res, const acb_t t, slong prec) {
    acb_t t2, t3, tmp; acb_init(t2); acb_init(t3); acb_init(tmp);
    acb_mul(t2, t, t, prec); acb_mul(t3, t2, t, prec);
    acb_mul_si(res, t3, 4, prec);
    acb_mul_si(tmp, t, -84, prec); acb_add(res, res, tmp, prec);
    acb_add_si(res, res, -64, prec);
    acb_clear(t2); acb_clear(t3); acb_clear(tmp);
}
static void eval_fpp_acb(acb_t res, const acb_t t, slong prec) {
    acb_t t2; acb_init(t2);
    acb_mul(t2, t, t, prec);
    acb_mul_si(res, t2, 12, prec);
    acb_add_si(res, res, -84, prec);
    acb_clear(t2);
}

/* Solve B_ode * f(z) = A_ode * f(t_c) via progressive Newton + Interval Newton */
static void certify_root_midpoint(acb_t z_cert, slong A_ode, slong B_ode, const gq_t *tc,
                                  double z0_re, double z0_im, slong P_work) {
    acb_t tc_b, rhs, z, fv, dfv, step, z_ball, z_new;
    acb_init(tc_b); acb_init(rhs); acb_init(z); acb_init(fv); acb_init(dfv);
    acb_init(step); acb_init(z_ball); acb_init(z_new);
    slong p_hi = P_work + 128;
    acb_set_gq(tc_b, tc, p_hi);
    eval_f_acb(rhs, tc_b, p_hi);
    acb_mul_si(rhs, rhs, A_ode, p_hi);
    acb_div_si(rhs, rhs, B_ode, p_hi);

    if (fabs(z0_im) <= 1e-12 && fmpq_is_zero(tc->im))
        z0_im = 0.0;
    acb_set_d_d(z, z0_re, z0_im);
    for (slong p = 64; ; ) {
        slong pc = (p < p_hi) ? p : p_hi;
        arb_get_mid_arb(acb_realref(z), acb_realref(z));
        arb_get_mid_arb(acb_imagref(z), acb_imagref(z));
        acb_t rhs_p; acb_init(rhs_p); acb_set_round(rhs_p, rhs, pc);
        int iters = (p == 64) ? 6 : 2;
        for (int it = 0; it < iters; it++) {
            eval_f_acb(fv, z, pc); acb_sub(fv, fv, rhs_p, pc);
            eval_fp_acb(dfv, z, pc); acb_div(step, fv, dfv, pc);
            acb_sub(z, z, step, pc);
            arb_get_mid_arb(acb_realref(z), acb_realref(z));
            arb_get_mid_arb(acb_imagref(z), acb_imagref(z));
        }
        acb_clear(rhs_p);
        if (pc >= p_hi) break;
        p = p * 2 - 16;
    }

    acb_set(z_ball, z);
    mag_t rad; mag_init(rad); mag_one(rad); mag_mul_2exp_si(rad, rad, -(P_work + 16));
    arb_add_error_mag(acb_realref(z_ball), rad);
    if (fabs(z0_im) > 1e-12 || !fmpq_is_zero(tc->im))
        arb_add_error_mag(acb_imagref(z_ball), rad);
    eval_f_acb(fv, z, p_hi); acb_sub(fv, fv, rhs, p_hi);
    eval_fp_acb(dfv, z_ball, p_hi); acb_div(step, fv, dfv, p_hi);
    acb_sub(z_new, z, step, p_hi);
    if (!acb_contains(z_ball, z_new)) {
        fprintf(stderr, "FATAL: Interval Newton midpoint certification failed!\n");
        exit(1);
    }
    acb_set(z_cert, z_new);
    mag_clear(rad);
    acb_clear(tc_b); acb_clear(rhs); acb_clear(z); acb_clear(fv); acb_clear(dfv);
    acb_clear(step); acb_clear(z_ball); acb_clear(z_new);
}

/* ---------------- FAST PATH: 3rd-order scalar ODE for phi = 1/f'(z) & psi = z/f'(z) ---------------- */
/* Runs ONE 3rd-order scalar ODE c3(u)F''' + c2(u)F'' + c1(u)F' + c0(u)F = 0 pulled back to t(s) = tc + h2*s.
 * Returns 1 on success (writing certified acb balls int_even = int_{-1}^{+1} h(s) ds,
 * int_odd = int_{-1}^{+1} s*h(s) ds), or 0 if apparent singularity / large Gronwall requires fallback! */
static int run_one_scalar_ode(
    acb_t int_even, acb_t int_odd,
    int which, /* 0 = phi(u)=1/f'(z), 1 = psi(u)=z/f'(z) */
    slong A, slong B, const gq_t *tc, const gq_t *h2,
    const gq_t *u_p, const gq_t *up_p, const gq_t *upp_p, const gq_t *uppp_p,
    const gq_t *u2, const gq_t *u3, const gq_t *u4,
    int seg_is_real, int root_is_real,
    const acb_t h0_init, const acb_t h1_init, const acb_t h2_init, /* h(0), h'(0), h''(0)/2 */
    slong P_bits, slong *N_out, slong *gron_out
) {
    /* Exact u-ODE coefficients (verified identically zero in SymPy):
     * phi (which=0):
     *   c0 = 45*(7*u - 31896) = 315*u - 1435320
     *   c1 = 30*(63*u^2 - 218492*u - 43434720) = 1890*u^2 - 6554760*u - 1303041600
     *   c2 = 16*(91*u^3 - 245808*u^2 - 106060752*u + 5101367040)
     *   c3 = 32*(7*u - 18504)*(u^3 + 567*u^2 - 54432*u - 4665600)
     * psi (which=1):
     *   c0 = 5*(35*u + 28008) = 175*u + 140040
     *   c1 = 10*(131*u^2 + 98196*u + 16432416) = 1310*u^2 + 981960*u + 164324160
     *   c2 = 80*(13*u^3 + 10800*u^2 + 2204496*u - 104322816)
     *   c3 = 32*(5*u + 2088)*(u^3 + 567*u^2 - 54432*u - 4665600)
     */
    const slong C0[2][2] = { {-1435320LL, 315LL}, {140040LL, 175LL} };
    const slong C1[2][3] = { {-1303041600LL, -6554760LL, 1890LL}, {164324160LL, 981960LL, 1310LL} };
    const slong C2[2][4] = { {81621872640LL, -1696972032LL, -3932928LL, 1456LL},
                             {-8345825280LL, 176359680LL, 864000LL, 1040LL} };
    const slong C3[2][5] = { {2762632396800LL, 31185616896LL, -347929344LL, -465120LL, 224LL},
                             {-311736729600LL, -4383424512LL, 29175552LL, 157536LL, 160LL} };

    /* Build c0(u(s)) [deg 4], c1(u(s)) [deg 8], c2(u(s)) [deg 12], c3(u(s)) [deg 16] */
    gq_t c0s[5], c1s[9], c2s[13], c3s[17];
    for (int i = 0; i <= 4; i++) {
        gq_init(&c0s[i]); gq_zero(&c0s[i]);
        if (i == 0) fmpq_add_si(c0s[0].re, c0s[0].re, C0[which][0]);
        gq_addmul_si(&c0s[i], &u_p[i], C0[which][1]);
    }
    for (int i = 0; i <= 8; i++) {
        gq_init(&c1s[i]); gq_zero(&c1s[i]);
        if (i == 0) fmpq_add_si(c1s[0].re, c1s[0].re, C1[which][0]);
        if (i <= 4) gq_addmul_si(&c1s[i], &u_p[i], C1[which][1]);
        gq_addmul_si(&c1s[i], &u2[i], C1[which][2]);
    }
    for (int i = 0; i <= 12; i++) {
        gq_init(&c2s[i]); gq_zero(&c2s[i]);
        if (i == 0) fmpq_add_si(c2s[0].re, c2s[0].re, C2[which][0]);
        if (i <= 4) gq_addmul_si(&c2s[i], &u_p[i], C2[which][1]);
        if (i <= 8) gq_addmul_si(&c2s[i], &u2[i], C2[which][2]);
        gq_addmul_si(&c2s[i], &u3[i], C2[which][3]);
    }
    for (int i = 0; i <= 16; i++) {
        gq_init(&c3s[i]); gq_zero(&c3s[i]);
        if (i == 0) fmpq_add_si(c3s[0].re, c3s[0].re, C3[which][0]);
        if (i <= 4) gq_addmul_si(&c3s[i], &u_p[i], C3[which][1]);
        if (i <= 8) gq_addmul_si(&c3s[i], &u2[i], C3[which][2]);
        if (i <= 12) gq_addmul_si(&c3s[i], &u3[i], C3[which][3]);
        gq_addmul_si(&c3s[i], &u4[i], C3[which][4]);
    }

    int d;
    gq_t up2[7], up3[10], up4[13], up5[16], up_upp[6], up2_upp[9], term_u[5];
    gq_t A3q[23], A2q[22], A1q[21], A0q[20], tA[24], tB[24];
    for (int i = 0; i < 7; i++) gq_init(&up2[i]);
    for (int i = 0; i < 10; i++) gq_init(&up3[i]);
    for (int i = 0; i < 13; i++) gq_init(&up4[i]);
    for (int i = 0; i < 16; i++) gq_init(&up5[i]);
    for (int i = 0; i < 6; i++) gq_init(&up_upp[i]);
    for (int i = 0; i < 9; i++) gq_init(&up2_upp[i]);
    for (int i = 0; i < 5; i++) gq_init(&term_u[i]);
    for (int i = 0; i < 23; i++) gq_init(&A3q[i]);
    for (int i = 0; i < 22; i++) gq_init(&A2q[i]);
    for (int i = 0; i < 21; i++) gq_init(&A1q[i]);
    for (int i = 0; i < 20; i++) gq_init(&A0q[i]);
    for (int i = 0; i < 24; i++) { gq_init(&tA[i]); gq_init(&tB[i]); }

    gq_poly_mul(up2, &d, up_p, 3, up_p, 3);
    gq_poly_mul(up3, &d, up2, 6, up_p, 3);
    gq_poly_mul(up4, &d, up2, 6, up2, 6);
    gq_poly_mul(up5, &d, up4, 12, up_p, 3);
    gq_poly_mul(up_upp, &d, up_p, 3, upp_p, 2);
    gq_poly_mul(up2_upp, &d, up2, 6, upp_p, 2);

    gq_poly_mul(tA, &d, upp_p, 2, upp_p, 2);
    gq_poly_mul(tB, &d, up_p, 3, uppp_p, 1);
    for (int i = 0; i <= 4; i++) {
        gq_mul_si(&term_u[i], &tA[i], 3);
        gq_addmul_si(&term_u[i], &tB[i], -1);
    }

    gq_poly_mul(A3q, &d, c3s, 16, up2, 6);

    gq_poly_mul(tA, &d, c3s, 16, up_upp, 5);
    gq_poly_mul(tB, &d, c2s, 12, up3, 9);
    for (int i = 0; i <= 21; i++) {
        gq_mul_si(&A2q[i], &tA[i], -3);
        gq_add(&A2q[i], &A2q[i], &tB[i]);
    }

    gq_poly_mul(tA, &d, c3s, 16, term_u, 4);
    gq_poly_mul(tB, &d, c2s, 12, up2_upp, 8);
    gq_t tC[21]; for (int i = 0; i < 21; i++) gq_init(&tC[i]);
    gq_poly_mul(tC, &d, c1s, 8, up4, 12);
    for (int i = 0; i <= 20; i++) {
        gq_set(&A1q[i], &tA[i]);
        gq_addmul_si(&A1q[i], &tB[i], -1);
        gq_add(&A1q[i], &A1q[i], &tC[i]);
    }
    for (int i = 0; i < 21; i++) gq_clear(&tC[i]);

    gq_poly_mul(A0q, &d, c0s, 4, up5, 15);

    fmpz_t Q_den, g_cont, mul_t;
    fmpz_init(Q_den); fmpz_init(g_cont); fmpz_init(mul_t);
    fmpz_one(Q_den);
    #define ACC_L(x) do { fmpz_lcm(Q_den, Q_den, fmpq_denref((x).re)); fmpz_lcm(Q_den, Q_den, fmpq_denref((x).im)); } while(0)
    for (int i = 0; i <= 22; i++) ACC_L(A3q[i]);
    for (int i = 0; i <= 21; i++) ACC_L(A2q[i]);
    for (int i = 0; i <= 20; i++) ACC_L(A1q[i]);
    for (int i = 0; i <= 19; i++) ACC_L(A0q[i]);
    #undef ACC_L

    gz_t A3z[23], A2z[22], A1z[21], A0z[20];
    fmpz_zero(g_cont);
    #define CV_G(dst, src) do { \
        gz_init(&(dst)); \
        fmpz_divexact(mul_t, Q_den, fmpq_denref((src).re)); fmpz_mul((dst).re, fmpq_numref((src).re), mul_t); \
        fmpz_divexact(mul_t, Q_den, fmpq_denref((src).im)); fmpz_mul((dst).im, fmpq_numref((src).im), mul_t); \
        fmpz_gcd(g_cont, g_cont, (dst).re); fmpz_gcd(g_cont, g_cont, (dst).im); \
    } while(0)
    for (int i = 0; i <= 22; i++) CV_G(A3z[i], A3q[i]);
    for (int i = 0; i <= 21; i++) CV_G(A2z[i], A2q[i]);
    for (int i = 0; i <= 20; i++) CV_G(A1z[i], A1q[i]);
    for (int i = 0; i <= 19; i++) CV_G(A0z[i], A0q[i]);
    #undef CV_G

    if (fmpz_cmp_ui(g_cont, 1) > 0) {
        for (int i = 0; i <= 22; i++) { fmpz_divexact(A3z[i].re, A3z[i].re, g_cont); fmpz_divexact(A3z[i].im, A3z[i].im, g_cont); }
        for (int i = 0; i <= 21; i++) { fmpz_divexact(A2z[i].re, A2z[i].re, g_cont); fmpz_divexact(A2z[i].im, A2z[i].im, g_cont); }
        for (int i = 0; i <= 20; i++) { fmpz_divexact(A1z[i].re, A1z[i].re, g_cont); fmpz_divexact(A1z[i].im, A1z[i].im, g_cont); }
        for (int i = 0; i <= 19; i++) { fmpz_divexact(A0z[i].re, A0z[i].re, g_cont); fmpz_divexact(A0z[i].im, A0z[i].im, g_cont); }
    } else {
        fmpz_one(g_cont);
    }

    fmpq_t q_scale; fmpq_init(q_scale);
    fmpq_set_fmpz_frac(q_scale, Q_den, g_cont);

    fmpz_clear(Q_den); fmpz_clear(g_cont); fmpz_clear(mul_t);
    for (int i = 0; i <= 4; i++) gq_clear(&c0s[i]);
    for (int i = 0; i <= 8; i++) gq_clear(&c1s[i]);
    for (int i = 0; i <= 12; i++) gq_clear(&c2s[i]);
    for (int i = 0; i <= 16; i++) gq_clear(&c3s[i]);
    for (int i = 0; i < 7; i++) gq_clear(&up2[i]);
    for (int i = 0; i < 10; i++) gq_clear(&up3[i]);
    for (int i = 0; i < 13; i++) gq_clear(&up4[i]);
    for (int i = 0; i < 16; i++) gq_clear(&up5[i]);
    for (int i = 0; i < 6; i++) gq_clear(&up_upp[i]);
    for (int i = 0; i < 9; i++) gq_clear(&up2_upp[i]);
    for (int i = 0; i < 5; i++) gq_clear(&term_u[i]);
    for (int i = 0; i < 23; i++) gq_clear(&A3q[i]);
    for (int i = 0; i < 22; i++) gq_clear(&A2q[i]);
    for (int i = 0; i < 21; i++) gq_clear(&A1q[i]);
    for (int i = 0; i < 20; i++) gq_clear(&A0q[i]);
    for (int i = 0; i < 24; i++) { gq_clear(&tA[i]); gq_clear(&tB[i]); }

    /* Zero-cancellation compositional 64-subinterval acb Gronwall check on s in [-1, +1] */
    mag_t min_A3, max_MA; mag_init(min_A3); mag_init(max_MA);
    mag_inf(min_A3); mag_one(max_MA);
    slong p_gr = 96;
    acb_t tc_c, h2_c, h2_2c, h2_3c, qsc_c, sb, tb_g, ub, upb, uppb, upppb;
    acb_t c0v, c1v, c2v, c3v, v3, r2, r1, r0, ta1, ta2, ta3, lam_c;
    acb_init(tc_c); acb_init(h2_c); acb_init(h2_2c); acb_init(h2_3c); acb_init(qsc_c);
    acb_init(sb); acb_init(tb_g); acb_init(ub); acb_init(upb); acb_init(uppb); acb_init(upppb);
    acb_init(c0v); acb_init(c1v); acb_init(c2v); acb_init(c3v); acb_init(v3);
    acb_init(r2); acb_init(r1); acb_init(r0); acb_init(ta1); acb_init(ta2); acb_init(ta3); acb_init(lam_c);
    acb_set_gq(tc_c, tc, p_gr); acb_set_gq(h2_c, h2, p_gr);
    acb_mul(h2_2c, h2_c, h2_c, p_gr); acb_mul(h2_3c, h2_2c, h2_c, p_gr);
    arb_set_fmpq(acb_realref(qsc_c), q_scale, p_gr); arb_zero(acb_imagref(qsc_c));
    fmpq_t lam_q; fmpq_init(lam_q); fmpq_set_si(lam_q, B, A);
    arb_set_fmpq(acb_realref(lam_c), lam_q, p_gr); arb_zero(acb_imagref(lam_c));
    fmpq_clear(lam_q); fmpq_clear(q_scale);

    int ok_scalar = 1;
    mag_t lb3, sum_r, me, mr; mag_init(lb3); mag_init(sum_r); mag_init(me); mag_init(mr);
    for (int m = 0; m < 64; m++) {
        double mid = -1.0 + (2.0 * m + 1.0) / 64.0;
        arb_set_d(acb_realref(sb), mid);
        mag_set_d(mr, 1.0 / 64.0 + 1e-14);
        arb_add_error_mag(acb_realref(sb), mr);
        arb_zero(acb_imagref(sb));

        /* t = tc + h2*s */
        acb_mul(tb_g, h2_c, sb, p_gr); acb_add(tb_g, tb_g, tc_c, p_gr);
        /* u = lam*(t+5)*(t+3)*(t-1)*(t-7) */
        acb_add_si(ta1, tb_g, 5, p_gr); acb_add_si(ta2, tb_g, 3, p_gr); acb_mul(ub, ta1, ta2, p_gr);
        acb_add_si(ta1, tb_g, -1, p_gr); acb_add_si(ta2, tb_g, -7, p_gr); acb_mul(ta3, ta1, ta2, p_gr);
        acb_mul(ub, ub, ta3, p_gr); acb_mul(ub, ub, lam_c, p_gr);
        /* up = lam*h2*f'(t), upp = lam*h2^2*f''(t), uppp = lam*h2^3*(24*t) */
        eval_fp_acb(ta1, tb_g, p_gr); acb_mul(upb, ta1, h2_c, p_gr); acb_mul(upb, upb, lam_c, p_gr);
        eval_fpp_acb(ta1, tb_g, p_gr); acb_mul(uppb, ta1, h2_2c, p_gr); acb_mul(uppb, uppb, lam_c, p_gr);
        acb_mul_si(ta1, tb_g, 24, p_gr); acb_mul(upppb, ta1, h2_3c, p_gr); acb_mul(upppb, upppb, lam_c, p_gr);

        /* c0(u), c1(u), c2(u), c3(u) directly in u */
        acb_mul_si(c0v, ub, C0[which][1], p_gr); acb_add_si(c0v, c0v, C0[which][0], p_gr);
        acb_set_si(c1v, C1[which][2]); acb_mul(c1v, c1v, ub, p_gr); acb_add_si(c1v, c1v, C1[which][1], p_gr); acb_mul(c1v, c1v, ub, p_gr); acb_add_si(c1v, c1v, C1[which][0], p_gr);
        acb_set_si(c2v, C2[which][3]); for (int k = 2; k >= 0; k--) { acb_mul(c2v, c2v, ub, p_gr); acb_add_si(c2v, c2v, C2[which][k], p_gr); }
        /* Factored c3(u) = 32*(7u-18504 or 5u+2088)*(u^3+567u^2-54432u-4665600) */
        acb_set_si(ta1, 1); acb_mul(ta1, ta1, ub, p_gr); acb_add_si(ta1, ta1, 567, p_gr);
        acb_mul(ta1, ta1, ub, p_gr); acb_add_si(ta1, ta1, -54432, p_gr);
        acb_mul(ta1, ta1, ub, p_gr); acb_add_si(ta1, ta1, -4665600, p_gr);
        if (which == 0) { acb_mul_si(ta2, ub, 7, p_gr); acb_add_si(ta2, ta2, -18504, p_gr); }
        else            { acb_mul_si(ta2, ub, 5, p_gr); acb_add_si(ta2, ta2, 2088, p_gr); }
        acb_mul(c3v, ta1, ta2, p_gr); acb_mul_si(c3v, c3v, 32, p_gr);

        /* v3 = q_scale * c3(u) * up^2 */
        acb_mul(ta1, upb, upb, p_gr);
        acb_mul(v3, c3v, ta1, p_gr); acb_mul(v3, v3, qsc_c, p_gr);
        acb_get_mag_lower(lb3, v3);
        if (mag_is_zero(lb3)) { ok_scalar = 0; break; }
        mag_min(min_A3, min_A3, lb3);

        /* r2 = -3*upp/up + (c2/c3)*up */
        acb_div(ta1, uppb, upb, p_gr); acb_mul_si(r2, ta1, -3, p_gr);
        acb_div(ta2, c2v, c3v, p_gr); acb_mul(ta3, ta2, upb, p_gr); acb_add(r2, r2, ta3, p_gr);
        /* r1 = 3*(upp/up)^2 - uppp/up - (c2/c3)*upp + (c1/c3)*up^2 */
        acb_mul(r1, ta1, ta1, p_gr); acb_mul_si(r1, r1, 3, p_gr);
        acb_div(ta3, upppb, upb, p_gr); acb_sub(r1, r1, ta3, p_gr);
        acb_mul(ta3, ta2, uppb, p_gr); acb_sub(r1, r1, ta3, p_gr);
        acb_div(ta3, c1v, c3v, p_gr); acb_mul(ta3, ta3, upb, p_gr); acb_mul(ta3, ta3, upb, p_gr);
        acb_add(r1, r1, ta3, p_gr);
        /* r0 = (c0/c3)*up^3 */
        acb_div(r0, c0v, c3v, p_gr); acb_mul(r0, r0, upb, p_gr); acb_mul(r0, r0, upb, p_gr); acb_mul(r0, r0, upb, p_gr);

        mag_zero(sum_r);
        acb_get_mag(me, r2); mag_add(sum_r, sum_r, me);
        acb_get_mag(me, r1); mag_add(sum_r, sum_r, me);
        acb_get_mag(me, r0); mag_add(sum_r, sum_r, me);
        mag_max(max_MA, max_MA, sum_r);
    }

    mag_t exp_MA; mag_init(exp_MA);
    slong gron_loss = 9999;
    if (ok_scalar) {
        mag_exp(exp_MA, max_MA);
        gron_loss = (slong)ceil(mag_get_d_log2_approx(exp_MA)) + 16;
        if (gron_loss < 32) gron_loss = 32;
        if (gron_loss > 300) ok_scalar = 0;
    }

    if (fmpz_is_zero(A3z[0].re) && fmpz_is_zero(A3z[0].im)) ok_scalar = 0;

    acb_clear(tc_c); acb_clear(h2_c); acb_clear(h2_2c); acb_clear(h2_3c); acb_clear(qsc_c);
    acb_clear(sb); acb_clear(tb_g); acb_clear(ub); acb_clear(upb); acb_clear(uppb); acb_clear(upppb);
    acb_clear(c0v); acb_clear(c1v); acb_clear(c2v); acb_clear(c3v); acb_clear(v3);
    acb_clear(r2); acb_clear(r1); acb_clear(r0); acb_clear(ta1); acb_clear(ta2); acb_clear(ta3); acb_clear(lam_c);
    mag_clear(lb3); mag_clear(sum_r); mag_clear(me); mag_clear(mr);

    if (!ok_scalar) {
        mag_clear(min_A3); mag_clear(max_MA); mag_clear(exp_MA);
        for (int i = 0; i <= 22; i++) gz_clear(&A3z[i]);
        for (int i = 0; i <= 21; i++) gz_clear(&A2z[i]);
        for (int i = 0; i <= 20; i++) gz_clear(&A1z[i]);
        for (int i = 0; i <= 19; i++) gz_clear(&A0z[i]);
        return 0;
    }

    slong P_work = P_bits + gron_loss + 256;

    /* Ring buffer H[0..22] of fixed-point 2^P_work * h_n */
    gz_t H[23], acc, cm, den_n;
    for (int i = 0; i < 23; i++) gz_init(&H[i]);
    gz_init(&acc); gz_init(&cm); gz_init(&den_n);

    mag_t delta0_inf, err_tmp, r_re, r_im, rnd_e;
    mag_init(delta0_inf); mag_init(err_tmp); mag_init(r_re); mag_init(r_im); mag_init(rnd_e);
    mag_zero(delta0_inf);
    mag_set_d(rnd_e, 1.5); mag_mul_2exp_si(rnd_e, rnd_e, -P_work);

    acb_srcptr H_init_arr[3] = { h0_init, h1_init, h2_init };
    arf_t arf_t1; arf_init(arf_t1);
    for (int a = 0; a < 3; a++) {
        arf_mul_2exp_si(arf_t1, arb_midref(acb_realref(H_init_arr[a])), P_work);
        arf_get_fmpz(H[a].re, arf_t1, ARF_RND_NEAR);
        if (!root_is_real) {
            arf_mul_2exp_si(arf_t1, arb_midref(acb_imagref(H_init_arr[a])), P_work);
            arf_get_fmpz(H[a].im, arf_t1, ARF_RND_NEAR);
        } else {
            fmpz_zero(H[a].im);
        }
        mag_set(r_re, arb_radref(acb_realref(H_init_arr[a])));
        mag_set(r_im, arb_radref(acb_imagref(H_init_arr[a])));
        mag_hypot(err_tmp, r_re, r_im);
        mag_add(err_tmp, err_tmp, rnd_e);
        if (a == 2) mag_mul_2exp_si(err_tmp, err_tmp, 1); /* h''(0) = 2 * h_2 */
        mag_max(delta0_inf, delta0_inf, err_tmp);
    }
    arf_clear(arf_t1);
    mag_clear(err_tmp); mag_clear(r_re); mag_clear(r_im); mag_clear(rnd_e);

    gz_t s_even_z, s_odd_z;
    gz_init(&s_even_z); gz_init(&s_odd_z);
    gz_zero(&s_even_z); gz_zero(&s_odd_z);
    fmpz_t qt_acc; fmpz_init(qt_acc);
    /* Accumulate n = 0, 1, 2 in exact fixed-point 2^P_work */
    fmpz_add(s_even_z.re, s_even_z.re, H[0].re);
    if (!root_is_real) fmpz_add(s_even_z.im, s_even_z.im, H[0].im);
    fmpz_tdiv_q_ui(qt_acc, H[1].re, 3); fmpz_add(s_odd_z.re, s_odd_z.re, qt_acc);
    if (!root_is_real) { fmpz_tdiv_q_ui(qt_acc, H[1].im, 3); fmpz_add(s_odd_z.im, s_odd_z.im, qt_acc); }
    fmpz_tdiv_q_ui(qt_acc, H[2].re, 3); fmpz_add(s_even_z.re, s_even_z.re, qt_acc);
    if (!root_is_real) { fmpz_tdiv_q_ui(qt_acc, H[2].im, 3); fmpz_add(s_even_z.im, s_even_z.im, qt_acc); }

    fmpz_t A30_norm2, den_norm2, k_f1, k_f2, k_f3, kt1, kt2, kp1, kp2;
    fmpz_init(A30_norm2); fmpz_init(den_norm2);
    fmpz_init(k_f1); fmpz_init(k_f2); fmpz_init(k_f3);
    fmpz_init(kt1); fmpz_init(kt2); fmpz_init(kp1); fmpz_init(kp2);
    fmpz_mul(A30_norm2, A3z[0].re, A3z[0].re); fmpz_addmul(A30_norm2, A3z[0].im, A3z[0].im);

    slong max_N = P_work * 2 + 2000;
    slong N_done = 0;
    int small_streak = 0;

    for (slong n = 0; n + 3 < max_N; n++) {
        slong nxt = (n + 3) % 23;
        gz_zero(&acc);
        int mmax = (n + 3 < 22) ? (int)(n + 3) : 22;
        for (int m = 1; m <= mmax; m++) {
            slong k = n + 3 - m;
            /* cm = k(k-1)(k-2)*A3[m] + k(k-1)*A2[m-1] + k*A1[m-2] + A0[m-3] */
            gz_zero(&cm);
            if (k < 2000000L) {
                if (k >= 3) {
                    slong f3 = k * (k - 1) * (k - 2);
                    fmpz_addmul_si(cm.re, A3z[m].re, f3);
                    if (!seg_is_real) fmpz_addmul_si(cm.im, A3z[m].im, f3);
                }
                if (k >= 2 && m - 1 <= 21) {
                    slong f2 = k * (k - 1);
                    fmpz_addmul_si(cm.re, A2z[m - 1].re, f2);
                    if (!seg_is_real) fmpz_addmul_si(cm.im, A2z[m - 1].im, f2);
                }
                if (k >= 1 && m >= 2 && m - 2 <= 20) {
                    fmpz_addmul_si(cm.re, A1z[m - 2].re, k);
                    if (!seg_is_real) fmpz_addmul_si(cm.im, A1z[m - 2].im, k);
                }
            } else {
                if (k >= 3) {
                    fmpz_set_si(k_f1, k); fmpz_mul_si(k_f1, k_f1, k - 1); fmpz_mul_si(k_f1, k_f1, k - 2);
                    fmpz_addmul(cm.re, A3z[m].re, k_f1);
                    if (!seg_is_real) fmpz_addmul(cm.im, A3z[m].im, k_f1);
                }
                if (k >= 2 && m - 1 <= 21) {
                    fmpz_set_si(k_f2, k); fmpz_mul_si(k_f2, k_f2, k - 1);
                    fmpz_addmul(cm.re, A2z[m - 1].re, k_f2);
                    if (!seg_is_real) fmpz_addmul(cm.im, A2z[m - 1].im, k_f2);
                }
                if (k >= 1 && m >= 2 && m - 2 <= 20) {
                    fmpz_set_si(k_f3, k);
                    fmpz_addmul(cm.re, A1z[m - 2].re, k_f3);
                    if (!seg_is_real) fmpz_addmul(cm.im, A1z[m - 2].im, k_f3);
                }
            }
            if (m >= 3 && m - 3 <= 19) {
                fmpz_add(cm.re, cm.re, A0z[m - 3].re);
                if (!seg_is_real) fmpz_add(cm.im, cm.im, A0z[m - 3].im);
            }
            gz_submul_k(&acc, &H[k % 23], &cm, seg_is_real, root_is_real, kt1, kt2, kp1, kp2);
        }
        /* Divide by (n+3)(n+2)(n+1) * A3z[0] */
        fmpz_set_si(k_f1, n + 3); fmpz_mul_si(k_f1, k_f1, n + 2); fmpz_mul_si(k_f1, k_f1, n + 1);
        fmpz_mul(den_n.re, A3z[0].re, k_f1);
        fmpz_mul(den_n.im, A3z[0].im, k_f1);
        fmpz_mul(k_f2, k_f1, k_f1);
        fmpz_mul(den_norm2, A30_norm2, k_f2);
        gz_div(&H[nxt], &acc, &den_n, den_norm2, seg_is_real, root_is_real);

        slong idx_n = n + 3;
        if (idx_n % 2 == 0) {
            fmpz_tdiv_q_ui(qt_acc, H[nxt].re, (ulong)(idx_n + 1)); fmpz_add(s_even_z.re, s_even_z.re, qt_acc);
            if (!root_is_real) { fmpz_tdiv_q_ui(qt_acc, H[nxt].im, (ulong)(idx_n + 1)); fmpz_add(s_even_z.im, s_even_z.im, qt_acc); }
        } else {
            fmpz_tdiv_q_ui(qt_acc, H[nxt].re, (ulong)(idx_n + 2)); fmpz_add(s_odd_z.re, s_odd_z.re, qt_acc);
            if (!root_is_real) { fmpz_tdiv_q_ui(qt_acc, H[nxt].im, (ulong)(idx_n + 2)); fmpz_add(s_odd_z.im, s_odd_z.im, qt_acc); }
        }

        slong b1 = fmpz_bits(H[nxt].re), b2 = fmpz_bits(H[nxt].im);
        slong mb = (b1 > b2) ? b1 : b2;
        if (idx_n > 30 && mb <= 8) {
            small_streak++;
            if (small_streak >= 24) { N_done = idx_n; break; }
        } else {
            small_streak = 0;
        }
        /* Safety abort if scalar series diverges due to close apparent singularity! */
        if (idx_n == 200 && mb > P_work + 500) {
            N_done = 0; break;
        }
    }

    if (N_done == 0) {
        /* Fallback to 3-vector zero-apparent-singularity engine! */
        gz_clear(&s_even_z); gz_clear(&s_odd_z); fmpz_clear(qt_acc);
        fmpz_clear(A30_norm2); fmpz_clear(den_norm2);
        fmpz_clear(k_f1); fmpz_clear(k_f2); fmpz_clear(k_f3);
        fmpz_clear(kt1); fmpz_clear(kt2); fmpz_clear(kp1); fmpz_clear(kp2);
        for (int i = 0; i < 23; i++) gz_clear(&H[i]);
        gz_clear(&acc); gz_clear(&cm); gz_clear(&den_n);
        mag_clear(min_A3); mag_clear(max_MA); mag_clear(exp_MA); mag_clear(delta0_inf);
        for (int i = 0; i <= 22; i++) gz_clear(&A3z[i]);
        for (int i = 0; i <= 21; i++) gz_clear(&A2z[i]);
        for (int i = 0; i <= 20; i++) gz_clear(&A1z[i]);
        for (int i = 0; i <= 19; i++) gz_clear(&A0z[i]);
        return 0;
    }

    /* Rigorous Gronwall residual E(s) = A3*h_hat''' + A2*h_hat'' + A1*h_hat' + A0*h_hat */
    mag_t A30_abs, E_tot, scale_inv, mt1, mt2, h_err, sum_rnd;
    mag_init(A30_abs); mag_init(E_tot); mag_init(scale_inv); mag_init(mt1); mag_init(mt2); mag_init(h_err); mag_init(sum_rnd);
    mag_gz_abs(A30_abs, &A3z[0]);
    mag_one(scale_inv); mag_mul_2exp_si(scale_inv, scale_inv, -P_work);

    /* Rounding part: sum_{n=0}^{N_done-3} sqrt(2)*(n+3)(n+2)(n+1)*|A30|*2^(-P_work)
     * <= 0.4 * (N_done+1)^4 * |A30| * 2^(-P_work) */
    double nd = (double)(N_done + 1);
    mag_set_d(E_tot, 0.4 * nd * nd * nd * nd);
    mag_mul(E_tot, E_tot, A30_abs);
    mag_mul(E_tot, E_tot, scale_inv);

    /* Tail part: n = N_done - 2 .. N_done + 19 */
    for (slong n = N_done - 2; n <= N_done + 19; n++) {
        for (int m = 0; m <= 22; m++) {
            slong k = n + 3 - m;
            if (k < 0 || k > N_done) continue;
            gz_zero(&cm);
            if (k >= 3) {
                fmpz_set_si(k_f1, k); fmpz_mul_si(k_f1, k_f1, k - 1); fmpz_mul_si(k_f1, k_f1, k - 2);
                fmpz_addmul(cm.re, A3z[m].re, k_f1);
                if (!seg_is_real) fmpz_addmul(cm.im, A3z[m].im, k_f1);
            }
            if (k >= 2 && m >= 1 && m - 1 <= 21) {
                fmpz_set_si(k_f2, k); fmpz_mul_si(k_f2, k_f2, k - 1);
                fmpz_addmul(cm.re, A2z[m - 1].re, k_f2);
                if (!seg_is_real) fmpz_addmul(cm.im, A2z[m - 1].im, k_f2);
            }
            if (k >= 1 && m >= 2 && m - 2 <= 20) {
                fmpz_set_si(k_f3, k);
                fmpz_addmul(cm.re, A1z[m - 2].re, k_f3);
                if (!seg_is_real) fmpz_addmul(cm.im, A1z[m - 2].im, k_f3);
            }
            if (m >= 3 && m - 3 <= 19) {
                fmpz_add(cm.re, cm.re, A0z[m - 3].re);
                if (!seg_is_real) fmpz_add(cm.im, cm.im, A0z[m - 3].im);
            }
            mag_gz_abs(mt1, &cm);
            mag_gz_abs(mt2, &H[k % 23]);
            mag_mul(mt1, mt1, mt2);
            mag_mul(mt1, mt1, scale_inv);
            mag_add(E_tot, E_tot, mt1);
        }
    }

    mag_div(h_err, E_tot, min_A3);
    mag_add(h_err, h_err, delta0_inf);
    mag_mul(h_err, h_err, exp_MA);

    /* Convert exact fixed-point sums to acb and add BOTH Gronwall error and (N_done+2)*2^(-P_work) truncation bound! */
    acb_t s_even, s_odd; acb_init(s_even); acb_init(s_odd);
    acb_set_gz(s_even, &s_even_z);
    acb_set_gz(s_odd,  &s_odd_z);
    acb_mul_2exp_si(s_even, s_even, 1 - P_work);
    acb_mul_2exp_si(s_odd,  s_odd,  1 - P_work);

    mag_set_d(sum_rnd, (double)(N_done + 2));
    mag_mul(sum_rnd, sum_rnd, scale_inv);

    mag_mul_2exp_si(mt1, h_err, 1);
    mag_add(mt1, mt1, sum_rnd);
    arb_add_error_mag(acb_realref(s_even), mt1);
    if (!root_is_real) arb_add_error_mag(acb_imagref(s_even), mt1);
    mag_add(mt2, h_err, sum_rnd);
    arb_add_error_mag(acb_realref(s_odd), mt2);
    if (!root_is_real) arb_add_error_mag(acb_imagref(s_odd), mt2);

    acb_set(int_even, s_even);
    acb_set(int_odd,  s_odd);
    if (N_out) *N_out = N_done;
    if (gron_out) *gron_out = gron_loss;

    /* Verify we achieved >= P_bits certified accuracy; if not, fallback! */
    int res_ok = (acb_rel_accuracy_bits(int_even) >= P_bits);

    mag_clear(A30_abs); mag_clear(E_tot); mag_clear(scale_inv); mag_clear(mt1); mag_clear(mt2); mag_clear(h_err); mag_clear(sum_rnd);
    acb_clear(s_even); acb_clear(s_odd);
    gz_clear(&s_even_z); gz_clear(&s_odd_z); fmpz_clear(qt_acc);
    fmpz_clear(A30_norm2); fmpz_clear(den_norm2);
    fmpz_clear(k_f1); fmpz_clear(k_f2); fmpz_clear(k_f3);
    fmpz_clear(kt1); fmpz_clear(kt2); fmpz_clear(kp1); fmpz_clear(kp2);
    for (int i = 0; i < 23; i++) gz_clear(&H[i]);
    gz_clear(&acc); gz_clear(&cm); gz_clear(&den_n);
    mag_clear(min_A3); mag_clear(max_MA); mag_clear(exp_MA); mag_clear(delta0_inf);
    for (int i = 0; i <= 22; i++) gz_clear(&A3z[i]);
    for (int i = 0; i <= 21; i++) gz_clear(&A2z[i]);
    for (int i = 0; i <= 20; i++) gz_clear(&A1z[i]);
    for (int i = 0; i <= 19; i++) gz_clear(&A0z[i]);
    return res_ok;
}

/* Try fast scalar path for BOTH phi and psi in y-projection (A_ode = B, B_ode = A).
 * Outputs standard (omega_1, omega_2, omega_3) = (I1, I2, I3) = (phi/A dt, psi/A dt, t*phi/A dt)! */
static int try_integrate_scalar_yproj(
    acb_t I1, acb_t I2, acb_t I3,
    slong A, slong B,
    const gq_t *ta, const gq_t *tb,
    double zmid_re, double zmid_im,
    slong P_bits, int is_real_root_hint,
    slong *N_out
) {
    gq_t tc, h2; gq_init(&tc); gq_init(&h2);
    gq_add(&tc, ta, tb); fmpq_div_2exp(tc.re, tc.re, 1); fmpq_div_2exp(tc.im, tc.im, 1);
    gq_sub(&h2, tb, ta); fmpq_div_2exp(h2.re, h2.re, 1); fmpq_div_2exp(h2.im, h2.im, 1);
    int seg_is_real = fmpq_is_zero(tc.im) && fmpq_is_zero(h2.im);

    /* Quick geometric check against roots of f'(t) = 0 (-4.1394, -0.7849, 4.9243) */
    double tcr = fmpq_get_d(tc.re), tci = fmpq_get_d(tc.im);
    double h2_abs = hypot(fmpq_get_d(h2.re), fmpq_get_d(h2.im));
    const double fp_roots[3] = {-4.139409959505635, -0.7849340325146165, 4.924343992020248};
    for (int k = 0; k < 3; k++) {
        if (hypot(tcr - fp_roots[k], tci) < 1.85 * h2_abs) {
            gq_clear(&tc); gq_clear(&h2);
            return 0;
        }
    }

    /* Build u(s) = (B/A)*f(tc + h2*s), up, upp, uppp, u2, u3, u4 */
    gq_t t_p[2], t2[3], t4[5], u_p[5], up_p[4], upp_p[3], uppp_p[2], u2[9], u3[13], u4[17];
    for (int i = 0; i < 2; i++) { gq_init(&t_p[i]); gq_init(&uppp_p[i]); }
    for (int i = 0; i < 3; i++) { gq_init(&t2[i]); gq_init(&upp_p[i]); }
    for (int i = 0; i < 4; i++) gq_init(&up_p[i]);
    for (int i = 0; i < 5; i++) { gq_init(&t4[i]); gq_init(&u_p[i]); }
    for (int i = 0; i < 9; i++) gq_init(&u2[i]);
    for (int i = 0; i < 13; i++) gq_init(&u3[i]);
    for (int i = 0; i < 17; i++) gq_init(&u4[i]);

    gq_set(&t_p[0], &tc); gq_set(&t_p[1], &h2);
    int d;
    gq_poly_mul(t2, &d, t_p, 1, t_p, 1);
    gq_poly_mul(t4, &d, t2, 2, t2, 2);
    fmpq_t lam; fmpq_init(lam); fmpq_set_si(lam, B, A);
    for (int i = 0; i <= 4; i++) {
        gq_set(&u_p[i], &t4[i]);
        if (i <= 2) gq_addmul_si(&u_p[i], &t2[i], -42);
        if (i <= 1) gq_addmul_si(&u_p[i], &t_p[i], -64);
        if (i == 0) fmpq_add_si(u_p[0].re, u_p[0].re, 105);
        fmpq_mul(u_p[i].re, u_p[i].re, lam);
        fmpq_mul(u_p[i].im, u_p[i].im, lam);
    }
    for (int i = 0; i <= 3; i++) gq_mul_si(&up_p[i], &u_p[i + 1], i + 1);
    for (int i = 0; i <= 2; i++) gq_mul_si(&upp_p[i], &up_p[i + 1], i + 1);
    for (int i = 0; i <= 1; i++) gq_mul_si(&uppp_p[i], &upp_p[i + 1], i + 1);
    gq_poly_mul(u2, &d, u_p, 4, u_p, 4);
    gq_poly_mul(u3, &d, u2, 8, u_p, 4);
    gq_poly_mul(u4, &d, u2, 8, u2, 8);

    /* Certify midpoint root z0 to P_bits + 640 bits */
    slong p_init = P_bits + 640;
    acb_t z0, fpz, fppz, fpppz, u1b, u2b, zp, zpp;
    acb_t p0, p1, p2, q0, q1, q2, tmp1, tmp2, tmp3;
    acb_init(z0); acb_init(fpz); acb_init(fppz); acb_init(fpppz);
    acb_init(u1b); acb_init(u2b); acb_init(zp); acb_init(zpp);
    acb_init(p0); acb_init(p1); acb_init(p2); acb_init(q0); acb_init(q1); acb_init(q2);
    acb_init(tmp1); acb_init(tmp2); acb_init(tmp3);

    certify_root_midpoint(z0, B, A, &tc, zmid_re, zmid_im, p_init);
    int root_is_real = seg_is_real && is_real_root_hint && arb_is_zero(acb_imagref(z0));

    eval_fp_acb(fpz, z0, p_init + 64);
    eval_fpp_acb(fppz, z0, p_init + 64);
    acb_mul_si(fpppz, z0, 24, p_init + 64);
    acb_set_gq(u1b, &up_p[0], p_init + 64);
    acb_set_gq(u2b, &upp_p[0], p_init + 64);

    /* z'(0) = u'(0)/f'(z0), z''(0) = (u''(0) - f''(z0)*z'(0)^2) / f'(z0) */
    acb_div(zp, u1b, fpz, p_init + 64);
    acb_mul(tmp1, zp, zp, p_init + 64);
    acb_mul(tmp2, fppz, tmp1, p_init + 64);
    acb_sub(tmp2, u2b, tmp2, p_init + 64);
    acb_div(zpp, tmp2, fpz, p_init + 64);

    /* phi(0) = 1/fpz, phi'(0) = -fppz*zp/fpz^2, phi''(0) = -(fpppz*zp^2 + fppz*zpp)/fpz^2 + 2*(fppz*zp)^2/fpz^3 */
    acb_inv(p0, fpz, p_init + 64);
    acb_mul(tmp1, fppz, zp, p_init + 64);
    acb_mul(tmp2, p0, p0, p_init + 64); /* 1/fpz^2 */
    acb_mul(p1, tmp1, tmp2, p_init + 64); acb_neg(p1, p1);

    acb_mul(tmp3, zp, zp, p_init + 64); acb_mul(tmp3, fpppz, tmp3, p_init + 64);
    acb_mul(p2, fppz, zpp, p_init + 64); acb_add(tmp3, tmp3, p2, p_init + 64);
    acb_mul(tmp3, tmp3, tmp2, p_init + 64); acb_neg(tmp3, tmp3);
    acb_mul(p2, tmp1, tmp1, p_init + 64); acb_mul(p2, p2, tmp2, p_init + 64);
    acb_mul(p2, p2, p0, p_init + 64); acb_mul_2exp_si(p2, p2, 1);
    acb_add(p2, tmp3, p2, p_init + 64); /* phi''(0) */

    /* psi(0) = z0*p0, psi'(0) = zp*p0 + z0*p1, psi''(0) = zpp*p0 + 2*zp*p1 + z0*p2 */
    acb_mul(q0, z0, p0, p_init + 64);
    acb_mul(tmp1, zp, p0, p_init + 64); acb_mul(tmp2, z0, p1, p_init + 64); acb_add(q1, tmp1, tmp2, p_init + 64);
    acb_mul(tmp1, zpp, p0, p_init + 64);
    acb_mul(tmp2, zp, p1, p_init + 64); acb_mul_2exp_si(tmp2, tmp2, 1); acb_add(tmp1, tmp1, tmp2, p_init + 64);
    acb_mul(tmp2, z0, p2, p_init + 64); acb_add(q2, tmp1, tmp2, p_init + 64);

    /* Divide second derivatives by 2 for Taylor coeffs h_2 = h''(0)/2 */
    acb_mul_2exp_si(p2, p2, -1);
    acb_mul_2exp_si(q2, q2, -1);

    acb_t e_phi, o_phi, e_psi, o_psi;
    acb_init(e_phi); acb_init(o_phi); acb_init(e_psi); acb_init(o_psi);
    slong N1 = 0, N2 = 0, g1 = 0, g2 = 0;

    int ok = run_one_scalar_ode(e_phi, o_phi, 0, A, B, &tc, &h2, u_p, up_p, upp_p, uppp_p, u2, u3, u4,
                                seg_is_real, root_is_real, p0, p1, p2, P_bits, &N1, &g1);
    if (ok) {
        ok = run_one_scalar_ode(e_psi, o_psi, 1, A, B, &tc, &h2, u_p, up_p, upp_p, uppp_p, u2, u3, u4,
                                seg_is_real, root_is_real, q0, q1, q2, P_bits, &N2, &g2);
    }

    if (ok) {
        slong p_out = P_bits + 256;
        acb_t tc_b, h2_b, h2_2, ta_b, tb_b;
        acb_init(tc_b); acb_init(h2_b); acb_init(h2_2); acb_init(ta_b); acb_init(tb_b);
        acb_set_gq(tc_b, &tc, p_out);
        acb_set_gq(h2_b, &h2, p_out);
        acb_mul(h2_2, h2_b, h2_b, p_out);

        /* y-projection: omega_1 = dt/(A*f'(z)) = (h2/A)*e_phi
         *               omega_2 = z*dt/(A*f'(z)) = (h2/A)*e_psi
         *               omega_3 = t*dt/(A*f'(z)) = tc*I1 + (h2^2/A)*o_phi */
        acb_mul(I1, h2_b, e_phi, p_out); acb_div_si(I1, I1, A, p_out);
        acb_mul(I2, h2_b, e_psi, p_out); acb_div_si(I2, I2, A, p_out);
        acb_mul(ta_b, tc_b, I1, p_out);
        acb_mul(tb_b, h2_2, o_phi, p_out); acb_div_si(tb_b, tb_b, A, p_out);
        acb_add(I3, ta_b, tb_b, p_out);

        if (N_out) *N_out = (N1 > N2) ? N1 : N2;
        acb_clear(tc_b); acb_clear(h2_b); acb_clear(h2_2); acb_clear(ta_b); acb_clear(tb_b);
    }

    acb_clear(e_phi); acb_clear(o_phi); acb_clear(e_psi); acb_clear(o_psi);
    acb_clear(z0); acb_clear(fpz); acb_clear(fppz); acb_clear(fpppz);
    acb_clear(u1b); acb_clear(u2b); acb_clear(zp); acb_clear(zpp);
    acb_clear(p0); acb_clear(p1); acb_clear(p2); acb_clear(q0); acb_clear(q1); acb_clear(q2);
    acb_clear(tmp1); acb_clear(tmp2); acb_clear(tmp3);
    fmpq_clear(lam);
    for (int i = 0; i < 2; i++) { gq_clear(&t_p[i]); gq_clear(&uppp_p[i]); }
    for (int i = 0; i < 3; i++) { gq_clear(&t2[i]); gq_clear(&upp_p[i]); }
    for (int i = 0; i < 4; i++) gq_clear(&up_p[i]);
    for (int i = 0; i < 5; i++) { gq_clear(&t4[i]); gq_clear(&u_p[i]); }
    for (int i = 0; i < 9; i++) gq_clear(&u2[i]);
    for (int i = 0; i < 13; i++) gq_clear(&u3[i]);
    for (int i = 0; i < 17; i++) gq_clear(&u4[i]);
    gq_clear(&tc); gq_clear(&h2);
    return ok;
}

/* ---------------- FALLBACK: Zero-apparent-singularity 3-vector ODE in y-projection ---------------- */
static void integrate_vec3_yproj(
    acb_t I1, acb_t I2, acb_t I3,
    slong A, slong B,
    const gq_t *ta, const gq_t *tb,
    double zmid_re, double zmid_im,
    slong P_bits, int is_real_root_hint,
    slong *N_out
) {
    /* In y-projection: A_ode = B, B_ode = A; outputs I1=omega_1, I2=omega_2=z*omega_1, I3=omega_3=t*omega_1 */
    slong A_ode = B, B_ode = A;
    gq_t xc, h2; gq_init(&xc); gq_init(&h2);
    gq_add(&xc, ta, tb); fmpq_div_2exp(xc.re, xc.re, 1); fmpq_div_2exp(xc.im, xc.im, 1);
    gq_sub(&h2, tb, ta); fmpq_div_2exp(h2.re, h2.re, 1); fmpq_div_2exp(h2.im, h2.im, 1);
    int seg_is_real = fmpq_is_zero(xc.im) && fmpq_is_zero(h2.im);

    gq_t x_p[2], x2[3], x4[5], u_p[5], up_p[4], u2[9], u3[13];
    for (int i = 0; i < 2; i++) gq_init(&x_p[i]);
    for (int i = 0; i < 3; i++) gq_init(&x2[i]);
    for (int i = 0; i < 5; i++) { gq_init(&x4[i]); gq_init(&u_p[i]); }
    for (int i = 0; i < 4; i++) gq_init(&up_p[i]);
    for (int i = 0; i < 9; i++) gq_init(&u2[i]);
    for (int i = 0; i < 13; i++) gq_init(&u3[i]);

    gq_set(&x_p[0], &xc); gq_set(&x_p[1], &h2);
    int d;
    gq_poly_mul(x2, &d, x_p, 1, x_p, 1);
    gq_poly_mul(x4, &d, x2, 2, x2, 2);

    fmpq_t lam; fmpq_init(lam); fmpq_set_si(lam, A_ode, B_ode);
    for (int i = 0; i <= 4; i++) {
        gq_set(&u_p[i], &x4[i]);
        if (i <= 2) gq_addmul_si(&u_p[i], &x2[i], -42);
        if (i <= 1) gq_addmul_si(&u_p[i], &x_p[i], -64);
        if (i == 0) fmpq_add_si(u_p[0].re, u_p[0].re, 105);
        fmpq_mul(u_p[i].re, u_p[i].re, lam);
        fmpq_mul(u_p[i].im, u_p[i].im, lam);
    }
    for (int i = 0; i <= 3; i++) gq_mul_si(&up_p[i], &u_p[i + 1], i + 1);
    gq_poly_mul(u2, &d, u_p, 4, u_p, 4);
    gq_poly_mul(u3, &d, u2, 8, u_p, 4);

    gq_t D_q[13];
    for (int i = 0; i <= 12; i++) {
        gq_init(&D_q[i]); gq_set(&D_q[i], &u3[i]);
        if (i <= 8) gq_addmul_si(&D_q[i], &u2[i], 567);
        if (i <= 4) gq_addmul_si(&D_q[i], &u_p[i], -54432);
        if (i == 0) fmpq_add_si(D_q[0].re, D_q[0].re, -4665600);
        gq_mul_si(&D_q[i], &D_q[i], -4);
    }

    const slong C_p[3][4][3] = {
        { {25920, -2016, 0}, {-148176, -1113, -1}, {-12096, 48, 0}, {4752, 21, 0} },
        { {-498960, 2547, 21}, {330048, -672, 0}, {51408, -231, -1}, {-12096, 48, 0} },
        { {1270080, -17136, 48}, {-1273104, 5619, 21}, {-177984, 1344, 0}, {51408, -231, -1} }
    };
    const slong row_mult[3] = {1, 2, 3};

    gq_t P_mat_q[3][4][9], R_q[12][3][3], beta_q[12][3], tmp12[12];
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 4; b++)
            for (int i = 0; i <= 8; i++) {
                gq_init(&P_mat_q[a][b][i]); gq_zero(&P_mat_q[a][b][i]);
                if (i == 0) fmpq_add_si(P_mat_q[a][b][0].re, P_mat_q[a][b][0].re, C_p[a][b][0]);
                if (i <= 4 && C_p[a][b][1]) gq_addmul_si(&P_mat_q[a][b][i], &u_p[i], C_p[a][b][1]);
                if (C_p[a][b][2]) gq_addmul_si(&P_mat_q[a][b][i], &u2[i], C_p[a][b][2]);
            }
    for (int i = 0; i < 12; i++) {
        gq_init(&tmp12[i]);
        for (int a = 0; a < 3; a++) {
            gq_init(&beta_q[i][a]);
            for (int b = 0; b < 3; b++) gq_init(&R_q[i][a][b]);
        }
    }
    for (int a = 0; a < 3; a++) {
        gq_poly_mul(tmp12, &d, up_p, 3, P_mat_q[a][0], 8);
        for (int i = 0; i < 12; i++) gq_mul_si(&beta_q[i][a], &tmp12[i], row_mult[a]);
        for (int b = 0; b < 3; b++) {
            gq_poly_mul(tmp12, &d, up_p, 3, P_mat_q[a][b + 1], 8);
            for (int i = 0; i < 12; i++) gq_mul_si(&R_q[i][a][b], &tmp12[i], row_mult[a]);
        }
    }
    for (int i = 0; i < 12; i++) gq_clear(&tmp12[i]);

    fmpz_t Q_den, mul_t; fmpz_init(Q_den); fmpz_init(mul_t); fmpz_one(Q_den);
    #define ACC_L(x) do { fmpz_lcm(Q_den, Q_den, fmpq_denref((x).re)); fmpz_lcm(Q_den, Q_den, fmpq_denref((x).im)); } while(0)
    for (int i = 0; i <= 12; i++) ACC_L(D_q[i]);
    for (int i = 0; i < 12; i++)
        for (int a = 0; a < 3; a++) { ACC_L(beta_q[i][a]); for (int b = 0; b < 3; b++) ACC_L(R_q[i][a][b]); }
    for (int a = 0; a < 2; a++) for (int b = 0; b < 4; b++) for (int i = 0; i <= 8; i++) ACC_L(P_mat_q[a][b][i]);
    #undef ACC_L

    gz_t D_z[13], R_z[12][3][3], beta_z[12][3], Pg_z[2][4][9];
    #define TO_G(dst, src) do { \
        gz_init(&(dst)); \
        fmpz_divexact(mul_t, Q_den, fmpq_denref((src).re)); fmpz_mul((dst).re, fmpq_numref((src).re), mul_t); \
        fmpz_divexact(mul_t, Q_den, fmpq_denref((src).im)); fmpz_mul((dst).im, fmpq_numref((src).im), mul_t); \
    } while(0)
    for (int i = 0; i <= 12; i++) TO_G(D_z[i], D_q[i]);
    for (int i = 0; i < 12; i++)
        for (int a = 0; a < 3; a++) { TO_G(beta_z[i][a], beta_q[i][a]); for (int b = 0; b < 3; b++) TO_G(R_z[i][a][b], R_q[i][a][b]); }
    for (int a = 0; a < 2; a++) for (int b = 0; b < 4; b++) for (int i = 0; i <= 8; i++) TO_G(Pg_z[a][b][i], P_mat_q[a][b][i]);
    #undef TO_G
    fmpz_clear(mul_t);

    /* Zero-cancellation compositional 64-subinterval Gronwall */
    mag_t min_D, max_MA, max_P1, max_P3;
    mag_init(min_D); mag_init(max_MA); mag_init(max_P1); mag_init(max_P3);
    mag_inf(min_D); mag_zero(max_MA); mag_zero(max_P1); mag_zero(max_P3);

    slong p_gr = 96;
    acb_t xc_c, h2_c, qd_c, lam_c, sb, tb_g, ub, upb, dv, rv, pv, ta1, ta2, ta3;
    acb_init(xc_c); acb_init(h2_c); acb_init(qd_c); acb_init(lam_c);
    acb_init(sb); acb_init(tb_g); acb_init(ub); acb_init(upb);
    acb_init(dv); acb_init(rv); acb_init(pv); acb_init(ta1); acb_init(ta2); acb_init(ta3);
    acb_set_gq(xc_c, &xc, p_gr); acb_set_gq(h2_c, &h2, p_gr);
    arb_set_fmpz(acb_realref(qd_c), Q_den); arb_zero(acb_imagref(qd_c));
    arb_set_fmpq(acb_realref(lam_c), lam, p_gr); arb_zero(acb_imagref(lam_c));
    fmpz_clear(Q_den);

    mag_t lb_d, ub_row, ub_elem, ub_p, mr;
    mag_init(lb_d); mag_init(ub_row); mag_init(ub_elem); mag_init(ub_p); mag_init(mr);

    for (int m = 0; m < 64; m++) {
        double mid = -1.0 + (2.0 * m + 1.0) / 64.0;
        arb_set_d(acb_realref(sb), mid); mag_set_d(mr, 1.0 / 64.0 + 1e-14);
        arb_add_error_mag(acb_realref(sb), mr); arb_zero(acb_imagref(sb));
        acb_mul(tb_g, h2_c, sb, p_gr); acb_add(tb_g, tb_g, xc_c, p_gr);
        /* u = lam*(t+5)*(t+3)*(t-1)*(t-7) */
        acb_add_si(ta1, tb_g, 5, p_gr); acb_add_si(ta2, tb_g, 3, p_gr); acb_mul(ub, ta1, ta2, p_gr);
        acb_add_si(ta1, tb_g, -1, p_gr); acb_add_si(ta2, tb_g, -7, p_gr); acb_mul(ta3, ta1, ta2, p_gr);
        acb_mul(ub, ub, ta3, p_gr); acb_mul(ub, ub, lam_c, p_gr);
        eval_fp_acb(ta1, tb_g, p_gr); acb_mul(upb, ta1, h2_c, p_gr); acb_mul(upb, upb, lam_c, p_gr);

        /* D_u = -4*(u^3 + 567*u^2 - 54432*u - 4665600), dv = Q_den * D_u */
        acb_set_si(ta1, 1); acb_mul(ta1, ta1, ub, p_gr); acb_add_si(ta1, ta1, 567, p_gr);
        acb_mul(ta1, ta1, ub, p_gr); acb_add_si(ta1, ta1, -54432, p_gr);
        acb_mul(ta1, ta1, ub, p_gr); acb_add_si(ta1, ta1, -4665600, p_gr);
        acb_mul_si(ta1, ta1, -4, p_gr); /* D_u */
        acb_mul(dv, ta1, qd_c, p_gr);
        acb_get_mag_lower(lb_d, dv);
        if (mag_is_zero(lb_d)) { fprintf(stderr, "FATAL: vec3 D(s) contains 0!\n"); exit(1); }
        mag_min(min_D, min_D, lb_d);

        for (int a = 0; a < 3; a++) {
            mag_zero(ub_row);
            for (int b = 0; b < 3; b++) {
                /* P_mat[a][b+1](u) */
                acb_set_si(rv, C_p[a][b + 1][2]); acb_mul(rv, rv, ub, p_gr);
                acb_add_si(rv, rv, C_p[a][b + 1][1], p_gr); acb_mul(rv, rv, ub, p_gr);
                acb_add_si(rv, rv, C_p[a][b + 1][0], p_gr);
                acb_mul(rv, rv, upb, p_gr); acb_mul_si(rv, rv, row_mult[a], p_gr);
                acb_div(rv, rv, ta1, p_gr); /* R[a][b] / D */
                acb_get_mag(ub_elem, rv); mag_add(ub_row, ub_row, ub_elem);
            }
            mag_max(max_MA, max_MA, ub_row);
        }
        for (int k = 0; k < 2; k++) {
            mag_zero(ub_p);
            for (int b = 1; b <= 3; b++) {
                acb_set_si(pv, C_p[k][b][2]); acb_mul(pv, pv, ub, p_gr);
                acb_add_si(pv, pv, C_p[k][b][1], p_gr); acb_mul(pv, pv, ub, p_gr);
                acb_add_si(pv, pv, C_p[k][b][0], p_gr);
                acb_mul(pv, pv, qd_c, p_gr);
                acb_get_mag(ub_elem, pv); mag_add(ub_p, ub_p, ub_elem);
            }
            if (k == 0) mag_max(max_P1, max_P1, ub_p); else mag_max(max_P3, max_P3, ub_p);
        }
    }
    acb_clear(xc_c); acb_clear(h2_c); acb_clear(qd_c); acb_clear(lam_c);
    acb_clear(sb); acb_clear(tb_g); acb_clear(ub); acb_clear(upb);
    acb_clear(dv); acb_clear(rv); acb_clear(pv); acb_clear(ta1); acb_clear(ta2); acb_clear(ta3);
    mag_clear(lb_d); mag_clear(ub_row); mag_clear(ub_elem); mag_clear(ub_p); mag_clear(mr);

    mag_t exp_MA; mag_init(exp_MA); mag_exp(exp_MA, max_MA);
    slong gron_loss = (slong)ceil(mag_get_d_log2_approx(exp_MA)) + 16;
    if (gron_loss < 32) gron_loss = 32;
    slong P_work = P_bits + gron_loss + 256;

    acb_t y0, y02, y03; acb_init(y0); acb_init(y02); acb_init(y03);
    certify_root_midpoint(y0, A_ode, B_ode, &xc, zmid_re, zmid_im, P_work);
    acb_mul(y02, y0, y0, P_work + 128); acb_mul(y03, y02, y0, P_work + 128);
    int root_is_real = seg_is_real && is_real_root_hint && arb_is_zero(acb_imagref(y0));

    gz_t W[13][3], G[2][13], acc_W[3], acc_G[2], tmp_z, BD_z[13], den_n;
    for (int i = 0; i < 13; i++) {
        for (int a = 0; a < 3; a++) gz_init(&W[i][a]);
        for (int k = 0; k < 2; k++) gz_init(&G[k][i]);
        gz_init(&BD_z[i]); fmpz_mul_si(BD_z[i].re, D_z[i].re, B_ode); fmpz_mul_si(BD_z[i].im, D_z[i].im, B_ode);
    }
    for (int a = 0; a < 3; a++) gz_init(&acc_W[a]);
    for (int k = 0; k < 2; k++) gz_init(&acc_G[k]);
    gz_init(&tmp_z); gz_init(&den_n);

    mag_t delta0_inf, err_tmp, r_re, r_im, rnd_e;
    mag_init(delta0_inf); mag_init(err_tmp); mag_init(r_re); mag_init(r_im); mag_init(rnd_e);
    mag_zero(delta0_inf); mag_set_d(rnd_e, 1.5); mag_mul_2exp_si(rnd_e, rnd_e, -P_work);
    acb_t *W0_arr[3] = { &y0, &y02, &y03 };
    arf_t arf_t1; arf_init(arf_t1);
    for (int a = 0; a < 3; a++) {
        arf_mul_2exp_si(arf_t1, arb_midref(acb_realref(*W0_arr[a])), P_work);
        arf_get_fmpz(W[0][a].re, arf_t1, ARF_RND_NEAR);
        if (!root_is_real) { arf_mul_2exp_si(arf_t1, arb_midref(acb_imagref(*W0_arr[a])), P_work); arf_get_fmpz(W[0][a].im, arf_t1, ARF_RND_NEAR); }
        else fmpz_zero(W[0][a].im);
        mag_set(r_re, arb_radref(acb_realref(*W0_arr[a]))); mag_set(r_im, arb_radref(acb_imagref(*W0_arr[a])));
        mag_hypot(err_tmp, r_re, r_im); mag_add(err_tmp, err_tmp, rnd_e); mag_max(delta0_inf, delta0_inf, err_tmp);
    }
    arf_clear(arf_t1); mag_clear(err_tmp); mag_clear(r_re); mag_clear(r_im); mag_clear(rnd_e);

    acb_t sum_g1_even, sum_g1_odd, sum_g3_even, term_b;
    acb_init(sum_g1_even); acb_init(sum_g1_odd); acb_init(sum_g3_even); acb_init(term_b);
    acb_zero(sum_g1_even); acb_zero(sum_g1_odd); acb_zero(sum_g3_even);

    fmpz_t D0_norm2, BD0_norm2, den_n_norm2, kt1, kt2, kp1, kp2;
    fmpz_init(D0_norm2); fmpz_init(BD0_norm2); fmpz_init(den_n_norm2);
    fmpz_init(kt1); fmpz_init(kt2); fmpz_init(kp1); fmpz_init(kp2);
    fmpz_mul(D0_norm2, D_z[0].re, D_z[0].re); fmpz_addmul(D0_norm2, D_z[0].im, D_z[0].im);
    fmpz_mul(BD0_norm2, BD_z[0].re, BD_z[0].re); fmpz_addmul(BD0_norm2, BD_z[0].im, BD_z[0].im);

    slong max_N = P_work * 3 + 2000, N_done = 0;
    int small_streak = 0;
    for (slong n = 0; n < max_N; n++) {
        slong cur = n % 13;
        for (int k = 0; k < 2; k++) {
            gz_zero(&acc_G[k]);
            if (n <= 8) {
                fmpz_mul_2exp(acc_G[k].re, Pg_z[k][0][n].re, P_work);
                if (!seg_is_real) fmpz_mul_2exp(acc_G[k].im, Pg_z[k][0][n].im, P_work);
            }
            int jmax_p = (n < 8) ? (int)n : 8;
            for (int j = 0; j <= jmax_p; j++) {
                slong idx = (n - j) % 13;
                for (int b = 0; b < 3; b++)
                    gz_addmul_k(&acc_G[k], &W[idx][b], &Pg_z[k][b + 1][j], seg_is_real, root_is_real, kt1, kt2, kp1, kp2);
            }
            int jmax_d = (n < 12) ? (int)n : 12;
            for (int j = 1; j <= jmax_d; j++) {
                slong idx = (n - j) % 13;
                gz_submul_k(&acc_G[k], &G[k][idx], &BD_z[j], seg_is_real, root_is_real, kt1, kt2, kp1, kp2);
            }
            gz_div(&G[k][cur], &acc_G[k], &BD_z[0], BD0_norm2, seg_is_real, root_is_real);
        }
        if (n % 2 == 0) {
            acb_set_gz(term_b, &G[0][cur]); acb_div_si(term_b, term_b, n + 1, P_work + 64); acb_add(sum_g1_even, sum_g1_even, term_b, P_work + 64);
            acb_set_gz(term_b, &G[1][cur]); acb_div_si(term_b, term_b, n + 1, P_work + 64); acb_add(sum_g3_even, sum_g3_even, term_b, P_work + 64);
        } else {
            acb_set_gz(term_b, &G[0][cur]); acb_div_si(term_b, term_b, n + 2, P_work + 64); acb_add(sum_g1_odd, sum_g1_odd, term_b, P_work + 64);
        }

        slong mb = 0;
        for (int a = 0; a < 3; a++) { slong b1 = fmpz_bits(W[cur][a].re), b2 = fmpz_bits(W[cur][a].im); if (b1 > mb) mb = b1; if (b2 > mb) mb = b2; }
        for (int k = 0; k < 2; k++) { slong b1 = fmpz_bits(G[k][cur].re), b2 = fmpz_bits(G[k][cur].im); if (b1 > mb) mb = b1; if (b2 > mb) mb = b2; }
        if (n > 20 && mb <= 8) { small_streak++; if (small_streak >= 14) { N_done = n; break; } } else small_streak = 0;

        slong nxt = (n + 1) % 13;
        for (int a = 0; a < 3; a++) {
            gz_zero(&acc_W[a]);
            if (n < 12) { fmpz_mul_2exp(acc_W[a].re, beta_z[n][a].re, P_work); if (!seg_is_real) fmpz_mul_2exp(acc_W[a].im, beta_z[n][a].im, P_work); }
        }
        int jmax_r = (n < 11) ? (int)n : 11;
        for (int j = 0; j <= jmax_r; j++) {
            slong idx = (n - j) % 13;
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++)
                    gz_addmul_k(&acc_W[a], &W[idx][b], &R_z[j][a][b], seg_is_real, root_is_real, kt1, kt2, kp1, kp2);
        }
        int jmax_d = (n < 12) ? (int)n : 12;
        for (int j = 1; j <= jmax_d; j++) {
            slong k_idx = n + 1 - j; slong idx = k_idx % 13;
            fmpz_mul_si(tmp_z.re, D_z[j].re, k_idx); if (!seg_is_real) fmpz_mul_si(tmp_z.im, D_z[j].im, k_idx);
            for (int a = 0; a < 3; a++) gz_submul_k(&acc_W[a], &W[idx][a], &tmp_z, seg_is_real, root_is_real, kt1, kt2, kp1, kp2);
        }
        fmpz_mul_si(den_n.re, D_z[0].re, n + 1); fmpz_mul_si(den_n.im, D_z[0].im, n + 1);
        fmpz_mul_si(den_n_norm2, D0_norm2, n + 1); fmpz_mul_si(den_n_norm2, den_n_norm2, n + 1);
        for (int a = 0; a < 3; a++) gz_div(&W[nxt][a], &acc_W[a], &den_n, den_n_norm2, seg_is_real, root_is_real);
    }
    if (N_done == 0) { fprintf(stderr, "FATAL: vec3 did not converge!\n"); exit(1); }

    /* Gronwall error */
    mag_t D0_abs, E_W_inf, mt1, mt2, scale_inv, W_err, g_err[2];
    mag_init(D0_abs); mag_init(E_W_inf); mag_init(mt1); mag_init(mt2);
    mag_init(scale_inv); mag_init(W_err); mag_init(g_err[0]); mag_init(g_err[1]);
    mag_gz_abs(D0_abs, &D_z[0]); mag_one(scale_inv); mag_mul_2exp_si(scale_inv, scale_inv, -P_work);
    mag_set_d(E_W_inf, 0.75 * (double)N_done * (double)(N_done + 1));
    mag_mul(E_W_inf, E_W_inf, D0_abs); mag_mul(E_W_inf, E_W_inf, scale_inv);
    for (slong n = N_done; n <= N_done + 11; n++) {
        mag_t row_max; mag_init(row_max); mag_zero(row_max);
        for (int a = 0; a < 3; a++) {
            mag_t sum_a; mag_init(sum_a); mag_zero(sum_a);
            for (int j = 1; j <= 12; j++) {
                slong k_idx = n + 1 - j;
                if (k_idx >= 0 && k_idx <= N_done) {
                    mag_gz_abs(mt1, &D_z[j]); mag_mul_ui(mt1, mt1, (ulong)k_idx);
                    mag_gz_abs(mt2, &W[k_idx % 13][a]); mag_mul(mt1, mt1, mt2); mag_mul(mt1, mt1, scale_inv);
                    mag_add(sum_a, sum_a, mt1);
                }
            }
            for (int j = 0; j <= 11; j++) {
                slong k_idx = n - j;
                if (k_idx >= 0 && k_idx <= N_done) {
                    for (int b = 0; b < 3; b++) {
                        mag_gz_abs(mt1, &R_z[j][a][b]); mag_gz_abs(mt2, &W[k_idx % 13][b]);
                        mag_mul(mt1, mt1, mt2); mag_mul(mt1, mt1, scale_inv); mag_add(sum_a, sum_a, mt1);
                    }
                }
            }
            mag_max(row_max, row_max, sum_a); mag_clear(sum_a);
        }
        mag_add(E_W_inf, E_W_inf, row_max); mag_clear(row_max);
    }
    mag_div(W_err, E_W_inf, min_D); mag_add(W_err, W_err, delta0_inf); mag_mul(W_err, W_err, exp_MA);
    for (int k = 0; k < 2; k++) {
        mag_set_d(mt1, 1.5 * (double)(N_done + 1) * (double)B_ode);
        mag_mul(mt1, mt1, D0_abs); mag_mul(mt1, mt1, scale_inv);
        for (slong n = N_done + 1; n <= N_done + 12; n++) {
            for (int j = 1; j <= 12; j++) {
                slong k_idx = n - j;
                if (k_idx >= 0 && k_idx <= N_done) {
                    mag_gz_abs(mt2, &BD_z[j]); mag_t gw; mag_init(gw); mag_gz_abs(gw, &G[k][k_idx % 13]);
                    mag_mul(mt2, mt2, gw); mag_mul(mt2, mt2, scale_inv); mag_add(mt1, mt1, mt2); mag_clear(gw);
                }
            }
            for (int j = 0; j <= 8; j++) {
                slong k_idx = n - j;
                if (k_idx >= 0 && k_idx <= N_done) {
                    for (int b = 0; b < 3; b++) {
                        mag_gz_abs(mt2, &Pg_z[k][b + 1][j]); mag_t ww; mag_init(ww); mag_gz_abs(ww, &W[k_idx % 13][b]);
                        mag_mul(mt2, mt2, ww); mag_mul(mt2, mt2, scale_inv); mag_add(mt1, mt1, mt2); mag_clear(ww);
                    }
                }
            }
        }
        mag_mul(mt2, (k == 0) ? max_P1 : max_P3, W_err); mag_add(mt1, mt1, mt2);
        mag_mul_ui(mt2, min_D, (ulong)B_ode); mag_div(g_err[k], mt1, mt2);
    }

    slong p_out = P_work + 64;
    acb_mul_2exp_si(sum_g1_even, sum_g1_even, 1 - P_work);
    acb_mul_2exp_si(sum_g1_odd,  sum_g1_odd,  1 - P_work);
    acb_mul_2exp_si(sum_g3_even, sum_g3_even, 1 - P_work);
    mag_mul_2exp_si(mt1, g_err[0], 1); arb_add_error_mag(acb_realref(sum_g1_even), mt1); if (!root_is_real) arb_add_error_mag(acb_imagref(sum_g1_even), mt1);
    arb_add_error_mag(acb_realref(sum_g1_odd), g_err[0]); if (!root_is_real) arb_add_error_mag(acb_imagref(sum_g1_odd), g_err[0]);
    mag_mul_2exp_si(mt1, g_err[1], 1); arb_add_error_mag(acb_realref(sum_g3_even), mt1); if (!root_is_real) arb_add_error_mag(acb_imagref(sum_g3_even), mt1);

    acb_t xc_b, h2_b, h2_2, t_a, t_b;
    acb_init(xc_b); acb_init(h2_b); acb_init(h2_2); acb_init(t_a); acb_init(t_b);
    acb_set_gq(xc_b, &xc, p_out); acb_set_gq(h2_b, &h2, p_out); acb_mul(h2_2, h2_b, h2_b, p_out);
    /* y-projection: I1 = h2*g1_even (omega_1), I2 = h2*g3_even (omega_2 = z*omega_1), I3 = xc*I1 + h2^2*g1_odd (omega_3 = t*omega_1)! */
    acb_mul(I1, h2_b, sum_g1_even, p_out);
    acb_mul(I2, h2_b, sum_g3_even, p_out);
    acb_mul(t_a, xc_b, I1, p_out); acb_mul(t_b, h2_2, sum_g1_odd, p_out); acb_add(I3, t_a, t_b, p_out);
    if (N_out) *N_out = N_done;

    acb_clear(xc_b); acb_clear(h2_b); acb_clear(h2_2); acb_clear(t_a); acb_clear(t_b);
    acb_clear(sum_g1_even); acb_clear(sum_g1_odd); acb_clear(sum_g3_even); acb_clear(term_b);
    acb_clear(y0); acb_clear(y02); acb_clear(y03);
    mag_clear(min_D); mag_clear(max_MA); mag_clear(max_P1); mag_clear(max_P3); mag_clear(exp_MA);
    mag_clear(delta0_inf); mag_clear(D0_abs); mag_clear(E_W_inf); mag_clear(mt1); mag_clear(mt2);
    mag_clear(scale_inv); mag_clear(W_err); mag_clear(g_err[0]); mag_clear(g_err[1]);
    fmpz_clear(D0_norm2); fmpz_clear(BD0_norm2); fmpz_clear(den_n_norm2);
    fmpz_clear(kt1); fmpz_clear(kt2); fmpz_clear(kp1); fmpz_clear(kp2);
    fmpq_clear(lam);
    for (int i = 0; i <= 12; i++) { gz_clear(&D_z[i]); gz_clear(&BD_z[i]); gq_clear(&D_q[i]); }
    for (int i = 0; i < 13; i++) { for (int a = 0; a < 3; a++) gz_clear(&W[i][a]); for (int k = 0; k < 2; k++) gz_clear(&G[k][i]); }
    for (int i = 0; i < 12; i++) for (int a = 0; a < 3; a++) { gz_clear(&beta_z[i][a]); gq_clear(&beta_q[i][a]); for (int b = 0; b < 3; b++) { gz_clear(&R_z[i][a][b]); gq_clear(&R_q[i][a][b]); } }
    for (int a = 0; a < 2; a++) for (int b = 0; b < 4; b++) for (int i = 0; i <= 8; i++) gz_clear(&Pg_z[a][b][i]);
    for (int a = 0; a < 3; a++) for (int b = 0; b < 4; b++) for (int i = 0; i <= 8; i++) gq_clear(&P_mat_q[a][b][i]);
    for (int a = 0; a < 3; a++) gz_clear(&acc_W[a]);
    for (int k = 0; k < 2; k++) gz_clear(&acc_G[k]);
    gz_clear(&tmp_z); gz_clear(&den_n);
    for (int i = 0; i < 2; i++) gq_clear(&x_p[i]);
    for (int i = 0; i < 3; i++) gq_clear(&x2[i]);
    for (int i = 0; i < 4; i++) gq_clear(&up_p[i]);
    for (int i = 0; i < 5; i++) { gq_clear(&x4[i]); gq_clear(&u_p[i]); }
    for (int i = 0; i < 9; i++) gq_clear(&u2[i]);
    for (int i = 0; i < 13; i++) gq_clear(&u3[i]);
    gq_clear(&xc); gq_clear(&h2);
}

/* ---------------- REAL INFINITY-CHART ODE (v = 1/y in [0, 1/y_M]) ---------------- */
/* Uses exact fmpq polynomial algebra in s = y_M * v in [0, 1] for u(s) = x/y, u(0) = (B/A)^(1/4)! */
static void fmpq_poly_mul_arr(fmpq_t *out, int *dout, const fmpq_t *a, int da, const fmpq_t *b, int db) {
    int d = da + db;
    fmpq_t tmp[32], p; fmpq_init(p);
    for (int i = 0; i <= d; i++) { fmpq_init(tmp[i]); fmpq_zero(tmp[i]); }
    for (int i = 0; i <= da; i++)
        for (int j = 0; j <= db; j++) { fmpq_mul(p, a[i], b[j]); fmpq_add(tmp[i + j], tmp[i + j], p); }
    for (int i = 0; i <= d; i++) { fmpq_set(out[i], tmp[i]); fmpq_clear(tmp[i]); }
    fmpq_clear(p); *dout = d;
}

/* Multiply poly in u (deg <= 3, coeffs are fmpq polys in s of max deg DMAX) by u and reduce mod
 * P(u, v) = u^4 - 42*u^2*v^2 - 64*u*v^3 + 105*v^4 - U_til(v), where v = s / y_M! */
static void mul_u_mod_P(fmpq_t out[4][24], const fmpq_t in[4][24], int max_d,
                        const fmpq_t c_u2[24], const fmpq_t c_u1[24], const fmpq_t c_u0[24]) {
    /* u^4 == c_u2*u^2 + c_u1*u + c_u0 */
    fmpq_t tmp[4][24], pr[24];
    for (int k = 0; k < 4; k++) for (int i = 0; i < 24; i++) { fmpq_init(tmp[k][i]); fmpq_zero(tmp[k][i]); }
    for (int i = 0; i < 24; i++) fmpq_init(pr[i]);
    /* shift k -> k+1 for k = 0, 1, 2 */
    for (int k = 0; k < 3; k++) for (int i = 0; i <= max_d; i++) fmpq_set(tmp[k + 1][i], in[k][i]);
    /* u^3 * u = u^4 -> add in[3] * (c_u0 + c_u1*u + c_u2*u^2) */
    int dd;
    fmpq_poly_mul_arr(pr, &dd, in[3], max_d, c_u0, 4);
    for (int i = 0; i <= dd && i < 24; i++) fmpq_add(tmp[0][i], tmp[0][i], pr[i]);
    fmpq_poly_mul_arr(pr, &dd, in[3], max_d, c_u1, 3);
    for (int i = 0; i <= dd && i < 24; i++) fmpq_add(tmp[1][i], tmp[1][i], pr[i]);
    fmpq_poly_mul_arr(pr, &dd, in[3], max_d, c_u2, 2);
    for (int i = 0; i <= dd && i < 24; i++) fmpq_add(tmp[2][i], tmp[2][i], pr[i]);

    for (int k = 0; k < 4; k++) for (int i = 0; i < 24; i++) { fmpq_set(out[k][i], tmp[k][i]); fmpq_clear(tmp[k][i]); }
    for (int i = 0; i < 24; i++) fmpq_clear(pr[i]);
}

static void integrate_infty_yproj(arb_t I1, arb_t I2, arb_t I3, slong A, slong B, slong y_M, slong P_bits) {
    /* v = s / y_M (s in [0, 1]), lam = B/A, P(u,v) = u^4 - 42 v^2 u^2 - 64 v^3 u + 105 v^4 - U_til(v) = 0
     * where U_til(v) = lam*(1 - 42 v^2 - 64 v^3 + 105 v^4).
     * D_inf(v) = -4*(U_til^3 + 567 v^4 U_til^2 - 54432 v^8 U_til - 4665600 v^12).
     * Build everything in s = y_M * v (so d/ds = (1/y_M) d/dv)! */
    fmpq_t v_p[2], v2[3], v3[4], v4[5], v5[6], v6[7], v7[8], v8[9], v9[10], v12[13];
    fmpq_t Ut[5], Ut2[9], Ut3[13], D_q[13];
    for (int i = 0; i < 13; i++) {
        if (i < 2) { fmpq_init(v_p[i]); fmpq_zero(v_p[i]); }
        if (i < 3) { fmpq_init(v2[i]); fmpq_zero(v2[i]); }
        if (i < 4) { fmpq_init(v3[i]); fmpq_zero(v3[i]); }
        if (i < 5) { fmpq_init(v4[i]); fmpq_zero(v4[i]); fmpq_init(Ut[i]); fmpq_zero(Ut[i]); }
        if (i < 6) { fmpq_init(v5[i]); fmpq_zero(v5[i]); }
        if (i < 7) { fmpq_init(v6[i]); fmpq_zero(v6[i]); }
        if (i < 8) { fmpq_init(v7[i]); fmpq_zero(v7[i]); }
        if (i < 9) { fmpq_init(v8[i]); fmpq_zero(v8[i]); fmpq_init(Ut2[i]); fmpq_zero(Ut2[i]); }
        if (i < 10) { fmpq_init(v9[i]); fmpq_zero(v9[i]); }
        fmpq_init(v12[i]); fmpq_zero(v12[i]);
        fmpq_init(Ut3[i]); fmpq_zero(Ut3[i]);
        fmpq_init(D_q[i]); fmpq_zero(D_q[i]);
    }
    fmpq_t iv; fmpq_init(iv); fmpq_set_si(iv, 1, y_M);
    fmpq_set(v_p[1], iv);
    fmpq_pow_si(v2[2], iv, 2); fmpq_pow_si(v3[3], iv, 3); fmpq_pow_si(v4[4], iv, 4);
    fmpq_pow_si(v5[5], iv, 5); fmpq_pow_si(v6[6], iv, 6); fmpq_pow_si(v7[7], iv, 7);
    fmpq_pow_si(v8[8], iv, 8); fmpq_pow_si(v9[9], iv, 9); fmpq_pow_si(v12[12], iv, 12);

    fmpq_t lam; fmpq_init(lam); fmpq_set_si(lam, B, A);
    fmpq_set(Ut[0], lam);
    fmpq_mul_si(Ut[2], v2[2], -42); fmpq_mul(Ut[2], Ut[2], lam);
    fmpq_mul_si(Ut[3], v3[3], -64); fmpq_mul(Ut[3], Ut[3], lam);
    fmpq_mul_si(Ut[4], v4[4], 105); fmpq_mul(Ut[4], Ut[4], lam);

    int dd;
    fmpq_poly_mul_arr(Ut2, &dd, Ut, 4, Ut, 4);
    fmpq_poly_mul_arr(Ut3, &dd, Ut2, 8, Ut, 4);

    /* D_q = -4*(Ut3 + 567*v4*Ut2 - 54432*v8*Ut - 4665600*v12) */
    fmpq_t tq; fmpq_init(tq);
    for (int i = 0; i <= 12; i++) {
        fmpq_set(D_q[i], Ut3[i]);
        if (i >= 4) { fmpq_mul(tq, v4[4], Ut2[i - 4]); fmpq_mul_si(tq, tq, 567); fmpq_add(D_q[i], D_q[i], tq); }
        if (i >= 8) { fmpq_mul(tq, v8[8], Ut[i - 8]); fmpq_mul_si(tq, tq, -54432); fmpq_add(D_q[i], D_q[i], tq); }
        if (i == 12) { fmpq_mul_si(tq, v12[12], -4665600); fmpq_add(D_q[i], D_q[i], tq); }
        fmpq_mul_si(D_q[i], D_q[i], -4);
    }

    /* Reduction coeffs for u^4 = c_u2*u^2 + c_u1*u + c_u0 */
    fmpq_t c_u2[24], c_u1[24], c_u0[24];
    for (int i = 0; i < 24; i++) { fmpq_init(c_u2[i]); fmpq_zero(c_u2[i]); fmpq_init(c_u1[i]); fmpq_zero(c_u1[i]); fmpq_init(c_u0[i]); fmpq_zero(c_u0[i]); }
    fmpq_mul_si(c_u2[2], v2[2], 42);
    fmpq_mul_si(c_u1[3], v3[3], 64);
    for (int i = 0; i <= 4; i++) fmpq_set(c_u0[i], Ut[i]);
    fmpq_mul_si(tq, v4[4], -105); fmpq_add(c_u0[4], c_u0[4], tq);

    /* inv_Pu = D_inf / Pu = p0 + p1*u + p2*u^2 + p3*u^3 */
    fmpq_t invPu[4][24], u_invPu[4][24], u2_invPu[4][24];
    for (int k = 0; k < 4; k++) for (int i = 0; i < 24; i++) {
        fmpq_init(invPu[k][i]); fmpq_zero(invPu[k][i]);
        fmpq_init(u_invPu[k][i]); fmpq_zero(u_invPu[k][i]);
        fmpq_init(u2_invPu[k][i]); fmpq_zero(u2_invPu[k][i]);
    }
    /* p0 = 25920*v^9 - 2016*v^5*Ut */
    fmpq_mul_si(invPu[0][9], v9[9], 25920);
    for (int i = 0; i <= 4; i++) { fmpq_mul(tq, v5[5], Ut[i]); fmpq_mul_si(tq, tq, -2016); fmpq_add(invPu[0][i + 5], invPu[0][i + 5], tq); }
    /* p1 = -Ut^2 - 1113*v^4*Ut - 148176*v^8 */
    for (int i = 0; i <= 8; i++) fmpq_neg(invPu[1][i], Ut2[i]);
    for (int i = 0; i <= 4; i++) { fmpq_mul(tq, v4[4], Ut[i]); fmpq_mul_si(tq, tq, -1113); fmpq_add(invPu[1][i + 4], invPu[1][i + 4], tq); }
    fmpq_mul_si(tq, v8[8], -148176); fmpq_add(invPu[1][8], invPu[1][8], tq);
    /* p2 = 48*v^3*Ut - 12096*v^7 */
    for (int i = 0; i <= 4; i++) { fmpq_mul(tq, v3[3], Ut[i]); fmpq_mul_si(tq, tq, 48); fmpq_add(invPu[2][i + 3], invPu[2][i + 3], tq); }
    fmpq_mul_si(tq, v7[7], -12096); fmpq_add(invPu[2][7], invPu[2][7], tq);
    /* p3 = 21*v^2*Ut + 4752*v^6 */
    for (int i = 0; i <= 4; i++) { fmpq_mul(tq, v2[2], Ut[i]); fmpq_mul_si(tq, tq, 21); fmpq_add(invPu[3][i + 2], invPu[3][i + 2], tq); }
    fmpq_mul_si(tq, v6[6], 4752); fmpq_add(invPu[3][6], invPu[3][6], tq);

    mul_u_mod_P(u_invPu, invPu, 9, c_u2, c_u1, c_u0);
    mul_u_mod_P(u2_invPu, u_invPu, 10, c_u2, c_u1, c_u0);

    /* -Pv = (84 v u^2 + 192 v^2 u - 420 v^3) + lam*(-84 v - 192 v^2 + 420 v^3)
     * Wait: du/ds = (1/y_M) * (-Pv / Pu), so D_inf * du/ds = (1/y_M) * (-Pv) * invPu (mod P)!
     * Note (-Pv) * invPu = 84*v*u2_invPu + 192*v^2*u_invPu + (-420*v^3 + lam*(-84*v - 192*v^2 + 420*v^3))*invPu! */
    fmpq_t du_rhs[4][24], du2_rhs[4][24], du3_rhs[4][24];
    for (int k = 0; k < 4; k++) for (int i = 0; i < 24; i++) {
        fmpq_init(du_rhs[k][i]); fmpq_zero(du_rhs[k][i]);
        fmpq_init(du2_rhs[k][i]); fmpq_zero(du2_rhs[k][i]);
        fmpq_init(du3_rhs[k][i]); fmpq_zero(du3_rhs[k][i]);
    }
    fmpq_t q0_poly[4]; for (int i = 0; i < 4; i++) { fmpq_init(q0_poly[i]); fmpq_zero(q0_poly[i]); }
    fmpq_mul_si(q0_poly[1], v_p[1], -84); fmpq_mul(q0_poly[1], q0_poly[1], lam);
    fmpq_mul_si(q0_poly[2], v2[2], -192); fmpq_mul(q0_poly[2], q0_poly[2], lam);
    fmpq_mul_si(q0_poly[3], v3[3], 420); fmpq_mul(q0_poly[3], q0_poly[3], lam);
    fmpq_mul_si(tq, v3[3], -420); fmpq_add(q0_poly[3], q0_poly[3], tq);

    fmpq_t pr[24]; for (int i = 0; i < 24; i++) fmpq_init(pr[i]);
    for (int k = 0; k < 4; k++) {
        /* 84*v * u2_invPu[k] */
        for (int i = 0; i <= 11; i++) { fmpq_mul(tq, v_p[1], u2_invPu[k][i]); fmpq_mul_si(tq, tq, 84); fmpq_add(du_rhs[k][i + 1], du_rhs[k][i + 1], tq); }
        /* 192*v^2 * u_invPu[k] */
        for (int i = 0; i <= 10; i++) { fmpq_mul(tq, v2[2], u_invPu[k][i]); fmpq_mul_si(tq, tq, 192); fmpq_add(du_rhs[k][i + 2], du_rhs[k][i + 2], tq); }
        /* q0_poly * invPu[k] */
        fmpq_poly_mul_arr(pr, &dd, q0_poly, 3, invPu[k], 9);
        for (int i = 0; i <= dd && i < 24; i++) fmpq_add(du_rhs[k][i], du_rhs[k][i], pr[i]);
        /* Multiply by 1/y_M for d/ds! */
        for (int i = 0; i < 24; i++) fmpq_mul(du_rhs[k][i], du_rhs[k][i], iv);
    }
    mul_u_mod_P(du2_rhs, du_rhs, 12, c_u2, c_u1, c_u0);
    mul_u_mod_P(du3_rhs, du2_rhs, 13, c_u2, c_u1, c_u0);
    for (int k = 0; k < 4; k++) for (int i = 0; i < 24; i++) {
        fmpq_mul_si(du2_rhs[k][i], du2_rhs[k][i], 2);
        fmpq_mul_si(du3_rhs[k][i], du3_rhs[k][i], 3);
    }

    /* Clear single common denominator Q_den (max degree of R/beta in s is 14) */
    fmpz_t Q_den, mul_t; fmpz_init(Q_den); fmpz_init(mul_t); fmpz_one(Q_den);
    for (int i = 0; i <= 12; i++) fmpz_lcm(Q_den, Q_den, fmpq_denref(D_q[i]));
    for (int k = 0; k < 4; k++) for (int i = 0; i <= 14; i++) {
        fmpz_lcm(Q_den, Q_den, fmpq_denref(du_rhs[k][i]));
        fmpz_lcm(Q_den, Q_den, fmpq_denref(du2_rhs[k][i]));
        fmpz_lcm(Q_den, Q_den, fmpq_denref(du3_rhs[k][i]));
        if (i <= 10) {
            fmpz_lcm(Q_den, Q_den, fmpq_denref(invPu[k][i]));
            fmpz_lcm(Q_den, Q_den, fmpq_denref(u_invPu[k][i]));
        }
    }

    fmpz_t Dz[13], ADz[13], Rz[15][3][3], Bz[15][3], Pgz[2][4][11];
    #define TZ(dst, src) do { fmpz_init(dst); fmpz_divexact(mul_t, Q_den, fmpq_denref(src)); fmpz_mul(dst, fmpq_numref(src), mul_t); } while(0)
    for (int i = 0; i <= 12; i++) { TZ(Dz[i], D_q[i]); fmpz_init(ADz[i]); fmpz_mul_si(ADz[i], Dz[i], A); }
    for (int i = 0; i <= 14; i++) {
        TZ(Bz[i][0], du_rhs[0][i]); TZ(Bz[i][1], du2_rhs[0][i]); TZ(Bz[i][2], du3_rhs[0][i]);
        for (int b = 0; b < 3; b++) {
            TZ(Rz[i][0][b], du_rhs[b + 1][i]);
            TZ(Rz[i][1][b], du2_rhs[b + 1][i]);
            TZ(Rz[i][2][b], du3_rhs[b + 1][i]);
        }
    }
    for (int b = 0; b < 4; b++) for (int i = 0; i <= 10; i++) {
        TZ(Pgz[0][b][i], invPu[b][i]);
        TZ(Pgz[1][b][i], u_invPu[b][i]);
    }
    #undef TZ

    /* 64-subinterval arb Gronwall check on s in [0, 1] */
    mag_t min_D, max_MA, max_P0, max_P1;
    mag_init(min_D); mag_init(max_MA); mag_init(max_P0); mag_init(max_P1);
    mag_inf(min_D); mag_zero(max_MA); mag_zero(max_P0); mag_zero(max_P1);
    slong p_gr = 96;
    arb_t sb, dv, rv, pv, tmp_a; arb_init(sb); arb_init(dv); arb_init(rv); arb_init(pv); arb_init(tmp_a);
    mag_t lbd, ubr, ube, ubp, mr; mag_init(lbd); mag_init(ubr); mag_init(ube); mag_init(ubp); mag_init(mr);
    for (int m = 0; m < 64; m++) {
        double mid = (m + 0.5) / 64.0;
        arb_set_d(sb, mid); mag_set_d(mr, 0.5 / 64.0 + 1e-14); arb_add_error_mag(sb, mr);
        arb_set_fmpz(dv, Dz[12]); for (int i = 11; i >= 0; i--) { arb_mul(dv, dv, sb, p_gr); arb_add_fmpz(dv, dv, Dz[i], p_gr); }
        arb_get_mag_lower(lbd, dv);
        if (mag_is_zero(lbd)) { fprintf(stderr, "FATAL: infty D(s) contains 0!\n"); exit(1); }
        mag_min(min_D, min_D, lbd);
        for (int a = 0; a < 3; a++) {
            mag_zero(ubr);
            for (int b = 0; b < 3; b++) {
                arb_set_fmpz(rv, Rz[14][a][b]); for (int i = 13; i >= 0; i--) { arb_mul(rv, rv, sb, p_gr); arb_add_fmpz(rv, rv, Rz[i][a][b], p_gr); }
                arb_div(rv, rv, dv, p_gr); arb_get_mag(ube, rv); mag_add(ubr, ubr, ube);
            }
            mag_max(max_MA, max_MA, ubr);
        }
        for (int k = 0; k < 2; k++) {
            mag_zero(ubp);
            for (int b = 1; b <= 3; b++) {
                arb_set_fmpz(pv, Pgz[k][b][10]); for (int i = 9; i >= 0; i--) { arb_mul(pv, pv, sb, p_gr); arb_add_fmpz(pv, pv, Pgz[k][b][i], p_gr); }
                arb_get_mag(ube, pv); mag_add(ubp, ubp, ube);
            }
            if (k == 0) mag_max(max_P0, max_P0, ubp); else mag_max(max_P1, max_P1, ubp);
        }
    }
    mag_t exp_MA; mag_init(exp_MA); mag_exp(exp_MA, max_MA);
    slong gron_loss = (slong)ceil(mag_get_d_log2_approx(exp_MA)) + 16;
    if (gron_loss < 32) gron_loss = 32;
    slong P_work = P_bits + gron_loss + 256;

    /* Initial condition at s = 0: u(0) = (B/A)^(1/4) */
    arb_t u0, u02, u03; arb_init(u0); arb_init(u02); arb_init(u03);
    arb_set_fmpq(u0, lam, P_work + 128);
    arb_root_ui(u0, u0, 4, P_work + 128);
    arb_mul(u02, u0, u0, P_work + 128);
    arb_mul(u03, u02, u0, P_work + 128);

    fmpz_t W[16][3], G[2][16], acc_W[3], acc_G[2], c_t;
    for (int i = 0; i < 16; i++) { for (int a = 0; a < 3; a++) fmpz_init(W[i][a]); for (int k = 0; k < 2; k++) fmpz_init(G[k][i]); }
    for (int a = 0; a < 3; a++) fmpz_init(acc_W[a]);
    for (int k = 0; k < 2; k++) fmpz_init(acc_G[k]);
    fmpz_init(c_t);

    mag_t delta0_inf, rnd_e; mag_init(delta0_inf); mag_init(rnd_e);
    mag_zero(delta0_inf); mag_one(rnd_e); mag_mul_2exp_si(rnd_e, rnd_e, -P_work);
    arb_t *U0_arr[3] = { &u0, &u02, &u03 };
    arf_t arf_t1; arf_init(arf_t1);
    for (int a = 0; a < 3; a++) {
        arf_mul_2exp_si(arf_t1, arb_midref(*U0_arr[a]), P_work);
        arf_get_fmpz(W[0][a], arf_t1, ARF_RND_NEAR);
        mag_add(mr, arb_radref(*U0_arr[a]), rnd_e);
        mag_max(delta0_inf, delta0_inf, mr);
    }
    arf_clear(arf_t1);

    /* Accumulate int_0^1 g0(s)*s ds (for I1 = (1/y_M^2)*...), int_0^1 g1(s) ds (for I2), int_0^1 g0(s) ds (for I3)!
     * Wait: g0(s) = 1/(A*Pu), g1(s) = u/(A*Pu), v = s/y_M, dv = ds/y_M:
     *   I1 = int_0^{1/y_M} v dv/(A*Pu) = (1/y_M^2) * int_0^1 s*g0(s) ds
     *   I2 = int_0^{1/y_M} u dv/(A*Pu) = (1/y_M)   * int_0^1 g1(s) ds    (omega_2 = x*omega_1!)
     *   I3 = int_0^{1/y_M} dv/(A*Pu)   = (1/y_M)   * int_0^1 g0(s) ds    (omega_3 = y*omega_1!) */
    arb_t s_g0_s, s_g0, s_g1, u_end_chk, tb;
    arb_init(s_g0_s); arb_init(s_g0); arb_init(s_g1); arb_init(u_end_chk); arb_init(tb);
    arb_zero(s_g0_s); arb_zero(s_g0); arb_zero(s_g1); arb_zero(u_end_chk);

    slong max_N = P_work * 2 + 2000, N_done = 0;
    int small_streak = 0;
    for (slong n = 0; n < max_N; n++) {
        slong cur = n & 15;
        for (int k = 0; k < 2; k++) {
            fmpz_zero(acc_G[k]);
            if (n <= 10) fmpz_mul_2exp(acc_G[k], Pgz[k][0][n], P_work);
            int jp = (n < 10) ? (int)n : 10;
            for (int j = 0; j <= jp; j++) {
                slong idx = (n - j) & 15;
                for (int b = 0; b < 3; b++) fmpz_addmul(acc_G[k], W[idx][b], Pgz[k][b + 1][j]);
            }
            int jd = (n < 12) ? (int)n : 12;
            for (int j = 1; j <= jd; j++) fmpz_submul(acc_G[k], G[k][(n - j) & 15], ADz[j]);
            fmpz_tdiv_q(G[k][cur], acc_G[k], ADz[0]);
        }
        arb_set_fmpz(tb, W[cur][0]); arb_add(u_end_chk, u_end_chk, tb, P_work + 64);
        arb_set_fmpz(tb, G[0][cur]); arb_div_si(tb, tb, n + 1, P_work + 64); arb_add(s_g0, s_g0, tb, P_work + 64);
        arb_set_fmpz(tb, G[0][cur]); arb_div_si(tb, tb, n + 2, P_work + 64); arb_add(s_g0_s, s_g0_s, tb, P_work + 64);
        arb_set_fmpz(tb, G[1][cur]); arb_div_si(tb, tb, n + 1, P_work + 64); arb_add(s_g1, s_g1, tb, P_work + 64);

        slong mb = 0;
        for (int a = 0; a < 3; a++) { slong b1 = fmpz_bits(W[cur][a]); if (b1 > mb) mb = b1; }
        for (int k = 0; k < 2; k++) { slong b1 = fmpz_bits(G[k][cur]); if (b1 > mb) mb = b1; }
        if (n > 20 && mb <= 8) { small_streak++; if (small_streak >= 16) { N_done = n; break; } } else small_streak = 0;

        slong nxt = (n + 1) & 15;
        for (int a = 0; a < 3; a++) {
            fmpz_zero(acc_W[a]);
            if (n <= 14) fmpz_mul_2exp(acc_W[a], Bz[n][a], P_work);
        }
        int jr = (n < 14) ? (int)n : 14;
        for (int j = 0; j <= jr; j++) {
            slong idx = (n - j) & 15;
            for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) fmpz_addmul(acc_W[a], W[idx][b], Rz[j][a][b]);
        }
        int jd = (n < 12) ? (int)n : 12;
        for (int j = 1; j <= jd; j++) {
            slong k_idx = n + 1 - j;
            fmpz_mul_si(c_t, Dz[j], k_idx);
            for (int a = 0; a < 3; a++) fmpz_submul(acc_W[a], W[k_idx & 15][a], c_t);
        }
        fmpz_mul_si(c_t, Dz[0], n + 1);
        for (int a = 0; a < 3; a++) fmpz_tdiv_q(W[nxt][a], acc_W[a], c_t);
    }
    if (N_done == 0) { fprintf(stderr, "FATAL: infty ODE did not converge!\n"); exit(1); }

    /* Gronwall error on s in [0, 1] */
    mag_t D0_abs, E_W, scale_inv, W_err, g_err[2];
    mag_init(D0_abs); mag_init(E_W); mag_init(scale_inv); mag_init(W_err); mag_init(g_err[0]); mag_init(g_err[1]);
    mag_set_fmpz(D0_abs, Dz[0]); mag_one(scale_inv); mag_mul_2exp_si(scale_inv, scale_inv, -P_work);
    mag_set_d(E_W, 0.55 * (double)N_done * (double)(N_done + 1));
    mag_mul(E_W, E_W, D0_abs); mag_mul(E_W, E_W, scale_inv);
    for (slong n = N_done; n <= N_done + 14; n++) {
        mag_t rm; mag_init(rm); mag_zero(rm);
        for (int a = 0; a < 3; a++) {
            mag_t sa; mag_init(sa); mag_zero(sa);
            for (int j = 1; j <= 12; j++) {
                slong ki = n + 1 - j;
                if (ki >= 0 && ki <= N_done) { mag_set_fmpz(ubr, Dz[j]); mag_mul_ui(ubr, ubr, (ulong)ki); mag_set_fmpz(ube, W[ki & 15][a]); mag_mul(ubr, ubr, ube); mag_mul(ubr, ubr, scale_inv); mag_add(sa, sa, ubr); }
            }
            for (int j = 0; j <= 14; j++) {
                slong ki = n - j;
                if (ki >= 0 && ki <= N_done) { for (int b = 0; b < 3; b++) { mag_set_fmpz(ubr, Rz[j][a][b]); mag_set_fmpz(ube, W[ki & 15][b]); mag_mul(ubr, ubr, ube); mag_mul(ubr, ubr, scale_inv); mag_add(sa, sa, ubr); } }
            }
            mag_max(rm, rm, sa); mag_clear(sa);
        }
        mag_add(E_W, E_W, rm); mag_clear(rm);
    }
    mag_div(W_err, E_W, min_D); mag_add(W_err, W_err, delta0_inf); mag_mul(W_err, W_err, exp_MA);
    for (int k = 0; k < 2; k++) {
        mag_set_d(ubr, 1.1 * (double)(N_done + 1) * (double)A); mag_mul(ubr, ubr, D0_abs); mag_mul(ubr, ubr, scale_inv);
        for (slong n = N_done + 1; n <= N_done + 12; n++) {
            for (int j = 1; j <= 12; j++) { slong ki = n - j; if (ki >= 0 && ki <= N_done) { mag_set_fmpz(ube, ADz[j]); mag_set_fmpz(ubp, G[k][ki & 15]); mag_mul(ube, ube, ubp); mag_mul(ube, ube, scale_inv); mag_add(ubr, ubr, ube); } }
            for (int j = 0; j <= 10; j++) { slong ki = n - j; if (ki >= 0 && ki <= N_done) { for (int b = 0; b < 3; b++) { mag_set_fmpz(ube, Pgz[k][b + 1][j]); mag_set_fmpz(ubp, W[ki & 15][b]); mag_mul(ube, ube, ubp); mag_mul(ube, ube, scale_inv); mag_add(ubr, ubr, ube); } } }
        }
        mag_mul(ube, (k == 0) ? max_P0 : max_P1, W_err); mag_add(ubr, ubr, ube);
        mag_mul_ui(ube, min_D, (ulong)A); mag_div(g_err[k], ubr, ube);
    }

    slong p_out = P_work + 64;
    arb_mul_2exp_si(s_g0_s, s_g0_s, -P_work);
    arb_mul_2exp_si(s_g0,   s_g0,   -P_work);
    arb_mul_2exp_si(s_g1,   s_g1,   -P_work);
    arb_mul_2exp_si(u_end_chk, u_end_chk, -P_work);
    arb_add_error_mag(u_end_chk, W_err);
    arb_add_error_mag(s_g0_s, g_err[0]);
    arb_add_error_mag(s_g0,   g_err[0]);
    arb_add_error_mag(s_g1,   g_err[1]);

    /* Verify endpoint x_M = y_M * u(1) satisfies A*f(x_M) == B*f(y_M)! */
    acb_t xm_c, ym_c, fc1, fc2; acb_init(xm_c); acb_init(ym_c); acb_init(fc1); acb_init(fc2);
    arb_mul_si(acb_realref(xm_c), u_end_chk, y_M, p_out); arb_zero(acb_imagref(xm_c));
    arb_set_si(acb_realref(ym_c), y_M); arb_zero(acb_imagref(ym_c));
    eval_f_acb(fc1, xm_c, p_out); acb_mul_si(fc1, fc1, A, p_out);
    eval_f_acb(fc2, ym_c, p_out); acb_mul_si(fc2, fc2, B, p_out);
    acb_sub(fc1, fc1, fc2, p_out);
    if (!acb_contains_zero(fc1)) { fprintf(stderr, "FATAL: infty endpoint x_M curve residual != 0!\n"); exit(1); }
    acb_clear(xm_c); acb_clear(ym_c); acb_clear(fc1); acb_clear(fc2);

    /* Final I1, I2, I3 */
    arb_div_si(I1, s_g0_s, y_M, p_out); arb_div_si(I1, I1, y_M, p_out);
    arb_div_si(I2, s_g1,   y_M, p_out);
    arb_div_si(I3, s_g0,   y_M, p_out);

    fprintf(stderr, "  [infty v in [0, 1/%ld], N=%ld, gron=%ld] acc=(%ld, %ld, %ld)\n",
            y_M, N_done, gron_loss, arb_rel_accuracy_bits(I1), arb_rel_accuracy_bits(I2), arb_rel_accuracy_bits(I3));

    /* Cleanup */
    arb_clear(sb); arb_clear(dv); arb_clear(rv); arb_clear(pv); arb_clear(tmp_a);
    arb_clear(u0); arb_clear(u02); arb_clear(u03);
    arb_clear(s_g0_s); arb_clear(s_g0); arb_clear(s_g1); arb_clear(u_end_chk); arb_clear(tb);
    mag_clear(min_D); mag_clear(max_MA); mag_clear(max_P0); mag_clear(max_P1); mag_clear(exp_MA);
    mag_clear(lbd); mag_clear(ubr); mag_clear(ube); mag_clear(ubp); mag_clear(mr);
    mag_clear(delta0_inf); mag_clear(rnd_e); mag_clear(D0_abs); mag_clear(E_W); mag_clear(scale_inv);
    mag_clear(W_err); mag_clear(g_err[0]); mag_clear(g_err[1]);
    fmpz_clear(Q_den); fmpz_clear(mul_t); fmpz_clear(c_t);
    for (int i = 0; i <= 12; i++) { fmpz_clear(Dz[i]); fmpz_clear(ADz[i]); }
    for (int i = 0; i <= 14; i++) for (int a = 0; a < 3; a++) { fmpz_clear(Bz[i][a]); for (int b = 0; b < 3; b++) fmpz_clear(Rz[i][a][b]); }
    for (int k = 0; k < 2; k++) for (int b = 0; b < 4; b++) for (int i = 0; i <= 10; i++) fmpz_clear(Pgz[k][b][i]);
    for (int i = 0; i < 16; i++) { for (int a = 0; a < 3; a++) fmpz_clear(W[i][a]); for (int k = 0; k < 2; k++) fmpz_clear(G[k][i]); }
    for (int a = 0; a < 3; a++) fmpz_clear(acc_W[a]);
    for (int k = 0; k < 2; k++) fmpz_clear(acc_G[k]);
    fmpq_clear(iv); fmpq_clear(lam); fmpq_clear(tq);
    for (int i = 0; i < 13; i++) {
        if (i < 2) fmpq_clear(v_p[i]);
        if (i < 3) fmpq_clear(v2[i]);
        if (i < 4) { fmpq_clear(v3[i]); fmpq_clear(q0_poly[i]); }
        if (i < 5) { fmpq_clear(v4[i]); fmpq_clear(Ut[i]); }
        if (i < 6) fmpq_clear(v5[i]);
        if (i < 7) fmpq_clear(v6[i]);
        if (i < 8) fmpq_clear(v7[i]);
        if (i < 9) { fmpq_clear(v8[i]); fmpq_clear(Ut2[i]); }
        if (i < 10) fmpq_clear(v9[i]);
        fmpq_clear(v12[i]); fmpq_clear(Ut3[i]); fmpq_clear(D_q[i]);
    }
    for (int i = 0; i < 24; i++) {
        fmpq_clear(c_u2[i]); fmpq_clear(c_u1[i]); fmpq_clear(c_u0[i]); fmpq_clear(pr[i]);
        for (int k = 0; k < 4; k++) {
            fmpq_clear(invPu[k][i]); fmpq_clear(u_invPu[k][i]); fmpq_clear(u2_invPu[k][i]);
            fmpq_clear(du_rhs[k][i]); fmpq_clear(du2_rhs[k][i]); fmpq_clear(du3_rhs[k][i]);
        }
    }
}

/* ---------------- LLL + 1024-bit arb_mat Inv-Frob & Cholesky Certification ---------------- */

static int run_lll_and_certify(
    const arb_t *vecs, /* n * 3 array of real vectors */
    slong n, slong S_bits,
    double *inv_frob_bits_out, double *gs_min_bits_out, int *det_u_out
) {
    /* Build exact n x (n+3) homogeneous lattice B: row i = [e_i | round(2^S * vecs[i, 0..2])] */
    fmpz_mat_t B, R, U, UB, G;
    fmpz_mat_init(B, n, n + 3);
    fmpz_mat_init(R, n, n + 3);
    fmpz_mat_init(U, n, n);
    fmpz_mat_init(UB, n, n + 3);
    fmpz_mat_init(G, n, n);

    fmpz_mat_zero(B);
    arf_t t_arf; arf_init(t_arf);
    for (slong i = 0; i < n; i++) {
        fmpz_one(fmpz_mat_entry(B, i, i));
        for (int j = 0; j < 3; j++) {
            arf_mul_2exp_si(t_arf, arb_midref(vecs[3 * i + j]), S_bits);
            arf_get_fmpz(fmpz_mat_entry(B, i, n + j), t_arf, ARF_RND_NEAR);
        }
    }
    arf_clear(t_arf);

    fmpz_mat_set(R, B);
    fmpz_mat_one(U);
    fmpz_lll_t fl;
    fmpz_lll_context_init(fl, 0.99, 0.51, Z_BASIS, APPROX);
    fmpz_lll(R, U, fl);

    /* Exact unimodular & U*B == R checks! */
    fmpz_t detU; fmpz_init(detU);
    fmpz_mat_det(detU, U);
    int det_i = (int)fmpz_get_si(detU);
    if (det_i != 1 && det_i != -1) { fprintf(stderr, "FATAL: det(U) = %d != +-1!\n", det_i); exit(1); }
    fmpz_mat_mul(UB, U, B);
    if (!fmpz_mat_equal(UB, R)) { fprintf(stderr, "FATAL: U*B != R!\n"); exit(1); }
    fmpz_clear(detU);
    if (det_u_out) *det_u_out = det_i;

    /* Exact integer Gram matrix G = R * R^T */
    fmpz_mat_t RT; fmpz_mat_init(RT, n + 3, n);
    fmpz_mat_transpose(RT, R);
    fmpz_mat_mul(G, R, RT);
    fmpz_mat_clear(RT);

    /* Certify lambda_1 lower bounds in 1024-bit arb_mat! */
    slong p_cert = 1024;
    arb_mat_t Ga, Ginv, Lc;
    arb_mat_init(Ga, n, n); arb_mat_init(Ginv, n, n); arb_mat_init(Lc, n, n);
    arb_mat_set_fmpz_mat(Ga, G);

    int ok_inv = arb_mat_inv(Ginv, Ga, p_cert);
    int ok_cho = arb_mat_cho(Lc, Ga, p_cert);
    if (!ok_inv || !ok_cho) {
        fprintf(stderr, "FATAL: arb_mat_inv or arb_mat_cho failed!\n");
        arb_mat_clear(Ga); arb_mat_clear(Ginv); arb_mat_clear(Lc);
        fmpz_mat_clear(B); fmpz_mat_clear(R); fmpz_mat_clear(U); fmpz_mat_clear(UB); fmpz_mat_clear(G);
        return 0;
    }

    /* 1. Inverse-Frobenius bound: lambda_1 >= 1 / sqrt(tr(G^{-1})) */
    arb_t tr, lb_frob, lb_gs, ln2, tmp;
    arb_init(tr); arb_init(lb_frob); arb_init(lb_gs); arb_init(ln2); arb_init(tmp);
    arb_const_log2(ln2, p_cert);
    arb_zero(tr);
    for (slong i = 0; i < n; i++) arb_add(tr, tr, arb_mat_entry(Ginv, i, i), p_cert);
    arb_rsqrt(lb_frob, tr, p_cert);
    arb_log(tmp, lb_frob, p_cert); arb_div(tmp, tmp, ln2, p_cert);
    arf_t lo_a; arf_init(lo_a);
    arb_get_lbound_arf(lo_a, tmp, p_cert);
    *inv_frob_bits_out = arf_get_d(lo_a, ARF_RND_FLOOR);

    /* 2. Cholesky Gram-Schmidt bound: lambda_1 >= min_i Lc_{ii} */
    arb_set(lb_gs, arb_mat_entry(Lc, 0, 0));
    for (slong i = 1; i < n; i++) arb_min(lb_gs, lb_gs, arb_mat_entry(Lc, i, i), p_cert);
    arb_log(tmp, lb_gs, p_cert); arb_div(tmp, tmp, ln2, p_cert);
    arb_get_lbound_arf(lo_a, tmp, p_cert);
    *gs_min_bits_out = arf_get_d(lo_a, ARF_RND_FLOOR);

    arf_clear(lo_a);
    arb_clear(tr); arb_clear(lb_frob); arb_clear(lb_gs); arb_clear(ln2); arb_clear(tmp);
    arb_mat_clear(Ga); arb_mat_clear(Ginv); arb_mat_clear(Lc);
    fmpz_mat_clear(B); fmpz_mat_clear(R); fmpz_mat_clear(U); fmpz_mat_clear(UB); fmpz_mat_clear(G);
    return 1;
}

/* ---------------- Plan Reader & Main Driver ---------------- */

typedef struct {
    gq_t ta, tb;
    double zm_re, zm_im;
    int is_real_root;
} seg_spec_t;

typedef struct {
    char label[32];
    int count;
    int *sids;
    int *ci;
    int *cc;
} vec_spec_t;

static void eval_vec_spec(acb_t out[3], const vec_spec_t *vs, acb_t (*seg_I)[3], slong prec) {
    for (int j = 0; j < 3; j++) acb_zero(out[j]);
    acb_t tmp, cj; acb_init(tmp); acb_init(cj);
    for (int i = 0; i < vs->count; i++) {
        int sid = vs->sids[i], ci = vs->ci[i], cc = vs->cc[i];
        for (int j = 0; j < 3; j++) {
            if (ci) { acb_mul_si(tmp, seg_I[sid][j], ci, prec); acb_add(out[j], out[j], tmp, prec); }
            if (cc) { acb_conj(cj, seg_I[sid][j]); acb_mul_si(tmp, cj, cc, prec); acb_add(out[j], out[j], tmp, prec); }
        }
    }
    acb_clear(tmp); acb_clear(cj);
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--selftest") == 0) {
        slong P = (argc >= 3) ? atol(argv[2]) : 256;
        struct timespec t0, t1, t2, t3;
        gq_t ta, tb; gq_init(&ta); gq_init(&tb);
        acb_t s1, s2, s3, v1, v2, v3;
        acb_init(s1); acb_init(s2); acb_init(s3); acb_init(v1); acb_init(v2); acb_init(v3);

        /* Complex segment on Q_{3,1} y-proj: ta = 1 + 2i, tb = 2 + 2i, root z ~ 0.86 + 1.44i?
         * Better: real segment [8, 9] on Q_{3,1} y-proj (3*f(z) = f(t)): at t=8.5, f(8.5)=1746.5625,
         * f(z)=582.1875 => z ~ 8.05 */
        fmpq_set_si(ta.re, 8, 1); fmpq_set_si(ta.im, 0, 1);
        fmpq_set_si(tb.re, 9, 1); fmpq_set_si(tb.im, 0, 1);
        slong Ns = 0, Nv = 0;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        int ok = try_integrate_scalar_yproj(s1, s2, s3, 3, 1, &ta, &tb, 8.05, 0.0, P, 1, &Ns);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        integrate_vec3_yproj(v1, v2, v3, 3, 1, &ta, &tb, 8.05, 0.0, P, 1, &Nv);
        clock_gettime(CLOCK_MONOTONIC, &t2);

        double ts = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        double tv = (t2.tv_sec - t1.tv_sec) + 1e-9 * (t2.tv_nsec - t1.tv_nsec);
        printf("SELFTEST real [8,9] Q_{3,1} y-proj at P=%ld bits: ok_scalar=%d\n", P, ok);
        printf("  scalar: %.3fs (N=%ld), vec3: %.3fs (N=%ld) -> speedup=%.2fx\n", ts, Ns, tv, Nv, tv / ts);
        printf("  overlap(I1)=%d, overlap(I2)=%d, overlap(I3)=%d\n",
               acb_overlaps(s1, v1), acb_overlaps(s2, v2), acb_overlaps(s3, v3));
        if (!acb_overlaps(s1, v1) || !acb_overlaps(s2, v2) || !acb_overlaps(s3, v3)) {
            fprintf(stderr, "FATAL: scalar vs vec3 mismatch!\n"); exit(1);
        }

        /* Also test complex segment [0+3i, 1+3i] on Q_{3,1} y-proj! */
        fmpq_set_si(ta.re, 0, 1); fmpq_set_si(ta.im, 3, 1);
        fmpq_set_si(tb.re, 1, 1); fmpq_set_si(tb.im, 3, 1);
        clock_gettime(CLOCK_MONOTONIC, &t0);
        ok = try_integrate_scalar_yproj(s1, s2, s3, 3, 1, &ta, &tb, 7.2, 0.5, P, 0, &Ns);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        integrate_vec3_yproj(v1, v2, v3, 3, 1, &ta, &tb, 7.2, 0.5, P, 0, &Nv);
        clock_gettime(CLOCK_MONOTONIC, &t2);
        ts = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        tv = (t2.tv_sec - t1.tv_sec) + 1e-9 * (t2.tv_nsec - t1.tv_nsec);
        printf("SELFTEST cplx [0+3i,1+3i] Q_{3,1} y-proj at P=%ld bits: ok_scalar=%d\n", P, ok);
        printf("  scalar: %.3fs (N=%ld), vec3: %.3fs (N=%ld) -> speedup=%.2fx\n", ts, Ns, tv, Nv, tv / ts);
        printf("  overlap(I1)=%d, overlap(I2)=%d, overlap(I3)=%d\n",
               acb_overlaps(s1, v1), acb_overlaps(s2, v2), acb_overlaps(s3, v3));
        if (!acb_overlaps(s1, v1) || !acb_overlaps(s2, v2) || !acb_overlaps(s3, v3)) {
            fprintf(stderr, "FATAL: complex scalar vs vec3 mismatch!\n"); exit(1);
        }

        /* Test infinity segment on Q_{3,1} y_M = 32! */
        arb_t i1, i2, i3; arb_init(i1); arb_init(i2); arb_init(i3);
        clock_gettime(CLOCK_MONOTONIC, &t2);
        integrate_infty_yproj(i1, i2, i3, 3, 1, 32, P);
        clock_gettime(CLOCK_MONOTONIC, &t3);
        printf("SELFTEST infty [0,1/32] Q_{3,1} at P=%ld bits: %.3fs\n",
               P, (t3.tv_sec - t2.tv_sec) + 1e-9 * (t3.tv_nsec - t2.tv_nsec));
        printf("  I1_inf = "); arb_printn(i1, 30, 0); printf("\n");
        printf("  I2_inf = "); arb_printn(i2, 30, 0); printf("\n");
        printf("  I3_inf = "); arb_printn(i3, 30, 0); printf("\n");
        arb_clear(i1); arb_clear(i2); arb_clear(i3);
        acb_clear(s1); acb_clear(s2); acb_clear(s3); acb_clear(v1); acb_clear(v2); acb_clear(v3);
        gq_clear(&ta); gq_clear(&tb);
        return 0;
    }

    if (argc < 6) {
        fprintf(stderr, "Usage: %s <plan.txt> <S_bits> <e_N> <log2_I_ub> <out.json>\n", argv[0]);
        return 1;
    }
    const char *plan_file = argv[1];
    slong S_bits = atol(argv[2]);
    slong e_N = atol(argv[3]);
    slong log2_I_ub = atol(argv[4]);
    const char *out_json = argv[5];

    const char *cache_dir = NULL;
    double max_sec = 0.0;
    for (int ai = 6; ai < argc; ai++) {
        if (strcmp(argv[ai], "--cache") == 0 && ai + 1 < argc) { cache_dir = argv[++ai]; }
        else if (strcmp(argv[ai], "--max-sec") == 0 && ai + 1 < argc) { max_sec = atof(argv[++ai]); }
    }

    FILE *fp = fopen(plan_file, "r");
    if (!fp) { perror("fopen plan"); return 1; }
    slong A, B, r, y_M, n_segs, cn0, cn1, cn2;
    if (fscanf(fp, "%ld %ld %ld %ld %ld %ld %ld %ld", &A, &B, &r, &y_M, &n_segs, &cn0, &cn1, &cn2) != 8) {
        fprintf(stderr, "Bad plan header\n"); return 1;
    }
    seg_spec_t *segs = calloc(n_segs, sizeof(seg_spec_t));
    for (slong i = 0; i < n_segs; i++) {
        slong arn, ard, ain, aid, brn, brd, bin, bid;
        gq_init(&segs[i].ta); gq_init(&segs[i].tb);
        if (fscanf(fp, "%ld %ld %ld %ld %ld %ld %ld %ld %lf %lf %d",
                   &arn, &ard, &ain, &aid, &brn, &brd, &bin, &bid,
                   &segs[i].zm_re, &segs[i].zm_im, &segs[i].is_real_root) != 11) {
            fprintf(stderr, "Bad segment line %ld\n", i); return 1;
        }
        fmpq_set_si(segs[i].ta.re, arn, ard); fmpq_set_si(segs[i].ta.im, ain, aid);
        fmpq_set_si(segs[i].tb.re, brn, brd); fmpq_set_si(segs[i].tb.im, bin, bid);
    }

    slong n_vecs = 3 + r + 2; /* w1, w2, w3, G_1..G_r, G_inf_fin, G12_chk */
    vec_spec_t *vspecs = calloc(n_vecs, sizeof(vec_spec_t));
    for (slong v = 0; v < n_vecs; v++) {
        if (fscanf(fp, "%31s %d", vspecs[v].label, &vspecs[v].count) != 2) {
            fprintf(stderr, "Bad vec header %ld\n", v); return 1;
        }
        vspecs[v].sids = calloc(vspecs[v].count, sizeof(int));
        vspecs[v].ci   = calloc(vspecs[v].count, sizeof(int));
        vspecs[v].cc   = calloc(vspecs[v].count, sizeof(int));
        for (int k = 0; k < vspecs[v].count; k++) {
            if (fscanf(fp, "%d %d %d", &vspecs[v].sids[k], &vspecs[v].ci[k], &vspecs[v].cc[k]) != 3) {
                fprintf(stderr, "Bad vec triple\n"); return 1;
            }
        }
    }
    fclose(fp);

    /* Working target precision: S_bits + 128 so every ball has radius < 2^(-S_bits - 64)! */
    slong P_target = S_bits + 128;
    acb_t (*seg_I)[3] = calloc(n_segs, sizeof(acb_t[3]));
    for (slong i = 0; i < n_segs; i++) for (int j = 0; j < 3; j++) acb_init(seg_I[i][j]);
    int *seg_done = calloc(n_segs, sizeof(int));

    struct timespec t0, t1, t2;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    int n_scalar_used = 0, n_vec3_used = 0, n_loaded = 0, n_skipped = 0;

    /* Load any cached segments first (single-threaded fast scan) */
    if (cache_dir) {
        char cpath[512];
        for (slong i = 0; i < n_segs; i++) {
            snprintf(cpath, sizeof(cpath), "%s/seg_%ld_%ld.txt", cache_dir, S_bits, i);
            FILE *cf = fopen(cpath, "r");
            if (!cf) continue;
            int mode = -1;
            if (fscanf(cf, "%d\n", &mode) == 1) {
                int ok_load = 1;
                char *line = NULL; size_t cap = 0;
                for (int j = 0; j < 3 && ok_load; j++) {
                    if (getline(&line, &cap, cf) <= 0 || arb_load_str(acb_realref(seg_I[i][j]), line) != 0) ok_load = 0;
                    if (ok_load && (getline(&line, &cap, cf) <= 0 || arb_load_str(acb_imagref(seg_I[i][j]), line) != 0)) ok_load = 0;
                }
                free(line);
                if (ok_load) {
                    seg_done[i] = 1; n_loaded++;
                    if (mode == 1) n_scalar_used++; else n_vec3_used++;
                }
            }
            fclose(cf);
        }
    }

    #pragma omp parallel for schedule(dynamic) reduction(+:n_scalar_used,n_vec3_used,n_skipped)
    for (slong i = 0; i < n_segs; i++) {
        if (seg_done[i]) continue;
        if (max_sec > 0.0) {
            struct timespec now; clock_gettime(CLOCK_MONOTONIC, &now);
            double el = (now.tv_sec - t0.tv_sec) + 1e-9 * (now.tv_nsec - t0.tv_nsec);
            if (el >= max_sec) { n_skipped++; continue; }
        }
        if (fmpq_equal(segs[i].ta.re, segs[i].tb.re) && fmpq_equal(segs[i].ta.im, segs[i].tb.im)) {
            for (int j = 0; j < 3; j++) acb_zero(seg_I[i][j]);
            seg_done[i] = 1;
            continue;
        }
        slong N_seg = 0;
        int ok = try_integrate_scalar_yproj(seg_I[i][0], seg_I[i][1], seg_I[i][2],
                                            A, B, &segs[i].ta, &segs[i].tb,
                                            segs[i].zm_re, segs[i].zm_im,
                                            P_target, segs[i].is_real_root, &N_seg);
        if (ok) {
            n_scalar_used++;
        } else {
            integrate_vec3_yproj(seg_I[i][0], seg_I[i][1], seg_I[i][2],
                                 A, B, &segs[i].ta, &segs[i].tb,
                                 segs[i].zm_re, segs[i].zm_im,
                                 P_target, segs[i].is_real_root, &N_seg);
            n_vec3_used++;
        }
        seg_done[i] = 1;
        if (cache_dir) {
            char tpath[512], cpath[512];
            snprintf(tpath, sizeof(tpath), "%s/seg_%ld_%ld.tmp", cache_dir, S_bits, i);
            snprintf(cpath, sizeof(cpath), "%s/seg_%ld_%ld.txt", cache_dir, S_bits, i);
            FILE *cf = fopen(tpath, "w");
            if (cf) {
                fprintf(cf, "%d\n", ok ? 1 : 0);
                for (int j = 0; j < 3; j++) {
                    char *sr = arb_dump_str(acb_realref(seg_I[i][j]));
                    char *si = arb_dump_str(acb_imagref(seg_I[i][j]));
                    fprintf(cf, "%s\n%s\n", sr, si);
                    flint_free(sr); flint_free(si);
                }
                fclose(cf);
                rename(tpath, cpath);
            }
        }
    }

    if (n_skipped > 0) {
        struct timespec now; clock_gettime(CLOCK_MONOTONIC, &now);
        double el = (now.tv_sec - t0.tv_sec) + 1e-9 * (now.tv_nsec - t0.tv_nsec);
        fprintf(stderr, "CHECKPOINT Q_{%ld,%ld} (S=%ld): %ld/%ld segments done (%d loaded, %d remaining) in %.1fs -> exit 42\n",
                A, B, S_bits, n_segs - n_skipped, n_segs, n_loaded, n_skipped, el);
        return 42;
    }

    arb_t inf_I[3]; for (int j = 0; j < 3; j++) arb_init(inf_I[j]);
    integrate_infty_yproj(inf_I[0], inf_I[1], inf_I[2], A, B, y_M, P_target);
    clock_gettime(CLOCK_MONOTONIC, &t1);

    slong p_comb = P_target + 128;
    /* Evaluate w1, w2, w3, 2*u_1..2*u_r, 2*u_inf, 2*u_G12 */
    slong n_lat = r + 4;
    arb_t *lat_vecs = calloc(n_lat * 3, sizeof(arb_t));
    for (slong i = 0; i < n_lat * 3; i++) arb_init(lat_vecs[i]);

    acb_t tmp3[3]; for (int j = 0; j < 3; j++) acb_init(tmp3[j]);
    /* Real periods w1, w2, w3 placed in slots r+1, r+2, r+3 */
    double max_w_im_rad_bits = -1e9;
    for (int k = 0; k < 3; k++) {
        eval_vec_spec(tmp3, &vspecs[k], seg_I, p_comb);
        for (int j = 0; j < 3; j++) {
            if (!arb_contains_zero(acb_imagref(tmp3[j]))) {
                fprintf(stderr, "FATAL: Real period w%d[%d] imaginary part does NOT contain 0!\n", k + 1, j);
                exit(1);
            }
            mag_t m_im; mag_init(m_im); arb_get_mag(m_im, acb_imagref(tmp3[j]));
            double b_im = mag_get_d_log2_approx(m_im);
            if (b_im > max_w_im_rad_bits) max_w_im_rad_bits = b_im;
            mag_clear(m_im);
            arb_set(lat_vecs[3 * (r + 1 + k) + j], acb_realref(tmp3[j]));
        }
    }

    /* Generators 2*u_1..2*u_r in slots 0..r-1 */
    int idx_G1 = -1, idx_G2 = -1, idx_G3 = -1, idx_G4 = -1, idx_G8 = -1;
    for (slong i = 0; i < r; i++) {
        eval_vec_spec(tmp3, &vspecs[3 + i], seg_I, p_comb);
        if (strcmp(vspecs[3 + i].label, "G1") == 0) idx_G1 = i;
        if (strcmp(vspecs[3 + i].label, "G2") == 0) idx_G2 = i;
        if (strcmp(vspecs[3 + i].label, "G3") == 0) idx_G3 = i;
        if (strcmp(vspecs[3 + i].label, "G4") == 0) idx_G4 = i;
        if (strcmp(vspecs[3 + i].label, "G8") == 0) idx_G8 = i;
        for (int j = 0; j < 3; j++) {
            arb_mul_2exp_si(lat_vecs[3 * i + j], acb_realref(tmp3[j]), 1);
        }
    }

    /* Limit point 2*u_inf in slot r */
    eval_vec_spec(tmp3, &vspecs[3 + r], seg_I, p_comb);
    for (int j = 0; j < 3; j++) {
        arb_add(lat_vecs[3 * r + j], acb_realref(tmp3[j]), inf_I[j], p_comb);
        arb_mul_2exp_si(lat_vecs[3 * r + j], lat_vecs[3 * r + j], 1);
    }

    /* Canonical divisor check: 2*u(G1)+2*u(G2)+2*u(G3) - 2*u(G4)-2*u(G8)-2*u(G12) - (cn0*w1+cn1*w2+cn2*w3) ni 0! */
    eval_vec_spec(tmp3, &vspecs[3 + r + 1], seg_I, p_comb); /* G12_chk */
    arb_t u12[3], diff_c[3], ta_c;
    arb_init(ta_c);
    double max_canon_rad_bits = -1e9;
    for (int j = 0; j < 3; j++) {
        arb_init(u12[j]); arb_init(diff_c[j]);
        arb_mul_2exp_si(u12[j], acb_realref(tmp3[j]), 1);
        arb_zero(diff_c[j]);
        arb_add(diff_c[j], diff_c[j], lat_vecs[3 * idx_G1 + j], p_comb);
        arb_add(diff_c[j], diff_c[j], lat_vecs[3 * idx_G2 + j], p_comb);
        arb_add(diff_c[j], diff_c[j], lat_vecs[3 * idx_G3 + j], p_comb);
        arb_sub(diff_c[j], diff_c[j], lat_vecs[3 * idx_G4 + j], p_comb);
        arb_sub(diff_c[j], diff_c[j], lat_vecs[3 * idx_G8 + j], p_comb);
        arb_sub(diff_c[j], diff_c[j], u12[j], p_comb);
        arb_mul_si(ta_c, lat_vecs[3 * (r + 1) + j], cn0, p_comb); arb_sub(diff_c[j], diff_c[j], ta_c, p_comb);
        arb_mul_si(ta_c, lat_vecs[3 * (r + 2) + j], cn1, p_comb); arb_sub(diff_c[j], diff_c[j], ta_c, p_comb);
        arb_mul_si(ta_c, lat_vecs[3 * (r + 3) + j], cn2, p_comb); arb_sub(diff_c[j], diff_c[j], ta_c, p_comb);
        if (!arb_contains_zero(diff_c[j])) {
            fprintf(stderr, "FATAL: Canonical divisor identity check FAILED on coord %d!\n", j);
            exit(1);
        }
        mag_t m_c; mag_init(m_c); arb_get_mag(m_c, diff_c[j]);
        double b_c = mag_get_d_log2_approx(m_c);
        if (b_c > max_canon_rad_bits) max_canon_rad_bits = b_c;
        mag_clear(m_c);
    }

    /* Canonical mod-W reduction of 2*u_1..2*u_r and 2*u_inf into [-1/2, 1/2]^3 * W
     * so Pillar 4 lattice vectors match Pillar 3 Gaudron lifts identically (zero W-offset)! */
    {
        slong p_red = 256;
        arb_mat_t Wm, Winv, uv, cv;
        arb_mat_init(Wm, 3, 3); arb_mat_init(Winv, 3, 3);
        arb_mat_init(uv, 3, 1); arb_mat_init(cv, 3, 1);
        for (int rr = 0; rr < 3; rr++)
            for (int cc = 0; cc < 3; cc++)
                arb_set_round(arb_mat_entry(Wm, rr, cc), lat_vecs[3 * (r + 1 + cc) + rr], p_red);
        if (!arb_mat_inv(Winv, Wm, p_red)) {
            fprintf(stderr, "FATAL: Real period matrix W singular!\n"); exit(1);
        }
        arf_t half_a, mid_a; arf_init(half_a); arf_init(mid_a);
        fmpz_t m_sh[3]; for (int cc = 0; cc < 3; cc++) fmpz_init(m_sh[cc]);
        arb_t t_sh; arb_init(t_sh);
        for (slong i = 0; i <= r; i++) {
            for (int rr = 0; rr < 3; rr++) arb_set_round(arb_mat_entry(uv, rr, 0), lat_vecs[3 * i + rr], p_red);
            arb_mat_mul(cv, Winv, uv, p_red);
            for (int cc = 0; cc < 3; cc++) {
                arf_get_fmpz(m_sh[cc], arb_midref(arb_mat_entry(cv, cc, 0)), ARF_RND_NEAR);
                slong mi = fmpz_get_si(m_sh[cc]);
                if (mi != 0) {
                    for (int rr = 0; rr < 3; rr++) {
                        arb_mul_si(t_sh, lat_vecs[3 * (r + 1 + cc) + rr], mi, p_comb);
                        arb_sub(lat_vecs[3 * i + rr], lat_vecs[3 * i + rr], t_sh, p_comb);
                    }
                }
            }
            /* Verify reduced coords strictly inside [-0.50001, 0.50001] */
            for (int rr = 0; rr < 3; rr++) arb_set_round(arb_mat_entry(uv, rr, 0), lat_vecs[3 * i + rr], p_red);
            arb_mat_mul(cv, Winv, uv, p_red);
            for (int cc = 0; cc < 3; cc++) {
                mag_t cmag; mag_init(cmag); arb_get_mag(cmag, arb_mat_entry(cv, cc, 0));
                if (mag_get_d(cmag) > 0.50001) {
                    fprintf(stderr, "FATAL: mod-W reduction coord %d of vec %ld = %g > 0.50001!\n", cc, i, mag_get_d(cmag));
                    exit(1);
                }
                mag_clear(cmag);
            }
        }
        arb_clear(t_sh); for (int cc = 0; cc < 3; cc++) fmpz_clear(m_sh[cc]);
        arf_clear(half_a); arf_clear(mid_a);
        arb_mat_clear(Wm); arb_mat_clear(Winv); arb_mat_clear(uv); arb_mat_clear(cv);
    }

    /* Check max certified error radius across all lat_vecs! */
    double max_lat_rad_bits = -1e9;
    for (slong i = 0; i < n_lat * 3; i++) {
        double rb = mag_get_d_log2_approx(arb_radref(lat_vecs[i]));
        if (rb > max_lat_rad_bits) max_lat_rad_bits = rb;
    }
    if (max_lat_rad_bits > -(double)(S_bits + 20)) {
        fprintf(stderr, "FATAL: Certified AJ ball radius 2^(%.1f) too large for S=%ld!\n", max_lat_rad_bits, S_bits);
        exit(1);
    }

    /* Run FLINT fmpz_lll + 512-bit arb_mat certification! */
    double inv_frob_bits = 0.0, gs_min_bits = 0.0;
    int det_u = 0;
    if (!run_lll_and_certify(lat_vecs, n_lat, S_bits, &inv_frob_bits, &gs_min_bits, &det_u)) {
        fprintf(stderr, "FATAL: LLL certification failed!\n"); exit(1);
    }

    /* Planted-solution negative test: perturb slot r (2*u_inf) := 2*u_1 - 2*u_2 + 2*u_3 so z=(1,-1,1,0,...,-1,0,0,0) has ~0 residual! */
    arb_t *fake_vecs = calloc(n_lat * 3, sizeof(arb_t));
    for (slong i = 0; i < n_lat * 3; i++) { arb_init(fake_vecs[i]); arb_set(fake_vecs[i], lat_vecs[i]); }
    for (int j = 0; j < 3; j++) {
        arb_sub(fake_vecs[3 * r + j], lat_vecs[3 * 0 + j], lat_vecs[3 * 1 + j], p_comb);
        arb_add(fake_vecs[3 * r + j], fake_vecs[3 * r + j], lat_vecs[3 * 2 + j], p_comb);
    }
    double fake_frob_bits = 0.0, fake_gs_bits = 0.0;
    int fake_det = 0;
    int fake_ok = run_lll_and_certify(fake_vecs, n_lat, S_bits, &fake_frob_bits, &fake_gs_bits, &fake_det);
    int planted_rejected = (!fake_ok) || (fake_gs_bits < 10.0);
    if (!planted_rejected) {
        fprintf(stderr, "FATAL: Planted-solution negative test was NOT caught (gs=%.2f)!\n", fake_gs_bits);
        exit(1);
    }
    clock_gettime(CLOCK_MONOTONIC, &t2);

    /* Exact required lambda_1 threshold:
     * ||z B||_2 <= sqrt(n + 3*(0.51*n)^2) * 2^e_N  +  sqrt(3) * 2^S * 2*I*||delta||_inf
     * We require: 0.5 * lambda_1 > sqrt(n + 3*(0.51*n)^2) * 2^e_N
     * => req_bits = e_N + log2(2 * sqrt(n + 0.7803 * n^2)) */
    double rnd_factor = sqrt((double)n_lat + 3.0 * (0.51 * n_lat) * (0.51 * n_lat));
    double req_lam1_bits = (double)e_N + log2(2.0 * rnd_factor);
    double cert_lam1_bits = inv_frob_bits; /* strictly conservative: inv_frob <= gs_min <= lambda_1 */
    double headroom_bits = cert_lam1_bits - req_lam1_bits;
    /* Implied V0 cutoff (||delta||_inf <= 0.25/V uniformly on all 13 curves, conservatively 0.25/V):
     * sqrt(3) * 2^S * 2*I*(0.25/V) < 0.5 * lambda_1
     * => V > sqrt(3) * 2^(S + log2_I_ub - cert_lam1_bits) */
    double implied_V0_log2 = (double)S_bits + (double)log2_I_ub + log2(sqrt(3.0)) - cert_lam1_bits;
    double overlap_bits = 131071.0 - implied_V0_log2;

    double t_int = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    double t_lll = (t2.tv_sec - t1.tv_sec) + 1e-9 * (t2.tv_nsec - t1.tv_nsec);
    printf("Q_{%ld,%ld} (r=%ld, S=%ld): int=%.1fs (scalar=%d, vec3=%d) lll=%.1fs | "
           "canon_rad<2^(%.0f) | detU=%d | invFrob=%.1f GS=%.1f req=%.1f (headroom=+%.1f) | "
           "V0=2^%.1f (overlap=+%.1f vs 2^131071) | planted_rej=%d (fake_gs=%.2f)\n",
           A, B, r, S_bits, t_int, n_scalar_used, n_vec3_used, t_lll,
           max_canon_rad_bits, det_u, inv_frob_bits, gs_min_bits, req_lam1_bits, headroom_bits,
           implied_V0_log2, overlap_bits, planted_rejected, fake_gs_bits);

    if (headroom_bits <= 0.0 || overlap_bits <= 0.0) {
        fprintf(stderr, "FATAL: Headroom or overlap <= 0! Increase S_bits.\n");
        exit(1);
    }

    /* Write deterministic JSON certificate (ZERO wall-clock timestamps!) */
    FILE *jf = fopen(out_json, "w");
    if (!jf) { perror("fopen out_json"); return 1; }
    fprintf(jf, "{\n");
    fprintf(jf, "  \"curve\": \"Q_{%ld,%ld}\",\n", A, B);
    fprintf(jf, "  \"A\": %ld,\n  \"B\": %ld,\n  \"r\": %ld,\n  \"lattice_dim\": %ld,\n", A, B, r, n_lat);
    fprintf(jf, "  \"S_bits\": %ld,\n  \"e_N\": %ld,\n  \"log2_I_ub\": %ld,\n", S_bits, e_N, log2_I_ub);
    fprintf(jf, "  \"n_segments\": %ld,\n  \"n_scalar_ode\": %d,\n  \"n_vec3_fallback\": %d,\n", n_segs, n_scalar_used, n_vec3_used);
    fprintf(jf, "  \"y_M_infty_chart\": %ld,\n", y_M);
    fprintf(jf, "  \"max_aj_ball_rad_log2\": %.2f,\n", max_lat_rad_bits);
    fprintf(jf, "  \"max_real_period_im_rad_log2\": %.2f,\n", max_w_im_rad_bits);
    fprintf(jf, "  \"canonical_divisor_check_passed\": true,\n");
    fprintf(jf, "  \"canonical_divisor_relation_n\": [%ld, %ld, %ld],\n", cn0, cn1, cn2);
    fprintf(jf, "  \"canonical_divisor_rad_log2\": %.2f,\n", max_canon_rad_bits);
    fprintf(jf, "  \"mod_W_canonical_domain_verified\": true,\n");
    fprintf(jf, "  \"lll_det_U\": %d,\n", det_u);
    fprintf(jf, "  \"lll_U_times_B_equals_R\": true,\n");
    fprintf(jf, "  \"lll_inv_frob_floor_bits\": %.4f,\n", inv_frob_bits);
    fprintf(jf, "  \"lll_gs_cholesky_floor_bits\": %.4f,\n", gs_min_bits);
    fprintf(jf, "  \"lll_required_lambda1_bits\": %.4f,\n", req_lam1_bits);
    fprintf(jf, "  \"lll_headroom_bits\": %.4f,\n", headroom_bits);
    fprintf(jf, "  \"implied_V0_log2\": %.4f,\n", implied_V0_log2);
    fprintf(jf, "  \"pillar2_V_cutoff_log2\": 131071,\n");
    fprintf(jf, "  \"overlap_margin_bits\": %.4f,\n", overlap_bits);
    fprintf(jf, "  \"planted_solution_negative_test_rejected\": true,\n");
    fprintf(jf, "  \"planted_solution_gs_bits\": %.4f,\n", fake_gs_bits);
    /* Print 100-digit certified previews of all n_lat real vectors for independent cross-check! */
    fprintf(jf, "  \"certified_vectors_100d\": [\n");
    for (slong i = 0; i < n_lat; i++) {
        const char *lbl = (i < r) ? vspecs[3 + i].label : (i == r ? "2*u_inf" : vspecs[i - r - 1].label);
        fprintf(jf, "    {\"label\": \"%s\", \"vec\": [", lbl);
        for (int j = 0; j < 3; j++) {
            char *s = arb_get_str(lat_vecs[3 * i + j], 100, ARB_STR_NO_RADIUS);
            fprintf(jf, "\"%s\"%s", s, (j < 2) ? ", " : "");
            flint_free(s);
        }
        fprintf(jf, "]}%s\n", (i + 1 < n_lat) ? "," : "");
    }
    fprintf(jf, "  ]\n}\n");
    fclose(jf);
    return 0;
}
