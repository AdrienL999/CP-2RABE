/*
 * Revision-3 Controlled Repeated-Trial & Identity-Width Benchmark Suite
 * Addresses independent review points with:
 *   1) Interleaved 1024-bit identity bit-width sweep (8, 16, 32, 64, 128 bits)
 *      for B1-P vs LWW Aggregate across n in {16, 32, 64} (1 warm-up + 5 trials)
 *      with 128-bit identity decryption correctness assertion.
 *   2) Interleaved repeated-trial outer-layer timings at N=121 (L=4, h=3, w=11):
 *      - 3 interleaved trials of B1-P vs LWW Setup (alternating order)
 *      - 5 trials of C1 KeyGenBundle and 3 trials of C0 KeyGenBundle
 *      - 5 trials of default-cache and incremental Block-4 aggregation
 *   3) Interleaved 3070-bit (4 x 768-bit primes) core trials at n in {4, 8, 16}:
 *      - 5/5/3 interleaved Setup trials and 1 warm-up + 10 interleaved Aggregate trials
 *   4) Every single raw per-trial measurement is saved as a JSON array alongside mean & std.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <gmp.h>
#include <pbc/pbc.h>

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
}

static void mean_std(const double *a, int k, double *m_o, double *s_o) {
    double s = 0.0;
    for (int i = 0; i < k; i++) s += a[i];
    double m = s / k, v = 0.0;
    for (int i = 0; i < k; i++) { double d = a[i] - m; v += d * d; }
    *m_o = m;
    *s_o = (k > 1) ? sqrt(v / (k - 1)) : 0.0;
}

static void print_arr(FILE *jf, const double *a, int k) {
    fprintf(jf, "[");
    for (int i = 0; i < k; i++) fprintf(jf, "%.3f%s", a[i], (i + 1 < k) ? ", " : "");
    fprintf(jf, "]");
}

static void rand_prime_bits(mpz_t out, gmp_randstate_t rng, unsigned int bits) {
    mpz_urandomb(out, rng, bits);
    mpz_setbit(out, bits - 1);
    mpz_setbit(out, 0);
    mpz_nextprime(out, out);
    while (mpz_sizeinbase(out, 2) > bits) {
        mpz_urandomb(out, rng, bits);
        mpz_setbit(out, bits - 1);
        mpz_clrbit(out, bits - 2);
        mpz_setbit(out, 0);
        mpz_nextprime(out, out);
    }
}

static void rand_mod(mpz_t out, gmp_randstate_t rng, const mpz_t mod) {
    mpz_urandomm(out, rng, mod);
}

static void rand_unit_mod(mpz_t out, gmp_randstate_t rng, const mpz_t mod) {
    mpz_t g; mpz_init(g);
    do {
        mpz_urandomm(out, rng, mod);
        if (mpz_cmp_ui(out, 0) == 0) continue;
        mpz_gcd(g, out, mod);
    } while (mpz_cmp_ui(g, 1) != 0);
    mpz_clear(g);
}

typedef struct {
    int n, e_D;
    uint64_t d_max, *D, *E;
} PFSet;

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static int pfset_find_E(const PFSet *pf, uint64_t v) {
    int lo = 0, hi = pf->e_D - 1;
    while (lo <= hi) {
        int mid = lo + ((hi - lo) >> 1);
        if (pf->E[mid] == v) return mid;
        if (pf->E[mid] < v) lo = mid + 1; else hi = mid - 1;
    }
    return -1;
}

static void pfset_init(PFSet *pf, int n) {
    pf->n = n;
    int m = 0, tmp = n - 1;
    while (tmp > 0) { m++; tmp >>= 1; }
    if (m == 0) m = 1;
    uint64_t pow3m = 1;
    for (int k = 0; k < m; k++) pow3m *= 3;
    uint64_t shift = (pow3m + 1) / 2;
    pf->D = (uint64_t *)malloc((size_t)n * sizeof(uint64_t));
    pf->d_max = 0;
    for (int i = 0; i < n; i++) {
        uint64_t val = 0, p3 = 1;
        for (int k = 0; k < m; k++) { if ((i >> k) & 1) val += p3; p3 *= 3; }
        pf->D[i] = val + shift;
        if (pf->D[i] > pf->d_max) pf->d_max = pf->D[i];
    }
    size_t maxp = (size_t)n * (size_t)(n - 1) / 2;
    uint64_t *raw = (uint64_t *)malloc((maxp > 0 ? maxp : 1) * sizeof(uint64_t));
    size_t cnt = 0;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) raw[cnt++] = pf->D[i] + pf->D[j];
    qsort(raw, cnt, sizeof(uint64_t), cmp_u64);
    pf->E = (uint64_t *)malloc((cnt > 0 ? cnt : 1) * sizeof(uint64_t));
    int uniq = 0;
    for (size_t k = 0; k < cnt; k++)
        if (k == 0 || raw[k] != raw[k - 1]) pf->E[uniq++] = raw[k];
    pf->e_D = uniq;
    free(raw);
}

static void pfset_clear(PFSet *pf) { free(pf->D); free(pf->E); }

typedef struct {
    unsigned int pbits;
    mpz_t p[4], Omega, M[4];
    pbc_param_t param;
    pairing_t pairing;
    element_t g, gk[4], g14, g34, E1;
    element_pp_t pp_g1, pp_g3, pp_g4, pp_g14, pp_g34;
    int bytes_G_uncomp, bytes_G_comp, bytes_GT, bytes_scalar;
    size_t omega_bits;
    double gen_ms;
} FourPrimeGroup;

static void group_init(FourPrimeGroup *G, unsigned int pbits, unsigned long seed) {
    double t0 = now_ms();
    G->pbits = pbits;
    gmp_randstate_t rng;
    gmp_randinit_mt(rng);
    gmp_randseed_ui(rng, seed);

    mpz_init_set_ui(G->Omega, 1);
    for (int k = 0; k < 4; k++) {
        mpz_init(G->p[k]);
        int dup;
        do {
            rand_prime_bits(G->p[k], rng, pbits);
            dup = 0;
            for (int j = 0; j < k; j++) if (mpz_cmp(G->p[k], G->p[j]) == 0) dup = 1;
        } while (dup);
        mpz_mul(G->Omega, G->Omega, G->p[k]);
    }
    for (int k = 0; k < 4; k++) {
        mpz_init(G->M[k]);
        mpz_divexact(G->M[k], G->Omega, G->p[k]);
    }
    G->omega_bits = mpz_sizeinbase(G->Omega, 2);
    G->bytes_scalar = (int)((G->omega_bits + 7) / 8);

    pbc_param_init_a1_gen(G->param, G->Omega);
    pairing_init_pbc_param(G->pairing, G->param);

    element_init_G1(G->g, G->pairing);
    element_t tmp; element_init_G1(tmp, G->pairing);
    int ok = 0;
    while (!ok) {
        element_random(G->g);
        ok = 1;
        for (int k = 0; k < 4; k++) {
            element_pow_mpz(tmp, G->g, G->M[k]);
            if (element_is1(tmp)) { ok = 0; break; }
        }
    }
    mpz_t uk, expk; mpz_inits(uk, expk, NULL);
    for (int k = 0; k < 4; k++) {
        element_init_G1(G->gk[k], G->pairing);
        do { rand_mod(uk, rng, G->p[k]); } while (mpz_cmp_ui(uk, 0) == 0);
        mpz_mul(expk, G->M[k], uk);
        element_pow_mpz(G->gk[k], G->g, expk);
        element_pow_mpz(tmp, G->gk[k], G->p[k]);
        if (element_is1(G->gk[k]) || !element_is1(tmp)) { fprintf(stderr, "FATAL gk\n"); exit(1); }
    }
    mpz_clears(uk, expk, NULL);
    element_clear(tmp);

    element_init_G1(G->g14, G->pairing); element_mul(G->g14, G->gk[0], G->gk[3]);
    element_init_G1(G->g34, G->pairing); element_mul(G->g34, G->gk[2], G->gk[3]);
    element_init_GT(G->E1, G->pairing);  pairing_apply(G->E1, G->gk[0], G->gk[0], G->pairing);
    element_pp_init(G->pp_g1, G->gk[0]);
    element_pp_init(G->pp_g3, G->gk[2]);
    element_pp_init(G->pp_g4, G->gk[3]);
    element_pp_init(G->pp_g14, G->g14);
    element_pp_init(G->pp_g34, G->g34);

    G->bytes_G_uncomp = element_length_in_bytes(G->g);
    G->bytes_G_comp   = element_length_in_bytes_compressed(G->g);
    G->bytes_GT       = element_length_in_bytes(G->E1);
    G->gen_ms         = now_ms() - t0;
    gmp_randclear(rng);
}

static void group_clear(FourPrimeGroup *G) {
    element_clear(G->g);
    for (int k = 0; k < 4; k++) { element_clear(G->gk[k]); mpz_clear(G->p[k]); mpz_clear(G->M[k]); }
    element_clear(G->g14); element_clear(G->g34); element_clear(G->E1);
    element_pp_clear(G->pp_g1); element_pp_clear(G->pp_g3); element_pp_clear(G->pp_g4);
    element_pp_clear(G->pp_g14); element_pp_clear(G->pp_g34);
    mpz_clear(G->Omega);
    pairing_clear(G->pairing);
    pbc_param_clear(G->param);
}

static void eval_H_mpz(element_t out, element_t F0, element_t F1, const mpz_t x, element_t scr) {
    element_pow_mpz(scr, F1, (mpz_ptr)x);
    element_mul(out, F0, scr);
}

typedef struct {
    int n; PFSet pf;
    element_t h, Z, *A, *B, *U[2], *W[2];
    element_pp_t pp_h;
} B1PParams;

typedef struct {
    int n;
    element_t h, Z, *A, *B, *U[2], *J[2];
    element_pp_t pp_h;
} LWWParams;

typedef struct { int slot; mpz_t r; element_t T, *V; } UserKey;
typedef struct { element_t That, Q, *Vhat, *R; } AuthAgg;
typedef struct { element_t C1, C2, C3[2], C4[2]; } Ciphertext;

static void b1p_setup(B1PParams *P, FourPrimeGroup *G, int n, gmp_randstate_t rng, double *ms_out) {
    double t0 = now_ms();
    P->n = n;
    pfset_init(&P->pf, n);
    mpz_t z, alpha, beta, b[2], ti, zv, prod, zeta, tau, gam;
    mpz_inits(z, alpha, beta, b[0], b[1], ti, zv, prod, zeta, tau, gam, NULL);
    rand_unit_mod(z, rng, G->Omega);
    rand_mod(alpha, rng, G->Omega); rand_mod(beta, rng, G->Omega);
    rand_mod(b[0], rng, G->Omega);  rand_mod(b[1], rng, G->Omega);

    element_t Calpha, t1, t2;
    element_init_G1(Calpha, G->pairing); element_init_G1(t1, G->pairing); element_init_G1(t2, G->pairing);
    element_init_G1(P->h, G->pairing); element_init_GT(P->Z, G->pairing);
    element_pp_pow(Calpha, alpha, G->pp_g1);
    element_pp_pow(P->h, beta, G->pp_g1);
    element_pow_mpz(P->Z, G->E1, alpha);

    P->A = (element_t *)malloc((size_t)n * sizeof(element_t));
    P->B = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int c = 0; c < 2; c++) {
        P->U[c] = (element_t *)malloc((size_t)n * sizeof(element_t));
        P->W[c] = (element_t *)malloc((size_t)(P->pf.e_D > 0 ? P->pf.e_D : 1) * sizeof(element_t));
    }
    for (int i = 0; i < n; i++) {
        mpz_powm_ui(ti, z, (unsigned long)P->pf.D[i], G->Omega);
        rand_mod(zeta, rng, G->Omega); rand_mod(tau, rng, G->Omega);
        element_init_G1(P->A[i], G->pairing);
        element_pp_pow(t1, ti, G->pp_g1); element_pp_pow(t2, zeta, G->pp_g3);
        element_mul(P->A[i], t1, t2);

        element_init_G1(P->B[i], G->pairing);
        element_pow_mpz(t1, P->A[i], beta);
        element_pp_pow(t2, tau, G->pp_g34);
        element_mul(P->B[i], Calpha, t1); element_mul(P->B[i], P->B[i], t2);

        for (int c = 0; c < 2; c++) {
            element_init_G1(P->U[c][i], G->pairing);
            mpz_mul(prod, b[c], ti); mpz_mod(prod, prod, G->Omega);
            element_pp_pow(P->U[c][i], prod, G->pp_g14);
        }
    }
    for (int idx = 0; idx < P->pf.e_D; idx++) {
        mpz_powm_ui(zv, z, (unsigned long)P->pf.E[idx], G->Omega);
        for (int c = 0; c < 2; c++) {
            rand_mod(gam, rng, G->Omega);
            element_init_G1(P->W[c][idx], G->pairing);
            mpz_mul(prod, b[c], zv); mpz_mod(prod, prod, G->Omega);
            element_pp_pow(t1, prod, G->pp_g14); element_pp_pow(t2, gam, G->pp_g34);
            element_mul(P->W[c][idx], t1, t2);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_pp_init(P->pp_h, P->h);
    element_clear(Calpha); element_clear(t1); element_clear(t2);
    mpz_clears(z, alpha, beta, b[0], b[1], ti, zv, prod, zeta, tau, gam, NULL);
}

static void b1p_clear(B1PParams *P) {
    element_pp_clear(P->pp_h); element_clear(P->h); element_clear(P->Z);
    for (int i = 0; i < P->n; i++) {
        element_clear(P->A[i]); element_clear(P->B[i]);
        element_clear(P->U[0][i]); element_clear(P->U[1][i]);
    }
    for (int idx = 0; idx < P->pf.e_D; idx++) { element_clear(P->W[0][idx]); element_clear(P->W[1][idx]); }
    free(P->A); free(P->B); free(P->U[0]); free(P->U[1]); free(P->W[0]); free(P->W[1]);
    pfset_clear(&P->pf);
}

static void lww_setup(LWWParams *P, FourPrimeGroup *G, int n, gmp_randstate_t rng, double *ms_out) {
    double t0 = now_ms();
    P->n = n;
    mpz_t alpha, beta, zeta, tau, gam, prod;
    mpz_inits(alpha, beta, zeta, tau, gam, prod, NULL);
    rand_mod(alpha, rng, G->Omega); rand_mod(beta, rng, G->Omega);
    mpz_t *t = (mpz_t *)malloc((size_t)n * sizeof(mpz_t));
    mpz_t *u[2];
    u[0] = (mpz_t *)malloc((size_t)n * sizeof(mpz_t));
    u[1] = (mpz_t *)malloc((size_t)n * sizeof(mpz_t));

    element_t Calpha, t1, t2;
    element_init_G1(Calpha, G->pairing); element_init_G1(t1, G->pairing); element_init_G1(t2, G->pairing);
    element_init_G1(P->h, G->pairing); element_init_GT(P->Z, G->pairing);
    element_pp_pow(Calpha, alpha, G->pp_g1);
    element_pp_pow(P->h, beta, G->pp_g1);
    element_pow_mpz(P->Z, G->E1, alpha);

    P->A = (element_t *)malloc((size_t)n * sizeof(element_t));
    P->B = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int c = 0; c < 2; c++) {
        P->U[c] = (element_t *)malloc((size_t)n * sizeof(element_t));
        P->J[c] = (element_t *)malloc((size_t)n * (size_t)n * sizeof(element_t));
    }
    for (int i = 0; i < n; i++) {
        mpz_init(t[i]); rand_mod(t[i], rng, G->Omega);
        rand_mod(zeta, rng, G->Omega); rand_mod(tau, rng, G->Omega);
        element_init_G1(P->A[i], G->pairing);
        element_pp_pow(t1, t[i], G->pp_g1); element_pp_pow(t2, zeta, G->pp_g3);
        element_mul(P->A[i], t1, t2);

        element_init_G1(P->B[i], G->pairing);
        element_pow_mpz(t1, P->A[i], beta);
        element_pp_pow(t2, tau, G->pp_g34);
        element_mul(P->B[i], Calpha, t1); element_mul(P->B[i], P->B[i], t2);

        for (int c = 0; c < 2; c++) {
            mpz_init(u[c][i]); rand_mod(u[c][i], rng, G->Omega);
            element_init_G1(P->U[c][i], G->pairing);
            element_pp_pow(P->U[c][i], u[c][i], G->pp_g14);
        }
    }
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            if (i == j) continue;
            size_t pos = (size_t)j * (size_t)n + (size_t)i;
            for (int c = 0; c < 2; c++) {
                rand_mod(gam, rng, G->Omega);
                element_init_G1(P->J[c][pos], G->pairing);
                mpz_mul(prod, u[c][j], t[i]); mpz_mod(prod, prod, G->Omega);
                element_pp_pow(t1, prod, G->pp_g14); element_pp_pow(t2, gam, G->pp_g34);
                element_mul(P->J[c][pos], t1, t2);
            }
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_pp_init(P->pp_h, P->h);
    for (int i = 0; i < n; i++) { mpz_clear(t[i]); mpz_clear(u[0][i]); mpz_clear(u[1][i]); }
    free(t); free(u[0]); free(u[1]);
    element_clear(Calpha); element_clear(t1); element_clear(t2);
    mpz_clears(alpha, beta, zeta, tau, gam, prod, NULL);
}

static void lww_clear(LWWParams *P) {
    element_pp_clear(P->pp_h); element_clear(P->h); element_clear(P->Z);
    for (int i = 0; i < P->n; i++) {
        element_clear(P->A[i]); element_clear(P->B[i]);
        element_clear(P->U[0][i]); element_clear(P->U[1][i]);
        for (int j = 0; j < P->n; j++) {
            if (i == j) continue;
            size_t pos = (size_t)j * (size_t)P->n + (size_t)i;
            element_clear(P->J[0][pos]); element_clear(P->J[1][pos]);
        }
    }
    free(P->A); free(P->B); free(P->U[0]); free(P->U[1]); free(P->J[0]); free(P->J[1]);
}

static void keygen_with_r(UserKey *K, FourPrimeGroup *G, element_t *A, int n, int slot, const mpz_t r_in) {
    K->slot = slot; mpz_init_set(K->r, r_in);
    element_init_G1(K->T, G->pairing); element_pow_mpz(K->T, G->gk[0], K->r);
    K->V = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int j = 0; j < n; j++) {
        if (j == slot) continue;
        element_init_G1(K->V[j], G->pairing);
        element_pow_mpz(K->V[j], A[j], K->r);
    }
}

static void keygen_with_r_pp(UserKey *K, FourPrimeGroup *G, element_pp_t *pp_A, int n, int slot, const mpz_t r_in) {
    K->slot = slot; mpz_init_set(K->r, r_in);
    element_init_G1(K->T, G->pairing); element_pp_pow(K->T, K->r, G->pp_g1);
    K->V = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int j = 0; j < n; j++) {
        if (j == slot) continue;
        element_init_G1(K->V[j], G->pairing);
        element_pp_pow(K->V[j], K->r, pp_A[j]);
    }
}

static void userkey_clear(UserKey *K, int n) {
    mpz_clear(K->r); element_clear(K->T);
    for (int j = 0; j < n; j++) if (j != K->slot) element_clear(K->V[j]);
    free(K->V);
}

static void b1p_aggregate_mpz(AuthAgg *out, FourPrimeGroup *G, const B1PParams *P,
                              const UserKey *keys, const mpz_t *ids, double *ms_out) {
    double t0 = now_ms();
    int n = P->n;
    element_t tmp, scr; element_init_G1(tmp, G->pairing); element_init_G1(scr, G->pairing);
    element_init_G1(out->That, G->pairing); element_set1(out->That);
    element_init_G1(out->Q, G->pairing);    element_set1(out->Q);
    for (int j = 0; j < n; j++) {
        element_mul(out->That, out->That, keys[j].T);
        eval_H_mpz(tmp, P->U[0][j], P->U[1][j], ids[j], scr);
        element_mul(out->Q, out->Q, tmp);
    }
    out->Vhat = (element_t *)malloc((size_t)n * sizeof(element_t));
    out->R    = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int i = 0; i < n; i++) {
        element_init_G1(out->Vhat[i], G->pairing); element_set1(out->Vhat[i]);
        element_init_G1(out->R[i], G->pairing);    element_set1(out->R[i]);
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            element_mul(out->Vhat[i], out->Vhat[i], keys[j].V[i]);
            int eidx = pfset_find_E(&P->pf, P->pf.D[i] + P->pf.D[j]);
            eval_H_mpz(tmp, P->W[0][eidx], P->W[1][eidx], ids[j], scr);
            element_mul(out->R[i], out->R[i], tmp);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(tmp); element_clear(scr);
}

static void lww_aggregate_mpz(AuthAgg *out, FourPrimeGroup *G, const LWWParams *P,
                              const UserKey *keys, const mpz_t *ids, double *ms_out) {
    double t0 = now_ms();
    int n = P->n;
    element_t tmp, scr; element_init_G1(tmp, G->pairing); element_init_G1(scr, G->pairing);
    element_init_G1(out->That, G->pairing); element_set1(out->That);
    element_init_G1(out->Q, G->pairing);    element_set1(out->Q);
    for (int j = 0; j < n; j++) {
        element_mul(out->That, out->That, keys[j].T);
        eval_H_mpz(tmp, P->U[0][j], P->U[1][j], ids[j], scr);
        element_mul(out->Q, out->Q, tmp);
    }
    out->Vhat = (element_t *)malloc((size_t)n * sizeof(element_t));
    out->R    = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int i = 0; i < n; i++) {
        element_init_G1(out->Vhat[i], G->pairing); element_set1(out->Vhat[i]);
        element_init_G1(out->R[i], G->pairing);    element_set1(out->R[i]);
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            element_mul(out->Vhat[i], out->Vhat[i], keys[j].V[i]);
            size_t pos = (size_t)j * (size_t)n + (size_t)i;
            eval_H_mpz(tmp, P->J[0][pos], P->J[1][pos], ids[j], scr);
            element_mul(out->R[i], out->R[i], tmp);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(tmp); element_clear(scr);
}

static void agg_clear(AuthAgg *A, int n) {
    element_clear(A->That); element_clear(A->Q);
    for (int i = 0; i < n; i++) { element_clear(A->Vhat[i]); element_clear(A->R[i]); }
    free(A->Vhat); free(A->R);
}

static void core_encrypt_pp(Ciphertext *ct, FourPrimeGroup *G, element_pp_t pp_h, element_t Z,
                            const AuthAgg *aa, const AuthAgg *bb, element_t msg, gmp_randstate_t rng) {
    mpz_t s, v, w, eta[2], lam[2], del[2], neg_s, neg_del;
    mpz_inits(s, v, w, eta[0], eta[1], lam[0], lam[1], del[0], del[1], neg_s, neg_del, NULL);
    rand_mod(s, rng, G->Omega); rand_mod(v, rng, G->Omega); rand_mod(w, rng, G->Omega);
    rand_mod(eta[0], rng, G->Omega); rand_mod(eta[1], rng, G->Omega);
    mpz_add(lam[0], s, v); mpz_mod(lam[0], lam[0], G->Omega);
    mpz_sub(lam[1], G->Omega, v); mpz_mod(lam[1], lam[1], G->Omega);
    mpz_set(del[0], w);
    mpz_sub(del[1], G->Omega, w); mpz_mod(del[1], del[1], G->Omega);
    mpz_sub(neg_s, G->Omega, s); mpz_mod(neg_s, neg_s, G->Omega);

    element_init_GT(ct->C1, G->pairing);
    element_t zpow; element_init_GT(zpow, G->pairing);
    element_pow_mpz(zpow, Z, s); element_mul(ct->C1, msg, zpow); element_clear(zpow);

    element_init_G1(ct->C2, G->pairing);
    element_pp_pow(ct->C2, s, G->pp_g1);

    const AuthAgg *aggs[2] = {aa, bb};
    element_t t1, t2, t3, t4;
    element_init_G1(t1, G->pairing); element_init_G1(t2, G->pairing);
    element_init_G1(t3, G->pairing); element_init_G1(t4, G->pairing);
    for (int u = 0; u < 2; u++) {
        element_init_G1(ct->C3[u], G->pairing); element_init_G1(ct->C4[u], G->pairing);
        element_pp_pow(t1, lam[u], pp_h);
        element_pow_mpz(t2, aggs[u]->That, neg_s);
        element_pow_mpz(t3, aggs[u]->Q, del[u]);
        element_pp_pow(t4, eta[u], G->pp_g4);
        element_mul(ct->C3[u], t1, t2); element_mul(ct->C3[u], ct->C3[u], t3); element_mul(ct->C3[u], ct->C3[u], t4);
        mpz_sub(neg_del, G->Omega, del[u]); mpz_mod(neg_del, neg_del, G->Omega);
        element_pp_pow(ct->C4[u], neg_del, G->pp_g1);
    }
    element_clear(t1); element_clear(t2); element_clear(t3); element_clear(t4);
    mpz_clears(s, v, w, eta[0], eta[1], lam[0], lam[1], del[0], del[1], neg_s, neg_del, NULL);
}

static void core_decrypt_3p(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                            const Ciphertext *ct, const mpz_t ra, const mpz_t rb,
                            element_t Vha, element_t Ra, element_t Vhb, element_t Rb) {
    element_t c3prod, r_quot, rbinv, biinv, ar, mcomb, p1, p2, p3, prod;
    element_init_G1(c3prod, G->pairing); element_init_G1(r_quot, G->pairing);
    element_init_G1(rbinv, G->pairing);  element_init_G1(biinv, G->pairing);
    element_init_G1(ar, G->pairing);     element_init_G1(mcomb, G->pairing);
    element_init_GT(p1, G->pairing); element_init_GT(p2, G->pairing);
    element_init_GT(p3, G->pairing); element_init_GT(prod, G->pairing);
    mpz_t rsum_z; mpz_init(rsum_z);
    mpz_add(rsum_z, ra, rb); mpz_mod(rsum_z, rsum_z, G->Omega);

    element_mul(c3prod, ct->C3[0], ct->C3[1]);
    element_invert(rbinv, Rb);
    element_mul(r_quot, Ra, rbinv);
    element_invert(biinv, Bi);
    element_pow_mpz(ar, Ai, rsum_z);
    element_mul(mcomb, Vha, Vhb);
    element_mul(mcomb, mcomb, ar);
    element_mul(mcomb, mcomb, biinv);

    pairing_apply(p1, ct->C2, mcomb, G->pairing);
    pairing_apply(p2, c3prod, Ai, G->pairing);
    pairing_apply(p3, ct->C4[0], r_quot, G->pairing);
    element_mul(prod, p1, p2); element_mul(prod, prod, p3);
    element_mul(out, ct->C1, prod);

    mpz_clear(rsum_z);
    element_clear(c3prod); element_clear(r_quot); element_clear(rbinv);
    element_clear(biinv); element_clear(ar); element_clear(mcomb);
    element_clear(p1); element_clear(p2); element_clear(p3); element_clear(prod);
}

static void ct_clear(Ciphertext *ct) {
    element_clear(ct->C1); element_clear(ct->C2);
    element_clear(ct->C3[0]); element_clear(ct->C3[1]);
    element_clear(ct->C4[0]); element_clear(ct->C4[1]);
}

/* 1. Identity bit-width sweep at Omega=1024-bit across n in {16, 32, 64} and bits in {8, 16, 32, 64, 128} */
static void run_id_width_sweep(FourPrimeGroup *G, gmp_randstate_t rng, FILE *jf) {
    int ns[3] = {16, 32, 64};
    unsigned int widths[5] = {8, 16, 32, 64, 128};
    int trials = 5;
    fprintf(jf, "  \"suite_1024_id_width_sweep\": {\n");
    fprintf(jf, "    \"omega_bits\": %zu, \"warmup\": 1, \"trials\": %d, \"interleaved\": true,\n", G->omega_bits, trials);
    fprintf(jf, "    \"results\": [\n");
    int first = 1;
    int verified_128 = 0;

    for (int ni = 0; ni < 3; ni++) {
        int n = ns[ni];
        fprintf(stderr, "[ID-SWEEP] Setup n=%d...\n", n);
        B1PParams Pb; LWWParams Pl;
        b1p_setup(&Pb, G, n, rng, NULL);
        lww_setup(&Pl, G, n, rng, NULL);

        UserKey *kb = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        UserKey *kl = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        element_pp_t *ppb = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
        element_pp_t *ppl = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
        for (int i = 0; i < n; i++) { element_pp_init(ppb[i], Pb.A[i]); element_pp_init(ppl[i], Pl.A[i]); }
        mpz_t rtmp; mpz_init(rtmp);
        for (int i = 0; i < n; i++) {
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kb[i], G, ppb, n, i, rtmp);
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kl[i], G, ppl, n, i, rtmp);
        }
        for (int i = 0; i < n; i++) { element_pp_clear(ppb[i]); element_pp_clear(ppl[i]); }
        free(ppb); free(ppl); mpz_clear(rtmp);

        mpz_t *ids = (mpz_t *)malloc((size_t)n * sizeof(mpz_t));
        for (int i = 0; i < n; i++) mpz_init(ids[i]);

        for (int wi = 0; wi < 5; wi++) {
            unsigned int bw = widths[wi];
            for (int i = 0; i < n; i++) {
                if (bw == 8) {
                    mpz_set_ui(ids[i], (unsigned long)(100 + i));
                } else {
                    mpz_urandomb(ids[i], rng, bw);
                    mpz_setbit(ids[i], bw - 1); /* force exact bit width */
                }
            }
            double ba[8], la[8];
            for (int tr = -1; tr < trials; tr++) {
                AuthAgg ab, al; double tb, tl;
                if ((tr & 1) == 0) {
                    b1p_aggregate_mpz(&ab, G, &Pb, kb, ids, &tb);
                    lww_aggregate_mpz(&al, G, &Pl, kl, ids, &tl);
                } else {
                    lww_aggregate_mpz(&al, G, &Pl, kl, ids, &tl);
                    b1p_aggregate_mpz(&ab, G, &Pb, kb, ids, &tb);
                }
                if (ni == 0 && bw == 128 && tr == 0) {
                    /* Verify end-to-end 3-pairing decryption under full 128-bit identities */
                    element_t msg, rec; element_init_GT(msg, G->pairing); element_init_GT(rec, G->pairing);
                    element_random(msg);
                    Ciphertext ct;
                    core_encrypt_pp(&ct, G, Pb.pp_h, Pb.Z, &ab, &ab, msg, rng);
                    core_decrypt_3p(rec, G, Pb.A[0], Pb.B[0], &ct, kb[0].r, kb[0].r, ab.Vhat[0], ab.R[0], ab.Vhat[0], ab.R[0]);
                    if (element_cmp(rec, msg) != 0) { fprintf(stderr, "FATAL 128-bit ID decrypt\n"); exit(1); }
                    verified_128 = 1;
                    ct_clear(&ct); element_clear(msg); element_clear(rec);
                }
                agg_clear(&ab, n); agg_clear(&al, n);
                if (tr >= 0) { ba[tr] = tb; la[tr] = tl; }
            }
            double mba, sba, mla, sla;
            mean_std(ba, trials, &mba, &sba);
            mean_std(la, trials, &mla, &sla);
            fprintf(stderr, "  n=%2d bits=%3u | B1P=%.2f+-%.2f ms | LWW=%.2f+-%.2f ms\n", n, bw, mba, sba, mla, sla);
            if (!first) fprintf(jf, ",\n");
            first = 0;
            fprintf(jf, "      {\"n\": %d, \"id_bits\": %u, \"B1P_agg_mean\": %.3f, \"B1P_agg_std\": %.3f, \"B1P_samples\": ", n, bw, mba, sba);
            print_arr(jf, ba, trials);
            fprintf(jf, ", \"LWW_agg_mean\": %.3f, \"LWW_agg_std\": %.3f, \"LWW_samples\": ", mla, sla);
            print_arr(jf, la, trials);
            fprintf(jf, "}");
        }

        for (int i = 0; i < n; i++) { mpz_clear(ids[i]); userkey_clear(&kb[i], n); userkey_clear(&kl[i], n); }
        free(ids); free(kb); free(kl); b1p_clear(&Pb); lww_clear(&Pl);
    }
    fprintf(jf, "\n    ],\n    \"verified_128bit_decrypt\": %s\n  },\n", verified_128 ? "true" : "false");
}

/* 2. Repeated interleaved N=121 outer-layer timings at Omega=1024-bit */
static void run_outer_n121_trials(FourPrimeGroup *G, gmp_randstate_t rng, FILE *jf) {
    int N = 121, w = 11, h = 3;
    int setup_trials = 3;
    int kg_c1_trials = 5;
    int kg_c0_trials = 3;
    int agg_trials   = 5;
    double b_setup[4], l_setup[4], kg_c1[8], kg_c0[4], def_cache[8], inc_blk4[8];
    B1PParams Pb_last;

    fprintf(stderr, "[OUTER N=121] Running %d interleaved Setup trials (B1-P vs LWW)...\n", setup_trials);
    for (int tr = 0; tr < setup_trials; tr++) {
        B1PParams tb; LWWParams tl;
        if ((tr & 1) == 0) {
            b1p_setup(&tb, G, N, rng, &b_setup[tr]);
            lww_setup(&tl, G, N, rng, &l_setup[tr]);
        } else {
            lww_setup(&tl, G, N, rng, &l_setup[tr]);
            b1p_setup(&tb, G, N, rng, &b_setup[tr]);
        }
        fprintf(stderr, "  trial %d: B1P=%.2f s | LWW=%.2f s (ratio=%.3fx)\n",
                tr + 1, b_setup[tr] / 1000.0, l_setup[tr] / 1000.0, l_setup[tr] / b_setup[tr]);
        lww_clear(&tl);
        if (tr == setup_trials - 1) Pb_last = tb; else b1p_clear(&tb);
    }

    fprintf(stderr, "[OUTER N=121] Running %d C1 and %d C0 KeyGenBundle trials...\n", kg_c1_trials, kg_c0_trials);
    mpz_t rtmp; mpz_init(rtmp);
    for (int tr = 0; tr < kg_c1_trials; tr++) {
        double t0 = now_ms();
        for (int s = 0; s < w; s++) {
            UserKey k; rand_mod(rtmp, rng, G->Omega);
            keygen_with_r(&k, G, Pb_last.A, N, (tr * 7 + s * 11) % N, rtmp);
            userkey_clear(&k, N);
        }
        kg_c1[tr] = now_ms() - t0;
        fprintf(stderr, "  C1 KeyGenBundle trial %d: %.2f s\n", tr + 1, kg_c1[tr] / 1000.0);
    }
    for (int tr = 0; tr < kg_c0_trials; tr++) {
        double t0 = now_ms();
        for (int lay = 0; lay < h; lay++) {
            for (int s = 0; s < w; s++) {
                UserKey k; rand_mod(rtmp, rng, G->Omega);
                keygen_with_r(&k, G, Pb_last.A, N, (lay * 3 + s * 11) % N, rtmp);
                userkey_clear(&k, N);
            }
        }
        kg_c0[tr] = now_ms() - t0;
        fprintf(stderr, "  C0 KeyGenBundle trial %d: %.2f s\n", tr + 1, kg_c0[tr] / 1000.0);
    }

    /* Default cache (chi_a = 64) + Incremental Block-4 aggregation (4 users * w=11 slots, first-claimed = 40 slots) */
    mpz_t chi_a, diff_id; mpz_init_set_ui(chi_a, 64); mpz_init(diff_id);
    UserKey real_keys[44];
    int real_slots[44];
    int real_cnt = 0;
    for (int u = 0; u < 4; u++) {
        for (int s = 0; s < w; s++) {
            int sl = (u * 10 + s * 11) % N;
            int dup = 0; for (int k = 0; k < real_cnt; k++) if (real_slots[k] == sl) dup = 1;
            if (!dup) {
                real_slots[real_cnt] = sl;
                rand_mod(rtmp, rng, G->Omega);
                keygen_with_r(&real_keys[real_cnt], G, Pb_last.A, N, sl, rtmp);
                real_cnt++;
            }
        }
    }
    element_t Qdef, *Rdef = (element_t *)malloc((size_t)N * sizeof(element_t));
    element_init_G1(Qdef, G->pairing);
    for (int i = 0; i < N; i++) element_init_G1(Rdef[i], G->pairing);

    for (int tr = 0; tr < agg_trials; tr++) {
        element_t tmp, scr; element_init_G1(tmp, G->pairing); element_init_G1(scr, G->pairing);
        double t0 = now_ms();
        element_set1(Qdef);
        for (int j = 0; j < N; j++) {
            eval_H_mpz(tmp, Pb_last.U[0][j], Pb_last.U[1][j], chi_a, scr);
            element_mul(Qdef, Qdef, tmp);
        }
        for (int i = 0; i < N; i++) {
            element_set1(Rdef[i]);
            for (int j = 0; j < N; j++) {
                if (j == i) continue;
                int eidx = pfset_find_E(&Pb_last.pf, Pb_last.pf.D[i] + Pb_last.pf.D[j]);
                eval_H_mpz(tmp, Pb_last.W[0][eidx], Pb_last.W[1][eidx], chi_a, scr);
                element_mul(Rdef[i], Rdef[i], tmp);
            }
        }
        def_cache[tr] = now_ms() - t0;

        /* Incremental update from Qdef/Rdef over active real_cnt slots (Eq. 19) */
        element_t That, Qcur, *Vhat = (element_t *)malloc((size_t)N * sizeof(element_t));
        element_t *Rcur = (element_t *)malloc((size_t)N * sizeof(element_t));
        element_init_G1(That, G->pairing); element_init_G1(Qcur, G->pairing);
        for (int i = 0; i < N; i++) { element_init_G1(Vhat[i], G->pairing); element_init_G1(Rcur[i], G->pairing); }

        double t1 = now_ms();
        element_set1(That); element_set(Qcur, Qdef);
        for (int i = 0; i < N; i++) { element_set1(Vhat[i]); element_set(Rcur[i], Rdef[i]); }
        for (int k = 0; k < real_cnt; k++) {
            int j = real_slots[k];
            mpz_set_ui(diff_id, (unsigned long)(64 - (1 + (k % 4)))); /* positive delta then invert */
            element_mul(That, That, real_keys[k].T);
            element_pow_mpz(scr, Pb_last.U[1][j], diff_id); element_invert(scr, scr);
            element_mul(Qcur, Qcur, scr);
            for (int i = 0; i < N; i++) {
                if (i == j) continue;
                element_mul(Vhat[i], Vhat[i], real_keys[k].V[i]);
                int eidx = pfset_find_E(&Pb_last.pf, Pb_last.pf.D[i] + Pb_last.pf.D[j]);
                element_pow_mpz(scr, Pb_last.W[1][eidx], diff_id); element_invert(scr, scr);
                element_mul(Rcur[i], Rcur[i], scr);
            }
        }
        inc_blk4[tr] = now_ms() - t1;

        element_clear(That); element_clear(Qcur);
        for (int i = 0; i < N; i++) { element_clear(Vhat[i]); element_clear(Rcur[i]); }
        free(Vhat); free(Rcur);
        element_clear(tmp); element_clear(scr);
    }

    double mbs, sbs, mls, sls, mc1, sc1, mc0, sc0, mdc, sdc, mib, sib;
    mean_std(b_setup, setup_trials, &mbs, &sbs);
    mean_std(l_setup, setup_trials, &mls, &sls);
    mean_std(kg_c1,   kg_c1_trials, &mc1, &sc1);
    mean_std(kg_c0,   kg_c0_trials, &mc0, &sc0);
    mean_std(def_cache, agg_trials, &mdc, &sdc);
    mean_std(inc_blk4,  agg_trials, &mib, &sib);

    fprintf(jf, "  \"suite_1024_outer_n121\": {\n");
    fprintf(jf, "    \"N\": %d, \"e_D\": %d, \"w\": %d, \"h\": %d, \"active_real_slots\": %d,\n", N, Pb_last.pf.e_D, w, h, real_cnt);
    fprintf(jf, "    \"setup_trials\": %d, \"interleaved\": true,\n", setup_trials);
    fprintf(jf, "    \"B1P_setup_mean_ms\": %.3f, \"B1P_setup_std_ms\": %.3f, \"B1P_setup_samples_ms\": ", mbs, sbs); print_arr(jf, b_setup, setup_trials); fprintf(jf, ",\n");
    fprintf(jf, "    \"LWW_setup_mean_ms\": %.3f, \"LWW_setup_std_ms\": %.3f, \"LWW_setup_samples_ms\": ", mls, sls); print_arr(jf, l_setup, setup_trials); fprintf(jf, ",\n");
    fprintf(jf, "    \"setup_speedup_ratio\": %.3f,\n", mls / mbs);
    fprintf(jf, "    \"C1_keygen_trials\": %d, \"C1_keygen_mean_ms\": %.3f, \"C1_keygen_std_ms\": %.3f, \"C1_keygen_samples_ms\": ", kg_c1_trials, mc1, sc1); print_arr(jf, kg_c1, kg_c1_trials); fprintf(jf, ",\n");
    fprintf(jf, "    \"C0_keygen_trials\": %d, \"C0_keygen_mean_ms\": %.3f, \"C0_keygen_std_ms\": %.3f, \"C0_keygen_samples_ms\": ", kg_c0_trials, mc0, sc0); print_arr(jf, kg_c0, kg_c0_trials); fprintf(jf, ",\n");
    fprintf(jf, "    \"keygen_speedup_ratio\": %.3f,\n", mc0 / mc1);
    fprintf(jf, "    \"default_cache_trials\": %d, \"default_cache_mean_ms\": %.3f, \"default_cache_std_ms\": %.3f, \"default_cache_samples_ms\": ", agg_trials, mdc, sdc); print_arr(jf, def_cache, agg_trials); fprintf(jf, ",\n");
    fprintf(jf, "    \"incr_blk4_trials\": %d, \"incr_blk4_mean_ms\": %.3f, \"incr_blk4_std_ms\": %.3f, \"incr_blk4_samples_ms\": ", agg_trials, mib, sib); print_arr(jf, inc_blk4, agg_trials); fprintf(jf, "\n  },\n");

    for (int k = 0; k < real_cnt; k++) userkey_clear(&real_keys[k], N);
    element_clear(Qdef); for (int i = 0; i < N; i++) element_clear(Rdef[i]); free(Rdef);
    mpz_clears(rtmp, chi_a, diff_id, NULL);
    b1p_clear(&Pb_last);
}

/* 3. Interleaved 3070-bit core repeated trials (5/5/3 Setup, 10 Aggregate) */
static void run_3070_interleaved(FourPrimeGroup *G, gmp_randstate_t rng, FILE *jf) {
    int ns[3] = {4, 8, 16};
    int setup_trs[3] = {5, 5, 3};
    int agg_trs = 10;
    fprintf(jf, "  \"suite_3070_core_interleaved\": {\n");
    fprintf(jf, "    \"omega_bits\": %zu, \"group_gen_ms\": %.3f, \"interleaved\": true, \"agg_warmup\": 1, \"agg_trials\": %d,\n",
            G->omega_bits, G->gen_ms, agg_trs);
    fprintf(jf, "    \"rows\": [\n");
    for (int ni = 0; ni < 3; ni++) {
        int n = ns[ni], str = setup_trs[ni];
        fprintf(stderr, "[3070] n=%d (%d Setup, %d Aggregate interleaved)...\n", n, str, agg_trs);
        double bs[8], ls[8], ba[16], la[16];
        B1PParams Pb; LWWParams Pl; int eD = 0;
        for (int tr = 0; tr < str; tr++) {
            B1PParams tb; LWWParams tl;
            if ((tr & 1) == 0) {
                b1p_setup(&tb, G, n, rng, &bs[tr]);
                lww_setup(&tl, G, n, rng, &ls[tr]);
            } else {
                lww_setup(&tl, G, n, rng, &ls[tr]);
                b1p_setup(&tb, G, n, rng, &bs[tr]);
            }
            eD = tb.pf.e_D;
            if (tr == str - 1) { Pb = tb; Pl = tl; } else { b1p_clear(&tb); lww_clear(&tl); }
        }
        UserKey *kb = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        UserKey *kl = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        mpz_t *ids = (mpz_t *)malloc((size_t)n * sizeof(mpz_t));
        element_pp_t *ppb = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
        element_pp_t *ppl = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
        for (int i = 0; i < n; i++) { element_pp_init(ppb[i], Pb.A[i]); element_pp_init(ppl[i], Pl.A[i]); }
        mpz_t rtmp; mpz_init(rtmp);
        for (int i = 0; i < n; i++) {
            mpz_init_set_ui(ids[i], (unsigned long)(100 + i));
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kb[i], G, ppb, n, i, rtmp);
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kl[i], G, ppl, n, i, rtmp);
        }
        for (int i = 0; i < n; i++) { element_pp_clear(ppb[i]); element_pp_clear(ppl[i]); }
        free(ppb); free(ppl); mpz_clear(rtmp);

        for (int tr = -1; tr < agg_trs; tr++) {
            AuthAgg ab, al; double tb, tl;
            if ((tr & 1) == 0) {
                b1p_aggregate_mpz(&ab, G, &Pb, kb, ids, &tb);
                lww_aggregate_mpz(&al, G, &Pl, kl, ids, &tl);
            } else {
                lww_aggregate_mpz(&al, G, &Pl, kl, ids, &tl);
                b1p_aggregate_mpz(&ab, G, &Pb, kb, ids, &tb);
            }
            agg_clear(&ab, n); agg_clear(&al, n);
            if (tr >= 0) { ba[tr] = tb; la[tr] = tl; }
        }
        double mbs, sbs, mls, sls, mba, sba, mla, sla;
        mean_std(bs, str, &mbs, &sbs); mean_std(ls, str, &mls, &sls);
        mean_std(ba, agg_trs, &mba, &sba); mean_std(la, agg_trs, &mla, &sla);
        fprintf(stderr, "  n=%2d Setup: B1P=%.1f+-%.1f | LWW=%.1f+-%.1f (%.2fx) | Agg: B1P=%.2f+-%.2f | LWW=%.2f+-%.2f\n",
                n, mbs, sbs, mls, sls, mls / mbs, mba, sba, mla, sla);

        fprintf(jf, "      {\"n\": %d, \"e_D\": %d, \"setup_trials\": %d, \"agg_trials\": %d,\n", n, eD, str, agg_trs);
        fprintf(jf, "       \"B1P_setup_mean\": %.3f, \"B1P_setup_std\": %.3f, \"B1P_setup_samples\": ", mbs, sbs); print_arr(jf, bs, str); fprintf(jf, ",\n");
        fprintf(jf, "       \"LWW_setup_mean\": %.3f, \"LWW_setup_std\": %.3f, \"LWW_setup_samples\": ", mls, sls); print_arr(jf, ls, str); fprintf(jf, ",\n");
        fprintf(jf, "       \"B1P_agg_mean\": %.3f, \"B1P_agg_std\": %.3f, \"B1P_agg_samples\": ", mba, sba); print_arr(jf, ba, agg_trs); fprintf(jf, ",\n");
        fprintf(jf, "       \"LWW_agg_mean\": %.3f, \"LWW_agg_std\": %.3f, \"LWW_agg_samples\": ", mla, sla); print_arr(jf, la, agg_trs);
        fprintf(jf, "}%s\n", (ni < 2) ? "," : "");

        for (int i = 0; i < n; i++) { mpz_clear(ids[i]); userkey_clear(&kb[i], n); userkey_clear(&kl[i], n); }
        free(ids); free(kb); free(kl); b1p_clear(&Pb); lww_clear(&Pl);
    }
    fprintf(jf, "    ]\n  }\n");
}

int main(int argc, char **argv) {
    const char *out_path = (argc > 1) ? argv[1] : NULL;
    FILE *jf = out_path ? fopen(out_path, "w") : stdout;
    if (!jf) { perror("fopen"); return 1; }

    gmp_randstate_t rng;
    gmp_randinit_mt(rng);
    gmp_randseed_ui(rng, 20261229UL);

    fprintf(jf, "{\n");
    {
        FourPrimeGroup G1024;
        group_init(&G1024, 256, 20261226UL);
        run_id_width_sweep(&G1024, rng, jf);
        run_outer_n121_trials(&G1024, rng, jf);
        group_clear(&G1024);
    }
    {
        FourPrimeGroup G3070;
        group_init(&G3070, 768, 20261228UL);
        run_3070_interleaved(&G3070, rng, jf);
        group_clear(&G3070);
    }
    fprintf(jf, "}\n");
    if (out_path) fclose(jf);
    gmp_randclear(rng);
    fprintf(stderr, "[DONE] bench_rev3_trials completed successfully!\n");
    return 0;
}
