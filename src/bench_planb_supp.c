/*
 * Plan-B Four-Prime Composite-Order Supplementary Benchmark Suite
 * Extends the PBC Type A1 four-prime prototype with:
 *   1) Full-batched 3-pairing decryption for LWW & B1-P (and 4-pairing for Variant-R)
 *   2) Public-base precomputed Encrypt (g1, g4, h) alongside un-precomputed Encrypt
 *   3) Controlled Setup comparison WITH and WITHOUT fixed-base precomputation (n=16)
 *   4) Full endpoint comparison (LWW, B1-P, Variant-R) across 1024-bit, 2047-bit, and 3072-bit
 *   5) Real 3072-bit (4 x 768-bit primes, ~128-bit factoring strength) microbenchmarks & core (n=4,8,16)
 *   6) Explicit warm-up + repeated trials reporting mean & sample std for every operation.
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

    element_t pt; element_init_GT(pt, G->pairing);
    for (int i = 0; i < 4; i++) {
        for (int j = i; j < 4; j++) {
            pairing_apply(pt, G->gk[i], G->gk[j], G->pairing);
            if ((i == j && element_is1(pt)) || (i != j && !element_is1(pt))) {
                fprintf(stderr, "FATAL ortho\n"); exit(1);
            }
        }
    }
    element_clear(pt);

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

static void elem_pow_u64(element_t out, element_t base, uint64_t x) {
    mpz_t mx; mpz_init_set_ui(mx, (unsigned long)x);
    element_pow_mpz(out, base, mx);
    mpz_clear(mx);
}

static void eval_H(element_t out, element_t F0, element_t F1, uint64_t x, element_t scr) {
    elem_pow_u64(scr, F1, x);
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
typedef struct { element_t That, Q0, Q1, *Vhat, *R0, *R1; } AuthAggR;
typedef struct { element_t C1, C2, C3[2], C4[2]; } Ciphertext;
typedef struct { element_t C1, C2, C3[2], C4[2][2]; } CiphertextR;

static void b1p_setup_mode(B1PParams *P, FourPrimeGroup *G, int n, gmp_randstate_t rng, int use_pp, double *ms_out) {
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
    if (use_pp) { element_pp_pow(Calpha, alpha, G->pp_g1); element_pp_pow(P->h, beta, G->pp_g1); }
    else        { element_pow_mpz(Calpha, G->gk[0], alpha); element_pow_mpz(P->h, G->gk[0], beta); }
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
        if (use_pp) { element_pp_pow(t1, ti, G->pp_g1); element_pp_pow(t2, zeta, G->pp_g3); }
        else        { element_pow_mpz(t1, G->gk[0], ti); element_pow_mpz(t2, G->gk[2], zeta); }
        element_mul(P->A[i], t1, t2);

        element_init_G1(P->B[i], G->pairing);
        element_pow_mpz(t1, P->A[i], beta);
        if (use_pp) element_pp_pow(t2, tau, G->pp_g34); else element_pow_mpz(t2, G->g34, tau);
        element_mul(P->B[i], Calpha, t1); element_mul(P->B[i], P->B[i], t2);

        for (int c = 0; c < 2; c++) {
            element_init_G1(P->U[c][i], G->pairing);
            mpz_mul(prod, b[c], ti); mpz_mod(prod, prod, G->Omega);
            if (use_pp) element_pp_pow(P->U[c][i], prod, G->pp_g14); else element_pow_mpz(P->U[c][i], G->g14, prod);
        }
    }
    for (int idx = 0; idx < P->pf.e_D; idx++) {
        mpz_powm_ui(zv, z, (unsigned long)P->pf.E[idx], G->Omega);
        for (int c = 0; c < 2; c++) {
            rand_mod(gam, rng, G->Omega);
            element_init_G1(P->W[c][idx], G->pairing);
            mpz_mul(prod, b[c], zv); mpz_mod(prod, prod, G->Omega);
            if (use_pp) { element_pp_pow(t1, prod, G->pp_g14); element_pp_pow(t2, gam, G->pp_g34); }
            else        { element_pow_mpz(t1, G->g14, prod); element_pow_mpz(t2, G->g34, gam); }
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

static void lww_setup_mode(LWWParams *P, FourPrimeGroup *G, int n, gmp_randstate_t rng, int use_pp, double *ms_out) {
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
    if (use_pp) { element_pp_pow(Calpha, alpha, G->pp_g1); element_pp_pow(P->h, beta, G->pp_g1); }
    else        { element_pow_mpz(Calpha, G->gk[0], alpha); element_pow_mpz(P->h, G->gk[0], beta); }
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
        if (use_pp) { element_pp_pow(t1, t[i], G->pp_g1); element_pp_pow(t2, zeta, G->pp_g3); }
        else        { element_pow_mpz(t1, G->gk[0], t[i]); element_pow_mpz(t2, G->gk[2], zeta); }
        element_mul(P->A[i], t1, t2);

        element_init_G1(P->B[i], G->pairing);
        element_pow_mpz(t1, P->A[i], beta);
        if (use_pp) element_pp_pow(t2, tau, G->pp_g34); else element_pow_mpz(t2, G->g34, tau);
        element_mul(P->B[i], Calpha, t1); element_mul(P->B[i], P->B[i], t2);

        for (int c = 0; c < 2; c++) {
            mpz_init(u[c][i]); rand_mod(u[c][i], rng, G->Omega);
            element_init_G1(P->U[c][i], G->pairing);
            if (use_pp) element_pp_pow(P->U[c][i], u[c][i], G->pp_g14); else element_pow_mpz(P->U[c][i], G->g14, u[c][i]);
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
                if (use_pp) { element_pp_pow(t1, prod, G->pp_g14); element_pp_pow(t2, gam, G->pp_g34); }
                else        { element_pow_mpz(t1, G->g14, prod); element_pow_mpz(t2, G->g34, gam); }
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

static void keygen_rand(UserKey *K, FourPrimeGroup *G, element_t *A, int n, int slot, gmp_randstate_t rng, double *ms_out) {
    double t0 = now_ms();
    mpz_t r; mpz_init(r); rand_mod(r, rng, G->Omega);
    keygen_with_r(K, G, A, n, slot, r);
    mpz_clear(r);
    if (ms_out) *ms_out = now_ms() - t0;
}

static void userkey_clear(UserKey *K, int n) {
    mpz_clear(K->r); element_clear(K->T);
    for (int j = 0; j < n; j++) if (j != K->slot) element_clear(K->V[j]);
    free(K->V);
}

static void b1p_aggregate(AuthAgg *out, FourPrimeGroup *G, const B1PParams *P, const UserKey *keys, const uint64_t *ids, double *ms_out) {
    double t0 = now_ms();
    int n = P->n;
    element_t tmp, scr; element_init_G1(tmp, G->pairing); element_init_G1(scr, G->pairing);
    element_init_G1(out->That, G->pairing); element_set1(out->That);
    element_init_G1(out->Q, G->pairing);    element_set1(out->Q);
    for (int j = 0; j < n; j++) {
        element_mul(out->That, out->That, keys[j].T);
        eval_H(tmp, P->U[0][j], P->U[1][j], ids[j], scr);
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
            eval_H(tmp, P->W[0][eidx], P->W[1][eidx], ids[j], scr);
            element_mul(out->R[i], out->R[i], tmp);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(tmp); element_clear(scr);
}

static void lww_aggregate(AuthAgg *out, FourPrimeGroup *G, const LWWParams *P, const UserKey *keys, const uint64_t *ids, double *ms_out) {
    double t0 = now_ms();
    int n = P->n;
    element_t tmp, scr; element_init_G1(tmp, G->pairing); element_init_G1(scr, G->pairing);
    element_init_G1(out->That, G->pairing); element_set1(out->That);
    element_init_G1(out->Q, G->pairing);    element_set1(out->Q);
    for (int j = 0; j < n; j++) {
        element_mul(out->That, out->That, keys[j].T);
        eval_H(tmp, P->U[0][j], P->U[1][j], ids[j], scr);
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
            eval_H(tmp, P->J[0][pos], P->J[1][pos], ids[j], scr);
            element_mul(out->R[i], out->R[i], tmp);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(tmp); element_clear(scr);
}

static void variantR_aggregate(AuthAggR *out, FourPrimeGroup *G, const B1PParams *P, const UserKey *keys, const uint64_t *ids) {
    int n = P->n;
    element_t tmp; element_init_G1(tmp, G->pairing);
    element_init_G1(out->That, G->pairing); element_set1(out->That);
    element_init_G1(out->Q0, G->pairing);   element_set1(out->Q0);
    element_init_G1(out->Q1, G->pairing);   element_set1(out->Q1);
    for (int j = 0; j < n; j++) {
        element_mul(out->That, out->That, keys[j].T);
        element_mul(out->Q0, out->Q0, P->U[0][j]);
        elem_pow_u64(tmp, P->U[1][j], ids[j]);
        element_mul(out->Q1, out->Q1, tmp);
    }
    out->Vhat = (element_t *)malloc((size_t)n * sizeof(element_t));
    out->R0   = (element_t *)malloc((size_t)n * sizeof(element_t));
    out->R1   = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int i = 0; i < n; i++) {
        element_init_G1(out->Vhat[i], G->pairing); element_set1(out->Vhat[i]);
        element_init_G1(out->R0[i], G->pairing);   element_set1(out->R0[i]);
        element_init_G1(out->R1[i], G->pairing);   element_set1(out->R1[i]);
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            element_mul(out->Vhat[i], out->Vhat[i], keys[j].V[i]);
            int eidx = pfset_find_E(&P->pf, P->pf.D[i] + P->pf.D[j]);
            element_mul(out->R0[i], out->R0[i], P->W[0][eidx]);
            elem_pow_u64(tmp, P->W[1][eidx], ids[j]);
            element_mul(out->R1[i], out->R1[i], tmp);
        }
    }
    element_clear(tmp);
}

static void agg_clear(AuthAgg *A, int n) {
    element_clear(A->That); element_clear(A->Q);
    for (int i = 0; i < n; i++) { element_clear(A->Vhat[i]); element_clear(A->R[i]); }
    free(A->Vhat); free(A->R);
}

static void aggR_clear(AuthAggR *A, int n) {
    element_clear(A->That); element_clear(A->Q0); element_clear(A->Q1);
    for (int i = 0; i < n; i++) { element_clear(A->Vhat[i]); element_clear(A->R0[i]); element_clear(A->R1[i]); }
    free(A->Vhat); free(A->R0); free(A->R1);
}

/* Encrypt: raw (use_pp=0) or public-base precomputed on (g1, g4, h) (use_pp=1) */
static void core_encrypt_mode(Ciphertext *ct, FourPrimeGroup *G, element_t h, element_pp_t pp_h, element_t Z,
                              const AuthAgg *aa, const AuthAgg *bb, element_t msg,
                              gmp_randstate_t rng, int use_pp, double *ms_out) {
    double t0 = now_ms();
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
    if (use_pp) element_pp_pow(ct->C2, s, G->pp_g1); else element_pow_mpz(ct->C2, G->gk[0], s);

    const AuthAgg *aggs[2] = {aa, bb};
    element_t t1, t2, t3, t4;
    element_init_G1(t1, G->pairing); element_init_G1(t2, G->pairing);
    element_init_G1(t3, G->pairing); element_init_G1(t4, G->pairing);
    for (int u = 0; u < 2; u++) {
        element_init_G1(ct->C3[u], G->pairing); element_init_G1(ct->C4[u], G->pairing);
        if (use_pp) { element_pp_pow(t1, lam[u], pp_h); element_pp_pow(t4, eta[u], G->pp_g4); }
        else        { element_pow_mpz(t1, h, lam[u]);   element_pow_mpz(t4, G->gk[3], eta[u]); }
        element_pow_mpz(t2, aggs[u]->That, neg_s);
        element_pow_mpz(t3, aggs[u]->Q, del[u]);
        element_mul(ct->C3[u], t1, t2); element_mul(ct->C3[u], ct->C3[u], t3); element_mul(ct->C3[u], ct->C3[u], t4);
        mpz_sub(neg_del, G->Omega, del[u]); mpz_mod(neg_del, neg_del, G->Omega);
        if (use_pp) element_pp_pow(ct->C4[u], neg_del, G->pp_g1);
        else        element_pow_mpz(ct->C4[u], G->gk[0], neg_del);
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(t1); element_clear(t2); element_clear(t3); element_clear(t4);
    mpz_clears(s, v, w, eta[0], eta[1], lam[0], lam[1], del[0], del[1], neg_s, neg_del, NULL);
}

static void core_decrypt_direct7(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                                 const Ciphertext *ct, const mpz_t ra, const mpz_t rb,
                                 element_t Vha, element_t Ra, element_t Vhb, element_t Rb, double *ms_out) {
    double t0 = now_ms();
    element_t p1, p2, p3, D[2], denom, act, prod;
    element_init_GT(p1, G->pairing); element_init_GT(p2, G->pairing); element_init_GT(p3, G->pairing);
    element_init_GT(D[0], G->pairing); element_init_GT(D[1], G->pairing); element_init_GT(denom, G->pairing);
    element_init_G1(act, G->pairing); element_init_G1(prod, G->pairing);
    mpz_srcptr rs[2] = {ra, rb}; element_ptr Vhs[2] = {Vha, Vhb}; element_ptr Rs[2] = {Ra, Rb};
    for (int u = 0; u < 2; u++) {
        pairing_apply(p1, ct->C3[u], Ai, G->pairing);
        element_pow_mpz(act, Ai, (mpz_ptr)rs[u]); element_mul(prod, Vhs[u], act);
        pairing_apply(p2, ct->C2, prod, G->pairing);
        pairing_apply(p3, ct->C4[u], Rs[u], G->pairing);
        element_mul(D[u], p1, p2); element_mul(D[u], D[u], p3);
    }
    pairing_apply(denom, ct->C2, Bi, G->pairing);
    element_mul(out, ct->C1, D[0]); element_mul(out, out, D[1]); element_div(out, out, denom);
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(p1); element_clear(p2); element_clear(p3);
    element_clear(D[0]); element_clear(D[1]); element_clear(denom);
    element_clear(act); element_clear(prod);
}

static void core_decrypt_comb5(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                               const Ciphertext *ct, const mpz_t ra, const mpz_t rb,
                               element_t Vha, element_t Ra, element_t Vhb, element_t Rb, double *ms_out) {
    double t0 = now_ms();
    element_t p[5], M, act, Binv;
    for (int k = 0; k < 5; k++) element_init_GT(p[k], G->pairing);
    element_init_G1(M, G->pairing); element_init_G1(act, G->pairing); element_init_G1(Binv, G->pairing);
    mpz_t rsum; mpz_init(rsum); mpz_add(rsum, ra, rb); mpz_mod(rsum, rsum, G->Omega);
    element_pow_mpz(act, Ai, rsum); element_invert(Binv, Bi);
    element_mul(M, Vha, Vhb); element_mul(M, M, act); element_mul(M, M, Binv);
    pairing_apply(p[0], ct->C3[0], Ai, G->pairing);
    pairing_apply(p[1], ct->C3[1], Ai, G->pairing);
    pairing_apply(p[2], ct->C4[0], Ra, G->pairing);
    pairing_apply(p[3], ct->C4[1], Rb, G->pairing);
    pairing_apply(p[4], ct->C2, M, G->pairing);
    element_set(out, ct->C1);
    for (int k = 0; k < 5; k++) element_mul(out, out, p[k]);
    if (ms_out) *ms_out = now_ms() - t0;
    mpz_clear(rsum); for (int k = 0; k < 5; k++) element_clear(p[k]);
    element_clear(M); element_clear(act); element_clear(Binv);
}

/* Full-batched 3-pairing decryption:
 * mu' = C1 * e(C3_a * C3_b, Ai) * e(C4_a, Ra * Rb^{-1}) * e(C2, M_comb)
 * Valid because C4_a * C4_b = 1_G for every valid ciphertext.
 */
static void core_decrypt_comb3(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                               const Ciphertext *ct, const mpz_t ra, const mpz_t rb,
                               element_t Vha, element_t Ra, element_t Vhb, element_t Rb, double *ms_out) {
    double t0 = now_ms();
    element_t p[3], C3ab, Rbinv, Rquot, M, act, Binv;
    for (int k = 0; k < 3; k++) element_init_GT(p[k], G->pairing);
    element_init_G1(C3ab, G->pairing); element_init_G1(Rbinv, G->pairing); element_init_G1(Rquot, G->pairing);
    element_init_G1(M, G->pairing); element_init_G1(act, G->pairing); element_init_G1(Binv, G->pairing);

    mpz_t rsum; mpz_init(rsum); mpz_add(rsum, ra, rb); mpz_mod(rsum, rsum, G->Omega);
    element_pow_mpz(act, Ai, rsum);
    element_invert(Binv, Bi);
    element_mul(M, Vha, Vhb); element_mul(M, M, act); element_mul(M, M, Binv);

    element_mul(C3ab, ct->C3[0], ct->C3[1]);
    element_invert(Rbinv, Rb);
    element_mul(Rquot, Ra, Rbinv);

    pairing_apply(p[0], C3ab, Ai, G->pairing);
    pairing_apply(p[1], ct->C4[0], Rquot, G->pairing);
    pairing_apply(p[2], ct->C2, M, G->pairing);

    element_mul(out, ct->C1, p[0]);
    element_mul(out, out, p[1]);
    element_mul(out, out, p[2]);

    if (ms_out) *ms_out = now_ms() - t0;
    mpz_clear(rsum);
    for (int k = 0; k < 3; k++) element_clear(p[k]);
    element_clear(C3ab); element_clear(Rbinv); element_clear(Rquot);
    element_clear(M); element_clear(act); element_clear(Binv);
}

static void variantR_encrypt_mode(CiphertextR *ct, FourPrimeGroup *G, element_t h, element_pp_t pp_h, element_t Z,
                                  const AuthAggR *aa, const AuthAggR *bb, element_t msg,
                                  gmp_randstate_t rng, int use_pp, double *ms_out) {
    double t0 = now_ms();
    mpz_t s, v, w[2], eta[2], lam[2], del[2][2], neg_s, neg_del;
    mpz_inits(s, v, w[0], w[1], eta[0], eta[1], lam[0], lam[1],
              del[0][0], del[0][1], del[1][0], del[1][1], neg_s, neg_del, NULL);
    rand_mod(s, rng, G->Omega); rand_mod(v, rng, G->Omega);
    rand_mod(w[0], rng, G->Omega); rand_mod(w[1], rng, G->Omega);
    rand_mod(eta[0], rng, G->Omega); rand_mod(eta[1], rng, G->Omega);
    mpz_add(lam[0], s, v); mpz_mod(lam[0], lam[0], G->Omega);
    mpz_sub(lam[1], G->Omega, v); mpz_mod(lam[1], lam[1], G->Omega);
    for (int c = 0; c < 2; c++) {
        mpz_set(del[0][c], w[c]); mpz_sub(del[1][c], G->Omega, w[c]); mpz_mod(del[1][c], del[1][c], G->Omega);
    }
    mpz_sub(neg_s, G->Omega, s); mpz_mod(neg_s, neg_s, G->Omega);

    element_init_GT(ct->C1, G->pairing);
    element_t zpow; element_init_GT(zpow, G->pairing);
    element_pow_mpz(zpow, Z, s); element_mul(ct->C1, msg, zpow); element_clear(zpow);
    element_init_G1(ct->C2, G->pairing);
    if (use_pp) element_pp_pow(ct->C2, s, G->pp_g1); else element_pow_mpz(ct->C2, G->gk[0], s);

    const AuthAggR *aggs[2] = {aa, bb};
    element_t t1, t2, t3, t4, t5;
    element_init_G1(t1, G->pairing); element_init_G1(t2, G->pairing);
    element_init_G1(t3, G->pairing); element_init_G1(t4, G->pairing); element_init_G1(t5, G->pairing);
    for (int u = 0; u < 2; u++) {
        element_init_G1(ct->C3[u], G->pairing);
        if (use_pp) { element_pp_pow(t1, lam[u], pp_h); element_pp_pow(t5, eta[u], G->pp_g4); }
        else        { element_pow_mpz(t1, h, lam[u]);   element_pow_mpz(t5, G->gk[3], eta[u]); }
        element_pow_mpz(t2, aggs[u]->That, neg_s);
        element_pow_mpz(t3, aggs[u]->Q0, del[u][0]);
        element_pow_mpz(t4, aggs[u]->Q1, del[u][1]);
        element_mul(ct->C3[u], t1, t2); element_mul(ct->C3[u], ct->C3[u], t3);
        element_mul(ct->C3[u], ct->C3[u], t4); element_mul(ct->C3[u], ct->C3[u], t5);
        for (int c = 0; c < 2; c++) {
            element_init_G1(ct->C4[u][c], G->pairing);
            mpz_sub(neg_del, G->Omega, del[u][c]); mpz_mod(neg_del, neg_del, G->Omega);
            if (use_pp) element_pp_pow(ct->C4[u][c], neg_del, G->pp_g1);
            else        element_pow_mpz(ct->C4[u][c], G->gk[0], neg_del);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(t1); element_clear(t2); element_clear(t3); element_clear(t4); element_clear(t5);
    mpz_clears(s, v, w[0], w[1], eta[0], eta[1], lam[0], lam[1],
               del[0][0], del[0][1], del[1][0], del[1][1], neg_s, neg_del, NULL);
}

/* Variant-R full-batched 4-pairing decryption */
static void variantR_decrypt_comb4(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                                   const CiphertextR *ct, const mpz_t ra, const mpz_t rb,
                                   element_t Vha, element_t Ra0, element_t Ra1,
                                   element_t Vhb, element_t Rb0, element_t Rb1, double *ms_out) {
    double t0 = now_ms();
    element_t p[4], C3ab, inv0, inv1, q0, q1, M, act, Binv;
    for (int k = 0; k < 4; k++) element_init_GT(p[k], G->pairing);
    element_init_G1(C3ab, G->pairing); element_init_G1(inv0, G->pairing); element_init_G1(inv1, G->pairing);
    element_init_G1(q0, G->pairing); element_init_G1(q1, G->pairing);
    element_init_G1(M, G->pairing); element_init_G1(act, G->pairing); element_init_G1(Binv, G->pairing);

    mpz_t rsum; mpz_init(rsum); mpz_add(rsum, ra, rb); mpz_mod(rsum, rsum, G->Omega);
    element_pow_mpz(act, Ai, rsum); element_invert(Binv, Bi);
    element_mul(M, Vha, Vhb); element_mul(M, M, act); element_mul(M, M, Binv);

    element_mul(C3ab, ct->C3[0], ct->C3[1]);
    element_invert(inv0, Rb0); element_mul(q0, Ra0, inv0);
    element_invert(inv1, Rb1); element_mul(q1, Ra1, inv1);

    pairing_apply(p[0], C3ab, Ai, G->pairing);
    pairing_apply(p[1], ct->C4[0][0], q0, G->pairing);
    pairing_apply(p[2], ct->C4[0][1], q1, G->pairing);
    pairing_apply(p[3], ct->C2, M, G->pairing);

    element_set(out, ct->C1);
    for (int k = 0; k < 4; k++) element_mul(out, out, p[k]);
    if (ms_out) *ms_out = now_ms() - t0;
    mpz_clear(rsum);
    for (int k = 0; k < 4; k++) element_clear(p[k]);
    element_clear(C3ab); element_clear(inv0); element_clear(inv1);
    element_clear(q0); element_clear(q1);
    element_clear(M); element_clear(act); element_clear(Binv);
}

static void ct_clear(Ciphertext *ct) {
    element_clear(ct->C1); element_clear(ct->C2);
    element_clear(ct->C3[0]); element_clear(ct->C3[1]);
    element_clear(ct->C4[0]); element_clear(ct->C4[1]);
}

static void ctR_clear(CiphertextR *ct) {
    element_clear(ct->C1); element_clear(ct->C2);
    element_clear(ct->C3[0]); element_clear(ct->C3[1]);
    element_clear(ct->C4[0][0]); element_clear(ct->C4[0][1]);
    element_clear(ct->C4[1][0]); element_clear(ct->C4[1][1]);
}

static void run_micro_stats(FourPrimeGroup *G, gmp_randstate_t rng, int reps, FILE *jf) {
    element_t a, b, c, gt1, gt2, gt3;
    element_init_G1(a, G->pairing); element_random(a);
    element_init_G1(b, G->pairing); element_random(b);
    element_init_G1(c, G->pairing);
    element_init_GT(gt1, G->pairing); element_random(gt1);
    element_init_GT(gt2, G->pairing); element_random(gt2);
    element_init_GT(gt3, G->pairing);
    mpz_t r; mpz_init(r); rand_mod(r, rng, G->Omega);

    /* 1 warm-up */
    element_pow_mpz(c, a, r); element_pp_pow(c, r, G->pp_g1);
    element_pow_mpz(gt3, gt1, r); pairing_apply(gt3, a, b, G->pairing);

    double arr_exp[32], arr_pp[32], arr_gt[32], arr_pr[32];
    for (int k = 0; k < reps; k++) {
        double t = now_ms(); element_pow_mpz(c, a, r); arr_exp[k] = now_ms() - t;
        t = now_ms(); element_pp_pow(c, r, G->pp_g1); arr_pp[k] = now_ms() - t;
        t = now_ms(); element_pow_mpz(gt3, gt1, r); arr_gt[k] = now_ms() - t;
        t = now_ms(); pairing_apply(gt3, a, b, G->pairing); arr_pr[k] = now_ms() - t;
    }
    int mul_reps = reps * 100;
    double t0 = now_ms();
    for (int k = 0; k < mul_reps; k++) element_mul(c, a, b);
    double g_mul_ms = (now_ms() - t0) / mul_reps;

    double me, se, mp, sp, mg, sg, mpr, spr;
    mean_std(arr_exp, reps, &me, &se);
    mean_std(arr_pp,  reps, &mp, &sp);
    mean_std(arr_gt,  reps, &mg, &sg);
    mean_std(arr_pr,  reps, &mpr, &spr);

    fprintf(jf, "    \"microbench\": {\n");
    fprintf(jf, "      \"reps\": %d,\n", reps);
    fprintf(jf, "      \"G_exp_mean\": %.4f, \"G_exp_std\": %.4f,\n", me, se);
    fprintf(jf, "      \"G_pp_exp_mean\": %.4f, \"G_pp_exp_std\": %.4f,\n", mp, sp);
    fprintf(jf, "      \"G_mul_mean\": %.5f,\n", g_mul_ms);
    fprintf(jf, "      \"GT_exp_mean\": %.4f, \"GT_exp_std\": %.4f,\n", mg, sg);
    fprintf(jf, "      \"pairing_mean\": %.4f, \"pairing_std\": %.4f\n", mpr, spr);
    fprintf(jf, "    }");

    element_clear(a); element_clear(b); element_clear(c);
    element_clear(gt1); element_clear(gt2); element_clear(gt3);
    mpz_clear(r);
}

static void run_endpoint_suite(FourPrimeGroup *G, gmp_randstate_t rng, int n, int trials, FILE *jf) {
    B1PParams Pb; LWWParams Pl;
    b1p_setup_mode(&Pb, G, n, rng, 1, NULL);
    lww_setup_mode(&Pl, G, n, rng, 1, NULL);

    UserKey *kb_a = (UserKey *)malloc((size_t)n * sizeof(UserKey));
    UserKey *kb_b = (UserKey *)malloc((size_t)n * sizeof(UserKey));
    UserKey *kl_a = (UserKey *)malloc((size_t)n * sizeof(UserKey));
    UserKey *kl_b = (UserKey *)malloc((size_t)n * sizeof(UserKey));
    uint64_t *id_a = (uint64_t *)malloc((size_t)n * sizeof(uint64_t));
    uint64_t *id_b = (uint64_t *)malloc((size_t)n * sizeof(uint64_t));
    element_pp_t *pp_Ab = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
    element_pp_t *pp_Al = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
    for (int i = 0; i < n; i++) { element_pp_init(pp_Ab[i], Pb.A[i]); element_pp_init(pp_Al[i], Pl.A[i]); }
    mpz_t zero, rtmp; mpz_init_set_ui(zero, 0); mpz_init(rtmp);
    for (int i = 0; i < n; i++) {
        id_a[i] = (uint64_t)(100 + i);
        id_b[i] = (i < n / 2) ? (uint64_t)(100 + i) : (uint64_t)(500 + i);
        if (i == 0) {
            keygen_with_r_pp(&kb_a[i], G, pp_Ab, n, i, zero);
            keygen_with_r_pp(&kb_b[i], G, pp_Ab, n, i, G->p[0]);
            keygen_with_r_pp(&kl_a[i], G, pp_Al, n, i, zero);
            keygen_with_r_pp(&kl_b[i], G, pp_Al, n, i, G->p[0]);
        } else {
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kb_a[i], G, pp_Ab, n, i, rtmp);
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kb_b[i], G, pp_Ab, n, i, rtmp);
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kl_a[i], G, pp_Al, n, i, rtmp);
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kl_b[i], G, pp_Al, n, i, rtmp);
        }
    }
    for (int i = 0; i < n; i++) { element_pp_clear(pp_Ab[i]); element_pp_clear(pp_Al[i]); }
    free(pp_Ab); free(pp_Al); mpz_clears(zero, rtmp, NULL);

    AuthAgg ab_a, ab_b, al_a, al_b; AuthAggR ar_a, ar_b;
    b1p_aggregate(&ab_a, G, &Pb, kb_a, id_a, NULL); b1p_aggregate(&ab_b, G, &Pb, kb_b, id_b, NULL);
    lww_aggregate(&al_a, G, &Pl, kl_a, id_a, NULL); lww_aggregate(&al_b, G, &Pl, kl_b, id_b, NULL);
    variantR_aggregate(&ar_a, G, &Pb, kb_a, id_a);  variantR_aggregate(&ar_b, G, &Pb, kb_b, id_b);

    double b_er[16], b_ep[16], l_er[16], l_ep[16], r_er[16], r_ep[16];
    double b_d7[16], b_d5[16], b_d3[16], l_d7[16], l_d5[16], l_d3[16], r_d4[16];
    element_t msg, rec1, rec2, rec3, rec_mis;
    element_init_GT(msg, G->pairing); element_init_GT(rec1, G->pairing);
    element_init_GT(rec2, G->pairing); element_init_GT(rec3, G->pairing); element_init_GT(rec_mis, G->pairing);

    /* 1 untimed warm-up + `trials` measured trials */
    for (int tr = -1; tr < trials; tr++) {
        int slot = (tr == 0) ? 0 : 1; /* tr=0 explicitly verifies boundary keys r=0 / r=p1 */
        int mis  = n - 1;
        element_random(msg);
        Ciphertext ctb, ctb_p, ctl, ctl_p; CiphertextR ctr, ctr_p;
        double t_ber, t_bep, t_ler, t_lep, t_rer, t_rep;
        double t_bd7, t_bd5, t_bd3, t_ld7, t_ld5, t_ld3, t_rd4;

        core_encrypt_mode(&ctb,   G, Pb.h, Pb.pp_h, Pb.Z, &ab_a, &ab_b, msg, rng, 0, &t_ber);
        core_encrypt_mode(&ctb_p, G, Pb.h, Pb.pp_h, Pb.Z, &ab_a, &ab_b, msg, rng, 1, &t_bep);
        core_encrypt_mode(&ctl,   G, Pl.h, Pl.pp_h, Pl.Z, &al_a, &al_b, msg, rng, 0, &t_ler);
        core_encrypt_mode(&ctl_p, G, Pl.h, Pl.pp_h, Pl.Z, &al_a, &al_b, msg, rng, 1, &t_lep);
        variantR_encrypt_mode(&ctr,   G, Pb.h, Pb.pp_h, Pb.Z, &ar_a, &ar_b, msg, rng, 0, &t_rer);
        variantR_encrypt_mode(&ctr_p, G, Pb.h, Pb.pp_h, Pb.Z, &ar_a, &ar_b, msg, rng, 1, &t_rep);

        core_decrypt_direct7(rec1, G, Pb.A[slot], Pb.B[slot], &ctb, kb_a[slot].r, kb_b[slot].r,
                             ab_a.Vhat[slot], ab_a.R[slot], ab_b.Vhat[slot], ab_b.R[slot], &t_bd7);
        core_decrypt_comb5(rec2, G, Pb.A[slot], Pb.B[slot], &ctb, kb_a[slot].r, kb_b[slot].r,
                           ab_a.Vhat[slot], ab_a.R[slot], ab_b.Vhat[slot], ab_b.R[slot], &t_bd5);
        core_decrypt_comb3(rec3, G, Pb.A[slot], Pb.B[slot], &ctb_p, kb_a[slot].r, kb_b[slot].r,
                           ab_a.Vhat[slot], ab_a.R[slot], ab_b.Vhat[slot], ab_b.R[slot], &t_bd3);
        if (element_cmp(rec1, msg) != 0 || element_cmp(rec2, msg) != 0 || element_cmp(rec3, msg) != 0) {
            fprintf(stderr, "FATAL B1P decrypt\n"); exit(1);
        }
        core_decrypt_comb3(rec_mis, G, Pb.A[mis], Pb.B[mis], &ctb, kb_a[mis].r, kb_b[mis].r,
                           ab_a.Vhat[mis], ab_a.R[mis], ab_b.Vhat[mis], ab_b.R[mis], NULL);
        if (element_cmp(rec_mis, msg) == 0) { fprintf(stderr, "FATAL mismatch\n"); exit(1); }

        core_decrypt_direct7(rec1, G, Pl.A[slot], Pl.B[slot], &ctl, kl_a[slot].r, kl_b[slot].r,
                             al_a.Vhat[slot], al_a.R[slot], al_b.Vhat[slot], al_b.R[slot], &t_ld7);
        core_decrypt_comb5(rec2, G, Pl.A[slot], Pl.B[slot], &ctl, kl_a[slot].r, kl_b[slot].r,
                           al_a.Vhat[slot], al_a.R[slot], al_b.Vhat[slot], al_b.R[slot], &t_ld5);
        core_decrypt_comb3(rec3, G, Pl.A[slot], Pl.B[slot], &ctl_p, kl_a[slot].r, kl_b[slot].r,
                           al_a.Vhat[slot], al_a.R[slot], al_b.Vhat[slot], al_b.R[slot], &t_ld3);
        if (element_cmp(rec1, msg) != 0 || element_cmp(rec2, msg) != 0 || element_cmp(rec3, msg) != 0) {
            fprintf(stderr, "FATAL LWW decrypt\n"); exit(1);
        }

        variantR_decrypt_comb4(rec3, G, Pb.A[slot], Pb.B[slot], &ctr_p, kb_a[slot].r, kb_b[slot].r,
                               ar_a.Vhat[slot], ar_a.R0[slot], ar_a.R1[slot],
                               ar_b.Vhat[slot], ar_b.R0[slot], ar_b.R1[slot], &t_rd4);
        if (element_cmp(rec3, msg) != 0) { fprintf(stderr, "FATAL VarR comb4 decrypt\n"); exit(1); }

        if (tr >= 0) {
            b_er[tr] = t_ber; b_ep[tr] = t_bep; l_er[tr] = t_ler; l_ep[tr] = t_lep;
            r_er[tr] = t_rer; r_ep[tr] = t_rep;
            b_d7[tr] = t_bd7; b_d5[tr] = t_bd5; b_d3[tr] = t_bd3;
            l_d7[tr] = t_ld7; l_d5[tr] = t_ld5; l_d3[tr] = t_ld3;
            r_d4[tr] = t_rd4;
        }
        ct_clear(&ctb); ct_clear(&ctb_p); ct_clear(&ctl); ct_clear(&ctl_p);
        ctR_clear(&ctr); ctR_clear(&ctr_p);
    }

    double m1, s1, m2, s2, m3, s3;
    fprintf(jf, "    \"endpoints\": {\n");
    fprintf(jf, "      \"n\": %d, \"warmup\": 1, \"trials\": %d,\n", n, trials);
    mean_std(b_er, trials, &m1, &s1); mean_std(l_er, trials, &m2, &s2); mean_std(r_er, trials, &m3, &s3);
    fprintf(jf, "      \"enc_raw_ms\": {\"B1P_mean\": %.3f, \"B1P_std\": %.3f, \"LWW_mean\": %.3f, \"LWW_std\": %.3f, \"VarR_mean\": %.3f, \"VarR_std\": %.3f},\n", m1, s1, m2, s2, m3, s3);
    mean_std(b_ep, trials, &m1, &s1); mean_std(l_ep, trials, &m2, &s2); mean_std(r_ep, trials, &m3, &s3);
    fprintf(jf, "      \"enc_pp_ms\":  {\"B1P_mean\": %.3f, \"B1P_std\": %.3f, \"LWW_mean\": %.3f, \"LWW_std\": %.3f, \"VarR_mean\": %.3f, \"VarR_std\": %.3f},\n", m1, s1, m2, s2, m3, s3);
    mean_std(b_d7, trials, &m1, &s1); mean_std(l_d7, trials, &m2, &s2);
    fprintf(jf, "      \"dec7_ms\":    {\"B1P_mean\": %.3f, \"B1P_std\": %.3f, \"LWW_mean\": %.3f, \"LWW_std\": %.3f},\n", m1, s1, m2, s2);
    mean_std(b_d5, trials, &m1, &s1); mean_std(l_d5, trials, &m2, &s2);
    fprintf(jf, "      \"dec5_ms\":    {\"B1P_mean\": %.3f, \"B1P_std\": %.3f, \"LWW_mean\": %.3f, \"LWW_std\": %.3f},\n", m1, s1, m2, s2);
    mean_std(b_d3, trials, &m1, &s1); mean_std(l_d3, trials, &m2, &s2); mean_std(r_d4, trials, &m3, &s3);
    fprintf(jf, "      \"dec3_vs_4_ms\": {\"B1P_3p_mean\": %.3f, \"B1P_3p_std\": %.3f, \"LWW_3p_mean\": %.3f, \"LWW_3p_std\": %.3f, \"VarR_4p_mean\": %.3f, \"VarR_4p_std\": %.3f},\n", m1, s1, m2, s2, m3, s3);
    fprintf(jf, "      \"all_3p_and_edge_verified\": true\n");
    fprintf(jf, "    }");

    element_clear(msg); element_clear(rec1); element_clear(rec2); element_clear(rec3); element_clear(rec_mis);
    agg_clear(&ab_a, n); agg_clear(&ab_b, n); agg_clear(&al_a, n); agg_clear(&al_b, n);
    aggR_clear(&ar_a, n); aggR_clear(&ar_b, n);
    for (int i = 0; i < n; i++) {
        userkey_clear(&kb_a[i], n); userkey_clear(&kb_b[i], n);
        userkey_clear(&kl_a[i], n); userkey_clear(&kl_b[i], n);
    }
    free(kb_a); free(kb_b); free(kl_a); free(kl_b); free(id_a); free(id_b);
    b1p_clear(&Pb); lww_clear(&Pl);
}

static void run_3072_core(FourPrimeGroup *G, gmp_randstate_t rng, FILE *jf) {
    int ns[3] = {4, 8, 16};
    fprintf(jf, "    \"core_3072\": [\n");
    for (int ni = 0; ni < 3; ni++) {
        int n = ns[ni];
        int trs = (n <= 8) ? 3 : 2;
        fprintf(stderr, "[3072] core n=%d (%d trials)...\n", n, trs);
        double bs[4], ls[4], bk[4], ba[4], la[4];
        B1PParams Pb; LWWParams Pl; int eD = 0;
        for (int tr = 0; tr < trs; tr++) {
            B1PParams tb; LWWParams tl;
            b1p_setup_mode(&tb, G, n, rng, 1, &bs[tr]);
            lww_setup_mode(&tl, G, n, rng, 1, &ls[tr]);
            eD = tb.pf.e_D;
            if (tr == trs - 1) { Pb = tb; Pl = tl; } else { b1p_clear(&tb); lww_clear(&tl); }
        }
        /* KeyGen trials */
        for (int tr = 0; tr < trs; tr++) {
            UserKey tk; keygen_rand(&tk, G, Pb.A, n, tr % n, rng, &bk[tr]); userkey_clear(&tk, n);
        }
        /* Fixtures for Aggregate */
        UserKey *kb = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        UserKey *kl = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        uint64_t *ids = (uint64_t *)malloc((size_t)n * sizeof(uint64_t));
        element_pp_t *ppb = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
        element_pp_t *ppl = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
        for (int i = 0; i < n; i++) { element_pp_init(ppb[i], Pb.A[i]); element_pp_init(ppl[i], Pl.A[i]); }
        mpz_t rtmp; mpz_init(rtmp);
        for (int i = 0; i < n; i++) {
            ids[i] = (uint64_t)(100 + i);
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kb[i], G, ppb, n, i, rtmp);
            rand_mod(rtmp, rng, G->Omega); keygen_with_r_pp(&kl[i], G, ppl, n, i, rtmp);
        }
        for (int i = 0; i < n; i++) { element_pp_clear(ppb[i]); element_pp_clear(ppl[i]); }
        free(ppb); free(ppl); mpz_clear(rtmp);

        for (int tr = 0; tr < trs; tr++) {
            AuthAgg a1, a2;
            b1p_aggregate(&a1, G, &Pb, kb, ids, &ba[tr]);
            lww_aggregate(&a2, G, &Pl, kl, ids, &la[tr]);
            agg_clear(&a1, n); agg_clear(&a2, n);
        }
        double mbs, sbs, mls, sls, mbk, sbk, mba, sba, mla, sla;
        mean_std(bs, trs, &mbs, &sbs); mean_std(ls, trs, &mls, &sls);
        mean_std(bk, trs, &mbk, &sbk);
        mean_std(ba, trs, &mba, &sba); mean_std(la, trs, &mla, &sla);

        fprintf(jf, "      {\"n\": %d, \"e_D\": %d, \"trials\": %d, \"LWW_elems\": %d, \"B1P_elems\": %d, "
                    "\"B1P_setup_mean\": %.3f, \"B1P_setup_std\": %.3f, \"LWW_setup_mean\": %.3f, \"LWW_setup_std\": %.3f, "
                    "\"keygen_mean\": %.3f, \"keygen_std\": %.3f, "
                    "\"B1P_agg_mean\": %.3f, \"B1P_agg_std\": %.3f, \"LWW_agg_mean\": %.3f, \"LWW_agg_std\": %.3f}%s\n",
                n, eD, trs, 2*n*n + 2*n, 4*n + 2*eD,
                mbs, sbs, mls, sls, mbk, sbk, mba, sba, mla, sla, (ni < 2) ? "," : "");

        for (int i = 0; i < n; i++) { userkey_clear(&kb[i], n); userkey_clear(&kl[i], n); }
        free(kb); free(kl); free(ids); b1p_clear(&Pb); lww_clear(&Pl);
    }
    fprintf(jf, "    ]");
}

static void run_setup_nopp_control(FourPrimeGroup *G, gmp_randstate_t rng, FILE *jf) {
    int n = 16, trs = 3;
    double bp_pp[4], lw_pp[4], bp_no[4], lw_no[4];
    fprintf(stderr, "[1024] Controlled Setup PP vs No-PP at n=%d (%d trials)...\n", n, trs);
    for (int tr = 0; tr < trs; tr++) {
        B1PParams tb; LWWParams tl;
        b1p_setup_mode(&tb, G, n, rng, 1, &bp_pp[tr]); b1p_clear(&tb);
        lww_setup_mode(&tl, G, n, rng, 1, &lw_pp[tr]); lww_clear(&tl);
        b1p_setup_mode(&tb, G, n, rng, 0, &bp_no[tr]); b1p_clear(&tb);
        lww_setup_mode(&tl, G, n, rng, 0, &lw_no[tr]); lww_clear(&tl);
    }
    double m1, s1, m2, s2, m3, s3, m4, s4;
    mean_std(bp_pp, trs, &m1, &s1); mean_std(lw_pp, trs, &m2, &s2);
    mean_std(bp_no, trs, &m3, &s3); mean_std(lw_no, trs, &m4, &s4);
    fprintf(jf, "    \"setup_nopp_control_n16\": {\n");
    fprintf(jf, "      \"trials\": %d,\n", trs);
    fprintf(jf, "      \"pp_B1P_mean\": %.3f, \"pp_B1P_std\": %.3f, \"pp_LWW_mean\": %.3f, \"pp_LWW_std\": %.3f, \"pp_speedup\": %.3f,\n",
            m1, s1, m2, s2, m2 / m1);
    fprintf(jf, "      \"nopp_B1P_mean\": %.3f, \"nopp_B1P_std\": %.3f, \"nopp_LWW_mean\": %.3f, \"nopp_LWW_std\": %.3f, \"nopp_speedup\": %.3f\n",
            m3, s3, m4, s4, m4 / m3);
    fprintf(jf, "    }");
}

int main(int argc, char **argv) {
    const char *out_path = (argc > 1) ? argv[1] : NULL;
    FILE *jf = out_path ? fopen(out_path, "w") : stdout;
    if (!jf) { perror("fopen"); return 1; }

    gmp_randstate_t rng;
    gmp_randinit_mt(rng);
    gmp_randseed_ui(rng, 20261228UL);

    fprintf(jf, "{\n");

    /* Suite 1: 1024-bit */
    {
        fprintf(stderr, "=== SUITE 1: 1024-bit (4x256) ===\n");
        FourPrimeGroup G; group_init(&G, 256, 20261226UL);
        fprintf(jf, "  \"suite_1024\": {\n");
        fprintf(jf, "    \"omega_bits\": %zu, \"bytes_G_uncomp\": %d, \"bytes_G_comp\": %d, \"bytes_GT\": %d, \"bytes_scalar\": %d,\n",
                G.omega_bits, G.bytes_G_uncomp, G.bytes_G_comp, G.bytes_GT, G.bytes_scalar);
        run_micro_stats(&G, rng, 15, jf); fprintf(jf, ",\n");
        run_endpoint_suite(&G, rng, 32, 10, jf); fprintf(jf, ",\n");
        run_setup_nopp_control(&G, rng, jf); fprintf(jf, "\n  },\n");
        group_clear(&G);
    }

    /* Suite 2: 2047-bit */
    {
        fprintf(stderr, "=== SUITE 2: 2047-bit (4x512) ===\n");
        FourPrimeGroup G; group_init(&G, 512, 20261226UL);
        fprintf(jf, "  \"suite_2047\": {\n");
        fprintf(jf, "    \"omega_bits\": %zu, \"bytes_G_uncomp\": %d, \"bytes_G_comp\": %d, \"bytes_GT\": %d, \"bytes_scalar\": %d,\n",
                G.omega_bits, G.bytes_G_uncomp, G.bytes_G_comp, G.bytes_GT, G.bytes_scalar);
        run_micro_stats(&G, rng, 8, jf); fprintf(jf, ",\n");
        run_endpoint_suite(&G, rng, 16, 5, jf); fprintf(jf, "\n  },\n");
        group_clear(&G);
    }

    /* Suite 3: 3072-bit (~128-bit NIST SP 800-57 factoring strength) */
    {
        fprintf(stderr, "=== SUITE 3: 3072-bit (4x768) ===\n");
        FourPrimeGroup G; group_init(&G, 768, 20261228UL);
        fprintf(stderr, "[3072] Group ready in %.1f ms | Omega=%zu bits | G=%d/%d B | GT=%d B\n",
                G.gen_ms, G.omega_bits, G.bytes_G_uncomp, G.bytes_G_comp, G.bytes_GT);
        fprintf(jf, "  \"suite_3072\": {\n");
        fprintf(jf, "    \"omega_bits\": %zu, \"bytes_G_uncomp\": %d, \"bytes_G_comp\": %d, \"bytes_GT\": %d, \"bytes_scalar\": %d, \"group_gen_ms\": %.3f,\n",
                G.omega_bits, G.bytes_G_uncomp, G.bytes_G_comp, G.bytes_GT, G.bytes_scalar, G.gen_ms);
        run_micro_stats(&G, rng, 5, jf); fprintf(jf, ",\n");
        run_3072_core(&G, rng, jf); fprintf(jf, ",\n");
        run_endpoint_suite(&G, rng, 8, 3, jf); fprintf(jf, "\n  }\n");
        group_clear(&G);
    }

    fprintf(jf, "}\n");
    if (out_path) fclose(jf);
    gmp_randclear(rng);
    fprintf(stderr, "[DONE] All 3 suites completed successfully!\n");
    return 0;
}
