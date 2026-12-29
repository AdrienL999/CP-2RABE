/*
 * Four-Prime Composite-Order Symmetric Bilinear Group Prototype & Fair Benchmark
 * Schemes:
 *   1) LWW (P=2) uncompressed core (same four-prime group)
 *   2) B1-P correlated-power compressed core (BP01-BP05)
 *   3) Variant-R double-zero-sharing comparison core
 *   4) Outer-layer cover-free multi-slot registration (C_reuse, C0, C1, LWW-LayerPair)
 *      with RB02 incremental delta verification & full-group Decrypt
 *   5) Rank-2 linear key-bundle zero-corruption public attack (RB08-RB11)
 *
 * Strictly uses PBC Type A1 over Omega = p1 * p2 * p3 * p4 (four distinct primes).
 * No prime-order substitution.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <gmp.h>
#include <pbc/pbc.h>

/* ---------------- High-resolution timer ---------------- */
static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
}

/* ---------------- Deterministic GMP RNG helpers ---------------- */
static void rand_prime_bits(mpz_t out, gmp_randstate_t rng, unsigned int bits) {
    mpz_urandomb(out, rng, bits);
    mpz_setbit(out, bits - 1);
    mpz_setbit(out, 0);
    mpz_nextprime(out, out);
    /* Ensure exact bit length if nextprime overflowed */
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
    mpz_t g;
    mpz_init(g);
    do {
        mpz_urandomm(out, rng, mod);
        if (mpz_cmp_ui(out, 0) == 0) continue;
        mpz_gcd(g, out, mod);
    } while (mpz_cmp_ui(g, 1) != 0);
    mpz_clear(g);
}

/* ---------------- Progression-free / doubling-free ternary set D ---------------- */
typedef struct {
    int n;
    int e_D;
    uint64_t d_max;
    uint64_t *D;
    uint64_t *E; /* sorted unique sums d_i + d_j (i != j) */
} PFSet;

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a;
    uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static int pfset_find_E(const PFSet *pf, uint64_t v) {
    int lo = 0, hi = pf->e_D - 1;
    while (lo <= hi) {
        int mid = lo + ((hi - lo) >> 1);
        if (pf->E[mid] == v) return mid;
        if (pf->E[mid] < v) lo = mid + 1;
        else hi = mid - 1;
    }
    return -1;
}

static void pfset_init(PFSet *pf, int n) {
    pf->n = n;
    int m = 0;
    int tmp = n - 1;
    while (tmp > 0) { m++; tmp >>= 1; }
    if (m == 0) m = 1;
    uint64_t pow3m = 1;
    for (int k = 0; k < m; k++) pow3m *= 3;
    uint64_t shift = (pow3m + 1) / 2;

    pf->D = (uint64_t *)malloc((size_t)n * sizeof(uint64_t));
    pf->d_max = 0;
    for (int i = 0; i < n; i++) {
        uint64_t val = 0, p3 = 1;
        for (int k = 0; k < m; k++) {
            if ((i >> k) & 1) val += p3;
            p3 *= 3;
        }
        pf->D[i] = val + shift;
        if (pf->D[i] > pf->d_max) pf->d_max = pf->D[i];
    }

    size_t max_pairs = (size_t)n * (size_t)(n - 1) / 2;
    uint64_t *raw = (uint64_t *)malloc((max_pairs > 0 ? max_pairs : 1) * sizeof(uint64_t));
    size_t cnt = 0;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            raw[cnt++] = pf->D[i] + pf->D[j];
        }
    }
    qsort(raw, cnt, sizeof(uint64_t), cmp_u64);
    pf->E = (uint64_t *)malloc((cnt > 0 ? cnt : 1) * sizeof(uint64_t));
    int uniq = 0;
    for (size_t k = 0; k < cnt; k++) {
        if (k == 0 || raw[k] != raw[k - 1]) {
            pf->E[uniq++] = raw[k];
        }
    }
    pf->e_D = uniq;
    free(raw);

    /* Assert doubling-free: 2*d_i not in D union E */
    for (int i = 0; i < n; i++) {
        uint64_t dbl = 2 * pf->D[i];
        if (pfset_find_E(pf, dbl) >= 0) {
            fprintf(stderr, "FATAL: 2*d_%d found in E!\n", i);
            exit(1);
        }
        for (int j = 0; j < n; j++) {
            if (pf->D[j] == dbl) {
                fprintf(stderr, "FATAL: 2*d_%d found in D!\n", i);
                exit(1);
            }
        }
    }
}

static void pfset_clear(PFSet *pf) {
    free(pf->D);
    free(pf->E);
}

/* ---------------- Four-prime group context ---------------- */
typedef struct {
    unsigned int pbits;
    mpz_t p[4];
    mpz_t Omega;
    mpz_t M[4]; /* Omega / p[k] */
    pbc_param_t param;
    pairing_t pairing;
    element_t g;     /* full-order generator */
    element_t gk[4]; /* independent generators of G1, G2, G3, G4 */
    element_t g14;   /* g1 * g4 */
    element_t g34;   /* g3 * g4 */
    element_t E1;    /* e(g1, g1) */
    element_pp_t pp_g1;
    element_pp_t pp_g3;
    element_pp_t pp_g4;
    element_pp_t pp_g14;
    element_pp_t pp_g34;
    int bytes_G_uncomp;
    int bytes_G_comp;
    int bytes_GT;
    int bytes_scalar;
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
            for (int j = 0; j < k; j++) {
                if (mpz_cmp(G->p[k], G->p[j]) == 0) dup = 1;
            }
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
    element_t tmp;
    element_init_G1(tmp, G->pairing);

    /* Find full-order generator g */
    int full_ok = 0;
    while (!full_ok) {
        element_random(G->g);
        full_ok = 1;
        for (int k = 0; k < 4; k++) {
            element_pow_mpz(tmp, G->g, G->M[k]);
            if (element_is1(tmp)) { full_ok = 0; break; }
        }
    }

    mpz_t uk, expk;
    mpz_init(uk);
    mpz_init(expk);
    for (int k = 0; k < 4; k++) {
        element_init_G1(G->gk[k], G->pairing);
        do {
            rand_mod(uk, rng, G->p[k]);
        } while (mpz_cmp_ui(uk, 0) == 0);
        mpz_mul(expk, G->M[k], uk);
        element_pow_mpz(G->gk[k], G->g, expk);
        /* Verify order exactly p_k */
        if (element_is1(G->gk[k])) { fprintf(stderr, "FATAL: gk[%d]==1\n", k); exit(1); }
        element_pow_mpz(tmp, G->gk[k], G->p[k]);
        if (!element_is1(tmp)) { fprintf(stderr, "FATAL: gk[%d]^p_k!=1\n", k); exit(1); }
    }
    mpz_clear(uk);
    mpz_clear(expk);
    element_clear(tmp);

    /* Verify orthogonality and non-degeneracy */
    element_t pt;
    element_init_GT(pt, G->pairing);
    for (int i = 0; i < 4; i++) {
        for (int j = i; j < 4; j++) {
            pairing_apply(pt, G->gk[i], G->gk[j], G->pairing);
            if (i == j) {
                if (element_is1(pt)) { fprintf(stderr, "FATAL: e(g%d,g%d)==1\n", i+1, j+1); exit(1); }
            } else {
                if (!element_is1(pt)) { fprintf(stderr, "FATAL: e(g%d,g%d)!=1\n", i+1, j+1); exit(1); }
            }
        }
    }
    element_clear(pt);

    element_init_G1(G->g14, G->pairing);
    element_mul(G->g14, G->gk[0], G->gk[3]);
    element_init_G1(G->g34, G->pairing);
    element_mul(G->g34, G->gk[2], G->gk[3]);
    element_init_GT(G->E1, G->pairing);
    pairing_apply(G->E1, G->gk[0], G->gk[0], G->pairing);

    element_pp_init(G->pp_g1, G->gk[0]);
    element_pp_init(G->pp_g3, G->gk[2]);
    element_pp_init(G->pp_g4, G->gk[3]);
    element_pp_init(G->pp_g14, G->g14);
    element_pp_init(G->pp_g34, G->g34);

    G->bytes_G_uncomp = element_length_in_bytes(G->g);
    G->bytes_G_comp = element_length_in_bytes_compressed(G->g);
    G->bytes_GT = element_length_in_bytes(G->E1);
    G->gen_ms = now_ms() - t0;

    gmp_randclear(rng);
}

static void group_clear(FourPrimeGroup *G) {
    element_clear(G->g);
    for (int k = 0; k < 4; k++) {
        element_clear(G->gk[k]);
        mpz_clear(G->p[k]);
        mpz_clear(G->M[k]);
    }
    element_clear(G->g14);
    element_clear(G->g34);
    element_clear(G->E1);
    element_pp_clear(G->pp_g1);
    element_pp_clear(G->pp_g3);
    element_pp_clear(G->pp_g4);
    element_pp_clear(G->pp_g14);
    element_pp_clear(G->pp_g34);
    mpz_clear(G->Omega);
    pairing_clear(G->pairing);
    pbc_param_clear(G->param);
}

/* ---------------- Helper: element_pow_u64 ---------------- */
static void elem_pow_u64(element_t out, element_t base, uint64_t x) {
    mpz_t mx;
    mpz_init_set_ui(mx, (unsigned long)x);
    element_pow_mpz(out, base, mx);
    mpz_clear(mx);
}

/* H((F0, F1), x) = F0 * F1^x */
static void eval_H(element_t out, element_t F0, element_t F1, uint64_t x, element_t scratch) {
    elem_pow_u64(scratch, F1, x);
    element_mul(out, F0, scratch);
}

/* ---------------- B1-P Core Structures ---------------- */
typedef struct {
    int n;
    PFSet pf;
    element_t h;
    element_t Z;
    element_t *A;     /* [n] */
    element_t *B;     /* [n] */
    element_t *U[2];  /* [2][n] */
    element_t *W[2];  /* [2][e_D] */
} B1PParams;

typedef struct {
    int n;
    element_t h;
    element_t Z;
    element_t *A;     /* [n] */
    element_t *B;     /* [n] */
    element_t *U[2];  /* [2][n] */
    element_t *J[2];  /* [2][n*n], diagonal unused */
} LWWParams;

typedef struct {
    int slot;
    mpz_t r;
    element_t T;
    element_t *V; /* [n], V[slot] unused */
} UserKey;

typedef struct {
    element_t That;
    element_t Q;
    element_t *Vhat; /* [n] */
    element_t *R;    /* [n] */
} AuthAgg;

typedef struct {
    element_t That;
    element_t Q0;
    element_t Q1;
    element_t *Vhat; /* [n] */
    element_t *R0;   /* [n] */
    element_t *R1;   /* [n] */
} AuthAggR;

typedef struct {
    element_t C1;
    element_t C2;
    element_t C3[2];
    element_t C4[2];
} Ciphertext;

typedef struct {
    element_t C1;
    element_t C2;
    element_t C3[2];
    element_t C4[2][2];
} CiphertextR;

static void b1p_setup(B1PParams *P, FourPrimeGroup *G, int n, gmp_randstate_t rng, double *ms_out) {
    double t0 = now_ms();
    P->n = n;
    pfset_init(&P->pf, n);

    mpz_t z, alpha, beta, b[2], ti, zv, prod, zeta, tau, gam, exp_u;
    mpz_inits(z, alpha, beta, b[0], b[1], ti, zv, prod, zeta, tau, gam, exp_u, NULL);

    rand_unit_mod(z, rng, G->Omega);
    rand_mod(alpha, rng, G->Omega);
    rand_mod(beta, rng, G->Omega);
    rand_mod(b[0], rng, G->Omega);
    rand_mod(b[1], rng, G->Omega);

    element_t Calpha, tmp1, tmp2;
    element_init_G1(Calpha, G->pairing);
    element_init_G1(tmp1, G->pairing);
    element_init_G1(tmp2, G->pairing);
    element_init_G1(P->h, G->pairing);
    element_init_GT(P->Z, G->pairing);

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
        rand_mod(zeta, rng, G->Omega);
        rand_mod(tau, rng, G->Omega);

        element_init_G1(P->A[i], G->pairing);
        element_pp_pow(tmp1, ti, G->pp_g1);
        element_pp_pow(tmp2, zeta, G->pp_g3);
        element_mul(P->A[i], tmp1, tmp2);

        element_init_G1(P->B[i], G->pairing);
        element_pow_mpz(tmp1, P->A[i], beta);
        element_pp_pow(tmp2, tau, G->pp_g34);
        element_mul(P->B[i], Calpha, tmp1);
        element_mul(P->B[i], P->B[i], tmp2);

        for (int c = 0; c < 2; c++) {
            element_init_G1(P->U[c][i], G->pairing);
            mpz_mul(prod, b[c], ti);
            mpz_mod(prod, prod, G->Omega);
            element_pp_pow(P->U[c][i], prod, G->pp_g14);
        }
    }

    for (int idx = 0; idx < P->pf.e_D; idx++) {
        mpz_powm_ui(zv, z, (unsigned long)P->pf.E[idx], G->Omega);
        for (int c = 0; c < 2; c++) {
            rand_mod(gam, rng, G->Omega);
            element_init_G1(P->W[c][idx], G->pairing);
            mpz_mul(prod, b[c], zv);
            mpz_mod(prod, prod, G->Omega);
            element_pp_pow(tmp1, prod, G->pp_g14);
            element_pp_pow(tmp2, gam, G->pp_g34);
            element_mul(P->W[c][idx], tmp1, tmp2);
        }
    }

    *ms_out = now_ms() - t0;

    element_clear(Calpha);
    element_clear(tmp1);
    element_clear(tmp2);
    mpz_clears(z, alpha, beta, b[0], b[1], ti, zv, prod, zeta, tau, gam, exp_u, NULL);
}

static void b1p_clear(B1PParams *P) {
    element_clear(P->h);
    element_clear(P->Z);
    for (int i = 0; i < P->n; i++) {
        element_clear(P->A[i]);
        element_clear(P->B[i]);
        element_clear(P->U[0][i]);
        element_clear(P->U[1][i]);
    }
    for (int idx = 0; idx < P->pf.e_D; idx++) {
        element_clear(P->W[0][idx]);
        element_clear(P->W[1][idx]);
    }
    free(P->A); free(P->B);
    free(P->U[0]); free(P->U[1]);
    free(P->W[0]); free(P->W[1]);
    pfset_clear(&P->pf);
}

static void lww_setup(LWWParams *P, FourPrimeGroup *G, int n, gmp_randstate_t rng, double *ms_out) {
    double t0 = now_ms();
    P->n = n;

    mpz_t alpha, beta, zeta, tau, gam, prod;
    mpz_inits(alpha, beta, zeta, tau, gam, prod, NULL);
    rand_mod(alpha, rng, G->Omega);
    rand_mod(beta, rng, G->Omega);

    mpz_t *t = (mpz_t *)malloc((size_t)n * sizeof(mpz_t));
    mpz_t *u[2];
    u[0] = (mpz_t *)malloc((size_t)n * sizeof(mpz_t));
    u[1] = (mpz_t *)malloc((size_t)n * sizeof(mpz_t));

    element_t Calpha, tmp1, tmp2;
    element_init_G1(Calpha, G->pairing);
    element_init_G1(tmp1, G->pairing);
    element_init_G1(tmp2, G->pairing);
    element_init_G1(P->h, G->pairing);
    element_init_GT(P->Z, G->pairing);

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
        rand_mod(zeta, rng, G->Omega);
        rand_mod(tau, rng, G->Omega);

        element_init_G1(P->A[i], G->pairing);
        element_pp_pow(tmp1, t[i], G->pp_g1);
        element_pp_pow(tmp2, zeta, G->pp_g3);
        element_mul(P->A[i], tmp1, tmp2);

        element_init_G1(P->B[i], G->pairing);
        element_pow_mpz(tmp1, P->A[i], beta);
        element_pp_pow(tmp2, tau, G->pp_g34);
        element_mul(P->B[i], Calpha, tmp1);
        element_mul(P->B[i], P->B[i], tmp2);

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
                mpz_mul(prod, u[c][j], t[i]);
                mpz_mod(prod, prod, G->Omega);
                element_pp_pow(tmp1, prod, G->pp_g14);
                element_pp_pow(tmp2, gam, G->pp_g34);
                element_mul(P->J[c][pos], tmp1, tmp2);
            }
        }
    }

    *ms_out = now_ms() - t0;

    for (int i = 0; i < n; i++) {
        mpz_clear(t[i]);
        mpz_clear(u[0][i]);
        mpz_clear(u[1][i]);
    }
    free(t); free(u[0]); free(u[1]);
    element_clear(Calpha);
    element_clear(tmp1);
    element_clear(tmp2);
    mpz_clears(alpha, beta, zeta, tau, gam, prod, NULL);
}

static void lww_clear(LWWParams *P) {
    element_clear(P->h);
    element_clear(P->Z);
    for (int i = 0; i < P->n; i++) {
        element_clear(P->A[i]);
        element_clear(P->B[i]);
        element_clear(P->U[0][i]);
        element_clear(P->U[1][i]);
        for (int j = 0; j < P->n; j++) {
            if (i == j) continue;
            size_t pos = (size_t)j * (size_t)P->n + (size_t)i;
            element_clear(P->J[0][pos]);
            element_clear(P->J[1][pos]);
        }
    }
    free(P->A); free(P->B);
    free(P->U[0]); free(P->U[1]);
    free(P->J[0]); free(P->J[1]);
}

/* ---------------- Common KeyGen ---------------- */
static void keygen_with_r(UserKey *K, FourPrimeGroup *G, element_t *A, int n, int slot, const mpz_t r_in) {
    K->slot = slot;
    mpz_init_set(K->r, r_in);
    element_init_G1(K->T, G->pairing);
    element_pow_mpz(K->T, G->gk[0], K->r);
    K->V = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int j = 0; j < n; j++) {
        if (j == slot) continue;
        element_init_G1(K->V[j], G->pairing);
        element_pow_mpz(K->V[j], A[j], K->r);
    }
}

/* Mathematically bit-for-bit identical keygen using precomputed pp_A[] for untimed test-row fixtures */
static void keygen_with_r_pp(UserKey *K, FourPrimeGroup *G, element_pp_t *pp_A, int n, int slot, const mpz_t r_in) {
    K->slot = slot;
    mpz_init_set(K->r, r_in);
    element_init_G1(K->T, G->pairing);
    element_pp_pow(K->T, K->r, G->pp_g1);
    K->V = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int j = 0; j < n; j++) {
        if (j == slot) continue;
        element_init_G1(K->V[j], G->pairing);
        element_pp_pow(K->V[j], K->r, pp_A[j]);
    }
}

static void keygen_rand_pp(UserKey *K, FourPrimeGroup *G, element_pp_t *pp_A, int n, int slot, gmp_randstate_t rng) {
    mpz_t r;
    mpz_init(r);
    rand_mod(r, rng, G->Omega);
    keygen_with_r_pp(K, G, pp_A, n, slot, r);
    mpz_clear(r);
}

static void keygen_rand(UserKey *K, FourPrimeGroup *G, element_t *A, int n, int slot, gmp_randstate_t rng, double *ms_out) {
    double t0 = now_ms();
    mpz_t r;
    mpz_init(r);
    rand_mod(r, rng, G->Omega);
    keygen_with_r(K, G, A, n, slot, r);
    mpz_clear(r);
    if (ms_out) *ms_out = now_ms() - t0;
}

static void userkey_clear(UserKey *K, int n) {
    mpz_clear(K->r);
    element_clear(K->T);
    for (int j = 0; j < n; j++) {
        if (j == K->slot) continue;
        element_clear(K->V[j]);
    }
    free(K->V);
}

/* ---------------- Aggregation ---------------- */
static void b1p_aggregate(AuthAgg *out, FourPrimeGroup *G, const B1PParams *P,
                          const UserKey *keys, const uint64_t *ids, double *ms_out) {
    double t0 = now_ms();
    int n = P->n;
    element_t tmp, scr;
    element_init_G1(tmp, G->pairing);
    element_init_G1(scr, G->pairing);

    element_init_G1(out->That, G->pairing);
    element_set1(out->That);
    element_init_G1(out->Q, G->pairing);
    element_set1(out->Q);

    for (int j = 0; j < n; j++) {
        element_mul(out->That, out->That, keys[j].T);
        eval_H(tmp, P->U[0][j], P->U[1][j], ids[j], scr);
        element_mul(out->Q, out->Q, tmp);
    }

    out->Vhat = (element_t *)malloc((size_t)n * sizeof(element_t));
    out->R = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int i = 0; i < n; i++) {
        element_init_G1(out->Vhat[i], G->pairing);
        element_set1(out->Vhat[i]);
        element_init_G1(out->R[i], G->pairing);
        element_set1(out->R[i]);
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            element_mul(out->Vhat[i], out->Vhat[i], keys[j].V[i]);
            int eidx = pfset_find_E(&P->pf, P->pf.D[i] + P->pf.D[j]);
            eval_H(tmp, P->W[0][eidx], P->W[1][eidx], ids[j], scr);
            element_mul(out->R[i], out->R[i], tmp);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(tmp);
    element_clear(scr);
}

static void lww_aggregate(AuthAgg *out, FourPrimeGroup *G, const LWWParams *P,
                          const UserKey *keys, const uint64_t *ids, double *ms_out) {
    double t0 = now_ms();
    int n = P->n;
    element_t tmp, scr;
    element_init_G1(tmp, G->pairing);
    element_init_G1(scr, G->pairing);

    element_init_G1(out->That, G->pairing);
    element_set1(out->That);
    element_init_G1(out->Q, G->pairing);
    element_set1(out->Q);

    for (int j = 0; j < n; j++) {
        element_mul(out->That, out->That, keys[j].T);
        eval_H(tmp, P->U[0][j], P->U[1][j], ids[j], scr);
        element_mul(out->Q, out->Q, tmp);
    }

    out->Vhat = (element_t *)malloc((size_t)n * sizeof(element_t));
    out->R = (element_t *)malloc((size_t)n * sizeof(element_t));
    for (int i = 0; i < n; i++) {
        element_init_G1(out->Vhat[i], G->pairing);
        element_set1(out->Vhat[i]);
        element_init_G1(out->R[i], G->pairing);
        element_set1(out->R[i]);
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            element_mul(out->Vhat[i], out->Vhat[i], keys[j].V[i]);
            size_t pos = (size_t)j * (size_t)n + (size_t)i;
            eval_H(tmp, P->J[0][pos], P->J[1][pos], ids[j], scr);
            element_mul(out->R[i], out->R[i], tmp);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(tmp);
    element_clear(scr);
}

static void variantR_aggregate(AuthAggR *out, FourPrimeGroup *G, const B1PParams *P,
                               const UserKey *keys, const uint64_t *ids, double *ms_out) {
    double t0 = now_ms();
    int n = P->n;
    element_t tmp;
    element_init_G1(tmp, G->pairing);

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
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(tmp);
}

static void agg_clear(AuthAgg *A, int n) {
    element_clear(A->That);
    element_clear(A->Q);
    for (int i = 0; i < n; i++) {
        element_clear(A->Vhat[i]);
        element_clear(A->R[i]);
    }
    free(A->Vhat);
    free(A->R);
}

static void aggR_clear(AuthAggR *A, int n) {
    element_clear(A->That);
    element_clear(A->Q0);
    element_clear(A->Q1);
    for (int i = 0; i < n; i++) {
        element_clear(A->Vhat[i]);
        element_clear(A->R0[i]);
        element_clear(A->R1[i]);
    }
    free(A->Vhat);
    free(A->R0);
    free(A->R1);
}

/* ---------------- Encrypt & Decrypt (B1-P / LWW identical) ---------------- */
static void core_encrypt(Ciphertext *ct, FourPrimeGroup *G, element_t h, element_t Z,
                         const AuthAgg *aa, const AuthAgg *bb, element_t msg,
                         gmp_randstate_t rng, double *ms_out) {
    double t0 = now_ms();
    mpz_t s, v, w, eta[2], lam[2], del[2], neg_s, neg_del;
    mpz_inits(s, v, w, eta[0], eta[1], lam[0], lam[1], del[0], del[1], neg_s, neg_del, NULL);

    rand_mod(s, rng, G->Omega);
    rand_mod(v, rng, G->Omega);
    rand_mod(w, rng, G->Omega);
    rand_mod(eta[0], rng, G->Omega);
    rand_mod(eta[1], rng, G->Omega);

    mpz_add(lam[0], s, v); mpz_mod(lam[0], lam[0], G->Omega);
    mpz_sub(lam[1], G->Omega, v); mpz_mod(lam[1], lam[1], G->Omega);
    mpz_set(del[0], w);
    mpz_sub(del[1], G->Omega, w); mpz_mod(del[1], del[1], G->Omega);
    mpz_sub(neg_s, G->Omega, s); mpz_mod(neg_s, neg_s, G->Omega);

    element_init_GT(ct->C1, G->pairing);
    element_t zpow;
    element_init_GT(zpow, G->pairing);
    element_pow_mpz(zpow, Z, s);
    element_mul(ct->C1, msg, zpow);
    element_clear(zpow);

    element_init_G1(ct->C2, G->pairing);
    element_pow_mpz(ct->C2, G->gk[0], s);

    const AuthAgg *aggs[2] = {aa, bb};
    element_t t1, t2, t3, t4;
    element_init_G1(t1, G->pairing);
    element_init_G1(t2, G->pairing);
    element_init_G1(t3, G->pairing);
    element_init_G1(t4, G->pairing);

    for (int u = 0; u < 2; u++) {
        element_init_G1(ct->C3[u], G->pairing);
        element_init_G1(ct->C4[u], G->pairing);

        element_pow_mpz(t1, h, lam[u]);
        element_pow_mpz(t2, aggs[u]->That, neg_s);
        element_pow_mpz(t3, aggs[u]->Q, del[u]);
        element_pow_mpz(t4, G->gk[3], eta[u]);

        element_mul(ct->C3[u], t1, t2);
        element_mul(ct->C3[u], ct->C3[u], t3);
        element_mul(ct->C3[u], ct->C3[u], t4);

        mpz_sub(neg_del, G->Omega, del[u]); mpz_mod(neg_del, neg_del, G->Omega);
        element_pow_mpz(ct->C4[u], G->gk[0], neg_del);
    }

    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(t1); element_clear(t2); element_clear(t3); element_clear(t4);
    mpz_clears(s, v, w, eta[0], eta[1], lam[0], lam[1], del[0], del[1], neg_s, neg_del, NULL);
}

static void core_decrypt_direct7(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                                 const Ciphertext *ct,
                                 const mpz_t ra, const mpz_t rb,
                                 element_t Vha, element_t Ra, element_t Vhb, element_t Rb,
                                 double *ms_out) {
    double t0 = now_ms();
    element_t p1, p2, p3, D[2], denom, act, prod;
    element_init_GT(p1, G->pairing);
    element_init_GT(p2, G->pairing);
    element_init_GT(p3, G->pairing);
    element_init_GT(D[0], G->pairing);
    element_init_GT(D[1], G->pairing);
    element_init_GT(denom, G->pairing);
    element_init_G1(act, G->pairing);
    element_init_G1(prod, G->pairing);

    mpz_srcptr rs[2] = {ra, rb};
    element_ptr Vhs[2] = {Vha, Vhb};
    element_ptr Rs[2]  = {Ra, Rb};

    for (int u = 0; u < 2; u++) {
        pairing_apply(p1, ct->C3[u], Ai, G->pairing);
        element_pow_mpz(act, Ai, (mpz_ptr)rs[u]);
        element_mul(prod, Vhs[u], act);
        pairing_apply(p2, ct->C2, prod, G->pairing);
        pairing_apply(p3, ct->C4[u], Rs[u], G->pairing);
        element_mul(D[u], p1, p2);
        element_mul(D[u], D[u], p3);
    }
    pairing_apply(denom, ct->C2, Bi, G->pairing);
    element_mul(out, ct->C1, D[0]);
    element_mul(out, out, D[1]);
    element_div(out, out, denom);

    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(p1); element_clear(p2); element_clear(p3);
    element_clear(D[0]); element_clear(D[1]); element_clear(denom);
    element_clear(act); element_clear(prod);
}

static void core_decrypt_comb5(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                               const Ciphertext *ct,
                               const mpz_t ra, const mpz_t rb,
                               element_t Vha, element_t Ra, element_t Vhb, element_t Rb,
                               double *ms_out) {
    double t0 = now_ms();
    element_t p1, p2, p3, p4, p5, M, act, Binv;
    element_init_GT(p1, G->pairing);
    element_init_GT(p2, G->pairing);
    element_init_GT(p3, G->pairing);
    element_init_GT(p4, G->pairing);
    element_init_GT(p5, G->pairing);
    element_init_G1(M, G->pairing);
    element_init_G1(act, G->pairing);
    element_init_G1(Binv, G->pairing);

    mpz_t rsum;
    mpz_init(rsum);
    mpz_add(rsum, ra, rb);
    mpz_mod(rsum, rsum, G->Omega);

    element_pow_mpz(act, Ai, rsum);
    element_invert(Binv, Bi);
    element_mul(M, Vha, Vhb);
    element_mul(M, M, act);
    element_mul(M, M, Binv);

    pairing_apply(p1, ct->C3[0], Ai, G->pairing);
    pairing_apply(p2, ct->C3[1], Ai, G->pairing);
    pairing_apply(p3, ct->C4[0], Ra, G->pairing);
    pairing_apply(p4, ct->C4[1], Rb, G->pairing);
    pairing_apply(p5, ct->C2, M, G->pairing);

    element_mul(out, ct->C1, p1);
    element_mul(out, out, p2);
    element_mul(out, out, p3);
    element_mul(out, out, p4);
    element_mul(out, out, p5);

    if (ms_out) *ms_out = now_ms() - t0;
    mpz_clear(rsum);
    element_clear(p1); element_clear(p2); element_clear(p3);
    element_clear(p4); element_clear(p5);
    element_clear(M); element_clear(act); element_clear(Binv);
}

/* Variant-R Encrypt / Decrypt (9 direct, 7 combined) */
static void variantR_encrypt(CiphertextR *ct, FourPrimeGroup *G, element_t h, element_t Z,
                             const AuthAggR *aa, const AuthAggR *bb, element_t msg,
                             gmp_randstate_t rng, double *ms_out) {
    double t0 = now_ms();
    mpz_t s, v, w[2], eta[2], lam[2], del[2][2], neg_s, neg_del;
    mpz_inits(s, v, w[0], w[1], eta[0], eta[1], lam[0], lam[1],
              del[0][0], del[0][1], del[1][0], del[1][1], neg_s, neg_del, NULL);

    rand_mod(s, rng, G->Omega);
    rand_mod(v, rng, G->Omega);
    rand_mod(w[0], rng, G->Omega);
    rand_mod(w[1], rng, G->Omega);
    rand_mod(eta[0], rng, G->Omega);
    rand_mod(eta[1], rng, G->Omega);

    mpz_add(lam[0], s, v); mpz_mod(lam[0], lam[0], G->Omega);
    mpz_sub(lam[1], G->Omega, v); mpz_mod(lam[1], lam[1], G->Omega);
    for (int c = 0; c < 2; c++) {
        mpz_set(del[0][c], w[c]);
        mpz_sub(del[1][c], G->Omega, w[c]); mpz_mod(del[1][c], del[1][c], G->Omega);
    }
    mpz_sub(neg_s, G->Omega, s); mpz_mod(neg_s, neg_s, G->Omega);

    element_init_GT(ct->C1, G->pairing);
    element_t zpow;
    element_init_GT(zpow, G->pairing);
    element_pow_mpz(zpow, Z, s);
    element_mul(ct->C1, msg, zpow);
    element_clear(zpow);

    element_init_G1(ct->C2, G->pairing);
    element_pow_mpz(ct->C2, G->gk[0], s);

    const AuthAggR *aggs[2] = {aa, bb};
    element_t t1, t2, t3, t4, t5;
    element_init_G1(t1, G->pairing); element_init_G1(t2, G->pairing);
    element_init_G1(t3, G->pairing); element_init_G1(t4, G->pairing);
    element_init_G1(t5, G->pairing);

    for (int u = 0; u < 2; u++) {
        element_init_G1(ct->C3[u], G->pairing);
        element_pow_mpz(t1, h, lam[u]);
        element_pow_mpz(t2, aggs[u]->That, neg_s);
        element_pow_mpz(t3, aggs[u]->Q0, del[u][0]);
        element_pow_mpz(t4, aggs[u]->Q1, del[u][1]);
        element_pow_mpz(t5, G->gk[3], eta[u]);

        element_mul(ct->C3[u], t1, t2);
        element_mul(ct->C3[u], ct->C3[u], t3);
        element_mul(ct->C3[u], ct->C3[u], t4);
        element_mul(ct->C3[u], ct->C3[u], t5);

        for (int c = 0; c < 2; c++) {
            element_init_G1(ct->C4[u][c], G->pairing);
            mpz_sub(neg_del, G->Omega, del[u][c]); mpz_mod(neg_del, neg_del, G->Omega);
            element_pow_mpz(ct->C4[u][c], G->gk[0], neg_del);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(t1); element_clear(t2); element_clear(t3); element_clear(t4); element_clear(t5);
    mpz_clears(s, v, w[0], w[1], eta[0], eta[1], lam[0], lam[1],
               del[0][0], del[0][1], del[1][0], del[1][1], neg_s, neg_del, NULL);
}

static void variantR_decrypt_direct9(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                                     const CiphertextR *ct, const mpz_t ra, const mpz_t rb,
                                     element_t Vha, element_t Ra0, element_t Ra1,
                                     element_t Vhb, element_t Rb0, element_t Rb1,
                                     double *ms_out) {
    double t0 = now_ms();
    element_t p1, p2, p3, p4, D[2], denom, act, prod;
    element_init_GT(p1, G->pairing); element_init_GT(p2, G->pairing);
    element_init_GT(p3, G->pairing); element_init_GT(p4, G->pairing);
    element_init_GT(D[0], G->pairing); element_init_GT(D[1], G->pairing);
    element_init_GT(denom, G->pairing);
    element_init_G1(act, G->pairing); element_init_G1(prod, G->pairing);

    mpz_srcptr rs[2] = {ra, rb};
    element_ptr Vhs[2] = {Vha, Vhb};
    element_ptr R0s[2] = {Ra0, Rb0};
    element_ptr R1s[2] = {Ra1, Rb1};

    for (int u = 0; u < 2; u++) {
        pairing_apply(p1, ct->C3[u], Ai, G->pairing);
        element_pow_mpz(act, Ai, (mpz_ptr)rs[u]);
        element_mul(prod, Vhs[u], act);
        pairing_apply(p2, ct->C2, prod, G->pairing);
        pairing_apply(p3, ct->C4[u][0], R0s[u], G->pairing);
        pairing_apply(p4, ct->C4[u][1], R1s[u], G->pairing);
        element_mul(D[u], p1, p2);
        element_mul(D[u], D[u], p3);
        element_mul(D[u], D[u], p4);
    }
    pairing_apply(denom, ct->C2, Bi, G->pairing);
    element_mul(out, ct->C1, D[0]);
    element_mul(out, out, D[1]);
    element_div(out, out, denom);
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(p1); element_clear(p2); element_clear(p3); element_clear(p4);
    element_clear(D[0]); element_clear(D[1]); element_clear(denom);
    element_clear(act); element_clear(prod);
}

static void variantR_decrypt_comb7(element_t out, FourPrimeGroup *G, element_t Ai, element_t Bi,
                                   const CiphertextR *ct, const mpz_t ra, const mpz_t rb,
                                   element_t Vha, element_t Ra0, element_t Ra1,
                                   element_t Vhb, element_t Rb0, element_t Rb1,
                                   double *ms_out) {
    double t0 = now_ms();
    element_t p[7], M, act, Binv;
    for (int k = 0; k < 7; k++) element_init_GT(p[k], G->pairing);
    element_init_G1(M, G->pairing); element_init_G1(act, G->pairing); element_init_G1(Binv, G->pairing);

    mpz_t rsum; mpz_init(rsum);
    mpz_add(rsum, ra, rb); mpz_mod(rsum, rsum, G->Omega);

    element_pow_mpz(act, Ai, rsum);
    element_invert(Binv, Bi);
    element_mul(M, Vha, Vhb);
    element_mul(M, M, act);
    element_mul(M, M, Binv);

    pairing_apply(p[0], ct->C3[0], Ai, G->pairing);
    pairing_apply(p[1], ct->C3[1], Ai, G->pairing);
    pairing_apply(p[2], ct->C4[0][0], Ra0, G->pairing);
    pairing_apply(p[3], ct->C4[0][1], Ra1, G->pairing);
    pairing_apply(p[4], ct->C4[1][0], Rb0, G->pairing);
    pairing_apply(p[5], ct->C4[1][1], Rb1, G->pairing);
    pairing_apply(p[6], ct->C2, M, G->pairing);

    element_set(out, ct->C1);
    for (int k = 0; k < 7; k++) element_mul(out, out, p[k]);

    if (ms_out) *ms_out = now_ms() - t0;
    mpz_clear(rsum);
    for (int k = 0; k < 7; k++) element_clear(p[k]);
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

/* ---------------- Outer-Layer Real Execution & Rank-2 Zero-Corruption Attack ---------------- */
static void cover_free_slots(int x, int q, int *out_slots) {
    int a = x / q;
    int b = x % q;
    for (int t = 0; t < q; t++) {
        out_slots[t] = q * t + ((a * t + b) % q);
    }
    /* Sort ascending */
    for (int i = 0; i < q; i++) {
        for (int j = i + 1; j < q; j++) {
            if (out_slots[j] < out_slots[i]) {
                int tmp = out_slots[i]; out_slots[i] = out_slots[j]; out_slots[j] = tmp;
            }
        }
    }
}

/* Compute default Q^0_u, R^0_{i,u} per DM07/RB02 */
static void b1p_default_cache(element_t Q0, element_t *R0, FourPrimeGroup *G, const B1PParams *P, uint64_t chi, double *ms_out) {
    double t0 = now_ms();
    int N = P->n;
    element_t su0, su1, sw0, sw1, tmp;
    element_init_G1(su0, G->pairing); element_init_G1(su1, G->pairing);
    element_init_G1(sw0, G->pairing); element_init_G1(sw1, G->pairing);
    element_init_G1(tmp, G->pairing);

    element_set1(su0); element_set1(su1);
    for (int j = 0; j < N; j++) {
        element_mul(su0, su0, P->U[0][j]);
        element_mul(su1, su1, P->U[1][j]);
    }
    eval_H(Q0, su0, su1, chi, tmp);

    for (int i = 0; i < N; i++) {
        element_set1(sw0); element_set1(sw1);
        for (int j = 0; j < N; j++) {
            if (j == i) continue;
            int eidx = pfset_find_E(&P->pf, P->pf.D[i] + P->pf.D[j]);
            element_mul(sw0, sw0, P->W[0][eidx]);
            element_mul(sw1, sw1, P->W[1][eidx]);
        }
        eval_H(R0[i], sw0, sw1, chi, tmp);
    }
    if (ms_out) *ms_out = now_ms() - t0;
    element_clear(su0); element_clear(su1); element_clear(sw0); element_clear(sw1); element_clear(tmp);
}

/* Compute RB02 aggregate directly from default cache + active real slots S */
static void b1p_rb02_block(AuthAgg *out, FourPrimeGroup *G, const B1PParams *P,
                           element_t Q0, element_t *R0, uint64_t chi,
                           const int *S_slots, const UserKey *S_keys, const uint64_t *S_ids, int S_len,
                           double *ms_out) {
    double t0 = now_ms();
    int N = P->n;
    element_t tmp;
    element_init_G1(tmp, G->pairing);
    mpz_t diff;
    mpz_init(diff);

    element_init_G1(out->That, G->pairing); element_set1(out->That);
    element_init_G1(out->Q, G->pairing);    element_set(out->Q, Q0);
    out->Vhat = (element_t *)malloc((size_t)N * sizeof(element_t));
    out->R    = (element_t *)malloc((size_t)N * sizeof(element_t));
    for (int i = 0; i < N; i++) {
        element_init_G1(out->Vhat[i], G->pairing); element_set1(out->Vhat[i]);
        element_init_G1(out->R[i], G->pairing);    element_set(out->R[i], R0[i]);
    }

    for (int m = 0; m < S_len; m++) {
        int j = S_slots[m];
        /* Signed small exponent: chi > x_j always (DM05), so compute F^(chi - x_j) then invert! */
        uint64_t abs_diff = (chi >= S_ids[m]) ? (chi - S_ids[m]) : (S_ids[m] - chi);
        int neg = (chi > S_ids[m]);

        element_mul(out->That, out->That, S_keys[m].T);
        elem_pow_u64(tmp, P->U[1][j], abs_diff);
        if (neg) element_invert(tmp, tmp);
        element_mul(out->Q, out->Q, tmp);

        for (int i = 0; i < N; i++) {
            if (i == j) continue;
            element_mul(out->Vhat[i], out->Vhat[i], S_keys[m].V[i]);
            int eidx = pfset_find_E(&P->pf, P->pf.D[i] + P->pf.D[j]);
            elem_pow_u64(tmp, P->W[1][eidx], abs_diff);
            if (neg) element_invert(tmp, tmp);
            element_mul(out->R[i], out->R[i], tmp);
        }
    }
    if (ms_out) *ms_out = now_ms() - t0;
    mpz_clear(diff);
    element_clear(tmp);
}

/* Real four-prime Rank-2 zero-corruption attack verification (RB08-RB11) */
static void run_rank2_real_attack(FourPrimeGroup *G, gmp_randstate_t rng, FILE *jf) {
    /* L=2, h=2, q=5, N=25, w=5, ell_id=4, chi_a=16, chi_b=17 */
    int q = 5, N = 25, w = 5;
    uint64_t chi[2] = {16, 17};
    double setup_ms = 0.0;
    B1PParams P;
    b1p_setup(&P, G, N, rng, &setup_ms);

    /* Generate 4 Rank-2 bundles: a:[1, 6], b:[6, 2] */
    int reg_ids[2][2] = {{1, 6}, {6, 2}};
    int slots[2][2][5];
    mpz_t s0[2][2], s1[2][2], r_slot[2][2][5];
    /* Public rank-2 token for row j: for j=i_m, store two allowed cross terms E_{j,a}, E_{j,b} */
    element_t tok_E[2][2][25][2];
    int tok_pos[2][2][25][2];
    UserKey expanded_keys[2][2][5];

    double keygen_rank2_ms = 0.0;
    for (int u = 0; u < 2; u++) {
        for (int idx = 0; idx < 2; idx++) {
            double tk0 = now_ms();
            cover_free_slots(reg_ids[u][idx], q, slots[u][idx]);
            mpz_init(s0[u][idx]); rand_mod(s0[u][idx], rng, G->Omega);
            mpz_init(s1[u][idx]); rand_mod(s1[u][idx], rng, G->Omega);
            for (int t = 0; t < w; t++) {
                mpz_init(r_slot[u][idx][t]);
                mpz_mul_ui(r_slot[u][idx][t], s1[u][idx], (unsigned long)t);
                mpz_add(r_slot[u][idx][t], r_slot[u][idx][t], s0[u][idx]);
                mpz_mod(r_slot[u][idx][t], r_slot[u][idx][t], G->Omega);
            }
            for (int j = 0; j < N; j++) {
                int omit = -1;
                for (int t = 0; t < w; t++) if (slots[u][idx][t] == j) { omit = t; break; }
                element_init_G1(tok_E[u][idx][j][0], G->pairing);
                element_init_G1(tok_E[u][idx][j][1], G->pairing);
                if (omit < 0) {
                    tok_pos[u][idx][j][0] = -1; tok_pos[u][idx][j][1] = -1;
                    element_pow_mpz(tok_E[u][idx][j][0], P.A[j], s0[u][idx]);
                    element_pow_mpz(tok_E[u][idx][j][1], P.A[j], s1[u][idx]);
                } else {
                    int a_p = (omit == 0) ? 1 : 0;
                    int b_p = (omit <= 1) ? 2 : 1;
                    tok_pos[u][idx][j][0] = a_p;
                    tok_pos[u][idx][j][1] = b_p;
                    element_pow_mpz(tok_E[u][idx][j][0], P.A[j], r_slot[u][idx][a_p]);
                    element_pow_mpz(tok_E[u][idx][j][1], P.A[j], r_slot[u][idx][b_p]);
                }
            }
            if (u == 0 && idx == 0) keygen_rank2_ms = now_ms() - tk0;
            for (int t = 0; t < w; t++) {
                keygen_with_r(&expanded_keys[u][idx][t], G, P.A, N, slots[u][idx][t], r_slot[u][idx][t]);
            }
        }
    }

    /* Build Layer-1 rows (both users registered at each authority) with RB02 and verify == full BP03 */
    element_t Q0[2];
    element_t *R0[2];
    AuthAgg agg_rb02[2], agg_full[2];
    int owner_idx[2][25]; /* -1 dummy, 0 first user, 1 second user */
    int owner_t[2][25];
    int rb02_matches = 1;

    for (int u = 0; u < 2; u++) {
        element_init_G1(Q0[u], G->pairing);
        R0[u] = (element_t *)malloc((size_t)N * sizeof(element_t));
        for (int i = 0; i < N; i++) element_init_G1(R0[u][i], G->pairing);
        b1p_default_cache(Q0[u], R0[u], G, &P, chi[u], NULL);

        for (int i = 0; i < N; i++) { owner_idx[u][i] = -1; owner_t[u][i] = -1; }
        int S_slots[25], S_len = 0;
        UserKey S_keys[25];
        uint64_t S_ids[25];
        UserKey full_row_keys[25];
        uint64_t full_row_ids[25];
        mpz_t zero; mpz_init_set_ui(zero, 0);

        for (int idx = 0; idx < 2; idx++) {
            for (int t = 0; t < w; t++) {
                int sl = slots[u][idx][t];
                if (owner_idx[u][sl] == -1) {
                    owner_idx[u][sl] = idx;
                    owner_t[u][sl] = t;
                    S_slots[S_len] = sl;
                    S_keys[S_len] = expanded_keys[u][idx][t]; /* shallow copy for read */
                    S_ids[S_len] = (uint64_t)reg_ids[u][idx];
                    S_len++;
                }
            }
        }
        b1p_rb02_block(&agg_rb02[u], G, &P, Q0[u], R0[u], chi[u], S_slots, S_keys, S_ids, S_len, NULL);

        for (int i = 0; i < N; i++) {
            if (owner_idx[u][i] >= 0) {
                full_row_ids[i] = (uint64_t)reg_ids[u][owner_idx[u][i]];
                keygen_with_r(&full_row_keys[i], G, P.A, N, i, r_slot[u][owner_idx[u][i]][owner_t[u][i]]);
            } else {
                full_row_ids[i] = chi[u];
                keygen_with_r(&full_row_keys[i], G, P.A, N, i, zero);
            }
        }
        b1p_aggregate(&agg_full[u], G, &P, full_row_keys, full_row_ids, NULL);

        if (element_cmp(agg_rb02[u].That, agg_full[u].That) != 0 ||
            element_cmp(agg_rb02[u].Q, agg_full[u].Q) != 0) rb02_matches = 0;
        for (int i = 0; i < N; i++) {
            if (element_cmp(agg_rb02[u].Vhat[i], agg_full[u].Vhat[i]) != 0 ||
                element_cmp(agg_rb02[u].R[i], agg_full[u].R[i]) != 0) rb02_matches = 0;
            userkey_clear(&full_row_keys[i], N);
        }
        mpz_clear(zero);
    }

    if (!rb02_matches) { fprintf(stderr, "FATAL: RB02 != full BP03!\n"); exit(1); }

    /* Encrypt random message mu for Layer (1, 1) */
    element_t msg, rec;
    element_init_GT(msg, G->pairing); element_random(msg);
    element_init_GT(rec, G->pairing);
    Ciphertext ct;
    core_encrypt(&ct, G, P.h, P.Z, &agg_rb02[0], &agg_rb02[1], msg, rng, NULL);

    /* Zero-corruption public attack on every common first-claimed slot of identity 6 (a: idx=1, b: idx=0) */
    int attack_slots = 0, attack_success = 0;
    double attack_total_ms = 0.0;
    mpz_t diff, inv, la, lb;
    mpz_inits(diff, inv, la, lb, NULL);
    element_t F[2], t1, t2, p1, p2, p3, D[2], denom, prod;
    element_init_G1(F[0], G->pairing); element_init_G1(F[1], G->pairing);
    element_init_G1(t1, G->pairing); element_init_G1(t2, G->pairing); element_init_G1(prod, G->pairing);
    element_init_GT(p1, G->pairing); element_init_GT(p2, G->pairing); element_init_GT(p3, G->pairing);
    element_init_GT(D[0], G->pairing); element_init_GT(D[1], G->pairing); element_init_GT(denom, G->pairing);

    for (int i = 0; i < N; i++) {
        if (owner_idx[0][i] == 1 && owner_idx[1][i] == 0) { /* id 6 on both sides */
            attack_slots++;
            double ta0 = now_ms();
            int idxs[2] = {1, 0};
            for (int u = 0; u < 2; u++) {
                int m = owner_t[u][i];
                int a_p = tok_pos[u][idxs[u]][i][0];
                int b_p = tok_pos[u][idxs[u]][i][1];
                mpz_set_si(diff, (long)(b_p - a_p));
                mpz_mod(diff, diff, G->Omega);
                if (!mpz_invert(inv, diff, G->Omega)) { fprintf(stderr, "FATAL: inv failed\n"); exit(1); }
                mpz_set_si(la, (long)(b_p - m)); mpz_mul(la, la, inv); mpz_mod(la, la, G->Omega);
                mpz_set_si(lb, (long)(m - a_p)); mpz_mul(lb, lb, inv); mpz_mod(lb, lb, G->Omega);
                /* RB08: public group ops only! */
                element_pow_mpz(t1, tok_E[u][idxs[u]][i][0], la);
                element_pow_mpz(t2, tok_E[u][idxs[u]][i][1], lb);
                element_mul(F[u], t1, t2);
            }
            /* RB10: bare decode using F[0], F[1] (zero secret scalars!) */
            for (int u = 0; u < 2; u++) {
                pairing_apply(p1, ct.C3[u], P.A[i], G->pairing);
                element_mul(prod, agg_rb02[u].Vhat[i], F[u]);
                pairing_apply(p2, ct.C2, prod, G->pairing);
                pairing_apply(p3, ct.C4[u], agg_rb02[u].R[i], G->pairing);
                element_mul(D[u], p1, p2);
                element_mul(D[u], D[u], p3);
            }
            pairing_apply(denom, ct.C2, P.B[i], G->pairing);
            element_mul(rec, ct.C1, D[0]);
            element_mul(rec, rec, D[1]);
            element_div(rec, rec, denom);
            attack_total_ms += (now_ms() - ta0);
            if (element_cmp(rec, msg) == 0) attack_success++;
        }
    }

    if (attack_slots == 0 || attack_success != attack_slots) {
        fprintf(stderr, "FATAL: Rank-2 real-group attack check failed (%d/%d)\n", attack_success, attack_slots);
        exit(1);
    }

    fprintf(jf, "  \"rank2_real_attack\": {\n");
    fprintf(jf, "    \"L\": 2, \"h\": 2, \"q\": 5, \"N\": 25, \"w\": 5,\n");
    fprintf(jf, "    \"rb02_equals_bp03_full_group\": true,\n");
    fprintf(jf, "    \"common_first_claimed_slots\": %d,\n", attack_slots);
    fprintf(jf, "    \"zero_corruption_recoveries\": %d,\n", attack_success);
    fprintf(jf, "    \"mean_attack_ms\": %.3f,\n", attack_total_ms / attack_slots);
    fprintf(jf, "    \"rank2_keygen_ms\": %.3f\n", keygen_rank2_ms);
    fprintf(jf, "  }");

    element_clear(F[0]); element_clear(F[1]); element_clear(t1); element_clear(t2); element_clear(prod);
    element_clear(p1); element_clear(p2); element_clear(p3);
    element_clear(D[0]); element_clear(D[1]); element_clear(denom);
    mpz_clears(diff, inv, la, lb, NULL);
    ct_clear(&ct); element_clear(msg); element_clear(rec);
    for (int u = 0; u < 2; u++) {
        agg_clear(&agg_rb02[u], N); agg_clear(&agg_full[u], N);
        element_clear(Q0[u]);
        for (int i = 0; i < N; i++) element_clear(R0[u][i]);
        free(R0[u]);
        for (int idx = 0; idx < 2; idx++) {
            mpz_clear(s0[u][idx]); mpz_clear(s1[u][idx]);
            for (int t = 0; t < w; t++) {
                mpz_clear(r_slot[u][idx][t]);
                userkey_clear(&expanded_keys[u][idx][t], N);
            }
            for (int j = 0; j < N; j++) {
                element_clear(tok_E[u][idx][j][0]);
                element_clear(tok_E[u][idx][j][1]);
            }
        }
    }
    b1p_clear(&P);
}

/* Outer-layer real four-prime timing at L=4, h=3, q=11, N=121, w=11 */
static void run_outer_real_bench(FourPrimeGroup *G, gmp_randstate_t rng, FILE *jf) {
    int L = 4, h = 3, q = 11, N = 121, w = 11;
    uint64_t chi[2] = {16, 17};

    double b1p_setup_ms = 0.0, lww_setup_ms = 0.0;
    B1PParams Pb;
    b1p_setup(&Pb, G, N, rng, &b1p_setup_ms);

    /* Also time LWW Setup at N=121 for exact real apples-to-apples comparison */
    LWWParams Pl;
    lww_setup(&Pl, G, N, rng, &lww_setup_ms);

    /* Default caches for authority a & b */
    double cache_ms_a = 0.0, cache_ms_b = 0.0;
    element_t Q0[2];
    element_t *R0[2];
    for (int u = 0; u < 2; u++) {
        element_init_G1(Q0[u], G->pairing);
        R0[u] = (element_t *)malloc((size_t)N * sizeof(element_t));
        for (int i = 0; i < N; i++) element_init_G1(R0[u][i], G->pairing);
    }
    b1p_default_cache(Q0[0], R0[0], G, &Pb, chi[0], &cache_ms_a);
    b1p_default_cache(Q0[1], R0[1], G, &Pb, chi[1], &cache_ms_b);

    /* Generate 4 real C1 bundles per authority (w=11 slot keys per bundle, reused across h=3 layers).
     * Time the first C1 bundle using direct un-precomputed KeyGen (honest cold user cost);
     * populate remaining 7 fixture bundles using mathematically identical pp_A precomputation. */
    int reg_ids[2][4] = {{0, 1, 2, 11}, {11, 12, 13, 14}};
    int slots[2][4][11];
    UserKey c1_keys[2][4][11];
    double c1_keygen_bundle_ms = 0.0;
    element_pp_t *pp_Ab = (element_pp_t *)malloc((size_t)N * sizeof(element_pp_t));
    for (int i = 0; i < N; i++) element_pp_init(pp_Ab[i], Pb.A[i]);

    for (int u = 0; u < 2; u++) {
        for (int idx = 0; idx < L; idx++) {
            cover_free_slots(reg_ids[u][idx], q, slots[u][idx]);
            if (u == 0 && idx == 0) {
                double tk0 = now_ms();
                for (int t = 0; t < w; t++) {
                    keygen_rand(&c1_keys[u][idx][t], G, Pb.A, N, slots[u][idx][t], rng, NULL);
                }
                c1_keygen_bundle_ms = now_ms() - tk0;
            } else {
                for (int t = 0; t < w; t++) {
                    keygen_rand_pp(&c1_keys[u][idx][t], G, pp_Ab, N, slots[u][idx][t], rng);
                }
            }
        }
    }
    for (int i = 0; i < N; i++) element_pp_clear(pp_Ab[i]);
    free(pp_Ab);

    /* Measure C0 (layer-independent) KeyGenBundle directly on 1 bundle */
    double c0_keygen_bundle_ms = 0.0;
    {
        double tk0 = now_ms();
        for (int k = 0; k < h; k++) {
            for (int t = 0; t < w; t++) {
                UserKey tmpk;
                keygen_rand(&tmpk, G, Pb.A, N, slots[0][0][t], rng, NULL);
                userkey_clear(&tmpk, N);
            }
        }
        c0_keygen_bundle_ms = now_ms() - tk0;
    }

    /* Build Layer-2 (block of all 4 users) via RB02 for both authorities and verify real Decrypt for id 11 */
    AuthAgg agg[2];
    double rb02_block4_ms[2] = {0.0, 0.0};
    int owner_idx[2][121], owner_t[2][121];
    for (int u = 0; u < 2; u++) {
        for (int i = 0; i < N; i++) { owner_idx[u][i] = -1; owner_t[u][i] = -1; }
        int S_slots[121], S_len = 0;
        UserKey S_keys[121];
        uint64_t S_ids[121];
        for (int idx = 0; idx < L; idx++) {
            for (int t = 0; t < w; t++) {
                int sl = slots[u][idx][t];
                if (owner_idx[u][sl] == -1) {
                    owner_idx[u][sl] = idx;
                    owner_t[u][sl] = t;
                    S_slots[S_len] = sl;
                    S_keys[S_len] = c1_keys[u][idx][t];
                    S_ids[S_len] = (uint64_t)reg_ids[u][idx];
                    S_len++;
                }
            }
        }
        b1p_rb02_block(&agg[u], G, &Pb, Q0[u], R0[u], chi[u], S_slots, S_keys, S_ids, S_len, &rb02_block4_ms[u]);
    }

    /* Find a common first-claimed slot for id 11 (a: idx=3, b: idx=0) and verify real Decrypt */
    int target_slot = -1;
    for (int i = 0; i < N; i++) {
        if (owner_idx[0][i] == 3 && owner_idx[1][i] == 0) { target_slot = i; break; }
    }
    if (target_slot < 0) { fprintf(stderr, "FATAL: no common slot for id 11\n"); exit(1); }

    element_t msg, rec7, rec5;
    element_init_GT(msg, G->pairing); element_random(msg);
    element_init_GT(rec7, G->pairing); element_init_GT(rec5, G->pairing);
    Ciphertext ct;
    double enc1_ms = 0.0, dec7_ms = 0.0, dec5_ms = 0.0;
    core_encrypt(&ct, G, Pb.h, Pb.Z, &agg[0], &agg[1], msg, rng, &enc1_ms);
    core_decrypt_direct7(rec7, G, Pb.A[target_slot], Pb.B[target_slot], &ct,
                         c1_keys[0][3][owner_t[0][target_slot]].r,
                         c1_keys[1][0][owner_t[1][target_slot]].r,
                         agg[0].Vhat[target_slot], agg[0].R[target_slot],
                         agg[1].Vhat[target_slot], agg[1].R[target_slot], &dec7_ms);
    core_decrypt_comb5(rec5, G, Pb.A[target_slot], Pb.B[target_slot], &ct,
                       c1_keys[0][3][owner_t[0][target_slot]].r,
                       c1_keys[1][0][owner_t[1][target_slot]].r,
                       agg[0].Vhat[target_slot], agg[0].R[target_slot],
                       agg[1].Vhat[target_slot], agg[1].R[target_slot], &dec5_ms);
    if (element_cmp(rec7, msg) != 0 || element_cmp(rec5, msg) != 0) {
        fprintf(stderr, "FATAL: Outer L=4 N=121 decrypt failed!\n");
        exit(1);
    }

    fprintf(jf, "  \"outer_L4_N121\": {\n");
    fprintf(jf, "    \"L\": %d, \"h\": %d, \"q\": %d, \"N\": %d, \"w\": %d, \"e_D\": %d,\n",
            L, h, q, N, w, Pb.pf.e_D);
    fprintf(jf, "    \"b1p_table_elems\": %d, \"lww_table_elems\": %d,\n",
            4 * N + 2 * Pb.pf.e_D, 2 * N * N + 2 * N);
    fprintf(jf, "    \"b1p_setup_ms\": %.3f, \"lww_setup_ms\": %.3f,\n",
            b1p_setup_ms, lww_setup_ms);
    fprintf(jf, "    \"default_cache_per_auth_ms\": %.3f,\n", 0.5 * (cache_ms_a + cache_ms_b));
    fprintf(jf, "    \"c0_keygen_bundle_ms\": %.3f, \"c1_keygen_bundle_ms\": %.3f,\n",
            c0_keygen_bundle_ms, c1_keygen_bundle_ms);
    fprintf(jf, "    \"rb02_block4_agg_ms\": %.3f,\n", 0.5 * (rb02_block4_ms[0] + rb02_block4_ms[1]));
    fprintf(jf, "    \"single_layerpair_enc_ms\": %.3f,\n", enc1_ms);
    fprintf(jf, "    \"full_h2_9pairs_enc_est_ms\": %.3f,\n", 9.0 * enc1_ms);
    fprintf(jf, "    \"dec7_ms\": %.3f, \"dec5_ms\": %.3f,\n", dec7_ms, dec5_ms);
    fprintf(jf, "    \"target_slot_id11\": %d, \"decrypt_ok\": true\n", target_slot);
    fprintf(jf, "  }");

    ct_clear(&ct); element_clear(msg); element_clear(rec7); element_clear(rec5);
    for (int u = 0; u < 2; u++) {
        agg_clear(&agg[u], N);
        element_clear(Q0[u]);
        for (int i = 0; i < N; i++) element_clear(R0[u][i]);
        free(R0[u]);
        for (int idx = 0; idx < L; idx++) {
            for (int t = 0; t < w; t++) userkey_clear(&c1_keys[u][idx][t], N);
        }
    }
    b1p_clear(&Pb);
    lww_clear(&Pl);
}

/* ---------------- Microbenchmarks ---------------- */
static void run_microbench(FourPrimeGroup *G, gmp_randstate_t rng, int reps, FILE *jf) {
    element_t a, b, c, gt1, gt2, gt3;
    element_init_G1(a, G->pairing); element_random(a);
    element_init_G1(b, G->pairing); element_random(b);
    element_init_G1(c, G->pairing);
    element_init_GT(gt1, G->pairing); element_random(gt1);
    element_init_GT(gt2, G->pairing); element_random(gt2);
    element_init_GT(gt3, G->pairing);
    mpz_t r; mpz_init(r); rand_mod(r, rng, G->Omega);

    double t0 = now_ms();
    for (int k = 0; k < reps; k++) element_pow_mpz(c, a, r);
    double g1_exp_ms = (now_ms() - t0) / reps;

    t0 = now_ms();
    for (int k = 0; k < reps; k++) element_pp_pow(c, r, G->pp_g1);
    double g1_pp_exp_ms = (now_ms() - t0) / reps;

    int mul_reps = reps * 50;
    t0 = now_ms();
    for (int k = 0; k < mul_reps; k++) element_mul(c, a, b);
    double g1_mul_ms = (now_ms() - t0) / mul_reps;

    t0 = now_ms();
    for (int k = 0; k < reps; k++) element_pow_mpz(gt3, gt1, r);
    double gt_exp_ms = (now_ms() - t0) / reps;

    t0 = now_ms();
    for (int k = 0; k < mul_reps; k++) element_mul(gt3, gt1, gt2);
    double gt_mul_ms = (now_ms() - t0) / mul_reps;

    t0 = now_ms();
    for (int k = 0; k < reps; k++) pairing_apply(gt3, a, b, G->pairing);
    double pair_ms = (now_ms() - t0) / reps;

    fprintf(jf, "  \"microbench\": {\n");
    fprintf(jf, "    \"reps\": %d,\n", reps);
    fprintf(jf, "    \"G_exp_ms\": %.4f,\n", g1_exp_ms);
    fprintf(jf, "    \"G_pp_exp_ms\": %.4f,\n", g1_pp_exp_ms);
    fprintf(jf, "    \"G_mul_ms\": %.5f,\n", g1_mul_ms);
    fprintf(jf, "    \"GT_exp_ms\": %.4f,\n", gt_exp_ms);
    fprintf(jf, "    \"GT_mul_ms\": %.5f,\n", gt_mul_ms);
    fprintf(jf, "    \"pairing_ms\": %.4f\n", pair_ms);
    fprintf(jf, "  }");

    element_clear(a); element_clear(b); element_clear(c);
    element_clear(gt1); element_clear(gt2); element_clear(gt3);
    mpz_clear(r);
}

/* ---------------- Main Benchmark Driver ---------------- */
static void mean_std(const double *arr, int k, double *mean_o, double *std_o) {
    double s = 0.0;
    for (int i = 0; i < k; i++) s += arr[i];
    double m = s / k;
    double v = 0.0;
    for (int i = 0; i < k; i++) { double d = arr[i] - m; v += d * d; }
    *mean_o = m;
    *std_o = (k > 1) ? sqrt(v / (k - 1)) : 0.0;
}

int main(int argc, char **argv) {
    unsigned int pbits = 256;
    int trials = 5;
    int do_outer = 1;
    unsigned long seed = 20261226UL;
    const char *ns_str = "4,8,16,32,64";
    const char *out_path = NULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--pbits") == 0 && i + 1 < argc) pbits = (unsigned int)atoi(argv[++i]);
        else if (strcmp(argv[i], "--trials") == 0 && i + 1 < argc) trials = atoi(argv[++i]);
        else if (strcmp(argv[i], "--ns") == 0 && i + 1 < argc) ns_str = argv[++i];
        else if (strcmp(argv[i], "--no-outer") == 0) do_outer = 0;
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = (unsigned long)atol(argv[++i]);
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) out_path = argv[++i];
    }

    int ns[32], n_count = 0;
    {
        char buf[256];
        strncpy(buf, ns_str, sizeof(buf) - 1);
        buf[sizeof(buf) - 1] = '\0';
        char *tok = strtok(buf, ",");
        while (tok && n_count < 32) {
            ns[n_count++] = atoi(tok);
            tok = strtok(NULL, ",");
        }
    }

    FILE *jf = out_path ? fopen(out_path, "w") : stdout;
    if (!jf) { perror("fopen"); return 1; }

    fprintf(stderr, "[INFO] Generating four-prime Type A1 group (pbits=%u, Omega~%u bits)...\n", pbits, pbits * 4);
    FourPrimeGroup G;
    group_init(&G, pbits, seed);
    fprintf(stderr, "[INFO] Group ready in %.1f ms | Omega=%zu bits | G=%d B (comp=%d B) | GT=%d B | scalar=%d B\n",
            G.gen_ms, G.omega_bits, G.bytes_G_uncomp, G.bytes_G_comp, G.bytes_GT, G.bytes_scalar);

    gmp_randstate_t rng;
    gmp_randinit_mt(rng);
    gmp_randseed_ui(rng, seed + 101);

    fprintf(jf, "{\n");
    fprintf(jf, "  \"group\": {\n");
    fprintf(jf, "    \"type\": \"PBC Type A1 four-prime symmetric composite-order\",\n");
    fprintf(jf, "    \"prime_bits\": %u,\n", G.pbits);
    fprintf(jf, "    \"omega_bits\": %zu,\n", G.omega_bits);
    fprintf(jf, "    \"bytes_G_uncomp\": %d,\n", G.bytes_G_uncomp);
    fprintf(jf, "    \"bytes_G_comp\": %d,\n", G.bytes_G_comp);
    fprintf(jf, "    \"bytes_GT\": %d,\n", G.bytes_GT);
    fprintf(jf, "    \"bytes_scalar\": %d,\n", G.bytes_scalar);
    fprintf(jf, "    \"group_gen_ms\": %.3f,\n", G.gen_ms);
    fprintf(jf, "    \"subgroup_orthogonality_verified\": true\n");
    fprintf(jf, "  },\n");

    int micro_reps = (pbits <= 256) ? 30 : 10;
    run_microbench(&G, rng, micro_reps, jf);
    fprintf(jf, ",\n");

    fprintf(jf, "  \"core_benchmarks\": [\n");
    for (int ni = 0; ni < n_count; ni++) {
        int n = ns[ni];
        fprintf(stderr, "[INFO] Benchmarking core n=%d (%d trials)...\n", n, trials);

        double b1p_setup_arr[32], lww_setup_arr[32];
        double b1p_kg[32], lww_kg[32];
        double b1p_agg[32], lww_agg[32], varR_agg[32];
        double b1p_enc[32], lww_enc[32], varR_enc[32];
        double b1p_dec7[32], b1p_dec5[32], lww_dec7[32], lww_dec5[32], varR_dec9[32], varR_dec7[32];
        int e_D_val = 0;
        int all_ok = 1;

        /* Setup trials: for large n (>=64 with pbits>=256 or >=32 with pbits>=512), run 3 setup trials for clean timing */
        int setup_trials = trials;
        if (n >= 64 && setup_trials > 2) setup_trials = 2;
        if (pbits >= 512 && n >= 32 && setup_trials > 2) setup_trials = 2;

        B1PParams Pb;
        LWWParams Pl;
        for (int tr = 0; tr < setup_trials; tr++) {
            B1PParams tb; LWWParams tl;
            b1p_setup(&tb, &G, n, rng, &b1p_setup_arr[tr]);
            lww_setup(&tl, &G, n, rng, &lww_setup_arr[tr]);
            e_D_val = tb.pf.e_D;
            if (tr == setup_trials - 1) { Pb = tb; Pl = tl; }
            else { b1p_clear(&tb); lww_clear(&tl); }
        }

        /* Generate 2n keys for B1-P and LWW, deliberately include edge r=0 at slot 0 and r=p1 at slot 1 */
        UserKey *kb_a = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        UserKey *kb_b = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        UserKey *kl_a = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        UserKey *kl_b = (UserKey *)malloc((size_t)n * sizeof(UserKey));
        uint64_t *id_a = (uint64_t *)malloc((size_t)n * sizeof(uint64_t));
        uint64_t *id_b = (uint64_t *)malloc((size_t)n * sizeof(uint64_t));

        /* Generate 2n fixture keys for B1-P and LWW using mathematically identical pp_A (untimed fixture),
         * deliberately including edge r=0 at slot 0 and non-unit r=p1 at slot 1. */
        element_pp_t *pp_Ab = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
        element_pp_t *pp_Al = (element_pp_t *)malloc((size_t)n * sizeof(element_pp_t));
        for (int i = 0; i < n; i++) {
            element_pp_init(pp_Ab[i], Pb.A[i]);
            element_pp_init(pp_Al[i], Pl.A[i]);
        }
        mpz_t zero; mpz_init_set_ui(zero, 0);
        for (int i = 0; i < n; i++) {
            id_a[i] = (uint64_t)(100 + i);
            id_b[i] = (i < n / 2) ? (uint64_t)(100 + i) : (uint64_t)(500 + i); /* first half equal, second half distinct */
            if (i == 0) {
                keygen_with_r_pp(&kb_a[i], &G, pp_Ab, n, i, zero);
                keygen_with_r_pp(&kb_b[i], &G, pp_Ab, n, i, G.p[0]); /* non-unit */
                keygen_with_r_pp(&kl_a[i], &G, pp_Al, n, i, zero);
                keygen_with_r_pp(&kl_b[i], &G, pp_Al, n, i, G.p[0]);
            } else {
                keygen_rand_pp(&kb_a[i], &G, pp_Ab, n, i, rng);
                keygen_rand_pp(&kb_b[i], &G, pp_Ab, n, i, rng);
                keygen_rand_pp(&kl_a[i], &G, pp_Al, n, i, rng);
                keygen_rand_pp(&kl_b[i], &G, pp_Al, n, i, rng);
            }
        }
        for (int i = 0; i < n; i++) { element_pp_clear(pp_Ab[i]); element_pp_clear(pp_Al[i]); }
        free(pp_Ab); free(pp_Al);
        mpz_clear(zero);

        /* Time KeyGen separately over `trials` runs */
        for (int tr = 0; tr < trials; tr++) {
            UserKey tk1, tk2;
            keygen_rand(&tk1, &G, Pb.A, n, tr % n, rng, &b1p_kg[tr]);
            keygen_rand(&tk2, &G, Pl.A, n, tr % n, rng, &lww_kg[tr]);
            userkey_clear(&tk1, n);
            userkey_clear(&tk2, n);
        }

        /* Aggregate trials */
        AuthAgg ab_a, ab_b, al_a, al_b;
        AuthAggR ar_a, ar_b;
        int agg_trials = (n >= 64 && trials > 3) ? 3 : trials;
        for (int tr = 0; tr < agg_trials; tr++) {
            AuthAgg ta1, ta2; AuthAggR ta3;
            b1p_aggregate(&ta1, &G, &Pb, kb_a, id_a, &b1p_agg[tr]);
            lww_aggregate(&ta2, &G, &Pl, kl_a, id_a, &lww_agg[tr]);
            variantR_aggregate(&ta3, &G, &Pb, kb_a, id_a, &varR_agg[tr]);
            if (tr == agg_trials - 1) { ab_a = ta1; al_a = ta2; ar_a = ta3; }
            else { agg_clear(&ta1, n); agg_clear(&ta2, n); aggR_clear(&ta3, n); }
        }
        b1p_aggregate(&ab_b, &G, &Pb, kb_b, id_b, NULL);
        lww_aggregate(&al_b, &G, &Pl, kl_b, id_b, NULL);
        variantR_aggregate(&ar_b, &G, &Pb, kb_b, id_b, NULL);

        /* Encrypt / Decrypt trials (including edge slot 0 with r=0/r=p1 AND normal slot 1, plus mismatch check) */
        element_t msg, rec1, rec2, rec_mis;
        element_init_GT(msg, G.pairing);
        element_init_GT(rec1, G.pairing);
        element_init_GT(rec2, G.pairing);
        element_init_GT(rec_mis, G.pairing);

        for (int tr = 0; tr < trials; tr++) {
            int slot = (tr == 0) ? 0 : (1 % (n / 2 > 0 ? n / 2 : 1));
            int mis_slot = n - 1; /* distinct identity slot */
            element_random(msg);

            Ciphertext ctb, ctl;
            CiphertextR ctr;
            core_encrypt(&ctb, &G, Pb.h, Pb.Z, &ab_a, &ab_b, msg, rng, &b1p_enc[tr]);
            core_encrypt(&ctl, &G, Pl.h, Pl.Z, &al_a, &al_b, msg, rng, &lww_enc[tr]);
            variantR_encrypt(&ctr, &G, Pb.h, Pb.Z, &ar_a, &ar_b, msg, rng, &varR_enc[tr]);

            core_decrypt_direct7(rec1, &G, Pb.A[slot], Pb.B[slot], &ctb,
                                 kb_a[slot].r, kb_b[slot].r,
                                 ab_a.Vhat[slot], ab_a.R[slot], ab_b.Vhat[slot], ab_b.R[slot], &b1p_dec7[tr]);
            core_decrypt_comb5(rec2, &G, Pb.A[slot], Pb.B[slot], &ctb,
                               kb_a[slot].r, kb_b[slot].r,
                               ab_a.Vhat[slot], ab_a.R[slot], ab_b.Vhat[slot], ab_b.R[slot], &b1p_dec5[tr]);
            if (element_cmp(rec1, msg) != 0 || element_cmp(rec2, msg) != 0) all_ok = 0;

            /* Cross-identity mismatch must NOT recover msg */
            if (id_a[mis_slot] != id_b[mis_slot]) {
                core_decrypt_comb5(rec_mis, &G, Pb.A[mis_slot], Pb.B[mis_slot], &ctb,
                                   kb_a[mis_slot].r, kb_b[mis_slot].r,
                                   ab_a.Vhat[mis_slot], ab_a.R[mis_slot],
                                   ab_b.Vhat[mis_slot], ab_b.R[mis_slot], NULL);
                if (element_cmp(rec_mis, msg) == 0) all_ok = 0;
            }

            core_decrypt_direct7(rec1, &G, Pl.A[slot], Pl.B[slot], &ctl,
                                 kl_a[slot].r, kl_b[slot].r,
                                 al_a.Vhat[slot], al_a.R[slot], al_b.Vhat[slot], al_b.R[slot], &lww_dec7[tr]);
            core_decrypt_comb5(rec2, &G, Pl.A[slot], Pl.B[slot], &ctl,
                               kl_a[slot].r, kl_b[slot].r,
                               al_a.Vhat[slot], al_a.R[slot], al_b.Vhat[slot], al_b.R[slot], &lww_dec5[tr]);
            if (element_cmp(rec1, msg) != 0 || element_cmp(rec2, msg) != 0) all_ok = 0;

            variantR_decrypt_direct9(rec1, &G, Pb.A[slot], Pb.B[slot], &ctr,
                                     kb_a[slot].r, kb_b[slot].r,
                                     ar_a.Vhat[slot], ar_a.R0[slot], ar_a.R1[slot],
                                     ar_b.Vhat[slot], ar_b.R0[slot], ar_b.R1[slot], &varR_dec9[tr]);
            variantR_decrypt_comb7(rec2, &G, Pb.A[slot], Pb.B[slot], &ctr,
                                   kb_a[slot].r, kb_b[slot].r,
                                   ar_a.Vhat[slot], ar_a.R0[slot], ar_a.R1[slot],
                                   ar_b.Vhat[slot], ar_b.R0[slot], ar_b.R1[slot], &varR_dec7[tr]);
            if (element_cmp(rec1, msg) != 0 || element_cmp(rec2, msg) != 0) all_ok = 0;

            ct_clear(&ctb); ct_clear(&ctl); ctR_clear(&ctr);
        }
        if (!all_ok) { fprintf(stderr, "FATAL: Correctness/mismatch verification failed at n=%d\n", n); exit(1); }

        double m_bs, s_bs, m_ls, s_ls, m_bk, s_bk, m_lk, s_lk;
        double m_ba, s_ba, m_la, s_la, m_ra, s_ra;
        double m_be, s_be, m_le, s_le, m_re, s_re;
        double m_bd7, s_bd7, m_bd5, s_bd5, m_ld7, s_ld7, m_ld5, s_ld5, m_rd9, s_rd9, m_rd7, s_rd7;
        mean_std(b1p_setup_arr, setup_trials, &m_bs, &s_bs);
        mean_std(lww_setup_arr, setup_trials, &m_ls, &s_ls);
        mean_std(b1p_kg, trials, &m_bk, &s_bk);
        mean_std(lww_kg, trials, &m_lk, &s_lk);
        mean_std(b1p_agg, agg_trials, &m_ba, &s_ba);
        mean_std(lww_agg, agg_trials, &m_la, &s_la);
        mean_std(varR_agg, agg_trials, &m_ra, &s_ra);
        mean_std(b1p_enc, trials, &m_be, &s_be);
        mean_std(lww_enc, trials, &m_le, &s_le);
        mean_std(varR_enc, trials, &m_re, &s_re);
        mean_std(b1p_dec7, trials, &m_bd7, &s_bd7);
        mean_std(b1p_dec5, trials, &m_bd5, &s_bd5);
        mean_std(lww_dec7, trials, &m_ld7, &s_ld7);
        mean_std(lww_dec5, trials, &m_ld5, &s_ld5);
        mean_std(varR_dec9, trials, &m_rd9, &s_rd9);
        mean_std(varR_dec7, trials, &m_rd7, &s_rd7);

        fprintf(jf, "    {\n");
        fprintf(jf, "      \"n\": %d, \"e_D\": %d, \"setup_trials\": %d, \"agg_trials\": %d, \"op_trials\": %d,\n",
                n, e_D_val, setup_trials, agg_trials, trials);
        fprintf(jf, "      \"table_elems\": {\"LWW\": %d, \"B1P\": %d, \"VariantR\": %d},\n",
                2 * n * n + 2 * n, 4 * n + 2 * e_D_val, 4 * n + 2 * e_D_val);
        fprintf(jf, "      \"setup_ms\": {\"B1P_mean\": %.3f, \"B1P_std\": %.3f, \"LWW_mean\": %.3f, \"LWW_std\": %.3f},\n",
                m_bs, s_bs, m_ls, s_ls);
        fprintf(jf, "      \"keygen_ms\": {\"B1P_mean\": %.3f, \"B1P_std\": %.3f, \"LWW_mean\": %.3f, \"LWW_std\": %.3f},\n",
                m_bk, s_bk, m_lk, s_lk);
        fprintf(jf, "      \"aggregate_ms\": {\"B1P_mean\": %.3f, \"B1P_std\": %.3f, \"LWW_mean\": %.3f, \"LWW_std\": %.3f, \"VariantR_mean\": %.3f, \"VariantR_std\": %.3f},\n",
                m_ba, s_ba, m_la, s_la, m_ra, s_ra);
        fprintf(jf, "      \"encrypt_ms\": {\"B1P_mean\": %.3f, \"B1P_std\": %.3f, \"LWW_mean\": %.3f, \"LWW_std\": %.3f, \"VariantR_mean\": %.3f, \"VariantR_std\": %.3f},\n",
                m_be, s_be, m_le, s_le, m_re, s_re);
        fprintf(jf, "      \"decrypt_ms\": {\n");
        fprintf(jf, "        \"B1P_direct7_mean\": %.3f, \"B1P_direct7_std\": %.3f, \"B1P_comb5_mean\": %.3f, \"B1P_comb5_std\": %.3f,\n",
                m_bd7, s_bd7, m_bd5, s_bd5);
        fprintf(jf, "        \"LWW_direct7_mean\": %.3f, \"LWW_direct7_std\": %.3f, \"LWW_comb5_mean\": %.3f, \"LWW_comb5_std\": %.3f,\n",
                m_ld7, s_ld7, m_ld5, s_ld5);
        fprintf(jf, "        \"VariantR_direct9_mean\": %.3f, \"VariantR_direct9_std\": %.3f, \"VariantR_comb7_mean\": %.3f, \"VariantR_comb7_std\": %.3f\n",
                m_rd9, s_rd9, m_rd7, s_rd7);
        fprintf(jf, "      },\n");
        fprintf(jf, "      \"all_correctness_and_mismatch_verified\": true\n");
        fprintf(jf, "    }%s\n", (ni + 1 < n_count) ? "," : "");

        element_clear(msg); element_clear(rec1); element_clear(rec2); element_clear(rec_mis);
        agg_clear(&ab_a, n); agg_clear(&ab_b, n);
        agg_clear(&al_a, n); agg_clear(&al_b, n);
        aggR_clear(&ar_a, n); aggR_clear(&ar_b, n);
        for (int i = 0; i < n; i++) {
            userkey_clear(&kb_a[i], n); userkey_clear(&kb_b[i], n);
            userkey_clear(&kl_a[i], n); userkey_clear(&kl_b[i], n);
        }
        free(kb_a); free(kb_b); free(kl_a); free(kl_b);
        free(id_a); free(id_b);
        b1p_clear(&Pb); lww_clear(&Pl);
    }
    fprintf(jf, "  ]");

    if (do_outer) {
        fprintf(stderr, "[INFO] Running real four-prime Rank-2 zero-corruption attack (L=2, N=25)...\n");
        fprintf(jf, ",\n");
        run_rank2_real_attack(&G, rng, jf);
        fprintf(stderr, "[INFO] Running real four-prime outer-layer benchmark (L=4, N=121)...\n");
        fprintf(jf, ",\n");
        run_outer_real_bench(&G, rng, jf);
    }
    fprintf(jf, "\n}\n");

    if (out_path) fclose(jf);
    gmp_randclear(rng);
    group_clear(&G);
    fprintf(stderr, "[INFO] Done!\n");
    return 0;
}
