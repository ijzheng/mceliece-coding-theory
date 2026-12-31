#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "polynome.h"
#include "polynome_gmp.h"
#include "matrice.h"
#include "matrice_gmp.h"
#include "cle.h"
#include "goppa.h"
#include "chiffrement.h"

/* Tests for the GMP versions added 2027-01-01: Rabin test with mpz_t
   polynomials and binary matrices with mpz_t bitset rows. The basic
   versions stay in polynome.c / matrice.c and serve as reference. */

static int failures = 0;
static void rapport(const char *nom, int ok){
    printf("%-55s %s\n", nom, ok ? "OK" : "ECHEC");
    if (!ok) failures++;
}

int main(void){
    srand(20270101);

    /* 1. Rabin GMP vs basic, exhaustive to degree 10 */
    int mismatch = 0;
    for (unsigned int g = 2; g < (1u << 11); g++) {
        int n = 0; while ((g >> (n+1)) != 0) n++;
        unsigned int L[32] = {0};
        for (int i = 0; i <= n; i++) L[i] = (g >> i) & 1;
        mpz_t gz; mpz_init_set_ui(gz, g);
        if (estIrreductible_gmp(gz) != estIrreductible(L, (unsigned int)n))
            mismatch++;
        mpz_clear(gz);
    }
    rapport("Rabin GMP = Rabin de base, deg <= 10 exhaustif", mismatch == 0);

    /* 2. Large degrees: primitive trinomials and a square */
    struct { long deg; long mid; int expected; const char *nom; } cas[] = {
        {127, 1, 1, "x^127+x+1 irreductible"},
        {521, 32, 1, "x^521+x^32+1 irreductible"},
        {254, 2, 0, "x^254+x^2+1 = (x^127+x+1)^2 reductible"},
        {1024, 0, 0, "x^1024+1 reductible"},
    };
    for (unsigned i = 0; i < sizeof cas / sizeof cas[0]; i++) {
        mpz_t g; mpz_init(g);
        mpz_setbit(g, (unsigned long)cas[i].deg);
        if (cas[i].mid) mpz_setbit(g, (unsigned long)cas[i].mid);
        mpz_setbit(g, 0);
        clock_t t0 = clock();
        int got = estIrreductible_gmp(g);
        double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
        char buf[96];
        snprintf(buf, sizeof buf, "%s (%.3f s)", cas[i].nom, dt);
        rapport(buf, got == cas[i].expected);
        mpz_clear(g);
    }

    /* 3. Matrix product GMP vs basic on random matrices */
    int a = 37, b = 53, c = 41;
    unsigned int **A = mnc(a, b), **B = mnc(b, c);
    for (int i = 0; i < a; i++) for (int j = 0; j < b; j++) A[i][j] = rand() & 1;
    for (int i = 0; i < b; i++) for (int j = 0; j < c; j++) B[i][j] = rand() & 1;
    unsigned int **Rref = produit_mat_noncarree(A, B, a, b, c);
    matrice_gmp Ag, Bg, Rg;
    matrice_gmp_depuis(&Ag, A, a, b);
    matrice_gmp_depuis(&Bg, B, b, c);
    matrice_gmp_init(&Rg, a, c);
    produit_mat_gmp(&Rg, &Ag, &Bg);
    int same = 1;
    for (int i = 0; i < a; i++) for (int j = 0; j < c; j++)
        if (matrice_gmp_get(&Rg, i, j) != (int)Rref[i][j]) same = 0;
    rapport("produit de matrices GMP = produit de base (37x53x41)", same);
    matrice_gmp_clear(&Ag); matrice_gmp_clear(&Bg); matrice_gmp_clear(&Rg);
    liberer_matrice(A, a); liberer_matrice(B, b); liberer_matrice(Rref, a);

    /* 4. Encryption with GMP rows vs basic chiffrement, (n,m,t)=(50,6,8) */
    unsigned int N = 50, m = 6, t = 8, dim = (m-1)*t, k = N - dim;
    unsigned int *g = bin_vecteur(0x163, t+1); /* primitive deg 8 placeholder coeffs */
    unsigned int *l = liste_loca(N, m);
    unsigned int **Gp = G_pk(l, g, N, m, t);
    unsigned int *message_v = bin_vecteur(12345 % (1u << k), k);
    unsigned int *e = erreur((int)N, (int)t);
    unsigned int *chiffre = chiffrement(e, Gp, message_v, (int)N, (int)k);
    matrice_gmp Gpg, msg;
    matrice_gmp_depuis(&Gpg, Gp, (int)k, (int)N);
    matrice_gmp_init(&msg, 1, (int)k);
    for (unsigned int i = 0; i < k; i++)
        if (message_v[i]) matrice_gmp_set(&msg, 0, (int)i, 1);
    matrice_gmp prod;
    matrice_gmp_init(&prod, 1, (int)N);
    produit_mat_gmp(&prod, &msg, &Gpg);
    same = 1;
    for (unsigned int j = 0; j < N; j++) {
        int bit = matrice_gmp_get(&prod, 0, (int)j) ^ (int)e[j];
        if (bit != (int)chiffre[j]) same = 0;
    }
    rapport("chiffrement GMP = chiffrement de base (50,6,8)", same);
    matrice_gmp_clear(&Gpg); matrice_gmp_clear(&msg); matrice_gmp_clear(&prod);
    free(chiffre); free(e); free(message_v);
    liberer_matrice(Gp, (int)k); free(l); free(g);

    /* 5. Large product timing: 136x400 by 400x400 (the (400,12,22) sizes) */
    matrice_gmp X, Y, Z;
    matrice_gmp_init(&X, 136, 400);
    matrice_gmp_init(&Y, 400, 400);
    matrice_gmp_init(&Z, 136, 400);
    gmp_randstate_t rs; gmp_randinit_default(rs); gmp_randseed_ui(rs, 42);
    for (int i = 0; i < 136; i++) mpz_urandomb(X.rows[i], rs, 400);
    for (int i = 0; i < 400; i++) mpz_urandomb(Y.rows[i], rs, 400);
    clock_t t0 = clock();
    produit_mat_gmp(&Z, &X, &Y);
    double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
    char buf[96];
    snprintf(buf, sizeof buf, "produit 136x400 * 400x400 en bitsets GMP (%.4f s)", dt);
    rapport(buf, 1);
    gmp_randclear(rs);
    matrice_gmp_clear(&X); matrice_gmp_clear(&Y); matrice_gmp_clear(&Z);

    printf(failures ? "RESULTAT: %d ECHEC(S)\n" : "RESULTAT: tout passe\n", failures);
    return failures != 0;
}
