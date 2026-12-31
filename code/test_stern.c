#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "matrice.h"
#include "cle.h"
#include "goppa.h"
#include "chiffrement.h"
#include "stern.h"

/* End-to-end Stern attack test, added 2027-01-01: encrypt with the
   basic implementation, then recover the error e from the public key
   and ciphertext only (parity-check matrix of the augmented code
   {y,0}+C, as in the report), and finally the message m. */

static int attaquer(unsigned int N, unsigned int m, unsigned int t,
                    unsigned int prim, int l){
    unsigned int dim = (m - 1) * t, k = N - dim;
    unsigned int *g = bin_vecteur(prim, t + 1);
    unsigned int *loc = liste_loca(N, m);
    unsigned int **Gp = G_pk(loc, g, N, m, t);
    unsigned int *message_v = malloc(sizeof(unsigned int) * k);
    for (unsigned int i = 0; i < k; i++) message_v[i] = rand() & 1;
    unsigned int *e = erreur((int)N, (int)t);
    unsigned int *y = chiffrement(e, Gp, message_v, (int)N, (int)k);

    /* augmented generator matrix: rows of Gp plus y */
    mpz_t *Gaug = malloc(sizeof(mpz_t) * (k + 1));
    for (unsigned int i = 0; i < k; i++) {
        mpz_init(Gaug[i]);
        for (unsigned int j = 0; j < N; j++)
            if (Gp[i][j] & 1) mpz_setbit(Gaug[i], j);
    }
    mpz_init(Gaug[k]);
    for (unsigned int j = 0; j < N; j++)
        if (y[j] & 1) mpz_setbit(Gaug[k], j);
    mpz_t *H = malloc(sizeof(mpz_t) * N);
    int r = matrice_controle(H, Gaug, (int)k + 1, (int)N);
    if (r < 0) { printf("(%u,%u,%u): rang deficient\n", N, m, t); return 0; }

    mpz_t e_rec;
    mpz_init(e_rec);
    long iterations = 0;
    clock_t t0 = clock();
    int ok = stern_attaque_opt(e_rec, H, r, (int)N, (int)t, 0, 0, 100000, &iterations);
    double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
    int e_ok = ok;
    if (ok)
        for (unsigned int j = 0; j < N; j++)
            if (mpz_tstbit(e_rec, j) != (int)(e[j] & 1)) e_ok = 0;

    /* recover m from c = y + e by solving m * Gp = c */
    int m_ok = 0;
    if (e_ok) {
        mpz_t *eq = malloc(sizeof(mpz_t) * N); /* equation j: bits over m_i, rhs at bit k */
        for (unsigned int j = 0; j < N; j++) {
            mpz_init(eq[j]);
            for (unsigned int i = 0; i < k; i++)
                if (Gp[i][j] & 1) mpz_setbit(eq[j], i);
            if ((y[j] ^ e[j]) & 1) mpz_setbit(eq[j], k);
        }
        int *where = malloc(sizeof(int) * k);
        for (unsigned int i = 0; i < k; i++) where[i] = -1;
        int row = 0;
        for (unsigned int col = 0; col < k && row < (int)N; col++) {
            int sel = -1;
            for (int i = row; i < (int)N; i++)
                if (mpz_tstbit(eq[i], col)) { sel = i; break; }
            if (sel < 0) continue;
            mpz_swap(eq[sel], eq[row]);
            where[col] = row;
            for (int i = 0; i < (int)N; i++)
                if (i != row && mpz_tstbit(eq[i], col))
                    mpz_xor(eq[i], eq[i], eq[row]);
            row++;
        }
        m_ok = 1;
        for (unsigned int i = 0; i < k; i++) {
            int bit = where[i] >= 0 && mpz_tstbit(eq[where[i]], k);
            if (bit != (int)message_v[i]) m_ok = 0;
        }
        for (unsigned int j = 0; j < N; j++) mpz_clear(eq[j]);
        free(eq); free(where);
    }
    printf("n=%u m=%u t=%u k=%u l=%d : erreur %s, message %s, %ld iterations, %.2f s\n",
           N, m, t, k, l, e_ok ? "recuperee" : "ECHEC",
           m_ok ? "recupere" : "ECHEC", iterations, dt);

    mpz_clear(e_rec);
    for (int i = 0; i < r; i++) mpz_clear(H[i]);
    free(H);
    for (unsigned int i = 0; i <= k; i++) mpz_clear(Gaug[i]);
    free(Gaug);
    free(y); free(e); free(message_v);
    liberer_matrice(Gp, (int)k); free(loc); free(g);
    return e_ok && m_ok;
}

int main(void){
    srand(20270101);
    int ok = 1;
    ok &= attaquer(50, 6, 8, 0x163, 10);
    ok &= attaquer(150, 8, 10, 0x409, 12);
    ok &= attaquer(300, 10, 20, 0x100009, 12);
    printf(ok ? "RESULTAT: tout passe\n" : "RESULTAT: ECHEC\n");
    return !ok;
}
