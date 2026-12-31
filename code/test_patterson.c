#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "alea.h"
#include <string.h>
#include "matrice.h"
#include "cle.h"
#include "chiffrement.h"
#include "patterson.h"
#include "stern.h"

/* Full McEliece round trip with Patterson decryption, added 2027-01-01.
   Key generation uses the corrected Goppa construction in patterson.c;
   S and P come from the basic implementation. */

static void shuffle_int(int *a, int n){
    for (int i = n - 1; i > 0; i--) {
        int j = (int)alea_below((unsigned)(i + 1)), tmp = a[i]; a[i] = a[j]; a[j] = tmp;
    }
}
/* solve x * A = b for x (A: k x n bits, b: n bits), returns 1 on success */
static int solve_left(unsigned int *x, unsigned int **A, int k, int n,
                      const unsigned int *b){
    mpz_t *eq = malloc(sizeof(mpz_t) * (size_t)n);
    for (int j = 0; j < n; j++) {
        mpz_init(eq[j]);
        for (int i = 0; i < k; i++)
            if (A[i][j] & 1) mpz_setbit(eq[j], (unsigned long)i);
        if (b[j] & 1) mpz_setbit(eq[j], (unsigned long)k);
    }
    int *where = malloc(sizeof(int) * (size_t)k);
    for (int i = 0; i < k; i++) where[i] = -1;
    int row = 0;
    for (int col = 0; col < k && row < n; col++) {
        int sel = -1;
        for (int i = row; i < n; i++)
            if (mpz_tstbit(eq[i], (unsigned long)col)) { sel = i; break; }
        if (sel < 0) continue;
        mpz_swap(eq[sel], eq[row]);
        where[col] = row;
        for (int i = 0; i < n; i++)
            if (i != row && mpz_tstbit(eq[i], (unsigned long)col))
                mpz_xor(eq[i], eq[i], eq[row]);
        row++;
    }
    int ok = 1;
    for (int i = 0; i < k; i++) {
        if (where[i] < 0) { ok = 0; x[i] = 0; }
        else x[i] = mpz_tstbit(eq[where[i]], (unsigned long)k);
    }
    for (int j = 0; j < n; j++) mpz_clear(eq[j]);
    free(eq); free(where);
    return ok;
}

static int round_trip(int m, int t, int n, unsigned int g_bits){
    unsigned int *g = bin_vecteur((int)g_bits, (unsigned int)t + 1);
    int q = 1 << m;
    int *pool = malloc(sizeof(int) * (size_t)q);
    for (int i = 0; i < q; i++) pool[i] = i;
    shuffle_int(pool, q);
    unsigned int *loc = calloc((size_t)n, sizeof(unsigned int));
    goppa_code C;
    goppa_init(&C, m, t, n, g, loc);
    int filled = 0;
    for (int i = 0; i < q && filled < n; i++)
        if (goppa_g_eval(&C, (unsigned int)pool[i]) != 0)
            loc[filled++] = (unsigned int)pool[i];
    free(pool);
    if (filled < n) { printf("not enough locators\n"); return 0; }
    memcpy(C.loc, loc, sizeof(unsigned int) * (size_t)n);
    unsigned int **H = goppa_matrice_controle(&C);
    int r = m * t;
    mpz_t *Hmpz = malloc(sizeof(mpz_t) * (size_t)r);
    for (int i = 0; i < r; i++) {
        mpz_init(Hmpz[i]);
        for (int j = 0; j < n; j++)
            if (H[i][j]) mpz_setbit(Hmpz[i], (unsigned long)j);
    }
    mpz_t *Gmpz = malloc(sizeof(mpz_t) * (size_t)n);
    int k = matrice_controle(Gmpz, Hmpz, r, n);
    if (k < 0) { printf("m=%d t=%d n=%d: H rang deficient\n", m, t, n); return 0; }
    unsigned int **G = malloc(sizeof(unsigned int *) * (size_t)k);
    for (int i = 0; i < k; i++) {
        G[i] = calloc((size_t)n, sizeof(unsigned int));
        for (int j = 0; j < n; j++) G[i][j] = mpz_tstbit(Gmpz[i], (unsigned long)j);
    }
    unsigned int **S = matrice_alea_inv((unsigned int)k);
    unsigned int **P = matrice_permutation((unsigned int)n);
    unsigned int **SG = produit_mat_noncarree(S, G, k, k, n);
    unsigned int **Gpk = produit_mat_noncarree(SG, P, k, n, n);

    unsigned int *message = malloc(sizeof(unsigned int) * (size_t)k);
    for (int i = 0; i < k; i++) message[i] = alea_below(2);
    unsigned int *e = erreur(n, t);
    unsigned int *y = chiffrement(e, Gpk, message, n, k);

    clock_t t0 = clock();
    /* decrypt: y P^{-1} = m S G + e P^{-1} */
    unsigned int *y_perm = calloc((size_t)n, sizeof(unsigned int));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (P[i][j] & 1) y_perm[i] ^= y[j] & 1;
    /* P rows: (y P^{-1})_i = sum_j y_j (P^{-1})_{j,i}; P^{-1}=P^T for
       permutation matrices, so = sum_j y_j P[i][j]. */
    unsigned int *e_rec = malloc(sizeof(unsigned int) * (size_t)n);
    int w = patterson_decode(&C, y_perm, e_rec);
    unsigned int *c = malloc(sizeof(unsigned int) * (size_t)n);
    for (int j = 0; j < n; j++) c[j] = (y_perm[j] ^ e_rec[j]) & 1;
    unsigned int *mS = malloc(sizeof(unsigned int) * (size_t)k);
    unsigned int *m_rec = malloc(sizeof(unsigned int) * (size_t)k);
    int ok = (w == t);
    ok &= solve_left(mS, G, k, n, c);
    ok &= solve_left(m_rec, S, k, k, mS);
    for (int i = 0; i < k; i++) if (m_rec[i] != message[i]) ok = 0;
    double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("m=%d t=%d n=%d k=%d : dechiffrement %s (poids erreur %d, %.3f s)\n",
           m, t, n, k, ok ? "OK" : "ECHEC", w, dt);

    free(message); free(e); free(y); free(y_perm); free(e_rec); free(c);
    free(mS); free(m_rec);
    liberer_matrice(Gpk, k); liberer_matrice(SG, k);
    liberer_matrice(P, n); liberer_matrice(S, k); liberer_matrice(G, k);
    for (int i = 0; i < k; i++) mpz_clear(Gmpz[i]);
    free(Gmpz);
    for (int i = 0; i < r; i++) { mpz_clear(Hmpz[i]); free(H[i]); }
    free(Hmpz); free(H);
    goppa_clear(&C);
    free(loc); free(g);
    return ok;
}

int main(void){
    int ok = 1;
    ok &= round_trip(6, 5, 50, 0x25);    /* g = x^5+x^2+1 */
    ok &= round_trip(8, 9, 150, 0x211);  /* primitive degree 9 */
    ok &= round_trip(10, 11, 300, 0x805);/* primitive degree 11 */
    printf(ok ? "RESULTAT: tout passe\n" : "RESULTAT: ECHEC\n");
    return !ok;
}
