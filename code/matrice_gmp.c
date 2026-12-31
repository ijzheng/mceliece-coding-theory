#include <stdlib.h>
#include "matrice_gmp.h"

void matrice_gmp_init(matrice_gmp *M, int lignes, int colonnes){
    M->lignes = lignes;
    M->colonnes = colonnes;
    M->rows = malloc(sizeof(mpz_t) * (size_t)lignes);
    for (int i = 0; i < lignes; i++) mpz_init(M->rows[i]);
}

void matrice_gmp_clear(matrice_gmp *M){
    for (int i = 0; i < M->lignes; i++) mpz_clear(M->rows[i]);
    free(M->rows);
    M->rows = NULL;
}

void matrice_gmp_set(matrice_gmp *M, int i, int j, int bit){
    if (bit) mpz_setbit(M->rows[i], (unsigned long)j);
    else mpz_clrbit(M->rows[i], (unsigned long)j);
}

int matrice_gmp_get(const matrice_gmp *M, int i, int j){
    return mpz_tstbit(M->rows[i], (unsigned long)j);
}

void matrice_gmp_depuis(matrice_gmp *M, unsigned int **A, int lignes, int colonnes){
    matrice_gmp_init(M, lignes, colonnes);
    for (int i = 0; i < lignes; i++)
        for (int j = 0; j < colonnes; j++)
            if (A[i][j] & 1) mpz_setbit(M->rows[i], (unsigned long)j); /* basic matrices may hold non-binary entries; only the LSB counts */
}

/* Row-wise: R[i] = XOR of the rows B[k] for which A[i][k] = 1 */
void produit_mat_gmp(matrice_gmp *R, const matrice_gmp *A, const matrice_gmp *B){
    for (int i = 0; i < A->lignes; i++) {
        mpz_set_ui(R->rows[i], 0);
        for (int k = 0; k < A->colonnes; k++)
            if (mpz_tstbit(A->rows[i], (unsigned long)k))
                mpz_xor(R->rows[i], R->rows[i], B->rows[k]);
    }
}

void produit_mat_vecteur_gmp(mpz_t y, const matrice_gmp *M, const mpz_t v){
    mpz_set_ui(y, 0);
    mpz_t tmp;
    mpz_init(tmp);
    for (int i = 0; i < M->lignes; i++) {
        mpz_and(tmp, M->rows[i], v);
        if (mpz_popcount(tmp) % 2) mpz_setbit(y, (unsigned long)i);
    }
    mpz_clear(tmp);
}
