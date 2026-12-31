#ifndef MATRICE_GMP_H
#define MATRICE_GMP_H
#include <gmp.h>
/* Binary matrices with GMP bitset rows: row i is an mpz_t whose bit j is
   the entry (i, j). Added 2027-01-01; the basic unsigned-int** version
   stays in matrice.c. */
typedef struct {
    int lignes;
    int colonnes;
    mpz_t *rows;
} matrice_gmp;

void matrice_gmp_init(matrice_gmp *M, int lignes, int colonnes);
void matrice_gmp_clear(matrice_gmp *M);
void matrice_gmp_set(matrice_gmp *M, int i, int j, int bit);
int  matrice_gmp_get(const matrice_gmp *M, int i, int j);
/* Convert from the basic unsigned int** representation */
void matrice_gmp_depuis(matrice_gmp *M, unsigned int **A, int lignes, int colonnes);
/* R = A * B over F2; A is a x b, B is b x c, R is a x c (R pre-initialised) */
void produit_mat_gmp(matrice_gmp *R, const matrice_gmp *A, const matrice_gmp *B);
/* y = M * v over F2; v packed in an mpz_t (bit j), result bits in y */
void produit_mat_vecteur_gmp(mpz_t y, const matrice_gmp *M, const mpz_t v);
#endif
