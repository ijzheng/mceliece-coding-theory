#include <stdlib.h>
#include <string.h>
#include "stern.h"

static void shuffle(int *a, int n){
    for (int i = n - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        int tmp = a[i]; a[i] = a[j]; a[j] = tmp;
    }
}

/* RREF of G (k x n) to find pivot columns; H rows = for each free
   column f, the vector with 1 at f and RREF entries at pivot columns. */
int matrice_controle(mpz_t *H, const mpz_t *G, int k, int n){
    mpz_t *rows = malloc(sizeof(mpz_t) * (size_t)k);
    for (int i = 0; i < k; i++) { mpz_init(rows[i]); mpz_set(rows[i], G[i]); }
    int *pivot_col = malloc(sizeof(int) * (size_t)k);
    int *is_pivot = calloc((size_t)n, sizeof(int));
    int rank = 0;
    for (int col = 0; col < n && rank < k; col++) {
        int sel = -1;
        for (int i = rank; i < k; i++)
            if (mpz_tstbit(rows[i], (unsigned long)col)) { sel = i; break; }
        if (sel < 0) continue;
        mpz_swap(rows[rank], rows[sel]);
        for (int i = 0; i < k; i++)
            if (i != rank && mpz_tstbit(rows[i], (unsigned long)col))
                mpz_xor(rows[i], rows[i], rows[rank]);
        pivot_col[rank] = col;
        is_pivot[col] = 1;
        rank++;
    }
    if (rank < k) {
        for (int i = 0; i < k; i++) mpz_clear(rows[i]);
        free(rows); free(pivot_col); free(is_pivot);
        return -1;
    }
    int r = 0;
    for (int col = 0; col < n; col++) {
        if (is_pivot[col]) continue;
        mpz_init(H[r]);
        mpz_setbit(H[r], (unsigned long)col);
        for (int i = 0; i < k; i++)
            if (mpz_tstbit(rows[i], (unsigned long)col))
                mpz_setbit(H[r], (unsigned long)pivot_col[i]);
        r++;
    }
    for (int i = 0; i < k; i++) mpz_clear(rows[i]);
    free(rows); free(pivot_col); free(is_pivot);
    return r;
}

typedef struct { unsigned int pi; int a; int b; } paire;
static int cmp_paire(const void *x, const void *y){
    unsigned int px = ((const paire *)x)->pi, py = ((const paire *)y)->pi;
    return (px > py) - (px < py);
}

int stern_attaque(mpz_t e, const mpz_t *H, int r, int n, int t,
                  int p, int l, long max_iterations, long *iterations){
    if (p != 2) return 0; /* enumeration implemented for p = 2 */
    int *perm = malloc(sizeof(int) * (size_t)n);
    int *pivot_col = malloc(sizeof(int) * (size_t)r);
    int *is_pivot = malloc(sizeof(int) * (size_t)n);
    int *X = malloc(sizeof(int) * (size_t)n);
    int *Y = malloc(sizeof(int) * (size_t)n);
    int *J = malloc(sizeof(int) * (size_t)r);
    mpz_t *rows = malloc(sizeof(mpz_t) * (size_t)r);
    mpz_t *cols = malloc(sizeof(mpz_t) * (size_t)n);
    for (int i = 0; i < r; i++) mpz_init(rows[i]);
    for (int j = 0; j < n; j++) mpz_init(cols[j]);
    mpz_t V;
    mpz_init(V);
    int found = 0;

    for (long iter = 1; iter <= max_iterations && !found; iter++) {
        *iterations = iter;
        for (int j = 0; j < n; j++) perm[j] = j;
        shuffle(perm, n);
        for (int i = 0; i < r; i++) mpz_set(rows[i], H[i]);
        memset(is_pivot, 0, sizeof(int) * (size_t)n);
        int rank = 0;
        for (int idx = 0; idx < n && rank < r; idx++) {
            int col = perm[idx], sel = -1;
            for (int i = rank; i < r; i++)
                if (mpz_tstbit(rows[i], (unsigned long)col)) { sel = i; break; }
            if (sel < 0) continue;
            mpz_swap(rows[rank], rows[sel]);
            for (int i = 0; i < r; i++)
                if (i != rank && mpz_tstbit(rows[i], (unsigned long)col))
                    mpz_xor(rows[i], rows[i], rows[rank]);
            pivot_col[rank] = col;
            is_pivot[col] = 1;
            rank++;
        }
        if (rank < r) continue;
        /* columns of the transformed matrix, as r-bit vectors */
        for (int j = 0; j < n; j++) {
            mpz_set_ui(cols[j], 0);
            for (int i = 0; i < r; i++)
                if (mpz_tstbit(rows[i], (unsigned long)j))
                    mpz_setbit(cols[j], (unsigned long)i);
        }
        int nx = 0, ny = 0;
        for (int j = 0; j < n; j++) if (!is_pivot[j]) {
            if (rand() & 1) X[nx++] = j; else Y[ny++] = j;
        }
        for (int i = 0; i < r; i++) J[i] = i;
        shuffle(J, r);
        /* enumerate p=2 subsets of X and Y, pi = projection on J[0..l) */
        int capx = nx * (nx - 1) / 2, capy = ny * (ny - 1) / 2;
        paire *lx = malloc(sizeof(paire) * (size_t)(capx > 0 ? capx : 1));
        paire *ly = malloc(sizeof(paire) * (size_t)(capy > 0 ? capy : 1));
        int cx = 0, cy = 0;
        for (int s = 0; s < 2; s++) {
            int *S = s ? Y : X, ns = s ? ny : nx;
            paire *L = s ? ly : lx;
            int c = 0;
            for (int i = 0; i < ns; i++)
                for (int j = i + 1; j < ns; j++) {
                    unsigned int pi = 0;
                    for (int q = 0; q < l; q++) {
                        int bit = mpz_tstbit(cols[S[i]], (unsigned long)J[q])
                                ^ mpz_tstbit(cols[S[j]], (unsigned long)J[q]);
                        pi |= (unsigned int)bit << q;
                    }
                    L[c++] = (paire){pi, S[i], S[j]};
                }
            if (s) cy = c; else cx = c;
        }
        qsort(lx, (size_t)cx, sizeof(paire), cmp_paire);
        qsort(ly, (size_t)cy, sizeof(paire), cmp_paire);
        int i = 0, j = 0;
        while (i < cx && j < cy && !found) {
            if (lx[i].pi < ly[j].pi) { i++; continue; }
            if (lx[i].pi > ly[j].pi) { j++; continue; }
            int i2 = i, j2 = j;
            while (i2 < cx && lx[i2].pi == lx[i].pi) i2++;
            while (j2 < cy && ly[j2].pi == ly[j].pi) j2++;
            for (int a = i; a < i2 && !found; a++)
                for (int b = j; b < j2 && !found; b++) {
                    mpz_xor(V, cols[lx[a].a], cols[lx[a].b]);
                    mpz_xor(V, V, cols[ly[b].a]);
                    mpz_xor(V, V, cols[ly[b].b]);
                    if ((int)mpz_popcount(V) != t - 2 * p) continue;
                    mpz_set_ui(e, 0);
                    mpz_setbit(e, (unsigned long)lx[a].a);
                    mpz_setbit(e, (unsigned long)lx[a].b);
                    mpz_setbit(e, (unsigned long)ly[b].a);
                    mpz_setbit(e, (unsigned long)ly[b].b);
                    for (int q = 0; q < r; q++)
                        if (mpz_tstbit(V, (unsigned long)q))
                            mpz_setbit(e, (unsigned long)pivot_col[q]);
                    if ((int)mpz_popcount(e) == t) found = 1;
                }
            i = i2; j = j2;
        }
        free(lx); free(ly);
    }
    mpz_clear(V);
    for (int i = 0; i < r; i++) mpz_clear(rows[i]);
    for (int j = 0; j < n; j++) mpz_clear(cols[j]);
    free(rows); free(cols);
    free(perm); free(pivot_col); free(is_pivot); free(X); free(Y); free(J);
    return found;
}
