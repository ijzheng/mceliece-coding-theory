#include "alea.h"
#include <stdlib.h>
#include <string.h>
#include "stern.h"

static void shuffle(int *a, int n){
    for (int i = n - 1; i > 0; i--) {
        int j = (int)alea_below((unsigned)(i + 1));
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
    if (p != 2 || l < 1 || l > 30 || l > r) return 0;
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
            if (alea_below(2)) X[nx++] = j; else Y[ny++] = j;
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

#include <math.h>
static double log_comb(int n, int k){
    if (k < 0 || k > n) return -1e100;
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);
}
/* expected log work: iterations x (enumeration + collisions) */
static void choix_parametres(int r, int n, int t, int *p_out, int *l_out){
    int k = n - r;
    double best = 1e100;
    *p_out = 2; *l_out = 10;
    for (int p = 2; p <= 3; p++)
        for (int l = 4; l <= 24 && l < r; l++) {
            if (t - 2 * p < 0 || r - l < t - 2 * p) continue;
            double logP = 2 * log_comb(k / 2, p) + log_comb(r - l, t - 2 * p)
                        - log_comb(n, t);
            double enum_cost = exp(log_comb(k / 2, p));
            double coll = exp(2 * log_comb(k / 2, p) - l * log(2.0));
            double work = -logP + log(enum_cost + coll + r);
            if (work < best) { best = work; *p_out = p; *l_out = l; }
        }
}

int stern_attaque_opt(mpz_t e, const mpz_t *H, int r, int n, int t,
                      int p, int l, long max_iterations, long *iterations){
    if (p <= 0) choix_parametres(r, n, t, &p, &l);
    if ((p != 2 && p != 3) || l < 1 || l > 30 || l > r || n >= 65536) return 0;
    int *perm = malloc(sizeof(int) * (size_t)n);
    int *pivot_col = malloc(sizeof(int) * (size_t)r);
    int *is_pivot = calloc((size_t)n, sizeof(int));
    int *X = malloc(sizeof(int) * (size_t)n);
    int *Y = malloc(sizeof(int) * (size_t)n);
    int *J = malloc(sizeof(int) * (size_t)r);
    mpz_t *rows = malloc(sizeof(mpz_t) * (size_t)r);
    mpz_t *cols = malloc(sizeof(mpz_t) * (size_t)n);
    for (int i = 0; i < r; i++) { mpz_init(rows[i]); mpz_set(rows[i], H[i]); }
    for (int j = 0; j < n; j++) mpz_init(cols[j]);
    mpz_t V; mpz_init(V);
    /* initial elimination (once) */
    for (int j = 0; j < n; j++) perm[j] = j;
    shuffle(perm, n);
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
    int found = 0;
    if (rank < r) goto fin;
    for (int j = 0; j < n; j++) {
        mpz_set_ui(cols[j], 0);
        for (int i = 0; i < r; i++)
            if (mpz_tstbit(rows[i], (unsigned long)j))
                mpz_setbit(cols[j], (unsigned long)i);
    }
    for (long iter = 1; iter <= max_iterations && !found; iter++) {
        *iterations = iter;
        if (iter > 1) {
            /* Canteaut-Chabaud: swap one pivot column with one
               information column instead of re-eliminating. */
            for (int tries = 0; tries < 100; tries++) {
                int i = (int)alea_below((unsigned)r);
                int j;
                do { j = (int)alea_below((unsigned)n); } while (is_pivot[j]);
                if (!mpz_tstbit(cols[j], (unsigned long)i)) continue;
                /* pivot on (i, j) in column form: every other column
                   with bit i set xors with cols[j]; cols[j] becomes e_i */
                for (int c = 0; c < n; c++)
                    if (c != j && mpz_tstbit(cols[c], (unsigned long)i)) {
                        mpz_xor(cols[c], cols[c], cols[j]);
                        mpz_setbit(cols[c], (unsigned long)i); /* row i unchanged */
                    }
                mpz_set_ui(cols[j], 0);
                mpz_setbit(cols[j], (unsigned long)i);
                is_pivot[pivot_col[i]] = 0;
                pivot_col[i] = j;
                is_pivot[j] = 1;
                break;
            }
        }
        int nx = 0, ny = 0;
        for (int j = 0; j < n; j++) if (!is_pivot[j]) {
            if (alea_below(2)) X[nx++] = j; else Y[ny++] = j;
        }
        for (int i = 0; i < r; i++) J[i] = i;
        shuffle(J, r);
        /* enumerate p-subsets (p = 2 or 3) of X and Y */
        paire *lists[2];
        int counts[2];
        for (int s = 0; s < 2; s++) {
            int *S = s ? Y : X, ns = s ? ny : nx;
            int cap = (p == 2) ? ns * (ns - 1) / 2
                               : ns * (ns - 1) * (ns - 2) / 6;
            lists[s] = malloc(sizeof(paire) * (size_t)(cap > 0 ? cap : 1));
            int c = 0;
            for (int a = 0; a < ns; a++)
                for (int b = a + 1; b < ns; b++)
                    for (int d = (p == 3 ? b + 1 : b); d < ns; d++) {
                        if (p == 2 && d != b) break;
                        unsigned int pi = 0;
                        for (int q = 0; q < l; q++) {
                            int bit = mpz_tstbit(cols[S[a]], (unsigned long)J[q])
                                    ^ mpz_tstbit(cols[S[b]], (unsigned long)J[q])
                                    ^ (p == 3 ? mpz_tstbit(cols[S[d]], (unsigned long)J[q]) : 0);
                            pi |= (unsigned int)bit << q;
                        }
                        lists[s][c].pi = pi;
                        lists[s][c].a = S[a];
                        lists[s][c].b = S[b] + (p == 3 ? (S[d] << 16) : 0);
                        c++;
                        if (p == 2) break;
                    }
            counts[s] = c;
            qsort(lists[s], (size_t)c, sizeof(paire), cmp_paire);
        }
        int i = 0, j = 0;
        while (i < counts[0] && j < counts[1] && !found) {
            if (lists[0][i].pi < lists[1][j].pi) { i++; continue; }
            if (lists[0][i].pi > lists[1][j].pi) { j++; continue; }
            int i2 = i, j2 = j;
            while (i2 < counts[0] && lists[0][i2].pi == lists[0][i].pi) i2++;
            while (j2 < counts[1] && lists[1][j2].pi == lists[1][j].pi) j2++;
            for (int a = i; a < i2 && !found; a++)
                for (int b = j; b < j2 && !found; b++) {
                    int colsA[3] = {lists[0][a].a, lists[0][a].b & 0xffff,
                                    lists[0][a].b >> 16};
                    int colsB[3] = {lists[1][b].a, lists[1][b].b & 0xffff,
                                    lists[1][b].b >> 16};
                    mpz_set_ui(V, 0);
                    for (int q = 0; q < p; q++) {
                        mpz_xor(V, V, cols[colsA[q]]);
                        mpz_xor(V, V, cols[colsB[q]]);
                    }
                    if ((int)mpz_popcount(V) != t - 2 * p) continue;
                    mpz_set_ui(e, 0);
                    for (int q = 0; q < p; q++) {
                        mpz_setbit(e, (unsigned long)colsA[q]);
                        mpz_setbit(e, (unsigned long)colsB[q]);
                    }
                    for (int q = 0; q < r; q++)
                        if (mpz_tstbit(V, (unsigned long)q))
                            mpz_setbit(e, (unsigned long)pivot_col[q]);
                    if ((int)mpz_popcount(e) == t) found = 1;
                }
            i = i2; j = j2;
        }
        free(lists[0]); free(lists[1]);
    }
fin:
    mpz_clear(V);
    for (int i = 0; i < r; i++) mpz_clear(rows[i]);
    for (int j = 0; j < n; j++) mpz_clear(cols[j]);
    free(rows); free(cols);
    free(perm); free(pivot_col); free(is_pivot); free(X); free(Y); free(J);
    return found;
}
