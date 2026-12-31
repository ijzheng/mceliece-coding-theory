#include <stdlib.h>
#include <string.h>
#include "patterson.h"
#include "corps.h"

/* ---- field F_{2^m} via log/exp tables ---- */
static unsigned int fmul(const goppa_code *C, unsigned int a, unsigned int b){
    if (a == 0 || b == 0) return 0;
    unsigned int q1 = (1u << C->m) - 1;
    return C->exp_tab[(C->log_tab[a] + C->log_tab[b]) % q1];
}
static unsigned int fdiv(const goppa_code *C, unsigned int a, unsigned int b){
    if (a == 0) return 0;
    unsigned int q1 = (1u << C->m) - 1;
    return C->exp_tab[(C->log_tab[a] + q1 - C->log_tab[b]) % q1];
}
static unsigned int fpow(const goppa_code *C, unsigned int a, unsigned int e){
    if (a == 0) return 0;
    if (e == 0) return 1;
    unsigned int q1 = (1u << C->m) - 1;
    return C->exp_tab[(C->log_tab[a] * e) % q1];
}

int goppa_init(goppa_code *C, int m, int t, int n,
               const unsigned int *g_coeffs, const unsigned int *locators){
    C->m = m; C->t = t; C->n = n;
    unsigned int q = 1u << m;
    Initialisation_Tab_Exp_Log(&C->exp_tab, &C->log_tab, q);
    Corps_Fini_Pol_Exp(C->exp_tab, C->log_tab, Poly_Primitif((unsigned int)m), q);
    C->g = malloc(sizeof(unsigned int) * (size_t)(t + 1));
    memcpy(C->g, g_coeffs, sizeof(unsigned int) * (size_t)(t + 1));
    C->loc = malloc(sizeof(unsigned int) * (size_t)n);
    memcpy(C->loc, locators, sizeof(unsigned int) * (size_t)n);
    return 0;
}
void goppa_clear(goppa_code *C){
    Liberer_Tab_Exp_Log(&C->exp_tab, &C->log_tab);
    free(C->g); free(C->loc);
}

static unsigned int peval(const goppa_code *C, const unsigned int *p, int deg,
                          unsigned int x){
    unsigned int acc = 0, pw = 1;
    for (int i = 0; i <= deg; i++) {
        acc ^= fmul(C, p[i], pw);
        pw = fmul(C, pw, x);
    }
    return acc;
}

unsigned int goppa_g_eval(const goppa_code *C, unsigned int x){
    return peval(C, C->g, C->t, x);
}
unsigned int **goppa_matrice_controle(const goppa_code *C){
    int rows = C->m * C->t;
    unsigned int **H = malloc(sizeof(unsigned int *) * (size_t)rows);
    for (int i = 0; i < rows; i++)
        H[i] = calloc((size_t)C->n, sizeof(unsigned int));
    for (int j = 0; j < C->n; j++) {
        unsigned int inv_g = fdiv(C, 1, peval(C, C->g, C->t, C->loc[j]));
        unsigned int pw = 1;
        for (int i = 0; i < C->t; i++) {
            unsigned int v = fmul(C, pw, inv_g);
            for (int s = 0; s < C->m; s++)
                H[i * C->m + s][j] = (v >> s) & 1;
            pw = fmul(C, pw, C->loc[j]);
        }
    }
    return H;
}

/* ---- polynomials over F_{2^m}, arrays of size t+1 (deg <= t) ---- */
static int pdeg(const unsigned int *p, int t){
    for (int i = t; i >= 0; i--) if (p[i]) return i;
    return -1;
}
static void pmul(const goppa_code *C, unsigned int *r,
                 const unsigned int *a, const unsigned int *b){
    int t = C->t;
    unsigned int tmp[64] = {0};
    for (int i = 0; i <= t; i++) if (a[i])
        for (int j = 0; j <= t && i + j < 64; j++) if (b[j])
            tmp[i + j] ^= fmul(C, a[i], b[j]);
    memset(r, 0, sizeof(unsigned int) * 64);
    memcpy(r, tmp, sizeof tmp);
}
/* r = a mod g */
static void pmod_g(const goppa_code *C, unsigned int *r, const unsigned int *a){
    int t = C->t;
    unsigned int tmp[64] = {0};
    memcpy(tmp, a, sizeof tmp);
    for (int d = 63; d >= t; d--) {
        if (tmp[d] == 0) continue;
        unsigned int coef = fdiv(C, tmp[d], C->g[t]);
        for (int i = 0; i <= t; i++)
            tmp[d - t + i] ^= fmul(C, coef, C->g[i]);
    }
    memset(r, 0, sizeof(unsigned int) * (size_t)(t + 1));
    memcpy(r, tmp, sizeof(unsigned int) * (size_t)t);
}
/* quotient and remainder of a by b (deg b >= 0), arrays size t+1 */
static void pdivmod(const goppa_code *C, unsigned int *quo, unsigned int *rem,
                    const unsigned int *a, const unsigned int *b){
    int t = C->t;
    unsigned int tmp[64] = {0};
    memcpy(tmp, a, sizeof(unsigned int) * (size_t)(t + 1));
    memset(quo, 0, sizeof(unsigned int) * (size_t)(t + 1));
    int db = pdeg(b, t);
    for (int d = t; d >= db; d--) {
        if (tmp[d] == 0) continue;
        unsigned int coef = fdiv(C, tmp[d], b[db]);
        quo[d - db] = coef;
        for (int i = 0; i <= db; i++)
            tmp[d - db + i] ^= fmul(C, coef, b[i]);
    }
    memset(rem, 0, sizeof(unsigned int) * (size_t)(t + 1));
    memcpy(rem, tmp, sizeof(unsigned int) * (size_t)(t + 1));
}
/* inverse of a modulo g (a != 0), via extended Eucldiean algorithm */
static void pinv_mod_g(const goppa_code *C, unsigned int *r, const unsigned int *a){
    int t = C->t;
    unsigned int r0[64] = {0}, r1[64] = {0}, s0[64] = {0}, s1[64] = {0};
    memcpy(r0, C->g, sizeof(unsigned int) * (size_t)(t + 1));
    memcpy(r1, a, sizeof(unsigned int) * (size_t)(t + 1));
    s1[0] = 1;
    while (pdeg(r1, t) > 0) {
        unsigned int quo[64], rem[64], prod[64], ns[64];
        pdivmod(C, quo, rem, r0, r1);
        pmul(C, prod, quo, s1);
        for (int i = 0; i < 64; i++) ns[i] = s0[i] ^ prod[i];
        memcpy(r0, r1, sizeof r0); memcpy(s0, s1, sizeof s0);
        memcpy(r1, rem, sizeof r1); memcpy(s1, ns, sizeof s1);
    }
    /* s1 * a = r1 (constant): inverse = s1 / r1[0] */
    memset(r, 0, sizeof(unsigned int) * (size_t)(t + 1));
    for (int i = 0; i <= t; i++) r[i] = fdiv(C, s1[i], r1[0]);
}
/* sqrt of a modulo g: squaring is F2-linear, solve the linear system
   over F2 for the t*m unknown bits of the root (deg < t). */
static void psqrt_mod_g(const goppa_code *C, unsigned int *r, const unsigned int *a){
    int t = C->t, m = C->m, N = t * m;
    unsigned char *mat = calloc((size_t)N * (N + 1), 1);
    for (int j = 0; j < t; j++)
        for (int bit = 0; bit < m; bit++) {
            unsigned int b[64] = {0}, b2[64], red[64];
            b[j] = 1u << bit;
            pmul(C, b2, b, b);
            pmod_g(C, red, b2);
            int col = j * m + bit;
            for (int ci = 0; ci < t; ci++)
                for (int bb = 0; bb < m; bb++)
                    mat[(ci * m + bb) * (N + 1) + col] = (red[ci] >> bb) & 1;
        }
    for (int ci = 0; ci < t; ci++)
        for (int bb = 0; bb < m; bb++)
            mat[(ci * m + bb) * (N + 1) + N] = (a[ci] >> bb) & 1;
    int *where = malloc(sizeof(int) * (size_t)N);
    for (int i = 0; i < N; i++) where[i] = -1;
    int row = 0;
    for (int col = 0; col < N && row < N; col++) {
        int sel = -1;
        for (int i = row; i < N; i++)
            if (mat[i * (N + 1) + col]) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j <= N; j++) {
            unsigned char tmp = mat[row * (N + 1) + j];
            mat[row * (N + 1) + j] = mat[sel * (N + 1) + j];
            mat[sel * (N + 1) + j] = tmp;
        }
        where[col] = row;
        for (int i = 0; i < N; i++)
            if (i != row && mat[i * (N + 1) + col])
                for (int j = col; j <= N; j++)
                    mat[i * (N + 1) + j] ^= mat[row * (N + 1) + j];
        row++;
    }
    memset(r, 0, sizeof(unsigned int) * (size_t)(t + 1));
    for (int j = 0; j < t; j++) {
        unsigned int v = 0;
        for (int bit = 0; bit < m; bit++) {
            int col = j * m + bit;
            if (where[col] >= 0 && mat[where[col] * (N + 1) + N])
                v |= 1u << bit;
        }
        r[j] = v;
    }
    free(mat); free(where);
}

int patterson_decode(const goppa_code *C, const unsigned int *r, unsigned int *e){
    int t = C->t;
    memset(e, 0, sizeof(unsigned int) * (size_t)C->n);
    /* syndrome s(x) = sum_i r_i / (x - l_i) mod g */
    unsigned int s[64] = {0};
    for (int i = 0; i < C->n; i++) {
        if (!r[i]) continue;
        unsigned int li = C->loc[i];
        unsigned int gli = peval(C, C->g, t, li);
        unsigned int num[64] = {0}, quo[64], rem[64], denom[64] = {0};
        memcpy(num, C->g, sizeof(unsigned int) * (size_t)(t + 1));
        num[0] ^= gli;
        denom[0] = li; denom[1] = 1; /* x + l_i */
        pdivmod(C, quo, rem, num, denom);
        for (int j = 0; j <= t; j++) s[j] ^= fdiv(C, quo[j], gli);
    }
    if (pdeg(s, t) < 0) return 0;
    unsigned int sinv[64], expr[64], T[64];
    pinv_mod_g(C, sinv, s);
    memcpy(expr, sinv, sizeof expr);
    expr[1] ^= 1; /* s^{-1} + x */
    psqrt_mod_g(C, T, expr);
    /* EEA on (g, T) until deg remainder <= t/2: a = remainder, b = cofactor */
    unsigned int r0[64] = {0}, r1[64] = {0}, s0[64] = {0}, s1[64] = {0};
    memcpy(r0, C->g, sizeof(unsigned int) * (size_t)(t + 1));
    memcpy(r1, T, sizeof(unsigned int) * (size_t)(t + 1));
    s1[0] = 1;
    while (pdeg(r1, t) > t / 2) {
        unsigned int quo[64], rem[64], prod[64], ns[64];
        pdivmod(C, quo, rem, r0, r1);
        pmul(C, prod, quo, s1);
        for (int i = 0; i < 64; i++) ns[i] = s0[i] ^ prod[i];
        memcpy(r0, r1, sizeof r0); memcpy(s0, s1, sizeof s0);
        memcpy(r1, rem, sizeof r1); memcpy(s1, ns, sizeof s1);
    }
    /* sigma = a^2 + x b^2 */
    unsigned int a2[64], b2[64], sigma[64] = {0};
    pmul(C, a2, r1, r1);
    pmul(C, b2, s1, s1);
    for (int i = 0; i <= t; i++) sigma[i] ^= a2[i];
    for (int i = 0; i < t; i++) sigma[i + 1] ^= b2[i];
    int weight = 0;
    for (int i = 0; i < C->n; i++)
        if (peval(C, sigma, t, C->loc[i]) == 0) { e[i] = 1; weight++; }
    if (weight > t) return -1;
    /* verify: syndrome of r+e must vanish */
    unsigned int check[64] = {0};
    for (int i = 0; i < C->n; i++) {
        if (!(r[i] ^ e[i])) continue;
        unsigned int li = C->loc[i];
        unsigned int gli = peval(C, C->g, t, li);
        unsigned int num[64] = {0}, quo[64], rem[64], denom[64] = {0};
        memcpy(num, C->g, sizeof(unsigned int) * (size_t)(t + 1));
        num[0] ^= gli;
        denom[0] = li; denom[1] = 1;
        pdivmod(C, quo, rem, num, denom);
        for (int j = 0; j <= t; j++) check[j] ^= fdiv(C, quo[j], gli);
    }
    if (pdeg(check, t) >= 0) return -1;
    (void)fpow;
    return weight;
}
