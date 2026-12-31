#include "polynome_gmp.h"

/* Remainder of a modulo g in F2[x] (g != 0), result in r */
static void mod_gmp(mpz_t r, const mpz_t a, const mpz_t g){
    mpz_set(r, a);
    long dg = (long)mpz_sizeinbase(g, 2) - 1;
    mpz_t shifted;
    mpz_init(shifted);
    while (mpz_sizeinbase(r, 2) > 1 || mpz_tstbit(r, 0)) {
        long dr = (long)mpz_sizeinbase(r, 2) - 1;
        if (dr < dg) break;
        mpz_mul_2exp(shifted, g, (unsigned long)(dr - dg));
        mpz_xor(r, r, shifted);
    }
    mpz_clear(shifted);
}

/* (a * b) mod g in F2[x], result in r */
static void mul_mod_gmp(mpz_t r, const mpz_t a, const mpz_t b, const mpz_t g){
    mpz_t acc, aa;
    mpz_inits(acc, aa, NULL);
    mod_gmp(aa, a, g);
    long db = (long)mpz_sizeinbase(b, 2);
    for (long i = 0; i < db; i++) {
        if (mpz_tstbit(b, (unsigned long)i)) mpz_xor(acc, acc, aa);
        mpz_mul_2exp(aa, aa, 1);
        mod_gmp(aa, aa, g);
    }
    mpz_set(r, acc);
    mpz_clears(acc, aa, NULL);
}

static void pgcd_gmp(mpz_t r, const mpz_t a, const mpz_t b){
    mpz_t x, y, rem;
    mpz_inits(x, y, rem, NULL);
    mpz_set(x, a); mpz_set(y, b);
    while (mpz_cmp_ui(y, 0) != 0) {
        mod_gmp(rem, x, y);
        mpz_set(x, y);
        mpz_set(y, rem);
    }
    mpz_set(r, x);
    mpz_clears(x, y, rem, NULL);
}

/* x^(2^k) mod g in r, by k successive squarings */
static void x_pow_2k_mod_gmp(mpz_t r, unsigned long k, const mpz_t g){
    mpz_set_ui(r, 2); /* x */
    for (unsigned long i = 0; i < k; i++)
        mul_mod_gmp(r, r, r, g);
}

int estIrreductible_gmp(const mpz_t g){
    if (mpz_cmp_ui(g, 0) == 0) return 0;
    long n = (long)mpz_sizeinbase(g, 2) - 1;
    if (n == 0) return 0;
    if (n == 1) return 1;
    if (!mpz_tstbit(g, 0)) return 0; /* divisible by x */
    mpz_t tmp, d;
    mpz_inits(tmp, d, NULL);
    int ok = 0;
    x_pow_2k_mod_gmp(tmp, (unsigned long)n, g);
    if (mpz_cmp_ui(tmp, 2) != 0) goto fin;
    long m = n;
    for (long p = 2; p * p <= m; p++) {
        if (m % p == 0) {
            x_pow_2k_mod_gmp(tmp, (unsigned long)(n / p), g);
            if (mpz_tstbit(tmp, 1)) mpz_clrbit(tmp, 1); else mpz_setbit(tmp, 1); /* tmp XOR x */
            pgcd_gmp(d, g, tmp);
            if (mpz_cmp_ui(d, 1) != 0) goto fin;
            while (m % p == 0) m /= p;
        }
    }
    if (m > 1) { /* remaining prime factor */
        x_pow_2k_mod_gmp(tmp, (unsigned long)(n / m), g);
        if (mpz_tstbit(tmp, 1)) mpz_clrbit(tmp, 1); else mpz_setbit(tmp, 1);
        pgcd_gmp(d, g, tmp);
        if (mpz_cmp_ui(d, 1) != 0) goto fin;
    }
    ok = 1;
fin:
    mpz_clears(tmp, d, NULL);
    return ok;
}
