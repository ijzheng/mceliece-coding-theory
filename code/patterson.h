#ifndef PATTERSON_H
#define PATTERSON_H
/* Patterson decoding for binary Goppa codes, added 2027-01-01.
   The original project did not implement decryption, and its H_prime
   does not define a standard Goppa code (it multiplies by g(l_i)
   instead of dividing, and zero coefficients act as 1 in valeur_pol),
   so this module builds the code correctly and independently:
   locators l_i in F_{2^m}, Goppa polynomial g of degree t with
   coefficients in F_{2^m} (here: binary coefficients, irreducible
   over F_{2^m}), parity-check entries l_i^j / g(l_i).
   Polynomials are coefficient arrays, constant term first. */
typedef struct {
    int m, t, n;
    unsigned int *exp_tab, *log_tab;
    unsigned int *g;    /* t+1 coefficients */
    unsigned int *loc;  /* n locators */
} goppa_code;

int  goppa_init(goppa_code *C, int m, int t, int n,
                const unsigned int *g_coeffs, const unsigned int *locators);
void goppa_clear(goppa_code *C);
unsigned int goppa_g_eval(const goppa_code *C, unsigned int x); /* g(x), must be != 0 at locators */
/* Binary parity-check matrix rows (m*t rows, bit j = column j), mpz-free:
   rows_out[i] is a malloc'ed array of n bits; caller frees. */
unsigned int **goppa_matrice_controle(const goppa_code *C);
/* Patterson decode received word r (n bits): writes error e (n bits),
   returns its Hamming weight, or -1 on failure. */
int patterson_decode(const goppa_code *C, const unsigned int *r, unsigned int *e);
#endif
