#include <stdio.h>
#include <stdlib.h>
#include "polynome.h"
#include "corps.h"

/* Tests for the Rabin irreducibility test in polynome.c.
   Added 2027-01-01 together with the implementation. */

static int failures = 0;

static void check(const char *name, unsigned int bits, int deg, int expected){
    unsigned int L[32] = {0};
    for (int i = 0; i <= deg; i++) L[i] = (bits >> i) & 1;
    int got = estIrreductible(L, (unsigned int)deg);
    printf("%-28s deg=%2d  irreductible=%d  attendu=%d  %s\n",
           name, deg, got, expected, got == expected ? "OK" : "ECHEC");
    if (got != expected) failures++;
}

/* Brute-force reference: trial division by every polynomial of
   degree 1..deg/2 over F2. */
static int deg_bits(unsigned int p){ int d=-1; while(p){d++; p>>=1;} return d; }
static unsigned int mod_ref(unsigned int a, unsigned int g){
    int dg = deg_bits(g);
    while (deg_bits(a) >= dg) a ^= g << (deg_bits(a) - dg);
    return a;
}
static int irreductible_ref(unsigned int g){
    int n = deg_bits(g);
    if (n < 1) return 0;
    for (unsigned int d = 2; deg_bits(d) <= n/2; d++)
        if (mod_ref(g, d) == 0) return 0;
    return 1;
}

int main(void){
    /* Known irreducible polynomials */
    check("x+1",            0x3,  1, 1);
    check("x^2+x+1",        0x7,  2, 1);
    check("x^3+x+1",        0xb,  3, 1);
    check("x^4+x+1",        0x13, 4, 1);
    check("x^8+x^4+x^3+x+1 (AES)", 0x11b, 8, 1);
    /* Known reducible polynomials */
    check("x^2+1=(x+1)^2",  0x5,  2, 0);
    check("x^4+x^2+1=(x^2+x+1)^2", 0x15, 4, 0);
    check("x^4+1",          0x11, 4, 0);
    check("x^6+x^3+1 (Phi_9)", 0x49, 6, 1); /* ord_9(2)=6, irreducible */
    check("x^3+x (divisible par x)", 0xa, 3, 0);
    /* Every primitive polynomial in corps.c's table must test irreducible */
    for (unsigned int n = 2; n <= 30; n++) {
        char name[32];
        snprintf(name, sizeof name, "primitif deg %u", n);
        check(name, Poly_Primitif(n), (int)n, 1);
    }
    /* Exhaustive cross-check against trial division, degrees 1..10 */
    int total = 0, mismatch = 0;
    for (unsigned int g = 2; g < (1u << 11); g++) {
        int n = deg_bits(g);
        unsigned int L[32] = {0};
        for (int i = 0; i <= n; i++) L[i] = (g >> i) & 1;
        total++;
        if (estIrreductible(L, (unsigned int)n) != irreductible_ref(g))
            mismatch++;
    }
    printf("verification exhaustive deg<=10: %d polynomes, %d desaccords\n",
           total, mismatch);
    if (mismatch) failures += mismatch;
    printf(failures ? "RESULTAT: %d ECHEC(S)\n" : "RESULTAT: tout passe\n",
           failures);
    return failures != 0;
}
