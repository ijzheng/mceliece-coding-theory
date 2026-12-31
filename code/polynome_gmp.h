#ifndef POLYNOME_GMP_H
#define POLYNOME_GMP_H
#include <gmp.h>
/* Rabin irreducibility test over F2[x] with GMP: the polynomial is packed
   into an mpz_t, bit i = coefficient of x^i, any degree.
   Added 2027-01-01; the basic unsigned-int version stays in polynome.c. */
int estIrreductible_gmp(const mpz_t g);
#endif
