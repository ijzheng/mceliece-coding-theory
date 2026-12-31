#ifndef POLYNOME_H
#define POLYNOME_H
int max(int a, int b);
int min(int a, int b);
unsigned int * Add_pol(unsigned int * p1, int d1, unsigned int * p2, int d2, unsigned int q);
unsigned int * Mul_monome(unsigned int * p, int deg_p, int deg_m, int coeff_m, int q);
unsigned int * Carre_pol(unsigned int *p, int deg_p, int q);
unsigned int inverse_element_pol(unsigned int x, unsigned int q);
unsigned int * div_pol(unsigned int *p1, unsigned int *p2, unsigned int d1, unsigned int d2, int q);
/* Rabin irreducibility test over F2[x]; L[0..deg_pol], constant term first */
int estIrreductible(unsigned int * L, unsigned int deg_pol);
#endif
