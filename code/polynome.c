#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "corps.h"

//Ce fichier contient les fonctions pour des opérations de polynômes 
//Le but est de tester si un polynome est irréductible

//////////////////Fonction max et min/////////////////
int max(int a, int b){
	if (b>a){
		return b;
	}
	return a;
}

int min(int a, int b){
	if (b<a){
		return b;
	}
	return a;
} 

//////////////////Addition de deux polynomes p1 de deg d1 et p2 de deg d2 dans F_q//////////////////
//////////////////Retourner p1+p2////

unsigned int * Add_pol(unsigned int * p1, int d1, unsigned int * p2, int d2,unsigned int q){
    /* fixed 2027-01-01: allocation and loops were off by one */
    int degmax = max(d1,d2);
    unsigned int *resultat = (unsigned int*)calloc(degmax + 1, sizeof(unsigned int));
    for (int i=0;i<=degmax;i++){
        unsigned int a = (i<=d1) ? p1[i] : 0;
        unsigned int b = (i<=d2) ? p2[i] : 0;
        resultat[i] = (a + b) % q;
    }
    return resultat;
}

//////////////////Multiplier un polynome dans Fq par un monome dans F_q//////////////////
//Le monôme est representé par son coeff coeff_m et son degré deg_m
unsigned int * Mul_monome(unsigned int * p, int deg_p,int deg_m,int coeff_m,int q){
    unsigned int *resultat = (unsigned int*)calloc(deg_m+deg_p+1, sizeof(unsigned int));
    for (int i=0;i<=deg_p;i++){
        resultat[i+deg_m] = (unsigned int)((p[i] * (unsigned int)coeff_m) % (unsigned int)q);
    }
    return resultat;
}


/////Calculer le carré d'un polynôme dans F_q (q puissance de 2)////////
unsigned int * Carre_pol(unsigned int *p, int deg_p,int q){
    unsigned int *resultat = (unsigned int*)calloc(2*deg_p+1, sizeof(unsigned int));
    for  (int i=0;i<=deg_p;i++){
        resultat[i*2]=(p[i]*p[i])%(unsigned int)q;
    }
    return resultat;
}


///////////L'algo d'euclide entendu pour trouver l'inverse d'un élément dans F_q///////
/* Implemented 2027-01-01: inverse of x modulo the prime q, by the
   extended Euclidean algorithm; returns 0 if x = 0 mod q. */
unsigned int inverse_element_pol(unsigned int x, unsigned int q){
    long long a = (long long)(x % q), mod = (long long)q;
    long long u = 1, v = 0;
    while (a > 1) {
        long long quot = mod / a;
        long long tmp = mod - quot * a; mod = a; a = tmp;
        tmp = v - quot * u; v = u; u = tmp;
    }
    if (a != 1) return 0;
    if (u < 0) u += (long long)q;
    return (unsigned int)u;
}



//////////////////division de p1 par p2 dans F_q, retourner le reste//////////////////
/* Implemented 2027-01-01: remainder of p1 divided by p2 in F_q[x]
   (q prime), coefficients constant-first; returns an array of
   d2 coefficients (degree < d2), or NULL if p2 is zero. */
unsigned int * div_pol(unsigned int *p1, unsigned int *p2, unsigned int d1, unsigned int d2,int q){
    if (d2 == 0 && p2[0] % (unsigned int)q == 0) return NULL;
    unsigned int *r = calloc(d1 + 1, sizeof(unsigned int));
    for (unsigned int i = 0; i <= d1; i++) r[i] = p1[i] % (unsigned int)q;
    unsigned int inv_lead = inverse_element_pol(p2[d2] % (unsigned int)q, (unsigned int)q);
    for (int i = (int)d1; i >= (int)d2; i--) {
        unsigned int coef = (r[i] * inv_lead) % (unsigned int)q;
        if (coef == 0) continue;
        for (unsigned int j = 0; j <= d2; j++)
            r[i - (int)d2 + (int)j] =
                (r[i - (int)d2 + (int)j] + (unsigned int)q
                 - coef * (p2[j] % (unsigned int)q) % (unsigned int)q) % (unsigned int)q;
    }
    unsigned int *reste = calloc(d2 > 0 ? d2 : 1, sizeof(unsigned int));
    for (unsigned int i = 0; i < d2; i++) reste[i] = r[i];
    free(r);
    return reste;
}



//exponentiation modulaire pour calculer x^{q^n} mod g///////



//////////////////pgcd de deux pol p1 et p2//////////////////





//////////////////test irréductibilité (Rabin)//////////////////
/* Added 2027-01-01: the original estIrreductible was a stub (degree 1
   only). This is a complete Rabin irreducibility test over F2[x].
   Polynomials are packed into unsigned int, bit i = coefficient of x^i,
   so degrees up to 31 are supported. */

static int degre_bits(unsigned int p){
    int d = -1;
    while (p) { d++; p >>= 1; }
    return d;
}

/* Remainder of a modulo g in F2[x] (g != 0) */
static unsigned int mod_bits(unsigned int a, unsigned int g){
    int dg = degre_bits(g);
    while (degre_bits(a) >= dg)
        a ^= g << (degre_bits(a) - dg);
    return a;
}

/* (a * b) mod g in F2[x], via shift-and-xor with reduction at each step */
static unsigned int mul_mod_bits(unsigned int a, unsigned int b, unsigned int g){
    unsigned int r = 0;
    a = mod_bits(a, g);
    while (b) {
        if (b & 1) r ^= a;
        b >>= 1;
        a = mod_bits(a << 1, g);
    }
    return r;
}

/* gcd in F2[x] by Euclid's algorithm */
static unsigned int pgcd_bits(unsigned int a, unsigned int b){
    while (b) {
        unsigned int r = mod_bits(a, b);
        a = b;
        b = r;
    }
    return a;
}

/* x^(2^k) mod g, by k successive squarings */
static unsigned int x_pow_2k_mod(unsigned int k, unsigned int g){
    unsigned int r = 0x2; /* x */
    for (unsigned int i = 0; i < k; i++)
        r = mul_mod_bits(r, r, g);
    return r;
}

/* Rabin test: g of degree n over F2 is irreducible iff
     x^(2^n) = x (mod g), and
     gcd(g, x^(2^(n/p)) - x) = 1 for every prime divisor p of n.
   L holds the coefficients L[0..deg_pol] (constant term first). */
int estIrreductible(unsigned int * L, unsigned int deg_pol){
    if (deg_pol == 0) return 0;
    if (deg_pol >= 32) return 0; /* does not fit in unsigned int */
    unsigned int g = 0;
    for (unsigned int i = 0; i <= deg_pol; i++)
        if (L[i] & 1) g |= 1u << i;
    if (degre_bits(g) != (int)deg_pol) return 0;
    if (deg_pol == 1) return 1;
    if (!(g & 1)) return 0; /* divisible by x */
    if (x_pow_2k_mod(deg_pol, g) != 0x2) return 0;
    unsigned int n = deg_pol;
    for (unsigned int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            if (pgcd_bits(g, x_pow_2k_mod(deg_pol / p, g) ^ 0x2) != 1)
                return 0;
            while (n % p == 0) n /= p;
        }
    }
    if (n > 1) { /* remaining prime factor */
        if (pgcd_bits(g, x_pow_2k_mod(deg_pol / n, g) ^ 0x2) != 1)
            return 0;
    }
    return 1;
}
