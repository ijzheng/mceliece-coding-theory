#ifndef CLE_H
#define CLE_H
unsigned int**H_prime(unsigned int * l, unsigned int t,unsigned int N,unsigned int m,unsigned int*g);
unsigned int *bin_vecteur(int x, unsigned int n);
unsigned int ** H_prime_to_H(unsigned int *l,unsigned int *g,unsigned int t,unsigned int N,unsigned int m);
unsigned int ** HtoG(unsigned int *l,unsigned int *g, unsigned int N,unsigned int m, unsigned int t);
unsigned int **matrice_permutation(unsigned int N);
unsigned int **matrice_alea_inv(unsigned int N);
unsigned int **G_pk(unsigned int *l,unsigned int *g,unsigned int N, unsigned int m,unsigned int t);
unsigned int transforme(unsigned int * liste, unsigned int N);
#endif