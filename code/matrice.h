#ifndef MATRICE_H
#define MATRICE_H
unsigned int *vecteur(int N);
unsigned int **matrice(int N);
void affiche_v(unsigned int*A,int N) ;
void affiche_m(unsigned int **A,int N);
void affiche_mnc(unsigned int **A,int a, int b);
unsigned int *xor_vecteur(unsigned int *v1,unsigned int *v2, int N);
unsigned int *produit_matrice_vecteur(unsigned int **m,unsigned int *v,int N);
unsigned int **produit_matrice_matrice(unsigned int **m1,unsigned int **m2,int N);
unsigned int ** concatener(unsigned int **mc, int N);
unsigned int ** inverser(unsigned int **m, int N);
void affiche_mnc(unsigned int **A,int a, int b);
unsigned int **mnc(int a,int b);
unsigned int **produit_mat_noncarree(unsigned int **m1,unsigned int **m2,int a, int b, int c);
unsigned int *produit_matricenoncarree_vecteur(unsigned int **m,unsigned int *v,int a, int b);
unsigned int ** Transposee(unsigned int **M, unsigned int a, unsigned int b);
int inversible(unsigned int **m, int N);
void liberer_matrice(unsigned int **M, int lignes);
#endif