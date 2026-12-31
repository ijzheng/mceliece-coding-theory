#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "alea.h"
#include <math.h>
#include <string.h>
#include "corps.h"
#include "matrice.h"
#include "chiffrement.h"
#include "cle.h"
#include "goppa.h"


//Ce fichier contient le test de chiffrement
#define N 150//Longueur de code de Goppa
#define m 8//degré de polynome primitif
#define t 10//degré de polynome de Goppa
//La dimension k dépend de N,m et t par une formule dont on va préciser dans la fonction main.

#define BITS_PER_UINT 32
#define NUM_M 3
#define NUM_UINTS 5


int main(){
     printf("On effectue le chiffrement de McEliece avec les données n =%d,m=%d,t=%d.\n",N,m,t);
    clock_t start = clock();
    unsigned int Taille_corps;
    unsigned int P;
    unsigned int *Exp,*Log;
    Taille_corps=0x1<<m;
    //construction des tables
    P=Poly_Primitif(m); //Polynôme primitif
    Initialisation_Tab_Exp_Log(&Exp,&Log,Taille_corps); 
    Corps_Fini_Pol_Exp(Exp,Log,P,Taille_corps);
    ////////////Génération des clés///////////
    //Gérer de code Goppa
    //Pol de Goppa
    printf("Le polynome de Goppa est \n");
    unsigned int gb ;
    gb = Poly_Primitif(t);
    unsigned int * g = bin_vecteur(gb,t+1);
    affiche_p(g,t); 
    printf("\n");
    //Liste de localisateurs
    //printf("Les N localisateurs sont\n");
    unsigned int *l=liste_loca(N,m);
    //affiche_v(l,N);  
    //matrice génératrice G
    unsigned int dim = m*t;
    unsigned int k=N-dim;
    //unsigned int ** G=HtoG(l,g,N,m,t);
    //affiche_mnc(G,k,N); 
    //G est la clé secrète du chiffrement
    //clé publique G_pk: k*N
    unsigned int **G_p=G_pk(l,g,N,m,t);
    clock_t end = clock(); 
    double time_taken = ((double) (end - start)) / CLOCKS_PER_SEC;
    printf("L'opération de génération de clés prends: %f seconds\n", time_taken);
    /////////////////Chiffrement///////////////////
    clock_t start1 = clock();
    
    
    //affiche_mnc(G_p,k,N);
    //Génerer un message de longueur k et de poids hamming t et une erreur
    unsigned int * message_v = malloc(sizeof(unsigned int) * k);
    for (unsigned int i = 0; i < k; i++) message_v[i] = alea_below(2);

    unsigned int num_M[NUM_M] = {0};
    int num_bits = k;

    for (int i = num_bits-1; i >=0; i--) {
        int bit_index = num_bits - i - 1;
        int uint_index = bit_index / BITS_PER_UINT;
        int bit_offset = bit_index % BITS_PER_UINT;
        num_M[uint_index] |= message_v[i] << bit_offset;
    }
    printf("Le message de %u bits est stocké dans %d unsigned int: ", k, NUM_M);
    for (int i = 0; i < NUM_M; i++) printf("%u%s", num_M[i], i + 1 < NUM_M ? "," : "\n");

    //affiche_v(message_v,k);  //80 bits
    unsigned int * e = erreur(N,t); //150 Bits
    unsigned int * chiffre = chiffrement(e,G_p,message_v,N,k);
    //affiche_v(chiffre,N); //150 bits

    unsigned int num_E[NUM_UINTS] = {0};
    int num_bits_e = N;

    for (int i = num_bits_e-1; i >=0; i--) {
        int bit_index = num_bits_e - i - 1;
        int uint_index = bit_index / BITS_PER_UINT;
        int bit_offset = bit_index % BITS_PER_UINT;
        num_E[uint_index] |= e[i] << bit_offset;
    }

    printf("L'erreur est stockée dans %d unsigned int: ", NUM_UINTS);
    for (int i = 0; i < NUM_UINTS; i++) printf("%u%s", num_E[i], i + 1 < NUM_UINTS ? "," : "\n");
    
    unsigned int num_C[NUM_UINTS] = {0};
    int num_bits_c = N;

    for (int i = num_bits_c-1; i >=0; i--) {
        int bit_index = num_bits_c - i - 1;
        int uint_index = bit_index / BITS_PER_UINT;
        int bit_offset = bit_index % BITS_PER_UINT;
        num_C[uint_index] |= chiffre[i] << bit_offset;
    }



    printf("Le chiffré est stocké dans %d unsigned int: ", NUM_UINTS);
    for (int i = 0; i < NUM_UINTS; i++) printf("%u%s", num_C[i], i + 1 < NUM_UINTS ? "," : "\n");
    clock_t end1 = clock(); 
    double time_taken1 = ((double) (end1 - start1)) / CLOCKS_PER_SEC;
    printf("L'opération de chiffrement prends: %f seconds\n", time_taken1);
    free(chiffre);
    free(e);
    free(message_v);
    liberer_matrice(G_p,k);
    free(l);
    free(g);
    Liberer_Tab_Exp_Log(&Exp,&Log);
    return 0;
}