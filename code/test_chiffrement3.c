#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <string.h>
#include "corps.h"
#include "matrice.h"
#include "chiffrement.h"
#include "cle.h"
#include "goppa.h"


//Ce fichier contient le test de chiffrement
#define N 400//Longueur de code de Goppa
#define m 12//degré de polynome primitif
#define t 22//degré de polynome de Goppa
//La dimension k dépend de N,m et t par une formule dont on va préciser dans la fonction main.

#define BITS_PER_UINT 32
#define NUM_M 5
#define NUM_UINTS 13


int main(){
     printf("On effectue le chiffrement de McEliece avec les données n =%d,m=%d,t=%d.\n",N,m,t);
    srand((unsigned)time(NULL));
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
    unsigned int dim = (m-1)*t;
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
    int intervalle = pow(2,k);
    unsigned int message = rand()%intervalle;
    
    unsigned int * message_v = bin_vecteur(message,k);

    unsigned int num_M[NUM_M] = {0};
    int num_bits = k;

    for (int i = num_bits-1; i >0; i--) {
        int bit_index = num_bits - i - 1;
        int uint_index = bit_index / BITS_PER_UINT;
        int bit_offset = bit_index % BITS_PER_UINT;
        num_M[uint_index] |= message_v[i] << bit_offset;
    }
    printf("Le message de %d bits est stocké dans 5 unsigned int: %u,%u,%u,%u,%u\n",k,num_M[0],num_M[1],num_M[2],num_M[3],num_M[4]);

    //affiche_v(message_v,k);  //80 bits
    unsigned int * e = erreur(N,t); //150 Bits
    unsigned int * chiffre = chiffrement(e,G_p,message_v,N,k);
    //affiche_v(chiffre,N); //150 bits

    unsigned int num_E[NUM_UINTS] = {0};
    int num_bits_e = N;

    for (int i = num_bits_e-1; i >0; i--) {
        int bit_index = num_bits_e - i - 1;
        int uint_index = bit_index / BITS_PER_UINT;
        int bit_offset = bit_index % BITS_PER_UINT;
        num_E[uint_index] |= e[i] << bit_offset;
    }

    printf("L'erreur est stockée dans 13 unsigned int: %u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u\n",num_E[0],num_E[1],num_E[2],num_E[3],num_E[4],num_E[5],num_E[6],num_E[7],num_E[8],num_E[9],num_E[10],num_E[11],num_E[12]);
    
    unsigned int num_C[NUM_UINTS] = {0};
    int num_bits_c = N;

    for (int i = num_bits_c-1; i >0; i--) {
        int bit_index = num_bits_c - i - 1;
        int uint_index = bit_index / BITS_PER_UINT;
        int bit_offset = bit_index % BITS_PER_UINT;
        num_C[uint_index] |= chiffre[i] << bit_offset;
    }


    printf("Le chiffré est stockée dans 13 unsigned int: %u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u\n",num_C[0],num_C[1],num_C[2],num_C[3],num_C[4],num_C[5],num_C[6],num_C[7],num_C[8],num_C[9],num_C[10],num_C[11],num_C[12]);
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