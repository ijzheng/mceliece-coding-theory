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
#define N 50//Longueur de code de Goppa
#define m 6//degré de polynome primitif
#define t 8//degré de polynome de Goppa
//La dimension k dépend de N,m et t par une formule dont on va préciser dans la fonction main.
#define BITS_PER_UINT 32
#define NUM_UINTS 2 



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
    //k=10
    unsigned int * message_v = malloc(sizeof(unsigned int) * k);
    for (unsigned int i = 0; i < k; i++) message_v[i] = alea_below(2);
    printf("Le message (%u bits): ", k);
    for (unsigned int i = 0; i < k; i++) printf("%u", message_v[i]);
    printf("\n");
    //affiche_v(message_v,k);
    unsigned int * e = erreur(N,t);
    unsigned int * chiffre = chiffrement(e,G_p,message_v,N,k);
    //affiche_v(chiffre,N);
    printf("L'erreur: %u\n",transforme(e, N));
    //Le chiffré est un vecteur de longueur N=50: stocker dans une liste de unsigned int : 2 éléments
    //afficher le chiffré
    unsigned int num[NUM_UINTS] = {0};

    int num_bits = N;

    for (int i = num_bits-1; i >=0; i--) {
        int bit_index = num_bits - i - 1;
        int uint_index = bit_index / BITS_PER_UINT;
        int bit_offset = bit_index % BITS_PER_UINT;
        num[uint_index] |= chiffre[i] << bit_offset;
    }

    printf("Le chiffré est donné par deux unsigned int: %u et %u\n",num[0],num[1]);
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