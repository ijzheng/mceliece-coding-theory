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
#define N 150//Longueur de code de Goppa
#define m 8//degré de polynome primitif
#define t 10//degré de polynome de Goppa
//La dimension k dépend de N,m et t par une formule dont on va préciser dans la fonction main.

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
    //k=10
    int intervalle = pow(2,k);
    unsigned int message = rand()%intervalle;
    printf("Le message: %d\n",message);
    unsigned int * message_v = bin_vecteur(message,k);
    //affiche_v(message_v,k);
    unsigned int * e = erreur(N,t);
    unsigned int * chiffre = chiffrement(e,G_p,message_v,N,k);
    //affiche_v(chiffre,N);
    printf("L'erreur: %u\n",transforme(e, N));
    printf("Le chiffré: %u\n",transforme(chiffre,N));
    clock_t end1 = clock(); 
    double time_taken1 = ((double) (end1 - start1)) / CLOCKS_PER_SEC;
    printf("L'opération de chiffrement prends: %f seconds\n", time_taken1);
    return 0;
}