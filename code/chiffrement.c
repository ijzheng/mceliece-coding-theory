#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "matrice.h"
#include "cle.h"

//Ce fichier contient le chiffrement de McEliece

//erreur : gérer un code linéaire de longueur N et de poids de hamming t
unsigned int* erreur(int N,int t){
    unsigned int *e=(unsigned int*)malloc(sizeof(unsigned int)*N);
    unsigned int *erreur=(unsigned int*)malloc(sizeof(unsigned int)*N);
    int i,j,tmp;
    for (i=0;i<N;i++){
        if (i<t){
            e[i]=1;
        }
        else
        e[i]=0;
    }
    int n=N;
    int*a=(int*)malloc(sizeof(int)*N);   
    for (i=0;i<N;i++){
        a[i]=i;
    }
    srand((unsigned)(time(NULL)));
    while(n--)
    {
        i=rand()%N;
        j=rand()%N;
        tmp=a[i];
        a[i]=a[j];
        a[j]=tmp;
    }
    for (i=0;i<N;i++){
        int number=a[i];
        tmp=e[number];
        erreur[i]=tmp;
    }
    free(e);
    free(a);
    return erreur;
}


//Chiffrement
//Message : longueur k
//Chiffré : longueur n 
//Erreur: Longueur n
//Pk: k*n
//(1*k)*(k*n)= (n*k)*(k*1)
unsigned int*chiffrement(unsigned int * erreur, unsigned int **Pk, unsigned int * message , int N,int k){
    // Transposee Pk
    unsigned int ** Pk_transposee = Transposee(Pk,k,N);
    unsigned int *produit = produit_matricenoncarree_vecteur(Pk_transposee,message,N,k);
    unsigned int *chiffre = xor_vecteur(produit,erreur,N);
    free(produit);
    liberer_matrice(Pk_transposee,N);
    return chiffre;
}