#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "matrice.h"
//une fonction permettre de concaténer une matrice carrée et une matrice d'identité.
//N désigen la taille de la matrice m;
//la nouvelle matrice est de la taille 2N*N
unsigned int **inverse_P(unsigned int **P, int N){
    //concatner P avec une matrice d'identité
    unsigned int **P_id=(unsigned int**)malloc(sizeof(unsigned int*)*N);
    P_id = concatener(P,N);//P_tem est la taille N*2N
    unsigned int **P_tem=(unsigned int**)malloc(sizeof(unsigned int*)*N);//P_tem est la taille N*2N
    unsigned int **P_inv=(unsigned int**)malloc(sizeof(unsigned int*)*N);//P_inv est la taille N*N
    //permuter les lignes de P_id pour que la partie à gauche soit la matrice id
    int i,j;
    //trouver le pivot de chaque colonne
    for (i=0;i<N;i++){ //colonne
        for (j=0;j<N;j++){ //ligne
            if (P_id[j][i]==1){
            P_tem[i]=P_id[j];
            }}} //P_tem est la matrice après le calcul de pivot de gauss
    for (i=0;i<N;i++){
        P_inv[i]=(unsigned int*)malloc(sizeof(unsigned int)*N);
        for (j=0;j<N;j++){
            P_inv[i][j]=P_tem[i][j+N];
        }}
    return P_inv;
    }