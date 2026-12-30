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
    int degmax = max(d1,d2);
    unsigned int *resultat = (unsigned int*)malloc(degmax * sizeof(unsigned int)); //Créer la liste qui stock le résultat
    if (d1==degmax){
        for (int i=0;i<d1;i++){
            resultat[i]=p1[i];
        }
    }
    else{
        for (int i=0;i<degmax;i++){
            resultat[i]=p2[i];
        }
    }
    if (d1 != degmax){
        for (int i=0;i<d1;i++){
            resultat[i]+=p1[i]%q;
        }
    }
    else{
        for (int i=0;i<d2;i++){
            resultat[i]+=p2[i]%q;
        }
    }
    return resultat;

}

//////////////////Multiplier un polynome dans Fq par un monome dans F_q//////////////////
//Le monôme est representé par son coeff coeff_m et son degré deg_m
unsigned int * Mul_monome(unsigned int * p, int deg_p,int deg_m,int coeff_m,int q){
    unsigned int *resultat = (unsigned int*)malloc((deg_m+deg_p) * sizeof(unsigned int)); 
    int i;
    for (i=0;i<deg_m;i++){
        resultat[i]=0;
    }
    for (i=deg_m;i<deg_p;i++){
        resultat[i]=p[i-deg_m]*coeff_m % q;
    }
    return resultat;
}


/////Calculer le carré d'un polynôme dans F_q (q puissance de 2)////////
unsigned int * Carre_pol(unsigned int *p, int deg_p,int q){
    unsigned int *resultat =  (unsigned int*)malloc((2*deg_p) * sizeof(unsigned int));
    for  (int i=0;i<deg_p;i++){
        resultat[i*2]=(p[i]*p[i])%q;
    }
    return resultat;
}


///////////L'algo d'euclide entendu pour trouver l'inverse d'un élément dans F_q///////
unsigned int inverse_element(unsigned int  ){

}



//////////////////division de p1 par p2 dans F_q, retourner le reste//////////////////
unsigned int * div_pol(unsigned int *p1, unsigned int *p2, unsigned int d1, unsigned int d2,int q){
    unsigned int *reste=  (unsigned int*)malloc((d2-1) * sizeof(unsigned int));
    unsigned int tem = d1-d2;
    unsigned int * quotient_tem =  (unsigned int*)malloc((tem) * sizeof(unsigned int));
    if (tem<0){
        return d1;
    }




}




//exponentiation modulaire pour calculer x^{q^n} mod g///////



//////////////////pgcd de deux pol p1 et p2//////////////////





//////////////////test irréductibilité//////////////////
int estIrreductible(unsigned int * L, unsigned int deg_pol){
    if (deg_pol==1){
        return 1;
    }
    return 0;
}
