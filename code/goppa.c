#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "alea.h"
#include <math.h>
#include "matrice.h"
#include "corps.h"
/*
Ce fichier contient les fonctions pour généraliser le code de Goppa: les localisateurs et le polynome de Goppa.
Le code de Goppa: [N,k,t]
On prends les paramètres dans l'artile de McEliece: N = 1024, t = deg p(x) = 50, m = 11.
On considère le corps F_q = F_2/(p(x)) L'idéal engendré par le polynome primitif de deg m
Le polynome de Goppa g(x) est défini sur le corps F_{2^q}[X], avec q =2^m
Les n localisateurs sont à coeffs dans 1 et q, qui sont exprimés par la puissance de générateurs de F_2/(p(x)).
*/

//Polynome de Goppa
//Gérer un polynome aléatoire de degré donné t et coeffs à valeurs dans F_q sous forme de unsigned int *
//i.e: t+1 nombres compris entre 1 et q stockés dans une liste qui répresente les coefficients
//une liste [\lambda_t,.....,\lambda_t] 
//g(x):= \lambda_0+\lambda_1*x+.......+\lambda_t*x^t

/*
#define N //longueur de code de Goppa
#define t //degre de polynome de Goppa
#define n //degre de polynome primitif pour construire le corps
#define m //deg pour les coefficients de polynomes et localisateurs de goppa
*/


//Donner un polynôme de Goppa g de deg t à coeffs dans m=2^q
unsigned int * pol_deg(unsigned int m, unsigned int t){
    /* Fixed 2027-01-01: the original drew random coefficients in
       F_{2^m} (reseeding srand every iteration), so g often had a
       root among the locators, which is invalid for a Goppa code.
       This returns the primitive polynomial of degree t over F_2
       (coefficients 0/1); for the parameter sets used here its roots
       lie outside F_{2^m}, so g(l_i) != 0 for every locator. */
    (void)m;
    unsigned int prim = Poly_Primitif(t);
    unsigned int *coeff = calloc(t + 1, sizeof(unsigned int));
    for (unsigned int i = 0; i <= t; i++)
        coeff[i] = (prim >> i) & 1;
    return coeff;
}


//Gérer une liste de N localisateurs aléatoirements 2 à 2 distincts dont à valeurs compris entre 1 et q-1.
//Chaque élément de type unsigned int, noté \alpha_i, qui désigne un polynôme.
unsigned int * liste_loca(unsigned int N, unsigned int m){
    unsigned int *l = (unsigned int*)malloc(sizeof(unsigned int)*N);
    int q = (int)pow(2,m)-1;
    for (unsigned int i= 0;i<N;i++){
        l[i] = alea_below((unsigned)q);
        for (unsigned int j=0;j<i;j++){
            if(l[j]==l[i]){
                j=-1;
                l[i]=alea_below((unsigned)q);
            }
        }
    }
    return l;
}

//Afficher un polynome de degré t donné
void affiche_p(unsigned int * coeff, unsigned int t){
    printf("%d",coeff[0]);
    for (unsigned int i=1;i<t+1;i++){
        if (coeff[i]!=0){
            printf("+%d",coeff[i]);
            printf("x^%d",i);
        }
    }
}

//Calculer le produit de deux éléments dans le corps 
unsigned int produit_pol(unsigned int m,unsigned int p1, unsigned int p2){
   // m est le deg de pol primitif, pour élablir le tableau log et exp
    // g est l'élément à inverser
    unsigned int q = (unsigned int)pow(2,m);
    unsigned int Taille_corps=0x1<<m;
    unsigned int *Exp,*Log;
    //construction des tables
    unsigned int P=Poly_Primitif(m);
    Initialisation_Tab_Exp_Log(&Exp,&Log,Taille_corps); 
    Corps_Fini_Pol_Exp(Exp,Log,P,Taille_corps);
    unsigned int resultat = (p1==0 || p2==0) ? 0 : Exp[(Log[p1]+Log[p2])%(q-1)];
    Liberer_Tab_Exp_Log(&Exp,&Log);
    return resultat;
}

//Donner la puissance de \alpha_i ^ j mod p(x) ->unsigned int 
unsigned int puissance_element(unsigned int a, unsigned int puissance, unsigned int m){
    // n est le deg de pol primitif, pour élablir le tableau log et exp
    // g est l'élément à inverser
    unsigned int q = (unsigned int)pow(2,m);
    unsigned int Taille_corps=0x1<<m;
    unsigned int *Exp,*Log;
    //construction des tables
    unsigned int P=Poly_Primitif(m);
    Initialisation_Tab_Exp_Log(&Exp,&Log,Taille_corps); 
    Corps_Fini_Pol_Exp(Exp,Log,P,Taille_corps);
    unsigned int resultat = (a==0) ? (puissance==0) : Exp[(Log[a]*puissance)%(q-1)];
    Liberer_Tab_Exp_Log(&Exp,&Log);
    return resultat;
}


//////////////////////Calculer g(x)///////////////////////
//g(x):= \lambda_0+\lambda_1*x+.......+\lambda_t*x^t
//\lambda_i réprésente un polynome dans le corps
// Donnée: g->liste coeff, x, t-> deg de pol g, 
// Sortie: un unsigned int qui répresent un élément dans F_q
//Dans la boucle, on fait la puissance de x^i, puis multiplier avec \lambda_i, et les xor avec les termes précédents.
//coeff a t+1 elements
unsigned int valeur_pol(unsigned int m,unsigned int *coeff, unsigned int t, unsigned int x){
    unsigned int resultat = coeff[0]; //lambda_O
    for (unsigned int i=1;i<t+1;i++){
        unsigned int a_p = puissance_element(x,i,m);
        unsigned int produit = produit_pol(m,coeff[i],a_p);
        resultat^=produit;
    }
    return resultat;
}


//Calculer la valeur de g(x_i)^{-1} 
unsigned int inverse_element(unsigned int m, unsigned int g){
    // m est le deg de pol primitif, pour élablir le tableau log et exp
    // g est l'élément à inverser
    unsigned int q = (unsigned int)pow(2,m);
    unsigned int Taille_corps=0x1<<m;
    unsigned int *Exp,*Log;
    //construction des tables
    unsigned int P=Poly_Primitif(m);
    Initialisation_Tab_Exp_Log(&Exp,&Log,Taille_corps); 
    Corps_Fini_Pol_Exp(Exp,Log,P,Taille_corps);
    unsigned int resultat = (g==0) ? 0 : Exp[(q-1-Log[g])%(q-1)];
    Liberer_Tab_Exp_Log(&Exp,&Log);
    return resultat;
}












