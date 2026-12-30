#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "matrice.h"

//Ce fichier contient les opérations sur des polynomes definie sur F_2[X].
//Les polynomes binaires sont sous la forme unsigned int


//////////////////////////Polynome primitif/////////////////////////


//Poids de Hamming
//calculer efficacement le poids de Hamming d’un vecteur booleen de longueur 32.
unsigned int Hamming( unsigned int x){
    x=(x & 0x55555555) + ((x>>1) & 0x55555555);
    x=(x & 0x33333333) + ((x>>2) & 0x33333333);
    x=(x & 0x0F0F0F0F) + ((x>>4) & 0x0F0F0F0F);
    x=(x & 0x00FF00FF) + ((x>>8) & 0x00FF00FF);
    x=(x & 0x0000FFFF) + ((x>>16) & 0x0000FFFF);
    return x;
}


//calcule le nombre de 0 dominant dans un mot de 32 bits
unsigned int nlz(unsigned int x){
    unsigned int n=1;
    if (x==0) return 32;
    if ((x>>16) == 0) {n+=16;x<<=16;}
    if ((x>>24) == 0) {n+=8;x<<=8;}
    if ((x>>28) == 0) {n+=4;x<<=4;}
    if ((x>>30) == 0){n+=2;x<<=2;}
    return n-(x>>31); 
}

//Calcul le deg de pol
unsigned int deg_pol(unsigned int pol){
    unsigned int temp;
    temp=nlz(pol);
    if (temp>31) return 0;
    else return 31-nlz(pol); 
    }

//tableau de polynome primitif
unsigned int Poly_Primitif(unsigned int n)
{
    unsigned int Primitif[]={0x0,0x0,0x7,0xb,0x13,0x25,0x43,0x83,
    0x163 ,0x211 ,0x409 ,0x805 ,0x1099 ,0x201b ,0x5803 ,0x8003 ,
0x1002d ,0x20009 ,0x40081 ,0x80063 ,0x100009 ,0x200005 ,0x400003 ,0x800021 ,
0x100001b ,0x2000009 ,0x4000183 ,0x8000183 ,0x10000009 ,0x20000005 ,0x40018003 ,0x80000009};
    return Primitif [n];
}

//Afficher polynome binaire
void affiche_pb(unsigned int P,unsigned int n){
    int i,temp;
    temp=Hamming(P)-1;
    if (P==0)
        printf("0");
    for (i =n;i>=0;i--){
        if ((P>>i)&(0x1==1)){
            if (i==0)
                printf ("1");
            else
            printf("x^%d",i);
            if (temp!=0){
                printf("+");
                temp--;
            }
            else
            printf("");
        }
    }
}

//Addition de deux pols sous forme unsigned int
unsigned int add_pb(unsigned int a ,unsigned int b) 
{
    return a^b;
}

//Mulplication de deux pols sous forme unsigned int 
unsigned int mul_pb(unsigned int a, unsigned int b){
    unsigned int temp,i,deg_a,deg_b,iteration;
    deg_a = deg_pol(a);
    deg_b = deg_pol(b);
    if (deg_a>deg_b){
        iteration = deg_b;
    }
    else{
        iteration = deg_a;
        a=a^b;
        b=a^b;
        a=a^b;
    }
    if ((deg_a+deg_b)>32){
        printf("le produit des deux polynomes ne rentrent pas dans un registre de 32 bits\n");
        exit (0);
    }
    temp=0;
    for (i=0;i<iteration;i++){
        if ((b>>i)&0x1) temp^=(a<<i);
    }
    return temp;
}



////////////Tableau exp et log

void Impression_Tableau ( unsigned int *t , int lg ){
/*imprime les elements du tableau d’unsigned int, 
tous sur la meme ligne. Un message d’erreur si celui−ci est vide */
    int i;
    //int elem;
    if (t==NULL){
        fprintf(stderr ,"tableau vide\n");
    }
    else
    {
        for (i=0;i<lg;i++){
            printf("t[%d]=%u",i,t[i]);
            if (i==(lg-1)) printf("\n");
        }
    }
}

int Longueur_Chaine_Polynome(unsigned int n){
    int Taille_chaine_polynome_max ;
    Taille_chaine_polynome_max=(n<10)? (((n<<1)+1)<<1):5*n-8;
    return Taille_chaine_polynome_max ;
}

void Allouer_Chaine (char **Output,unsigned int n){
/*n represente le degre maximal que peut avoir le polynome P.
Alloue 2(2n+1) char pour la chaine chaine output si n<10 et 5∗n−8 sinon.. */ 
    int Taille_chaine_polynome_max ;
    Taille_chaine_polynome_max=Longueur_Chaine_Polynome(n);
    *Output=(char*)malloc(Taille_chaine_polynome_max*sizeof(char));
}

void Liberer_Chaine(char **Output){
/*libere la memoire allouee a ∗Ouput et lui affecte NULL*/
    free(*Output); 
    *Output=NULL;
}

void Initialiser_Chaine(char*Output){
/*initialise la chaine Output. On suppose que la memoire a ete allouee*/ 
Output [0]= '\0';
}


void Conversion_Polynome(char *Output,unsigned int P,unsigned int n){
/*a partir d’un unsigned int, retourne une chaine de caractere contenant le polynome. La convention est 2ˆi <−> Xˆi .
n represente le degre maximal que peut avoir le polynome P. La chaine output est supposee allouee et de
taille Longueur Chaine Polynome(n). On complete toute la
chaine avec des espaces si le polynome n’est pas de plein degre. On suppose que $n<100$.*/
    int i, temp, accu;
    char tempor[5];
    int Taille_chaine_polynome_max;
    Taille_chaine_polynome_max=Longueur_Chaine_Polynome(n);
    temp=Hamming(P)-1;
    accu=0;
    Initialiser_Chaine(Output);
    if (P==0){
        printf(Output, "0");
        accu++;
    }
    
    for (i=n;i>=0;i--){
        if ((P>>i)&(0x1==1)){
            if (i==0){
                printf(Output, "1");
                accu++;
            }
            else{
                sprintf(tempor,"X^%d",i); 
                printf(Output,tempor);
                accu+=3;
            }
            if (temp!=0){
                printf(Output,"+");
                temp--;
                accu++;
            }
        }
    }
    for (i=Taille_chaine_polynome_max;i>accu;i--){
        printf(Output,"");
    }
}



void Initialisation_Tab_Exp_Log(unsigned int **Exp, unsigned int **Log , unsigned int Taille_corps){
    *Exp=(unsigned int*)malloc(sizeof(unsigned int)*Taille_corps);
    *Log=(unsigned int*)malloc(sizeof(unsigned int)*Taille_corps); 
}

void Liberer_Tab_Exp_Log(unsigned int **Exp, unsigned int **Log){
    free(*Exp); 
    *Exp =NULL;
    free(*Log); 
    *Log =NULL;
}

void Corps_Fini_Pol_Exp(unsigned int *Exp, unsigned int *Log , unsigned int P, unsigned int Taille_corps){
/*Construit la table de la fonction exponentielle (Exp) et du logarithme (Log) d’un corps fini de caracteristique 2 et de degre n (2ˆn=Taille corps ) , les tables sont supposees allouees .
P contient le polynome primitif utilise pour construire ces tables*/
    unsigned int i;
/*initialisation*/ 
    Exp[0]=1; 
    Log[Exp[0]]=0;
    for(i=1; i< Taille_corps-1;i++){
        Exp[i]=Exp[i-1]<<1;
        if ((Exp[i]&Taille_corps)!=0)
            Exp[i]^=P; 
        Log[Exp[i]]=i ;
    }
    Exp[Taille_corps-1]=0; /*exponentiel en moins l'infini est zero*/ 
    Log[0]= Taille_corps-1; /*logarithme en zero est moins l'infini */
}

void Inverse_Exp_Log(unsigned int *x, unsigned int *Exp, unsigned int *Log, unsigned int Taille_corps){ 
    /* *x doit etre non nul*/
    *x=Exp[Taille_corps-1-Log[*x]];
}

unsigned int Multiplication_Exp_Log(unsigned int x, unsigned int y, unsigned int*Exp, unsigned int*Log, unsigned int Taille_corps){
    int Ordre; 
    Ordre=Taille_corps-1;
    if ((x==0)||(y==0))
        return 0x0 ;
    else
        return Exp[(Log[x]+Log[y])%Ordre ];
}
unsigned int Addition_Exp_Log(unsigned int x, unsigned int y){
    return x^y;
}



