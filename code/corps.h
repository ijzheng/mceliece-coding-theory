#ifndef CORPS_H
#define CORPS_H
unsigned int Hamming( unsigned int x);
unsigned int nlz(unsigned int x);
unsigned int deg_pol(unsigned int pol);
void affiche_pb(unsigned int P,unsigned int n);
unsigned int Poly_Primitif(unsigned int n);
unsigned int add_pb(unsigned int a ,unsigned int b);
void Impression_Tableau (unsigned int *t ,int lg );
void Allouer_Chaine (char **Output,unsigned int n);
void Liberer_Chaine(char **Output);
void Initialiser_Chaine(char*Output);
int Longueur_Chaine_Polynome(unsigned int n);
void Conversion_Polynome(char *Output,unsigned int P,unsigned int n);
void Initialisation_Tab_Exp_Log(unsigned int **Exp, unsigned int **Log , unsigned int Taille_corps);
void Liberer_Tab_Exp_Log(unsigned int **Exp, unsigned int **Log);
void Corps_Fini_Pol_Exp(unsigned int *Exp, unsigned int *Log , unsigned int P, unsigned int Taille_corps);
void Inverse_Exp_Log(unsigned int *x, unsigned int *Exp, unsigned int *Log, unsigned int Taille_corps);
unsigned int Multiplication_Exp_Log(unsigned int x, unsigned int y, unsigned int*Exp, unsigned int*Log, unsigned int Taille_corps);
unsigned int Addition_Exp_Log(unsigned int x, unsigned int y);
#endif