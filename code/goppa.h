#ifndef GOPPA_H
#define GOPPA_H

unsigned int * pol_deg(unsigned int m, unsigned int t); //pol de Goppa
unsigned int * liste_loca(unsigned int N, unsigned int m); //liste des localisateurs
void affiche_p(unsigned int * coeff, unsigned int t); //afficher polynome
unsigned int produit_pol(unsigned int m,unsigned int p1, unsigned int p2);
unsigned int puissance_element(unsigned int a, unsigned int puissance, unsigned int m);
unsigned int valeur_pol(unsigned int m,unsigned int *coeff, unsigned int t, unsigned int x);
unsigned int inverse_element(unsigned int m, unsigned int g);
#endif