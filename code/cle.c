#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "alea.h"
#include <math.h>
#include "matrice.h"
#include "corps.h"
#include "goppa.h"

//Ce fichier contient les opérations pour générer la clé publique et la clé secrète à partir d'un polynome de Goppa 
// et les n localisateurs choisis.

///////////////Gérer la matrice G avec un code lineaire [n,k,d]/////////////////////

//g est le polynome de Goppa 
//l est la liste de localisateurs

unsigned int**H_prime(unsigned int * l, unsigned int t,unsigned int N,unsigned int m,unsigned int*g){
    unsigned int **M =(unsigned int**)malloc(sizeof(unsigned int*)*t); // m matrice de t lignes
    for (unsigned int  i=0;i<t;i++){
        M[i]=(unsigned int*)malloc(sizeof(unsigned int)*N); //chaque ligne de m a N elements
        for (unsigned int j=0;j<N;j++){
            unsigned int p=puissance_element(l[j],i,m);
            unsigned int g_i= valeur_pol(m,g,t,l[j]);
            /* fixed 2027-01-01: divide by g(l_j), do not multiply */
            M[i][j]=produit_pol(m,p,inverse_element(m,g_i));
        }
    }
    return M;
}
//Exprimer un nombre comme écriture binaire de longueur n en un vecteur 
unsigned int *bin_vecteur(int x, unsigned int n){
    unsigned int * vecteur = (unsigned int*)malloc(sizeof(unsigned int)*n);
    for (unsigned int i= 1;i<n+1;i++){
        vecteur[n-i]=((n-i)<31) ? (unsigned)((x>>(n-i))&0x1) : 0; /* avoid overshift for n>=31 */
    }
    return vecteur;

}
//Mettre H' -> H
unsigned int ** H_prime_to_H(unsigned int *l,unsigned int *g,unsigned int t,unsigned int N,unsigned int m){
    //H': t*N
    //Tout d'abord, on transpose la matrice H' comme une matrice de taille N*t
    //Ensuite, on remplace chaque valeur dans la transposée de (H')^T par un vecteur binaire, ce qui répresent
    //l'écriture binaire de cette valeur
    // et on obtient la transposée de H' pour faire le pivot de Gauss 
    unsigned int**Hprime=H_prime(l,t,N,m,g);
    unsigned int dim=m*t;
    unsigned int **H_prime_transposee =(unsigned int**)malloc(sizeof(unsigned int*)*N); // N lignes 
    for (unsigned int i=0;i<N;i++){
        H_prime_transposee[i]=(unsigned int*)malloc(sizeof(unsigned int)*t); //t colonnes
        for (unsigned int j=0;j<t;j++){
            H_prime_transposee[i][j]=Hprime[j][i];
        }
    }
    //mainteant, on construit la matrice H^T, de taille N*(t*(m-1))  (i.e.N*k, k désigne la dimension)
    unsigned int **HT =(unsigned int**)malloc(sizeof(unsigned int*)*N); // H matrice de N lignes
    for (unsigned int i=0;i<N;i++){
        HT[i]=(unsigned int*)malloc(sizeof(unsigned int)*dim);
        for (unsigned int j=0;j<t;j++){
            unsigned int * vecteur = bin_vecteur(H_prime_transposee[i][j],m);
            for (unsigned int k=0;k<m;k++){
                HT[i][j*m+k]=vecteur[k];
            }
            free(vecteur);
        }
    }   
    //Enfin on retrouve la matrice H par une autre transposée: H est de la taille dim*N
    unsigned int **H =(unsigned int**)malloc(sizeof(unsigned int*)*dim);
    for (unsigned int i=0;i<dim;i++){
        H[i]=(unsigned int*)malloc(sizeof(unsigned int)*N);
        for (unsigned int j=0;j<N;j++){
            H[i][j]=HT[j][i];
        }
    }
    liberer_matrice(Hprime,t);
    liberer_matrice(H_prime_transposee,N);
    liberer_matrice(HT,N);
    return H;
}
//Pivot de Gauss pour retrouver la matrice génératrice
//H est une matrice de la taille dim*N, dim = m*t
//L'idée est de transformer la partie droite de la matrice à une matrice id de taille dim*dim

unsigned int ** HtoG(unsigned int *l,unsigned int *g, unsigned int N,unsigned int m, unsigned int t){
    /* Rewritten 2027-01-01: the original elimination kept scanning for
       further pivots in the same column and never checked that the
       right-hand block was invertible, so the returned G was not in
       general a generator matrix of the code defined by H
       (G H^T had many nonzero entries). This version computes a basis
       of ker H by reduced row echelon form. If H has rank < dim, the
       remaining rows of G are zero. */
    unsigned int **H = H_prime_to_H(l,g,t,N,m);
    unsigned int dim = m*t;
    unsigned int k = N - dim;
    int *pivot_col = malloc(sizeof(int) * dim);
    int *is_pivot = calloc(N, sizeof(int));
    unsigned int rank = 0;
    for (unsigned int col = 0; col < N && rank < dim; col++) {
        int sel = -1;
        for (unsigned int i = rank; i < dim; i++)
            if (H[i][col] & 1) { sel = (int)i; break; }
        if (sel < 0) continue;
        unsigned int *tmp = H[rank]; H[rank] = H[sel]; H[sel] = tmp;
        for (unsigned int i = 0; i < dim; i++)
            if (i != rank && (H[i][col] & 1))
                for (unsigned int j = 0; j < N; j++) H[i][j] ^= H[rank][j];
        pivot_col[rank] = (int)col;
        is_pivot[col] = 1;
        rank++;
    }
    unsigned int **G = malloc(sizeof(unsigned int*) * k);
    unsigned int row = 0;
    for (unsigned int col = 0; col < N && row < k; col++) {
        if (is_pivot[col]) continue;
        G[row] = calloc(N, sizeof(unsigned int));
        G[row][col] = 1;
        for (unsigned int i = 0; i < rank; i++)
            if (H[i][col] & 1) G[row][pivot_col[i]] = 1;
        row++;
    }
    for (; row < k; row++) G[row] = calloc(N, sizeof(unsigned int));
    free(pivot_col); free(is_pivot);
    liberer_matrice(H, (int)dim);
    return G;
}
//Donc on a trouvé G, qui est la matrice génératrice de code de Goppa.
/////////////////////////////matrice de permutation P//////////////////////////
unsigned int **matrice_permutation(unsigned int N){
    //donner un nombre n et sortir une groupe de permutation de 1 à n, noté a
    unsigned int*a=(unsigned int*)malloc(sizeof(unsigned int)*N);
    unsigned int i,j; int tmp;
    for (i=0;i<N;i++){
        a[i]=i;
    }
    int n=N;
    while(n--)
    {
        i=alea_below(N);
        j=alea_below(N);
        tmp=a[i];
        a[i]=a[j];
        a[j]=tmp;
    }  
    //créer une matrice d'identité de taille N donnée
    unsigned int **id =(unsigned int**)malloc(sizeof(unsigned int*)*N);
    for (unsigned int i=0;i<N;i++){
        id[i]= (unsigned int*)malloc(sizeof(unsigned int)*N);
        for (unsigned int j=0;j<N;j++){
           if (i==j){
            id[i][j]=1;
           }
           else
           id[i][j]=0;
        }}
    //mélanger les lignes de matrice id pour obtenir une matrice de permutation
    unsigned int **m = matrice(N);
    for (i=0;i<N;i++){
        int number=a[i];
        free(m[i]);
        m[i]=id[number];
    }
    free(id);
    free(a);
    return m;
}

////////////////////////Matrce aléatoire binaire inversible S de taille N*N////////////////////////////
//L'idée est de gérer une matrice de permutation puis xor ses lignes 'aléatoirement'
unsigned int **matrice_alea_inv(unsigned int N){
    unsigned int **S = matrice_permutation(N);
    int nbre_operation=(unsigned int)(alea_below(20));//on choisi un nbre aléatoire entre 100, c'est le nbre d'opérations
    unsigned int i,j,t1;
    int k=0;
    while (k<nbre_operation){
        for (i=0;i<N;i++){
            for (j=i+1;j<N;j++){
                if (alea_below(2)){ 
                    //1/2 de possibilité de xor la i-ème ligne avec la j-ème ligne
                    unsigned int *temv=xor_vecteur(S[i],S[j],N);
                    free(S[j]);
                    S[j]=temv;
                }
            }
        }
        //échanger la première ligne de S avec une ligne aléatoire et recommencer
        unsigned int *temv;
        t1=alea_below(N);
        temv=S[t1];
        S[t1]=S[0];
        S[0]=temv;
        k++;
    }
    return S;
}
//Produire la clé publique: G_pk=SGP. S est la matrice binaire inversible de taille k*k. Ici on met k = N-dim
//et dim = m*t, G est la matrice génératrice de taille k*N, P est la matrice de permutation de taille N*N
//S et P peut être donné par les paramètres N et k
//La matrice génératrice ne dépend que de polynome de Goppa et les localisateurs.
unsigned int **G_pk(unsigned int *l,unsigned int *g,unsigned int N, unsigned int m,unsigned int t){
    unsigned int dim = m*t;
    unsigned int k=N-dim;
    unsigned int **P=matrice_permutation(N);
    unsigned int **S = matrice_alea_inv(k);
    unsigned int **G=HtoG(l,g,N,m,t);
    unsigned int **SG = produit_mat_noncarree(S,G,k,k,N);
    unsigned int **Gpk = produit_mat_noncarree(SG,P,k,N,N);
    liberer_matrice(S,k);
    liberer_matrice(G,k);
    liberer_matrice(SG,k);
    liberer_matrice(P,N);
    return Gpk;
}


//Fonction pour passer une liste de unsigned int à un unsigned int 
unsigned int transforme(unsigned int * liste, unsigned int N){
    unsigned int number = 0;
    for (int i= (int)N-1; i >=0;i--) {
        number = number << 1; // Shift the bits in the number to the left
        number = number | liste[i]; // Add the next bit to the number
    }
    return number;
}