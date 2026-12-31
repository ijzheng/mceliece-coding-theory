#include <stdio.h>
#include <stdlib.h>
#include <time.h>

//Ce fichier contient les opérations pour manipuler les matrices binaires carrées et non carrées

///////matrice carrée/////////
// gérer un vecteur aléa
unsigned int *vecteur(int N){
    srand((unsigned)time(NULL));
    unsigned int *v = (unsigned int*)malloc(sizeof(unsigned int)*N);
    for (int i=0;i<N;i++){
        v[i]=rand()&0x1;
    }
    return v;
}
// gérer matrice aléa
unsigned int **matrice(int N){
    srand((unsigned)time(NULL));
    unsigned int **m = (unsigned int**)malloc(sizeof(unsigned int*)*N);
    for (int i=0;i<N;i++){
        m[i]= (unsigned int*)malloc(sizeof(unsigned int)*N);
        for (int j=0;j<N;j++){
            m[i][j]=rand()&0x1;
        }
    }
    return m;
}
//affichage de vecteur de taille N
void affiche_v(unsigned int*A,int N)    
{
    for(int i=0; i<N; i++){
        printf("%d\t",A[i]);
        printf("\n");
    }    
}
//affichage de matrice
void affiche_m(unsigned int **A,int N){
    for (int i=0;i<N;i++){
        for (int j=0;j<N;j++){
            printf("%d\t",A[i][j]);
        }
        printf("\n");
    }
}
//xor deux vecteurs
unsigned int *xor_vecteur(unsigned int *v1,unsigned int *v2, int N){
    unsigned int *resultat=(unsigned int*)malloc(sizeof(unsigned int)*N);
    for (int i=0;i<N;i++){
        resultat[i]=v1[i]^v2[i];
    }
    return resultat;
}

//produit matrice vecteur
unsigned int *produit_matrice_vecteur(unsigned int **m,unsigned int *v,int N){
    unsigned int *resultat=(unsigned int*)malloc(sizeof(unsigned int)*N);
    unsigned int tem[N];
    for (int i=0;i<N;i++){
        tem[i]=0;
        for (int j=0;j<N;j++){
            tem[i]=(m[i][j]&v[j])^tem[i];
        }
    }
    for (int i=0;i<N;i++){
        resultat[i]=tem[i]&0x1;
    }
    return resultat;
}
//produit matrice matrice
unsigned int **produit_matrice_matrice(unsigned int **m1,unsigned int **m2,int N){
    unsigned int **resultat = (unsigned int**)malloc(sizeof(unsigned int*)*N);
    for (int i=0;i<N;i++){
        unsigned int *colonne = (unsigned int*)malloc(sizeof(unsigned int)*N);
        for (int j=0;j<N;j++){
            colonne[j]=m2[j][i];
        }
        resultat[i]=produit_matrice_vecteur(m1,colonne,N);
        free(colonne);
    }
//transposée
    unsigned int k;
    for (int i=0;i<N;i++){
        for  (int j=0;j<N;j++){
            if (i>j){
                k=resultat[i][j];
                resultat[i][j]=resultat[j][i];
                resultat[j][i]=k;
            }
        }
    }
    return resultat;
}



///////matrice non carrée/////////
// gérer matrice aléa
unsigned int **mnc(int a,int b){
    unsigned int **m = (unsigned int**)malloc(sizeof(unsigned int*)*a);
    for (int i=0;i<a;i++){
        m[i]= (unsigned int*)malloc(sizeof(unsigned int)*b);
        for (int j=0;j<b;j++){
            m[i][j]=rand()&0x1;
        }
    }
    return m;
}


//Transposer une matrice non carée de taille (a*b) à (b*a)
unsigned int ** Transposee(unsigned int **M, unsigned int a, unsigned int b){
    unsigned int **M_transp =(unsigned int**)malloc(sizeof(unsigned int*)*b);
    for (unsigned int i=0;i<b;i++){
        M_transp[i]=(unsigned int*)malloc(sizeof(unsigned int)*a);
        for (unsigned int j=0;j<a;j++){
            M_transp[i][j]=M[j][i];
        }
    }
    return M_transp;

}


//produit vecteur matrice 
//(1*b)*(b*a)=(1*a) equivalent à (a*b)*(b*1)=(a*1)
unsigned int *produit_matricenoncarree_vecteur(unsigned int **m,unsigned int *v,int a, int b){
    unsigned int *resultat=(unsigned int*)malloc(sizeof(unsigned int)*a);
    //unsigned int tem[a];
    for (int i=0;i<a;i++){
        resultat[i]=0;
        for (int j=0;j<b;j++){
            resultat[i]=(m[i][j]&v[j])^resultat[i];
        }
    }
    for (int i=0;i<a;i++){
        resultat[i]=resultat[i]&0x1;
    }
    return resultat;
}



//multiplication de deux matrices non carrées
//m1 est de taille a*b, m2 est de taille b*c
unsigned int **produit_mat_noncarree(unsigned int **m1,unsigned int **m2,int a, int b, int c){
    unsigned int **resultat = (unsigned int**)malloc(sizeof(unsigned int*)*a);
    //le résultat est une matrice a*c
    for (int i=0;i<a;i++){
        resultat[i]= (unsigned int*)calloc(c,sizeof(unsigned int));
        for (int j=0;j<c;j++){
            for (int k=0;k<b;k++){
                resultat[i][j]=(resultat[i][j])^((m1[i][k]&1)&(m2[k][j]&1));
            }
        }
    }

    return resultat;
}


//affichage de matrice non carrée de taille a*b
void affiche_mnc(unsigned int **A,int a, int b){
    for (int i=0;i<a;i++){
        for (int j=0;j<b;j++){
            printf("%d\t",A[i][j]);
        }
        printf("\n");
    }
}

//////////pivot de Gauss/////////

//une fonction permettre de concaténer une matrice carrée et une matrice d'identité.
//N désigen la taille de la matrice m;
//la nouvelle matrice est de la taille 2N*N
unsigned int ** concatener(unsigned int **mc, int N){
    unsigned int **m = (unsigned int**)malloc(sizeof(unsigned int*)*N);
    for (int i=0;i<N;i++){
        m[i]= (unsigned int*)malloc(sizeof(unsigned int)*2*N);//fixer la taille de la nouvelle matrice 
        for (int j=0;j<N;j++){
            m[i][j]=mc[i][j];
        }
        for (int j=N;j<2*N;j++){
            if ((j-N)==i){
                m[i][j]=1;
            }
            else
            m[i][j]=0;
        }}
    return m;
}


////////Pivot de Gauss pour inverser une matrice inversible/////////
unsigned int ** inverser(unsigned int **m, int N){
    //concaténer avec une matrice d'identité
    unsigned int ** m_id=concatener(m,N);
    int i,j,k;
    int n=0;
    //boucle varie sur les colonnes 
    for(i=0;i<N;i++){
        //trouver le premier 1(le pivot) par ligne
        for (j=i;j<N;j++){
            //boucle varie sur les lignes de i-ème colonne
            if (m_id[j][i]==1){
                //si (j,i)=1, on déplace la j-ième ligne vers le haut: stocker la j-ième ligne dans *tem
                //puis échanger avec la n-ème ligne
                unsigned int *tem= (unsigned int*)malloc(sizeof(unsigned int*)*N);
                tem=m_id[j];
                m_id[j]=m_id[n];
                m_id[n]=tem;            
                //ensuite, la j-ième ligne devient la n-ième ligne. 
                //on utilise cette ligne pour éliminer tous les 1 dans cette colonne.   
                for (k=0;k<N;k++){
                    if ((m_id[k][i]==1)&(k!=i)){
                        unsigned int *tem1= (unsigned int*)malloc(sizeof(unsigned int*)*N);
                        tem1=xor_vecteur(m_id[k],m_id[n],2*N);
                        m_id[k]=tem1;
                    }
                }
            }
        }
        n+=1;    
    }
    unsigned int **m_inv=(unsigned int**)malloc(sizeof(unsigned int*)*N);
    for (i=0;i<N;i++){
        m_inv[i]=(unsigned int*)malloc(sizeof(unsigned int)*N);
        for (j=0;j<N;j++){
            m_inv[i][j]=m_id[i][j+N];
        }
    } 
    return (m_inv);
}

////////////Pivot de Gauss pour vérifier si une matrice est inversible////////
int inversible(unsigned int **m, int N){
        //concaténer avec une matrice d'identité
    unsigned int ** m_id=concatener(m,N);
    int i,j,k;
    int n=0;
    //boucle varie sur les colonnes 
    for(i=0;i<N;i++){
        //trouver le premier 1(le pivot) par ligne
        for (j=i;j<N;j++){
            //boucle varie sur les lignes de i-ème colonne
            if (m_id[j][i]==1){
                //si (j,i)=1, on déplace la j-ième ligne vers le haut: stocker la j-ième ligne dans *tem
                //puis échanger avec la n-ème ligne
                unsigned int *tem= (unsigned int*)malloc(sizeof(unsigned int*)*N);
                tem=m_id[j];
                m_id[j]=m_id[n];
                m_id[n]=tem;
                //affiche_mnc(m_id,N,2*N);  
                //printf("\n");                  
                //ensuite, la j-ième ligne devient la n-ième ligne. 
                //on utilise cette ligne pour éliminer tous les 1 dans cette colonne.   
                for (k=0;k<N;k++){
                    if ((m_id[k][i]==1)&(k!=i)){
                        unsigned int *tem1= (unsigned int*)malloc(sizeof(unsigned int*)*N);
                        tem1=xor_vecteur(m_id[k],m_id[n],2*N);
                        m_id[k]=tem1;
                    }
                }
            }
        }
        n+=1;    
    }
    for (i=0;i<N;i++){
        if (m_id[i][i]!=1){
            return 0;
        }
        
    }
    return 1;
}
void liberer_matrice(unsigned int **M, int lignes){
    if (M == NULL) return;
    for (int i = 0; i < lignes; i++) free(M[i]);
    free(M);
}
