/**
 Setup initial lattice, Hamiltonian
 also printing
*/
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <complex.h>
#include <math.h>
#include "setup.h"


/**
* @param Lat The lattice structure  
* @param L The size of supercell 
*/
void setupLattice(struct lattice *Lat, int L)
{
  Lat->stat = 0;
  Lat->L = L;
  Lat->Nsite = Lat->L * Lat->L* Lat->L;
  Lat->idx_i = malloc(Lat->Nsite*sizeof(unsigned));
  Lat->idx_j = malloc(Lat->Nsite*sizeof(unsigned));
  Lat->idx_k = malloc(Lat->Nsite*sizeof(unsigned));
  Lat->conf = malloc(Lat->Nsite*sizeof(char));
  Lat->H = malloc(Lat->Nsite*Lat->Nsite*sizeof(_Complex double));
  confLattice(Lat);
}

void setupEnergy(struct energy *E, int lsite, int Nk){
  E->stat = 0;
  E->Nk = Nk*Nk*Nk;
  E->Ne = lsite;
  E->ek = (double*) malloc(sizeof(double)*E->Ne*E->Nk);
  E->kx = (double*) malloc(sizeof(double)*E->Nk*E->Ne);
  E->ky = (double*) malloc(sizeof(double)*E->Nk*E->Ne);
  E->kz = (double*) malloc(sizeof(double)*E->Nk*E->Ne);
}


/*
 Setup configuration of lattice. Map configuration from 3D lattice to one single number   
*/ 
void confLattice(struct lattice* Lat)
{
  for(int i=0; i<Lat->L; i++){
    for(int j=0; j<Lat->L; j++){
      for(int k=0; k<Lat->L; k++){
        Lat->idx_i[k + j*Lat->L + i*Lat->L*Lat->L] =i;
        Lat->idx_j[k + j*Lat->L + i*Lat->L*Lat->L] = j;
        Lat->idx_k[k + j*Lat->L + i*Lat->L*Lat->L] = k;
     }   
    }	
  }
}


void setupAtomConf(char* conf, int site){
  int times;
  double rand_num = 0.0;
  srand(time(NULL));
  for(int i=0; i<site; i++){
    times = i*i;
    while(times--){
      rand_num = (double)rand()/RAND_MAX;
    }
    conf[i] = (rand_num > 0.5) ? 'A': 'B';
  }
}

/*
Setup Hamiltonian and conf.
The disorder is on the site (subtitution)
*/
void setupHamiltonian(double kx, double ky, double kz, double a, double hop_coef, double* E, struct lattice* Lat)
{
  int dx, dy, dz, dr;
  double W = -2 * hop_coef * ( cos(kx*a) + cos(ky*a) + cos(kz*a) );
  c_setzero(Lat->H, Lat->Nsite, Lat->Nsite);
  int site, left, right, bottom, up, back, front;
 /* for(int i=0; i<Lat->Nsite; i++){
    left  = Lat->idx_k[i] + Lat->idx_j[i]*Lat->L + ((Lat->idx_i[i] - 1 + Lat->L)%Lat->L)*Lat->L*Lat->L;
    right = Lat->idx_k[i] + Lat->idx_j[i]*Lat->L + ((Lat->idx_i[i] + 1 + Lat->L)%Lat->L)*Lat->L*Lat->L;
    bottom= Lat->idx_k[i] + ((Lat->idx_j[i] - 1 + Lat->L)%Lat->L)*Lat->L + Lat->idx_i[i]*Lat->L*Lat->L;
    up    = Lat->idx_k[i] + ((Lat->idx_j[i] + 1 + Lat->L)%Lat->L)*Lat->L + Lat->idx_i[i]*Lat->L*Lat->L;
    back  = (Lat->idx_k[i] - 1 + Lat->L)%Lat->L + Lat->idx_j[i]*Lat->L + Lat->idx_i[i]*Lat->L*Lat->L;
    front  = (Lat->idx_k[i] + 1 + Lat->L)%Lat->L + Lat->idx_j[i]*Lat->L + Lat->idx_i[i]*Lat->L*Lat->L;
    Lat->H[i * Lat->Nsite  + i] = E[i];
    Lat->H[i * Lat->Nsite  + left] = W;
    Lat->H[i * Lat->Nsite  + right] = W;
    Lat->H[i * Lat->Nsite  + up] = W;
    Lat->H[i * Lat->Nsite  + bottom] = W;
    Lat->H[i * Lat->Nsite  + back] = W;
    Lat->H[i * Lat->Nsite  + front] = W;
  }
*/

    for(int i=0; i<Lat->Nsite; i++){
        for(int j=0; j<Lat->Nsite; j++){
            dx = (abs(Lat->idx_i[i]-Lat->idx_i[j])+Lat->L)%(Lat->L);
            dy = (abs(Lat->idx_j[i]-Lat->idx_j[j])+Lat->L)%(Lat->L);
            dz = (abs(Lat->idx_k[i]-Lat->idx_k[j])+Lat->L)%(Lat->L);
            if(dx != 0 && (dx == Lat->L-1 ) ) dx = 1;
            if(dy != 0 && (dy == Lat->L-1 ) ) dy = 1;
            if(dz != 0 && (dz == Lat->L-1)  ) dz = 1;
            dr = dx + dy + dz;
            if(dr == 0){
                Lat->H[i*Lat->Nsite + j] =  E[i] + W;
            }else if(dr == 1){
                Lat->H[i*Lat->Nsite + j] = W;
            }
        }
     }
    //print_H_idx(Lat);
    //print_cmat(Lat->H,Lat->Nsite,Lat->Nsite);
}

/**
 Free memories of lattice 
*/
void freeLattice(struct lattice *Lat)
{
  if(Lat->stat == 1)
  {
    free(Lat->idx_i);
    free(Lat->idx_j);
    free(Lat->idx_k);
    free(Lat->conf);
    free(Lat->H);
    Lat->stat = 0;
  }
  else
  {
    printf("Lattice is not yet allocated!\n");
    exit(1);
  }
}

void freeEnergy(struct energy *E)
{
  if(E->stat == 1)
  {
    free(E->ek);
    free(E->kx);
    free(E->ky);
    free(E->kz);
    E->stat = 0;
  }
  else
  {
    printf("Energy is not yet allocated!\n");
    exit(1);
  }
} 



//PRINTING
/*Print index */
void print_idx(struct lattice* Lat)
{
  int L = Lat->L;
  for(int i=0; i<L; i++){
    for(int j=0; j<L; j++){
      for(int k=0; k<L; k++){
        printf("idx[%u][%u][%u]\t= %i (%c) \n",Lat->idx_i[k+j*L+i*L*L],Lat->idx_j[k+j*L+i*L*L],Lat->idx_k[k+j*L+i*L*L],k+j*L+i*L*L,Lat->conf[k+j*L+i*L*L]);
      }
    }
  }
}

/*Print matrix form*/
void print_mat(double* matrix, int dimm, int dimn)
{
  for(int i=0; i<dimm; i++){
    for(int j=0; j<dimn; j++){
     printf("%8.4f",matrix[dimn*i+j]);
    }
    printf("\n");
  }
}

void print_cmat(_Complex double* matrix, int dimm, int dimn)
{
  for(int i=0; i<dimm; i++){
    for(int j=0; j<dimn; j++){
        if(cimag(matrix[dimn*i+j]) != 0.0){
            printf("%6.2f+%4.2f",creal(matrix[dimn*i+j]),cimag(matrix[dimn*i+j]) );
        }else{
            printf("%6.2f",creal(matrix[dimn*i+j]));
        }
    }
    printf("\n");
  }
}



/*Print H with index atom */
void print_H_idx(struct lattice* Lat)
{
  for(int i=0; i<Lat->Nsite; i++){
    for(int j=0; j<Lat->Nsite; j++){
 //    printf("(%i,%i,%i)(%i,%i,%i)  ",Lat->idx_i[i],Lat->idx_j[i], Lat->idx_k[i],Lat->idx_i[j],\
         Lat->idx_j[j],Lat->idx_k[j] );
        printf("(%i,%i) ", i, j);
    }
    printf("\n");
  }
}


