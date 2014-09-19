/**
 * Tight binding calculation with Green's Function
 * @author Cica Gustiani
 * @requires setup.c
 */
#define PI 3.14159265358979323846

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <complex.h>
#include "matvecop.h"
#include "setup.h"

double Greenf(double* z, double* c_k, int* dim, double* e_k);
//LAPACK
//void dsyev_( char*, char*, int*, double*, int*, double*, double*, int*, int* );
//void cheev_(char*, char*, int*, _Complex double*, int*, double*, _Complex double*, int*, double*, int*);
void zheev_(char*, char*, int*, _Complex double*, int*, double*, _Complex double*, int*, double*, int*);

//Parameters
int Lsite = 1;      //Number of site in one dimension, in a unit cell
int N_k = 100; //The grid number of K
double epsilon = 1e-10;
double W       = -0.5;    //Hopping coefficient
double A       = 1.0;    //periodicity
double e0       = 2.0;    //Energy

int main(int argc, char* argv[])
{
  lattice *Lat;

  Lat= malloc(sizeof(lattice));
  setupLattice(Lat, Lsite);

  double kx = 0., ky = 0., kz = 0.;
  double dk = 2*PI/(Lsite*(N_k-1));// (end - init + 1)/grid
  Lat->stat = 1;

  /*now printing part*/
  char fname1[20];
  char str_lsite[2]; sprintf(str_lsite,"%d",Lsite);
  strcpy(fname1,"b100-");strcat(fname1,str_lsite);strcat(fname1,".dat");
  FILE *f1 = fopen(fname1, "w");
  //get basis and eigen energy
  double* c_k = (double*)malloc(sizeof(double)*Lat->Nsite*Lat->Nsite);
                 memcpy(c_k,Lat->H,sizeof(double)*Lat->Nsite*Lat->Nsite);
  double* e_k = (double*)malloc(sizeof(double)*Lat->Nsite);
  int lwork = Lat->Nsite*Lat->Nsite;
  double* work = (_Complex double*)malloc(sizeof(_Complex double)*lwork);
  double* rwork = (_Complex double*)malloc(sizeof(_Complex double)*(3*Lat->Nsite-2));
  int info;
  int N12 = (int)N_k/2;
  for(int k_x=0; k_x<N_k; k_x++){
      for(int k_y=0; k_y<N_k; k_y++){
          for(int k_z=0; k_z<N_k; k_z++){
              kx = dk*(k_x-N12); ky = dk*(k_y-N12); kz = dk*(k_z-N12);
              setupHamiltonian(kx, ky, kz, A, W, e0, Lat);
              //zheev_("V", "L", &Lat->Nsite, Lat->H, &Lat->Nsite, e_k, work, &lwork, rwork, &info);
              //printing to files
              if(ky==0. && kz==0.){
                fprintf(f1,"%8.3f", kx);
                for(int j=0; j<Lat->Nsite; j++)fprintf(f1,"%10.5f", Lat->H[j]);
                fprintf(f1,"\n");
              }
          }
      }
  }
  fclose(f1);
  freeLattice(Lat);
  free(work); free(rwork); free(c_k);
  return 0;
}


/* G(z) = 1/ (z - e_k) */
double Greenf(double* z, double* c_k, int* dim, double* e_k)
{
  double dotp = 0.0;
  for(int i=0; i<dim; i++){

  }

  return 0.;
}




