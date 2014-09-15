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
#include <omp.h>
#include <math.h>
#include "matvecop.h"
#include "setup.h"

//LAPACK
void zheev_(char*, char*, int*, _Complex double*, int*, double*, _Complex double*, int*, double*, int*);
void progress(int i, int n_thread);

double W0  = 0.5;    //Hopping coefficient
double A   = 1.0;    //Periodicity
double e0  = 2.0;    //Energy
double gamm    = 5e-2;  //gamma
double e_range[2] = {-2,6};
int e_mesh = 100;

int main(int argc, char* argv[])
{
  int Lsite = 10; //Number of site in one dimension, in a unit cell
  int N_k = 1;   //The grid number of K

  omp_set_num_threads(4);

  /* Tic */
  double start = omp_get_wtime();
  double* En =(double *) malloc(sizeof(double)*Lsite*Lsite*Lsite);
  _Complex double* Zn =(_Complex double *) malloc(sizeof(_Complex double)*e_mesh);

  double de = (e_range[1] - e_range[0])/(e_mesh-1);

  for(int i=0; i<Lsite*Lsite*Lsite; i++) En[i] = e0;
  for(int i=0; i<e_mesh; i++) Zn[i] = e_range[0] + i*de + I*gamm;

  int lwork = pow(Lsite,6);
  int info;
  double Vbz_inv = pow(0.5*Lsite*A/PI,3);

   FILE *fdos = fopen("dos.dat", "w");
   struct lattice* Lat = (struct lattice *)malloc(sizeof(struct lattice));
   setupLattice(Lat, Lsite);

   double* e_k = (double *)malloc(sizeof(double)*Lat->Nsite);
   _Complex double* work = (_Complex double *)malloc(sizeof(_Complex double)*lwork);
   double* rwork = (double *)malloc(sizeof(double)*(3*Lat->Nsite-2));
   setupHamiltonian(0., 0., 0., A, W0, En, Lat);
   zheev_("V", "L", &Lat->Nsite, Lat->H, &Lat->Nsite, e_k, work, &lwork, rwork, &info);
   Lat->stat = 1;
   free(En);

#pragma omp parallel
{
  if(omp_get_thread_num()== 0){
      printf("Number of thread: %i\n", omp_get_num_threads());
  }
}
  /*Printing*/
  printf("Executing for %i atoms per unit cell .................\n", Lsite*Lsite*Lsite);
  printf("Gamma value %g \n", gamm);
  printf("Lattice size: %i x %i x %i\n", Lsite, Lsite, Lsite);
  printf("Number of K_points: %i x %i x %i\n", N_k, N_k, N_k);
  printf("Size of energy mesh: %g\n", de);
  _Complex double* Gtt;
  _Complex double* G_k;
  _Complex double* H_k;
  int done=0;
#pragma omp parallel private(G_k, Gtt, H_k) shared(Zn, Lat, e_k)
{
H_k = (_Complex double *)malloc(sizeof(_Complex double)*Lat->Nsite*Lat->Nsite);
memcpy(H_k, Lat->H, sizeof(_Complex double)*Lat->Nsite*Lat->Nsite); //eigenfunctions
G_k = (_Complex double *)malloc(sizeof(_Complex double)*Lat->Nsite*Lat->Nsite);
Gtt = (_Complex double *)malloc(sizeof(_Complex double)*Lat->Nsite);
double n_r;
#pragma omp for reduction(+ : done)
    for(int i=0; i<e_mesh; i++){
      if(omp_get_thread_num() == 0 )progress(done,omp_get_num_threads());
      G_sum(G_k, e_k, Zn[i], Lat->Nsite, H_k);
      for(int n=0; n<Lat->Nsite; n++){
          Gtt[n] = G_k[n]*Vbz_inv;
      }
      #pragma omp critical (dos)
      {
            fprintf(fdos,"%10.4f%5s",creal(Zn[i]),"");
            for(int n=0; n<Lat->Nsite; n++){
                n_r = gamm/(PI*pow((e_k[n]-creal(Zn[i])),2)+gamm*gamm);
                fprintf(fdos, "%15.5g", n_r);
            }
            fprintf(fdos, "\n");
      }
      done++;
    }
   free(Gtt); free(G_k);free(H_k);
}
  free(work); free(rwork);free(e_k);
  freeLattice(Lat);
  free(Zn);
  fclose(fdos);
#pragma omp parallel
{
    if(omp_get_thread_num()== 0){
        /* Toc */
        double end = omp_get_wtime();
        printf("Elapsed time: %g \n", end-start);
        printf("Calculation is successful (^_<)b \n");
        printf("\n");
    }
}
  return 0;
}


void progress(int i, int n_thread){
  if(i % 10 == 0){
      printf("progress: %i %  \n", i*n_thread );
  }
}



