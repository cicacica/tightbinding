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

int Lsite;      //Number of site in one dimension, in a unit cell
int N_k; //The grid number of K
double W       = 0.5;    //Hopping coefficient
double A       = 1.0;    //periodicity
double e0       = 2.0;    //Energy
_Complex double gamm = 1e-10;
double* En;
_Complex double* Zn;

int main(int argc, char* argv[])
{
  if(argc != 3){
      printf("error argument:----\n usage: %s number_of_site number_of_k_grid\n", argv[0]);
      return -1;
  }else{
      Lsite = atoi(argv[1]);
      N_k = atoi(argv[2])/Lsite;
  }

  omp_set_num_threads(8);

  /* Tic */
  double start = omp_get_wtime();
  double* En =(double *) malloc(sizeof(double)*Lsite*Lsite*Lsite);
  double* Zn =(_Complex double *) malloc(sizeof(_Complex double)*Lsite*Lsite*Lsite);
  for(int i=0; i<Lsite*Lsite*Lsite; i++) {
      En[i] = e0;
      Zn[i] = En[i] + I*gamm;
  }
  double dk = ((2*PI/(Lsite*A))+1)/N_k;// (end - init + 1)/grid

  /*now printing part*/
  char fname1[20], fname2[20], fname3[20];
  char str_lsite[2]; sprintf(str_lsite,"%d",Lsite);
  strcpy(fname1,"b100-");strcat(fname1,str_lsite);strcat(fname1,".dat");
  strcpy(fname2,"b110-");strcat(fname2,str_lsite);strcat(fname2,".dat");
  strcpy(fname3,"b111-");strcat(fname3,str_lsite);strcat(fname3,".dat");
  FILE *f1 = fopen(fname1, "w");
  FILE *f2 = fopen(fname2, "w");
  FILE *f3 = fopen(fname3, "w");

  char* atomconf = (char *) malloc(sizeof(char)*Lsite*Lsite*Lsite);
  setupAtomConf(atomconf, Lsite*Lsite*Lsite);

  struct lattice *Lat;
  double* e_k;
  _Complex double* work;
  _Complex double* G_k;
  double* rwork;
  int lwork;
  int info;
  int N12 = (int)N_k/2;
  double kx = 0., ky = 0., kz = 0.;
  double Vbz_inv = 1./pow(2*PI/(Lsite*A),3);
  double weight_int = pow((dk/N_k),3);
  double kR;
  _Complex double* Gtt = (_Complex double *)malloc(sizeof(_Complex double)*pow(Lsite,6));
  csetzero(Gtt, Lsite*Lsite*Lsite, Lsite*Lsite*Lsite);
#pragma omp parallel private(Lat, e_k, G_k, work, rwork, lwork, info, kx, ky, kz, kR) shared(En, Zn, Gtt)
{
    if(omp_get_thread_num()== 0){
        printf("Executing for %i atoms per unit cell .................\n", Lsite*Lsite*Lsite);
    }
    Lat = (struct lattice *)malloc(sizeof(struct lattice));
    setupLattice(Lat, Lsite);
    memcpy(Lat->conf, atomconf, sizeof(char)*Lat->Nsite);
    lwork = Lat->Nsite*Lat->Nsite;
    e_k = (double *)malloc(sizeof(double)*Lat->Nsite);
    work = (_Complex double *)malloc(sizeof(_Complex double)*lwork);
    rwork = (double *)malloc(sizeof(double)*(3*Lat->Nsite-2));
    G_k = (_Complex double *)malloc(sizeof(_Complex double)*Lat->Nsite*Lat->Nsite);
#pragma omp for
    for(int k_x=0; k_x<N_k; k_x++){
        for(int k_y=0; k_y<N_k; k_y++){
            for(int k_z=0; k_z<N_k; k_z++){
                kx = dk*(k_x-N12); ky = dk*(k_y-N12); kz = dk*(k_z-N12);
                setupHamiltonian(kx, ky, kz, A, W, En, Lat);
                zheev_("V", "L", &Lat->Nsite, Lat->H, &Lat->Nsite, e_k, work, &lwork, rwork, &info);
#pragma omp critical
{
                  //printing to files
                  if(ky==0. && kz==0.){ //000 -> 100
                    fprintf(f1,"%8.3f", kx);
                    for(int j=0; j<Lat->Nsite; j++)fprintf(f1,"%10.5f", e_k[j]);
                    fprintf(f1,"\n");
                  }
                  if((k_x == k_y) && k_y == k_z){
                      fprintf(f3,"%8.3f", sqrt(kx*kx+ky*ky+kz*kz));
                      for(int j=0; j<Lat->Nsite; j++) fprintf(f3,"%10.5f", e_k[j]);
                      fprintf(f3,"\n");
                  }
                  if(k_z == 0 && k_x == k_y){
                      fprintf(f2,"%8.3f", sqrt(kx*kx+ky*ky));
                      for(int j=0; j<Lat->Nsite; j++) fprintf(f2,"%10.5f", e_k[j]);
                      fprintf(f2,"\n");
                  }
}
    G_sum(G_k, e_k, Zn, Lat->Nsite, Lat->H);
#pragma omp critical
{
  if(k_x < N_k-1 && k_y < N_k-1 && k_z < N_k-1){ //omitting the point 2*PI/L
      for(int i=0; i<Lat->Nsite; i++){
        for(int j=0; j<Lat->Nsite; j++){
            kR = kx*(Lat->idx_i[i]-Lat->idx_i[j]) + ky*(Lat->idx_j[i]-Lat->idx_j[j])+kz*(Lat->idx_k[i]-Lat->idx_k[j]);
            Gtt[i*Lat->Nsite+j] = Gtt[i*Lat->Nsite+j] + G_k[i*Lat->Nsite+j]*cexp(I*kR)*weight_int;
            printf("%f, %f, %f, %f \n", cimag(Gtt[i*Lat->Nsite+j]), creal(G_k[i*Lat->Nsite+j]), kR, cexp(I*kR)*weight_int*Vbz_inv );
        }
      }
  }
}
            }
        }
    }
#pragma omp barrier
  Lat->stat = 1;
  free(work); free(rwork);
  freeLattice(Lat);
}
  print_cmat(Gtt, Lsite*Lsite*Lsite, Lsite*Lsite*Lsite);
  free(En);free(Gtt);
  fclose(f1);fclose(f3);fclose(f2);
  /* Toc */
  double end = omp_get_wtime();
#pragma omp parallel
{
    if(omp_get_thread_num()== 0){
        printf("Lattice size: %i x %i x %i\n", Lsite, Lsite, Lsite);
        printf("Number of K_points: %i x %i x %i\n", N_k, N_k, N_k);
        printf("Number of thread: %i\n", omp_get_num_threads());
        printf("Elapsed time: %g \n", end-start);
        printf("Calculation is successful (^_<)b \n\n ");
    }
}
  return 0;
}





