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

double W0  = 0.5;    //Hopping coefficient
double A   = 1.0;    //Periodicity
double e0  = 2.0;    //Energy
double gamm    = 5e-2;  //gamma
int Rg[3]      = {0, 0, 0}; //R for expansion G
double e_range[2] = {-10,10};
int e_mesh = 100;

int main(int argc, char* argv[])
{
  int Lsite; //Number of site in one dimension, in a unit cell
  int N_k;   //The grid number of K

  if(argc != 3){
      printf("error argument:----\n usage: %s number_of_site number_of_k_grid\n", argv[0]);
      return -1;
  }else{
      Lsite = atoi(argv[1]);
      N_k = (int)atoi(argv[2]);
  }
  omp_set_num_threads(8);

  /* Tic */
  double start = omp_get_wtime();

  double* En =(double *) malloc(sizeof(double)*Lsite*Lsite*Lsite);
  _Complex double* Zn =(_Complex double *) malloc(sizeof(_Complex double)*e_mesh);
  double dk = (2*PI/(Lsite*A))/(N_k-1);
  double de = (e_range[1] - e_range[0])/(e_mesh-1);

  for(int i=0; i<Lsite*Lsite*Lsite; i++) En[i] = e0;
  for(int i=0; i<e_mesh; i++) Zn[i] = e_range[0] + i*de + I*gamm;

  char* atomconf = (char *) malloc(sizeof(char)*Lsite*Lsite*Lsite);
  setupAtomConf(atomconf, Lsite*Lsite*Lsite);

  /*now printing part*/
  char fname1[20], fname2[20], fname3[20];
  char str_lsite[2]; sprintf(str_lsite,"%d",Lsite);
  strcpy(fname1,"outdata/b100-");strcat(fname1,str_lsite);strcat(fname1,".dat");
  strcpy(fname2,"outdata/b110-");strcat(fname2,str_lsite);strcat(fname2,".dat");
  strcpy(fname3,"outdata/b111-");strcat(fname3,str_lsite);strcat(fname3,".dat");
  FILE *f1 = fopen(fname1, "w");
  FILE *f2 = fopen(fname2, "w");
  FILE *f3 = fopen(fname3, "w");

  struct lattice* Lat;
  double* e_k;
  _Complex double* work;
  _Complex double* G_k;
  double* rwork;
  int lwork = pow(Lsite,6);
  int info;
  int N12 = (int)N_k/2;
  double kx = 0., ky = 0., kz = 0.;
  double Vbz_inv = pow(0.5*Lsite*A/PI,3);
  double weight_int = pow((dk/N_k),1);
  _Complex double* Gtt;

  /*Printing*/
  printf("Executing for %i atoms per unit cell .................\n", Lsite*Lsite*Lsite);
  printf("Lattice size: %i x %i x %i\n", Lsite, Lsite, Lsite);
  printf("Number of K_points: %i x %i x %i\n", N_k, N_k, N_k);
  printf("Size of energy mesh: %g ", de);
#pragma omp parallel
{
  if(omp_get_thread_num()== 0){
      printf("Number of thread: %i\n", omp_get_num_threads());
  }
}
  FILE *fdos = fopen("outdata/dos-0.dat", "w");
#pragma omp parallel private(Lat, e_k, G_k, Gtt, work, rwork, info, kx, ky, kz) shared(En, Zn)
{
    Lat = (struct lattice *)malloc(sizeof(struct lattice));
    setupLattice(Lat, Lsite);
    memcpy(Lat->conf, atomconf, sizeof(char)*Lat->Nsite);
    e_k = (double *)malloc(sizeof(double)*Lat->Nsite);
    work = (_Complex double *)malloc(sizeof(_Complex double)*lwork);
    rwork = (double *)malloc(sizeof(double)*(3*Lat->Nsite-2));
    G_k = (_Complex double *)malloc(sizeof(_Complex double)*Lat->Nsite*Lat->Nsite);
    Gtt = (_Complex double *)malloc(sizeof(_Complex double)*(Rg[0]+1)*(Rg[1]+1)*(Rg[2]+1)*Lat->Nsite*Lat->Nsite);
#pragma omp for
    for(int i=0; i<e_mesh; i++){
      csetzero(Gtt, Lat->Nsite, (Rg[0]+1)*(Rg[1]+1)*(Rg[2]+1)*Lat->Nsite);
      for(int k_x=0; k_x<N_k; k_x++){
          for(int k_y=0; k_y<N_k; k_y++){
              for(int k_z=0; k_z<N_k; k_z++){
                  kx = k_x*dk - PI/(Lsite*A);
                  ky = k_y*dk - PI/(Lsite*A);
                  kz = k_z*dk - PI/(Lsite*A);
                  setupHamiltonian(kx, ky, kz, A, W0, En, Lat);
                  zheev_("V", "L", &Lat->Nsite, Lat->H, &Lat->Nsite, e_k, work, &lwork, rwork, &info);
                  G_sum(G_k, e_k, Zn[i], Lat->Nsite, Lat->H);
                    Gtt[0] -= weight_int*G_k[0]*Vbz_inv/PI;
                    //printing to files
                    if(k_y == N12 && k_z == N12){ //000 -> 100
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
          }
      }
#pragma omp critical (dos)
{
  fprintf(fdos,"%10.4f%5s",Zn[i],""); fprintf(fdos, "%g\n", cimag(Gtt[0]));
}
    }
#pragma omp barrier
    Lat->stat = 1;
    free(work); free(rwork);free(e_k);
    free(Gtt); free(G_k);
    freeLattice(Lat);
}

  free(En);free(Zn);free(atomconf);
  fclose(f1);fclose(f3);fclose(f2);fclose(fdos);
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




