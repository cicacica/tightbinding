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
int N_k;        //The number of K points
double W  = 0.5;    //Hopping coefficient
double A  = 1.0;    //periodicity
double e0 = 2.0;    //Energy local of atom
double R[3] = {0, 0, 0}; //R vector
_Complex double gamm = 1e-6;
double* En;
double z_range = 5.0; //from +/ 5
int N_z = 10;

int main(int argc, char* argv[])
{
  if(argc != 3){
      printf("error argument:----\n usage: %s number_of_site number_of_k_grid\n", argv[0]);
      return -1;
  }else{
      Lsite = atoi(argv[1]);
      N_k = atoi(argv[2]);
  }

  omp_set_num_threads(1);
  double start = omp_get_wtime(); //tic

  /*General parts: lattice*/
  int Nsite = Lsite*Lsite*Lsite;
  struct lattice* Lat = (struct lattice *)malloc(sizeof(struct lattice));
  setupLattice(Lat, Lsite);
  setupAtomConf(Lat->conf, Nsite);

  /* G parts */
  _Complex double* G_k = (_Complex double *)malloc(sizeof(_Complex double)*Nsite*Nsite);
  _Complex double* Gtt = (_Complex double *)malloc(sizeof(_Complex double)*Nsite*(R[0]+1)*(R[1]+1)*(R[2]+1)*Nsite);
  csetzero(Gtt, Nsite, (R[0]+1)*(R[1]+1)*(R[2]+1)*Nsite);

  /*setup for printing band structure part*/
  char fname1[20], fname2[20], fname3[20];
  char str_lsite[2]; sprintf(str_lsite,"%d",Lsite);
  strcpy(fname1,"b100-");strcat(fname1,str_lsite);strcat(fname1,".dat");
  strcpy(fname2,"b110-");strcat(fname2,str_lsite);strcat(fname2,".dat");
  strcpy(fname3,"b111-");strcat(fname3,str_lsite);strcat(fname3,".dat");
  FILE *f1 = fopen(fname1, "w");
  FILE *f2 = fopen(fname2, "w");
  FILE *f3 = fopen(fname3, "w");

  /* More specific.. */
  double* En =(double *) malloc(sizeof(double)*Lat->Nsite);
  _Complex double* Zn =(_Complex double *) malloc(sizeof(_Complex double)*Lat->Nsite);
  double dk = ((2.*PI/(Lsite*A))+1.)/N_k;  //grid spacing for K points
  double de = ((2*z_range/N_z)+1.)/N_z;    //grid spacing for analyzed energy
  double Vbz = pow(2*PI/(Lsite*A),3);
  double weight_int = pow((dk/N_k),3);
  double kR;
  int N12 = (int)N_k/2;

  for(int i=0; i<Nsite; i++) En[i] = e0;
  for(int i=0; i<N_z; i++) Zn[i] = i*de + I*gamm;

  double kx,ky,kz;

  if(omp_get_thread_num()== 0){
      printf("Executing for %i atoms per unit cell .................\n", Lsite*Lsite*Lsite);
  }

  /* allocation for Lapack*/
  int lwork = Lat->Nsite*Lat->Nsite;
  int info;
  double* e_k = (double *)malloc(sizeof(double)*Nsite);
  _Complex double* work = (_Complex double *)malloc(sizeof(_Complex double)*lwork);
  double* rwork = (double *)malloc(sizeof(double)*(3*Lat->Nsite-2));

  for(int k_x=0; k_x<N_k; k_x++){
      for(int k_y=0; k_y<N_k; k_y++){
          for(int k_z=0; k_z<N_k; k_z++){
              kx = dk*(k_x-N12); ky = dk*(k_y-N12); kz = dk*(k_z-N12);
              setupHamiltonian(kx, ky, kz, A, W, En, Lat);
              //zheev_("V", "L", &Lat->Nsite, Lat->H, &Lat->Nsite, e_k, work, &lwork, rwork, &info);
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
      }
  }
  Lat->stat = 1;
  //free(work);free(rwork);
  freeLattice(Lat);
  free(En);free(Zn);
  free(G_k);free(Gtt);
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





