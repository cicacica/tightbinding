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
int Lsite;      //Number of site in one dimension, in a unit cell
int N_k; //The grid number of K
double epsilon = 1e-10;
double W       = 0.5;    //Hopping coefficient
double A       = 1.0;    //periodicity
double e0       = 2.0;    //Energy
double* En;

int main(int argc, char* argv[])
{
  if(argc != 3){
      printf("error argument:----\n usage: %s number_of_site number_of_k_grid\n", argv[0]);
      return -1;
  }else{
      Lsite = atoi(argv[1]);
      N_k = atoi(argv[2]);
  }
  struct lattice *Lat = malloc(sizeof(struct lattice));
  setupLattice(Lat, Lsite);
  setupAtomConf(Lat->conf, Lat->Nsite);
  En = malloc(Lat->Nsite*sizeof(double));
  for(int i=0; i<Lat->Nsite; i++) En[i]=e0;
  double kx = 0., ky = 0., kz = 0.;
  double dk = ((2*PI/(Lsite*A))+1)/N_k;// (end - init + 1)/grid
  Lat->stat = 1;


  /*now printing part*/
  char fname1[20], fname2[20], fname3[20];
  char str_lsite[2]; sprintf(str_lsite,"%d",Lsite);
  strcpy(fname1,"b100-");strcat(fname1,str_lsite);strcat(fname1,".dat");
  strcpy(fname2,"b110-");strcat(fname2,str_lsite);strcat(fname2,".dat");
  strcpy(fname3,"b111-");strcat(fname3,str_lsite);strcat(fname3,".dat");
  FILE *f1 = fopen(fname1, "w");
  FILE *f2 = fopen(fname2, "w");
  FILE *f3 = fopen(fname3, "w");

  //struct energy *E = malloc(sizeof(struct energy));
  //setupEnergy(E, Lat->Nsite,N_k);
  //get basis and eigen energy
  double* c_k = (double*)malloc(sizeof(double)*Lat->Nsite*Lat->Nsite);
                 memcpy(c_k,Lat->H,sizeof(double)*Lat->Nsite*Lat->Nsite);
  double* e_k = (double*)malloc(sizeof(double)*Lat->Nsite);
  int lwork = Lat->Nsite*Lat->Nsite;
  double* work = (_Complex double*)malloc(sizeof(_Complex double)*lwork);
  double* rwork = (_Complex double*)malloc(sizeof(_Complex double)*(3*Lat->Nsite-2));
  //double* Gk = (_Complex double*)malloc(sizeof(_Complex double)*N_k*N_k*N_k);
  int info;
  //int k=0;
  int N12 = (int)N_k/2;
  for(int k_x=0; k_x<N_k; k_x++){
      for(int k_y=0; k_y<N_k; k_y++){
          for(int k_z=0; k_z<N_k; k_z++){
              kx = dk*(k_x-N12); ky = dk*(k_y-N12); kz = dk*(k_z-N12);
              setupHamiltonian(kx, ky, kz, A, W, En, Lat);
              //E->kx[k]=kx; E->ky[k]=ky; E->kz[k]=kz;
              zheev_("V", "L", &Lat->Nsite, Lat->H, &Lat->Nsite, e_k, work, &lwork, rwork, &info);
              //k++;
              //printing to files
              if(ky==0. && kz==0.){
                fprintf(f1,"%8.3f", kx);
                for(int j=0; j<Lat->Nsite; j++)fprintf(f1,"%10.5f", e_k[j]/2);
                fprintf(f1,"\n");
              }
              if(kz==0){
                  fprintf(f2,"%8.3f %8.3f", kx, ky);
                  for(int j=0; j<Lat->Nsite; j++)fprintf(f2,"%10.5f", e_k[j]);
                  fprintf(f2,"\n");
              }
              fprintf(f3,"%8.3f %8.3f %8.3f", kx, ky, kz);
              for(int j=0; j<Lat->Nsite; j++)fprintf(f3,"%10.5f", e_k[j]);
              fprintf(f3,"\n");
              //calculate G


          }
      }
      fprintf(f2,"\n");fprintf(f3,"\n");
  }
  //E->stat=1;
  /*for(int i=0; i<E->Ne*E->Nk; i++){
      if(E->ky[i]==0. && E->kz[i]==0.){
          fprintf(f1,"%8.3f", E->kx[i]);
          for(int j=0; j<E->Ne; j++){
              fprintf(f1,"%10.5f", E->ek[i*E->Ne + j]);
          }
          fprintf(f1,"\n");
      }
  }*/
  fclose(f1);fclose(f2);fclose(f3);
  freeLattice(Lat);
  //freeEnergy(E);
  free(work); free(rwork); free(c_k); free(En);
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





