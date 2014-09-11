#define PI 3.14159265358979323846

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include <math.h>
#include <omp.h>

void csetzero(_Complex double *mat, int dimc, int dimr);

double W0  = -0.5;    //Hopping coefficient
double a   = 1.0;     //Lattice length
double e0  = 2.0;     //Energy
double e_imp = 3.2;   //Impurity energy
double gamm    = 5e-2;//gamma
int Rg[3]      = {5, 5, 5}; //R for expansion G
int N_k = 200;       //k-points
double e[5] = {-0.5, 0.0, 0.5, 1.0, 2.0 }; //observed energy

int main(void)
{
  /*tic*/
  double start = omp_get_wtime();
  omp_set_num_threads(8);

  _Complex double* G0_00;
  _Complex double* G0_0R;
  _Complex double* Z = (_Complex double *) malloc(sizeof(_Complex double)*5);
  for(int i=0; i<5; i++) Z[i] = e[i] + I*gamm;
  double dk = (2*PI/(a))/(N_k-1);
  double de = e_imp - e0;
  //double Vbz_inv = pow(0.5*a/PI,3);
  double weight_int = pow((1./N_k),3);
  FILE *f = fopen("dn.dat","w");
#pragma omp parallel private (G0_00, G0_0R)
  {
    G0_00 = (_Complex double *) malloc(sizeof(_Complex double)*5); //G^0_00
    G0_0R = (_Complex double *) malloc(sizeof(_Complex double)*5); //G^0_0R
   double dG_RR, H_k, kx, ky, kz, R;
   if(omp_get_thread_num()== 0){
       printf("Number of thread: %i\n", omp_get_num_threads());
   }
#pragma omp for
      for(int r1=0; r1<Rg[0]+1; r1++){
        for(int r2=0; r2<Rg[1]+1; r2++){
          for(int r3=0; r3<Rg[2]+1; r3++){
            csetzero(G0_00,1,5);
            csetzero(G0_0R,1,5);
             for(int k_x=0; k_x<N_k; k_x++){ //loop all over BZ
                for(int k_y=0; k_y<N_k; k_y++){
                  for(int k_z=0; k_z<N_k; k_z++){
                    kx = k_x*dk - PI/a;
                    ky = k_y*dk - PI/a;
                    kz = k_z*dk - PI/a;
                    H_k = e0 + 2*W0*(cos(kx*a) + cos(ky*a) + cos(kz*a));
                    if(k_x < N_k-1 && k_y < N_k -1 && k_z < N_k-1){ //The k_i = N_k is excluded
                        for(int i=0; i<5; i++){ //There are 5 observed energy
                          G0_00[i] += 1./(Z[i] - H_k);
                          G0_0R[i] += cexp(I*(kx*r1+ky*r2+kz*r3))/(Z[i] - H_k);
                        }
                    }
                  }
                }
              }
             /* print to file*/
#pragma omp critical (dos)
             {
             R = sqrt(r1*r1+r2*r2+r3*r3);
             fprintf(f, "%10.4f%5s", R,"");
             for(int i=0; i<5; i++){
                dG_RR = -cimag(G0_0R[i]*de*G0_0R[i]/(1-G0_00[i]*de))*weight_int/PI;
               fprintf(f,"%15.5f", dG_RR);
             }
             fprintf(f,"\n");
            }
          }
        }
      }
      free(G0_00);free(G0_0R);
  }

  fclose(f);
  free(Z);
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

/* Set each matrix element to zero */
void csetzero(_Complex double *mat, int dimc, int dimr){
  for(int i=0; i<dimc*dimr; i++){
      mat[i] = 0.0 + 0.0i;
  }
}






