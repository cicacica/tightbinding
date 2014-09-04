/* Matrix and vector operations */
/* Vector-vector multiplication */
#include<string.h>

double ddot(double *v1, double *v2, int dim){
  double res = 0.;
  for(int i=0; i<dim; i++){
      res += v1[i]*v2[i];
  }
  return res;
}

int idot(int *v1, int *v2, int dim){
  int res = 0.;
  for(int i=0; i<dim; i++){
      res += v1[i]*v2[i];
  }
  return res;
}


/* transpose a matrix, input is destroyed */
void transpose(double *mat, int dimr, int dimc){
  double* mat_ori = (double *)malloc(sizeof(double)*dimr*dimc);
  memcpy(mat_ori, mat, sizeof(double)*dimr*dimc);
  int i, j;
  for(int n=0; n<dimr*dimc; n++){
    i = n/dimr;
    j = n%dimr;
    mat[n] = mat_ori[dimc*j + i];
  }
  free(mat_ori);
}

void setzero(double *mat, int dimc, int dimr){
  for(int i=0; i<dimc*dimr; i++){
      mat[i] = 0.0;
  }
}

void c_setzero(_Complex double *mat, int dimc, int dimr){
  for(int i=0; i<dimc*dimr; i++){
      mat[i] = 0.0 + 0.0i;
  }
}


/**
 * return m1 * m2
 */
void mmmul(double *m1, int rdim1, int cdim1, double *m2, int rdim2, int cdim2, double *mres ){



}
