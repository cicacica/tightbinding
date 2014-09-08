/**
 * Fill the G_{t,t'}(Z) matrix
 * Input mainly eigenvector of Hamiltonian
 * c_k is in column order
 */
void G_sum(_Complex double* G_k, double* E_n, _Complex double z, int size, _Complex double* c_k){
  ctranspose(c_k, size, size);
  csetzero(G_k, size, size);
  _Complex double* ck_n = (_Complex double *) malloc(sizeof(_Complex double)*size*size);
  for(int i=0; i<size; i++){
        //get ck_n
        for(int z1=0; z1<size; z1++){
          for(int z2=0; z2<size; z2++){
             ck_n[z1*size+z2] = c_k[i*size+z1]*conj(c_k[i*size+z2])/(z - E_n[i]);
          }
        }
        for(int j=0; j<size; j++){
            for(int k=0; k<size; k++){
                //add to G_k
                 G_k[j*size+k] += ck_n[j*size+k];
            }
        }
  }
  free(ck_n);
}


void getGtt(_Complex double* Gtt, _Complex double G0_00, _Complex double G0_0R, double e_imp, double e0){
    _Complex double G0_RR = G0_00*1.0;
    _Complex double G0_R0 = conj(G0_0R);
    _Complex double norm  = 1./(1. - G0_00*(e_imp - e0));
    Gtt[0] = norm*G0_00;   //G00
    Gtt[1] = norm*(G0_00*G0_0R*(e_imp-e0) + G0_0R*(1-G0_00*(e_imp-e0)));
    Gtt[2] = norm*G0_R0;
    Gtt[3] = norm*(G0_R0*G0_0R*(e_imp-e0) + G0_RR*(1-G0_00*(e_imp-e0)));
}




