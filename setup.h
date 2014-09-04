struct lattice{
  int Nsite;  // Number of sites
  int L; //length in one dimension 
  int R; //The supercell
  unsigned* idx_i;  //Configuration of lattice
  unsigned* idx_j;  //Configuration of lattice
  unsigned* idx_k;  //Configuration of lattice
  _Complex double* H;  //Hamiltonian
  char* conf; //Atom configuration 
  int stat; //status 
};

struct energy{
  int Ne; //number of energy
  int Nk; //number of mesh of k
  double* ek;
  double* kx;
  double* ky;
  double* kz;
  int stat;
};

void setupLattice(struct lattice *Lat, int L);
void setupEnergy(struct energy *E, int lsite, int Nk);
void confLattice(struct lattice *Lat);
void setupAtomConf(char *conf, int site);
void setupHamiltonian(double kx, double ky, double kz, double a, double hop_coef, double* E, struct lattice* Lat);
double Greenf(double* z, double* c_k, int* dim, double* e_k);
void freeLattice(struct lattice *Lat);
void freeEnergy(struct energy *E);
void print_idx(struct lattice* Lat);
void print_mat(double* matrix, int dimm, int dimn);
void print_cmat(_Complex double* matrix, int dimm, int dimn);
void print_H_idx(struct lattice* Lat);
