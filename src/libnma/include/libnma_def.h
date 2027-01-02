#ifndef LIBNMA_DEF_H_
#define LIBNMA_DEF_H_

#include "nma.h"

// Just for back-compatibility with "nmac"
void save_ascii_defmob (int , double *, double *,  double *, char *, char *filename=NULL);
void save_ascii_defmob (int num_atoms, double *deform, double *mob,  double *bf);
void compute_def (int , float *, double *, myfloat *, myfloat *, int, int, double **, double **);
// Mon modified (25/3/2010)
void compute_def(int num_atoms, float *pdb_model, double *dist_matrix,
                  floating *eigval, floating *eigvect, int neigval, int nf1,
                  double **defp, double  **mobp, double dc=15);
void norm_defmob (int , double *);

// They were "extern" before...
void ludcmp(double **, int , int *, double *, double * );
void hardy( int num_points, double * dist_matrix, double ** a, double ** b, int * indx, double *vv, double dc=15 );
void grad_hmq(float *, int, double **, double **, int *, double *,
              double *, double *, double *, double * );
double lnorm(double, double, double, double, double, double);
void djacobi3( double [4][4], int , double [4], double [4][4], int * );
void lubksb(double **, int, int *, double []);
void compute_def (int , float *, double *, float *, float *, int, int, double **, double **);
void save_ascii_defmob (int, double *, double *);
void norm_defmob (int , double *);

// ---------------------------------------------------------------------------------------
// Deformability (order 1) and flexibility (order 2) from the covariance of internal angles
// ---------------------------------------------------------------------------------------
// Order 1 is the variance of an angle q_i; order 2 the variance of its change between
// consecutive residues, q_(i+1) - q_i. Both are in rad^2, in units of KbT over the force
// constant unit. Every one of them is the variance of a sparse linear combination of the
// coordinates of the model, so the same two functions serve internal and Cartesian modes.

// Sparse linear combination of coordinates: sum_k c[k]*x[i[k]]
typedef struct
{
	int n; // number of terms (0 = the angle does not exist)
	int i[15];
	double c[15];
} linform;

// Mobile internal coordinate: its residue and its kind
// kind: 'f' phi, 'p' psi, 'x' chi, 'a','b','g','e','z' nucleotide backbone, 't','r' inter-segment
typedef struct
{
	int res; // residue index (the first one of the segment for 't' and 'r')
	int seg; // segment index
	char kind;
} icinfo;

// Inverts a symmetric positive definite matrix in place (packed upper triangle, a[i+j*(j+1)/2], i<=j).
// Returns 0, or the LAPACK error code (>0: not positive definite).
int invert_packed(double *a, int n);

// Adds to a (mass-weighted) Cartesian Hessian the six rigid-body modes, as stiff ones, so it can be inverted.
// The variance of any angle is the same with them. mass = NULL if there is no mass-weighting.
void stiffen_rigid_body(double *hess, const float *coord, const double *mass, int num_atoms);

// Variance of a linear form from a packed covariance matrix. mass: if not NULL, the covariance
// is that of mass-weighted Cartesian coordinates.
double var_packed(const linform *f, const double *covar, const double *mass=NULL);
// Variance of a linear form from the modes [first,last)
double var_modes(const linform *f, const double *eigval, const double *eigvec, int size, int first, int last);

// a - b
linform diff_linform(const linform *a, const linform *b);

// Derivatives of the angle (r0,r1,r2) and of the dihedral (r0,r1,r2,r3). at[] = atom indices in coord.
linform bend_linform(const float *coord, const int *at);
linform dihedral_linform(const float *coord, const int *at);

// Lists the mobile internal coordinates, in the order of the modes. Returns their number.
int list_ics(Macromolecule *mol, tri *props, bool *fixed, int model, int type, bool *addrot, icinfo **p_ics);

#endif /*LIBNMA_DEF_H_*/
