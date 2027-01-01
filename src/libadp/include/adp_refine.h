/*
 * adp_refine.h
 *
 * Scores maximised by the off-lattice refinement of ADP_EM: correlation between an
 * EM map and the map simulated from the moved atoms, plain (CC) or after a Laplacian
 * filter (LCC). adpem refines one structure around a lattice solution (adp_fit),
 * adpem_opt several structures at once (adp_multifit). The signatures are those of an
 * NLopt objective; "grad" is not used and "data" is the adp_fit or adp_multifit.
 */

#ifndef ADP_REFINE_H_
#define ADP_REFINE_H_

#include <libvolume/include/floatops.h>
#include <libpdb/include/Macromolecule.h>

/// Laplacian kernel, 3x3x3
extern float adp_laplacian[27];

/// One structure. The variables are offsets (3 Euler angles, 3 grid shifts) from "sol".
typedef struct {

	double sol[6];
	vlVolume *vol;    // target map (Laplacian filtered for fit_LCC)
	vlVolume *vol2;   // work maps, same size
	vlVolume *dump;
	unsigned dim_vol; // number of voxels
	float * kernel;   // Gaussian kernel and its side
	int dim_vox;
	double sqrtTotal1;
	vlPoint3f pos;

	double average1;
	double average2;
	double sqrt_sigma1;
	double sqrt_sigma2;

	Macromolecule *pdb;
	Macromolecule *pdbAux;
	float *coorde;    // centred coordinates and weight of each atom
	float *Ne;
	int num_atoms;

	Dimensions *oldPosition;

} adp_fit;

/// Correlation, to be maximised.
double fit_CC(unsigned n, const double *x, double *grad, void *data);
/// Laplacian correlation, to be maximised.
double fit_LCC(unsigned n, const double *x, double *grad, void *data);

/// Several structures. The variables are 3 Euler angles and 3 shifts (A) for each one.
typedef struct {

	vlVolume *vol;
	vlVolume *vol2;
	vlVolume *dump;
	vlVolume *fixed;  // map of the structures that do not move

	unsigned dim_vol;
	float * kernel;
	int dim_vox;
	double sqrtTotal1;
	vlPoint3f pos;    // map origin

	double average1;
	double average2;
	double sqrt_sigma1;
	double sqrt_sigma2;

	Macromolecule **pdb;
	float **coorde;
	float **Ne;
	float **BFS;
	int *num_atoms;

	Dimensions **oldPosition;

} adp_multifit;

/// Minus the correlation, to be minimised.
double multifit_CC(unsigned n, const double *x, double *grad, void *data);
/// Minus the Laplacian correlation, to be minimised.
double multifit_LCC(unsigned n, const double *x, double *grad, void *data);

#endif
