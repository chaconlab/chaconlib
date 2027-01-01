/*
 * korp_gmm.h
 *
 *  Created on: Oct 4, 2017
 *      Author: mon
 */

#ifndef KORP_GMM_H_
#define KORP_GMM_H_

#include <armadillo> // Armadillo linear algebra library (for GMM) http://arma.sourceforge.net/docs.html (documentation)
using namespace arma; // Namespace for Armadillo linear algebra library
#include "korp_core.h"
#include "korp_mem.h"


// Checking whether GMM covariances are (true=ok or false=Zero-covariance-component)
bool gmm_covcheck(gmm_diag gmm);
bool gmm_covcheck(gmm_full gmm);

// Show all Diagonal Gaussians found in a GMM
//  gmm --> Armadillo's "fgmm_diag" object
//  f   --> File handle for fprintf output (default: stdout)
void gmm_show6D(gmm_diag gmm, FILE *f = stdout);
// Show all Diagonal Gaussians found in a GMM
//  gmm --> Armadillo's "fgmm_diag" object
//  f   --> File handle for fprintf output (default: stdout)
void gmm_show6D(gmm_full gmm, FILE *f = stdout);

// Compute the Log(P) 3D map from a Diagonal GMM (using our 3D Map structure)
//  gmm --> Input GMM
//  map --> Output map (must be pre-allocated)
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
void gmm2logP(gmm_diag gmm, float **map, float *br, mesh **ms, int nm);
// Compute the Log(P) 3D map from a Full GMM (using our 3D Map structure)
//  gmm --> Input GMM
//  map --> Output map (must be pre-allocated)
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
void gmm2logP(gmm_full gmm, float **map, float *br, mesh **ms, int nm);

// Compute the Log(P) 6D map from a Diagonal GMM (using our 6D Map structure)
//  gmm --> Input GMM
//  map --> Output map (must be pre-allocated)
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
void gmm2logP(gmm_diag gmm, float ****map, float *br, mesh **ms, int nm);
// Compute the Log(P) 6D map from a Full GMM (using our 6D Map structure)
//  gmm --> Input GMM
//  map --> Output map (must be pre-allocated)
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
void gmm2logP(gmm_full gmm, float ****map, float *br, mesh **ms, int nm);

// Resample a GMM into an Observables float map (in 3D) using our Map structure (Diagonal gaussians)
//  gmm  --> Input GMM (Diagonal GMM)
//  map  --> Output map (must be pre-allocated)
//  no   --> Total number of observations
//  br   --> Boundary radius array
//  ms   --> Meshes array
//  nm   --> Number of meshes in "ms"
//  nre  --> Number of random re-samples (=0 to disable random re-sampling)
//  sigma -> Sigma (each dimension increment will be multiplied by sigma to scale the random normal perturbation)
void gmm2obs(gmm_diag gmm, float **map, int no, float *br, mesh **ms, int nm, int nre=0, float sigma=0.1);
// Resample a GMM into an Observables float map (in 3D) using our Map structure (Full gaussians)
//  gmm  --> Input GMM (Full GMM)
//  map  --> Output map (must be pre-allocated)
//  no   --> Total number of observations
//  br   --> Boundary radius array
//  ms   --> Meshes array
//  nm   --> Number of meshes in "ms"
//  nre  --> Number of random re-samples (=0 to disable random re-sampling)
//  sigma -> Sigma (each dimension increment will be multiplied by sigma to scale the random normal perturbation)
void gmm2obs(gmm_full gmm, float **map, int no, float *br, mesh **ms, int nm, int nre=0, float sigma=0.1);

// Resample a GMM into an Observables float map using our Map structure (Diagonal gaussians)
//  gmm  --> Input GMM (Diagonal GMM)
//  map  --> Output map (must be pre-allocated)
//  no   --> Total number of observations
//  br   --> Boundary radius array
//  ms   --> Meshes array
//  nm   --> Number of meshes in "ms"
//  nre  --> Number of random re-samples (=0 to disable random re-sampling)
//  sigma -> Sigma (each dimension increment will be multiplied by sigma to scale the random normal perturbation)
void gmm2obs(gmm_diag gmm, float ****map, int no, float *br, mesh **ms, int nm, int nre=0, float sigma=0.1);
// Resample a GMM into an Observables float map using our Map structure (Full gaussians)
//  gmm --> Input GMM (Full GMM)
//  map --> Output map (must be pre-allocated)
//  no  --> Total number of observations
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
//  nre  --> Number of random re-samples (=0 to disable random re-sampling)
//  sigma -> Sigma (each dimension increment will be multiplied by sigma to scale the random normal perturbation)
void gmm2obs(gmm_full gmm, float ****map, int no, float *br, mesh **ms, int nm, int nre=0, float sigma=0.1);


// KORP 3D Diagonal GMM energy function
float korpGMM3Dd(contact *contacts, int icont, field<gmm_diag> gmms, field<gmm_diag> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa, int nsmaps=1, bool use_ji=false);
// KORP 3D Full GMM energy function
float korpGMM3Df(contact *contacts, int icont, field<gmm_full> gmms, field<gmm_full> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa, bool use_ji=false);

// KORP 4D Diagonal GMM energy function
float korpGMM4Dd(contact *contacts, int icont, field<gmm_diag> gmms, field<gmm_diag> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa);
// KORP 6D Full GMM energy function
float korpGMM4Df(contact *contacts, int icont, field<gmm_full> gmms, field<gmm_full> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa);

// KORP 6D Diagonal GMM energy function
float korpGMM6Dd(contact *contacts, int icont, field<gmm_diag> gmms, field<gmm_diag> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa);
// KORP 6D Full GMM energy function
float korpGMM6Df(contact *contacts, int icont, field<gmm_full> gmms, field<gmm_full> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa);

// Translate from contacts to field of matrices with the points to be evaluated
field<mat> cont2field(contact *contacts, int icont, int nft, int nintfra, char **mapping, float *br, char *iaa, int nb, int nb2=-1);

// KORP 6D Diagonal GMM energy function
float korpGMM6Dd(field<mat> contfield, field<gmm_diag> gmms, field<gmm_diag> refs);


// Optimize GMM using Log(P) from GMM (no maps required at all)
gmm_diag optiGMMd(int *ng, float *gscore, mat data, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall);
gmm_full optiGMMf(int *ng, float *gscore, mat data, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall);

// Optimize 3D GMM using either Observables map (obs=true) or Log(P) map (obs=false) from maps
gmm_diag optiGMMd(int *ng, float *gscore, mat data, float **aamaps, mesh **meshes, int nr, float *br, int ndata, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall, bool obs=true, int nre=1, float resigma=0.2, float **arma=NULL);
gmm_full optiGMMf(int *ng, float *gscore, mat data, float **aamaps, mesh **meshes, int nr, float *br, int ndata, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall, bool obs=true, int nre=1, float resigma=0.2, float **arma=NULL);

// Optimize 6D GMM using either Observables map (obs=true) or Log(P) map (obs=false) from maps
gmm_diag optiGMMd(int *ng, float *gscore, mat data, float ****aamaps, mesh **meshes, int nr, float *br, int ndata, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall, bool obs, int nre, float resigma, float ****arma=NULL);
gmm_full optiGMMf(int *ng, float *gscore, mat data, float ****aamaps, mesh **meshes, int nr, float *br, int ndata, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall, bool obs, int nre, float resigma, float ****arma=NULL);


#endif /* KORP_GMM_H_ */
