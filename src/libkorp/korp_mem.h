/*
 * korp_mem.h
 *
 *  Created on: Sep 7, 2017
 *      Author: mon
 */

#ifndef KORP_MEM_H_
#define KORP_MEM_H_


#include "korp.h"
#include "korp_io.h"

// 4D Integer/Float Map initialization: r(1D) + alpha(1D) + beta(1D) + gamma(1D)
//   INPUT:  *****p_map --> Map (if NULL, then it allocates memory)
//           nr         --> Number of radial bins
//           nab        --> Number of bins for alpha or beta angles (both are equal)
//           nc         --> Number of bins for gamma angles
//   OUTPUT: Map size in number of bytes (int)
int initMap(int *****p_map, int nr, int nab, int nc);
int initMap(float *****p_map, int nr, int nab, int nc);

// 6D Integer/Float Map initialization: r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
//   INPUT:  *****p_map --> Map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: Map size in number of bytes (int)
int initMap(int *****p_map, mesh **meshes, int nm);
int initMap(float *****p_map, mesh **meshes, int nm);
// 3D Integer/Float Map initialization: r(1D) + thetaA,psiA(2D)
//   INPUT:  ***p_map --> Map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: Map size in number of bytes (int)
int initMap(int ***p_map, mesh **meshes, int nm);
int initMap(float ***p_map, mesh **meshes, int nm);
// Convert 6D Integer map into an already initialized Float map
//   INPUT:  ****mapi --> Input integer map
//           ****mapf --> Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void convertMap(int ****mapi, float ****mapf, mesh **meshes, int nm);
// Convert 4D Integer map into an already initialized Float map
//   INPUT:  ****mapi --> Input integer map
//           ****mapf --> Output float map
//           nr         --> Number of radial bins
//           nab        --> Number of alpha or beta bins
//           nc         --> Number of gamma bins
void convertMap(int ****mapi, float ****mapf, int nr, int nab, int nc);
// Convert 3D Integer map into an already initialized Float map
//   INPUT:  **mapi --> Input integer map
//           **mapf --> Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void convertMap3D(int **mapi, float **mapf, mesh **meshes, int nm);
// Accumulates the 6D Integer maps "mapi" into "mapa"
//   INPUT:  ****mapa --> Accumulated integer map (must be already initialized)
//           ****mapi --> integer map to be summed in "mapa"
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void accumulateMap(int ****mapa, int ****mapi, mesh **meshes, int nm);
// Accumulates the 4D Integer maps "mapi" into "mapa"
//   INPUT:  ****mapa --> Accumulated integer map (must be already initialized)
//           ****mapi --> integer map to be summed in "mapa"
//           nr         --> Number of radial bins
//           nab        --> Number of alpha or beta bins
//           nc         --> Number of gamma bins
void accumulateMap(int ****mapa, int ****mapi, int nr, int nab, int nc);
// Accumulates the 3D Integer maps "mapi" into "mapa"
//   INPUT:  **mapa --> Accumulated integer map (must be already initialized)
//           **mapi --> integer map to be summed in "mapa"
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void accumulateMap3D(int **mapa, int **mapi, mesh **meshes, int nm);
// Compute the Pearson's correlation (rho) between two 6D Integer maps
//   INPUT:  ****map1 --> Input integer map 1
//           ****map2 --> Input integer map 2
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
double corrMaps(int ****map1, int ****map2, mesh **meshes, int nm);
// Compute the Pearson's correlation (rho) between two 6D Float maps
//   INPUT:  ****map1 --> Input float map 1
//           ****map2 --> Input float map 2
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
double corrMaps(float ****map1, float ****map2, mesh **meshes, int nm);
// Compute the Pearson's correlation (rho) between two 3D Float maps
//   INPUT:  **map1 --> Input float map 1 (3D)
//           **map2 --> Input float map 2 (3D)
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
double corrMaps(float **map1, float **map2, mesh **meshes, int nm);

// Compute Order_AVE 3D map from a Pobs and Pref maps [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 6D map for X-Y type interaction [float]
//        tmap   --> Input 6D reference map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
void subtractMap(float **imap, float **tmap, mesh **mesh, int nr);
// Compute Order_AVE 6D map from a Pobs and Pref maps [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 6D map for X-Y type interaction [float]
//        tmap   --> Input 6D reference map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
void subtractMap(float ****imap, float ****tmap, mesh **mesh, int nr);
// Compute Order_AVE 4D map from a Pobs and Pref maps [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 4D map for X-Y type interaction [float]
//        tmap   --> Input 4D reference map for All-type interaction [float]
//        nr     --> Number of radial bins
//        nab    --> Number of alpha or beta bins
//        nc     --> Number of gamma bins
void subtractMap(float ****imap, float ****tmap, int nr, int nab, int nc);

// Compute the Log(Probability) from a float observations 3D map
//   INPUT:  **map --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void obs2logP(float **map, mesh **meshes, int nm);
// Compute the Log(Probability) from a float observations 6D map
//   INPUT:  ****map --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void obs2logP(float ****map, mesh **meshes, int nm);

// Return the cell indices of the maximum value cell for a 3D map
//   INPUT:  ****map    --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: *rmax      --> Pointer to the index "r"
//           *amax      --> Pointer to the index "a"
void mapmax(float **map, mesh **meshes, int nm, int *rmax, int *amax);
// Return the cell indices of the maximum value cell for a 6D map
//   INPUT:  ****map    --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: *rmax      --> Pointer to the index "r"
//           *amax      --> Pointer to the index "a"
//           *bmax      --> Pointer to the index "b"
//           *cmax      --> Pointer to the index "c"
void mapmax(float ****map, mesh **meshes, int nm, int *rmax, int *amax, int *bmax, int *cmax);

// Return the sum of all 3D map values
//   INPUT:  ****map    --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: (float)    --> Sum of all values
float mapsum(float **map, mesh **meshes, int nm);

// Compute the average of one 6D Integer map
//   INPUT:  ****map --> Input integer map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
double avgMap(int ****map, mesh **meshes, int nm);
// Compute the sigma of one 6D Integer map
//   INPUT:  ****map --> Input integer map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//           avg        --> Average value must be supplied
double sigMap(int ****map, mesh **meshes, int nm, double avg);
// Allocate a 2D map of (float **)
void initMap2D(float *****p_map, int side);
// Allocate a 2D map of (int **)
void initMap2D(int *****p_map, int side);
// 8D Integer/Float Map initialization: 20x20 (2D) + r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
void initMap6D(int *******p_map, int side);
void initMap6D(float *******p_map, int side);
// 10D Integer/Float Map initialization: xy-frame-type + 20x20 (2D) + r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
void initMap8D(int *********p_map, int side);
void initMap8D(float *********p_map, int side);

// 5D Integer/Float Map initialization: 20x20 (2D) + r(1D) + thetaA,psiA(2D)
void initMap3D(int *****p_map, int side);
void initMap3D(float *****p_map, int side);
// 7D Integer/Float Map initialization: xy-frame-type + 20x20 (2D) + r(1D) + thetaA,psiA(2D)
void initMap3D(int *******p_map, int side);
void initMap3D(float *******p_map, int side);
// 6D Map destructor: r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
//   INPUT:  ****map    --> Map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void freeMap(int ****map, mesh **meshes, int nm);
// 4D integer Map destructor: r(1D) + alpha(1D) + beta(1D) + chi(1D)
//   INPUT:  ****map    --> Map
//           nr         --> Number of radial bins
//           nab        --> Number of alpha or beta bins
//           nc         --> Number of gamma bins
void freeMap(int ****map, int nr, int nab, int nc);
// 6D float Map destructor: r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
//   INPUT:  ****map    --> Map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void freeMap(float ****map, mesh **meshes, int nm);
// 4D float Map destructor: r(1D) + alpha(1D) + beta(1D) + gamma(1D)
//   INPUT:  ****map    --> Map
//           nr         --> Number of radial bins
//           nab        --> Number of alpha or beta bins
//           nc         --> Number of gamma bins
void freeMap(float ****map, int nr, int nab, int nc);
// 3D integer/float Map destructor: r(1D) + thetaA,psiA(2D)
//   INPUT:  **map    --> Map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void freeMap(int **map, mesh **meshes, int nm);
void freeMap(float **map, mesh **meshes, int nm);



#endif /* KORP_MEM_H_ */
