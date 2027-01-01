/*
 * korp_mem.cpp
 *
 *  Created on: Sep 7, 2017
 *      Author: mon
 */

#include "korp_mem.h"

// 4D Integer Map initialization: r(1D) + alpha(1D) + beta(1D) + gamma(1D)
//   INPUT:  *****p_map --> Map (if NULL, then it allocates memory)
//           nr         --> Number of radial bins
//           nab        --> Number of bins for alpha or beta angles (both are equal)
//           nc         --> Number of bins for gamma angles
//   OUTPUT: Map size in number of bytes (int)
int initMap(int *****p_map, int nr, int nab, int nc)
{
	int smap = 0; // Size of Map
	int ****map; // 4D Map

	if(*p_map == NULL) // Allocation and Initialization
	{
		*p_map = map = (int ****) malloc( sizeof(int ***) * nr); // Allocate radial bins

		smap += sizeof(int ***) * nr;
		for(int r=0; r<nr; r++) // Screen radial bins
		{
			map[r] = (int ***) malloc( sizeof(int **) * nab ); // Allocate alpha bins
			smap += sizeof(int **) * nab;

			for(int a=0; a<nab; a++)
			{
				map[r][a] = (int **) malloc( sizeof(int *) * nab ); // Allocate beta bins
				smap += sizeof(int *) * nab;
				for(int b=0; b<nab; b++)
				{
					map[r][a][b] = (int *) malloc( sizeof(int) * nc ); // Allocate gamma bins
					smap += sizeof(int) * nc;
					for(int c=0; c<nc; c++)
						map[r][a][b][c] = 0; // Initialization
				}
			}
		}
	}
	else // Just initialization...
	{
		map = *p_map; // if already allocated

		for(int r=0; r<nr; r++) // Screen meshes (shells)
			for(int a=0; a<nab; a++)
				for(int b=0; b<nab; b++)
					for(int c=0; c<nc; c++)
						map[r][a][b][c] = 0; // Initialization
	}

	return smap; // Return the number of bytes allocated (Map size).
}

// 4D Float Map initialization: r(1D) + alpha(1D) + beta(1D) + gamma(1D)
//   INPUT:  *****p_map --> Map (if NULL, then it allocates memory)
//           nr         --> Number of radial bins
//           nab        --> Number of bins for alpha or beta angles (both are equal)
//           nc         --> Number of bins for gamma angles
//   OUTPUT: Map size in number of bytes (int)
int initMap(float *****p_map, int nr, int nab, int nc)
{
	int smap = 0; // Size of Map
	float ****map; // 4D Map

	if(*p_map == NULL) // Allocation and Initialization
	{
		*p_map = map = (float ****) malloc( sizeof(float ***) * nr); // Allocate radial bins

		smap += sizeof(float ***) * nr;
		for(int r=0; r<nr; r++) // Screen radial bins
		{
			map[r] = (float ***) malloc( sizeof(float **) * nab ); // Allocate alpha bins
			smap += sizeof(float **) * nab;

			for(int a=0; a<nab; a++)
			{
				map[r][a] = (float **) malloc( sizeof(float *) * nab ); // Allocate beta bins
				smap += sizeof(float *) * nab;
				for(int b=0; b<nab; b++)
				{
					map[r][a][b] = (float *) malloc( sizeof(float) * nc ); // Allocate gamma bins
					smap += sizeof(float) * nc;
					for(int c=0; c<nc; c++)
						map[r][a][b][c] = 0.0; // Initialization
				}
			}
		}
	}
	else // Just initialization...
	{
		map = *p_map; // if already allocated

		for(int r=0; r<nr; r++) // Screen meshes (shells)
			for(int a=0; a<nab; a++)
				for(int b=0; b<nab; b++)
					for(int c=0; c<nc; c++)
						map[r][a][b][c] = 0.0; // Initialization
	}

	return smap; // Return the number of bytes allocated (Map size).
}


// 6D Integer Map initialization: r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
//   INPUT:  *****p_map --> Map (if NULL, then it allocates memory)
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: Map size in number of bytes (int)
int initMap(int *****p_map, mesh **meshes, int nm)
{
	int smap = 0; // Size of Map
	int nc; // Number of Chi bins
	int ****map; // 6D Map

	if(*p_map == NULL) // Allocation and Initialization
	{
		*p_map = map = (int ****) malloc( sizeof(int ***) * nm); // Allocate shells (meshes or shells for the given radius)

		smap += sizeof(int ***) * nm;
		for(int r=0; r<nm; r++) // Screen meshes (shells)
		{
			nc = (int) roundf( 2*M_PI / meshes[r]->dchi );

			map[r] = (int ***) malloc( sizeof(int **) * meshes[r]->ncells ); // Allocate dimensions (ThetaA,PsiA) for A residue
			smap += sizeof(int **) * meshes[r]->ncells;

			for(int a=0; a<meshes[r]->ncells; a++)
			{
				map[r][a] = (int **) malloc( sizeof(int *) * meshes[r]->ncells ); // Allocate dimensions (ThetaB,PsiB) for B residue
				smap += sizeof(int *) * meshes[r]->ncells;
				for(int b=0; b<meshes[r]->ncells; b++)
				{
					map[r][a][b] = (int *) malloc( sizeof(int) * nc ); // Allocate cells for Chis
					smap += sizeof(int) * nc;
					for(int c=0; c<nc; c++)
						map[r][a][b][c] = 0; // Initialization
				}
			}
		}
	}
	else // Just initialization...
	{
		map = *p_map; // if already allocated

		for(int r=0; r<nm; r++) // Screen meshes (shells)
		{
			nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
			for(int a=0; a<meshes[r]->ncells; a++)
				for(int b=0; b<meshes[r]->ncells; b++)
					for(int c=0; c<nc; c++)
						map[r][a][b][c] = 0; // Initialization
		}
	}

	return smap; // Return the number of bytes allocated (Map size).
}

// 6D Float Map initialization: r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
//   INPUT:  *****p_map --> Map (if NULL, then it allocates memory)
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: Map size in number of bytes (int)
int initMap(float *****p_map, mesh **meshes, int nm)
{
	int smap = 0; // Size of Map
	int nc; // Number of Chi bins
	float ****map; // 6D Map

	if(*p_map == NULL) // if not allocated, then allocation and initialization
	{
		*p_map = map = (float ****) malloc( sizeof(float ***) * nm); // Allocate shells (meshes or shells for the given radius)

		smap += sizeof(float ***) * nm;
		for(int r=0; r<nm; r++) // Screen meshes (shells)
		{
			nc = (int) roundf( 2*M_PI / meshes[r]->dchi );

			map[r] = (float ***) malloc( sizeof(float **) * meshes[r]->ncells ); // Allocate dimensions (ThetaA,PsiA) for A residue
			smap += sizeof(float **) * meshes[r]->ncells;

			for(int a=0; a<meshes[r]->ncells; a++)
			{
				map[r][a] = (float **) malloc( sizeof(float *) * meshes[r]->ncells ); // Allocate dimensions (ThetaB,PsiB) for B residue
				smap += sizeof(float *) * meshes[r]->ncells;
				for(int b=0; b<meshes[r]->ncells; b++)
				{
					map[r][a][b] = (float *) malloc( sizeof(float) * nc ); // Allocate cells for Chis
					smap += sizeof(float) * nc;
					for(int c=0; c<nc; c++)
						map[r][a][b][c] = 0.0; // Initialization
				}
			}
		}
	}
	else // Just initialization...
	{
		map = *p_map; // if already allocated

		for(int r=0; r<nm; r++) // Screen meshes (shells)
		{
			nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
			for(int a=0; a<meshes[r]->ncells; a++)
				for(int b=0; b<meshes[r]->ncells; b++)
					for(int c=0; c<nc; c++)
						map[r][a][b][c] = 0.0; // Initialization
		}
	}

	return smap; // Return the number of bytes allocated (Map size).
}

// 3D Integer/Float Map initialization: r(1D) + thetaA,psiA(2D)
//   INPUT:  ***p_map --> Map (if NULL, then it allocates memory)
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: Map size in number of bytes (int)
int initMap(int ***p_map, mesh **meshes, int nm)
{
	int smap = 0; // Size of Map
	int **map; // 3D Map

	if(*p_map == NULL) // Allocation and Initialization
	{
		*p_map = map = (int **) malloc( sizeof(int *) * nm); // Allocate shells (meshes or shells for the given radius)

		smap += sizeof(int *) * nm;
		for(int r=0; r<nm; r++) // Screen meshes (shells)
		{
			map[r] = (int *) malloc( sizeof(int) * meshes[r]->ncells ); // Allocate dimensions (ThetaA,PsiA) for A residue
			smap += sizeof(int) * meshes[r]->ncells;

			for(int a=0; a<meshes[r]->ncells; a++)
				map[r][a] = 0; // Initialization
		}
	}
	else // Just initialization...
	{
		map = *p_map; // if already allocated

		for(int r=0; r<nm; r++) // Screen meshes (shells)
			for(int a=0; a<meshes[r]->ncells; a++)
				map[r][a] = 0; // Initialization
	}

	return smap; // Return the number of bytes allocated (Map size).
}

int initMap(float ***p_map, mesh **meshes, int nm)
{
	int smap = 0; // Size of Map
	float **map; // 3D Map

	if(*p_map == NULL) // Allocation and Initialization
	{
		*p_map = map = (float **) malloc( sizeof(float *) * nm); // Allocate shells (meshes or shells for the given radius)

		smap += sizeof(float *) * nm;
		for(int r=0; r<nm; r++) // Screen meshes (shells)
		{
			map[r] = (float *) malloc( sizeof(float) * meshes[r]->ncells ); // Allocate dimensions (ThetaA,PsiA) for A residue
			smap += sizeof(float) * meshes[r]->ncells;

			for(int a=0; a<meshes[r]->ncells; a++)
				map[r][a] = 0; // Initialization
		}
	}
	else // Just initialization...
	{
		map = *p_map; // if already allocated

		for(int r=0; r<nm; r++) // Screen meshes (shells)
		{
			for(int a=0; a<meshes[r]->ncells; a++)
				map[r][a] = 0; // Initialization
		}
	}

	return smap; // Return the number of bytes allocated (Map size).
}


// Convert 6D Integer map into an already initialized Float map
//   INPUT:  ****mapi --> Input integer map
//           ****mapf --> Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void convertMap(int ****mapi, float ****mapf, mesh **meshes, int nm)
{
	int nc; // Number of Chi bins

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
			for(int b=0; b<meshes[r]->ncells; b++)
				for(int c=0; c<nc; c++)
				{
					mapf[r][a][b][c] = (float) mapi[r][a][b][c]; // Copy integer into float
				}
	}
}


// Convert 4D Integer map into an already initialized Float map
//   INPUT:  ****mapi --> Input integer map
//           ****mapf --> Output float map
//           nr         --> Number of radial bins
//           nab        --> Number of alpha or beta bins
//           nc         --> Number of gamma bins
void convertMap(int ****mapi, float ****mapf, int nr, int nab, int nc)
{
	for(int r=0; r<nr; r++) // Screen meshes (shells)
		for(int a=0; a<nab; a++)
			for(int b=0; b<nab; b++)
				for(int c=0; c<nc; c++)
				{
					mapf[r][a][b][c] = (float) mapi[r][a][b][c]; // Copy integer into float
				}
}


// Convert 3D Integer map into an already initialized Float map
//   INPUT:  **mapi --> Input integer map
//           **mapf --> Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void convertMap3D(int **mapi, float **mapf, mesh **meshes, int nm)
{
	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		for(int a=0; a<meshes[r]->ncells; a++)
			mapf[r][a] = (float) mapi[r][a]; // Copy integer into float
	}
}


// Accumulates the 6D Integer maps "mapi" into "mapa"
//   INPUT:  ****mapa --> Accumulated integer map (must be already initialized)
//           ****mapi --> integer map to be summed in "mapa"
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void accumulateMap(int ****mapa, int ****mapi, mesh **meshes, int nm)
{
	int nc; // Number of Chi bins

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
			for(int b=0; b<meshes[r]->ncells; b++)
				for(int c=0; c<nc; c++)
				{
					mapa[r][a][b][c] += mapi[r][a][b][c]; // Accumulate
				}
	}
}



// Accumulates the 4D Integer maps "mapi" into "mapa"
//   INPUT:  ****mapa --> Accumulated integer map (must be already initialized)
//           ****mapi --> integer map to be summed in "mapa"
//           nr         --> Number of radial bins
//           nab        --> Number of alpha or beta bins
//           nc         --> Number of gamma bins
void accumulateMap(int ****mapa, int ****mapi, int nr, int nab, int nc)
{
	for(int r=0; r<nr; r++) // Screen meshes (shells)
		for(int a=0; a<nab; a++)
			for(int b=0; b<nab; b++)
				for(int c=0; c<nc; c++)
				{
					mapa[r][a][b][c] += mapi[r][a][b][c]; // Accumulate
				}
}


// Accumulates the 6D Integer maps "mapi" into "mapa"
//   INPUT:  **mapa --> Accumulated integer map (must be already initialized)
//           **mapi --> integer map to be summed in "mapa"
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void accumulateMap3D(int **mapa, int **mapi, mesh **meshes, int nm)
{
	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		for(int a=0; a<meshes[r]->ncells; a++)
			mapa[r][a] += mapi[r][a]; // Accumulate
	}
}



// Compute the Pearson's correlation (rho) between two 6D Integer maps
//   INPUT:  ****map1 --> Input integer map 1
//           ****map2 --> Input integer map 2
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
template <class T1>
static inline __attribute__((always_inline))
double corrMaps_impl(T1 ****map1, T1 ****map2, mesh **meshes, int nm)
{
	// Pearson's correlation (rho) in terms of uncentered moments:
	//                            E[XY] - E[X]E[Y]
	//   rho(X,Y) = -------------------------------------------------
	//              sqrt( E[X^2] - E[X]^2 ) * sqrt( E[Y^2] - E[Y]^2 )
	//
	//   Where E[X] is the expectation (the average) of X
	//   See: https://en.wikipedia.org/wiki/Pearson_correlation_coefficient
	//
	int nc; // Number of Chi bins
	int nvar = 0; // Total number of variables
	double dot = 0.0; // Dot product
	double avg1 = 0.0; // Average for map 1
	double avg2 = 0.0; // Average for map 2
	double sqr1 = 0.0; // Square for map 1
	double sqr2 = 0.0; // Square for map 2

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
			for(int b=0; b<meshes[r]->ncells; b++)
				for(int c=0; c<nc; c++)
				{
					avg1 += (double) map1[r][a][b][c]; // Computing average for map 1
					avg2 += (double) map2[r][a][b][c]; // Computing average for map 2
					sqr1 += pow( (double)map1[r][a][b][c], 2 ); // Computing square for map 1
					sqr2 += pow( (double)map2[r][a][b][c], 2 ); // Computing square for map 2
					dot += (double) map1[r][a][b][c] * (double) map2[r][a][b][c]; // Computing the dot product
					nvar++; // counting variables
				}
	}
	avg1 /= nvar;
	avg2 /= nvar;
	sqr1 /= nvar;
	sqr2 /= nvar;
	dot /= nvar;

	// Pearson's correlation
    return( (dot - avg1*avg2) / ( sqrt(sqr1 - avg1*avg1) * sqrt(sqr2 - avg2*avg2) ) );
}

double corrMaps(int ****map1, int ****map2, mesh **meshes, int nm)
{
	return corrMaps_impl<int>(map1, map2, meshes, nm);
}


// Compute the Pearson's correlation (rho) between two 6D Float maps
//   INPUT:  ****map1 --> Input float map 1
//           ****map2 --> Input float map 2
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
double corrMaps(float ****map1, float ****map2, mesh **meshes, int nm)
{
	return corrMaps_impl<float>(map1, map2, meshes, nm);
}

// Compute the Pearson's correlation (rho) between two 3D Float maps
//   INPUT:  **map1 --> Input float map 1 (3D)
//           **map2 --> Input float map 2 (3D)
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
double corrMaps(float **map1, float **map2, mesh **meshes, int nm)
{
	// Pearson's correlation (rho) in terms of uncentered moments:
	//                            E[XY] - E[X]E[Y]
	//   rho(X,Y) = -------------------------------------------------
	//              sqrt( E[X^2] - E[X]^2 ) * sqrt( E[Y^2] - E[Y]^2 )
	//
	//   Where E[X] is the expectation (the average) of X
	//   See: https://en.wikipedia.org/wiki/Pearson_correlation_coefficient
	//
	int nc; // Number of Chi bins
	int nvar = 0; // Total number of variables
	double dot = 0.0; // Dot product
	double avg1 = 0.0; // Average for map 1
	double avg2 = 0.0; // Average for map 2
	double sqr1 = 0.0; // Square for map 1
	double sqr2 = 0.0; // Square for map 2

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
		{
			avg1 += (double) map1[r][a]; // Computing average for map 1
			avg2 += (double) map2[r][a]; // Computing average for map 2
			sqr1 += pow( (double)map1[r][a], 2 ); // Computing square for map 1
			sqr2 += pow( (double)map2[r][a], 2 ); // Computing square for map 2
			dot += (double) map1[r][a] * (double) map2[r][a]; // Computing the dot product
			nvar++; // counting variables
		}
	}
	avg1 /= nvar;
	avg2 /= nvar;
	sqr1 /= nvar;
	sqr2 /= nvar;
	dot /= nvar;

	// Pearson's correlation
    return( (dot - avg1*avg2) / ( sqrt(sqr1 - avg1*avg1) * sqrt(sqr2 - avg2*avg2) ) );
}

// Compute Order_AVE 3D map from a Pobs and Pref maps [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 6D map for X-Y type interaction [float]
//        tmap   --> Input 6D reference map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
void subtractMap(float **imap, float **tmap, mesh **mesh, int nr)
{
	// Compute Pobs/Pref:  See eq.7 and 8 in Order_AVE paper.
	//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7]
	//    Pref = N(All,Voxel) / Nall      [eq.8]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref)

	for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
		for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
			imap[r][a] = -(imap[r][a] - tmap[r][a]) ; // compute -Ln(Pobs/Pref) ,i.e. the Energy between X and Y residues
}

// Compute Order_AVE 6D map from a Pobs and Pref maps [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 6D map for X-Y type interaction [float]
//        tmap   --> Input 6D reference map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
void subtractMap(float ****imap, float ****tmap, mesh **mesh, int nr)
{
	// Compute Pobs/Pref:  See eq.7 and 8 in Order_AVE paper.
	//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7]
	//    Pref = N(All,Voxel) / Nall      [eq.8]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref)

	int nc;
	for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
	{
		nc = (int) roundf( 2*M_PI / mesh[r]->dchi );
		for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
			for(int b=0; b<mesh[r]->ncells; b++)  // screen orientation bins for B residue
				for(int c=0; c<nc; c++) // screen chi bins
					imap[r][a][b][c] = -(imap[r][a][b][c] - tmap[r][a][b][c]) ; // compute -Ln(Pobs/Pref) ,i.e. the Energy between X and Y residues
	}
}

// Compute Order_AVE 4D map from a Pobs and Pref maps [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 4D map for X-Y type interaction [float]
//        tmap   --> Input 4D reference map for All-type interaction [float]
//        nr     --> Number of radial bins
//        nab    --> Number of alpha or beta bins
//        nc     --> Number of gamma bins
void subtractMap(float ****imap, float ****tmap, int nr, int nab, int nc)
{
	// Compute Pobs/Pref:  See eq.7 and 8 in Order_AVE paper.
	//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7]
	//    Pref = N(All,Voxel) / Nall      [eq.8]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref)

	for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
		for(int a=0; a<nab; a++)  // screen orientation bins for A residue
			for(int b=0; b<nab; b++)  // screen orientation bins for B residue
				for(int c=0; c<nc; c++) // screen chi bins
					imap[r][a][b][c] = -(imap[r][a][b][c] - tmap[r][a][b][c]) ; // compute -Ln(Pobs/Pref) ,i.e. the Energy between X and Y residues
}



// Compute the Log(Probability) from a float observations 3D map
//   INPUT:  **map --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void obs2logP(float **map, mesh **meshes, int nm)
{
	for(int r=0; r<nm; r++) // Screen meshes (shells)
		for(int a=0; a<meshes[r]->ncells; a++)
		{
			if(map[r][a] > 0.0)
				map[r][a] = logf( map[r][a] ); // Computing the Log(Obs)
			else
				map[r][a] = 1e-20; // Set some very low value for Zero
		}
}

// Compute the Log(Probability) from a float observations 6D map
//   INPUT:  ****map --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void obs2logP(float ****map, mesh **meshes, int nm)
{
	int nc; // Number of Chi bins

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
			for(int b=0; b<meshes[r]->ncells; b++)
				for(int c=0; c<nc; c++)
				{
					if(map[r][a][b][c] > 0.0)
						map[r][a][b][c] = logf( map[r][a][b][c] ); // Computing the Log(Obs)
					else
						map[r][a][b][c] = 1e-20; // Set some very low value for Zero
				}
	}
}

// Return the cell indices of the maximum value cell for a 3D map
//   INPUT:  ****map    --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: *rmax      --> Pointer to the index "r"
//           *amax      --> Pointer to the index "a"
void mapmax(float **map, mesh **meshes, int nm, int *rmax, int *amax)
{
	float value = -1e30; // Some very small value
	*rmax = 0;
	*amax = 0;

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		for(int a=0; a<meshes[r]->ncells; a++)
			if(map[r][a] > value)
			{
				value = map[r][a];
				*rmax = r;
				*amax = a;
			}
	}
}

// Return the cell indices of the maximum value cell for a 6D map
//   INPUT:  ****map    --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: *rmax      --> Pointer to the index "r"
//           *amax      --> Pointer to the index "a"
//           *bmax      --> Pointer to the index "b"
//           *cmax      --> Pointer to the index "c"
void mapmax(float ****map, mesh **meshes, int nm, int *rmax, int *amax, int *bmax, int *cmax)
{
	int nc;
	float value = -1e30; // Some very small value
	*rmax = 0;
	*amax = 0;
	*bmax = 0;
	*cmax = 0;

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
			for(int b=0; b<meshes[r]->ncells; b++)
				for(int c=0; c<nc; c++)
				{
					if(map[r][a][b][c] > value)
					{
						value = map[r][a][b][c];
						*rmax = r;
						*amax = a;
						*bmax = b;
						*cmax = c;
					}
				}
	}
}

// Return the sum of all 3D map values
//   INPUT:  ****map    --> Input/Output float map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//   OUTPUT: (float)    --> Sum of all values
float mapsum(float **map, mesh **meshes, int nm)
{
	float value = 0.0; // Some very small value

	for(int r=0; r<nm; r++) // Screen meshes (shells)
		for(int a=0; a<meshes[r]->ncells; a++)
			value += map[r][a];

	return value;
}


// Compute the average of one 6D Integer map
//   INPUT:  ****map --> Input integer map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
double avgMap(int ****map, mesh **meshes, int nm)
{
	int nc; // Number of Chi bins
	int nvar = 0; // Total number of variables
	double avg = 0.0; // Average for map

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
			for(int b=0; b<meshes[r]->ncells; b++)
				for(int c=0; c<nc; c++)
				{
					avg += (double) map[r][a][b][c]; // Computing average for map
					nvar++; // counting variables
				}
	}
	avg /= nvar;

	// Average
    return( avg );
}

// Compute the sigma of one 6D Integer map
//   INPUT:  ****map --> Input integer map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
//           avg        --> Average value must be supplied
double sigMap(int ****map, mesh **meshes, int nm, double avg)
{
	int nc; // Number of Chi bins
	int nvar = 0; // Total number of variables
	double sig = 0.0; // Average for map

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
			for(int b=0; b<meshes[r]->ncells; b++)
				for(int c=0; c<nc; c++)
				{
					sig += pow( (double) map[r][a][b][c] - avg, 2); // Computing average for map
					nvar++; // counting variables
				}
	}
	sig /= nvar;
	sig = sqrt(sig);

	// sigma
    return( sig );
}


// Allocate a 2D map of (float **)
template <class T1>
static inline __attribute__((always_inline))
void initMap2D_impl(T1 *****p_map,int side)
{
	T1 ****map;
	if( !(map = (T1 ****) malloc( sizeof(T1 ***) * side) ) )
	{
		fprintf(stderr,"%s> Error, memory allocation failed! Forcing exit!\n", "initMap2D");
		exit(1);
	}
	for(int i=0; i<side; i++)
	{
		if( !(map [i] = (T1 ***) malloc( sizeof(T1 **) * side) ) )
		{
			fprintf(stderr,"%s> Error, memory allocation failed! Forcing exit!\n", "initMap2D");
			exit(1);
		}
		for(int j=0; j<side; j++)
			map[i][j] = NULL; // Initialization may be required later to trigger memory allocation
	}
	*p_map = map; // output
}

void initMap2D(float *****p_map,int side)
{
	initMap2D_impl<float>(p_map, side);
}

// Allocate a 2D map of (int **)
void initMap2D(int *****p_map, int side)
{
	initMap2D_impl<int>(p_map, side);
}

// 8D Integer Map initialization: 20x20 (2D) + r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
template <class T1>
static inline __attribute__((always_inline))
void initMap6D_impl(T1 *******p_map, int side)
{
	T1 ******aamaps; // 6D Maps for the 210 non-redundant interactions (each aamaps[i][j] will contain a complete map)
	aamaps = (T1 ******) malloc( sizeof(T1 *****) * side );
	for(int i=0; i<side; i++)
	{
		aamaps[i] = (T1 *****) malloc( sizeof(T1 ****) * side );
		for(int j=0; j<side; j++)
			aamaps[i][j] = NULL; // NULL required for automatic memory allocation later...
	}
	*p_map = aamaps; // output
}

void initMap6D(int *******p_map, int side)
{
	initMap6D_impl<int>(p_map, side);
}

// 10D Integer Map initialization: xy-frame-type + 20x20 (2D) + r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
template <class T1>
static inline __attribute__((always_inline))
void initMap8D_impl(T1 *********p_map, int side)
{
	T1 ********aamaps; // 6D Maps for the 210 non-redundant interactions (each aamaps[i][j] will contain a complete map)
	aamaps = (T1 ********) malloc( sizeof(T1 *******) * side );
	for(int i=0; i<side; i++)
	{
		aamaps[i] = (T1 *******) malloc( sizeof(T1 ******) * side );
		for(int j=0; j<side; j++)
			aamaps[i][j] = NULL; // NULL required for automatic memory allocation later...
	}
	*p_map = aamaps; // output
}

void initMap8D(int *********p_map, int side)
{
	initMap8D_impl<int>(p_map, side);
}

// 8D Float Map initialization: 20x20 (2D) + r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
void initMap6D(float  *******p_map, int side)
{
	initMap6D_impl<float>(p_map, side);
}

// 10D Float Map initialization: xy-frame-type + 20x20 (2D) + r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
void initMap8D(float  *********p_map, int side)
{
	initMap8D_impl<float>(p_map, side);
}

// 6D Integer/Float Map initialization: 20x20 (2D) + r(1D) + thetaA,psiA(2D)
template <class T1>
static inline __attribute__((always_inline))
void initMap3D_impl(T1 *****p_map, int side)
{
	T1 ****aamaps; // 3D Maps for the 210 non-redundant interactions (each aamaps[i][j] will contain a complete map)
	aamaps = (T1 ****) malloc( sizeof(T1 ***) * side );
	for(int i=0; i<side; i++)
	{
		aamaps[i] = (T1 ***) malloc( sizeof(T1 **) * side );
		for(int j=0; j<side; j++)
			aamaps[i][j] = NULL; // NULL required for automatic memory allocation later...
	}
	*p_map = aamaps; // output
}

void initMap3D(int *****p_map, int side)
{
	initMap3D_impl<int>(p_map, side);
}
void initMap3D(float  *****p_map, int side)
{
	initMap3D_impl<float>(p_map, side);
}

// 7D Integer/Float Map initialization: xy-frame-type + 20x20 (2D) + r(1D) + thetaA,psiA(2D)
template <class T1>
static inline __attribute__((always_inline))
void initMap3D_impl(T1 *******p_map, int side)
{
	T1 ******aamaps; // 3D Maps for the 210 non-redundant interactions (each aamaps[i][j] will contain a complete map)
	aamaps = (T1 ******) malloc( sizeof(T1 *****) * side );
	for(int i=0; i<side; i++)
	{
		aamaps[i] = (T1 *****) malloc( sizeof(T1 ****) * side );
		for(int j=0; j<side; j++)
			aamaps[i][j] = NULL; // NULL required for automatic memory allocation later...
	}
	*p_map = aamaps; // output
}

void initMap3D(int *******p_map, int side)
{
	initMap3D_impl<int>(p_map, side);
}
void initMap3D(float  *******p_map, int side)
{
	initMap3D_impl<float>(p_map, side);
}

// 6D integer Map destructor: r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
//   INPUT:  ****map    --> Map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
template <class T1>
static inline __attribute__((always_inline))
void freeMap_impl(T1 ****map, mesh **meshes, int nm)
{
	int nc;
	for(long int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(long int a=0; a<meshes[r]->ncells; a++)
		{
			for(long int b=0; b<meshes[r]->ncells; b++)
				free( map[r][a][b] );
			free( map[r][a] );
		}
		free( map[r] ); // free shell
	}
}

void freeMap(int ****map, mesh **meshes, int nm)
{
	freeMap_impl<int>(map, meshes, nm);
}

// 4D integer Map destructor: r(1D) + alpha(1D) + beta(1D) + gamma(1D)
//   INPUT:  ****map    --> Map
//           nr         --> Number of radial bins
//           nab        --> Number of alpha or beta bins
//           nc         --> Number of gamma bins
template <class T1>
static inline __attribute__((always_inline))
void freeMap_impl(T1 ****map, int nr, int nab, int nc)
{
	for(int r=0; r<nr; r++) // Screen meshes (shells)
	{
		for(int a=0; a<nab; a++)
		{
			for(int b=0; b<nab; b++)
				free( map[r][a][b] );
			free( map[r][a] );
		}
		free( map[r] ); // free shell
	}
}

void freeMap(int ****map, int nr, int nab, int nc)
{
	freeMap_impl<int>(map, nr, nab, nc);
}


// 6D float Map destructor: r(1D) + thetaA,psiA(2D) + thetaA,psiA(2D) + chi(1D)
//   INPUT:  ****map    --> Map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void freeMap(float ****map, mesh **meshes, int nm)
{
	freeMap_impl<float>(map, meshes, nm);
}

// 4D float Map destructor: r(1D) + alpha(1D) + beta(1D) + gamma(1D)
//   INPUT:  ****map    --> Map
//           nr         --> Number of radial bins
//           nab        --> Number of alpha or beta bins
//           nc         --> Number of gamma bins
void freeMap(float ****map, int nr, int nab, int nc)
{
	freeMap_impl<float>(map, nr, nab, nc);
}


// 3D integer/float Map destructor: r(1D) + thetaA,psiA(2D)
//   INPUT:  **map    --> Map
//           **meshes   --> Meshes array (size "nm")
//           nm         --> Number of meshes (shells)
void freeMap(int **map, mesh **meshes, int nm)
{
	for(long int r=0; r<nm; r++) // Screen meshes (shells)
		free( map[r] ); // free shell
}
void freeMap(float **map, mesh **meshes, int nm)
{
	for(long int r=0; r<nm; r++) // Screen meshes (shells)
		free( map[r] ); // free shell
}





