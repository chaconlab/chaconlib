/*
 * korp.h
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */

#ifndef KORP_H_
#define KORP_H_

#include <stdio.h> // needed by some compilers
#include "korp_math.h"

#define prog "korp" // Program name
#define VERSION "1.65" // Version code

#define FILENAME 4352 // Filename size: a path (PATH_MAX, 4096) and some text
#define NAMESIZE 1024 // Filename size for Decoy PDBs: a line of the input list
#define MAXSHELLS 100  // Maximum number of radial shells (for parser input)

#define MIN_COV 1e-10 // Minimum covariance component value (for Armadillo "learn" method)

// GLOBALs (must be extern, see: https://stackoverflow.com/questions/8108634/global-variables-in-header-file)
extern bool debug;
extern int verb; // Verbose level
extern int nintres; // Number of interacting residues (to convert "aas" array into "iaa" array)
extern int nintfra; // Number of interacting frames (some residues would be mapped together)
extern float dist2small; // Too-small inter-CA distance
extern float buried_thr; // A residue with maximum atomic SAS smaller than this value will be considered as Buried (Not superficial)
extern int bonding_thr; // Number of residues limit to consider bonding interactions (greater values will be non-bonding)
extern bool nosas_switch; // Set True to disable SAS calculations (much faster!)
extern bool noang_switch; // Set True to disable all Spherical coordinates calculations (faster!)
extern size_t contblock; // Number of contacts that are re-allocated at a time.
extern char temp[FILENAME];
// extern char **mapping; // Interaction frames mapping


typedef struct
{
   int ncells;      // Number of constant areas (cells)
   int nring;       // Output total number of rings (including polar caps, "nring" size)
   int *ncellsring; // Number of cells per ring (including polar caps, "nring" size)
   int *icell;      // Index of the first cell of each ring from north pole (including polar caps, "nring" size)
   float *theta;    // Ring boundaries array, i.e. Latitudes (Theta) [Radians] (including polar caps, "nring" size)
   float *dpsi;     // Psi increment per ring [Radians] (including polar caps, "nring" size)
   float dchi;      // Chi increment [Radians] (constant for all rings)
} mesh;

typedef struct
{
	int i;       // Residue index
	char t;      // Frame type (depending on mapping)
	float p[3];  // Position
	float vx[3];
	float vy[3];
	float vz[3];
} frame;

typedef struct
{
	char ssA;      // Secondary structure of A
	char ssB;      // Secondary structure of B
	char seqA;     // Sequence of A (using our unique residue identifier, according to ResIni.h)
	char seqB;     // Sequence of B (using our unique residue identifier, according to ResIni.h)
	char froitA;    // FRame Of Interest Type (sequential index of the A interaction frame) for A residue
	char froitB;    // FRame Of Interest Type (sequential index of the B interaction frame) for B Residue
	char sd;       // Sequential Distance between A and B (bonded)
	float d;       // Distance A-B (module of Rab or Rba)
	float thetaA;  // Angle between Rab vector and vA z-axis or Order_AVE's Alpha angle
	float thetaB;  // Angle between Rba vector and vB z-axis or Order_AVE's Beta angle
	float psiA;    // Angle between the projection of Rab vector into the xy-plane and vA x-axis
	float psiB;    // Angle between the projection of Rba vector into the xy-plane and vB x-axis
	float chi;     // Dihedral angle between vA z-axis and vB z-axis or Order_AVE's Gamma angle
	bool intra;    // true --> Intra-chain contact, false --> Inter-chain contact (A belongs to the requested chain but B not)
	char sasA;     // Solvent Accessible Surface of A
	char sasB;     // Solvent Accessible Surface of B
} contact;


#endif /* KORP_H_ */
