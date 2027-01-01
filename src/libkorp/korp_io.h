/*
 * korp_io.h
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */

#ifndef KORP_IO_H_
#define KORP_IO_H_

#include <armadillo> // Armadillo linear algebra library (for GMM) http://arma.sourceforge.net/docs.html (documentation)
using namespace arma; // Namespace for Armadillo linear algebra library

#include <stdio.h> // needed by some compilers
#include <stdlib.h>
#include <math.h>
#include "korp.h"
#include "korp_core.h"


#include "libtools/include/indicator.h" // progress bar

// Prints into "f" file-handle all contact information in given contact "c"
//  header -> Set true to output header as well
void print_contact(FILE *f, contact *c, bool header=false);
// Prints into "f" file-handle all contact information in the "ncont" contacts
//  header -> Set true to output header as well
void print_contacts(FILE *f, contact *contacts, long ncont, bool header=false);

// Prints a "n" dimensional vector "v" with precision "p"
void print_vector(char *v, int n, int p=1);
void print_vector(int *v, int n, int p=1);
void print_vector(float *v, int n, int p=5, int p2=1);


//# KORP's potential map format (for *_map.bin files):
//#
//# First, some required numeric data:
//#  1 int    --> Dimensions number
//#  1 float  --> Distance cutoff
//#  1 char   --> Frame model used to obtain contact
//#  1 int    --> Lower cutoff (nb < |i-j|)
//#  1 int    --> Upper cutoff (|i-j| < nb2)
//#  1 float  --> Bonding maps factor
//#  1 int    --> Number of GMM gaussians (<=0 for Binned maps)
//#  1 char   --> Full (1) or Diagonal (0) gaussians
//#  1 char   --> Use ji (1) or Not-use ji (0) interactions (only for 3D)
//#  1 char   --> Each bonding, to individually separate bonding contacts (i+1, i+2, etc...)
//#  1 char   --> Some extra unused char... for future use
//#  1 int    --> Some extra unused integer... for future use
//#  1 int    --> Some extra unused integer... for future use
//# For OrderAVE 4D:
//#  1 int    --> Number of radial bins expected in file (r)
//#  r+1 float -> Array of floats with the r+1 Boundaries of radial bins
//#  1 int    --> Number of Alpha or Beta bins expected in file
//#  1 int    --> Number of Gamma bins expected in file
//#
//# Second, screen all the maps by looping for {s,{x,{y,{i,{j}}}}}
//#  Where: s   = slice index (non-bonding=0, bonding=1, i+1, i+2...)
//#         x,y = interaction frame index:  # i/j  ir/jr
//#                                         ------------
//#                                         0  N   C(-1)
//#                                         1  CA  N
//#                                         2  C   CA
//#                                         3  O   C
//#                                         4  CB  CA
//#         i,j = aminoacid index:
//#               0   1   2   3   4   5   6   7   8   9  10  11  12  13  14  15  16  17  18  19
//#             ALA,CYS,ASP,GLU,PHE,GLY,HIS,ILE,LYS,LEU,MET,ASN,PRO,GLN,ARG,SER,THR,VAL,TRP,TYR
//#


// Dump 3D map into binary FILE handle
// INPUT: map    --> Map array
//        meshes --> Meshes array
//        nr     --> Number of shells
// OUTPUT: f_map  --> File handle
void dumpMapICOSA(float **map, mesh **meshes, int nr, FILE *f_map);
// Dump 6D map into binary FILE handle
// INPUT: map    --> Map array
//        meshes --> Meshes array
//        nr     --> Number of shells
// OUTPUT: f_map  --> File handle
void dumpMap(float ****map, mesh **meshes, int nr, FILE *f_map);
// Dump 4D map into binary FILE
// INPUT:  map    --> Map array
//         nr     --> Number of radial bins
//         nab    --> Number of alpha or beta bins
//         nc     --> Number of gamma bins
// OUTPUT: f_map  --> File handle
void dumpMap(float ****map, int nr, int nab, int nc, FILE *f_map);

// Dump a Diagonal GMM into a binary FILE handle
// INPUT:  gmm  --> Map array
// OUTPUT: f    --> File handle
void dumpGMMd(gmm_diag gmm, FILE *f);
// Dump a Full GMM into a binary FILE handle
// INPUT:  gmm  --> Map array
// OUTPUT: f    --> File handle
void dumpGMMf(gmm_full gmm, FILE *f);

// Reads a Diagonal GMM from a binary FILE handle
// INPUT:  gmm  --> Map array
// OUTPUT: f    --> File handle
gmm_diag readGMMd(FILE *f);
// Reads a Full GMM from a binary FILE handle
// INPUT:  gmm  --> Map array
// OUTPUT: f    --> File handle
gmm_full readGMMf(FILE *f);
//// Reads any GMM from a binary FILE handle
//// INPUT:  gmm  --> Map array
//// OUTPUT: f    --> File handle
//template <typename myGMM>


// Get raw Map from binary FILE handle (automatic memory allocation)
// INPUT: f_map --> File handle (already open)
//        meshes --> Meshes array
//        nr    --> Number of shells
// OUTPUT: p_smap --> Size of map [bytes]
//         return --> Map read
float **getMapICOSA(FILE *f_map, mesh **meshes, int nr, int *p_smap);
// Get raw Map from binary FILE handle (automatic memory allocation)
// INPUT: f_map --> File handle (already open)
//        meshes --> Meshes array
//        nr    --> Number of shells
// OUTPUT: p_smap --> Size of map [bytes]
//         return --> Map read
float ****getMap(FILE *f_map, mesh **meshes, int nr, int *p_smap);
// Get Order_AVE 4D raw Map from binary FILE handle (automatic memory allocation)
// INPUT:  f_map  --> File handle (already open)
//         nr     --> Number of radial bins
//         nab    --> Number of Alpha or Beta bins
//         ng     --> Number of Gamma bins
// OUTPUT: p_smap --> Size of map [bytes]
//         return --> Map read
float ****getMap(FILE *f_map, int nr, int nab, int ng, int *p_smap);


// Computes and writes the contacts distribution for a given map. (Equation 12 in ICOSA paper)
void writeTau(char *temp, float **mapna, mesh **meshes, float *br, int nr);
// Write the header of contacts binary file.
void writeContactsHeader(FILE *f_cont, float *xi, float cutoff, char frame_model, int nintfra, long icont);
// Write contacts into binary file.
void writeContacts(char *file, contact *contacts, float *xi, float cutoff, char frame_model, int nintfra, long icont);
// Read contacts Header from file in binary format (automatic memory allocation)
void readContactsHeader(FILE *f_cont, int nintfra, float **p_xi, float *cutoff, char *frame_model, long *icont);
// Read header and contacts from file in binary format. (automatic memory allocation)
void readContacts(char *lib_file, contact **p_contacts, float **p_xi, float *cutoff, char *frame_model, int nintfra, long *icont);
// Read contacts from file in binary format. (automatic memory allocation)
void readContacts(FILE *f_cont, contact **p_contacts, long icont);
// Read one contact from file in binary format (automatic memory allocation). Header must have been already read.
int readContact(FILE *f_cont, contact *mycontact);




// Print map as plain text (into FILE*)
// INPUT: f --> File handle (FILE *)
//        map --> 2D map (r,Theta+Psi)
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr --> Number of radial bins
//        nc --> Number of chi bins
//        norm --> Map normalization (for visualization)
void printMap(FILE *f, int **map, mesh **mesh, int nr, int nc, int norm);
void printMap(FILE *f, float **map, mesh **mesh, int nr, int nc, int norm);
// Print Order_AVE 4D raw Map
// INPUT:  f      --> Output FILE handle
//         map    --> 4D map
//         nr     --> Number of radial bins
//         nab    --> Number of Alpha or Beta bins
//         ng     --> Number of Gamma bins
void printMap(FILE *f, float ****map, int nr, int nab, int ng);

// Dump meshes into binary FILE
// INPUT: meshes --> Meshes array
//        nr     --> Number of shells
//        f_map  --> File handle
void dumpMeshes(mesh **meshes, int nr, FILE *f_map);

// Write header data into map file (common to Binned maps and GMM)
void writeMapHeader(FILE *f_map, int dimensions, float cutoff, char frame_model, int nonbonding, int nonbonding2, float bonding_factor, int ngauss=0, bool fullgauss=false, bool use_ji=false, bool each_bonding=false);

// Write mesh data into map file
void writeMeshes(FILE *f_map, mesh **meshes, int nr, float *br, int *scell, float dchi);

// Write mesh data into map file
//  nr  --> Number of radial bins
//  br  --> Boundaries for radial bins
//  nab --> Number of Alpha or Beta bins
//  ng  --> Number of Gamma bins
void writeMeshOA(FILE *f_map, int nr, float *br, int nab, int ng);

// Read header data into map file (common to Binned maps and GMM)
void readMapHeader(FILE *f_map, int *dimensions, float *cutoff, char *frame_model, int *nonbonding, int *nonbonding2, float *bonding_factor, int *ngauss, bool *fullgauss, bool *use_ji, bool *each_bonding);

// Read meshes and related variables
mesh **readMeshes(FILE *f_map, int *nr, float *br, int **scell );

// Read Order_AVE's radial boundaries and number or radial, alpha, beta, or gamma bins
//  nr  --> Number of radial bins
//  br  --> Boundaries for radial bins
//  nab --> Number of Alpha or Beta bins
//  ng  --> Number of Gamma bins
void readMeshOA(FILE *f_map, int *nr, float *br, int *nab, int *ng);

// Get raw meshes from binary FILE (automatic memory allocation)
// INPUT: f_map --> File handle (already open)
//        nr    --> Number of shells
// OUTPUT: Meshes array read
mesh **getMeshes(FILE *f_map, int nr);

// Plots in GNUplot meshing data.
//   INPUT:  mymesh --> Mesh structure with: ncells (Number of constant areas), ncellsring (Number of cells per ring), icell (index of first cell per ring)
//                                           theta (Theta Latitudes [rad]), dpsi (Psi increment per ring [rad]).
//           r      --> Sphere radius [A]
//           header --> Set true or false to include or not gnuplot command, respectively. (Default=true)
//   OUTPUT: f --> FILE handle for output
void plotMesh(mesh *mymesh, float r, FILE *f, bool header=true);

// Plots in GNUplot meshing data for all spherical meshes in an array of meshes
//   INPUT:  **meshes --> Array of meshes with: ncells (Number of constant areas), ncellsring (Number of cells per ring),
//                                            theta (Theta Latitudes [rad]), dpsi (Psi increment per ring [rad]).
//           nm       --> Number of meshes
//           *r       --> Sphere radius array [A]
//   OUTPUT: file     --> Output filename
void plotMeshes(mesh **meshes, int nm, float *r, char *file);

// Showing all data relevant of a single mesh
//  m --> mesh
//  f --> file handle for ouput (stdout by default)
void showMesh(mesh *m, FILE *f=stdout);
// Showing all data relevant of a single mesh
//  ms --> meshes array
//  nm --> number of meshes
//  f --> file handle for ouput (stdout by default)
void showMeshes(mesh **ms, int nm, FILE *f=stdout);

// Read one Weights Map from file (automatic memory allocation)
//   wmap_file ---> Weights Map file name
//   aa2i      ---> Aminoacid one-letter code to our integer mapping
float **read_wmap(char *wmap_file, char *aa2i);

// Dump Weights Map into "f" file-handle
//    wmap ---> Weights map (input)
//    f    ---> File handle (output)
void dump_wmap(float **wmap, FILE *f);

// Reads the STRIDE program (Secondary Structure) output file. Returns the number of residues read.
// (automatic memory allocation)
//   file --> Stride file name
//   ss   --> Secondary Structure (one-letter code: H:helix, E:sheet, C:coil, G:310helix, T:turn)
//   area --> Solvent accesible surface
//   rel  --> Use relative SAS (by default true, i.e. relative)
int read_stride(char *file, char **p_ss, float **p_area, bool rel = true);

#endif /* KORP_IO_H_ */
