/*
 * korp_core.h
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */

#ifndef KORP_CORE_H_
#define KORP_CORE_H_

#include "korp.h"
#include "korp_io.h"

#include "libpdb/include/Macromolecule.h"
#include "libpdb/include/pdbIter.h"
#include "libsas/include/sas.h"


// Initializing frames mapping
void initFrames(char frame_model, char ***p_mapping);

// Make frame from residue index and N, CA, and C reference coordinates.
//  f      --> Pointer to the frame (already allocated)
//  i      --> Residue index (>0 indicates Intra-chain, and <0 Other-chain)
//  t      --> Frame type (according to mapping)
//  n,ca,c --> Reference coordinates of the framework (ca for distances and n,ca,c for frame reference system)
void makeFrame(frame *f, int i, char t, float *n, float *ca, float *c);

// Computes the 5 internal coordinates (all 6 except distance) between A and B interacting frames
//  fa,fb --> interacting frame pointers
//  ta,tb --> Theta angles
//  pa,pb --> Psi angles
//  chi   --> Chi angle
void frames2ic(frame *fa, frame *fb, float *ta, float *tb, float *pa, float *pb, float *chi);

// Computes the 3 internal coordinates for the Order_AVE like potentials between (i,ir) and (j,jr) interacting frames
//  i,j   --> interacting atom coordinates (previously employed in distance evaluation)
//  ir,jr --> reference atoms to define the reference frame vector
//  a,b,g --> Alpha, Beta and Gamma angles
void frames2ic_OA(Tcoor i, Tcoor j, Tcoor ir, Tcoor jr, float *a, float *b, float *g);

// Return the 6D bin indices from one contact (INT and LONG INT versions available)
//   INPUT:   c      --> Contact
//            ms     --> Meshes
//            br     --> Boundaries of shell Radius
//   OUTPUT:  p_ir   --> Index of Radius
//            p_ita  --> Index of Theta-A
//            p_itb  --> Index of Theta-B
//            p_ipa  --> Index of Psi-A
//            p_ipb  --> Index of Psi-B
//            p_ic   --> Index of Chi
void contact2bins(contact *c, mesh **ms, float *br, long *p_ir, long *p_ita, long *p_itb, long *p_ipa, long *p_ipb, long *p_ic);
void contact2bins(contact *c, mesh **ms, float *br, int *p_ir, int *p_ita, int *p_itb, int *p_ipa, int *p_ipb, int *p_ic);

// Return the 4D bin indices from one Order_AVE contact (INT version)
//   INPUT:   c      --> Contact
//            br     --> Boundaries of shell Radius
//            nab    --> Number of Alpha or Beta bins
//            ng     --> Number of Gamma bins
//   OUTPUT:  p_ir   --> Index of Radius
//            p_ia   --> Index of Alpha
//            p_ib   --> Index of Beta
//            p_ig   --> Index of Gamma
void contact2bins_OA(contact *c, float *br, int nab, int ng, int *p_ir, int *p_ia, int *p_ib, int *p_ig);;

// Compute contacts for energy evaluation (automatic memory allocation)
//  pdb         --> Macromolecule
//  p_contacts  --> Pointer to the contacts array (if NULL, it allocates memory, otherwise memory pre-allocation expected)
//  cutoff      --> Maximum distance cutoff
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  compute_ss  --> Set true to compute Secondary Structure
//  compute_sas --> Set true to compute Solvent Accessible Surface
int contactPDB(Macromolecule *pdb, contact **p_contacts, float cutoff,
		char *iaa, char **mapping, bool compute_ss=false, bool compute_sas=false);

// Compute Order_AVE (4D) contacts for energy evaluation (automatic memory allocation)
//  pdb         --> Macromolecule
//  p_contacts  --> Pointer to the contacts array (if NULL, it allocates memory, otherwise memory pre-allocation expected)
//  cutoff      --> Maximum distance cutoff
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  compute_ss  --> Set true to compute Secondary Structure (false by default)
//  compute_sas --> Set true to compute Solvent Accessible Surface (false by default)
int contactPDB_OA(Macromolecule *pdb, contact **p_contacts, float cutoff,
		char *iaa, char **mapping, bool compute_ss=false, bool compute_sas=false);

// Compute contacts for given PDB structure (automatic memory allocation)
//  pdb         --> Macromolecule
//  p_contacts  --> Pointer to the contacts array (if NULL, it allocates memory, otherwise memory pre-allocation expected)
//  cutoff      --> Maximum distance cutoff
//  p_icont     --> Accumulate the total number of contacts processed so far (required to efficiently store contacts)
//  nhelix      --> Accumulate the total number of residues with alpha-helix conformation processed so far
//  nsheet      --> Accumulate the total number of residues with beta-sheet conformation processed so far
//  xi 			--> Accumulate the residue molar fractions
//  iaa         --> Aminoacid-IDs mapping for molar fractions
//  chain       --> Chain employed to compute the intra- and inter-chain contacts
//  in          --> Index of N atom (to define the orthogonal framework) (0 by default)
//  ica         --> Index of CA atom (to define the orthogonal framework and obtain the pairwise distances) (1 by default)
//  ic          --> Index of C atom (to define the orthogonal framework) (2 by default)
int contactPDB(Macromolecule *pdb, contact **p_contacts, float cutoff, long *p_icont, int *nhelix, int *nsheet
		, int *xi=NULL, char *iaa=NULL, char chain='*', char in=0, char ica=1, char ic=2);

// Compute contacts for given PDB structure and dump contacts directly to disk in binary format.
//   Contacts are detected by ADC: i-th residue atoms are checked against all j-th residue atoms
//   ADC, Atom Distance Criteria from Sun and He, PlosONE (2011).
//  pdb         --> Macromolecule
//  f_cont      --> Output contacts file (the contacts library is directly dumped to disk in binary format)
//  cutoff      --> Maximum distance cutoff
//  adc_cutoff  --> ADC's inter-atomic distance cutoff
//  p_icont     --> Accumulate the total number of contacts processed so far
//  tnum_res    --> Accumulate the total number of residues processed so far
//  thelix      --> Accumulate the total number of residues with alpha-helix conformation processed so far
//  tsheet      --> Accumulate the total number of residues with beta-sheet conformation processed so far
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  ninter      --> Number of interactions in mapping
//  xi 			--> Accumulate the residue molar fractions
//  chain       --> Chain selection ('*' all by default)
//  compute_ss  --> Set true to compute Secondary Structure (false by default)
//  compute_sas --> Set true to compute Solvent Accessible Surface (false by default)
//  use_intra   --> Set false to disable intra-chain contacts (true by default)
//  use_inter   --> Set false to disable inter-chain contacts (true by default)
int contactPDB_ADC(Macromolecule *pdb, FILE *f_cont, float cutoff, float adc_cutoff, int *nhelix, int *nsheet, char *iaa, char **mapping, int ninter,
		int *xi=NULL, char chain='*', bool compute_ss=false, bool compute_sas=false, bool use_intra=true, bool use_inter=true);

// Compute Order_AVE (4D) contacts for given PDB structure and dump contacts directly to disk in binary format.
// Contacts are detected by inter-frame distance: each interacting point of i-th frame is checked against the interaction
// point of j-th frame.
//  pdb         --> Macromolecule
//  f_cont      --> Output contacts file (the contacts library is directly dumped to disk in binary format)
//  cutoff      --> Maximum distance cutoff
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  ninter      --> Number of interactions in mapping
//  xi 			--> Accumulate the residue molar fractions
//  chain       --> Chain selection ('*' all by default)
//  ss          --> Secondary Structure array (=NULL to disable SS)
//  sas         --> Solvent Accessible Surface array (=NULL to disable SAS)
//  use_intra   --> Set false to disable intra-chain contacts (true by default)
//  use_inter   --> Set false to disable inter-chain contacts (true by default)
int contactPDB_OA(Macromolecule *pdb, FILE *f_cont, float cutoff, char *iaa, char **mapping, int ninter,
		int *xi, char chain, char *ss=NULL, float *sas=NULL, bool use_intra=true, bool use_inter=true);

// Compute contacts for given PDB structure and dump contacts directly to disk in binary format.
//   Contacts are detected by inter-frame distance: each interacting point of i-th frame is checked against the interaction point of j-th frame
//  pdb         --> Macromolecule
//  f_cont      --> Output contacts file (the contacts library is directly dumped to disk in binary format)
//  cutoff      --> Maximum distance cutoff
//  nhelix      --> Number of residues with alpha-helix conformation processed so far
//  nsheet      --> Number of residues with beta-sheet conformation processed so far
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  ninter      --> Number of interactions in mapping
//  xi 			--> Accumulate the residue molar fractions
//  chain       --> Chain selection ('*' all by default)
//  ss          --> Secondary Structure array (=NULL to disable SS)
//  sas         --> Solvent Accessible Surface array (=NULL to disable SAS)
//  use_intra   --> Set false to disable intra-chain contacts (true by default)
//  use_inter   --> Set false to disable inter-chain contacts (true by default)
int contactPDB(Macromolecule *pdb, FILE *f_cont, float cutoff, int *nhelix, int *nsheet, char *iaa, char **mapping, int ninter,
		int *xi, char chain, char *ss=NULL, float *sas=NULL, bool use_intra=true, bool use_inter=true);

// Return the 6D bin indices from one contact (INT and LONG INT versions available)
//   INPUT:   c      --> Contact
//            ms     --> Meshes
//            br     --> Boundaries of shell Radius
//   OUTPUT:  p_ir   --> Index of Radius
//            p_ita  --> Index of Theta-A
//            p_itb  --> Index of Theta-B
//            p_ipa  --> Index of Psi-A
//            p_ipb  --> Index of Psi-B
//            p_ic   --> Index of Chi



// Equal area meshing of the unit sphere. (Automatic memory allocation)
// Beckers and Beckers 2016. "Complete set of Matlab procedures for achieving uniform ray generation". DOI: 10.13140/RG.2.1.3899.8000
//   INPUT: nr (Number of shells)
//          scell (array with the number of cells for each shell)
//          dchi (Increment of Chi angle)
//   OUPUT: Meshes array of structures with: ncells (# of constant areas), ncellsring (# cells per ring), icell (index of first cell per ring)
//                                           theta (Theta Latitudes [rad]), dpsi (Psi increment per ring [rad]).
mesh **meshesSphere(int nr, int *scell, float dchi);

// Equal area meshing of the unit sphere. (Automatic memory allocation)
// Beckers and Beckers 2016. "Complete set of Matlab procedures for achieving uniform ray generation". DOI: 10.13140/RG.2.1.3899.8000
//   INPUT: ncells (Number of constant areas cells)
//   OUPUT: Mesh structure with: ncells (Number of constant areas), ncellsring (Number of cells per ring),
//                               theta (Theta Latitudes [rad]), dpsi (Psi increment per ring [rad]).
mesh *meshSphere(int ncells);


// Compute a Number-of-Observations 3D map [int] for A-residue (automatic memory allocation)
// See eq.3 in ICOSA paper: Elhefnawy, Chen, Han, and Li. JMB 2015.
// INPUT: omap   --> Output 3D RTP map [int] (R,Theta+Psi, it is a 2D map)
//        imap   --> Input 6D map for X-Y type interaction [int]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        br     --> Radial bins boundaries [float]
//        nr     --> Number of Radial bins
//        p_ntot --> If not NULL, returns the total number of contacts
void createMapNA(int ***omap, int ****imap, mesh **mesh, float *br, int nr, int *p_ntot = NULL);
void createMapNA(float ***omap, int ****imap, mesh **mesh, float *br, int nr, int *p_ntot = NULL);
// Compute ICOSA 3D map (automatic memory allocation)
// See eq.3 in ICOSA paper: Elhefnawy, Chen, Han, and Li. JMB 2015.
// INPUT: imap   --> Input 6D map for X-Y type interaction [int]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        br     --> Radial bins boundaries [float]
//        nr     --> Number of Radial bins
//        nc     --> Number of Chi bins
// OUTPUT: Output 3D RTP map [float] (R,Theta+Psi, it is a 2D map)
//         p_smap --> Size of map [bytes]
float **createMapICOSA(int ****imap, mesh **mesh, float *br, int nr, int nc, int *p_smap);
// Compute Order_AVE 3D/4D/6D map from a Nobs map [float] (automatic memory allocation)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 3D/6D map for X-Y type interaction [float]
//        tmap   --> Input 3D/6D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        nab     --> Number of Alpha or Beta bins
//        nc     --> Number of Chi bins
//        normdist-> Normalize energies by distance shell if true (OrderAVE's "hidden" normalization)
//        normref -> Use reference state normalization, i.e. considering p_ref=1 in Ln(p_obs/p_ref)
//        izero  --> Constant value for the "xy" zeros (residue type specific)
//        tzero  --> Constant value for the "total" zeros (residue type non-specific)
//        sigma  --> Sippl's sigma value for Low-counts correction (>0 enabled)
//        w -------> Experimental weight factor
void createMapOrderAVE(float **imap, float **tmap, mesh **mesh, int nr, bool normdist = false, float izero=1e-6, float tzero=0.0, float sigma=0.0, float w=1.0);
void createMapOrderAVE(float ****imap, float ****tmap, mesh **mesh, int nr, bool normdist = false, bool normref = true, float izero=1e-6, float tzero=0.0, float sigma=0.0, float w=1.0);
void createMapOrderAVE(float ****imap, float ****tmap, int nr, int nab, int nc, bool normdist = false, float izero=1e-6, float tzero=0.0, float sigma=0.0, float w=1.0);

// Compute KBP 3D/6D map from a Nobs map [float] (automatic memory allocation)
// See eq.5 in paper: Deng et al. Proteins 2012.
// INPUT: imap   --> Input/Output 3D/6D map for X-Y type interaction [float]
//        tmap   --> Input/Output 3D/6D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        xij     --> Product between the mole fractions of resides "i" and "j" based on the whole dataset
void createMapKBP(float **imap, float **tmap, mesh **mesh, int nr, float xij, float izero=0.0, float tzero=0.0);
void createMapKBP(float ****imap, float ****tmap, mesh **mesh, int nr, float xij, float izero=0.0, float tzero=0.0);
// Compute DFIRE 3D map from a Nobs map [float] (automatic memory allocation)
// See eq.7 in paper: Deng et al. Proteins 2012.
// INPUT: imap   --> Input/Output 3D map for X-Y type interaction [float]
//        tmap   --> Input/Output 3D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        br     --> Boundary radius array
void createMapDFIRE(float **imap, float **tmap, mesh **mesh, int nr, float *br, float izero=0.0, float tzero=0.0);
// Compute ICOSA-like 3D map from a Nobs map [float] (automatic memory allocation)
// See eq.7 in paper: Deng et al. Proteins 2012.
// INPUT: imap   --> Input/Output 3D map for X-Y type interaction [float]
//        tmap   --> Input/Output 3D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        br     --> Boundary radius array
void createMapMyICOSA(float **imap, float **tmap, mesh **mesh, int nr, float *br);

// KORP 3D energy function
float korp3D(contact *contacts, int icont, float *******maps, mesh **meshes, char **mapping, char *smapping, float *fmapping, float *br, char *iaa, int nsmaps=1, bool use_ji=false);
// KORP 4D energy function
float korp4D(contact *contacts, int icont, float *********maps, int nab, int ng, char **mapping, char *smapping, float *fmapping, float *br, char *iaa);
// KORP 6D energy function
double korp6D(contact *contacts, int icont, float *********maps, mesh **meshes, char **mapping, char *smapping, float *fmapping, float *br, char *iaa);

//// KORP GMM energy function (either 3D or 6D)

// Check Secondary Structure conditions for some given contact
//  mycontact    --> contact
//  selected_sss --> array of matching secondary structures (in one-letter code, e.g. TBC) (It must be '\0' terminated)
bool check_sss(contact *mycontact, char *selected_sss);

#endif /* KORP_CORE_H_ */
