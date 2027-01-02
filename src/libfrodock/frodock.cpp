// version 3.1
#ifdef HAVE_CONFIG_H
#include <config.h>
#endif
#define NUM_POT 50

#ifdef MPI_RELEASE
#include <mpi.h>
#endif

#include <iostream>
#include "frodock.h"
#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <vector>

// Pairwise (SOAP + Tobi) rescoring of the SH peaks. Switched off for good by
// the old FRODOCK 1.0 interaction type (-t 1).
bool PPFF=true;

// Tobi pair potential, indexed by Tobi atom type (receptor, ligand).
float const tobi2_one[19][19]={ // Table S3a  (r <= 4)
		{-1.02,  1.31,	-2.88,	 0.57,	 5.54,	-0.20,	 0.16,	 1.66,	-1.27,	 0.08,	 0.19,	 3.23,	 1.37,	 0.94,	-0.08,	-0.12,	 0.58,	-2.59,  0.0},
		{ 1.31,	 2.97,	 1.67,	-1.70,	 0.91,	 1.04,	 1.70,	 1.66,	 1.22,	 2.50,	-0.54,	 0.55,	 0.60,	-0.23,	-0.68,	 0.56,	 2.10,	 2.73,  0.0},
		{-2.88,	 1.67,	 2.97,	 0.41,	 3.28,	 1.19,	 0.69,	 1.15,	 0.14,	-0.44,	 1.53,	 1.04,	 0.22,	 0.60,	 3.51,	 0.86,	 0.26,	 3.90,  0.0},
		{ 0.57,	-1.70,	 0.41,	 1.53,	-4.17,	 0.19,	-2.09,	-1.04,	 1.30,	-0.87,	-1.03,	-0.33,	-0.34,	-0.11,	-0.52,	 0.57,	-0.32,	 1.06,  0.0},
		{ 5.54,	 0.91,	 3.28,	-4.17,	-5.90,	 1.12,	 4.10,	 4.68,	 0.39,	 1.99,	-0.52,	-1.48,	 1.69,	 0.26,	-2.30,	-0.57,	 1.36,	 0.76,  0.0},
		{-0.20,	 1.04,	 1.19,	 0.19,	 1.12,	 1.27,	 0.61,	 0.06,	 0.06,	 0.19,	 0.67,	 1.10,	 0.49,	 0.80,	 0.31,	 0.19,	 0.52,	-0.43,  0.0},
		{ 0.16,	 1.70,	 0.69,	-2.09,	 4.10,	 0.61,	 2.63,	 0.67,	-0.68,	 0.21,	 1.77,	 2.75,	 0.30,	 1.22,	-0.01,	 1.45,	 1.26,	 5.73,  0.0},
		{ 1.66,	 1.66,	 1.15,	-1.04,	 4.68,	 0.06,	 0.67,	-1.02,	 1.07,	-0.71,	-1.43,	-0.08,	 0.96,	-1.25,	 0.89,	 0.63,	-1.38,	 9.84,  0.0},
		{-1.27,	 1.22,	 0.14,	 1.30,	 0.39,	 0.06,	-0.68,	 1.07,	 0.11,	-0.51,	 0.08,	 0.59,	-0.56,	-0.09,	 0.31,	 0.35,	 0.49,	10.00,  0.0},
		{ 0.08,	 2.50,	-0.44,	-0.87,	 1.99,	 0.19,	 0.21,	-0.71,	-0.51,	-0.45,	 0.11,	 1.53,	 0.54,	 0.11,	-0.12,	 0.29,	 0.50,	-1.09,  0.0},
		{ 0.19,	-0.54,	 1.53,	-1.03,	-0.52,	 0.67,	 1.77,	-1.43,	 0.08,	 0.11,	-0.12,	 2.15,	 0.49,	 0.02,	 0.84,	 0.51,	-0.08,	 0.57,  0.0},
		{ 3.23,	 0.55,	 1.04,	-0.33,	-1.48,	 1.10,	 2.75,	-0.08,	 0.59,	 1.53,	 2.15,	-2.54,	-0.05,	 0.32,	 0.33,	-0.13,	 0.82,	 4.87,  0.0},
		{ 1.37,	 0.60,	 0.22,	-0.34,	 1.69,	 0.49,	 0.30,	 0.96,	-0.56,	 0.54,	 0.49,	-0.05,	 0.36,	 0.60,	 0.49,	 0.49,	 0.34,	 1.26,  0.0},
		{ 0.94,	-0.23,	 0.60,	-0.11,	 0.26,	 0.80,	 1.22,	-1.25,	-0.09,	 0.11,	 0.02,	 0.32,	 0.60,	 1.34,	 0.39,	 1.01,	 0.13,	-0.59,  0.0},
		{-0.08,	-0.68,	 3.51,	-0.52,	-2.30,	 0.31,	-0.01,	 0.89,	 0.31,	-0.12,	 0.84,	 0.33,	 0.49,	 0.39,	 3.61,	 0.66,	 2.03,	 2.90,  0.0},
		{-0.12,	 0.56,	 0.86,	 0.57,	-0.57,	 0.19,	 1.45,	 0.63,	 0.35,	 0.29,	 0.51,	-0.13,	 0.49,	 1.01,	 0.66,	 0.60,	 0.73,	 2.94,  0.0},
		{ 0.58,	 2.10,	 0.26,	-0.32,	 1.36,	 0.52,	 1.26,	-1.38,	 0.49,	 0.50,	-0.08,	 0.82,	 0.34,	 0.13,	 2.03,	 0.73,	 0.74,	-2.03,  0.0},
		{-2.59,	 2.73,	 3.90,	 1.06,	 0.76,	-0.43,	 5.73,	 9.84,	10.00,	-1.09,	 0.57,	 4.87,	 1.26,	-0.59,	 2.90,	 2.94,	-2.03,	10.00,  0.0},
		{ 0.0,   0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,   0.0}};

float const tobi2_two[19][19]={  // Table S3b  (4 < r <= 6)
		{ 0.10,	-0.34,	 0.31,	 0.25,	-0.60,	 0.00,	 0.07,	-0.18,	 0.22,	 0.04,	 0.47,	 0.03,	 0.15,	-0.48,	 0.45,	 0.26,	-0.07,	 0.47,  0.0},
		{-0.34,	 0.04,	-0.31,	 0.03,	-0.60,	-0.52,	-0.19,	 0.20,	 0.51,	 0.33,	-0.33,	-0.24,	 0.07,	 0.19,	-1.38,	-0.34,	-0.27,	-0.97,  0.0},
		{ 0.31,	-0.31,	-0.16,	-0.39,	 0.68,	 0.07,	 0.19,	 0.30,	-0.48,	-0.38,	-0.28,	 0.08,	-0.22,	-0.28,	 0.39,	-0.29,	 0.02,	-0.64,  0.0},
		{ 0.25,	 0.03,	-0.39,	 0.45,	 0.29,	 0.36,	-0.13,	-0.10,	-0.09,	-0.17,	 0.11,	-0.30,	-0.32,	 0.23,	 0.13,	-0.01,	 0.00,	 1.66,  0.0},
		{-0.60,	-0.60,	 0.68,	 0.29,	-0.13,	 0.01,	-0.39,	 0.84,	 0.45,	 0.42,	-0.09,	-0.27,	 0.29,	 0.53,	-1.42,	-0.37,	-1.19,	-2.88,  0.0},
		{ 0.00,	-0.52,	 0.07,	 0.36,	 0.01,	-0.29,	 0.17,	 1.08,	 0.10,	-0.19,	-0.07,	 0.12,	-0.26,	-0.14,	-0.16,	-0.24,	-0.16,	-0.72,  0.0},
		{ 0.07,	-0.19,	 0.19,	-0.13,	-0.39,	 0.17,	-0.91,	 1.23,	-0.43,	 0.52,	-0.23,	 0.72,	 0.66,	 0.56,	-0.49,	-0.05,	-0.12,	-0.13,  0.0},
		{-0.18,	 0.20,	 0.30,	-0.10,	 0.84,	 1.08,	 1.23,	 1.05,	-0.23,	-0.43,	-0.55,	 0.46,	-0.48,	-0.57,	-0.57,	-0.35,	-0.93,	 2.73,  0.0},
		{ 0.22,	 0.51,	-0.48,	-0.09,	 0.45,	 0.10,	-0.43,	-0.23,	-0.02,	-0.05,	-0.03,	-0.30,	 0.01,	-0.06,	 0.23,	-0.09,	-0.06,	-0.24,  0.0},
		{ 0.04,	 0.33,	-0.38,	-0.17,	 0.42,	-0.19,	 0.52,	-0.43,	-0.05,	-0.01,	-0.30,	 0.23,	 0.13,	 0.48,	-0.07,	-0.06,	 0.15,	-0.07,  0.0},
		{ 0.47,	-0.33,	-0.28,	 0.11,	-0.09,	-0.07,	-0.23,	-0.55,	-0.03,	-0.30,	-0.05,	 0.16,	-0.09,	 0.24,	-0.21,	-0.03,	 0.41,	-0.04,  0.0},
		{ 0.03,	-0.24,	 0.08,	-0.30,	-0.27,	 0.12,	 0.72,	 0.46,	-0.30,	 0.23,	 0.16,	-0.60,	-0.53,	-0.36,	-0.17,	-0.01,	-0.48,	 1.10,  0.0},
		{ 0.15,	 0.07,	-0.22,	-0.32,	 0.29,	-0.26,	 0.66,	-0.48,	 0.01,	 0.13,	-0.09,	-0.53,	 0.29,	-0.28,	-0.11,	-0.10,	 0.01,	-0.49,  0.0},
		{-0.48,	 0.19,	-0.28,	 0.23,	 0.53,	-0.14,	 0.56,	-0.57,	-0.06,	 0.48,	 0.24,	-0.36,	-0.28,	 0.25,	-0.15,	-0.24,	-0.16,	 1.98,  0.0},
		{ 0.45,	-1.38,	 0.39,	 0.13,	-1.42,	-0.16,	-0.49,	-0.57,	 0.23,	-0.07,	-0.21,	-0.17,	-0.11,	-0.15,	-0.49,	-0.15,	-0.19,	 0.52,  0.0},
		{ 0.26,	-0.34,	-0.29,	-0.01,	-0.37,	-0.24,	-0.05,	-0.35,	-0.09,	-0.06,	-0.03,	-0.01,	-0.10,	-0.24,	-0.15,	-0.21,	-0.28,	-0.55,  0.0},
		{-0.07,	-0.27,	 0.02,	 0.00,	-1.19,	-0.16,	-0.12,	-0.93,	-0.06,	 0.15,	 0.41,	-0.48,	 0.01,	-0.16,	-0.19,	-0.28,	-0.65,	 1.17,  0.0},
		{ 0.47,	-0.97,	-0.64,	 1.66,	-2.88,	-0.72,	-0.13,	 2.73,	-0.24,	-0.07,	-0.04,	 1.10,	-0.49,	 1.98,	 0.52,	-0.55,	 1.17,	10.00,  0.0},
		{ 0.0,   0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,    0.0,   0.0}};

//Auxiliar Functions
void section(string text,bool show,int deep);
void show_error(string text,char *message,int *flag);
void end_section(int deep,bool show);

//Global variable for input in frodock
FrodockInput frodock_input;

void default_frodock_input ()
{
	//PDB FILES. MANDATORY
	strcpy(frodock_input.receptor,""); // Must be set
	strcpy(frodock_input.ligand,""); // Must be set
	strcpy(frodock_input.soap,"soap30_0.bin"); // Must be set
	frodock_input.in_type=-1;
	//MAIN POTENTIALS. OPTIONALS
	// Van der Waals potential
	strcpy(frodock_input.vdw,"");
	frodock_input.vdw_weight=1.0;
	//Pairwise potentials (negative: use the default of the interaction type)
	frodock_input.tobi_weight=-1.0;
	frodock_input.soap_weight=-1.0;
	//Electrostatic potentials
	strcpy(frodock_input.ele,"");
	frodock_input.ele_weight=0;
	//Desolvation potential
	strcpy(frodock_input.desol_rec,"");
	strcpy(frodock_input.desol_lig,"");
	strcpy(frodock_input.asa_rec,"");
	strcpy(frodock_input.asa_lig,"");
	frodock_input.desol_weight=0;

	//EXTRA POTENTIALS. OPTIONALS
	//Up to 50 potentials can be added
	frodock_input.num_pot=0;
	frodock_input.potentials=NULL;

	//SEARCH PARAMETERS
	frodock_input.bw=32;
	frodock_input.lmax=0.25;
	frodock_input.lmin=0.26;
	frodock_input.th=10.0;
	frodock_input.lw=1.0;
	frodock_input.st=2.0;
	frodock_input.np=10;
	frodock_input.rd=180.0/frodock_input.bw;
	frodock_input.nt=-1;
	frodock_input.td=0;

	frodock_input.use_around=false;
	frodock_input.maskf=false;

	frodock_input.around_point[0]=0.0;
	frodock_input.around_point[1]=0.0;
	frodock_input.around_point[2]=0.0;

	strcpy(frodock_input.points,"");

	frodock_input.conv=Rosseta;
	frodock_input.nameconv=pdb;
}


namespace {

// Slots of the potentials in EVolumes::vol_lo, SH_Object layers and eval[].
// Slots 1 and 2 are unused; extra potentials start at POT_EXTRA.
enum PotentialSlot { POT_VDW=0, POT_ELE=3, POT_DESOL=4, POT_ASA=5, POT_EXTRA=6 };

// SOAP-PP table layout (see soap.bin): a symmetric matrix of atom-type pairs,
// each pair holding npts energies sampled uniformly in [0, SOAP_CUTOFF) A.
const int SOAP_NTYPES=158;
const float SOAP_CUTOFF=15.0;

bool is_set(const char *filename) { return strcmp(filename,"")!=0; }

struct PairwiseWeights
{
	float tobi;
	float soap;
};

// Default SOAP/Tobi weights for each interaction type (frodock -t), overridden
// by --Tw/--Sw. Type -1 is the original FRODOCK 1.0 scoring: no pairwise term.
PairwiseWeights pairwise_weights(int type)
{
	PairwiseWeights w;
	switch(type)
	{
	case 0:
		w.tobi=0.5;
		w.soap=0.7;
		break;
	case -1:  // old frodock option (now: -t 1)
		w.tobi=0.0;
		w.soap=0.0;
		PPFF=false;
		break;
	default:  // 1, 2 and anything else
		w.tobi=15.0;
		w.soap=0.7;
		break;
	}

	if (frodock_input.soap_weight>=0)
		w.soap=frodock_input.soap_weight;
	if (frodock_input.tobi_weight>=0)
		w.tobi=frodock_input.tobi_weight;
	return w;
}

// Marks the potentials that take part in the correlation (non-zero weight).
void select_potentials(bool eval[NUM_POT])
{
	for(int i=0;i<NUM_POT;i++)
		eval[i]=false;

	if(frodock_input.vdw_weight!=0)
		eval[POT_VDW]=true;

	if(frodock_input.ele_weight!=0 )
		eval[POT_ELE]=true;

	if(frodock_input.desol_weight!=0 && is_set(frodock_input.desol_rec) && is_set(frodock_input.desol_lig))
	{
		eval[POT_DESOL]=true;
		eval[POT_ASA]=true;
	}

	for(int i=0;i<frodock_input.num_pot;i++)
		if(frodock_input.potentials[i].weight!=0)
			eval[POT_EXTRA+i]=true;
}

// Prints the hydrogen-name and force-field conventions selected in frodock_input.
void report_conventions()
{
	switch(frodock_input.nameconv)
	{
	case 0: fprintf(stdout,"frodock> Name H convention: iupac\n"); break;
	case 1: fprintf(stdout,"frodock> Name H convention: pdb\n"); break;
	case 2: fprintf(stdout,"frodock> Name H convention: Sybil\n"); break;
	default: fprintf(stdout,"frodock> Invalid H name convention\n");
	}

	switch(frodock_input.conv)
	{
	case 0: fprintf(stdout,"frodock> Force Field: CHARMM\n"); break;
	case 1: fprintf(stdout,"frodock> Force Field: ICM\n"); break;
	case 2: fprintf(stdout,"frodock> Force Field: EEF1\n"); break;
	case 3: fprintf(stdout,"frodock> Force Field: Sybil\n"); break;
	default: fprintf(stdout,"frodock> Invalid convention\n");
	}
}

void report_map(vlVolume *vol, bool verbose)
{
	vlPoint3f origin;
	vol->getPosition(&origin);
	if(verbose) fprintf(stderr,"frodock>   Map origin: %f %f %f\n",origin.x(),origin.y(),origin.z());
	if(verbose) fprintf(stderr,"frodock>   Map size: %d %d %d\n",vol->dim().x(),vol->dim().y(),vol->dim().z());
}

/*
 * SOAP-PP pair energies, read from the binary file written by the SOAP
 * conversion tool: an int with the number of distance bins, then the upper
 * triangle (k <= i) of the type-pair matrix, row by row.
 */
class SoapTable
{
public:
	int npts;

	bool read(const char *filename)
	{
		FILE *f = fopen(filename, "rb");
		if(f==NULL)
			return false;

		if(fread(&npts,sizeof(int),1,f)!=1 || npts<=0)
		{
			fclose(f);
			return false;
		}
		fprintf(stdout, "frodock> Reading %s Points %d\n",filename, npts );

		energy.assign((size_t)SOAP_NTYPES*SOAP_NTYPES*npts, 0.0f);
		for (int k=0; k<SOAP_NTYPES; k++)
			for (int i=k; i<SOAP_NTYPES; i++)
				for (int j=0; j<npts; j++) {
					float e;
					if(fread(&e,sizeof(float),1,f)!=1)
					{
						fclose(f);
						return false;
					}
					at(k+i*SOAP_NTYPES,j)=e;
					at(i+k*SOAP_NTYPES,j)=e;
				}
		fclose(f);
		return true;
	}

	// pair = SOAP_NTYPES*type_receptor + type_ligand
	float &at(int pair, int bin) { return energy[(size_t)pair*npts+bin]; }
	float at(int pair, int bin) const { return energy[(size_t)pair*npts+bin]; }

private:
	std::vector<float> energy;
};

/*
 * Per-residue atom tables of one protein, as returned by
 * Macromolecule::ppimatrices(), plus the radius of each residue around its CA.
 */
struct PpiResidues
{
	int num;             // number of residues
	float *coord;        // xyz of every atom
	int *type_tobi;      // Tobi type of every atom
	int *type_soap;      // SOAP type of every atom
	int *first;          // first atom of each residue
	int *ca;             // CA atom of each residue
	int *natoms;         // atoms per residue
	std::vector<float> ca_radius; // max CA-atom distance of each residue

	PpiResidues(): num(0),coord(NULL),type_tobi(NULL),type_soap(NULL),first(NULL),ca(NULL),natoms(NULL) {}
	~PpiResidues() { free(coord); free(type_tobi); free(type_soap); free(first); free(ca); free(natoms); }

	void build(Macromolecule *mol)
	{
		num=mol->ppimatrices(&coord, &type_tobi, &type_soap, &first, &ca, &natoms);

		// max distance from the CA to any atom of the residue: lets the
		// neighbour search work on CAs only
		ca_radius.resize(num);
		for (int r=0; r<num; r++) {
			float max_dist2=0;
			const float *c = coord+ca[r]*3;
			for (int a = 0; a < natoms[r]; a++ ) {
				const float *p = coord+first[r]*3+a*3;
				float px = c[0] - p[0];
				float py = c[1] - p[1];
				float pz = c[2] - p[2];
				float dist=px*px+py*py+pz*pz;
				if (dist>max_dist2) max_dist2=dist;
			}
			ca_radius[r]=sqrt(max_dist2);
		}
	}

private:
	PpiResidues(const PpiResidues &);
	PpiResidues &operator=(const PpiResidues &);
};

// ZYZ Euler rotation (psi, theta, phi) of the ligand for one SH peak.
void euler_matrix(float psi, float theta, float phi, float m[3][3])
{
	float sin_psi = sin(psi);
	float cos_psi = cos(psi);
	float sin_theta= sin(theta);
	float cos_theta= cos(theta);
	float sin_phi=sin(phi);
	float cos_phi=cos(phi);

	m[0][0]= cos_psi*cos_phi - cos_theta*sin_phi*sin_psi;
	m[0][1]= cos_psi*sin_phi + cos_theta*cos_phi*sin_psi;
	m[0][2]= sin_psi*sin_theta;
	m[1][0]= -sin_psi*cos_phi - cos_theta*sin_phi*cos_psi;
	m[1][1]= -sin_psi*sin_phi + cos_theta*cos_phi*cos_psi;
	m[1][2]= cos_psi*sin_theta;
	m[2][0]= sin_theta*sin_phi;
	m[2][1]= -sin_theta*cos_phi;
	m[2][2]= cos_theta;
}

inline void rotate_translate(const float m[3][3], const float *p, const float o[3], float out[3])
{
	out[0] = p[0]*m[0][0] + p[1]*m[0][1] + p[2]*m[0][2] + o[0];
	out[1] = p[0]*m[1][0] + p[1]*m[1][1] + p[2]*m[1][2] + o[1];
	out[2] = p[0]*m[2][0] + p[1]*m[2][1] + p[2]*m[2][2] + o[2];
}

/*
 * Knowledge-based pairwise energy (SOAP-PP + Tobi) between the receptor and
 * the ligand placed with rotation m and translation o. Pairs of atoms farther
 * than SOAP_CUTOFF are skipped, and residue pairs are pre-filtered by CA
 * distance minus the larger residue radius.
 */
class PairwiseScorer
{
public:
	PairwiseScorer(const PpiResidues &rec, const PpiResidues &lig, const SoapTable &soap, PairwiseWeights w)
	: R(rec), L(lig), soap(soap), w(w),
	  neighbours((size_t)lig.num*rec.num), num_neighbours(lig.num) {}

	double energy(const float m[3][3], const float o[3])
	{
		find_neighbour_residues(m,o);

		const float dlimit = SOAP_CUTOFF*SOAP_CUTOFF;
		double pot=0.0;
		for (int lr=0; lr < L.num; lr++) {
			if (num_neighbours[lr]==0)
				continue;
			const int *near = &neighbours[(size_t)lr*R.num];
			for (int la = 0; la < L.natoms[lr]; la++ )
			{
				int Lat=L.first[lr]+la;
				float Lp[3];
				rotate_translate(m, L.coord+Lat*3, o, Lp);

				for (int n = 0; n < num_neighbours[lr]; n++) {
					int rr=near[n];
					for (int ra = 0; ra < R.natoms[rr]; ra++ )
					{
						int Rat=R.first[rr]+ra;
						const float *Rp = R.coord+Rat*3;
						// early exit on each coordinate: this is the hot loop
						float dist;
						float Rpx = Lp[0] - Rp[0];
						if ( !((dist=Rpx*Rpx) < dlimit) ) continue;
						float Rpy = Lp[1] - Rp[1];
						if ( !((dist += Rpy*Rpy) < dlimit) ) continue;
						float Rpz = Lp[2] - Rp[2];
						if ( !((dist += Rpz*Rpz) < dlimit) ) continue;

						int dist_int = (int) (sqrt(dist)*soap.npts/15);
						pot+=w.soap*soap.at(SOAP_NTYPES*R.type_soap[Rat]+L.type_soap[Lat],dist_int);

						if (dist <= 16.0)        // r <= 4 A
							pot += w.tobi*tobi2_one[R.type_tobi[Rat]][L.type_tobi[Lat]];
						else if (dist <= 36.0)   // 4 < r <= 6 A
							pot += w.tobi*tobi2_two[R.type_tobi[Rat]][L.type_tobi[Lat]];
					}
				}
			}
		}
		return pot;
	}

private:
	const PpiResidues &R, &L;
	const SoapTable &soap;
	PairwiseWeights w;
	std::vector<int> neighbours;     // [ligand residue][k] -> receptor residue
	std::vector<int> num_neighbours; // per ligand residue

	void find_neighbour_residues(const float m[3][3], const float o[3])
	{
		const float cutoff = SOAP_CUTOFF;
		for (int lr=0; lr< L.num ; lr++)
		{
			float Lca[3];
			rotate_translate(m, L.coord+L.ca[lr]*3, o, Lca);

			int count=0;
			int *near = &neighbours[(size_t)lr*R.num];
			for (int rr = 0; rr < R.num; rr++ )	{
				const float *Rca = R.coord+R.ca[rr]*3;
				float rx = Lca[0] - Rca[0];
				float ry = Lca[1] - Rca[1];
				float rz = Lca[2] - Rca[2];
				float dist=sqrt(rx*rx + ry*ry +rz*rz);
				float gap = dist - std::max(L.ca_radius[lr], R.ca_radius[rr]);
				if ( gap < cutoff )
					near[count++]=rr;
			}
			num_neighbours[lr]=count;
		}
	}
};

/*
 * Receptor side of the docking: PDB (optional when every map is given) and
 * the potential maps in evol->vol_lo[slot].
 */
bool load_receptor_pdb(Macromolecule **recept, EVolumes *evol, const bool eval[NUM_POT],
		bool verbose, char *message, int *flag)
{
	if (verbose)
		fprintf( stderr, "frodock>\nfrodock> Reading receptor PDB\n");

	if(!is_set(frodock_input.receptor))
	{
		section(" There is no receptor PDB",verbose,1);

		if(!is_set(frodock_input.vdw))
		{
			show_error("receptor PDB for vdw potential is missing\n",message,flag);
			return false;
		}

		if(eval[POT_ASA] && !is_set(frodock_input.asa_lig) )
		{
			show_error("receptor PDB for solvatation potential is missing",message,flag);
			return false;
		}
		return true;
	}

	Tcoor center;
	*recept = new Macromolecule( "Receptor" );
	(*recept)->readPDB( frodock_input.receptor );
	(*recept)->deleteHYDS();
	(*recept)->geoCenter( center );
	if(verbose) fprintf(stderr,"frodock>  Receptor PDB center: %f %f %f\n",center[0],center[1],center[2]);

	if( eval[POT_ASA] && !is_set(frodock_input.asa_rec))
	{
		section(" Receptor accessibility read from receptor PDB",verbose,1);
		if(!(*recept)->check_asa())
		{
			show_error("...use frodockgrid to set ASA values in receptor PDB.",message,flag);
			return false;
		}
		section("  ...occupancy column seems to have ASA values",verbose,2);
		section(" Creating Accessibility map from receptor PDB...",verbose,1);
		evol->get_volume((*recept)->createVolumeCentered(1.0),POT_ASA);
		(*recept)->projectASA(evol->vol_lo[POT_ASA],0);
		FOPS::mul(evol->vol_lo[POT_ASA],-1.0);
		section(" Accessibility map created from receptor PDB",verbose,1);
	}

	if( eval[POT_ELE] && !is_set(frodock_input.ele))
	{
		section(" Creating Electrostatic map from receptor PDB...",verbose,1);
		evol->get_volume((*recept)->createELE(1.0,-1,0,0),POT_ELE);
		section(" Electrostatic map created from receptor PDB",verbose,1);
	}

	if(!is_set(frodock_input.vdw))
	{
		section(" Creating Vdw map from receptor PDB...",verbose,1);
		evol->get_volume((*recept)->createVDW(1.0, 0,iupac,frodock_input.conv,2.0,1.0,1),POT_VDW);
		section(" Vdw map created from receptor PDB",verbose,1);
	}
	return true;
}

// Reads the receptor maps given as files and fits them to the vdw map grid.
bool load_receptor_maps(EVolumes *evol, const bool eval[NUM_POT], int *extra_pot_id,
		bool verbose, char *message, int *flag)
{
	//VDW
	fprintf( stderr, "frodock>\n");
	section("Receptor VDW map information:",verbose,0);
	if(is_set(frodock_input.vdw))
	{
		evol->read_volume(frodock_input.vdw,POT_VDW);
		if(evol->vol_lo[POT_VDW]==NULL)
		{
			show_error(" Receptor VDW map cannot be read",message,flag);
			return false;
		}
		section(" Receptor VDW map read from file",verbose,1);
	}
	evol->compute_center_masses();

	vlVolume *vdw=evol->vol_lo[POT_VDW];
	vlPoint3f origin;
	vdw->getPosition(& origin);
	if(verbose) fprintf(stderr,"frodock>   Map  origin: %f %f %f\n",origin.x(),origin.y(),origin.z());
	if(verbose) fprintf(stderr,"frodock>   Map  size: %d %d %d\n",vdw->dim().x(),vdw->dim().y(),vdw->dim().z());
	float Opx=(float)(vdw->dim().x())/2.0 - 0.5 +origin.x();
	float Opy=(float)(vdw->dim().y())/2.0 - 0.5 +origin.y();
	float Opz=(float)(vdw->dim().z())/2.0 - 0.5 +origin.z();
	if(verbose) fprintf(stderr,"frodock>   Map  center: %f %f %f\n",Opx,Opy,Opz);
	if(verbose) fprintf(stderr,"frodock>   Grid size: %.2f \n",evol->get_voxSize());
	end_section(1,verbose);

	//ELECTROSTATIC
	if( eval[POT_ELE])
	{
		section("Receptor electrostatic map information:",verbose,0);
		if(is_set(frodock_input.ele))
		{
			evol->read_volume(frodock_input.ele,POT_ELE);
			if(evol->vol_lo[POT_ELE]==NULL)
			{
				show_error("Receptor electrostic map cannot be read",message,flag);
				return false;
			}
			section(" Receptor electrostatic map read from file",verbose,1);
		}

		if(frodock_input.th> 0)
		{
			FOPS::thresholdUp(evol->vol_lo[POT_ELE],frodock_input.th);
			FOPS::thresholdDown(evol->vol_lo[POT_ELE],frodock_input.th*(-1.0));
			if(verbose) fprintf(stderr,"frodock>   Map modification. Threshold applied: %f\n",frodock_input.th);
		}

		report_map(evol->vol_lo[POT_ELE],verbose);
		evol->vol_lo[POT_ELE]=FOPS::resize(evol->vol_lo[POT_ELE],vdw->dim(),true);
		end_section(1,verbose);
	}

	//Desolvation
	if(eval[POT_DESOL])
	{
		section("Receptor desolvation map information:",verbose,0);
		evol->read_volume(frodock_input.desol_rec,POT_DESOL);
		if(evol->vol_lo[POT_DESOL]==NULL)
		{
			show_error("Receptor desolvation map cannot be read",message,flag);
			return false;
		}
		section(" Receptor electrostatic map read from file",verbose,1);

		report_map(evol->vol_lo[POT_DESOL],verbose);
		evol->vol_lo[POT_DESOL]=FOPS::resize(evol->vol_lo[POT_DESOL],vdw->dim(),true);
		end_section(1,verbose);
	}

	//Accesibility
	if(eval[POT_ASA])
	{
		if(is_set(frodock_input.asa_rec))
		{
			evol->read_volume(frodock_input.asa_rec,POT_ASA);
			if(evol->vol_lo[POT_ASA]==NULL)
			{
				show_error("Receptor accesibility map cannot be read",message,flag);
				return false;
			}
			section(" Receptor accessibility map read from file",verbose,1);
			end_section(1,verbose);
		}
		evol->vol_lo[POT_ASA]=FOPS::resize(evol->vol_lo[POT_ASA],vdw->dim(),true);
	}

	//EXTRA POTENTIALS, projected onto the vdw grid
	if (frodock_input.num_pot>0) {
		section(" Extra potential receptor maps",verbose,1);
		for(int i=0;i<frodock_input.num_pot;i++)
		{
			if(!eval[POT_EXTRA+i])
				continue;
			int slot=POT_EXTRA+i;
			vlVolume *vol_aux=FOPS::readFile(frodock_input.potentials[i].name);
			evol->get_volume(new vlVolume(vdw),slot);
			(evol->vol_lo[slot])->clear(0.0);
			FOPS::projectVolume(vol_aux,evol->vol_lo[slot]);
			delete vol_aux;

			if(evol->vol_lo[slot]==NULL)
			{
				show_error("Extra potential map cannot be read",message,flag);
				return false;
			}
			if(verbose) fprintf(stderr,"frodock>   Map : %s weight: %f type %d\n",frodock_input.potentials[i].name,frodock_input.potentials[i].weight,frodock_input.potentials[i].type);
			extra_pot_id[i]=frodock_input.potentials[i].type;
		}
		if(verbose) fprintf(stderr,"frodock>   Number of read potentials: %d\n",frodock_input.num_pot);
	}
	return true;
}

/*
 * Ligand side: PDB moved to the origin of coordinates, and its accessibility
 * and desolvation maps when the desolvation term is used.
 */
struct LigandInput
{
	Macromolecule *pdb;
	Tcoor original_center;
	vlVolume *acc;   // accessibility map (only if given as file)
	vlVolume *sol;   // desolvation map
};

// Reads the ligand PDB, removes hydrogens, records its centre and loads the ligand maps that the
// selected potentials need; false, with message, if one cannot be read.
bool load_ligand(LigandInput &lig, const bool eval[NUM_POT], bool verbose, char *message, int *flag)
{
	section("Reading ligand pdb",verbose,0);

	lig.pdb = new Macromolecule( "macromolecula" );
	lig.pdb->readPDB( frodock_input.ligand );
	lig.pdb->deleteHYDS();
	lig.pdb->geoCenter( lig.original_center );
	if(verbose) fprintf(stderr,"frodock>  Ligand center: %f %f %f\n",lig.original_center[0],lig.original_center[1],lig.original_center[2]);

	if(eval[POT_DESOL])
	{
		if(is_set(frodock_input.asa_lig))
		{
			lig.acc=FOPS::readFile(frodock_input.asa_lig);
			if(lig.acc==NULL)
			{
				show_error("Ligand accesibility map cannot be read",message,flag);
				return false;
			}
			section(" Ligand accessibility map read from file",verbose,1);
		}
		else
		{
			section(" Ligand accesilibility read from Ligand PDB",verbose,1);
			if(!lig.pdb->check_asa())
			{
				show_error("Occupancy column does not appear to contain ASA values. Use frodockgrid to set ASA values in Ligand PDB.",message,flag);
				return false;
			}
			section("  ....occupancy column seems to have ASA values",verbose,2);
		}
	}

	if(eval[POT_ASA])
	{
		lig.sol=FOPS::readFile(frodock_input.desol_lig);
		if(lig.sol==NULL)
		{
			show_error("Ligand desolvation map cannot be read.",message,flag);
			return false;
		}
		section(" Ligand desolvation map read from file",verbose,1);
	}

	Tcoor invert_original_center;
	invert_original_center[0] = lig.original_center[0] * ( -1.0 );
	invert_original_center[1] = lig.original_center[1] * ( -1.0 );
	invert_original_center[2] = lig.original_center[2] * ( -1.0 );
	lig.pdb->moveAll( invert_original_center );
	end_section(1,verbose);
	return true;
}

/*
 * Radii (in A and in spherical layers) of the ligand potentials, which set the
 * extent of the SH sampling around each translational point.
 */
struct SearchRadii
{
	float lig_A;               // ligand radius (all atoms)
	float lig_layers;
	float lig_backbone_A;      // ligand radius (backbone), used for the mask
	float max_layers;          // largest radius over every potential
	float potentials[NUM_POT]; // radius of each potential, in layers
};

// Radii of the rotational search: receptor and ligand sizes in spherical layers of width lw, and
// the translational range that keeps them in contact.
SearchRadii compute_radii(EVolumes *evol, Macromolecule *ligand, Macromolecule *recept,
		const LigandInput &lig, const bool eval[NUM_POT], bool verbose)
{
	SearchRadii r;
	float lw=frodock_input.lw;

	float vol_A = evol->getMaxRadius();
	float vol_layers = ceil( vol_A / lw );
	if(verbose) fprintf(stderr,"frodock>  Receptor vdw radius in A: %f (%d spherical layers)\n",
			vol_A,(int)vol_layers );

	r.lig_A = ( float )( ( ligand->maxLength() / 2.0 ) + 2.0 );
	r.lig_layers = ceil( r.lig_A / lw );
	r.lig_backbone_A = ( float )( ( ligand->maxLength_backbone()/ 2.0 ) + 3.0 );
	if(verbose) fprintf(stderr,"frodock>  Ligand vdw radius in A: %f (%d spherical layers)\n",
			r.lig_A,(int)r.lig_layers );

	Tcoor cen1;
	recept->geoCenter( cen1 );
	for (int p=0;p<3;p++)
		cen1[p] *= -1;
	recept->moveAll( cen1 );
	float recept_A=( float )( ( recept->maxLength() / 2.0 ) + 2.0 );
	if(verbose) fprintf(stderr,"frodock>  Receptor max radius in A %f  %f\n",recept_A, recept->maxLength());

	if (1.05*r.lig_A > recept_A ) {
		fprintf(stderr,"frodock>  -> WARNING!! Ligand should be smaller than Receptor\n");
		fprintf(stderr,"frodock>  ->           now ligand is %1.2f times bigger\n", r.lig_A/recept_A );
	}

	float vol_lig_A=0;  // largest radius of the ligand potential maps
	float radius_aux;
	r.potentials[POT_VDW]=r.lig_layers;
	if(eval[POT_ELE])
	{
		vol_lig_A=r.lig_A;
		r.potentials[POT_ELE]=r.lig_layers;
		if(verbose) fprintf(stderr,"frodock>  Ligand electrostatic radius in A: %f (%d spherical layers)\n", vol_lig_A,(int)r.potentials[POT_ELE] );
	}
	if(eval[POT_DESOL])
	{
		if(is_set(frodock_input.asa_lig)) // accessibility given as map
		{
			radius_aux=r.lig_A+4.0;
			if(radius_aux>vol_lig_A)
				vol_lig_A=radius_aux;
			r.potentials[POT_DESOL]=ceil( radius_aux / lw );
		}
		else // accessibility taken from the ligand PDB
		{
			r.potentials[POT_DESOL]=r.lig_layers+0.0;
			radius_aux=r.lig_A+(0.0/ lw );
			if(radius_aux>vol_lig_A)
				vol_lig_A=radius_aux;
		}
		if(verbose) fprintf(stderr,"frodock>  Ligand accessibility radius in A: %f (%d spherical layers)\n", radius_aux,(int)r.potentials[POT_DESOL] );
	}
	if( lig.sol!=NULL)
	{
		radius_aux=r.lig_A+5.0;
		if(radius_aux>vol_lig_A)
			vol_lig_A=radius_aux;
		r.potentials[POT_ASA]=ceil( radius_aux / lw );
		if(verbose) fprintf(stderr,"frodock>  Ligand desolvation radius in A: %f (%d spherical layers)\n", radius_aux,(int)r.potentials[POT_ASA] );
	}
	for(int i=POT_EXTRA;i<NUM_POT;i++)
		if(eval[i])
			r.potentials[i]=r.lig_layers;

	float max_A;
	if ( r.lig_A > vol_lig_A )
	{
		max_A = r.lig_A;
		r.max_layers = r.lig_layers;
	}
	else
	{
		max_A = vol_lig_A;
		r.max_layers = ceil(vol_lig_A/ lw);
	}
	if(verbose) fprintf(stderr,"frodock>  Maximum ligand desolvation radius in A: %f (%d spherical layers)\n", max_A,(int)r.max_layers );
	return r;
}

// SH expansion of the ligand potentials, each layer scaled by its weight.
SH_Object *build_ligand_sh(const LigandInput &lig, const SearchRadii &radii, bool eval[NUM_POT], int *extra_pot_id)
{
	float weight[NUM_POT];
	weight[POT_VDW]=frodock_input.vdw_weight;
	weight[1]=0;
	weight[2]=0;
	weight[POT_ELE]=frodock_input.ele_weight;
	weight[POT_DESOL]=frodock_input.desol_weight;
	weight[POT_ASA]=frodock_input.desol_weight;
	for(int i=0;i<frodock_input.num_pot;i++)
		weight[POT_EXTRA+i]=frodock_input.potentials[i].weight;

	change_charges_withoutH();

	SH_Object *sh=new SH_Object(lig.pdb, frodock_input.bw, (int)radii.max_layers, frodock_input.lw,
			eval,lig.sol,lig.acc,NULL,extra_pot_id);

	int ncoef=(frodock_input.bw*frodock_input.bw+frodock_input.bw)/2;
	for(int i=0;i<NUM_POT;i++)
		if(eval[i])
			for(int j=0;j<radii.max_layers;j++)
				for(int k=0;k<ncoef;k++)
				{
					sh->SH_layeri[i][j][k]*=weight[i];
					sh->SH_layerr[i][j][k]*=weight[i];
				}
	return sh;
}

/*
 * Translational points to explore, in receptor-map voxels: from the search
 * mask (default) or from the -P points file (absolute coordinates in A).
 * shift is subtracted from every point before the search: for the mask it
 * moves the grid from the map center of masses to the mask center; points
 * from a file are already where they must be, so their shift is zero.
 * NULL is returned (with the error reported) when the file cannot be read.
 */
PCollection *translational_points(EVolumes *evol, Macromolecule *ligand, const SearchRadii &radii,
		const LigandInput &lig, Mask **mask, float shift[3], bool verbose, char *message, int *flag)
{
	section("Determination of translational points to explore",verbose,0);
	PCollection *pc;
	if(!is_set(frodock_input.points))
	{
		*mask=new Mask(ligand, radii.lig_backbone_A, frodock_input.bw,evol,frodock_input.lmin,frodock_input.lmax);
		vlPoint3f origin_mask;
		float c_mask[3];

		((*mask)->msk)->getPosition(&origin_mask);
		fprintf(stderr,"frodock>   Mask  origin: %f %f %f\n",origin_mask.x(),origin_mask.y(),origin_mask.z());
		FOPS::center_vol((*mask)->msk, c_mask);
		fprintf(stderr,"frodock>   Mask  center: %f %f %f\n",c_mask[0],c_mask[1],c_mask[2]);

		section(" Mask created",verbose,1);
		if(frodock_input.use_around)
		{
			(*mask)->around(frodock_input.around_point,1.0-radii.lig_A);
			section(" Mask limited to region",verbose,1);
		}
		float stepsize_voxel = frodock_input.st/ evol->get_voxSize();
		pc=(*mask)->find_points(stepsize_voxel, evol->c_lo_voxel);

		vlPoint3f origin_receptor;
		evol->get_position(origin_receptor);
		shift[0]=evol->c_lo_voxel[0]+origin_receptor.x()-c_mask[0]-origin_mask.x();
		shift[1]=evol->c_lo_voxel[1]+origin_receptor.y()-c_mask[1]-origin_mask.y();
		shift[2]=evol->c_lo_voxel[2]+origin_receptor.z()-c_mask[2]-origin_mask.z();
	}
	else
	{
		if(verbose)  	fprintf(stderr,"frodock>  Translational points read from file: %s\n",frodock_input.points);
		vlPoint3f origin_receptor;
		evol->get_position(origin_receptor);
		float vox=evol->get_voxSize();
		PCollection *pc_aux = new PCollection(frodock_input.st);
		if(!pc_aux->readFile(frodock_input.points))
		{
			delete pc_aux;
			show_error("points file missing or malformed",message,flag);
			return NULL;
		}
		pc = new PCollection(frodock_input.st);
		fprintf(stderr,"frodock>   Map  origin: %f %f %f size %f\n",origin_receptor.x(),origin_receptor.y(),origin_receptor.z(), vox);
		fprintf(stderr,"frodock>   PDB  origin: %f %f %f \n",lig.original_center[0],lig.original_center[1],lig.original_center[2]);

		Tcoor point;
		for(int i=0;i<pc_aux->num;i++)
		{
			pc_aux->return_point(i,point);
			point[0]=(point[0]-origin_receptor.x()-(vox/2.0) )/vox;
			point[1]=(point[1]-origin_receptor.y()-(vox/2.0) )/vox;
			point[2]=(point[2]-origin_receptor.z()-(vox/2.0) )/vox;
			pc->Insert_point(point);
		}
		delete pc_aux;
		shift[0]=shift[1]=shift[2]=0.0;
	}

	if(verbose)
	{
		if(frodock_input.nt!=-1)
			fprintf(stderr,"frodock>   Number of points to explore: %d  saving %d best solutions\n",pc->num, frodock_input.nt);
		else
			fprintf(stderr,"frodock>   Number of points to explore: %d  saving all best solutions\n",pc->num);
	}
	return pc;
}

// Writes the translational search space as water hydrogens (--maskf).
bool write_search_space(PCollection *pc, const float offset[3])
{
	FILE * fout = fopen("search.pdb", "w");
	if(fout==NULL)
		return false;
	Tcoor point;
	int npoint=0;
	while(pc->return_point(npoint,point)==1)
	{
		fprintf(fout, "ATOM%7d  H   WAT A 735    %8.2f%8.2f%8.2f  1.00 1.00           N\n",
				npoint, (point[0]+offset[0]),(point[1]+offset[1]),(point[2]+offset[2]));
		npoint++;
	}
	fclose(fout);
	return true;
}

/*
 * Rotational correlation buffers shared with libfrm (coef_corr, integralr,
 * integrali, plan, vld are libfrm globals), plus the per-layer receptor SH
 * coefficient scratch space.
 */
class CorrelationBuffers
{
public:
	CorrelationBuffers(int bw, int layers): bw(bw), layers(layers)
	{
		int size = 2 * bw;
		vld = new vlDCoef( bw, 0.5 * M_PI );
		buffer_size = 2 * size * size * size;
		coef_corr = ( float * ) malloc( sizeof( float ) * buffer_size );
		sizeIntegral = bw * ( 4 * bw * bw - 1 ) / 3;
		integralr = ( float * ) malloc( sizeof( float ) * sizeIntegral );
		integrali = ( float * ) malloc( sizeof( float ) * sizeIntegral );
		plan = fftwf_plan_dft_c2r_3d( size, size, size, ( fftwf_complex * ) coef_corr, ( float * ) coef_corr, FFTW_ESTIMATE );

		ncoef = ( bw*bw + bw ) / 2;
		rcoeffs = ( float * *) malloc( sizeof( float * ) * layers );
		icoeffs = ( float * *) malloc( sizeof( float * ) * layers );
		for ( int i = 1; i < layers; i++ )
		{
			rcoeffs[i] = ( float * ) malloc( sizeof( float ) * ncoef );
			icoeffs[i] = ( float * ) malloc( sizeof( float ) * ncoef );
		}
	}

	~CorrelationBuffers()
	{
		delete vld;
		fftwf_destroy_plan(plan);
		free(coef_corr);
		free(integralr);
		free(integrali);
		for ( int i = 1; i < layers; i++ )
		{
			free(rcoeffs[i]);
			free(icoeffs[i]);
		}
		free(rcoeffs);
		free(icoeffs);
	}

	void clear_integral()
	{
		memset( integrali, 0, sizeof( float ) * sizeIntegral );
		memset( integralr, 0, sizeof( float ) * sizeIntegral );
	}

	void clear_correlation()
	{
		memset( coef_corr, 0, sizeof( float ) * buffer_size );
		for ( int j = 1; j < layers; j++ )
		{
			memset(rcoeffs[j],0, sizeof( float ) * ncoef );
			memset(icoeffs[j],0, sizeof( float ) * ncoef );
		}
	}

	float **rcoeffs, **icoeffs;

private:
	int bw, layers, buffer_size, ncoef;
	CorrelationBuffers(const CorrelationBuffers &);
	CorrelationBuffers &operator=(const CorrelationBuffers &);
};

} // namespace


// Runs one FRODOCK search: loads receptor, potentials and ligand, then scans rotations with
// spherical-harmonic correlations and translations with FFTs, and returns the best solutions.
SCollection* frodock_function(int *flag, char *message, bool verbose,int /*id*/, int /*numprocs*/, int type)
{
	PairwiseWeights weights=pairwise_weights(type);

	bool eval[NUM_POT];
	select_potentials(eval);
	bool in_all=(frodock_input.nt==-1);

	report_conventions();
	init_aminoacids(frodock_input.conv,frodock_input.nameconv);

	timer t_total;
	t_total.restart();

	/********************************************/
	//STEP 1. RECEPTOR PDB AND PAIRWISE POTENTIALS
	EVolumes *evol=new EVolumes();
	Macromolecule *recept=NULL;
	if(!load_receptor_pdb(&recept,evol,eval,verbose,message,flag))
		return NULL;
	if(recept==NULL) // the radii and the pairwise term need its coordinates
	{
		show_error("receptor PDB is required",message,flag);
		return NULL;
	}

	SoapTable soap;
	PpiResidues rec_res, lig_res;
	if (PPFF)
	{
		fprintf(stdout, "frodock> Weights SOAP %f Tobi %f\n",weights.soap,weights.tobi);
		fprintf(stdout, "frodock> Reading SOAP-potential file: %s \n",frodock_input.soap);
		if(!soap.read(frodock_input.soap))
		{
			show_error(" SOAP-potential file missing or truncated",message,flag);
			return NULL;
		}
		rec_res.build(recept);
	}

	/********************************************/
	//STEP 2. RECEPTOR POTENTIAL MAPS
	std::vector<int> extra_pot_id(frodock_input.num_pot);
	if(!load_receptor_maps(evol,eval,extra_pot_id.empty()?NULL:&extra_pot_id[0],verbose,message,flag))
		return NULL;

	/********************************************/
	//STEP 3. LIGAND
	LigandInput lig={NULL,{0,0,0},NULL,NULL};
	if(!load_ligand(lig,eval,verbose,message,flag))
		return NULL;
	if (PPFF)
		lig_res.build(lig.pdb);

	/********************************************/
	//STEP 4. LIGAND SPHERICAL REPRESENTATION
	section("Spherical Harmonic setup",verbose,0);
	SearchRadii radii=compute_radii(evol,lig.pdb,recept,lig,eval,verbose);
	if(verbose)
		fprintf(stderr,"frodock>  Precomputation of Ligand spherical representation");
	SH_Object *sh=build_ligand_sh(lig,radii,eval,extra_pot_id.empty()?NULL:&extra_pot_id[0]);
	if(verbose)
		fprintf(stderr,"frodock>  Time: %s\n",t_total.print_time());
	end_section(1,verbose);

	/********************************************/
	//STEP 5. TRANSLATIONAL POINTS OF SEARCH
	Mask *mask=NULL;
	float shift[3];
	PCollection *pc=translational_points(evol,lig.pdb,radii,lig,&mask,shift,verbose,message,flag);
	if(pc==NULL)
		return NULL;

#ifdef MPI_RELEASE
	PCollection *pc2=pc->split(numprocs,id);
	if(id==0)
	{
		if(verbose) fprintf(stderr,"frodock>    Number of points per process: %d \n",pc2->num);
	}
#endif
	end_section(1,verbose);

	/********************************************/
	//STEP 6. EXPLORING
	int max_layers=(int)radii.max_layers;
	vlSpherical **sphV2=(vlSpherical **)malloc(sizeof(vlSpherical*)*NUM_POT);
	int limit_layer_highM[NUM_POT],limit_layer_lowM[NUM_POT];
	int radius_potentials_int[NUM_POT];
	for(int i=0;i<NUM_POT; i++ )
		if(eval[i])
		{
			sphV2[i]  = new vlSpherical( frodock_input.bw, radii.max_layers );
			sphV2[i]->preComputation();
			radius_potentials_int[i]=(int)radii.potentials[i];
		}

	// peaks of one point: sp[0] score, sp[1..3] Euler angles
	float * sp[7];
	for (int i = 0; i < 7; i++ )
		sp[i] = ( float * ) malloc( sizeof( float ) * 1000 );

	CorrelationBuffers corr(frodock_input.bw,max_layers);

	vlPoint3f origin_receptor;
	evol->get_position(origin_receptor);
	SCollection *solutions;
	if(!in_all)
		solutions= new SCollection(frodock_input.np, frodock_input.nt ,frodock_input.rd,frodock_input.td, frodock_input.bw,evol->get_voxSize(),origin_receptor);
	else
		solutions= new SCollection(frodock_input.np, pc->num*frodock_input.np, frodock_input.rd,frodock_input.td, frodock_input.bw,evol->get_voxSize(),origin_receptor);
	solutions->Lorigin[0]=lig.original_center[0];
	solutions->Lorigin[1]=lig.original_center[1];
	solutions->Lorigin[2]=lig.original_center[2];

	spherical_point *sps;
	int num_sps=pre_volumetric_sampling(frodock_input.bw,max_layers,frodock_input.lw / evol->get_voxSize(),&sps);

#ifdef MPI_RELEASE
	delete pc;
	pc=pc2;
#endif

	float sX=shift[0], sY=shift[1], sZ=shift[2];
	fprintf(stderr,"frodock>   Map  shift: %f %f %f size\nfrodock>\n",sX,sY,sZ);

	if (frodock_input.maskf) {
		float offset[3]={origin_receptor.x()-sX, origin_receptor.y()-sY, origin_receptor.z()-sZ};
		if(!write_search_space(pc,offset))
		{
			show_error("Fail to open search.pdb",message,flag);
			return NULL;
		}
	}

	PairwiseScorer *scorer = PPFF ? new PairwiseScorer(rec_res,lig_res,soap,weights) : NULL;

	int npoint=0;
	Tcoor point;
	while(pc->return_point(npoint,point)==1)
	{
		point[0]-=sX;
		point[1]-=sY;
		point[2]-=sZ;

#ifndef MPI_RELEASE
		fprintf(stdout,"frodock> Searching %6.2f                                    \r", 100.0*npoint/pc->num);
#endif

		bool newSolutions=false;
		corr.clear_integral();
		for(int i=0;i<NUM_POT; i++ )
			if(eval[i])
				sphV2[i]->clear();

		sphV2 = volumetric_samplingN2( evol->vol_lo,eval, limit_layer_highM, limit_layer_lowM, frodock_input.bw,
				radius_potentials_int, point[0], point[1], point[2],  sphV2, sps,num_sps);

		//Integral of each potential: receptor SH around the point x ligand SH
		for (int i = 0; i < NUM_POT; i++ )
		{
			if (!eval[i])
				continue;
			corr.clear_correlation();
			if ( limit_layer_highM[i] > 0 )
			{
				createIntegral( integrali, integralr, sphV2[i], corr.rcoeffs, corr.icoeffs, frodock_input.bw, limit_layer_highM[i],
						limit_layer_lowM[i], frodock_input.lw, sh->SH_layerr[i],sh->SH_layeri[i], sh->radius_layer[i] );
				newSolutions=true;
			}
		}

		//Rotational correlation and peak extraction
		if ( newSolutions )
		{
			fourier_corr( frodock_input.bw, integralr, integrali, vld, coef_corr );
			fftwf_execute( plan );

			int npeaks = best_angles_wI( coef_corr, frodock_input.bw, 2 * frodock_input.bw, frodock_input.rd * 1.0,
					sp, 1, frodock_input.np );

			if(!in_all) //limited list of solutions
				solutions->insert(coef_corr,point);
			else if (PPFF) //rescore the peaks with the pairwise potentials
			{
				float o[3]={point[0]+origin_receptor.x(), point[1]+origin_receptor.y(), point[2]+origin_receptor.z()};
				for (int i = 0; i < npeaks; i++ ) {
					float m[3][3];
					euler_matrix(sp[1][i],sp[2][i],sp[3][i],m);
					sp[0][i] -= scorer->energy(m,o);
				}
				solutions->insert_all2(sp,point,npeaks, 0);
			}
			else
				solutions->insert_all(coef_corr,point,0);
		}

		npoint++;
	}//Translational exploration

	if(verbose)
	{
		fprintf(stdout,"\nfrodock> Number of solutions: %d \n",solutions->totalPeaks);
		fprintf(stdout,"frodock> Total time: %s\nfrodock>\n",t_total.print_time());
	}

	/**************************FREE MEMORY*******************/
	delete scorer;
	delete recept;
	delete lig.pdb;
	delete evol;
	delete lig.acc;
	delete lig.sol;
	delete sh;
	delete mask;
	delete pc;
	free(sps);
	for(int i=0;i<NUM_POT; i++ )
		if(eval[i])
		{
			sphV2[i]->free_preComputation();
			delete sphV2[i];
		}
	free(sphV2);
	for (int i = 0; i < 7; i++ )
		free(sp[i]);

	*flag=1;
	return solutions;
}


void section(string text,bool show,int /*deep*/)
{
	if(show)
		cout << "frodock> "<< text << endl;
}

// Reports an error and leaves it in message (NAMESIZE bytes) for the caller.
void show_error(string text,char *message,int *flag)
{
	snprintf(message,NAMESIZE,"%s",text.c_str());
	cout << "frodock> Error: "<< text << endl;
	*flag=0;
}

void end_section(int deep,bool show)
{
	if(show)
		for(int i=0;i<deep;i++)
			cout << "frodock>" << endl;
}
