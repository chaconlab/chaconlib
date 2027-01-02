				/**********************************************************
				Copyright(c)2010, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME:		bsc.h
				ABSTRACT:	BUILD SIDE-CHAIN ACCORDING TO BBDEP ROTAMER LIBRARY
				VERSION:	1.16
				AUTHOR:	Miao Zhichao
				DATE:		2010.05.20 Thr
				CONTACT:	chichaumiau@hotmail.com
				
				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
						** Absolutely no Warranty **
				***********************************************************/
#ifndef BSCH
#define BSCH

#define BINLIB

#include <map>
#include "pdbio.h"

// Directory of RASP.ini and of the binary rotamer library bbdep11.bin, looked up
// the first time it is needed (bsc.cpp): $RASP_DATA, the directory of the
// executable, then ../src/rasp from it. It was a path compiled in, of the author's
// machine. Stops with the list of places searched if none holds RASP.ini.
std::string rasp_data_dir();

struct Top
{
	int Cn;	//CHI NUMBER
	SV1 An;	//ATOM NAME
	IV2 Inx;	//FORMER 3 ATOM INDECES
	FV2 Dat;	//LENGTH, ANGLE & DIHEDRAL(DATA)
};

class BSC:public PDBIO
{
public:
	void GetSub();			//DEFAULT SEQUENCE
	void GetSub(char* Subfile);	//GET THE SUBSTITUTION FILE
	void GetSub(string tmp); // Mon: Set repackeable residues from string
	void GetPar();			//GET ALL PARAMETERS
//	void PhiPsi();			//CALCULATE PHI,PSI
	void Pdb2bcbn(); // Populate 4-atoms (N,CA,C,O) backbone "bcbn" (without any checking)
	void PhiPsi(); // Compute all Phi/Psi dihedral angles from "bcbn"
	void GetLib();			//GET ROTAMER LIBRARY
	void GetTop();			//GET THE TOPOLOGY FILE: SCtop
	void Build();			//BUILD ALL THE SIDE-CHAINS
	~BSC();				//DESTRUCTOR
	IV1 Oss;				//THE ORIGINAL SUBSTITUTE STATE: 0:1
	PV1 bcbn;				//BACKBONE(INCLUDING CB)
	FV4 sdcn;				//ALL POSSIBLE SIDE-CHAIN COORDINATES
	IV1 Rot;				//ROTAMER NUMBER OF EVERY RESIDUE
	FV3 chi;				//CHI DIHEDRAL
	FV2 sp;				//ROTAMER ROBABILITY
	FV1 mxp;				//MAX ROTAMER PROBABILITY WITHIN A BIN
	map<char,int> Chin;//NUMBER OF CHI FOR THE RESIDUE
	map<char,int> Rotn;//ROTAMER NUMBER OF A RESIDUE
	map<char,int> Rotl;//SKIPED LINE IN READING ROTAMER LIBRARY

protected:
	FV1 phi,psi;			//PHI/PSI
	//READ IN PARAMETERS
	float DCUT;				//DISTANCE THRESHOLD
	float ECUT;				//COLLISION ENERGY THRESHOLD
	float EPRMIN;			//MINIMUM ENERGY TO FORM AN EDGE IN THE GRAPH
	float COMBCUT;			//COMBINATORIAL THRESHOLD
	int BICNUM;				//NUMBER OF RESIDUE IN A BI-CONNECTED COMPONENT
	map<char,float> Klib;		//WEIGHT OF Elib
	float DHBCUT;
	FV1 tt1,tt2;
	map<char,Top> SCtop;		//SIDE-CHAIN TOPOLOGY
private:
	int BackBone(int site);		//BUILD BACKBONE
	void SideChain(int site,int rot,FV2& rxyz);//BUILD SIDE-CHAIN
	//READ IN PARAMETERS
	float DTOP;				//MAX PROBABILITY ACCUMULATION
};

#endif
