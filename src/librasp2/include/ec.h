				/**********************************************************
				Copyright(c)2010, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME: 	pec.h
				ABSTRACT: 	PAIR-WISE ENERGY CALCUATION
				VERSION: 	1.25
				AUTHOR: 	Miao Zhichao
				DATE:		2010.09.06 Mon
				CONTACT: 	chichaumiau@hotmail.com
				
				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
						** Absolutely no Warranty **
				***********************************************************/
#ifndef PECH
#define PECH

#include "bsc.h"

#define HBOND

struct FRMresidue
{
	char At;
	FV1 xyz;
	FV1 vdw;
};

void Transpose(float **&tab,int i,int j);//TRANSPOSE A MATRIX

class SEC:public BSC
{
public:	
	void SelfEnergy();	//SELF ENERGY CALCUATE
	void FRMin(char* FRMfile);//READ IN FRAME FILE
	~SEC();			//DESTRUCTOR	
protected:		
	IV1 id;			//THE PICKED ROTAMERS
	FV2 EnS;			//SELF ENERGY TABLE
	IV2 ContPair;		//CONTACT MAP
	FV2 rad,wdp;		//vdW PARAMETER
	IV2 typ;			//vdW TYPE
	float vtype(int a,int b,float aij);	//TYPE OF vdW INTERACTION
	float VdWEnergy(float ddash,float eij);//vdW ENERGY CALCUATE
	
	int ptype(char a,char b);	//POLAR TYPE
	float Epolar(int site1,int site2,int rot1,int rot2,int tp,float dist);//POLAR ENERGY
	float Ehb(FV1 &bxyz,FV1 &dxyz,FV1 &oxyz,FV1 &cxyz,FV1& tt);//HYDROGEN BONDING ENERGY
	map<char,float> Cbds;
private:	
	void GetVdw();			//INITIALIZE vdW PARAMETERS
	void CntMapRes();			//CONTACT MAP OF ALL RESIDUES
	void EnergySB(int site,FV1 &ener);	//CALCULATE Esb, SIDE-CHAIN WITH BACKBONE
	void EnergyFX(int site,FV1 &ener);	//CALCULATE Efixed, SIDE-CHAIN WITH FIXED SIDE-CHAIN
	float LibEnergy(int site,int rot);	//PROBABILITY TERM
	vector<FRMresidue> Frm;	//Frame for ligand
	int EnergyFR();
};

class PEC:public SEC
{
public:
	void PairEnergy();	//ALL PAIR-WISE ENERGY CALCUATE
	~PEC();			//DESTRUCTOR
protected:		
	float** **EnP;		//PAIR-WISE ENERGY TABLE
private:
	bool EnergyPR(int site1,int site2,float **&tab);//PAIR-WISE ENERGY
};

#endif
