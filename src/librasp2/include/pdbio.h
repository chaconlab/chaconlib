				/**********************************************************
				Copyright(c)2009, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME:		pdbio.h
				ABSTRACT:	PDB FILE INPUT AND OUTPUT
				VERSION:	1.03
				AUTHOR:	Miao Zhichao
				DATE:		2010.09.04 Sat
				CONTACT:	chichaumiau@hotmail.com

				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
						** Absolutely no Warranty **
				***********************************************************/
#ifndef PDBIOH
#define PDBIOH

#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <vector>
#include <string>
#include <cstdio>

typedef float REAL;
typedef std::vector<REAL> FV1;
typedef std::vector<FV1> FV2;
typedef std::vector<FV2> FV3;
typedef std::vector<FV3> FV4;
typedef std::vector<int> IV1;
typedef std::vector<IV1> IV2;
typedef std::vector<IV2> IV3;
typedef std::vector<IV3> IV4;
typedef std::vector<std::string> SV1;
typedef std::vector<SV1> SV2;

//::::::CONSTANT DECLARATION:::::://
const REAL MAXR=1.0e15;					//MAX REFERENCE
const REAL EXTRA=1.0e-15;					//MIN REFERENCE
const REAL BREAKDIST=2.0;					//DISTANCE FOR BREAKING A BOND
//const REAL PI=3.1415926535897932384626433832795028841971693993751;//PI
//const REAL PI=3.141592653589793238462; //PI
//const REAL deg2rad=PI/180.0;				//CONVERT DEGREE TO RAD
// const REAL deg2rad=3.1415926535897932384626433832795028841971693993751/180.0e0;				//CONVERT DEGREE TO RAD
//const REAL rad2deg=57.29577951308232087721;		//CONVERT RAD TO DEGREE

#define deg2rad 3.141592653589793238462/180.0				//CONVERT DEGREE TO RAD
#define rad2deg 57.29577951308232087721		//CONVERT RAD TO DEGREE


REAL Distance(FV1 &p1,FV1 &p2);

REAL dot(FV1 &v1,FV1 &v2);

REAL Vangle(FV1 &v1,FV1 &v2);

void Vsubtract(FV1 &v1,FV1 &v2,FV1 &v3);

REAL Angle(FV1 &p1,FV1 &p2,FV1 &p3);

void cross(FV1 &v1,FV1 &v2,FV1 &v3);

void Vadd(FV1 &v1,FV1 &v2,FV1 &v3);

//(*)The vector may be 0 vector
REAL Vmod(FV1 &v);

bool Vnorm(FV1 &v);

REAL Sign(REAL val);

REAL Dihedral(FV1 &p1,FV1 &p2,FV1 &p3,FV1 &p4);

//(*)Three points may be in a line
void MatrixVector(FV2 &mtr,FV1 &vec,FV1 &cc);

bool Int2cart(FV1 &p1,FV1 &p2,FV1 &p3,FV1 &p,FV1 &p4);

REAL Cosangle(FV1& p1,FV1& p2,FV1& p3,FV1& p4);

using namespace std;

char three21(std::string aa3);

void one23(char aa1,std::string &aa3);

struct PDBresidue
{
	string Rn;		//RESIDUE NAME 18-20
	char Ci;		//CHAIN IDENTIFIER 22
	int Rsn;		//RESIDUE SEQ. NO. 23-26
	char Ins;		//CODE FOR INSERTION 27
	SV1 An;			//ATOM NAME 13-16
	FV2 xyz;		//ORTHOGONAL A COORDINATES 31-38;39-46;47-54
	string At;		//ATOM TYPE
};

typedef vector<PDBresidue> PV1;
typedef vector<vector<PDBresidue> > PV2;

class PDBIO
{
public:
	void PDBin(char* PDBfile);	//READ IN PDB STRUCTURE
	void PDBout(char* PDBfile){OutPDB(Pdb,PDBfile);};	//OUTPUT A PDB FILE
	~PDBIO();			//DESTRUCTOR
	PV1 Pdb;	//THE ORIGINAL PDB INFORMATION (Mon: this must be public for easy use)
	int Nor;	//NUMBER OF RESIDUE (Mon: this must be public for easy use)
protected:
	void GetSeq();		//GET SEQUENCE FROM A PDB
	string seq;	//SEQUENCE OF A PDB
private:
	void OutPDB(PV1 &pdb,char* PDBfile);//OUTPUT PDB TO A FILE
};

#endif
