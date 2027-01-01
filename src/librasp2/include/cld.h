				/**********************************************************
				Copyright(c)2010, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME: 	cld.h
				ABSTRACT: 	OPTIMIZE CLASH IN THE STRUCTURE
				VERSION: 	1.42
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
#ifndef CLDH
#define CLDH

#include "sch.h"

class CLD:public SCH
{
public:	
	
	int AlevClash();	//ALLEVIATE CLASH
	~CLD();			//DESTRUCTOR	
private:		
	int FindClash();	//JUSTIFY IF ANY CLASH EXIST
	void InitRot(int site,FV2 &dtmp,FV1 &etmp);
	IV1 CshPair;		//CLASH MAP
	void BuildStruc(int site);
	void Buildsd(int site,FV3 &rtmp,FV2 &dtmp,FV1 &etmp);
	void Eself(int site,FV3 &rtmp,FV1 &ens,FV1 &etmp);
	void Solu(int site,int k,FV3 &rtmp);
	void FindSolution(int &k,FV1 &ens);
	void Epair(int site1,int site2,FV3 &rtmp1,FV3 &rtmp2,FV2 &epair);
	void FindSolution(int &a,int &b,FV1 &ens1,FV1 &ens2,FV2 &epair);
	int circ;
};

#endif
