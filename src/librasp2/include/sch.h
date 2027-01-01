/**********************************************************
				Copyright(c)2009, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME: 	sch.h
				ABSTRACT: 	SEARCH ALGORITHM
				VERSION: 	1.30
				AUTHOR: 	Miao Zhichao
				DATE:		2010.07.29 Thr
				CONTACT: 	chichaumiau@hotmail.com

				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
 ** Absolutely no Warranty **
 ***********************************************************/
#ifndef SCHH
#define SCHH

#include <set>
#include <stack>
#include <cstring>
#include <ctime>
#include <algorithm>
#include "ec.h"

#define HEATBATH

const float EDEEMIN=0.;	//MINIMUM ENERGY DIFFERENCE IN DEE

struct Bcon
{	
	IV1 Rsnv;		//RESIDUE SEQ NUMBERS OF A BICONN
	map<int,IV1> path;//THE SOLVATIONS OF THE BICONN
};

template <class Elem>		//INCREASE ORDER
class RankInc{
public:
	RankInc(int &a,Elem b):Int(a),Ele(b){}
	int Int;
	Elem Ele;
	bool operator < (const RankInc &m)const {
		return Ele<m.Ele;
	}
};

template <class Elem>		//INCREASE ORDER ACCORDING TO THE SIZE
class RankSizeInc{
public:
	RankSizeInc(int &a,Elem b):Int(a),Ele(b){}
	int Int;
	Elem Ele;
	bool operator < (const RankSizeInc &m)const {
		return Ele.size()<m.Ele.size();
	}
};

class SCH:public PEC
{
public:

	void Search();				//USE DEE TO  ELIMINATE FALSE ROTAMERS
	void ChiOut(char* Chifile);		//OUTPUT THE FINAL SELECTED CHI ANGLES
	bool DEEsearch(IV1& pos);		//GET THE RESULT AFTER DEE
	void Forest();				//DIVIDE FOREST INTO TREES
	~SCH();					//DESTRUCTOR

private:

	int SimpleGoldstein(IV1& pos);	//SIMPLE GOLDSTEIN DEE

	void TreeSearch();				//SEARCH A TREE
	void SortBiconn(IV1& Site,IV2& Rotamer);	//SORT A BI-CONNECTED COMPONENT
	void LeafSearch(IV1& Site,map<int,IV1>& pathtmp);//SEARCH A LEAF
	void RootSearch(IV1& Site);			//SEARCH THE ROOT
	float Bound(int depth,IV1& Site,IV2& Rotamer);//CALCULATE BOUNDING ENERGY
	int BnB(int depth,float& Emin,float& Eref,IV1& path,IV1& ptmp,IV1& Site,IV2& Rotamer,FV1& Ebd);
	//BRANCH-BOUND ALGORITHM TO FIND THE GMEC
	void ART(int u,int v,IV1& gp,IV2& Ctab);	//DFS TO FIND BI-CONNECTED COMPONENT
	void Backtrack(int site,int rot);		//ITERATE TO GET THE GMEC
	void Pick(int site,int rot);			//PICK ROTAMERS ACCORDING TO "id"	
	void MCpath(int depth,float& Emin,IV1& path,IV1& Site,IV2& Rotamer);//HEAT-BATH SEARCH
	IV1 rest;			//UNFIXED RESIDUES
	IV1 DFN;			//DFN
	IV1 Ell;			//L
	IV1 Occ;			//Occourence
	int Num;			//Num
	stack<int> Edg;		//EdgeStack
	set<int> Node;		//NodeSet
	vector<set<int> > Bicon;	//ALL THE BICONN
	vector<Bcon> Bcnr;		//ALL THE BICONN RESULTS
};

bool MC(float &bfac);

bool HeatBath(float &bfac);

bool HeatBathMC(float &bfac);

#endif
