/*
 * rasp.h
 *
 *  Created on: Oct 6, 2014
 *      Author: mon
 */

#ifndef RASP_H_
#define RASP_H_

/**********************************************************
Copyright(c)2013, IBMC, CNRS
All rights reserved.
NAME:		rasp.h
ABSTRACT:
DATE:		Mon Aug 25 20:45:08 2014
Usage:
VERSION: 	0.01
AUTHOR: 	Miao Zhichao
CONTACT: 	chichaumiau AT gmail DOT com
NOTICE: This is free software and the source code is freely
available. You are free to redistribute or modify under the
conditions that (1) this notice is not removed or modified
in any way and (2) any modified versions of the program are
also available for free.
		** Absolutely no Warranty **
***********************************************************/

#include <vector>
#include <string>
#include <cstring>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <sys/time.h>
#include <libpdb/include/Macromolecule.h>
#include <libpdb/include/pdbIter.h>

using namespace std;

struct ratom
{
	vector<float> xyz;
	string resname;
	string name;
	char chainid;
	int rsn;
};
struct rresi
{
	vector<ratom> atoms;
	string name;
	char chainid;
};
struct rchain
{
	vector<rresi> residues;
	char name;
};
struct rmodel
{
	vector<rchain> chains;
};

//mdlin: input PDB structure
//mdlout: output PDB structure
//mut: Mutation sequence, similar as mutation sequence in -s option of RASP.
//     sequence should be the same length as the PDB structure.
//		Residues do not need to predict side-chain should be lower case.
//		upper case residues are predicted.
//		residues with side-chain defects are predicted.
//Rotamer library file (bbdep11.bin) should be in the current directory
float rasp(rmodel& mdlin,rmodel& mdlout,string& mut);

// Mon's destructor for "rmodel"
void destroy_rmodel(rmodel &mdl);

void read_pdb(char *f,rmodel &mdl,string &mut);

void print_mdl(rmodel &mdl);
void write_mdl(char *file,rmodel& mdl);
// Mon's routine to append a segment [start,end] of some "rmodel" into a Multi-PDB file
void append_mdl(char *file, rmodel &mdl, int index, int start, int end);

// Interface between our "Macromolecule" and RASP's "rmodel" (Zhichao Miao)
void macromolecule2rasp(Macromolecule *protein, rmodel &rasp_model, string &mut);

// Mon's interface between our "Macromolecule" and RASP's "rmodel" (Zhichao Miao)
// This overloaded function inserts the sequence of the loop ("loop_seq") between "start" and "end" residues (PDB indexed)
// Known bugs:
//  1. MSE not allowed (it seems that SE atom can't be considered in RASP), use MET instead (SE-->SD)
void macromolecule2rasp(Macromolecule *protein, rmodel &rasp_model, string &mut, char *loop_seq, int start, int end);

// Update coordinates of atoms ("co") between "start" and "end" residues (RASP indexed)
void co2rasp(double **co, rmodel &mdl, int start, int end);

#endif /* RASP_H_ */
