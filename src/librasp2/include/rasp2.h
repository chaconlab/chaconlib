/*
 * rasp2.h
 *
 *  Created on: Jun 29, 2018
 *      Author: mon
 */

#ifndef INCLUDE_RASP2_H_
#define INCLUDE_RASP2_H_

#include "cld.h"
#include <libpdb/include/Macromolecule.h>
#include <libpdb/include/pdbIter.h>

// Interface between SBG's "Macromolecule" (ours) and RASP's "CLD object" (Zhichao Miao)
// Converts the "protein" Macromolecule into a new CLD object, inserting dummy residues in the loop region:
// ("loop_seq") between "start" and "end" residues (PDB indexed)
//  protein  --> Macromolecule
//  mut      --> Sequence string (lowercase-->no-repacking, upercase-->yes-repacking)
//  loop_seq --> (OUTPUT) Uppercase loop sequence (including anchors, they will not be used)
//  start    --> N-t anchor residue index? (Check)
//  end      --> C-t anchor residue index? (Check)
//  chain    --> Chain-ID of the selected loop
CLD *macromol2rasp(Macromolecule *protein, string &mut, char *loop_seq, int start, int end, char chain);

// Dump PDB data from RASP's CLD object
void dump_rasp(CLD *rasp);

// Update coordinates of atoms ("co") between "start" and "end" residues (RASP indexed).
void co2rasp(double **co, CLD *rasp, int start, int end);

// Insert the "n"-th NCAC coordinates from a Macromolecule iterator into a RASP (CLD) object from "anchorNt" index position (memory safe)
// "anchorNt" is the N-terminal anchor according to RASP numeration
void loop2rasp(pdbIter *iter_molec, int n, CLD *rasp, int anchorNt);

// Mon's routine to append the "index" loop [start,end] from some RASP's "CLD" object into a Multi-PDB file.
void append_mdl(char *file, CLD *rasp, int index, int start, int end);

// Rebuild Oxygen atom in residues selected for repacking via "Oss"
void rebuildO(CLD *rasp);

// Erase Side-Chains of residues selected for repacking via "Oss"
void eraseSC(CLD *rasp);


#endif /* INCLUDE_RASP2_H_ */
