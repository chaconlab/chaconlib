/*
 * adp_solutions.h
 *
 * Lists of fitting solutions of adpem. A list is ten columns, corr[column][solution]:
 * 0 correlation, 1-3 Euler angles, 4-6 translation, 7-9 angle indices.
 */

#ifndef ADP_SOLUTIONS_H_
#define ADP_SOLUTIONS_H_

#include <libpdb/include/Macromolecule.h>

/// Sorts the first "size" solutions by decreasing correlation.
void sort_solutions(float *corr[], int size);

/**
* Merges the solutions of one structure into the list shared by all the
* structures of a multiple fitting, kept sorted by correlation.
*
* @param in, sizein: solutions of the structure
* @param name, mov: its file name and centring translation
* @param out, names, centers: the shared list, with the name and translation of each entry
* @param sizeout, max_sizeout: current and maximum size of the shared list
* @return the new size of the shared list
*/
int select_best_solutions(float *in[],int sizein,char *name ,float *out[],char *names[],Tcoor *centers,Tcoor mov,
		int sizeout, int max_sizeout);

#endif
