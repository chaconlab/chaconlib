#ifndef GUARD_own_io_h
#define GUARD_own_io_h

//own_io.h
#include <iostream>
#include <cstdlib>
#include <cstring>
#include "libpdb/include/Macromolecule.h"
#include "libpdb/include/pdbIter.h"
#include "libpdb/include/Fragment.h"

using namespace std;



void pointeralloc(double ***,int, int);
void freepointer(double **,int);

/*message output*/
void show3(const char *,
		   const char *,
		   double **,
		   int);

void show3(const char *,
		   const char *,
		   double *,
		   double *,
		   double *,
		   int);

void show1(const char *,
		   const char *,
		   double *,
		   int);

void show1(const char *,
		   const char *,
		   int *,
		   int);

void show1(const char *,
		   int);

void show1(const char *,
		   double);

void message(const char *,
		     int);

//void indicator(char *text,
//			   int index,


#endif /* OWN_IO_H_ */

/*===============================================================================
 * own_io.h
 *
 *  Created on: Dec 7, 2010
 *      Author: Pieter Chys
 *===============================================================================
 */
