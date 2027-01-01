/*
 * quicksort.h
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */

#ifndef QUICKSORT_H_
#define QUICKSORT_H_


// Required by "quicksort"
#define swap(a,b,t) ((t)=(a),(a)=(b),(b)=(t))
// Quick-sort recursive routine to everything in between `low' <-> `high'
void quicksort(float **arr, int low, int high);
// Quick-sort recursive routine to everything in between `low' <-> `high'
// ind --> outputs the corresponding array of sorted indices for easy sorted access to other related arrays (it must be initialized with: 0,1,2,...)
void quicksort(float **arr, int low, int high, int *ind);


#endif /* QUICKSORT_H_ */
