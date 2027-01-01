/*
 * quicksort.cpp
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */

#include "quicksort.h"

// Quick-sort recursive routine to everything in between `low' <-> `high'
void quicksort(float **arr, int low, int high)
{
	float *y; // dummy variable for swap
	float z = *arr[(low + high) / 2]; // pivot
	int i = low; // left
	int j = high; // right

	do {
		while(*arr[i] < z) // find member above
			i++;

		while(*arr[j] > z) // // find member below
			j--;

		if(i <= j) // Swap two elements
		{
            swap(arr[i],arr[j],y);
			i++;
			j--;
		}
	} while(i <= j);

	// recurse
	if(low < j)
		quicksort(arr, low, j);

	if(i < high)
		quicksort(arr, i, high);
}


// Quick-sort recursive routine to everything in between `low' <-> `high'
// ind --> outputs the corresponding array of sorted indices for easy sorted access to other related arrays (it must be initialized with: 0,1,2,...)
void quicksort(float **arr, int low, int high, int *ind)
{
	float *y; // dummy variable for swap
	int x; // dummy variable for index swap
	float z = *arr[(low + high) / 2]; // pivot
	int i = low; // left
	int j = high; // right

	do {
		while(*arr[i] < z) // find member above
			i++;

		while(*arr[j] > z) // // find member below
			j--;

		if(i <= j) // Swap two elements
		{
            swap(arr[i],arr[j],y); // swap values
            swap(ind[i],ind[j],x); // swap indices
			i++;
			j--;
		}
	} while(i <= j);

	// recurse
	if(low < j)
		quicksort(arr, low, j, ind);

	if(i < high)
		quicksort(arr, i, high, ind);
}


