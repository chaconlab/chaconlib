/*
 * korp_math.h
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */

#ifndef KORP_MATH_H_
#define KORP_MATH_H_

#include <math.h>

// BASIC VECTOR ALGEBRA in 3D
// --------------------------------------------------------------------------------------------------------------------------------------
//
float dist3D(float *a, float *b);
float norm3D(float *a);
float *normalize3D(float *a);
float *sum3D(float *a, float *b, float *c);
float *diff3D(float *a, float *b, float *c);
void mult3D(float *a, float m); // Multiply a 3D vector "a" by one scalar "m"
float dot3D(float *a, float *b);
float *cross3D(float *a, float *b, float *c);
// "Negative" cross-product (a = -a) (Useful for KORP's frames2ic function)
float *cross3DN(float *a, float *b, float *c);
float ang3D(float *a, float *b);
float *proj3D(float *a, float *b, float *c); // Project one 3D vector "a" into another "b"
float dihedral3Dunit(float *ua, float *ub, float *uc); // Computes the dihedral angle (in radians) formed by three consecutive 3D unit vectors.
// Computes the dihedral angle (in radians) formed by three consecutive 3D unit vectors.
// Using "Negative" cross-product (a = -a) (Useful for KORP's frames2ic function)
float dihedral3DunitN(float *ua, float *ub, float *uc);
float sphereVol( float r ); // Compute the volume of a sphere
// Compute the average of a float array "data" of "ndata" elements
float average(float *data, int ndata);
float average(int *data, int ndata);
// Compute the sigma of a float array "data" of "ndata" elements. Optionally, the average can be provided if already known.
float sigma(float *data, int ndata, float avg=0.0);
float sigma(int *data, int ndata, float avg=0.0);
// Compute the Pearson's correlation coefficient applied to a sample ("r" factor)
float corrPearson(float *x, float *y, int n);




#endif /* KORP_MATH_H_ */
