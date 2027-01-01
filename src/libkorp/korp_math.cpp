/*
 * korp_math.cpp
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */

#include "korp_math.h"


// BASIC VECTOR ALGEBRA in 3D
// --------------------------------------------------------------------------------------------------------------------------------------
//
float dist3D(float *a, float *b)
{
	return sqrtf( powf(a[0]-b[0],2) + powf(a[1]-b[1],2) + powf(a[2]-b[2],2) );
}

float norm3D(float *a)
{
	return sqrtf( powf(a[0],2) + powf(a[1],2) + powf(a[2],2) );
}

float *normalize3D(float *a)
{
	float d = sqrtf( powf(a[0],2) + powf(a[1],2) + powf(a[2],2) );
	a[0] /= d;
	a[1] /= d;
	a[2] /= d;
	return a;
}

float *sum3D(float *a, float *b, float *c)
{
	c[0] = a[0] + b[0];
	c[1] = a[1] + b[1];
	c[2] = a[2] + b[2];
	return c;
}

float *diff3D(float *a, float *b, float *c)
{
	c[0] = a[0] - b[0];
	c[1] = a[1] - b[1];
	c[2] = a[2] - b[2];
	return c;
}
// Multiply a 3D vector "a" by one scalar "m"
void mult3D(float *a, float m)
{
	a[0] *= m;
	a[1] *= m;
	a[2] *= m;
}

float *cross3D(float *a, float *b, float *c)
{
	c[0] = a[1]*b[2]-a[2]*b[1];
	c[1] = a[2]*b[0]-a[0]*b[2];
	c[2] = a[0]*b[1]-a[1]*b[0];
	return c;
}

// "Negative" cross-product (a = -a) (Useful for KORP's frames2ic function)
float *cross3DN(float *a, float *b, float *c)
{
	c[0] = -a[1]*b[2]+a[2]*b[1];
	c[1] = -a[2]*b[0]+a[0]*b[2];
	c[2] = -a[0]*b[1]+a[1]*b[0];
	return c;
}

float dot3D(float *a, float *b)
{
	return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
// Compute the angle between two 3D vectors (in radians)
float ang3D(float *a, float *b)
{
	float c = dot3D(a,b)/(norm3D(a)*norm3D(b));
	// Required to prevent Bug due to numerical instability
	if(c > 1.0)
		c = 1.0;
	if(c < -1.0)
		c = -1.0;
	return acosf( c );
}
// Project one 3D vector "a" into another "b"
float *proj3D(float *a, float *b, float *c)
{
	c[0] = b[0];
	c[1] = b[1];
	c[2] = b[2];
	normalize3D(c);
	mult3D(c,dot3D(a,c));
	return c;
}

// Computes the dihedral angle (in radians) formed by three consecutive 3D unit vectors.
float dihedral3Dunit(float *ua, float *ub, float *uc)
{
//	Tcoor v1,v2,v3; // dummy vectors
	float v1[3],v2[3],v3[3]; // dummy vectors

	cross3D(ua,ub,v1);
	cross3D(ub,uc,v2);
	cross3D(v1,ub,v3);

	return atan2( dot3D(v3,v2), dot3D(v1,v2) );
}

// Computes the dihedral angle (in radians) formed by three consecutive 3D unit vectors.
// Using "Negative" cross-product (a = -a) (Useful for KORP's frames2ic function)
float dihedral3DunitN(float *ua, float *ub, float *uc)
{
//	Tcoor v1,v2,v3; // dummy vectors
	float v1[3],v2[3],v3[3]; // dummy vectors

	cross3DN(ua,ub,v1); // "Negative" version because three consecutive 3D unit vectors
	cross3D(ub,uc,v2);
	cross3D(v1,ub,v3);

	return atan2( dot3D(v3,v2), dot3D(v1,v2) );
}

// Compute the volume of a sphere
float sphereVol( float r )
{
	return (4/3)*M_PI*powf(r,3);
}

// Compute the average of a float array "data" of "ndata" elements
float average(float *data, int ndata)
{
	double dummy = 0.0;
	for(int i=0; i<ndata; i++)
		dummy += data[i];
	dummy /= ndata;
	return (float)dummy;
}
float average(int *data, int ndata)
{
	double dummy = 0.0;
	for(int i=0; i<ndata; i++)
		dummy += data[i];
	dummy /= ndata;
	return (float)dummy;
}

// Compute the sigma of a float array "data" of "ndata" elements. Optionally, the average can be provided if already known.
float sigma(float *data, int ndata, float avg)
{
	double dummy = 0.0;
	if(avg == 0.0)
		avg = average(data,ndata);
	for(int i=0; i<ndata; i++)
		dummy += pow(data[i]-avg,2);
	dummy /= ndata;
	return (float)sqrt(dummy);
}
float sigma(int *data, int ndata, float avg)
{
	double dummy = 0.0;
	if(avg == 0.0)
		avg = average(data,ndata);
	for(int i=0; i<ndata; i++)
		dummy += pow(data[i]-avg,2);
	dummy /= ndata;
	return (float)sqrt(dummy);
}

// Compute the Pearson's correlation coefficient applied to a sample ("r" factor)
float corrPearson(float *x, float *y, int n)
{
	float ax = average(x,n);
	float ay = average(y,n);
	float sx = sigma(x,n,ax);
	float sy = sigma(y,n,ay);

	double r = 0.0;
	for(int i=0; i<n; i++)
		r += (x[i]-ax)*(y[i]-ay);
	r /= n;

	return (float) (r/(sx*sy));
}

