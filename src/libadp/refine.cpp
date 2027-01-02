/*
 * refine.cpp
 *
 * Off-lattice refinement scores of ADP_EM, from adpem's opt.h (one structure) and
 * adpem_opt (several structures).
 *
 *  Created on: Jul 5, 2017
 *      Author: pablo
 */

#include <math.h>

#include "libadp/include/adp_refine.h"

//Kernel Laplaciano
float adp_laplacian[27] =
{
		0.0, 0.0, 0.0, 0.0, 1.0 / 12.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0 / 12.0, 0.0, 1.0 / 12.0, -6.0 / 12.0, 1.0 / 12.0, 0.0,
		1.0 / 12.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0 / 12.0, 0.0, 0.0, 0.0, 0.0
};

// Voxels of the simulated map that count in the correlation
struct occupied { static bool test(double v) { return v>1E-15; } }; // density
struct nonzero  { static bool test(double v) { return v!=0; } };    // Laplacian: any sign

// Correlation of two maps over the voxels of the second one selected by Mask
template <class Mask>
static double masked_correlation(vlVolume *vol, vlVolume *vol2, unsigned dim_vol)
{
	float *container_vol  = (float *) vol->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	float *container_vol2 = (float *) vol2->getVoxelVoidPtr(vlPoint3ui(0,0,0));

	double average1=0, average2=0, sigma1, sigma2, aux1, aux2;
	double sum1=0, sum2=0, counts=0, corrTotal=0;

	for(long unsigned i=0;i<dim_vol;i++) {
		aux2=*(container_vol2+i);
		if (Mask::test(aux2))
		{
			aux1=*(container_vol+i);
			average1+=aux1;
			average2+=aux2;
			sum1+=aux1*aux1;
			sum2+=aux2*aux2;
			counts+=1.0;
		}
	}
	average1/=counts;
	average2/=counts;
	sigma1= sum1/counts-average1*average1;
	sigma2= sum2/counts-average2*average2;
	for(long unsigned i=0;i<dim_vol;i++) {
		aux2=*(container_vol2+i);
		if (Mask::test(aux2))
			corrTotal+= (aux2-average2)*(*(container_vol+i)-average1);
	}
	corrTotal/=(sqrt(sigma1)*sqrt(sigma2)*counts);

	return corrTotal;
}

// ---------------------------------------------------------------------------
// One structure
// ---------------------------------------------------------------------------

// Projects the atoms, moved by sol+x, on the empty map d->dump
static void project_atoms(adp_fit *d, const double *x)
{
	double currx,curry,currz,newPosx,newPosy,newPosz,ux,uy,uz, sx,sy,sz;

	d->vol2->clear(0.0);
	d->dump->clear(0.0);

	ux=d->vol->units().x();
	uy=d->vol->units().y();
	uz=d->vol->units().z();

	EulerRot rot(( 2 * M_PI )-(x[2]+d->sol[2]),( 2 * M_PI )-(x[1]+d->sol[1]),( 2 * M_PI )-(x[0]+d->sol[0]));

	sx=x[3]+d->sol[3];
	sy=x[4]+d->sol[4];
	sz=x[5]+d->sol[5];

	for (int j=0;j<d->num_atoms;j++)
	{
		currx=d->coorde[j*3];
		curry=d->coorde[j*3+1];
		currz=d->coorde[j*3+2];

		newPosx= (currx *rot.matrix[0][0] + curry*rot.matrix[0][1] + currz*rot.matrix[0][2])/ux+sx;
		newPosy= (currx *rot.matrix[1][0] + curry*rot.matrix[1][1] + currz*rot.matrix[1][2])/uy+sy;
		newPosz= (currx *rot.matrix[2][0] + curry*rot.matrix[2][1] + currz*rot.matrix[2][2])/uz+sz;

		d->dump->interpolateVoxel(vlPoint3f(newPosx,newPosy,newPosz), d->Ne[j]);
	}
}

double fit_CC(unsigned /*n*/, const double *x, double */*grad*/, void *data)
{
	adp_fit *d = (adp_fit *) data;

	project_atoms(d, x);
	FOPS::convoluteK_nopad ( d->dump, d->vol2, d->kernel, d->dim_vox, false);

	return masked_correlation<occupied>(d->vol, d->vol2, d->dim_vol);
}

double fit_LCC(unsigned /*n*/, const double *x, double */*grad*/, void *data)
{
	adp_fit *d = (adp_fit *) data;

	project_atoms(d, x);
	d->vol2=FOPS::convoluteK_nopad ( d->dump, d->vol2, d->kernel, d->dim_vox, false);
	d->dump=FOPS::convoluteK_nopad ( d->vol2, d->dump,  adp_laplacian, 3 ,false);

	return masked_correlation<nonzero>(d->vol, d->dump, d->dim_vol);
}

// ---------------------------------------------------------------------------
// Several structures
// ---------------------------------------------------------------------------

// Projects the atoms of every structure, moved by x, on top of what d->dump holds
static void project_atoms(adp_multifit *d, int num_pdb, const double *x)
{
	double currx,curry,currz,newPosx,newPosy,newPosz,ux,uy,uz, sx,sy,sz;

	ux=d->vol->units().x();
	uy=d->vol->units().y();
	uz=d->vol->units().z();

	for(int i=0;i<num_pdb;i++) {

		EulerRot rot(x[6*i],x[(6*i)+1],x[(6*i)+2]);

		sx=x[(6*i)+3]+d->oldPosition[i]->geometricCenter[0]- d->pos.x();
		sy=x[(6*i)+4]+d->oldPosition[i]->geometricCenter[1]- d->pos.y();
		sz=x[(6*i)+5]+d->oldPosition[i]->geometricCenter[2]- d->pos.z();

		for (int j=0;j<d->num_atoms[i];j++)
		{
			currx=d->coorde[i][j*3];
			curry=d->coorde[i][j*3+1];
			currz=d->coorde[i][j*3+2];

			newPosx= (currx *rot.matrix[0][0] + curry*rot.matrix[0][1] + currz*rot.matrix[0][2]+sx)/ux;
			newPosy= (currx *rot.matrix[1][0] + curry*rot.matrix[1][1] + currz*rot.matrix[1][2]+sy)/uy;
			newPosz= (currx *rot.matrix[2][0] + curry*rot.matrix[2][1] + currz*rot.matrix[2][2]+sz)/uz;

			d->dump->interpolateVoxel(vlPoint3f(newPosx,newPosy,newPosz), d->Ne[i][j]);
		}
	}
}

double multifit_CC(unsigned n, const double *x, double */*grad*/, void *data)
{
	adp_multifit *d = (adp_multifit *) data;

	d->dump->clear(0.0);
	project_atoms(d, n/6, x);
	FOPS::convoluteK_nopad ( d->dump, d->vol2, d->kernel, d->dim_vox, false);

	// the fixed structures are added to the filtered map
	float *container_vol= (float *) d->vol2->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	float *container_vol2= (float *) d->fixed->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	for(long unsigned ii=0;ii<d->dim_vol;ii++)
		*(container_vol+ii)+=*(container_vol2+ii);

	return -1.0*masked_correlation<occupied>(d->vol, d->vol2, d->dim_vol);
}

double multifit_LCC(unsigned n, const double *x, double */*grad*/, void *data)
{
	adp_multifit *d = (adp_multifit *) data;

	// here the fixed structures are the starting content of the projection
	d->vol2->clear(0.0);
	float *container_vol= (float *) d->dump->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	float *container_vol2= (float *) d->fixed->getVoxelVoidPtr(vlPoint3ui(0,0,0));
	for(long unsigned ii=0;ii<d->dim_vol;ii++)
		*(container_vol+ii)=*(container_vol2+ii);

	project_atoms(d, n/6, x);
	d->vol2=FOPS::convoluteK_nopad ( d->dump, d->vol2, d->kernel, d->dim_vox, false);
	d->dump=FOPS::convoluteK_nopad ( d->vol2, d->dump,  adp_laplacian, 3 ,false);

	return -1.0*masked_correlation<nonzero>(d->vol, d->dump, d->dim_vol);
}
