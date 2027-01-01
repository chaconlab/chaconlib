
#include "korp_gmm.h"

// template <typename myGMM>

// Checking whether GMM covariances are (true=ok or false=Zero-covariance-component)
bool gmm_covcheck(gmm_diag gmm)
{
	for(int g=0; g<gmm.n_gaus(); g++)
		for(int d=0; d<gmm.n_dims(); d++)
			if(gmm.dcovs(d,g) <= 1.1 * MIN_COV)
			{
				fprintf(stderr,"Sorry, %d-th component of dcovs did not converge! (=%f) Try increasing nkm, nem, or ngauss!\n",d+1,gmm.dcovs(d,g));
				return false;
			}
	return true;
}
bool gmm_covcheck(gmm_full gmm)
{
	for(int g=0; g<gmm.n_gaus(); g++)
		for(int d=0; d<gmm.n_dims(); d++)
			for(int d2=0; d2<gmm.n_dims(); d2++)
				if(abs(gmm.fcovs(d,d2,g)) <= 1.1 * MIN_COV)
				{
					fprintf(stderr,"Sorry, %d,%d component of fcovs did not converge! (=%f) Try increasing nkm, nem, or ngauss!\n",d+1,d2+1,gmm.fcovs(d,d2,g));
					return false;
				}
	return true;
}

// Show all Diagonal Gaussians found in a GMM
//  gmm --> Armadillo's "fgmm_diag" object
//  f   --> File handle for fprintf output (default: stdout)
void gmm_show6D(gmm_diag gmm, FILE *f)
{
	// Sort Gaussians by ascending weight (just for visualization purposes)
	uvec sorted; // Sorted vector of indices

	// MON: this produces some error with newer Armadillo versions... watch out!
	sorted = sort_index(gmm.hefts,1); // Sort Gaussians by ascending weight

	// Showing Gaussians
	for(int i = 0; i < gmm.n_gaus(); i++)
	{
		fprintf(f,"%6d %8.6f  ", i+1, gmm.hefts[sorted[i]]);
		for(int j=0; j<gmm.n_dims(); j++)
			fprintf(f," %9.6f",gmm.means(j,sorted[i]));
		fprintf(f,"\n");
	}
}

// Show all Diagonal Gaussians found in a GMM
//  gmm --> Armadillo's "fgmm_diag" object
//  f   --> File handle for fprintf output (default: stdout)
void gmm_show6D(gmm_full gmm, FILE *f)
{
	// Sort Gaussians by ascending weight (just for visualization purposes)
	uvec sorted; // Sorted vector of indices

	// MON: this produces some error with newer Armadillo versions... watch out!
	sorted = sort_index(gmm.hefts,1); // Sort Gaussians by ascending weight

	// Showing Gaussians
	for(int i = 0; i < gmm.n_gaus(); i++)
	{
		fprintf(stdout,"%6d %8.6f  ", i+1, gmm.hefts[sorted[i]]);
		for(int j=0; j<gmm.n_dims(); j++)
			fprintf(stdout," %9.6f",gmm.means(j,sorted[i]));
		fprintf(stdout,"\n");
	}
}

// Compute the Log(P) 3D map from a Diagonal GMM (using our 3D Map structure)
//  gmm --> Input GMM
//  map --> Output map (must be pre-allocated)
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
void gmm2logP(gmm_diag gmm, float **map, float *br, mesh **ms, int nm)
{
	float rr,ta,pa;
	int a;
	vec mypoint(3); // dummy vector to retrieve log_p

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		// Distance (r)
		rr = (br[r]+br[r+1]) / 2; // Radius at cell center
		mypoint[0] = rr;

		a = 0;
		ta = ms[r]->theta[0] / 2; // set initial Theta_A
		for(int ita=0; ita < ms[r]->nring; ita++)
		{
			if(ita>0)
				ta = ms[r]->theta[ita-1] + (ms[r]->theta[ita]-ms[r]->theta[ita-1]) / 2; // set Theta_A

			mypoint[1] = ta; // Theta_A point at cell center

			pa = ms[r]->dpsi[ita] / 2; // set initial Psi_A
			for(int ipa=0; ipa < ms[r]->ncellsring[ita]; ipa++)
			{
				if(ipa>0)
					pa += ms[r]->dpsi[ita];

				mypoint[2] = pa; // Psi_A point at cell center

				map[r][a] =  gmm.log_p( mypoint ); // get GMM value at cell center (it is a PDF)

				a++;
			}
		}
	}
}

// Compute the Log(P) 3D map from a Full GMM (using our 3D Map structure)
//  gmm --> Input GMM
//  map --> Output map (must be pre-allocated)
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
void gmm2logP(gmm_full gmm, float **map, float *br, mesh **ms, int nm)
{
	float rr,ta,pa;
	int a;
	vec mypoint(3); // dummy vector to retrieve log_p

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		// Distance (r)
		rr = (br[r]+br[r+1]) / 2; // Radius at cell center
		mypoint[0] = rr;

		a = 0;
		ta = ms[r]->theta[0] / 2; // set initial Theta_A
		for(int ita=0; ita < ms[r]->nring; ita++)
		{
			if(ita>0)
				ta = ms[r]->theta[ita-1] + (ms[r]->theta[ita]-ms[r]->theta[ita-1]) / 2; // set Theta_A

			mypoint[1] = ta; // Theta_A point at cell center

			pa = ms[r]->dpsi[ita] / 2; // set initial Psi_A
			for(int ipa=0; ipa < ms[r]->ncellsring[ita]; ipa++)
			{
				if(ipa>0)
					pa += ms[r]->dpsi[ita];

				mypoint[2] = pa; // Psi_A point at cell center

				map[r][a] =  gmm.log_p( mypoint ); // get GMM value at cell center (it is a PDF)

				a++;
			}
		}
	}
}



// Compute the Log(P) 6D map from a Diagonal GMM (using our 6D Map structure)
//  gmm --> Input GMM
//  map --> Output map (must be pre-allocated)
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
void gmm2logP(gmm_diag gmm, float ****map, float *br, mesh **ms, int nm)
{
	int nc; // Number of Chi bins
	float rr,ta,tb,pa,pb,cc;
	int a,b,c;
	vec mypoint(6); // dummy vector to retrieve log_p

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / ms[r]->dchi ); // number of chis
		// Distance (r)
		rr = (br[r]+br[r+1]) / 2; // set "r"
		mypoint[0] = rr;

		a = 0;
		ta = ms[r]->theta[0] / 2; // set initial Theta_A
		for(int ita=0; ita < ms[r]->nring; ita++)
		{
			if(ita>0)
				ta = ms[r]->theta[ita-1] + (ms[r]->theta[ita]-ms[r]->theta[ita-1]) / 2; // set Theta_A

			mypoint[1] = ta;

			pa = ms[r]->dpsi[ita] / 2; // set initial Psi_A
			for(int ipa=0; ipa < ms[r]->ncellsring[ita]; ipa++)
			{
				if(ipa>0)
					pa += ms[r]->dpsi[ita];

				mypoint[2] = pa;

				b = 0;
				tb = ms[r]->theta[0] / 2; // set initial Theta_B
				for(int itb=0; itb < ms[r]->nring; itb++)
				{
					if(itb>0)
						tb = ms[r]->theta[itb-1] + (ms[r]->theta[itb]-ms[r]->theta[itb-1]) / 2; // set Theta_B

					mypoint[3] = tb;

					pb = ms[r]->dpsi[itb] / 2; // set initial Psi_B
					for(int ipb=0; ipb < ms[r]->ncellsring[itb]; ipb++)
					{
						if(ipb>0)
							pb += ms[r]->dpsi[itb];

						mypoint[4] = pb;

						c = 0;
						cc = ms[r]->dchi / 2;
						for(int ic=0; ic < nc; ic++)
						{
							if(ic>0)
								cc += ms[r]->dchi;

							mypoint[5] = cc;

							map[r][a][b][c] =  gmm.log_p( mypoint );

							c++;
						}

						b++;
					}
				}

				a++;
			}
		}
	}

}


// Compute the Log(P) 6D map from a Full GMM (using our 6D Map structure)
//  gmm --> Input GMM
//  map --> Output map (must be pre-allocated)
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
void gmm2logP(gmm_full gmm, float ****map, float *br, mesh **ms, int nm)
{
	int nc; // Number of Chi bins
	float rr,ta,tb,pa,pb,cc;
	int a,b,c;
	vec mypoint(6); // dummy vector to retrieve log_p

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / ms[r]->dchi ); // number of chis
		// Distance (r)
		rr = (br[r]+br[r+1]) / 2; // set "r"
		mypoint[0] = rr;

		a = 0;
		ta = ms[r]->theta[0] / 2; // set initial Theta_A
		for(int ita=0; ita < ms[r]->nring; ita++)
		{
			if(ita>0)
				ta = ms[r]->theta[ita-1] + (ms[r]->theta[ita]-ms[r]->theta[ita-1]) / 2; // set Theta_A

			mypoint[1] = ta;

			pa = ms[r]->dpsi[ita] / 2; // set initial Psi_A
			for(int ipa=0; ipa < ms[r]->ncellsring[ita]; ipa++)
			{
				if(ipa>0)
					pa += ms[r]->dpsi[ita];

				mypoint[2] = pa;

				b = 0;
				tb = ms[r]->theta[0] / 2; // set initial Theta_B
				for(int itb=0; itb < ms[r]->nring; itb++)
				{
					if(itb>0)
						tb = ms[r]->theta[itb-1] + (ms[r]->theta[itb]-ms[r]->theta[itb-1]) / 2; // set Theta_B

					mypoint[3] = tb;

					pb = ms[r]->dpsi[itb] / 2; // set initial Psi_B
					for(int ipb=0; ipb < ms[r]->ncellsring[itb]; ipb++)
					{
						if(ipb>0)
							pb += ms[r]->dpsi[itb];

						mypoint[4] = pb;

						c = 0;
						cc = ms[r]->dchi / 2;
						for(int ic=0; ic < nc; ic++)
						{
							if(ic>0)
								cc += ms[r]->dchi;

							mypoint[5] = cc;

							map[r][a][b][c] =  gmm.log_p( mypoint );

							c++;
						}

						b++;
					}
				}

				a++;
			}
		}
	}

}

// Resample a GMM into an Observables float map (in 3D) using our Map structure (Diagonal gaussians)
//  gmm  --> Input GMM (Diagonal GMM)
//  map  --> Output map (must be pre-allocated)
//  no   --> Total number of observations
//  br   --> Boundary radius array
//  ms   --> Meshes array
//  nm   --> Number of meshes in "ms"
//  nre  --> Number of random re-samples (=0 to disable random re-sampling)
//  sigma -> Sigma (each dimension increment will be multiplied by sigma to scale the random normal perturbation)
void gmm2obs(gmm_diag gmm, float **map, int no, float *br, mesh **ms, int nm, int nre, float sigma)
{
	double rr,ta,pa;
	double drr,dta,dpa;
	int a;
	double hypervol; // Hyper volume factor
	vec mypoint(3); // dummy vector to retrieve log_p
	vec dhyper(3); // Hyper increment (delta)
	vec perturbed(3);

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		// Distance (r)
		rr = (br[r]+br[r+1]) / 2; // set "r"
		drr = br[r+1]-br[r]; // dR
		dhyper[0] = drr * sigma;

		mypoint[0] = rr;

		a = 0;
		ta = ms[r]->theta[0] / 2; // set initial Theta_A
		dta = ms[r]->theta[0]; // dTheta_A
		for(int ita=0; ita < ms[r]->nring; ita++)
		{
			if(ita>0)
			{
				ta = ms[r]->theta[ita-1] + (ms[r]->theta[ita]-ms[r]->theta[ita-1]) / 2; // set Theta_A
				dta = (ms[r]->theta[ita] - ms[r]->theta[ita-1]); // dTheta_A
			}
			dhyper[1] = dta * sigma;

			mypoint[1] = ta;

			pa = ms[r]->dpsi[ita] / 2; // set initial Psi_A
			dpa = ms[r]->dpsi[ita]; // dPsi_A
			dhyper[2] = dpa * sigma;
			for(int ipa=0; ipa < ms[r]->ncellsring[ita]; ipa++)
			{
				if(ipa>0)
					pa += ms[r]->dpsi[ita];

				mypoint[2] = pa;

				hypervol = (double) no * drr * dta * dpa;


				if(nre > 0)
				{
					map[r][a] = 0.0; // reset
					for(int i=0; i<nre; i++)
					{
						map[r][a] +=  exp( gmm.log_p( mypoint + (randn<vec>(3) % dhyper) ) );
					}
					map[r][a] *= hypervol / (double)nre;
				}
				else
					map[r][a] =  exp( gmm.log_p( mypoint ) ) * hypervol;

				a++;
			}
		}
	}
}

// Resample a GMM into an Observables float map (in 3D) using our Map structure (Full gaussians)
//  gmm  --> Input GMM (Full GMM)
//  map  --> Output map (must be pre-allocated)
//  no   --> Total number of observations
//  br   --> Boundary radius array
//  ms   --> Meshes array
//  nm   --> Number of meshes in "ms"
//  nre  --> Number of random re-samples (=0 to disable random re-sampling)
//  sigma -> Sigma (each dimension increment will be multiplied by sigma to scale the random normal perturbation)
void gmm2obs(gmm_full gmm, float **map, int no, float *br, mesh **ms, int nm, int nre, float sigma)
{
	float rr,ta,pa;
	float drr,dta,dpa;
	int a;
	float hypervol; // Hyper volume factor
	vec mypoint(3); // dummy vector to retrieve log_p
	vec dhyper(3); // Hyper increment (delta)
	vec perturbed(3);

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		// Distance (r)
		rr = (br[r]+br[r+1]) / 2; // set "r"
		drr = br[r+1]-br[r]; // dR
		dhyper[0] = drr * sigma;

		mypoint[0] = rr;

		a = 0;
		ta = ms[r]->theta[0] / 2; // set initial Theta_A
		dta = ms[r]->theta[0]; // dTheta_A
		for(int ita=0; ita < ms[r]->nring; ita++)
		{
			if(ita>0)
			{
				ta = ms[r]->theta[ita-1] + (ms[r]->theta[ita]-ms[r]->theta[ita-1]) / 2; // set Theta_A
				dta = (ms[r]->theta[ita] - ms[r]->theta[ita-1]); // dTheta_A
			}
			dhyper[1] = dta * sigma;

			mypoint[1] = ta;

			pa = ms[r]->dpsi[ita] / 2; // set initial Psi_A
			dpa = ms[r]->dpsi[ita]; // dPsi_A
			dhyper[2] = dpa * sigma;
			for(int ipa=0; ipa < ms[r]->ncellsring[ita]; ipa++)
			{
				if(ipa>0)
					pa += ms[r]->dpsi[ita];

				mypoint[2] = pa;

				hypervol = (float) no * drr * dta * dpa;


				if(nre > 0)
				{
					map[r][a] = 0.0; // reset
					for(int i=0; i<nre; i++)
					{
						map[r][a] +=  exp( gmm.log_p( mypoint + (randn<vec>(3) % dhyper) ) );
					}
					map[r][a] *= hypervol / (float)nre;
				}
				else
					map[r][a] =  exp( gmm.log_p( mypoint ) ) * hypervol;

				a++;
			}
		}
	}
}


// Resample a GMM into an Observables float map using our Map structure (Diagonal gaussians)
//  gmm  --> Input GMM (Diagonal GMM)
//  map  --> Output map (must be pre-allocated)
//  no   --> Total number of observations
//  br   --> Boundary radius array
//  ms   --> Meshes array
//  nm   --> Number of meshes in "ms"
//  nre  --> Number of random re-samples (=0 to disable random re-sampling)
//  sigma -> Sigma (each dimension increment will be multiplied by sigma to scale the random normal perturbation)
void gmm2obs(gmm_diag gmm, float ****map, int no, float *br, mesh **ms, int nm, int nre, float sigma)
{
	int nc; // Number of Chi bins
	float rr,ta,tb,pa,pb,cc;
	float drr,dta,dtb,dpa,dpb,dcc;
	int a,b,c;
	float hypervol; // Hyper volume factor
	vec mypoint(6); // dummy vector to retrieve log_p
	vec dhyper(6); // Hyper increment (delta)
	vec perturbed(6);

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / ms[r]->dchi ); // number of chis
		dcc = ms[r]->dchi; // dChi
		dhyper[5] = dcc * sigma;

		// Distance (r)
		rr = (br[r]+br[r+1]) / 2; // set "r"
		drr = br[r+1]-br[r]; // dR
		dhyper[0] = drr * sigma;

		mypoint[0] = rr;

		a = 0;
		ta = ms[r]->theta[0] / 2; // set initial Theta_A
		dta = ms[r]->theta[0]; // dTheta_A
		for(int ita=0; ita < ms[r]->nring; ita++)
		{
			if(ita>0)
			{
				ta = ms[r]->theta[ita-1] + (ms[r]->theta[ita]-ms[r]->theta[ita-1]) / 2; // set Theta_A
				dta = (ms[r]->theta[ita] - ms[r]->theta[ita-1]); // dTheta_A
			}
			dhyper[1] = dta * sigma;

			mypoint[1] = ta;

			pa = ms[r]->dpsi[ita] / 2; // set initial Psi_A
			dpa = ms[r]->dpsi[ita]; // dPsi_A
			dhyper[2] = dpa * sigma;
			for(int ipa=0; ipa < ms[r]->ncellsring[ita]; ipa++)
			{
				if(ipa>0)
					pa += ms[r]->dpsi[ita];

				mypoint[2] = pa;

				b = 0;
				tb = ms[r]->theta[0] / 2; // set initial Theta_B
				dtb = ms[r]->theta[0]; // dTheta_B
				for(int itb=0; itb < ms[r]->nring; itb++)
				{
					if(itb>0)
					{
						tb = ms[r]->theta[itb-1] + (ms[r]->theta[itb]-ms[r]->theta[itb-1]) / 2; // set Theta_B
						dtb = ms[r]->theta[itb] - ms[r]->theta[itb-1]; // dTheta_B
					}
					dhyper[3] = dtb * sigma;

					mypoint[3] = tb;

					pb = ms[r]->dpsi[itb] / 2; // set initial Psi_B
					dpb = ms[r]->dpsi[itb]; // dPsi_B
					dhyper[4] = dpb * sigma;
					for(int ipb=0; ipb < ms[r]->ncellsring[itb]; ipb++)
					{
						if(ipb>0)
							pb += ms[r]->dpsi[itb];

						mypoint[4] = pb;

						c = 0;
						cc = ms[r]->dchi / 2;
						for(int ic=0; ic < nc; ic++)
						{
							if(ic>0)
								cc += ms[r]->dchi;

							mypoint[5] = cc;

							hypervol = (float) no * drr * dta * dpa * dtb * dpb * dcc;


							if(nre > 0)
							{
								map[r][a][b][c] = 0.0; // reset
								for(int i=0; i<nre; i++)
								{
									map[r][a][b][c] +=  exp( gmm.log_p( mypoint + (randn<vec>(6) % dhyper) ) );
								}
								map[r][a][b][c] *= hypervol / (float)nre;
							}
							else
								map[r][a][b][c] =  exp( gmm.log_p( mypoint ) ) * hypervol;

							c++;
						}

						b++;
					}
				}

				a++;
			}
		}
	}
}


// Resample a GMM into an Observables float map using our Map structure (Full gaussians)
//  gmm --> Input GMM (Full GMM)
//  map --> Output map (must be pre-allocated)
//  no  --> Total number of observations
//  br  --> Boundary radius array
//  ms  --> Meshes array
//  nm  --> Number of meshes in "ms"
//  nre  --> Number of random re-samples (=0 to disable random re-sampling)
//  sigma -> Sigma (each dimension increment will be multiplied by sigma to scale the random normal perturbation)
void gmm2obs(gmm_full gmm, float ****map, int no, float *br, mesh **ms, int nm, int nre, float sigma)
{
	int nc; // Number of Chi bins
	float rr,ta,tb,pa,pb,cc;
	float drr,dta,dtb,dpa,dpb,dcc;
	int a,b,c;
	float hypervol; // Hyper volume factor
	vec mypoint(6); // dummy vector to retrieve log_p
	vec dhyper(6); // Hyper increment (delta)
	vec perturbed(6);

	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / ms[r]->dchi ); // number of chis
		dcc = ms[r]->dchi; // dChi
		dhyper[5] = dcc * sigma;

		// Distance (r)
		rr = (br[r]+br[r+1]) / 2; // set "r"
		drr = br[r+1]-br[r]; // dR
		dhyper[0] = drr * sigma;

		mypoint[0] = rr;

		a = 0;
		ta = ms[r]->theta[0] / 2; // set initial Theta_A
		dta = ms[r]->theta[0]; // dTheta_A
		for(int ita=0; ita < ms[r]->nring; ita++)
		{
			if(ita>0)
			{
				ta = ms[r]->theta[ita-1] + (ms[r]->theta[ita]-ms[r]->theta[ita-1]) / 2; // set Theta_A
				dta = (ms[r]->theta[ita] - ms[r]->theta[ita-1]); // dTheta_A
			}
			dhyper[1] = dta * sigma;

			mypoint[1] = ta;

			pa = ms[r]->dpsi[ita] / 2; // set initial Psi_A
			dpa = ms[r]->dpsi[ita]; // dPsi_A
			dhyper[2] = dpa * sigma;
			for(int ipa=0; ipa < ms[r]->ncellsring[ita]; ipa++)
			{
				if(ipa>0)
					pa += ms[r]->dpsi[ita];

				mypoint[2] = pa;

				b = 0;
				tb = ms[r]->theta[0] / 2; // set initial Theta_B
				dtb = ms[r]->theta[0]; // dTheta_B
				for(int itb=0; itb < ms[r]->nring; itb++)
				{
					if(itb>0)
					{
						tb = ms[r]->theta[itb-1] + (ms[r]->theta[itb]-ms[r]->theta[itb-1]) / 2; // set Theta_B
						dtb = ms[r]->theta[itb] - ms[r]->theta[itb-1]; // dTheta_B
					}
					dhyper[3] = dtb * sigma;

					mypoint[3] = tb;

					pb = ms[r]->dpsi[itb] / 2; // set initial Psi_B
					dpb = ms[r]->dpsi[itb]; // dPsi_B
					dhyper[4] = dpb * sigma;
					for(int ipb=0; ipb < ms[r]->ncellsring[itb]; ipb++)
					{
						if(ipb>0)
							pb += ms[r]->dpsi[itb];

						mypoint[4] = pb;

						c = 0;
						cc = ms[r]->dchi / 2;
						for(int ic=0; ic < nc; ic++)
						{
							if(ic>0)
								cc += ms[r]->dchi;

							mypoint[5] = cc;

							hypervol = (float) no * drr * dta * dpa * dtb * dpb * dcc;

							if(nre > 0)
							{
								map[r][a][b][c] = 0.0; // reset
								for(int i=0; i<nre; i++)
								{
									map[r][a][b][c] +=  exp( gmm.log_p( mypoint + (randn<vec>(6) % dhyper) ) );
								}
								map[r][a][b][c] *= hypervol / (float)nre;
							}
							else
								map[r][a][b][c] =  exp( gmm.log_p( mypoint ) ) * hypervol;

							c++;
						}

						b++;
					}
				}

				a++;
			}
		}
	}
}


// KORP 3D Diagonal GMM energy function
float korpGMM3Dd(contact *contacts, int icont, field<gmm_diag> gmms, field<gmm_diag> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa, int nsmaps, bool use_ji)
{
	float energy = 0.0;
	int nft,nintfra;
	float f;

	nft = (int) roundf( sqrtf(gmms.n_rows) ); // Mon: Watch out!
	nintfra = (int) roundf( sqrtf(gmms.n_cols) ); // Mon: Watch out!

	vec mypoint(3); // dummy vector to retrieve log_p

	int i,j,x,y,xy,s;

//	#pragma omp parallel for reduction(+:energy)
//	#pragma omp parallel for simd reduction(+:energy)
	for(long c=0; c<icont; c++) // screen all contacts
	{
		// MON: the contacts should have been already pruned...
//		if( (contacts[c].sd > nb || contacts[c].sd == 0) &&
// 			((contacts[c].sd < nb2 && contacts[c].sd != 0) || nb2 < 0 ) &&
//			contacts[c].d > br[0]  ) // ICOSA-like
		s = smapping[contacts[c].sd]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{
			f = fmapping[s]; // Custom weighting factor for Bonding/Non-bonding contacts

			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ iaa[contacts[c].seqA] ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ iaa[contacts[c].seqB] ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			xy = x*nft + y; // current x-y index

			mypoint[0] = contacts[c].d; // Distance
			mypoint[1] = contacts[c].thetaA; // Theta_A
			mypoint[2] = contacts[c].psiA; // Psi_A

			energy += f * ( refs(xy,s).log_p( mypoint ) - gmms(xy,i*nintfra+j,s).log_p( mypoint ) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between i-th and j-th residues

			if(use_ji)
			{
				mypoint[1] = contacts[c].thetaB; // Theta_B
				mypoint[2] = contacts[c].psiB; // Psi_B
				energy += f * ( refs(xy,s+nsmaps).log_p( mypoint ) - gmms(xy,i*nintfra+j,s+nsmaps).log_p( mypoint ) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between i-th and j-th residues
			}
		}
	}
	return energy;
}


// KORP 3D Full GMM energy function
float korpGMM3Df(contact *contacts, int icont, field<gmm_full> gmms, field<gmm_full> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa, bool use_ji)
{
	float energy = 0.0;
	int nft,nintfra;
	float f;

	nft = (int) roundf( sqrtf(gmms.n_rows) ); // Mon: Watch out!
	nintfra = (int) roundf( sqrtf(gmms.n_cols) ); // Mon: Watch out!

	vec mypoint(3); // dummy vector to retrieve log_p

	int i,j,x,y,xy,s;
	for(long c=0; c<icont; c++) // screen all contacts
	{
//		if( (contacts[c].sd > nb || contacts[c].sd == 0) &&
// 			((contacts[c].sd < nb2 && contacts[c].sd != 0) || nb2 < 0 ) &&
//			contacts[c].d > br[0]  ) // ICOSA-like
		s = smapping[contacts[c].sd]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{
			f = fmapping[s]; // Custom weighting factor for Bonding/Non-bonding contacts

			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ iaa[contacts[c].seqA] ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ iaa[contacts[c].seqB] ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			xy = x*nft + y; // current x-y index

			mypoint[0] = contacts[c].d; // Distance
			mypoint[1] = contacts[c].thetaA; // Theta_A
			mypoint[2] = contacts[c].psiA; // Psi_A
			energy += f * ( refs(xy,s).log_p( mypoint ) - gmms(xy,i*nintfra+j,s).log_p( mypoint ) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between i-th and j-th residues

			if(use_ji)
			{
				mypoint[1] = contacts[c].thetaB; // Theta_B
				mypoint[2] = contacts[c].psiB; // Psi_B
				energy += f * (refs(xy,s).log_p( mypoint ) - gmms(xy,i*nintfra+j,s).log_p( mypoint ) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between i-th and j-th residues
			}


			//							c,myicosa[i][j][ir][meshes[ir]->icell[ita]+ipa],energy,contacts[c].d,ir,contacts[c].thetaA, ita, contacts[c].psiA, ipa, contacts[c].thetaB, itb, contacts[c].psiB,ipb,ic,
			//
		}
	}

	return energy;
}

// KORP 4D Diagonal GMM energy function
float korpGMM4Dd(contact *contacts, int icont, field<gmm_diag> gmms, field<gmm_diag> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa)
{
	float energy = 0.0;
	int nft,nintfra;

	nft = (int) roundf( sqrtf(gmms.n_rows) ); // Mon: Watch out!
	nintfra = (int) roundf( sqrtf(gmms.n_cols) ); // Mon: Watch out!

	vec mypoint(4); // dummy vector to retrieve log_p

	int i,j,x,y,xy,s;
	for(long c=0; c<icont; c++) // screen all contacts
	{
		s = smapping[contacts[c].sd]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{
			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ iaa[contacts[c].seqA] ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ iaa[contacts[c].seqB] ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			xy = x*nft + y; // current x-y index

			mypoint[0] = contacts[c].d; // Distance
			mypoint[1] = contacts[c].thetaA; // Theta_A
			mypoint[2] = contacts[c].thetaB; // Theta_B
			mypoint[3] = contacts[c].chi; // Chi

			// "f" is the custom weighting factor for Bonding/Non-bonding contacts
			energy += fmapping[s] * ( refs(xy,s).log_p( mypoint ) - gmms(xy,i*nintfra+j,s).log_p( mypoint ) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between i-th and j-th residues
		}
	}
	return energy;
}

// KORP 4D Full GMM energy function
float korpGMM4Df(contact *contacts, int icont, field<gmm_full> gmms, field<gmm_full> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa)
{
	float energy = 0.0;
	int nft,nintfra;

	nft = (int) roundf( sqrtf(gmms.n_rows) ); // Mon: Watch out!
	nintfra = (int) roundf( sqrtf(gmms.n_cols) ); // Mon: Watch out!

	vec mypoint(4); // dummy vector to retrieve log_p

	int i,j,x,y,xy,s;
	for(long c=0; c<icont; c++) // screen all contacts
	{
		s = smapping[contacts[c].sd]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{
			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ iaa[contacts[c].seqA] ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ iaa[contacts[c].seqB] ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			xy = x*nft + y; // current x-y index

			mypoint[0] = contacts[c].d; // Distance
			mypoint[1] = contacts[c].thetaA; // Theta_A
			mypoint[2] = contacts[c].thetaB; // Theta_B
			mypoint[3] = contacts[c].chi; // Chi

			// "f" is the custom weighting factor for Bonding/Non-bonding contacts
			energy += fmapping[s] * ( refs(xy,s).log_p( mypoint ) - gmms(xy,i*nintfra+j,s).log_p( mypoint ) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between i-th and j-th residues
		}
	}
	return energy;
}


// KORP 6D Diagonal GMM energy function
float korpGMM6Dd(contact *contacts, int icont, field<gmm_diag> gmms, field<gmm_diag> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa)
{
	float energy = 0.0;
	int nft,nintfra;

	nft = (int) roundf( sqrtf(gmms.n_rows) ); // Mon: Watch out!
	nintfra = (int) roundf( sqrtf(gmms.n_cols) ); // Mon: Watch out!

	vec mypoint(6); // dummy vector to retrieve log_p

	int i,j,x,y,xy,s;
	for(long c=0; c<icont; c++) // screen all contacts
	{
//		if( (contacts[c].sd > nb || contacts[c].sd == 0) &&
// 			((contacts[c].sd < nb2 && contacts[c].sd != 0) || nb2 < 0 ) &&
//			contacts[c].d > br[0]  ) // ICOSA-like
		s = smapping[contacts[c].sd]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{
			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ iaa[contacts[c].seqA] ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ iaa[contacts[c].seqB] ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			xy = x*nft + y; // current x-y index

			mypoint[0] = contacts[c].d; // Distance
			mypoint[1] = contacts[c].thetaA; // Theta_A
			mypoint[2] = contacts[c].psiA; // Psi_A
			mypoint[3] = contacts[c].thetaB; // Theta_B
			mypoint[4] = contacts[c].psiB; // Psi_B
			mypoint[5] = contacts[c].chi; // Chi

			// "f" is the custom weighting factor for Bonding/Non-bonding contacts
			energy += fmapping[s] * ( refs(xy,s).log_p( mypoint ) - gmms(xy,i*nintfra+j,s).log_p( mypoint ) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between i-th and j-th residues
		}
	}
	return energy;
}

// KORP 6D Full GMM energy function
float korpGMM6Df(contact *contacts, int icont, field<gmm_full> gmms, field<gmm_full> refs, char **mapping, char *smapping, float *fmapping, float *br, char *iaa)
{
	float energy = 0.0;
	int nft,nintfra;

	nft = (int) roundf( sqrtf(gmms.n_rows) ); // Mon: Watch out!
	nintfra = (int) roundf( sqrtf(gmms.n_cols) ); // Mon: Watch out!

	vec mypoint(6); // dummy vector to retrieve log_p

	int i,j,x,y,xy,s;
	for(long c=0; c<icont; c++) // screen all contacts
	{
//		if( (contacts[c].sd > nb || contacts[c].sd == 0) &&
// 			((contacts[c].sd < nb2 && contacts[c].sd != 0) || nb2 < 0 ) &&
//			contacts[c].d > br[0]  ) // ICOSA-like
//		if( (smapping[contacts[c].sd] >= 0) &&
//			contacts[c].d > br[0]  ) // ICOSA-like
		s = smapping[contacts[c].sd]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{
			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ iaa[contacts[c].seqA] ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ iaa[contacts[c].seqB] ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			xy = x*nft + y; // current x-y index

			mypoint[0] = contacts[c].d; // Distance
			mypoint[1] = contacts[c].thetaA; // Theta_A
			mypoint[2] = contacts[c].psiA; // Psi_A
			mypoint[3] = contacts[c].thetaB; // Theta_B
			mypoint[4] = contacts[c].psiB; // Psi_B
			mypoint[5] = contacts[c].chi; // Chi

			// "f" is the custom weighting factor for Bonding/Non-bonding contacts
			energy += fmapping[s] * ( refs(xy,s).log_p( mypoint ) - gmms(xy,i*nintfra+j,s).log_p( mypoint ) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between i-th and j-th residues
		}
	}
	return energy;
}

// Translate from contacts to field of matrices with the points to be evaluated
field<mat> cont2field(contact *contacts, int icont, int nft, int nintfra, char **mapping, float *br, char *iaa, int nb, int nb2)
{
	int chunk = 10; // number-of-elements per chunk

	field<mat> myfield(nft*nft,nintfra*nintfra);


	// We need a number-of-elements counter
	int **nelem = (int **) malloc(sizeof(int *) * nft * nft);
	for(int xy=0; xy<nft*nft; xy++)
	{
		nelem[xy] = (int *) malloc(sizeof(int) * nintfra * nintfra); // memory allocation
		for(int ij=0; ij<nintfra*nintfra; ij++)
			nelem[xy][ij] = 0; // initialization
	}

	int i,j,x,y,xy,ij,ne;
	for(long c=0; c<icont; c++) // screen all contacts
	{
		if( (contacts[c].sd > nb || contacts[c].sd == 0) &&
 			((contacts[c].sd < nb2 && contacts[c].sd != 0) || nb2 < 0 ) &&
			contacts[c].d > br[0]  ) // ICOSA-like
		{
			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ iaa[contacts[c].seqA] ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ iaa[contacts[c].seqB] ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			xy = x*nft + y; // current x-y index
			ij = i*nintfra + j; // current i-j index
			ne = nelem[xy][ij]; // current number of element index

			mat& pfield = myfield.at(xy,ij); // reference to field?

			if(pfield.n_cols == ne) // then allocate another memory chunk
				pfield.resize(6,ne+chunk); // increase size up to +chunk

			pfield(0,ne) = contacts[c].d; // Distance
			pfield(1,ne) = contacts[c].thetaA; // Theta_A
			pfield(2,ne) = contacts[c].psiA; // Psi_A
			pfield(3,ne) = contacts[c].thetaB; // Theta_B
			pfield(4,ne) = contacts[c].psiB; // Psi_B
			pfield(5,ne) = contacts[c].chi; // Chi

			nelem[xy][ij]++; // increase number of elements counter
		}
	}

	// Trim memory
	for(int xy=0; xy<nft*nft; xy++)
	{
		for(int ij=0; ij<nintfra*nintfra; ij++)
			if(!myfield(xy,ij).is_empty())
				myfield(xy,ij) = myfield(xy,ij).head_cols(nelem[xy][ij]); // resize up to current number of elements
			//
	}
	return myfield;
}

// KORP 6D Diagonal GMM energy function
float korpGMM6Dd(field<mat> contfield, field<gmm_diag> gmms, field<gmm_diag> refs)
{
	float energy = 0.0;


	for(int xy=0; xy<contfield.n_rows; xy++)
		for(int ij=0; ij<contfield.n_cols; ij++)
		{
			energy += sum( refs(xy).log_p( contfield(xy,ij) ) - gmms(xy,ij).log_p( contfield(xy,ij) ) );
		}

	return energy;
}

// Optimize GMM using Log(P) from GMM (no maps required at all)
gmm_diag optiGMMd(int *ng, float *gscore, mat data, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall)
{
	//myGMM gmm_dummy,gmm_best,gmm_final; //
	gmm_diag gmm_dummy,gmm_best,gmm_final; //

	float gscore_old = 0.0;
	float gscore_best = 0.0; // Highest logp
	bool gmm_ok;
	int ng_best;

	gscore_old = -1e11;
	*gscore = 0.0;
	*ng = 0;

	if(dngauss<0) // Start with the maximum number of gaussians "ngauss" and decrease by "dngauss" until a valid GMM is obtained or return ng=0 otherwise.
	{
		for(int k=ngauss; k>0; k+=dngauss) // Screen some number of gaussians
		{
			if(k==-dngauss) // If very low, screen one by one...
				dngauss = -1;

			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM (%d gauss.) covariance has invalid values... discarding failed GMM and continuing!\n",k);
					continue;
				}

				// Log(P) quality-of-fit
				*gscore = gmm_dummy.avg_log_p(data);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					gmm_best = gmm_dummy; // Store the best GMM
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			if(ng_best != 0)
			{
				*gscore = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
				break;
			}
		}
	}
	else
	{
		for(int k=dngauss; k<=ngauss; k+=dngauss) // Screen some number of gaussians
		{
			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM covariance has invalid values... discarding failed GMM and continuing!\n");
					continue;
				}

				// Log(P) quality-of-fit
				*gscore = gmm_dummy.avg_log_p(data);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					// Store the best GMM
					gmm_best = gmm_dummy;
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			// Test whether the best score of current GMM is better than previous
			if(gscore_old < gscore_best)
			{
				// Keep the overall best GMM stuff
				gscore_old = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
			}
			else if(!tryall) // Try all "ngauss" to effectively find the best one in the interval
			{
				fprintf(stdout," Converged: %.4f >= %.4f",gscore_old,gscore_best);
				fflush(stdout);
				break;
			}
		}
		*gscore = gscore_old; // the best score so far
	}

	fprintf(stdout,"\n");
	return(gmm_final);
}

// Optimize GMM using Log(P) from GMM (no maps required at all)
gmm_full optiGMMf(int *ng, float *gscore, mat data, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall)
{
	//myGMM gmm_dummy,gmm_best,gmm_final; //
	gmm_full gmm_dummy,gmm_best,gmm_final; //

	float gscore_old = 0.0;
	float gscore_best = 0.0; // Highest logp
	bool gmm_ok;
	int ng_best;

	gscore_old = -1e11;
	*gscore = 0.0;
	*ng = 0;

	if(dngauss<0) // Start with the maximum number of gaussians "ngauss" and decrease by "dngauss" until a valid GMM is obtained or return ng=0 otherwise.
	{
		for(int k=ngauss; k>0; k+=dngauss) // Screen some number of gaussians
		{
			if(k==-dngauss) // If very low, screen one by one...
				dngauss = -1;

			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM (%d gauss.) covariance has invalid values... discarding failed GMM and continuing!\n",k);
					continue;
				}

				// Log(P) quality-of-fit
				*gscore = gmm_dummy.avg_log_p(data);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					gmm_best = gmm_dummy; // Store the best GMM
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			if(ng_best != 0)
			{
				*gscore = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
				break;
			}
		}
	}
	else
	{

		for(int k=dngauss; k<=ngauss; k+=dngauss) // Screen some number of gaussians
		{
			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM covariance has invalid values... discarding failed GMM and continuing!\n");
					continue;
				}

				// Log(P) quality-of-fit
				*gscore = gmm_dummy.avg_log_p(data);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					// Store the best GMM
					gmm_best = gmm_dummy;
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			// Test whether the best score of current GMM is better than previous
			if(gscore_old < gscore_best)
			{
				// Keep the overall best GMM stuff
				gscore_old = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
			}
			else if(!tryall) // Try all "ngauss" to effectively find the best one in the interval
			{
				fprintf(stdout," Converged: %.4f >= %.4f",gscore_old,gscore_best);
				fflush(stdout);
				break;
			}
		}
		*gscore = gscore_old; // the best score so far
	}

	fprintf(stdout,"\n");

	return(gmm_final);
}


// Optimize 3D GMM using either Observables map (obs=true) or Log(P) map (obs=false) from maps
gmm_diag optiGMMd(int *ng, float *gscore, mat data, float **aamaps, mesh **meshes, int nr, float *br, int ndata, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall, bool obs, int nre, float resigma, float **arma)
{
	//myGMM gmm_dummy,gmm_best,gmm_final; //
	gmm_diag gmm_dummy,gmm_best,gmm_final; //

	float gscore_old = 0.0;
	float gscore_best = 0.0; // Highest logp
	bool gmm_ok;
	int ng_best;
	bool delete_arma = false;

	if(arma==NULL)
	{
		delete_arma = true;
		initMap(&arma, meshes, nr); // allocate/initialize dummy 3D float map
	}

	gscore_old = -1e11;
	*gscore = 0.0;
	*ng = 0;

	if(dngauss<0) // Start with the maximum number of gaussians "ngauss" and decrease by "dngauss" until a valid GMM is obtained or return ng=0 otherwise.
	{
		for(int k=ngauss; k>0; k+=dngauss) // Screen some number of gaussians
		{
			if(k==-dngauss) // If very low, screen one by one...
				dngauss = -1;

			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM (%d gauss.) covariance has invalid values... discarding failed GMM and continuing!\n",k);
					continue;
				}

				// Correlation-based quality-of-fit
				if(obs)
				{
					// Resample a GMM into an observables map
					gmm2obs(gmm_dummy, arma, ndata, br, meshes, nr, nre, resigma);
				}
				else
				{
					// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
					gmm2logP(gmm_dummy, arma, br, meshes, nr);
					obs2logP(aamaps, meshes, nr); // Observables map must be proportional to Log(Probability)
				}

				*gscore = corrMaps(arma, aamaps, meshes, nr);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					gmm_best = gmm_dummy; // Store the best GMM
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			if(ng_best != 0)
			{
				*gscore = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
				break;
			}
		}
	}
	else
	{
		for(int k=dngauss; k<=ngauss; k+=dngauss) // Screen some number of gaussians
		{
			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM covariance has invalid values... discarding failed GMM and continuing!\n");
					continue;
				}

				// Correlation-based quality-of-fit
				if(obs)
				{
					// Resample a GMM into an observables map
					gmm2obs(gmm_dummy, arma, ndata, br, meshes, nr, nre, resigma);
				}
				else
				{
					// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
					gmm2logP(gmm_dummy, arma, br, meshes, nr);
					obs2logP(aamaps, meshes, nr); // Observables map must be proportional to Log(Probability)
				}

				*gscore = corrMaps(arma, aamaps, meshes, nr);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					// Store the best GMM
					gmm_best = gmm_dummy;
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			// Test whether the best score of current GMM is better than previous
			if(gscore_old < gscore_best)
			{
				// Keep the overall best GMM stuff
				gscore_old = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
			}
			else if(!tryall) // Try all "ngauss" to effectively find the best one in the interval
			{
				fprintf(stdout," Converged: %.4f >= %.4f",gscore_old,gscore_best);
				fflush(stdout);
				break;
			}
		}
		*gscore = gscore_old; // the best score so far
	}

	fprintf(stdout,"\n");

	// Free memory
	if(delete_arma)
		freeMap(arma, meshes, nr);

	return(gmm_final);
}

// Optimize 3D GMM using either Observables map (obs=true) or Log(P) map (obs=false) from maps
gmm_full optiGMMf(int *ng, float *gscore, mat data, float **aamaps, mesh **meshes, int nr, float *br, int ndata, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall, bool obs, int nre, float resigma, float **arma)
{
	//myGMM gmm_dummy,gmm_best,gmm_final; //
	gmm_full gmm_dummy,gmm_best,gmm_final; //

	float gscore_old = 0.0;
	float gscore_best = 0.0; // Highest logp
	bool gmm_ok;
	int ng_best;
	bool delete_arma = false;

	if(arma==NULL)
	{
		delete_arma = true;
		initMap(&arma, meshes, nr); // allocate/initialize dummy 3D float map
	}

	gscore_old = -1e11;
	*gscore = 0.0;
	*ng = 0;

	if(dngauss<0) // Start with the maximum number of gaussians "ngauss" and decrease by "dngauss" until a valid GMM is obtained or return ng=0 otherwise.
	{
		for(int k=ngauss; k>0; k+=dngauss) // Screen some number of gaussians
		{
			if(k==-dngauss) // If very low, screen one by one...
				dngauss = -1;

			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM (%d gauss.) covariance has invalid values... discarding failed GMM and continuing!\n",k);
					continue;
				}

				// Correlation-based quality-of-fit
				if(obs)
				{
					// Resample a GMM into an observables map
					gmm2obs(gmm_dummy, arma, ndata, br, meshes, nr, nre, resigma);
				}
				else
				{
					// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
					gmm2logP(gmm_dummy, arma, br, meshes, nr);
					obs2logP(aamaps, meshes, nr); // Observables map must be proportional to Log(Probability)
				}

				*gscore = corrMaps(arma, aamaps, meshes, nr);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					gmm_best = gmm_dummy; // Store the best GMM
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			if(ng_best != 0)
			{
				*gscore = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
				break;
			}
		}
	}
	else
	{
		for(int k=dngauss; k<=ngauss; k+=dngauss) // Screen some number of gaussians
		{
			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM covariance has invalid values... discarding failed GMM and continuing!\n");
					continue;
				}

				// Correlation-based quality-of-fit
				if(obs)
				{
					// Resample a GMM into an observables map
					gmm2obs(gmm_dummy, arma, ndata, br, meshes, nr, nre, resigma);
				}
				else
				{
					// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
					gmm2logP(gmm_dummy, arma, br, meshes, nr);
					obs2logP(aamaps, meshes, nr); // Observables map must be proportional to Log(Probability)
				}

				*gscore = corrMaps(arma, aamaps, meshes, nr);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					// Store the best GMM
					gmm_best = gmm_dummy;
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			// Test whether the best score of current GMM is better than previous
			if(gscore_old < gscore_best)
			{
				// Keep the overall best GMM stuff
				gscore_old = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
			}
			else if(!tryall) // Try all "ngauss" to effectively find the best one in the interval
			{
				fprintf(stdout," Converged: %.4f >= %.4f",gscore_old,gscore_best);
				fflush(stdout);
				break;
			}
		}
		*gscore = gscore_old; // the best score so far
	}
	fprintf(stdout,"\n");

	// Free memory
	if(delete_arma)
		freeMap(arma, meshes, nr);

	return(gmm_final);
}

// Optimize 6D GMM using either Observables map (obs=true) or Log(P) map (obs=false) from maps
gmm_diag optiGMMd(int *ng, float *gscore, mat data, float ****aamaps, mesh **meshes, int nr, float *br, int ndata, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall, bool obs, int nre, float resigma, float ****arma)
{
	//myGMM gmm_dummy,gmm_best,gmm_final; //
	gmm_diag gmm_dummy,gmm_best,gmm_final; //

	float gscore_old = 0.0;
	float gscore_best = 0.0; // Highest logp
	bool gmm_ok;
	int ng_best;
	bool delete_arma = false;

	if(arma==NULL)
	{
		delete_arma = true;
		initMap(&arma, meshes, nr); // allocate/initialize dummy 3D float map
	}

	gscore_old = -1e11;
	*gscore = 0.0;
	*ng = 0;

	if(dngauss<0) // Start with the maximum number of gaussians "ngauss" and decrease by "dngauss" until a valid GMM is obtained or return ng=0 otherwise.
	{
		for(int k=ngauss; k>0; k+=dngauss) // Screen some number of gaussians
		{
			if(k==-dngauss) // If very low, screen one by one...
				dngauss = -1;

			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM (%d gauss.) covariance has invalid values... discarding failed GMM and continuing!\n",k);
					continue;
				}

				// Correlation-based quality-of-fit
				if(obs)
				{
					// Resample a GMM into an observables map
					gmm2obs(gmm_dummy, arma, ndata, br, meshes, nr, nre, resigma);
				}
				else
				{
					// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
					gmm2logP(gmm_dummy, arma, br, meshes, nr);
					obs2logP(aamaps, meshes, nr); // Observables map must be proportional to Log(Probability)
				}

				*gscore = corrMaps(arma, aamaps, meshes, nr);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					gmm_best = gmm_dummy; // Store the best GMM
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			if(ng_best != 0)
			{
				*gscore = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
				break;
			}
		}
	}
	else
	{
		for(int k=dngauss; k<=ngauss; k+=dngauss) // Screen some number of gaussians
		{
			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM covariance has invalid values... discarding failed GMM and continuing!\n");
					continue;
				}

				// Correlation-based quality-of-fit
				if(obs)
				{
					// Resample a GMM into an observables map
					gmm2obs(gmm_dummy, arma, ndata, br, meshes, nr, nre, resigma);
				}
				else
				{
					// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
					gmm2logP(gmm_dummy, arma, br, meshes, nr);
					obs2logP(aamaps, meshes, nr); // Observables map must be proportional to Log(Probability)
				}

				*gscore = corrMaps(arma, aamaps, meshes, nr);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					// Store the best GMM
					gmm_best = gmm_dummy;
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			// Test whether the best score of current GMM is better than previous
			if(gscore_old < gscore_best)
			{
				// Keep the overall best GMM stuff
				gscore_old = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
			}
			else if(!tryall) // Try all "ngauss" to effectively find the best one in the interval
			{
				fprintf(stdout," Converged: %.4f >= %.4f",gscore_old,gscore_best);
				fflush(stdout);
				break;
			}
		}
		*gscore = gscore_old; // the best score so far
	}

	fprintf(stdout,"\n");

	// Free memory
	if(delete_arma)
		freeMap(arma, meshes, nr);

	return(gmm_final);
}


// Optimize 6D GMM using either Observables map (obs=true) or Log(P) map (obs=false) from maps
gmm_full optiGMMf(int *ng, float *gscore, mat data, float ****aamaps, mesh **meshes, int nr, float *br, int ndata, int ngauss, int dngauss, int nrepeats, int nkm, int nem, int verb, bool tryall, bool obs, int nre, float resigma, float ****arma)
{
	gmm_full gmm_dummy,gmm_best,gmm_final; //

	float gscore_old = 0.0;
	float gscore_best = 0.0; // Highest logp
	bool gmm_ok;
	int ng_best;
	bool delete_arma = false;

	if(arma==NULL)
	{
		delete_arma = true;
		initMap(&arma, meshes, nr); // allocate/initialize dummy 3D float map
	}

	gscore_old = -1e11;
	*gscore = 0.0;
	*ng = 0;

	if(dngauss<0) // Start with the maximum number of gaussians "ngauss" and decrease by "dngauss" until a valid GMM is obtained or return ng=0 otherwise.
	{
		for(int k=ngauss; k>0; k+=dngauss) // Screen some number of gaussians
		{
			if(k==-dngauss) // If very low, screen one by one...
				dngauss = -1;

			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM (%d gauss.) covariance has invalid values... discarding failed GMM and continuing!\n",k);
					continue;
				}

				// Correlation-based quality-of-fit
				if(obs)
				{
					// Resample a GMM into an observables map
					gmm2obs(gmm_dummy, arma, ndata, br, meshes, nr, nre, resigma);
				}
				else
				{
					// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
					gmm2logP(gmm_dummy, arma, br, meshes, nr);
					obs2logP(aamaps, meshes, nr); // Observables map must be proportional to Log(Probability)
				}

				*gscore = corrMaps(arma, aamaps, meshes, nr);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					gmm_best = gmm_dummy; // Store the best GMM
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			if(ng_best != 0)
			{
				*gscore = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
				break;
			}
		}
	}
	else
	{
		for(int k=dngauss; k<=ngauss; k+=dngauss) // Screen some number of gaussians
		{
			gscore_best = *gscore = -1e11; // some very negative value
			ng_best = 0;
			for(int l=0; l<nrepeats; l++)
			{
				// K-Means initialization: random_subset, random_spread
				gmm_dummy.reset();
				gmm_ok = gmm_dummy.learn(data, k, maha_dist, random_subset, nkm, nem, MIN_COV, verb);

				// Checking Armadillo convergence in GMM learning stage
				if(!gmm_ok) // If GMM failed...
				{
					fprintf(stderr,"Sorry, GMM learning failed... discarding failed GMM and continuing!\n");
					continue;
				}

				if(!gmm_covcheck(gmm_dummy)) // Checking whether covariances are OK
				{
					fprintf(stderr,"Sorry, GMM covariance has invalid values... discarding failed GMM and continuing!\n");
					continue;
				}

				// Correlation-based quality-of-fit
				if(obs)
				{
					// Resample a GMM into an observables map
					gmm2obs(gmm_dummy, arma, ndata, br, meshes, nr, nre, resigma);
				}
				else
				{
					// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
					gmm2logP(gmm_dummy, arma, br, meshes, nr);
					obs2logP(aamaps, meshes, nr); // Observables map must be proportional to Log(Probability)
				}

				*gscore = corrMaps(arma, aamaps, meshes, nr);

				if(gscore_best < *gscore)
				{
					gscore_best = *gscore; // store the score of the best GMM
					ng_best = k; // store the number of gaussians for the best scoring GMM
					// Store the best GMM
					gmm_best = gmm_dummy;
				}
			}
			fprintf(stdout," %.3f", gscore_best );
			fflush(stdout);

			// Test whether the best score of current GMM is better than previous
			if(gscore_old < gscore_best)
			{
				// Keep the overall best GMM stuff
				gscore_old = gscore_best;
				*ng = ng_best;
				gmm_final = gmm_best;
			}
			else if(!tryall) // Try all "ngauss" to effectively find the best one in the interval
			{
				fprintf(stdout," Converged: %.4f >= %.4f",gscore_old,gscore_best);
				fflush(stdout);
				break;
			}
		}
		*gscore = gscore_old; // the best score so far
	}

	fprintf(stdout,"\n");

	// Free memory
	if(delete_arma)
		freeMap(arma, meshes, nr);

	return(gmm_final);
}
