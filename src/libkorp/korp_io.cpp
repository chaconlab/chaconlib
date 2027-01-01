/*
 * korp_io.cpp
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */


#include "korp_io.h"

// Prints into "f" file-handle all contact information in contact "c"
void print_contact(FILE *f, contact *c, bool header)
{
	if(header)
		fprintf(f,"#%2s %5s %3s %2s %3s  %6s %5s %5s %5s %5s %5s\n",
				"SS","ResID","FrT","In","A-B","Dab[A]","ThA","ThB","PsiA","PsiB","Chi");

	fprintf(f," %c%c %2d %2d %1d %1d %2d %3d  %6.3f %5.2f %5.2f %5.2f %5.2f %5.2f\n",
			c->ssA,c->ssB,c->seqA,c->seqB,c->froitA,c->froitB,c->intra,c->sd,
			c->d,c->thetaA,c->thetaB,c->psiA,c->psiB,c->chi);
}

// Prints into "f" file-handle all contact information in the "ncont" contacts
void print_contacts(FILE *f, contact *contacts, long ncont, bool header)
{
	fprintf(f,"contacts_inside= %x (Hex)  ncont= %ld\n",contacts,ncont);

	if(header)
		fprintf(f,"#%2s %5s %3s %2s %3s  %6s %5s %5s %5s %5s %5s\n",
				"SS","ResID","FrT","In","A-B","Dab[A]","ThA","ThB","PsiA","PsiB","Chi");

	contact *c;
	for(long i=0; i<ncont; i++)
	{
		c = &(contacts[i]);
		fprintf(f," %c%c %2d %2d %1d %1d %2d %3d  %6.3f %5.2f %5.2f %5.2f %5.2f %5.2f\n",
				c->ssA,c->ssB,c->seqA,c->seqB,c->froitA,c->froitB,c->intra,c->sd,
				c->d,c->thetaA,c->thetaB,c->psiA,c->psiB,c->chi);
	}
}

// Print a "n" dimensional vector "v" with precision "p"
void print_vector(char *v, int n, int p)
{
	char format[5];
	sprintf(format," %%%1dd",p);
	format[4]='\0';
	for(int i=0; i<n; i++)
		printf(format,v[i]);
}
void print_vector(int *v, int n, int p)
{
	char format[5];
	sprintf(format," %%%1dd",p);
	format[4]='\0';
	for(int i=0; i<n; i++)
		printf(format,v[i]);
}
void print_vector(float *v, int n, int p, int p2)
{
	char format[7];
	sprintf(format," %%%d.%df",p,p2);
	format[6]='\0';
	for(int i=0; i<n; i++)
		printf(format,v[i]);
}


// Dump 3D map into binary FILE
// INPUT: map    --> Map array
//        meshes --> Meshes array
//        nr     --> Number of shells
// OUTPUT: f_map  --> File handle
void dumpMapICOSA(float **map, mesh **meshes, int nr, FILE *f_map)
{
	for(int r=0; r<nr; r++) // screen shells (radial bins)
		fwrite(map[r], sizeof(float), meshes[r]->ncells, f_map); // Save all orientation bins for A residue
}

// Dump 6D map into binary FILE
// INPUT: map    --> Map array
//        meshes --> Meshes array
//        nr     --> Number of shells
// OUTPUT: f_map  --> File handle
void dumpMap(float ****map, mesh **meshes, int nr, FILE *f_map)
{
	int nc;
	for(int r=0; r<nr; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );
		for(int a=0; a<meshes[r]->ncells; a++)
			for(int b=0; b<meshes[r]->ncells; b++)
				for(int c=0; c<nc; c++)
					fwrite(&map[r][a][b][c], sizeof(float), 1, f_map); // Save current 6D bin
	}
}

// Dump 4D map into binary FILE
// INPUT:  map    --> Map array
//         nr     --> Number of radial bins
//         nab    --> Number of alpha or beta bins
//         nc     --> Number of gamma bins
// OUTPUT: f_map  --> File handle
void dumpMap(float ****map, int nr, int nab, int nc, FILE *f_map)
{
	for(int r=0; r<nr; r++) // Screen meshes (shells)
		for(int a=0; a<nab; a++)
			for(int b=0; b<nab; b++)
				for(int c=0; c<nc; c++)
					fwrite(&map[r][a][b][c], sizeof(float), 1, f_map); // Save current 6D bin
}

// Dump a Diagonal GMM into a binary FILE handle
// INPUT:  gmm  --> Map array
// OUTPUT: f    --> File handle
void dumpGMMd(gmm_diag gmm, FILE *f)
{
	// Get number of Gaussians
	int ngaus = gmm.n_gaus();

	// Get number of Dimensions
	int ndims = gmm.n_dims();

	// Save number of Gaussians
	fwrite(&ngaus, sizeof(int), 1, f);

	// Save number of Dimensions
	fwrite(&ndims, sizeof(int), 1, f);

	// Save weights (hefts)
	fwrite(gmm.hefts.memptr(), sizeof(double), ngaus, f);

	// Save means
	fwrite(gmm.means.memptr(), sizeof(double), ngaus*ndims, f);

	// Save diagonal covariances
	fwrite(gmm.dcovs.memptr(), sizeof(double), ngaus*ndims, f);
}

// Dump a Full GMM into a binary FILE handle
// INPUT:  gmm  --> Map array
// OUTPUT: f    --> File handle
void dumpGMMf(gmm_full gmm, FILE *f)
{
	// Get number of Gaussians
	int ngaus = gmm.n_gaus();

	// Get number of Dimensions
	int ndims = gmm.n_dims();

	// Save number of Gaussians
	fwrite(&ngaus, sizeof(int), 1, f);

	// Save number of Dimensions
	fwrite(&ndims, sizeof(int), 1, f);

	// Save weights (hefts)
	fwrite(gmm.hefts.memptr(), sizeof(double), ngaus, f);

	// Save means
	fwrite(gmm.means.memptr(), sizeof(double), ngaus*ndims, f);

	// Get full covariances
	fwrite(gmm.fcovs.memptr(), sizeof(double), ngaus*ndims*ndims, f);
}


// Reads a Diagonal GMM from a binary FILE handle
// INPUT:  gmm  --> Map array
// OUTPUT: f    --> File handle
gmm_diag readGMMd(FILE *f)
{
	int ngaus; // Number of Gaussians
	int ndims; // Number of Dimensions

	fread(&ngaus, sizeof(int), 1, f); // Read number of Gaussians

	fread(&ndims, sizeof(int), 1, f); // Read number of Dimensions

	rowvec w(ngaus); // Allocate a row-vector
	fread(w.memptr(), sizeof(double), ngaus, f); // Read Weights into row-vector memory

	mat m(ndims,ngaus); // Allocate matrix for column-wise means, Mat(nrows,ncols)
	fread(m.memptr(), sizeof(double), ndims*ngaus, f); // Read Weights into row-vector memory

	mat c(ndims,ngaus); // Allocate matrix for column-wise diagonal covariances for each Gaussian
	fread(c.memptr(), sizeof(double), ndims*ngaus, f); // Read diagonal covariances into row-vector memory


	gmm_diag gmm; // Initialize GMM
	gmm.set_params(m, c, w);

	return(gmm);
}

// Reads a Full GMM from a binary FILE handle
// INPUT:  gmm  --> Map array
// OUTPUT: f    --> File handle
gmm_full readGMMf(FILE *f)
{
	int ngaus; // Number of Gaussians
	int ndims; // Number of Dimensions

	fread(&ngaus, sizeof(int), 1, f); // Read number of Gaussians

	fread(&ndims, sizeof(int), 1, f); // Read number of Dimensions

	rowvec w(ngaus); // Allocate a row-vector
	fread(w.memptr(), sizeof(double), ngaus, f); // Read Weights into row-vector memory

	mat m(ndims,ngaus); // Allocate matrix for column-wise means, Mat(nrows,ncols)
	fread(m.memptr(), sizeof(double), ndims*ngaus, f); // Read Weights into row-vector memory

	cube c(ndims,ndims,ngaus); // Allocate matrix for column-wise diagonal covariances for each Gaussian
	fread(c.memptr(), sizeof(double), ndims*ndims*ngaus, f); // Read diagonal covariances into row-vector memory

	gmm_full gmm; // Initialize GMM
	gmm.set_params(m, c, w);

	return(gmm);
}


//template <typename myGMM>
//// Reads any GMM from a binary FILE handle
//// INPUT:  gmm  --> Map array
//// OUTPUT: f    --> File handle
//myGMM readGMM(FILE *f)
//
//
//
//
//
//
//	myGMM gmm; // Initialize GMM
//

// Get raw Map from binary FILE handle (automatic memory allocation)
// INPUT: f_map --> File handle (already open)
//        meshes --> Meshes array
//        nr    --> Number of shells
// OUTPUT: p_smap --> Size of map [bytes]
//         return --> Map read
float **getMapICOSA(FILE *f_map, mesh **meshes, int nr, int *p_smap)
{
	float **map;
	int smap; // size of map [bytes]

	map = (float **) malloc( sizeof(float *) * nr); // allocate radial dimension (R)
	smap += sizeof(float *) * nr;

	for(int r=0; r<nr; r++) // screen shells (radial bins)
	{
		map[r] = (float *) malloc( sizeof(float) * meshes[r]->ncells); // allocate shell for A residue (ThetaA and PsiA dimensions)
		smap += sizeof(float) * meshes[r]->ncells;
		fread(map[r], sizeof(float), meshes[r]->ncells, f_map); // Read all orientation bins for A residue
	}

	*p_smap = smap;
	return map;
}

// Get raw Map from binary FILE handle (automatic memory allocation)
// INPUT: f_map --> File handle (already open)
//        meshes --> Meshes array
//        nr    --> Number of shells
// OUTPUT: p_smap --> Size of map [bytes]
//         return --> Map read
float ****getMap(FILE *f_map, mesh **meshes, int nr, int *p_smap)
{
	float ****map;
	int smap=0; // size of map [bytes]
	int nc;

	map = (float ****) malloc( sizeof(float ***) * nr); // allocate radial dimension (R)
	smap += sizeof(float ***) * nr;

	for(int r=0; r<nr; r++) // Screen meshes (shells)
	{
		nc = (int) roundf( 2*M_PI / meshes[r]->dchi );

		map[r] = (float ***) malloc( sizeof(float **) * meshes[r]->ncells ); // Allocate dimensions (ThetaA,PsiA) for A residue
		smap += sizeof(float **) * meshes[r]->ncells;

		for(int a=0; a<meshes[r]->ncells; a++)
		{
			map[r][a] = (float **) malloc( sizeof(float *) * meshes[r]->ncells ); // Allocate dimensions (ThetaB,PsiB) for B residue
			smap += sizeof(float *) * meshes[r]->ncells;
			for(int b=0; b<meshes[r]->ncells; b++)
			{
				map[r][a][b] = (float *) malloc( sizeof(float) * nc ); // Allocate cells for Chis
				smap += sizeof(float) * nc;
				for(int c=0; c<nc; c++)
				{
					fread(&map[r][a][b][c], sizeof(float), 1, f_map); // Read all orientation bins for A residue
				}
			}
		}
	}

	*p_smap += smap;
	return map;
}

// Get Order_AVE 4D raw Map from binary FILE handle (automatic memory allocation)
// INPUT:  f_map  --> File handle (already open)
//         nr     --> Number of radial bins
//         nab    --> Number of Alpha or Beta bins
//         ng     --> Number of Gamma bins
// OUTPUT: p_smap --> Size of map [bytes]
//         return --> Map read
float ****getMap(FILE *f_map, int nr, int nab, int ng, int *p_smap)
{
	float ****map;
	int smap = 0; // size of map [bytes]

	map = (float ****) malloc( sizeof(float ***) * nr); // allocate radial dimension (R)
	smap += sizeof(float ***) * nr;

	for(int r=0; r<nr; r++) // Screen meshes (shells)
	{
		map[r] = (float ***) malloc( sizeof(float **) * nab ); // Allocate Alpha bins
		smap += sizeof(float **) * nab;

		for(int a=0; a<nab; a++)
		{
			map[r][a] = (float **) malloc( sizeof(float *) * nab ); // Allocate Beta bins
			smap += sizeof(float *) * nab;
			for(int b=0; b<nab; b++)
			{
				map[r][a][b] = (float *) malloc( sizeof(float) * ng ); // Allocate Gamma bins
				smap += sizeof(float) * ng;
				for(int g=0; g<ng; g++)
				{
					fread(&map[r][a][b][g], sizeof(float), 1, f_map); // Read all orientation bins
				}
			}
		}
	}

	*p_smap += smap;
	return map;
}

// Computes and writes the contacts distribution for a given map. (Equation 12 in ICOSA paper)
void writeTau(char *temp, float **mapna, mesh **meshes, float *br, int nr)
{
	FILE *f_file;
	if( !(f_file = fopen(temp,"w") ) )
	{
		printf( "%s> Error, I can't write into %s text file! Forcing exit!\n", prog, temp );
		exit(1);
	}
	fprintf(f_file,"# %6s %8s %8s\n","Rab","Nobs","Tau");
	float tobs = 0;
	for(int r=0; r<nr; r++) // screen shells
		for(int x=0; x<meshes[r]->ncells; x++)
			tobs += mapna[r][x];
	float vtot = sphereVol(br[nr])-sphereVol(br[0]);
	float factor = tobs/vtot;
	for(int r=0; r<nr; r++) // screen shells
	{
		float obs = 0;
		for(int x=0; x<meshes[r]->ncells; x++)
			obs += mapna[r][x];
		float vshell = ( sphereVol(br[r+1])-sphereVol(br[r]) ); // (all cells are equal area, thus equal volume too...)
		float tau = (obs/vshell) / factor;
		fprintf(f_file,"  %6.2f %8.0f %8.5f\n",(br[r+1]+br[r])/2,obs,tau);
	}
	fclose(f_file);
}

// Write the header of contacts binary file.
void writeContactsHeader(FILE *f_cont, float *xi, float cutoff, char frame_model, int nintfra, long icont)
{
	if( !f_cont )
	{
		printf( "%s> Error, I can't write header of contacts binary file! Forcing exit!\n", "writeContactsHeader");
		exit(1);
	}
	fwrite(&icont, sizeof(long), 1, f_cont); // First data is an integer with the total number of contacts expected in file
	fwrite(&cutoff, sizeof(float), 1, f_cont); // Second data is a float with the distance cutoff used to obtain contacts
	fwrite(&frame_model, sizeof(char), 1, f_cont); // Third data is a char with the frame model used to obtain contacts
	fwrite(xi, sizeof(float), nintfra, f_cont); // Fourth data is a float array with the interaction frame molar fractions
}

// Write contacts into binary file.
void writeContacts(char *file, contact *contacts, float *xi, float cutoff, char frame_model, int nintfra, long icont)
{
	FILE *f_cont; // Binary contacts file
	if( !(f_cont = fopen(file,"wb") ) )
	{
		printf( "%s> Error, I can't create %s binary file! Forcing exit!\n", "writeContacts", file );
		exit(1);
	}
	writeContactsHeader(f_cont, xi, cutoff, frame_model, nintfra, icont);
	fwrite(contacts, sizeof(contact), icont, f_cont); // Remaining data is an array of "contact" structures
	fclose(f_cont);
}


// Read contacts Header from file in binary format (automatic memory allocation)
void readContactsHeader(FILE *f_cont, int nintfra, float **p_xi, float *cutoff, char *frame_model, long *icont)
{
	long nread;
	float *xi;

	fread(icont, sizeof(long), 1, f_cont); // First data is an integer with the total number of contacts expected in file
	fflush(stdout);
	if(icont == NULL) // was "icont <= 0": compares the pointer, not *icont (ISSUES.md, korp-icont); same result
	{
		printf( "%s> Error! Invalid number of contacts found in library: %d  Forcing exit!!!\n", prog, icont );
		exit(1);
	}
	fread(cutoff, sizeof(float), 1, f_cont); // Second data is a float with the distance cutoff used to obtain contacts
	fread(frame_model, sizeof(char), 1, f_cont); // Third data is a char with the frame model used to obtain contacts

	if( !(xi = (float *) malloc( sizeof(float) * nintfra) ) ) // Allocating memory for interaction frame molar fractions
	{
		printf( "%s> Error! Unable to allocate memory for the aminoacid mole fractions. Forcing exit!!!\n", prog);
		exit(1);
	}
	nread = fread(xi, sizeof(float), nintfra, f_cont); // Fourth data is a float array with the interaction frames molar fractions
	if( nread != nintfra )
	{
		printf( "%s> Error! %d molar fractions expected but %d found! Forcing exit!!!\n", prog, nintfra, nread );
		exit(1);
	}

	*p_xi = xi;
}



// Read contacts from file in binary format. (automatic memory allocation)
void readContacts(char *lib_file, contact **p_contacts, float **p_xi, float *cutoff, char *frame_model, int nintfra, long *icont)
{
	long nread;
	contact *contacts;
	float *xi;
	FILE *f_cont; // Binary contacts file
	if( !(f_cont = fopen(lib_file,"rb") ) )
	{
		printf( "%s> Error, I can't read %s binary file! Forcing exit!\n", "readContacts", lib_file );
		exit(1);
	}
	fread(icont, sizeof(long), 1, f_cont); // First data is an integer with the total number of contacts expected in file
	fflush(stdout);
	if(icont == NULL) // was "icont <= 0": compares the pointer, not *icont (ISSUES.md, korp-icont); same result
	{
		printf( "%s> Error! Invalid number of contacts found in library: %d  Forcing exit!!!\n", prog, icont );
		exit(1);
	}
	if( !(xi = (float *) malloc( sizeof(float) * nintfra) ) ) // Allocating memory for interaction frames molar fractions
	{
		printf( "%s> Error! Unable to allocate memory for the aminoacid molar fractions. Forcing exit!!!\n", prog);
		exit(1);
	}
	if( !(contacts = (contact *) malloc( sizeof(contact) * (*icont)) ) ) // Allocating memory for all contacts
	{
		printf( "%s> Error! Unable to allocate memory for the %ld contacts found in library. Forcing exit!!!\n", prog, icont );
		exit(1);
	}
	fread(cutoff, sizeof(float), 1, f_cont); // Second data is a float with the distance cutoff used to obtain contacts
	fread(frame_model, sizeof(char), 1, f_cont); // Third data is a float with the frame model used to obtain contacts
	nread = fread(xi, sizeof(float), nintfra, f_cont); // Fourth data is a float array with the interaction frames molar fractions
	if( nread != nintfra )
	{
		printf( "%s> Error! %d mole fractions expected in %s but %d found! Forcing exit!!!\n", prog, nintfra, lib_file, nread );
		exit(1);
	}
	nread = fread(contacts, sizeof(contact), *icont, f_cont); // Remaining data is an array of "contact" structures
	if( nread != *icont )
	{
		printf( "%s> Error! %ld contacts expected in %s but %d found! Forcing exit!!!\n", prog, icont, lib_file, nread );
		exit(1);
	}
	fclose(f_cont);

	*p_xi = xi;
	*p_contacts = contacts;
}

// Read contacts from file in binary format. (automatic memory allocation)
void readContacts(FILE *f_cont, contact **p_contacts, long icont)
{
	long nread;
	contact *contacts;

	if( !(contacts = (contact *) malloc( sizeof(contact) * icont) ) ) // Allocating memory for all contacts
	{
		printf( "%s> Error! Unable to allocate memory for the %ld contacts. Forcing exit!!!\n", prog, icont );
		exit(1);
	}

	nread = fread(contacts, sizeof(contact), icont, f_cont); // Contat data is an array of "contact" structures
	if( nread != icont )
	{
		printf( "%s> Error! %ld contacts expected but %d found! Forcing exit!!!\n", prog, icont, nread );
		exit(1);
	}

	*p_contacts = contacts;
}



// Read one contact from file in binary format (automatic memory allocation). Header must have been already read.
int readContact(FILE *f_cont, contact *mycontact)
{
	return fread(mycontact, sizeof(contact), 1, f_cont); // Read one contact
}


// Print map as plain text (into FILE*)
// INPUT: f --> File handle (FILE *)
//        map --> 2D map (r,Theta+Psi)
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr --> Number of radial bins
//        nc --> Number of chi bins
//        norm --> Map normalization (for visualization)
void printMap(FILE *f, int **map, mesh **mesh, int nr, int nc, int norm)
{
	int it = 0; // Theta index

	switch(norm)
	{
	case 0:
	{
		int ntot = 0; // Total observations
		for(int r=nr-1; r>=0; r++)
		{
			it = 0; // Theta index
			for(int a=0; a<mesh[r]->ncells; a++)
			{
				ntot += map[r][a];
				if(a >= mesh[r]->icell[it])
				{
					fprintf(f,"\n%3d ", map[r][a]);
					it++; // Next latitude ring (Theta)
				}
				else
					fprintf(f,"%3d ", map[r][a]);
			}
		}
		fprintf(f,"\nTotal number of observations: %d\n",ntot);
	}
	break;

	case 1:
	{
		int ntot = 0; // Total observations
		for(int r=nr-1; r>=0; r++)
			for(int a=0; a<mesh[r]->ncells; a++) // Screen dimensions ThetaA and PsiA
					ntot += map[r][a];
		fprintf(f,"Normalize by total number of observations: %d\n",ntot);

		for(int r=nr-1; r>=0; r++)
		{
			it = 0; // Theta index
			for(int a=0; a<mesh[r]->ncells; a++)
			{
				if(a >= mesh[r]->icell[it])
				{
					fprintf(f,"\n%2.0f ", 100*(float)map[r][a]/ntot);
					it++; // Next latitude ring (Theta)
				}
				else
					fprintf(f,"%2.0f ", 100*(float)map[r][a]/ntot);
			}
		}
	}
	break;

	case 2:
	{
		int nmax = 0; // Maximum number of observations per cell
		for(int r=nr-1; r>=0; r++)
		{
			nmax = 0;
			for(int a=0; a<mesh[r]->ncells; a++) // Screen dimensions ThetaA and PsiA
			{
				if(map[r][a] > nmax)
					nmax = map[r][a];
			}
			fprintf(f,"Normalize by the maximum number of observations in cell [0%%,99%%]: %d\n", nmax);
			nmax++; // forces values range --> [0%,99%]

			it = 0; // Theta index
			for(int a=0; a<mesh[r]->ncells; a++)
			{
				if(a >= mesh[r]->icell[it])
				{
					fprintf(f,"\n%2d ", (int)(100*(float)map[r][a]/nmax));
					it++; // Next latitude ring (Theta)
				}
				else
					fprintf(f,"%2d ", (int)(100*(float)map[r][a]/nmax));
			}
		}
	}
	break;

	case 3:
	{
		int nmax = 0; // Maximum number of observations per cell
		for(int r=nr-1; r>=0; r++)
		{
			nmax = 0;
			for(int a=0; a<mesh[r]->ncells; a++) // Screen dimensions ThetaA and PsiA
			{
				if(map[r][a] > nmax)
					nmax = map[r][a];
			}
			fprintf(f,"Normalize by the maximum number of observations in cell [0,9]: %d\n", nmax);
			nmax++; // forces values range --> [0,9]

			it = 0; // Theta index
			for(int a=0; a<mesh[r]->ncells; a++)
			{
				if(a >= mesh[r]->icell[it])
				{
					if(map[r][a]==0)
						fprintf(f,"\n- ");
					else
						fprintf(f,"\n%1d ", (int)(10*(float)map[r][a]/nmax));
					it++; // Next latitude ring (Theta)
				}
				else
					if(map[r][a]==0)
						fprintf(f,"- ");
					else
						fprintf(f,"%1d ", (int)(10*(float)map[r][a]/nmax));
			}
		}
	}
	break;

	case 4:
	case 5:
	{
		int nmax = 0; // Maximum number of observations per cell
		int ntot = 0; // Total number of observations
		for(int r=nr-1; r>=0; r--)
		{
			nmax = 0;
			for(int a=0; a<mesh[r]->ncells; a++) // Screen dimensions ThetaA and PsiA
			{
				ntot += map[r][a];
				if(map[r][a] > nmax)
					nmax = map[r][a];
			}
			fprintf(f,"Total observations in shell [#]: %d\nNormalize by the maximum observations in cell [#]: %d\n",ntot,nmax);
			nmax++; // forces values range --> [0,9]

			int a;
			int maxlen = mesh[r]->ncellsring[mesh[r]->nring/2]; // length of the longest ring
			for(int it=0; it<mesh[r]->nring; it++) // screen rings
			{
				// Print the required white-spaces
				if(maxlen % 2 == 1) // Odd longest ring
				{
					for(int x=0; x<(maxlen-mesh[r]->ncellsring[it])/2; x++)
						fprintf(f,"  ");
					if(mesh[r]->ncellsring[it] % 2 == 0)
						fprintf(f," ");
				}
				else // Even longest ring
				{
					for(int x=0; x<(maxlen-mesh[r]->ncellsring[it])/2; x++)
						fprintf(f,"  ");
					if(mesh[r]->ncellsring[it] % 2 == 1)
						fprintf(f," ");
				}

				// Print left half
				for(int ip=mesh[r]->ncellsring[it]/2+1; ip < mesh[r]->ncellsring[it]; ip++)
				{
					a = mesh[r]->icell[it] + ip; // index of first cell of current ring + index of current cell in current ring

					if(map[r][a]==0)
						fprintf(f,"- ");
					else
						fprintf(f,"%1d ", (int)(10*(float)map[r][a]/nmax));
				}
				// Print right half
				for(int ip=0; ip <= mesh[r]->ncellsring[it]/2; ip++)
				{
					a = mesh[r]->icell[it] + ip; // index of first cell of current ring + index of current cell in current ring

					if(map[r][a]==0)
						fprintf(f,"- ");
					else
						fprintf(f,"%1d ", (int)(10*(float)map[r][a]/nmax));
				}
				fprintf(f,"\n");

			}
		}
	}
	break;
	}

	fprintf(f,"\n");
}


// Print 3D map as plain text (into FILE*)
// INPUT: f --> File handle (FILE *)
//        map --> 2D map (r,Theta+Psi)
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr --> Number of radial bins
//        nc --> Number of chi bins
//        norm --> Map normalization (for visualization)
void printMap(FILE *f, float **map, mesh **mesh, int nr, int nc, int norm)
{
	int it = 0; // Theta index
	float tot = 0; // Total density
	float max = 0; // Maximum number of observations per cell

	switch(norm)
	{
	case 0:
	{
		for(int r=nr-1; r>=0; r--)
		{
			it = 0; // Theta index
			for(int a=0; a<mesh[r]->ncells; a++)
			{
				tot += map[r][a];
				if(a >= mesh[r]->icell[it])
				{
					fprintf(f,"\n%3.1f ", map[r][a]);
					it++; // Next latitude ring (Theta)
				}
				else
					fprintf(f,"%3.1f ", map[r][a]);
			}
		}
		fprintf(f,"Total density: %d\n",tot);
	}
	break;

	case 1:
	{
		for(int r=nr-1; r>=0; r--)
		{
			for(int a=0; a<mesh[r]->ncells; a++) // Screen dimensions ThetaA and PsiA
					tot += map[r][a];
			fprintf(f,"Normalize by total density: %f",tot);

			it = 0; // Theta index
			for(int a=0; a<mesh[r]->ncells; a++)
			{
				if(a >= mesh[r]->icell[it])
				{
					fprintf(f,"\n%3.1f ", 100*map[r][a]/tot);
					it++; // Next latitude ring (Theta)
				}
				else
					fprintf(f,"%3.1f ", 100*map[r][a]/tot);
			}
			fprintf(f,"\n");
		}
	}
	break;

	case 2:
	{
		for(int r=nr-1; r>=0; r--)
		{
			max = 0.0;
			for(int a=0; a<mesh[r]->ncells; a++) // Screen dimensions ThetaA and PsiA
			{
				if(fabsf(map[r][a]) > max)
					max = fabsf(map[r][a]);
			}
			fprintf(f,"Normalize by the maximum number of observations in cell [0%%,99%%]: %f\n", max);

			it = 0; // Theta index
			for(int a=0; a<mesh[r]->ncells; a++)
			{
				if(a >= mesh[r]->icell[it])
				{
					fprintf(f,"\n%2.0f ", (int)(100*map[r][a]/max));
					it++; // Next latitude ring (Theta)
				}
				else
					fprintf(f,"%2.0f ", (int)(100*(float)map[r][a]/max));
			}
		}
	}
	break;

	case 3:
	{
		for(int r=nr-1; r>=0; r--)
		{
			max = 0.0;
			for(int a=0; a<mesh[r]->ncells; a++) // Screen dimensions ThetaA and PsiA
			{
				if(fabsf(map[r][a]) > max)
					max = fabsf(map[r][a]);
			}
			fprintf(f,"Normalize by the maximum number of observations in cell [0,9]: %f\n", max);

			it = 0; // Theta index
			for(int a=0; a<mesh[r]->ncells; a++)
			{
				if(a >= mesh[r]->icell[it])
				{
					if(map[r][a]==0)
						fprintf(f,"\n- ");
					else
						fprintf(f,"\n%1.0f ", (int)(10*map[r][a]/max));
					it++; // Next latitude ring (Theta)
				}
				else
					if(map[r][a]==0)
						fprintf(f,"- ");
					else
						fprintf(f,"%1.0f ", (int)(10*map[r][a]/max));
			}
		}
	}
	break;

	case 4: // Globe-like and Normalized
	{
		for(int r=nr-1; r>=0; r--)
		{
			tot = 0.0;
			max = 0.0;
			for(int a=0; a<mesh[r]->ncells; a++) // Screen dimensions ThetaA and PsiA
			{
				tot += map[r][a];
				if(fabsf(map[r][a]) > max)
					max = fabsf(map[r][a]);
			}
			fprintf(f,"Total observations in shell [#]: %f\nNormalize by the maximum observations in cell [#]: %f\n",tot,max);

			int a;
			int maxlen = mesh[r]->ncellsring[mesh[r]->nring/2]; // length of the longest ring
			for(int it=0; it<mesh[r]->nring; it++) // screen rings
			{
				// Print the required white-spaces
				if(maxlen % 2 == 1) // Odd longest ring
				{
					for(int x=0; x<(maxlen-mesh[r]->ncellsring[it])/2; x++)
						fprintf(f,"    ");
					if(mesh[r]->ncellsring[it] % 2 == 0)
						fprintf(f,"  ");
				}
				else // Even longest ring
				{
					for(int x=0; x<(maxlen-mesh[r]->ncellsring[it])/2; x++)
						fprintf(f,"    ");
					if(mesh[r]->ncellsring[it] % 2 == 1)
						fprintf(f,"  ");
				}

				// Print left half
				for(int ip=mesh[r]->ncellsring[it]/2+1; ip < mesh[r]->ncellsring[it]; ip++)
				{
					a = mesh[r]->icell[it] + ip; // index of first cell of current ring + index of current cell in current ring

					if(map[r][a]==0)
						fprintf(f,"- ");
					else
						fprintf(f,"%3.0f ", 10*map[r][a]/max);
				}
				// Print right half
				for(int ip=0; ip <= mesh[r]->ncellsring[it]/2; ip++)
				{
					a = mesh[r]->icell[it] + ip; // index of first cell of current ring + index of current cell in current ring

					if(map[r][a]==0)
						fprintf(f,"- ");
					else
						fprintf(f,"%3.0f ", 10*map[r][a]/max);
				}
				fprintf(f,"\n");

			}
		}
	}
	break;

	case 5: // Globe-like and Not normalized
	{
		for(int r=nr-1; r>=0; r--)
		{
			int a;
			int maxlen = mesh[r]->ncellsring[mesh[r]->nring/2]; // length of the longest ring
			for(int it=0; it<mesh[r]->nring; it++) // screen rings
			{
				// Print the required white-spaces
				if(maxlen % 2 == 1) // Odd longest ring
				{
					for(int x=0; x<(maxlen-mesh[r]->ncellsring[it])/2; x++)
						fprintf(f,"      ");
					if(mesh[r]->ncellsring[it] % 2 == 0)
						fprintf(f,"   ");
				}
				else // Even longest ring
				{
					for(int x=0; x<(maxlen-mesh[r]->ncellsring[it])/2; x++)
						fprintf(f,"      ");
					if(mesh[r]->ncellsring[it] % 2 == 1)
						fprintf(f,"   ");
				}

				// Print left half
				for(int ip=mesh[r]->ncellsring[it]/2+1; ip < mesh[r]->ncellsring[it]; ip++)
				{
					a = mesh[r]->icell[it] + ip; // index of first cell of current ring + index of current cell in current ring

					if(map[r][a]==0.0)
						fprintf(f,"  -   ");
					else
						fprintf(f,"%5.2f ", map[r][a]);
				}
				// Print right half
				for(int ip=0; ip <= mesh[r]->ncellsring[it]/2; ip++)
				{
					a = mesh[r]->icell[it] + ip; // index of first cell of current ring + index of current cell in current ring

					if(map[r][a]==0.0)
						fprintf(f,"  -   ");
					else
						fprintf(f,"%5.2f ", map[r][a]);
				}
				fprintf(f,"\n");

			}
		}
	}
	break;

	}

	fprintf(f,"\n");
}

// Print Order_AVE 4D raw Map
// INPUT:  f      --> Output FILE handle
//         map    --> 4D map
//         nr     --> Number of radial bins
//         nab    --> Number of Alpha or Beta bins
//         ng     --> Number of Gamma bins
void printMap(FILE *f, float ****map, int nr, int nab, int ng)
{
	for(int r=0; r<nr; r++) // Screen meshes (shells)
	{
		fprintf(f,"\nDistance bin index: %2d\n",r);
		for(int a=0; a<nab; a++)
			for(int b=0; b<nab; b++)
				fprintf(f,"    a%db%d",a,b);
		fprintf(f,"\n");

		for(int g=0; g<ng; g++)
		{
			for(int a=0; a<nab; a++)
			{
				for(int b=0; b<nab; b++)
				{
					fprintf(f," %7.3f",map[r][a][b][g]);
				}
			}
			fprintf(f,"\n");
		}
	}

}


// Dump meshes into binary FILE
// INPUT: meshes --> Meshes array
//        nr     --> Number of shells
//        f_map  --> File handle
void dumpMeshes(mesh **meshes, int nr, FILE *f_map)
{
	for(int i=0; i<nr; i++) // Screen shells
	{
		fwrite(&meshes[i]->ncells, sizeof(int), 1, f_map);                   // 1 INT --> Number of cells (total)
		fwrite(&meshes[i]->nring, sizeof(int), 1, f_map);                    // 2 INT --> Number of rings
		fwrite(meshes[i]->ncellsring, sizeof(int), meshes[i]->nring, f_map); // 3 Array of INTs --> Number of cells per ring
		fwrite(meshes[i]->icell, sizeof(int), meshes[i]->nring, f_map);      // 4 Array of INTs --> Index of the first cell per ring
		fwrite(meshes[i]->theta, sizeof(float), meshes[i]->nring, f_map);    // 5 Array of FLOATs --> Theta angles per ring
		fwrite(meshes[i]->dpsi, sizeof(float), meshes[i]->nring, f_map);     // 6 Array of FLOATs -->  Psi increment per ring
		fwrite(&meshes[i]->dchi, sizeof(float), 1, f_map);     				 // 7 FLOAT -->  Chi increment per shell
	}
}

// Write header data into map file (common to Binned maps and GMM)
void writeMapHeader(FILE *f_map, int dimensions, float cutoff, char frame_model, int nonbonding, int nonbonding2, float bonding_factor, int ngauss, bool fullgauss, bool use_ji, bool each_bonding)
{
	int dummyint=0;
	char char_true=1;
	char char_false=0;

	fwrite(&dimensions, sizeof(int), 1, f_map); // Number of dimensions (3- or 6-D)
	fwrite(&cutoff, sizeof(float), 1, f_map); // Distance Cutoff used in map
	fwrite(&frame_model, sizeof(char), 1, f_map); // Frame model
	fwrite(&nonbonding, sizeof(int), 1, f_map);
	fwrite(&nonbonding2, sizeof(int), 1, f_map);
	fwrite(&bonding_factor, sizeof(float), 1, f_map);
	fwrite(&ngauss, sizeof(int), 1, f_map); // Enables GMM stuff

	if(fullgauss)
		fwrite(&char_true, sizeof(char), 1, f_map); // Enables Full GMM stuff
	else
		fwrite(&char_false, sizeof(char), 1, f_map); // Enables Diagonal GMM stuff

	// Use ji (1) or Not-use ji (0) interactions (only for 3D)
	if(use_ji)
		fwrite(&char_true, sizeof(char), 1, f_map);
	else
		fwrite(&char_false, sizeof(char), 1, f_map);

	if(each_bonding)
		fwrite(&char_true, sizeof(char), 1, f_map);
	else
		fwrite(&char_false, sizeof(char), 1, f_map);

	fwrite(&char_false, sizeof(char), 1, f_map);
	fwrite(&dummyint, sizeof(int), 1, f_map);
	fwrite(&dummyint, sizeof(int), 1, f_map);
}

// Write mesh data into map file
void writeMeshes(FILE *f_map, mesh **meshes, int nr, float *br, int *scell, float dchi)
{
	fwrite(&nr, sizeof(int), 1, f_map); // 3rd data is an integer with the Number of radial bins expected in file
	fwrite(br, sizeof(float), nr+1, f_map); // 4th, "nr+1" data is an array of floats with the Boundaries of radial bins
	fwrite(scell, sizeof(int), nr, f_map); // 5th, "nr" data is an array of integers with the Number of cells within each shell
	dumpMeshes(meshes, nr, f_map); // Dump meshes into binary FILE
}

// Write mesh data into map file
//  nr  --> Number of radial bins
//  br  --> Boundaries for radial bins
//  nab --> Number of Alpha or Beta bins
//  ng  --> Number of Gamma bins
void writeMeshOA(FILE *f_map, int nr, float *br, int nab, int ng)
{
	fwrite(&nr, sizeof(int), 1, f_map); // integer with the Number of radial bins expected in file
	fwrite(br, sizeof(float), nr+1, f_map); // array of floats with the Boundaries of radial bins
	fwrite(&nab, sizeof(int), 1, f_map); // integer with the Number of Alpha or Beta bins expected in file
	fwrite(&ng, sizeof(int), 1, f_map); // integer with the Number of Gamma bins expected in file
}


// Read header data into map file (common to Binned maps and GMM)
void readMapHeader(FILE *f_map, int *dimensions, float *cutoff, char *frame_model, int *nonbonding, int *nonbonding2, float *bonding_factor, int *ngauss, bool *fullgauss, bool *use_ji, bool *each_bonding)
{
	fread(dimensions, sizeof(int), 1, f_map); // Number of dimensions (3- or 6-D)
	fread(cutoff, sizeof(float), 1, f_map); // Distance Cutoff used in map
	fread(frame_model, sizeof(char), 1, f_map); // Frame model used to obtain contacts
	fread(nonbonding, sizeof(int), 1, f_map); // Lower cutoff (nb < |i-j|)
	fread(nonbonding2, sizeof(int), 1, f_map); // Upper cutoff (|i-j| < nb2)
	fread(bonding_factor, sizeof(float), 1, f_map); // Bonding map factor

	// Mon: Add here --symNB and/or --useJI ????
	fread(ngauss, sizeof(int), 1, f_map); // Number of GMM gaussians (<=0 for Binned maps)

	char dummychar;
	fread(&dummychar, sizeof(char), 1, f_map); // Full (1) or Diagonal (0) gaussians
	if(dummychar > 0)
		*fullgauss = true; // Set either true or false for using Full (asymmetric) or Diagonal (spherical) Gaussian functions in the GMM
	else
		*fullgauss = false; // Set either true or false for using Full (asymmetric) or Diagonal (spherical) Gaussian functions in the GMM

	fread(&dummychar, sizeof(char), 1, f_map); // Use ji (1) or Not-use ji (0) interactions (only for 3D)
	if(dummychar > 0)
		*use_ji= true; // Set either true or false for using ji (1) or Not-using ji (0) interactions (only for 3D)
	else
		*use_ji = false; // Set either true or false for using ji (1) or Not-using ji (0) interactions (only for 3D)

	fread(&dummychar, sizeof(char), 1, f_map); // "Each bonding", to separate bonding contacts (i+1, i+2, etc...)
	if(dummychar > 0)
		*each_bonding = true; // Set either true or false for using ji (1) or Not-using ji (0) interactions (only for 3D)
	else
		*each_bonding = false; // Set either true or false for using ji (1) or Not-using ji (0) interactions (only for 3D)

	fread(&dummychar, sizeof(char), 1, f_map); // Some extra unused char... for future use

	int dummyint;
	fread(&dummyint, sizeof(int), 1, f_map); // Some extra unused integer... for future use
	fread(&dummyint, sizeof(int), 1, f_map); // Some extra unused integer... for future use
}

// Read meshes and related variables
mesh **readMeshes(FILE *f_map, int *nr, float *br, int **scell )
{
	// Getting "nr" from Map file
	fread(nr, sizeof(int), 1, f_map); // 3rd data is an integer with the Number of radial bins expected in file
	// Getting "br" from Map file
	fread(br, sizeof(float), *nr+1, f_map); // 4th, "nr+1" data is an array of floats with the Boundaries of radial bins
	// Computing Number of cells in each shell
	*scell = (int *) malloc( sizeof(int) * (*nr) );
	fread(*scell, sizeof(int), *nr, f_map); // 5th, "nr" data is an array of integers with the Number of cells within each shell

	// Get meshes
	mesh **meshes;
	meshes = getMeshes(f_map, *nr);
	return meshes;
}


// Read Order_AVE's radial boundaries and number or radial, alpha, beta, or gamma bins
//  nr  --> Number of radial bins
//  br  --> Boundaries for radial bins
//  nab --> Number of Alpha or Beta bins
//  ng  --> Number of Gamma bins
void readMeshOA(FILE *f_map, int *nr, float *br, int *nab, int *ng)
{
	// Getting "nr" from Map file
	fread(nr, sizeof(int), 1, f_map); // integer with the Number of radial bins expected in file
	// Getting "br" from Map file
	fread(br, sizeof(float), *nr+1, f_map); // array of floats with the Boundaries of radial bins
	// Getting "nab" from Map file
	fread(nab, sizeof(int), 1, f_map); // integer with the Number of Alpha or Beta bins expected in file
	// Getting "ng" from Map file
	fread(ng, sizeof(int), 1, f_map); // integer with the Number of Gamma bins expected in file
}

// Get raw meshes from binary FILE (automatic memory allocation)
// INPUT: f_map --> File handle (already open)
//        nr    --> Number of shells
// OUTPUT: Meshes array read
mesh **getMeshes(FILE *f_map, int nr)
{
	mesh **meshes;
	if( !(meshes = (mesh **) malloc( sizeof(mesh *) * nr ) ) )
	{
		fprintf(stderr,"getMeshes> Memory Error in %d shells allocation, forcing exit!\n",nr);
		exit(1);
	}

	for(int i=0; i<nr; i++) // Screen shells
	{
		if( !(meshes[i] = (mesh *) malloc( sizeof(mesh) ) ) )
		{
			fprintf(stderr,"getMeshes> Memory Error in mesh structure allocation, forcing exit!\n");
			exit(1);
		}

		fread(&meshes[i]->ncells, sizeof(int), 1, f_map);                   // 1 INT --> Number of cells (total)
		fread(&meshes[i]->nring, sizeof(int), 1, f_map);                    // 2 INT --> Number of rings
		meshes[i]->ncellsring = (int *) malloc( sizeof(int) * meshes[i]->nring); // Memory allocation
		fread(meshes[i]->ncellsring, sizeof(int), meshes[i]->nring, f_map); // 3 Array of INTs --> Number of cells per ring
		meshes[i]->icell = (int *) malloc( sizeof(int) * meshes[i]->nring); // Memory allocation
		fread(meshes[i]->icell, sizeof(int), meshes[i]->nring, f_map);      // 4 Array of INTs --> Index of the first cell per ring
		meshes[i]->theta = (float *) malloc( sizeof(float) * meshes[i]->nring); // Memory allocation
		fread(meshes[i]->theta, sizeof(float), meshes[i]->nring, f_map);    // 5 Array of FLOATs --> Theta angles per ring
		meshes[i]->dpsi = (float *) malloc( sizeof(float) * meshes[i]->nring); // Memory allocation
		fread(meshes[i]->dpsi, sizeof(float), meshes[i]->nring, f_map);     // 6 Array of FLOATs -->  Psi increment per ring
		fread(&meshes[i]->dchi, sizeof(float), 1, f_map);     				// 7 FLOAT -->  Chi increment per shell
	}

	return meshes;
}



// Plots in GNUplot meshing data for a single spherical mesh.
//   INPUT:  mymesh --> Mesh structure with: ncells (Number of constant areas), ncellsring (Number of cells per ring),
//                                           theta (Theta Latitudes [rad]), dpsi (Psi increment per ring [rad]).
//           r      --> Sphere radius [A]
//           header --> Set true or false to include or not gnuplot command, respectively. (Default=true)
//   OUTPUT: f --> FILE handle for output
void plotMesh(mesh *mymesh, float r, FILE *f, bool header)
{
	float longi,mxi,myi,mzi,mxi2,myi2,mzi2,mxi3,myi3,mxi4,myi4,slai,slas;
	if(header)
		fprintf(f,"set view equal xyz\nsplot \"-\" u 1:2:3 w l\n"); // GNUPLOT:    splot "./mesh.txt" u 1:2:3 w l
	for(int i = 0; i < mymesh->nring-2; i++) // Screen rings but first/last (1 cap each) (Theta)
	{
		slai = sinf(mymesh->theta[i]); // sin(Theta) initial
		slas = sinf(mymesh->theta[i+1]); // sin(Theta) final
		mzi = r * cosf(mymesh->theta[i]); // cos(Theta) initial
		mzi2 = r * cosf(mymesh->theta[i+1]); // cos(Theta) final

		mxi3 = r * slai;
		myi3 = 0.0;
		mxi4 = r * slas;
		myi4 = 0.0;

		for(int j = 1; j <= mymesh->ncellsring[i+1]; j++) // Screen cells in each ring (Psi)
		{
			longi = j * mymesh->dpsi[i+1];
			mxi = r * slai * cosf(longi);
			mxi2 = r * slas * cosf(longi);
			myi = r * slai * sinf(longi);
			myi2 = r * slas * sinf(longi);

			fprintf(f,"%9f %9f %9f\n%9f %9f %9f\n\n\n",mxi,myi,mzi,mxi2,myi2,mzi2); // Meridian segment
			fprintf(f,"%9f %9f %9f\n%9f %9f %9f\n\n\n",mxi,myi,mzi,mxi3,myi3,mzi); // Parallel segment
			fprintf(f,"%9f %9f %9f\n%9f %9f %9f\n\n\n",mxi2,myi2,mzi2,mxi4,myi4,mzi2); // Parallel segment

			mxi3 = mxi;
			mxi4 = mxi2;
			myi3 = myi;
			myi4 = myi2;
		}
	}

}


// Plots in GNUplot meshing data for all spherical meshes in an array of meshes
//   INPUT:  **meshes --> Array of meshes with: ncells (Number of constant areas), ncellsring (Number of cells per ring),
//                                            theta (Theta Latitudes [rad]), dpsi (Psi increment per ring [rad]).
//           nm       --> Number of meshes
//           *r       --> Sphere radius array [A]
//   OUTPUT: file     --> Output filename
void plotMeshes(mesh **meshes, int nm, float *r, char *file)
{
	FILE *f_plot;
	f_plot = fopen(file,"w");
	for(int i=0; i < nm; i++)
		plotMesh(meshes[i], r[i+1], f_plot);
	plotMesh(meshes[0], r[0], f_plot);
	fclose(f_plot);
}


// Showing all data relevant of a single mesh
//  m --> mesh
//  f --> file handle for ouput (stdout by default)
void showMesh(mesh *m, FILE *f)
{
	fprintf(f,"thetas:");
	for(int ita=0; ita < m->nring; ita++)
		fprintf(f," %f",m->theta[ita]);
	fprintf(f,"\n");
}

// Showing all data relevant of a single mesh
//  ms --> meshes array
//  nm --> number of meshes
//  f --> file handle for ouput (stdout by default)
void showMeshes(mesh **ms, int nm, FILE *f)
{
	fprintf(f,"Meshes:\n");
	for(int r=0; r<nm; r++) // Screen meshes (shells)
	{
		fprintf(f,"r= %d  ",r);
		showMesh(ms[r],f);
	}
}

// Read one Weights Map from file (automatic memory allocation)
//   wmap_file ---> Weights Map file name
//   aa2i      ---> Aminoacid one-letter code to our integer mapping
float **read_wmap(char *wmap_file, char *aa2i)
{
	// Allocate the 20x20 output float map
	float **wmap;
	wmap = (float **) malloc(sizeof(float *) * 20);
	for(int i=0; i<20; i++)
		wmap[i] = (float *) malloc(sizeof(float) * 20);

	// Open for reading the plain text input file
	FILE *f;
	if( (f = fopen(wmap_file,"r")) == NULL)
	{
		fprintf(stderr,"%s> Input file %s could not be opened... Forcing exit!\n",prog,wmap_file);
		exit(1);
	}
	// File opening check passed...

	// Read the plain text input file
	int nscan = 0;
	char myline[1024];
	char xy[30];
	float factor;
	while( fgets(myline,1024,f) )
	{
		if(myline[0] != '#')
		{
			nscan = sscanf(myline,"%s %f", xy, &factor);
			if(nscan != 2) // 2 values must be successfully read
			{
				fprintf(stderr,"%s> Invalid format in line: %s\n Forcing exit!\n",prog,myline);
				exit(1);
			}
			wmap[ aa2i[ xy[0] ] ][ aa2i[ xy[1] ] ] = factor;  // i-j different
			wmap[ aa2i[ xy[1] ] ][ aa2i[ xy[0] ] ] = factor;  // i-j and j-i the same
		}
	}

	return wmap;
}

// Dump Weights Map into "f" file-handle
//    wmap ---> Weights map (input)
//    f    ---> File handle (output)
void dump_wmap(float **wmap, FILE *f)
{
	for(int i=0; i<20; i++)
	{
		for(int j=0; j<20; j++)
			fprintf(f,"%4.1f ",wmap[i][j]);
		fprintf(f,"\n");
	}

}


// Reads the STRIDE program (Secondary Structure) output file. Returns the number of residues read.
// (automatic memory allocation)
//   file --> Stride file name
//   ss   --> Secondary Structure (one-letter code: H:helix, E:sheet, C:coil, G:310helix, T:turn)
//   area --> Solvent accessible surface
//   rel  --> Use relative SAS (by default relative)
int read_stride(char *file, char **p_ss, float **p_area, bool rel)
{
	// Allocate the 20x20 output float map
	float *area;
	char *ss;

	// Tien, M. Z.; Meyer, A. G.; Sydykova, D. K.; Spielman, S. J.; Wilke, C. O. (2013).
	// "Maximum allowed solvent accessibilites of residues in proteins". PLOS ONE. 8 (11): e80635.
	// doi:10.1371/journal.pone.0080635. PMC 3836772. PMID 24278298.
	// https://en.wikipedia.org/wiki/Relative_accessible_surface_area#cite_note-Tien_etal2013-1
	//	Alanine 	129.0 	121.0 	113.0 	118.1
	//	Arginine 	274.0 	265.0 	241.0 	256.0
	//	Asparagine 	195.0 	187.0 	158.0 	165.5
	//	Aspartate 	193.0 	187.0 	151.0 	158.7
	//	Cysteine 	167.0 	148.0 	140.0 	146.1
	//	Glutamate 	223.0 	214.0 	183.0 	186.2
	//	Glutamine 	225.0 	214.0 	189.0 	193.2
	//	Glycine 	104.0 	 97.0 	 85.0 	 88.1
	//	Histidine 	224.0 	216.0 	194.0 	202.5
	//	Isoleucine 	197.0 	195.0 	182.0 	181.0
	//	Leucine 	201.0 	191.0 	180.0 	193.1
	//	Lysine 		236.0 	230.0 	211.0 	225.8
	//	Methionine 	224.0 	203.0 	204.0 	203.4
	//	Phenylalanine 240	228.0 	218.0 	222.8
	//	Proline 	159.0 	154.0 	143.0 	146.8
	//	Serine 		155.0 	143.0 	122.0 	129.8
	//	Threonine 	172.0 	163.0 	146.0 	152.5
	//	Tryptophan 	285.0 	264.0 	259.0 	266.3
	//	Tyrosine 	263.0 	255.0 	229.0 	236.8
	//	Valine 		174.0 	165.0 	160.0 	164.5
	const char aa3[20][4] = { "ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL" };
	float aaa[] = { 129, 274, 195, 193, 167, 223, 225, 104, 224, 197, 201, 236, 224, 240, 159, 155, 172, 285, 263, 174 }; // Tien et al. 2013 (theoretical)

	// Open for reading the plain text input file
	FILE *f;
	if( (f = fopen(file,"r")) == NULL)
	{
		fprintf(stderr,"%s> Input file %s could not be opened... Forcing exit!\n",prog,file);
		exit(1);
	}
	// File opening check passed...

	// Count the number of residues from file
	int nres = 0;
	char myline[1024];
	while( fgets(myline,1024,f) )
		if( strncmp(myline,"ASG",3) == 0 ) // ASG tag indicates "Detailed secondary structure assignment" region
			nres++;
	fseek(f, 0, SEEK_SET); // Rewind file handle...

	ss = (char *) malloc( sizeof(char) * nres );
	area = (float *) malloc( sizeof(float) * nres);

	// Read the plain text input file
	int nscan = 0;
	char seq[10];
	float myarea = 0.0;
	float aarea = 0.0;
	int index = 0;
	while( fgets(myline,1024,f) )
	{
		if( strncmp(myline,"ASG",3) == 0 ) // ASG tag indicates "Detailed secondary structure assignment" region
		{
			if(rel) // Relative Area
			{
				nscan = sscanf(myline,"%*s %s %*c %*d %*d %c %*s %*f %*f %f %*s", &seq, &ss[index], &myarea);

				if(nscan != 3)
				{
					fprintf(stderr,"Error, nscan is not 3 (nscan= %d). Exit!\n", nscan);
					exit(1);
				}

				// Get maximum area for current aminoacid from table
				// https://en.wikipedia.org/wiki/Relative_accessible_surface_area#cite_note-Tien_etal2013-1
				aarea = 0.0;
				for(int i=0; i<20; i++)
				{
					if( strncmp(seq,aa3[i],3) == 0 )
					{
						aarea = aaa[i]; // Get the maximum AminoAcid Area for normalization
						break;
					}
				}
				if( aarea <= 0 )
				{
					fprintf(stderr, "read_stride> Sorry, aarea= %f <= 0 forcing exit!\n", aarea);
					exit(1);
				}

				area[index] = 100 * myarea / aarea;
			}
			else // Absolute Area
			{
				nscan = sscanf(myline,"%*s %*s %*c %*s %*s %c %*s %*f %*f %f", &ss[index], &area[index]);

				if(nscan != 2) // 2 values must be successfully read
				{
					fprintf(stderr,"%s> nscan= %d. Invalid format in line:\n%s\nForcing exit!\n",prog,nscan,myline);
					exit(1);
				}
			}


			index++;
		}
	}
	fclose(f); // close file

	*p_ss = ss;
	*p_area = area;
	return index;
}
