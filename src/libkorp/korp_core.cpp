/*
 * korp_core.cpp
 *
 *  Created on: May 30, 2017
 *      Author: mon
 */

#include "korp_core.h"




// Make frame from residue index and N, CA, and C reference coordinates.
//  f      --> Pointer to the frame (already allocated)
//  i      --> Residue index (>0 indicates Intra-chain, and <0 Other-chain)
//  t      --> Frame type (according to mapping)
//  n,ca,c --> Reference coordinates of the framework (ca for distances and n,ca,c for frame reference system)
void makeFrame(frame *f, int i, char t, float *n, float *ca, float *c)
{
	float r12[3],r13[3];

	f->i = i; // Residue index for current frame  (>0 indicates Intra-chain, and <0 Other-chain)
	f->t = t; // Frame type
	f->p[0] = ca[0]; // Residue position for current frame
	f->p[1] = ca[1]; // Residue position for current frame
	f->p[2] = ca[2]; // Residue position for current frame

	// Compute residue frames (Eq.1 from GOAP's paper Zhou and Skolnik 2011. A1=N, A=CA, A2=C)
	diff3D(n,ca,r12);
	diff3D(c,ca,r13);
	sum3D(r12, r13, f->vz);
	normalize3D(f->vz); // Vz computed
	cross3D(f->vz,r13,f->vy);
	normalize3D(f->vy); // Vy computed
	cross3D(f->vy,f->vz,f->vx); // Vx computed
}

// Computes the 5 internal coordinates (all 6 except distance) between A and B interacting frames
//  fa,fb --> interacting frame pointers
//  ta,tb --> Theta angles
//  pa,pb --> Psi angles
//  chi   --> Chi angle
void frames2ic(frame *fa, frame *fb, float *ta, float *tb, float *pa, float *pb, float *chi)
{
//	Tcoor rab,rba,v1,v2,urab;
	Tcoor rab,rba,v1,v2;


	// Local coordinates "a"
	diff3D(fb->p,fa->p,rab); // b-a = rab

	// Local coordinates "b"
	diff3D(fa->p,fb->p,rba); // a-b = rba

	// Angles between vectors Rab and Vz for a and b residues (Theta_a and Theta_b)
	*ta = ang3D(fa->vz,rab); // "90" is required for Gnuplot's spherical mapping (set map spherical)
	*tb = ang3D(fb->vz,rba); // "90" is required for Gnuplot's spherical mapping (set map spherical)


	// Angles between the projection of Rab into the plane Vx-Vy and vector Vx (Psi_a and Psi_b)
	proj3D(rab,fa->vz,v1); // V1 = projection of Rab into Vz
	diff3D(rab,v1,v2); // V2 = projection of Rab into Vx-Vy plane
	*pa = ang3D(fa->vx,v2);
	if( dot3D(fa->vy,v2) < 0.0 )
		*pa *= -1.0;
	*pa += M_PI;

	proj3D(rba,fb->vz,v1); // V1 = projection of Rab into Vz
	diff3D(rba,v1,v2); // V2 = projection of Rab into Vx-Vy plane
	*pb = ang3D(fb->vx,v2);
	if( dot3D(fb->vy,v2) < 0.0 )
		*pb *= -1.0;
	*pb += M_PI;

	// Dihedral angle Chi between Vz vectors wrt Rab

	normalize3D(rab);

	// Using "Negative" version to reverse fa->vz to obtain three "consecutive" vectors (fa->vz, urab, fb->vz)
	// BUG: 26/4/2018
	*chi = M_PI + dihedral3DunitN(fa->vz, rab, fb->vz);


}

// Computes the 3 internal coordinates for the Order_AVE like potentials between (i,ir) and (j,jr) interacting frames
//  i,j   --> interacting atom coordinates (previously employed in distance evaluation)
//  ir,jr --> reference atoms to define the reference frame vector
//  a,b,g --> Alpha, Beta and Gamma angles
void frames2ic_OA(Tcoor i, Tcoor j, Tcoor ir, Tcoor jr, float *a, float *b, float *g)
{
	Tcoor rab,rba,iri,jrj,iir;



	// Local coordinates "i"
	diff3D(i,j,rab); // i-j = rab
	diff3D(ir,i,iri); // ir-i = iri
	diff3D(i,ir,iir); // i-ir = iir

	// Local coordinates "j"
	diff3D(j,i,rba); // j-i = rba
	diff3D(jr,j,jrj); // jr-j = jrj

	// Angles between iri and jrj vectors wrt Rab
	*a = ang3D(iri,rba); // "90" is required for Gnuplot's spherical mapping (set map spherical)
	*b = ang3D(jrj,rab); // "90" is required for Gnuplot's spherical mapping (set map spherical)

	// Dihedral angle Gamma between iri and jrj vectors wrt Rab
	normalize3D(iir);
	normalize3D(jrj);
	normalize3D(rba);
	*g = M_PI - dihedral3Dunit(iir, rba, jrj); // ir-->i, i-->j, j-->jr
}

// Return the 4D bin indices from one Order_AVE contact (INT version)
//   INPUT:   c      --> Contact
//            br     --> Boundaries of shell Radius
//            nab    --> Number of Alpha or Beta bins
//            ng     --> Number of Gamma bins
//   OUTPUT:  p_ir   --> Index of Radius
//            p_ia   --> Index of Alpha
//            p_ib   --> Index of Beta
//            p_ig   --> Index of Gamma
void contact2bins_OA(contact *c, float *br, int nab, int ng, int *p_ir, int *p_ia, int *p_ib, int *p_ig)
{
	float dab = (M_PI/(float)nab); // Alpha or Beta increment

	*p_ir = 0; // Radial bin
	while(c->d > br[(*p_ir)+1] ) // Mon: watch out
		(*p_ir)++;

	*p_ia = c->thetaA / dab; // Alpha bin
	if(*p_ia >= nab)
		*p_ia = nab-1; // this should prevent overflow

	*p_ib = c->thetaB / dab; // Beta bin
	if(*p_ib >= nab)
		*p_ib = nab-1; // this should prevent overflow

	*p_ig = c->chi / (2*M_PI/(float)ng); // Gamma bin
	if(*p_ig >= ng)
		*p_ig = ng-1; // this should prevent overflow
}


// Return the 6D bin indices from one contact (LONG INT version)
//   INPUT:   c      --> Contact
//            ms     --> Meshes
//            br     --> Boundaries of shell Radius
//   OUTPUT:  p_ir   --> Index of Radius
//            p_ita  --> Index of Theta-A
//            p_itb  --> Index of Theta-B
//            p_ipa  --> Index of Psi-A
//            p_ipb  --> Index of Psi-B
//            p_ic   --> Index of Chi
void contact2bins(contact *c, mesh **ms, float *br, long *p_ir, long *p_ita, long *p_itb, long *p_ipa, long *p_ipb, long *p_ic)
{
	int ir,ita,itb,ipa,ipb,ic;
	mesh *m;

	ir = 0; // Radial bin
	while(c->d > br[ir+1] ) // Mon: watch out
		ir++;

	m = ms[ir];

	ita = 0; // Theta-A bin
	while(c->thetaA > m->theta[ita] && ita < m->nring-1)
		ita++;

	ipa = (int) (c->psiA / m->dpsi[ita]); // Psi-A bin
	if( ipa >= m->ncellsring[ita] ) // this only happens rarely...but it does...
		ipa = m->ncellsring[ita]-1;

	itb = 0; // Theta-B bin
	while(c->thetaB > m->theta[itb] && itb < m->nring-1)
		itb++;

	ipb = (int) (c->psiB / m->dpsi[itb]); // Psi-B bin
	if( ipb >= m->ncellsring[itb] ) // this only happens rarely...but it does...
		ipb = m->ncellsring[itb]-1;

	ic = (int) (c->chi / m->dchi);
	if( ic >= (int) roundf(2*M_PI/m->dchi) ) // this only happens rarely...but it does...
		ic = (int) roundf(2*M_PI/m->dchi)-1;

	// Implicit casting
	*p_ir = ir;
	*p_ita = ita;
	*p_itb = itb;
	*p_ipa = ipa;
	*p_ipb = ipb;
	*p_ic = ic;
}

// Return the 6D bin indices from one contact (INT version)
//   INPUT:   c      --> Contact
//            ms     --> Meshes
//            br     --> Boundaries of shell Radius
//   OUTPUT:  p_ir   --> Index of Radius
//            p_ita  --> Index of Theta-A
//            p_itb  --> Index of Theta-B
//            p_ipa  --> Index of Psi-A
//            p_ipb  --> Index of Psi-B
//            p_ic   --> Index of Chi
void contact2bins(contact *c, mesh **ms, float *br, int *p_ir, int *p_ita, int *p_itb, int *p_ipa, int *p_ipb, int *p_ic)
{
	int ir,ita,itb,ipa,ipb,ic;
	mesh *m;

	ir = 0; // Radial bin
	while(c->d > br[ir+1] ) // Mon: watch out
	{
		ir++;
	}


	m = ms[ir];

	ita = 0; // Theta-A bin
	while(c->thetaA > m->theta[ita] && ita < m->nring-1)
	{
		ita++;
	}

	ipa = (int) (c->psiA / m->dpsi[ita]); // Psi-A bin
	if( ipa >= m->ncellsring[ita] ) // this only happens rarely...but it does...
		ipa = m->ncellsring[ita]-1;

	itb = 0; // Theta-B bin
	while(c->thetaB > m->theta[itb] && itb < m->nring-1)
		itb++;

	ipb = (int) (c->psiB / m->dpsi[itb]); // Psi-B bin
	if( ipb >= m->ncellsring[itb] ) // this only happens rarely...but it does...
		ipb = m->ncellsring[itb]-1;

	ic = (int) (c->chi / m->dchi);
	if( ic >= (int) roundf(2*M_PI/m->dchi) ) // this only happens rarely...but it does...
		ic = (int) roundf(2*M_PI/m->dchi)-1;

	*p_ir = ir;
	*p_ita = ita;
	*p_itb = itb;
	*p_ipa = ipa;
	*p_ipb = ipb;
	*p_ic = ic;
}


//void bins2ics(float *br, mesh **m, int nm, int r, int a, int b, int c, float *ics)
//	mesh tmpv;
//
//	// Get "ita" and "ipa" from "a"
//		// Next ring
//
//
//
//
//
//




// Compute contacts for energy evaluation (automatic memory allocation)
//  pdb         --> Macromolecule
//  p_contacts  --> Pointer to the contacts array (if NULL, it allocates memory, otherwise memory pre-allocation expected)
//  cutoff      --> Maximum distance cutoff
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  compute_ss  --> Set true to compute Secondary Structure (false by default)
//  compute_sas --> Set true to compute Solvent Accessible Surface (false by default)
int contactPDB(Macromolecule *pdb, contact **p_contacts, float cutoff, char *iaa, char **mapping, bool compute_ss, bool compute_sas)
{
	int num_atoms = pdb->get_num_atoms();
	int num_res = pdb->get_num_fragments();

	char *ss = NULL; // Secondary structure
	if(compute_ss)
	{
		ss = pdb->secondary_structure(true); // (H=helix, E=strand, C=coil)
		float helix=0,sheet=0;
		for(int i=0; i<num_res; i++)
			if(ss[i]=='H')
				helix++;
			else if(ss[i]=='E')
				sheet++;
		helix /= num_res;
		sheet /= num_res;
		if(verb>0)
		{
			printf("%s> SECONDARY STRUCTURE:\n%s\n",prog,ss);
			printf("%s> Secondary structure: %.1f %% Helix, %.1f %% Sheet, and %.1f %% Rest\n",prog, 100*helix, 100*sheet, 100*(1-helix-sheet));
		}
	}

	// Maximum number of interaction frames per residue (to allocate memory for the maximum number of FRames of Interest)
	int maxint = 0;
	for(int i=0; i<nintres; i++)
	{
		if(mapping[i][0] > maxint)
			maxint = mapping[i][0];
	}

	// Allocate memory for residue frames
	frame *frames;
	frames = (frame *) malloc(sizeof(frame) * num_res * maxint); // allocate the maximum possible

	// The residues sequence must be specified by unique identifier (as defined in ResIni.h)
	char *seq;
	seq = (char *) malloc( sizeof(char) * num_res * maxint);

	// Compute SAS for current residue
	if(compute_sas)
	{
		pdbIter *iter_sas = new pdbIter( pdb );
		ASA::SAS_t sast;
		fprintf(stderr,"%s> Pre-computing stuff to obtain SAS\n",prog );
		ASA::preSAS(iter_sas,&sast,1.4,ASA::VOLD);
		fprintf(stderr,"%s> Computing SAS...",prog );
		ASA::localSAS(iter_sas,num_atoms,sast);
		fprintf(stderr," done!\n" );
		ASA::eraseSAS(&sast); // the SAS values are already in the atoms
		delete iter_sas;
	}

	// Some variables...
	pdbIter *iter_seg,*iter_res,*iter_atom;
	Residue *res;
	Segment *seg;
	Tcoor N,CA,C,r12,r13;

	// COMPUTING RESIDUE FRAMES
	iter_seg = new pdbIter( pdb ); // iter to screen segments
	int ifram = 0; // Frame index
	char *imap; // current interactions Mapping
	frame *fram; // current frame pointer
	for ( iter_seg->pos_segment = 0; !iter_seg->gend_segment(); iter_seg->next_segment() ) // Iter chains to compute sequential distances fine
	{
		seg = (Segment *) iter_seg->get_segment();
		iter_res = new pdbIter( seg );

		for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter frags
		{
			res = ( Residue * ) iter_res->get_fragment();
			iter_atom = new pdbIter( res ); // screens residue atoms

			imap = mapping[ (int)(iaa[ (int)(res->fragid) ]) ];

			for(int t=0; t<imap[0]; t++)
			{
				seq[ifram] = res->fragid; // Get residue identifier

				fram = &frames[ifram];

				fram->i = res->getIdNumber(); // Get PDB numeration (required for correct bonding/non-bonding discrimination)
				fram->t = t; // store frame type (required later)

				iter_atom->pos_atom = imap[1+4*t+1]; // N's position
				(iter_atom->get_atom())->getPosition(N);
				iter_atom->pos_atom = imap[1+4*t+2]; // CA's position
				(iter_atom->get_atom())->getPosition(CA);
				iter_atom->pos_atom = imap[1+4*t+3]; // C's position
				(iter_atom->get_atom())->getPosition(C);

				// Compute residue frames (Eq.1 from GOAP's paper Zhou and Skolnik 2011. A1=N, A=CA, A2=C)
				diff3D(N,CA,r12);
				diff3D(C,CA,r13);
				sum3D(r12, r13, fram->vz);
				normalize3D(fram->vz); // Vz computed
				cross3D(fram->vz,r13,fram->vy);
				normalize3D(fram->vy); // Vy computed
				cross3D(fram->vy,fram->vz,fram->vx); // Vx computed

				// Store interaction distances (CA-positions) into frames array
				fram->p[0] = CA[0];
				fram->p[1] = CA[1];
				fram->p[2] = CA[2];

//				// Averaging atomic SAS

				ifram++; // update frame index
			}

			delete iter_atom;
		}
		delete iter_res;
	}
	delete iter_seg;

	// Allocating initial memory for contacts
	contact *contacts; // Contacts array
	if(*p_contacts == NULL) // Contact list is empty (first PDB typically)
		*p_contacts = contacts = (contact *) malloc( sizeof(contact) * contblock); // Allocating first memory block to store contacts
	else
		contacts = *p_contacts; // already "mallocated"

	// COMPUTING CONTACT DATA
	// Screen all inter-residue contacts
	float dab,ta,tb,pa,pb,chi; // inter-frame internal coordinates
	int bond;
	int icont=0; // contact index for current protein
	frame *fa,*fb;
	float cutoff2;
	cutoff2 = cutoff * cutoff; // cutoff squared for efficient distance evaluation

	for(int a = 0; a < ifram; a++) // Screen all interaction frames
		for(int b = a+1; b < ifram; b++) // Non-redundant screening
		{
			fa = &frames[a];
			fb = &frames[b];


			// This one seems the fastest alternative... but all are very close...
			if( ( (fb->p[0]-fa->p[0])*(fb->p[0]-fa->p[0]) ) < cutoff2 )
				if( ( (fb->p[0]-fa->p[0])*(fb->p[0]-fa->p[0]) + (fb->p[1]-fa->p[1])*(fb->p[1]-fa->p[1]) ) < cutoff2 )
					if( ( dab = (fb->p[0]-fa->p[0])*(fb->p[0]-fa->p[0]) + (fb->p[1]-fa->p[1])*(fb->p[1]-fa->p[1]) + (fb->p[2]-fa->p[2])*(fb->p[2]-fa->p[2]) ) < cutoff2 )

					{

						dab = sqrtf(dab);

						if(dab < dist2small) // To see poor PDBs (ITASSER benchmark set II has some 1.5 A CA-CA distance...not too bad)
						{
							fprintf(stderr,"contactPDB> Warning, very small inter-CA distance %f (< %.2f A) in PDB between residues %d and %d.\n",dab,dist2small,a,b);
						}

						frames2ic(fa,fb,&ta,&tb,&pa,&pb,&chi);

						bond = (int)fabsf(fa->i - fb->i); // Mon: abs is not necessary, isn't it?
						if( bond > bonding_thr)
							bond = 0;

						// When contact memory is over this allocates a new contacts block
						if(icont % contblock == 0)
						{
							printf("\r%s> Contacts added so far: %6d k (%.0f MB)\n", prog, icont/1000, (float)sizeof(contact)*icont/powf(2,20));
							fflush(stdout);
							if( !(*p_contacts = contacts = (contact *) realloc(contacts, sizeof(contact) * (icont+contblock))) )  // Reallocating to store new contacts
							{
								fprintf(stderr,"%s> Sorry, unable to allocate memory (%.1f MB) for contacts!!! Forcing exit!", prog, (float)sizeof(contact)*icont/powf(2,20));
								exit(1);
							}
						}

						// Store in RAM the computed data
						if(compute_ss)
						{
							contacts[icont].ssA = ss[fa->i];
							contacts[icont].ssB = ss[fb->i];
						}
						else
						{
							contacts[icont].ssA = '-'; // Not computed
							contacts[icont].ssB = '-';
						}
						contacts[icont].seqA = seq[a];
						contacts[icont].seqB = seq[b];
						contacts[icont].froitA = fa->t;
						contacts[icont].froitB = fb->t;
						contacts[icont].sd = bond;
						contacts[icont].thetaA = ta;
						contacts[icont].thetaB = tb;
						contacts[icont].psiA = pa;
						contacts[icont].psiB = pb;
						contacts[icont].chi = chi;
						contacts[icont].d = dab;

						icont++; // Update contact index
					}
		}
	printf("%s> %d contacts found (%.1f/residue at %.0f A cutoff), %.1f%% from %d available.\n",
			prog,icont,(float)icont/num_res,cutoff,100*(float)icont/(num_res*(num_res-1)/2),num_res*(num_res-1)/2);
	printf("%s> Memory used for contacts: %ld bytes (%.1f MB)\n\n", prog, sizeof(contact)*icont, (float)sizeof(contact)*icont/powf(2,20));

	// Free memory
	free(seq);
	free(frames);
	if(compute_ss)
		free(ss);

	return icont; // Successful exit
}

// Compute Order_AVE (4D) contacts for energy evaluation (automatic memory allocation)
//  pdb         --> Macromolecule
//  p_contacts  --> Pointer to the contacts array (if NULL, it allocates memory, otherwise memory pre-allocation expected)
//  cutoff      --> Maximum distance cutoff
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  compute_ss  --> Set true to compute Secondary Structure (false by default)
//  compute_sas --> Set true to compute Solvent Accessible Surface (false by default)
int contactPDB_OA(Macromolecule *pdb, contact **p_contacts, float cutoff, char *iaa, char **mapping, bool compute_ss, bool compute_sas)
{
	int num_atoms = pdb->get_num_atoms();
	int num_res = pdb->get_num_fragments();

	char *ss = NULL; // Secondary structure
	if(compute_ss)
	{
		ss = pdb->secondary_structure(true); // (H=helix, E=strand, C=coil)
		float helix=0,sheet=0;
		for(int i=0; i<num_res; i++)
			if(ss[i]=='H')
				helix++;
			else if(ss[i]=='E')
				sheet++;
		helix /= num_res;
		sheet /= num_res;
		if(verb>0)
		{
			printf("%s> SECONDARY STRUCTURE:\n%s\n",prog,ss);
			printf("%s> Secondary structure: %.1f %% Helix, %.1f %% Sheet, and %.1f %% Rest\n",prog, 100*helix, 100*sheet, 100*(1-helix-sheet));
		}
	}

	// Maximum number of interaction frames per residue (to allocate memory for the maximum number of FRames of Interest)
	int maxint = 0;
	for(int i=0; i<nintres; i++)
	{
		if(mapping[i][0] > maxint)
			maxint = mapping[i][0];
	}

	// Allocate memory for residue frames
	frame *frames;
	frames = (frame *) malloc(sizeof(frame) * num_res * maxint); // allocate the maximum possible

	// The residues sequence must be specified by unique identifier (as defined in ResIni.h)
	char *seq;
	seq = (char *) malloc( sizeof(char) * num_res * maxint);

	// Compute SAS for current residue
	if(compute_sas)
	{
		pdbIter *iter_sas = new pdbIter( pdb );
		ASA::SAS_t sast;
		fprintf(stderr,"%s> Pre-computing stuff to obtain SAS\n",prog );
		ASA::preSAS(iter_sas,&sast,1.4,ASA::VOLD);
		fprintf(stderr,"%s> Computing SAS...",prog );
		ASA::localSAS(iter_sas,num_atoms,sast);
		fprintf(stderr," done!\n" );
		ASA::eraseSAS(&sast); // the SAS values are already in the atoms
		delete iter_sas;
	}

	// Some variables...
	pdbIter *iter_seg,*iter_res,*iter_atom;
	pdbIter *iter_prev = NULL; // Previous residue iterator (set before it is read)
	Residue *res;
	Segment *seg;
	Tcoor N,CA;

	// COMPUTING RESIDUE FRAMES
	iter_seg = new pdbIter( pdb ); // iter to screen segments
	int ires = 0; // Residue index
	int ifram = 0; // Frame index
	char *imap; // current interactions Mapping
	frame *fram; // current frame pointer
	for ( iter_seg->pos_segment = 0; !iter_seg->gend_segment(); iter_seg->next_segment() ) // Iter chains to compute sequential distances fine
	{
		seg = (Segment *) iter_seg->get_segment();
		iter_res = new pdbIter( seg );

		for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter frags
		{
			res = ( Residue * ) iter_res->get_fragment();
			iter_atom = new pdbIter( res ); // screens residue atoms

			imap = mapping[ (int)(iaa[ (int)(res->fragid) ]) ];

			for(int t=0; t<imap[0]; t++) // screen frame types according to mapping
			{
				if(imap[1+4*t+1] < 0 ) // If reference atom (N) comes from previous residue
				{
					if(iter_res->pos_fragment > 0) // If there exists previous residue
					{
						iter_prev->pos_atom = -imap[1+4*t+1]; // atom index from previous residue must be sign reversed
						(iter_prev->get_atom())->getPosition(N); // N's position (from previous residue)
					}
					else // Skip frame type
						continue;
				}
				else
				{
					iter_atom->pos_atom = imap[1+4*t+1];
					(iter_atom->get_atom())->getPosition(N); // N's position (from current residue)
				}

				iter_atom->pos_atom = imap[1+4*t+2]; // CA's position
				(iter_atom->get_atom())->getPosition(CA);


				seq[ifram] = res->fragid; // Get residue identifier

				fram = &frames[ifram];

				fram->i = ires; // store residue index (required later)
				fram->t = t; // store frame type (required later)

				// Store reference atom position (N)
				fram->vx[0] = N[0];
				fram->vx[1] = N[1];
				fram->vx[2] = N[2];

				// Store interaction distances (CA-positions) into frames array
				fram->p[0] = CA[0];
				fram->p[1] = CA[1];
				fram->p[2] = CA[2];

				// The other "frame" fields are ignored for Order_AVE 4D

				ifram++; // update frame index
			}

			delete iter_atom;
			ires++; // update current residue index

			if(iter_res->pos_fragment > 0) // Non first residue
				delete iter_prev; // delete previous residue iterator
			iter_prev = new pdbIter( res ); // screens residue atoms
		}
		delete iter_res;
	}
	delete iter_seg;

	// Allocating initial memory for contacts
	contact *contacts; // Contacts array
	if(*p_contacts == NULL) // Contact list is empty (first PDB typically)
		*p_contacts = contacts = (contact *) malloc( sizeof(contact) * contblock); // Allocating first memory block to store contacts
	else
		contacts = *p_contacts; // already "mallocated"

	// COMPUTING CONTACT DATA
	// Screen all inter-residue contacts
	float dab,ta,tb,chi; // inter-frame internal coordinates
	int bond;
	int icont=0; // contact index for current protein
	frame *fa,*fb;
	float cutoff2;
	cutoff2 = cutoff * cutoff; // cutoff squared for efficient distance evaluation

	for(int a = 0; a < ifram; a++) // Screen all interaction frames
		for(int b = a+1; b < ifram; b++) // Non-redundant screening
		{
			fa = &frames[a];
			fb = &frames[b];

			// This one seems the fastest alternative... but all are very close...
			if( ( (fb->p[0]-fa->p[0])*(fb->p[0]-fa->p[0]) ) < cutoff2 )
				if( ( (fb->p[0]-fa->p[0])*(fb->p[0]-fa->p[0]) + (fb->p[1]-fa->p[1])*(fb->p[1]-fa->p[1]) ) < cutoff2 )
					if( ( dab = (fb->p[0]-fa->p[0])*(fb->p[0]-fa->p[0]) + (fb->p[1]-fa->p[1])*(fb->p[1]-fa->p[1]) + (fb->p[2]-fa->p[2])*(fb->p[2]-fa->p[2]) ) < cutoff2 )
					{
						dab = sqrtf(dab);

						if(dab < dist2small) // To see poor PDBs (ITASSER benchmark set II has some 1.5 A CA-CA distance...not too bad)
						{
							fprintf(stderr,"contactPDB> Warning, very small inter-CA distance %f (< %.2f A) in PDB between residues %d and %d.\n",dab,dist2small,a,b);
						}

						// Computes the 3 internal coordinates for the Order_AVE like potentials between (i,ir) and (j,jr) interacting frames
						frames2ic_OA(fa->p, fb->p, fa->vx, fb->vx, &ta, &tb, &chi);

						bond = (int)fabsf(fa->i - fb->i); // Mon: abs is not necessary, isn't it?
						if( bond > bonding_thr)
							bond = 0;

						// When contact memory is over this allocates a new contacts block
						if(icont % contblock == 0)
						{
							printf("\r%s> Contacts added so far: %6d k (%.0f MB)\n", prog, icont/1000, (float)sizeof(contact)*icont/powf(2,20));
							fflush(stdout);
							if( !(*p_contacts = contacts = (contact *) realloc(contacts, sizeof(contact) * (icont+contblock))) )  // Reallocating to store new contacts
							{
								fprintf(stderr,"%s> Sorry, unable to allocate memory (%.1f MB) for contacts!!! Forcing exit!", prog, (float)sizeof(contact)*icont/powf(2,20));
								exit(1);
							}
						}

						// Store in RAM the computed data
						if(compute_ss)
						{
							contacts[icont].ssA = ss[fa->i];
							contacts[icont].ssB = ss[fb->i];
						}
						else
						{
							contacts[icont].ssA = '-'; // Not computed
							contacts[icont].ssB = '-';
						}
						contacts[icont].seqA = seq[a];
						contacts[icont].seqB = seq[b];
						contacts[icont].froitA = fa->t;
						contacts[icont].froitB = fb->t;
						contacts[icont].sd = bond;
						contacts[icont].thetaA = ta;
						contacts[icont].thetaB = tb;
						contacts[icont].chi = chi;
						contacts[icont].d = dab;

						icont++; // Update contact index
					}
		}
	printf("%s> %d contacts found (%.1f/residue at %.0f A cutoff), %.1f%% from %d available.\n",
			prog,icont,(float)icont/num_res,cutoff,100*(float)icont/(num_res*(num_res-1)/2),num_res*(num_res-1)/2);
	printf("%s> Memory used for contacts: %ld bytes (%.1f MB)\n\n", prog, sizeof(contact)*icont, (float)sizeof(contact)*icont/powf(2,20));

	// Free memory
	free(seq);
	free(frames);
	if(compute_ss)
		free(ss);

	return icont; // Successful exit
}



// Compute contacts for given PDB structure (automatic memory allocation)
//  pdb         --> Macromolecule
//  p_contacts  --> Pointer to the contacts array (if NULL, it allocates memory, otherwise memory pre-allocation expected)
//  cutoff      --> Maximum distance cutoff
//  p_icont     --> Accumulate the total number of contacts processed so far (required to efficiently store contacts)
//  nhelix      --> Accumulate the total number of residues with alpha-helix conformation processed so far
//  nsheet      --> Accumulate the total number of residues with beta-sheet conformation processed so far
//  xi 			--> Accumulate the residue molar fractions
//  iaa         --> Aminoacid-IDs mapping for molar fractions
//  chain       --> Chain employed to compute the intra- and inter-chain contacts
//  in          --> Index of N atom (to define the orthogonal framework) (0 by default)
//  ica         --> Index of CA atom (to define the orthogonal framework and obtain the pairwise distances) (1 by default)
//  ic          --> Index of C atom (to define the orthogonal framework) (2 by default)
int contactPDB(Macromolecule *pdb, contact **p_contacts, float cutoff, long *p_icont, int *nhelix, int *nsheet,
		int *xi, char *iaa, char chain, char /*in*/, char /*ica*/, char /*ic*/)
{
//	// Read pdb
	int num_atoms = pdb->get_num_atoms();
	int num_res = pdb->get_num_fragments();

	// Get sequence
	char *seq = pdb->get_sequence(); // sequence (1-letter code)
	if(verb>0)
		printf("%s> SEQUENCE:\n%s\n",prog,seq);

	// Computing molar fraction
	if(xi != NULL && iaa != NULL) // Only for library generation
		for(int i=0; i<num_res; i++)
			xi[ (int)(iaa[ (int)(seq[i]) ]) ]++; // Counting current aminoacids by type for current PDB

	// Get secondary structure
	char *ss = NULL; // Secondary structure
	ss = pdb->secondary_structure(true); // (H=helix, E=strand, C=coil)
	if(verb>0)
		printf("%s> SECONDARY STRUCTURE:\n%s\n",prog,ss);
	*nhelix=0;
	*nsheet=0;
	for(int i=0; i<num_res; i++)
		if(ss[i]=='H')
			(*nhelix)++;
		else if(ss[i]=='E')
			(*nsheet)++;

//	// Allocate memory for CA-positions array (iterators are tedious)
//	Tcoor *cas;

//	// Write header into plain-text output file

	// COMPUTE SAS (Solvent Accessible Surface)
	float sasi; // Current SAS for averaging...
	float *sas;
	Residue *res;
	pdbIter *iter_atom;
	sas = (float *) malloc(sizeof(float)*num_res);
	for(int i=0; i<num_res; i++)
		sas[i] = -1.0;
	if(!nosas_switch)
	{
		pdbIter *iter_sas = new pdbIter( pdb );
		ASA::SAS_t sast;
		fprintf(stderr,"%s> Pre-computing stuff to obtain SAS\n",prog );
		ASA::preSAS(iter_sas,&sast,1.4,ASA::VOLD);
		fprintf(stderr,"%s> Computing SAS...",prog );
		ASA::localSAS(iter_sas,num_atoms,sast);
		fprintf(stderr," done!\n" );

		// Getting the Average or Maximum SAS from residue atoms
		for ( iter_sas->pos_fragment = 0; !iter_sas->gend_fragment(); iter_sas->next_fragment() ) // iter residues
		{
			res = ( Residue * ) iter_sas->get_fragment();
			iter_atom = new pdbIter( res );
			{
				sasi = 0.0; // Reset current residue sas
				for ( iter_atom->pos_atom = 0; !iter_atom->gend_atom(); iter_atom->next_atom() ) // iter residue's atoms
					if((iter_atom->get_atom())->getPdbocc() > sasi)
						sasi = (iter_atom->get_atom())->getPdbocc();
				sas[iter_sas->pos_fragment] = sasi; // store the maximum value

				iter_atom->pos_atom = 1; // select CA
				(iter_atom->get_atom())->setPdbocc(sas[iter_sas->pos_fragment]); // Set average/maximum SAS into CA's occupancy factor
			}
			delete iter_atom;
		}
		delete iter_sas;

	}

	// GENERATE A "ROI" MASK (Residues Of Interest), i.e. an array with the neighboring residue indices.
	bool *mask;
	int ires = 0; // Residue index
	int *roi = NULL; // ROI mask
	int iroi = 0; // Index for ROI
	pdbIter *iter_ch, *iter_res, *iter_res2, *iter_atom2;
	Residue *res2;
	Chain *ch;
	Tcoor CA, CA2;

	mask = (bool *) malloc( sizeof(bool) * num_res );
	if( chain != '*' ) // When some chain has been selected
	{
		for(int i=0; i<num_res; i++)
			mask[i] = false; // Initialize mask

		iter_ch = new pdbIter( pdb ); // iter to screen residues
		iter_res2 = new pdbIter( pdb ); // iter to screen residues
		for ( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() ) // iter chains
		{
			ch = ( Chain * ) iter_ch->get_chain();
			if (chain == ch->getName()[0]) // Only screen residues of the "selected chain"
			{
				iter_res = new pdbIter( ch ); // screens residue atoms of the "selected chain"
				for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues
				{
					res = ( Residue * ) iter_res->get_fragment();
					iter_atom = new pdbIter( res ); // screens residue atoms
					iter_atom->pos_atom = 1; // CA's position
					(iter_atom->get_atom())->getPosition(CA);
					delete iter_atom;

					for ( iter_res2->pos_fragment = iter_res->pos_fragment+1; !iter_res2->gend_fragment(); iter_res2->next_fragment() ) // iter residues
					{
						res2 = ( Residue * ) iter_res2->get_fragment();
						iter_atom2 = new pdbIter( res2 ); // screens residue atoms
						iter_atom2->pos_atom = 1; // CA's position
						(iter_atom2->get_atom())->getPosition(CA2);
						delete iter_atom2;

						if(dist3D(CA, CA2) < cutoff) // If neighboring...
						{
							mask[ ires ] = true; // mark as neighboring
							mask[ iter_res2->pos_fragment ] = true;
						}
					}

					ires++;
				}
				break; // Exit loop once selected chain is screened!
			}
		}
		delete iter_res2;

		// Create the ROI mask
		roi = (int *) malloc( sizeof(int) * num_res );
		ires = 0;
		for( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() ) // iter chains
		{
			ch = ( Chain * ) iter_ch->get_chain();
			if (chain == ch->getName()[0]) // Intra-chain residues
			{
				iter_res = new pdbIter( ch ); // screens residue atoms of the "selected chain"
				for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues
				{
					if(	mask[ires] ) // if neighboring...
					{
						roi[iroi] = ires; // >0 index (positive) --> indicates intra-chain residues (for Intra-chain contacts)
						iroi++;
					}
					ires++;
				}
				delete iter_res;
			}
			else // Other chain residues
			{
				iter_res = new pdbIter( ch ); // screens residue atoms of the "selected chain"
				for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues
				{
					if(	mask[ires] ) // if neighboring...
					{
						roi[iroi] = -ires; // <0 index (negative) --> indicates other-chain residues (for Inter-chain contacts)
						iroi++;
					}
					ires++;
				}
				delete iter_res;
			}
		}
		roi = (int *) realloc(roi, sizeof(int) * iroi ); // Reallocating to exactly store "iroi" residue frames.
		delete iter_ch;
	}
	else
	{
		// All chains must be selected
		iroi = num_res;
		for(int i=0; i<num_res; i++)
			mask[i] = true; //
	}

	// Some variables...
//	pdbIter *iter_seg,*iter_res,*iter_atom;
//	pdbIter *iter_seg;
//	Tcoor N,CA,C,Navg,CAavg,Cavg,r12,r13,rab,rba,v1,v2,urab;
	Tcoor N,C,Navg = {0},Cavg = {0},r12,r13,rab,rba,v1,v2,urab;

	// COMPUTING RESIDUE FRAMES
	iter_res = new pdbIter( pdb ); // iter to screen segments

	// Allocate memory for residue frames
	frame *frames;
	frames = (frame *) malloc(sizeof(frame)*iroi); // Allocate as many frames as ROIs.

	for ( int i=0; i<iroi; i++ ) // iter ROIs exclusively!
	{
		frames[i].i = roi[i]; // Residue index for current frame  (>0 indicates Intra-chain, and <0 Other-chain)

		// Current ROI (>0 indicates Intra-chain, and <0 Other-chain).
		if(roi[i] > 0)
			ires = roi[i];
		else
			ires = -roi[i]; // A valid index is required!

		iter_res->pos_fragment = ires;
		res = ( Residue * ) iter_res->get_fragment();
		iter_atom = new pdbIter( res ); // screens residue atoms

		iter_atom->pos_atom = 0; // N's position
		(iter_atom->get_atom())->getPosition(N);
		iter_atom->pos_atom = 1; // CA's position
		(iter_atom->get_atom())->getPosition(CA);
		iter_atom->pos_atom = 2; // C's position
		(iter_atom->get_atom())->getPosition(C);

		if(debug)
			fprintf(stderr,"%3d  N  %8.3f %8.3f %8.3f   CA %8.3f %8.3f %8.3f   C  %8.3f %8.3f %8.3f\n",ires+1,N[0],N[1],N[2],CA[0],CA[1],CA[2],C[0],C[1],C[2]);

		frames[i].p[0] = CA[0]; // Residue position for current frame
		frames[i].p[1] = CA[1]; // Residue position for current frame
		frames[i].p[2] = CA[2]; // Residue position for current frame

		// Compute residue frames (Eq.1 from GOAP's paper Zhou and Skolnik 2011. A1=N, A=CA, A2=C)
		diff3D(N,CA,r12);
		diff3D(C,CA,r13);
		sum3D(r12, r13, frames[i].vz);
		normalize3D(frames[i].vz); // Vz computed
		cross3D(frames[i].vz,r13,frames[i].vy);
		normalize3D(frames[i].vy); // Vy computed
		cross3D(frames[i].vy,frames[i].vz,frames[i].vx); // Vx computed

//		// Store CA-positions into a simple array of float triplets (Tcoor)

		if(debug)
			fprintf(stderr,"%3d  Vx %8.3f %8.3f %8.3f   Vy %8.3f %8.3f %8.3f   Vz %8.3f %8.3f %8.3f   d= %.3f %.3f %.3f\n",ires+1,
					frames[i].vx[0],frames[i].vx[1],frames[i].vx[2],
					frames[i].vy[0],frames[i].vy[1],frames[i].vy[2],
					frames[i].vz[0],frames[i].vz[1],frames[i].vz[2],
					norm3D(frames[i].vx),norm3D(frames[i].vy),norm3D(frames[i].vz) );

		// Computing the average of the N, CA, and C atoms in Local framework coordinates
		diff3D(N,CA,rab);
		Navg[0] += dot3D(rab,frames[i].vx);
		Navg[1] += dot3D(rab,frames[i].vy);
		Navg[2] += dot3D(rab,frames[i].vz);
		diff3D(C,CA,rab);
		Cavg[0] += dot3D(rab,frames[i].vx);
		Cavg[1] += dot3D(rab,frames[i].vy);
		Cavg[2] += dot3D(rab,frames[i].vz);

		delete iter_atom;
	}
	delete iter_res;

	// These coordinates are required to plot the local frame in 3D contact distributions with gnuplot (or others)
	Navg[0] /= iroi;
	Navg[1] /= iroi;
	Navg[2] /= iroi;
	Cavg[0] /= iroi;
	Cavg[1] /= iroi;
	Cavg[2] /= iroi;
	printf("%s> Average N, CA, and C coordinates (local framework):\n%s> \t%6.3f %6.3f %6.3f  %6.3f %6.3f %6.3f  %6.3f %6.3f %6.3f\n"
			,prog,prog,Navg[0],Navg[1],Navg[2],0.0,0.0,0.0,Cavg[0],Cavg[1],Cavg[2]);



	// Allocating initial memory for contacts
	contact *contacts; // Contacts array
	long icont = *p_icont;
	if(icont == 0) // Contact list is empty (first PDB typically)
		*p_contacts = contacts = (contact *) malloc( sizeof(contact) * contblock); // Allocating first memory block to store contacts
	else
		contacts = *p_contacts; // already "mallocated"

	// COMPUTING CONTACT DATA
	// Screen all inter-residue contacts
	float dab,ta=0.0,tb=0.0,pa=0.0,pb=0.0,chi=0.0; // inter-residue variables (angles stay 0 with noang_switch)
	int bond;
	int ncont=0; // contact index for current protein
	int ia,ib;
	for(int a = 0; a < iroi; a++)
		for(int b = a+1; b < iroi; b++) // Non-redundant screening
		{
			ia = frames[a].i;
			ib = frames[b].i;

			if(ia < 0)
				ia = -ia;
			if(ib < 0)
				ib = -ib;

			dab = dist3D(frames[b].p, frames[a].p);

			if(dab < dist2small) // To see poor PDBs (ITASSER benchmark set II has some 1.5 A CA-CA distance...not too bad)
			{
				fprintf(stderr,"contactPDB> Sorry, very small inter-CA distance %f in PDB %s between residues %d and %d.\nForcing exit!\n",dab,pdb->getName(),ia,ib);
				exit(2);
			}

			if(dab < cutoff)
			{
				diff3D(frames[b].p,frames[a].p,rab);
				diff3D(frames[a].p,frames[b].p,rba);

				if(!noang_switch)
				{
					// Angles between vectors Rab and Vz for a and b residues (Theta_a and Theta_b)
					ta = ang3D(frames[a].vz,rab); // "90" is required for Gnuplot's spherical mapping (set map spherical)
					// Mon: Pablo detected this bug (18/10/2016)
					tb = ang3D(frames[b].vz,rba); // "90" is required for Gnuplot's spherical mapping (set map spherical)

					// Angles between the projection of Rab into the plane Vx-Vy and vector Vx (Psi_a and Psi_b)
					proj3D(rab,frames[a].vz,v1); // V1 = projection of Rab into Vz
					diff3D(rab,v1,v2); // V2 = projection of Rab into Vx-Vy plane
					pa = ang3D(frames[a].vx,v2);
					if( dot3D(frames[a].vy,v2) < 0.0 )
						pa *= -1.0;
					pa += M_PI;
					//									a,b,pa,v2[0],v2[1],v2[2],frames[a].vx[0],frames[a].vx[1],frames[a].vx[2],dot3D(frames[a].vx,v2),

					proj3D(rba,frames[b].vz,v1); // V1 = projection of Rab into Vz
					diff3D(rba,v1,v2); // V2 = projection of Rab into Vx-Vy plane
					pb = ang3D(frames[b].vx,v2);
					if( dot3D(frames[b].vy,v2) < 0.0 )
						pb *= -1.0;
					pb += M_PI;

					// Dihedral angle Chi between Vz vectors wrt Rab
					urab[0] = rab[0];
					urab[1] = rab[1];
					urab[2] = rab[2];
					normalize3D(urab);
					chi = M_PI + dihedral3Dunit(frames[a].vz, urab, frames[b].vz);

					if(debug)
						fprintf(stderr,"%c%c  %3d  %3d  rab %8.3f %8.3f %8.3f  dab %6.3f  ta %5.1f  tb %5.1f  pa %5.1f  pb %5.1f  chi %6.1f\n",
								seq[ia],seq[ib],ia+1,ib+1,rab[0],rab[1],rab[2],dab,ta,tb,pa,pb,chi);
				}

				bond = (int)fabsf(ia - ib);
				if( bond > bonding_thr)
					bond = 0;

				// When contact memory is over this allocates a new contacts block
				if(icont % contblock == 0)
				{
					printf("\r%s> Contacts added so far: %6ld k (%.0f MB)\n", prog, icont/1000, (float)sizeof(contact)*icont/powf(2,20));
					fflush(stdout);
					if( !(*p_contacts = contacts = (contact *) realloc(contacts, sizeof(contact) * (icont+contblock))) )  // Reallocating to store new contacts
					{
						fprintf(stderr,"%s> Sorry, unable to allocate memory (%.1f MB) for contacts!!! Forcing exit!", prog, (float)sizeof(contact)*icont/powf(2,20));
						exit(1);
					}
				}

				// Store in RAM the computed data
				contacts[icont].ssA = ss[ia];
				contacts[icont].ssB = ss[ib];
				contacts[icont].seqA = seq[ia];
				contacts[icont].seqB = seq[ib];
				contacts[icont].sd = bond;
				contacts[icont].d = dab;

				// Output computed data

				if(noang_switch)
				{
					contacts[icont].thetaA = 0.0;
					contacts[icont].thetaB = 0.0;
					contacts[icont].psiA = 0.0;
					contacts[icont].psiB = 0.0;
					contacts[icont].chi = 0.0;
				}
				else
				{
					contacts[icont].thetaA = ta;
					contacts[icont].thetaB = tb;
					contacts[icont].psiA = pa;
					contacts[icont].psiB = pb;
					contacts[icont].chi = chi;
				}


				icont++; // Update contact index (total)
				ncont++; // Update contact index (for current PDB)
			}
		}
	printf("%s> %d contacts found (%.1f/residue at %.0f A cutoff), %.1f%% from %d available.\n",
			prog,ncont,(float)ncont/num_res,cutoff,100*(float)ncont/(num_res*(num_res-1)/2),num_res*(num_res-1)/2);
	printf("%s> Memory used for contacts: %ld bytes (%.1f MB)\n\n", prog, sizeof(contact)*ncont, (float)sizeof(contact)*ncont/powf(2,20));

	*p_icont = icont;

	// Free memory
	free(frames);
	free(sas);

	return ncont; // Return number of contacts
}


// Atom iterators of every residue of pdb, built once and indexed in the global residue order
// that seq[] uses. The contact loops below used to build and free one for every residue pair,
// which was most of korp's run time.
struct ResAtomIters { int n; Residue **res; pdbIter **it; };

static ResAtomIters res_atom_iters(Macromolecule *pdb, int num_res)
{
	ResAtomIters c;
	c.n = num_res;
	c.res = (Residue **) malloc(sizeof(Residue *) * num_res);
	c.it = (pdbIter **) malloc(sizeof(pdbIter *) * num_res);
	pdbIter *iter = new pdbIter( pdb );
	int i = 0;
	for( iter->pos_fragment = 0; !iter->gend_fragment() && i < num_res; iter->next_fragment(), i++ )
	{
		c.res[i] = (Residue *) iter->get_fragment();
		c.it[i] = new pdbIter( c.res[i] );
	}
	for( ; i < num_res; i++ ) { c.res[i] = NULL; c.it[i] = NULL; }
	delete iter;
	return c;
}

// The cached atom iterator of residue ires if it is res; otherwise a new one (own = true, the
// caller deletes it), so the result is always the iterator new pdbIter(res) would give.
static inline pdbIter *res_atom_iter(ResAtomIters &c, int ires, Residue *res, bool &own)
{
	own = !(ires >= 0 && ires < c.n && c.res[ires] == res);
	return own ? new pdbIter( res ) : c.it[ires];
}

static void free_res_atom_iters(ResAtomIters &c)
{
	for(int i = 0; i < c.n; i++)
		delete c.it[i];
	free(c.it);
	free(c.res);
}

// Residue iterator of every chain that iter_ch visits, by chain position. The contact loops
// used to build one for every (residue, chain) pair; all they read is the fragment list and
// its counts, which do not change, and they set pos_fragment before each scan.
static pdbIter **chain_res_iters(pdbIter *iter_ch)
{
	int n = iter_ch->num_chain();
	pdbIter **it = (pdbIter **) malloc(sizeof(pdbIter *) * (n > 0 ? n : 1));
	int pos = iter_ch->pos_chain;
	for( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() )
		it[iter_ch->pos_chain] = new pdbIter( iter_ch->get_chain() );
	iter_ch->pos_chain = pos;
	return it;
}

static void free_chain_res_iters(pdbIter **it, pdbIter *iter_ch)
{
	for(int i = 0; i < iter_ch->num_chain(); i++)
		delete it[i];
	free(it);
}

// Compute contacts for given PDB structure and dump contacts directly to disk in binary format.
//   Contacts are detected by ADC: i-th residue atoms are checked against all j-th residue atoms
//   ADC, Atom Distance Criteria from Sun and He, PlosONE (2011).
//  pdb         --> Macromolecule
//  f_cont      --> Output contacts file (the contacts library is directly dumped to disk in binary format)
//  cutoff      --> Maximum distance cutoff
//  adc_cutoff  --> ADC's inter-atomic distance cutoff
//  nhelix      --> Accumulate the total number of residues with alpha-helix conformation processed so far
//  nsheet      --> Accumulate the total number of residues with beta-sheet conformation processed so far
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  ninter      --> Number of interactions in mapping
//  xi 			--> Accumulate the residue molar fractions
//  chain       --> Chain selection ('*' all by default)
//  compute_ss  --> Set true to compute Secondary Structure (false by default)
//  compute_sas --> Set true to compute Solvent Accessible Surface (false by default)
//  use_intra   --> Set false to disable intra-chain contacts (true by default)
//  use_inter   --> Set false to disable inter-chain contacts (true by default)
int contactPDB_ADC(Macromolecule *pdb, FILE *f_cont, float cutoff, float adc_cutoff, int *nhelix, int *nsheet, char *iaa, char **mapping, int /*ninter*/,
		int *xi, char chain, bool compute_ss, bool /*compute_sas*/, bool use_intra, bool use_inter)
{
	float cutoff2, adc_cutoff2, dummy;
	int num_atoms = pdb->get_num_atoms();
	int num_res = pdb->get_num_fragments();

	cutoff2 = cutoff*cutoff; // To test distances efficiently
	adc_cutoff2 = adc_cutoff * adc_cutoff; // To test distances efficiently

	// Get secondary structure
	char *ss = NULL; // Secondary structure
	if(compute_ss)
	{
		ss = pdb->secondary_structure(true); // (H=helix, E=strand, C=coil)

		if(verb>0)
			printf("%s> SECONDARY STRUCTURE:\n%s\n",prog,ss);
		*nhelix=0;
		*nsheet=0;
		for(int i=0; i<num_res; i++)
			if(ss[i]=='H')
				(*nhelix)++;
			else if(ss[i]=='E')
				(*nsheet)++;
	}

	//
	// COMPUTING CONTACT DATA
	//
	contact mycontact; // Just one contact required...
	float ta,tb,pa,pb,chi; // inter-frame internal coordinates
	int bond;
	int ncont=0; // contact index for current protein

	// GENERATE A "ROI" MASK (Residues Of Interest), i.e. an array with the neighboring residue indices.
	int *mask; // Auxiliary mask for efficient ROI calculation
	int ires = 0; // Residue index
	pdbIter *iter_ch, *iter_ch2, *iter_res, *iter_atom, *iter_res2, *iter_atom2;
	Residue *res,*res2;
	Chain *ch, *ch2;
	Tcoor N, CA, C, CA2;

	// The residues sequence must be specified by unique identifier (as defined in ResIni.h)
	char *seq;
	seq = (char *) malloc( sizeof(char) * num_res );
	iter_res = new pdbIter( pdb );
	for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues
		seq[iter_res->pos_fragment] = (iter_res->get_fragment())->fragid; // Get residue identifier
	delete iter_res;
	ResAtomIters res_atoms = res_atom_iters(pdb, num_res);

	// Maximum number of interaction frames per residue (to allocate memory for the maximum number of FRames of Interest)
	int maxint = 0;
	for(int i=0; i<nintres; i++)
	{
		if(mapping[i][0] > maxint)
			maxint = mapping[i][0];
	}

	int ifroi = 0; // Index for FROIs
	char *imap, *jmap; // Pointers to i-th or j-th interactions Mapping

	frame *frames; // Residue frames
	if( !( frames = (frame *) malloc(sizeof(frame) * num_res * maxint) ) ) // Allocate the maximum memory possible... later it will be reallocated
	{
		printf( "%s> Error! Unable to allocate memory for the frames. Forcing exit!!!\n", prog);
		exit(1);
	}

	fprintf(stderr,"num_res= %d  maxint= %d  frame= %zu bytes\n",num_res,maxint,sizeof(frame));

	if( chain != '*' ) // When some chain has been selected
	{
		mask = (int *) malloc( sizeof(int) * num_atoms );
		for(int i=0; i<num_atoms; i++)
			mask[i] = -1; // Initialize mask

		iter_ch = new pdbIter( pdb ); // iter to screen chains
		iter_ch2 = new pdbIter( pdb ); // iter to screen chains
		pdbIter **chain_res = chain_res_iters(iter_ch2); // residue iterator of each chain, built once
		ires = 0; // Residue index
		int iatom = 0; // Atom index
		for ( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() ) // iter chains
		{
			ch = ( Chain * ) iter_ch->get_chain();
			iter_res = new pdbIter( ch ); // screens residue atoms of current chain

			if(chain == ch->getName()[0]) // Only screen residues of the "selected chain"
			{
				for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues of the "selected chain"
				{
					res = ( Residue * ) iter_res->get_fragment();
					iter_atom = new pdbIter( res ); // screens residue atoms

					imap = mapping[ (int)(iaa[ (int)(seq[ires]) ]) ]; // get the mapping index for current residue

					int ires2 = 0; // Residue index
					int iatom2 = 0; // Atom index

					for( iter_ch2->pos_chain = 0; !iter_ch2->gend_chain(); iter_ch2->next_chain() ) // iter all chains again
					{
						ch2 = ( Chain * ) iter_ch2->get_chain();
						iter_res2 = chain_res[iter_ch2->pos_chain]; // screens residue atoms of the same chain

						// Non-redundant screening of the same chain
						int begin;
						if (chain == ch2->getName()[0]) // Intra-chain
						{
							if(!use_intra) // If "intra" contacts doesn't have to be used
							{
								continue; // go-to next chain...
							}

							// Intra-chain stuff
							begin = iter_res->pos_fragment + 1; // avoid redundancy (duplicate interactions)
							ires2 = ires + 1; // avoid redundancy (duplicate intra-chain interactions)
							iatom2 = iatom + iter_atom->num_atom();
						}
						else // Inter-chain
						{
							if(!use_inter) // If "inter" contacts doesn't have to be used
							{
								continue; // go-to next chain...
							}

							// Inter-chain stuff
							begin = 0;
						}

						for( iter_res2->pos_fragment = begin; !iter_res2->gend_fragment(); iter_res2->next_fragment() )
						{
							res2 = ( Residue * ) iter_res2->get_fragment();
							bool own_atom2; // a residue missing from the cache gets its own iterator
							iter_atom2 = res_atom_iter(res_atoms, ires2, res2, own_atom2); // screens residue atoms

							jmap = mapping[ (int)(iaa[ (int)(seq[ires2]) ]) ]; // get the mapping index for current residue

							// Checking whether there exists interaction using ADC (Atom Distance Criteria)
							// All atoms from i-th residue are checked against all atoms of j-th residue
							// Sun and He, PlosONE (2011).
							bool incontact = false;
							for( iter_atom->pos_atom = 0; !iter_atom->gend_atom() && !incontact; iter_atom->next_atom() )
							{
								(iter_atom->get_atom())->getPosition(CA);

								for( iter_atom2->pos_atom = 0; !iter_atom2->gend_atom() && !incontact; iter_atom2->next_atom() )
								{
									(iter_atom2->get_atom())->getPosition(CA2);


									// Check if any pair of atoms is closer than 5 A.
									if( (dummy = powf(CA[0]-CA2[0],2)) < adc_cutoff2 )
										if( (dummy += powf(CA[1]-CA2[1],2)) < adc_cutoff2 )
											if( (dummy += powf(CA[2]-CA2[2],2)) < adc_cutoff2 )
											{
												incontact = true; // avoids further inter-atomic distance evaluations

												// Checking frame interactions between interacting residues
												for(int i=0; i<imap[0]; i++) // Screen interaction frames for current i-th residue
												{
													// Get i-th representative atom coordinates
													iter_atom->pos_atom = imap[1+4*i+2]; // i-th CA's position is +2
													(iter_atom->get_atom())->getPosition(CA);

													for(int j=0; j<jmap[0]; j++) // Screen interaction frames for current j-th residue
													{
														// Get j-th representative atom coordinates
														iter_atom2->pos_atom = jmap[1+4*j+2]; // j-th CA's position is +2
														(iter_atom2->get_atom())->getPosition(CA2);

														if( (dummy = powf(CA[0]-CA2[0],2)) < cutoff2 )
															if( (dummy += powf(CA[1]-CA2[1],2)) < cutoff2 )
																if( (dummy += powf(CA[2]-CA2[2],2)) < cutoff2 )
																{

																	// i-th interaction frame calculation (if necessary)
																	if( mask[ iatom + iter_atom->pos_atom ] < 0) // prevents adding any frame twice
																	{
																		mask[ iatom + iter_atom->pos_atom ] = ifroi; // mark as interacting frame using its index

																		// Accumulating the number of contacts per interaction frame type
																		xi[ (int)(imap[1 + 4*i]) ]++; // +0 is the mapping index of the corresponding interaction frame type

																		// Get the required N,CA,C positions to generate current frame.
																		iter_atom->pos_atom = imap[1+4*i+1]; // N's position
																		(iter_atom->get_atom())->getPosition(N);
																		iter_atom->pos_atom = imap[1+4*i+3]; // C's position
																		(iter_atom->get_atom())->getPosition(C);
																		iter_atom->pos_atom = imap[1+4*i+2]; // i-th CA's position is +2 (required later for contact creation!)

																		makeFrame(&frames[ifroi],ires,i,N,CA,C);

																		ifroi++; // update FROI index
																	}

																	// j-th interaction frame calculation (if necessary)
																	if( mask[ iatom2 + iter_atom2->pos_atom ] < 0 ) // prevents adding any frame twice
																	{
																		mask[ iatom2 + iter_atom2->pos_atom ] = ifroi; // mark as interacting frame using its index

																		// Accumulating the number of contacts per interaction frame type
																		xi[ (int)(jmap[1 + 4*j]) ]++; // +0 is the mapping index of the corresponding interaction frame type

																		// Get the required N,CA,C positions to generate current frame.
																		iter_atom2->pos_atom = jmap[1+4*j+1]; // N's position
																		(iter_atom2->get_atom())->getPosition(N);
																		iter_atom2->pos_atom = jmap[1+4*j+3]; // C's position
																		(iter_atom2->get_atom())->getPosition(C);
																		iter_atom2->pos_atom = jmap[1+4*j+2]; // j-th CA's position is +2 (required later for contact creation!)

																		if(begin == 0)
																			makeFrame(&frames[ifroi],-ires2,j,N,CA2,C); // Inter-chain (negative ires)
																		else
																			makeFrame(&frames[ifroi],ires2,j,N,CA2,C);  // Intra-chain (positive ires)

																		ifroi++; // update FROI index
																	}

																	// Create contact
																	int ifa = mask[iatom+iter_atom->pos_atom];
																	int ifb = mask[iatom2+iter_atom2->pos_atom];
																	frames2ic(&frames[ifa],&frames[ifb],&ta,&tb,&pa,&pb,&chi);

																	// Bonding/Non-bonding level
																	bond = (int)fabsf(ires - ires2);
																	if( bond > bonding_thr)
																		bond = 0;

																	// Inter/Intra-chain
																	if(begin == 0) // Inter-chain
																		mycontact.intra = false;
																	else // Intra-chain
																		mycontact.intra = true;

																	// Store in RAM the computed data
																	if(compute_ss)
																	{
																		mycontact.ssA = ss[ires];
																		mycontact.ssB = ss[ires2];
																	}
																	else
																	{
																		mycontact.ssA = 'N';
																		mycontact.ssB = 'N';
																	}
																	mycontact.seqA = seq[ires]; // res-id
																	mycontact.seqB = seq[ires2];
																	mycontact.froitA = frames[ifa].t; // frame-type
																	mycontact.froitB = frames[ifb].t;
																	mycontact.sd = bond;
																	mycontact.d = sqrtf(dummy);
																	mycontact.thetaA = ta;
																	mycontact.thetaB = tb;
																	mycontact.psiA = pa;
																	mycontact.psiB = pb;
																	mycontact.chi = chi;


																	fwrite(&mycontact, sizeof(contact), 1, f_cont); // Write each contact into binary file.

																	ncont++; // Update contact index (for current PDB)

																}
													}
												}
											}
								}
							}

							iatom2 += iter_atom2->num_atom(); // count atoms
							ires2 ++; // count residues
							if(own_atom2) delete iter_atom2;
						}

					}

					iatom += iter_atom->num_atom(); // atom index
					ires++; // count residues
					delete iter_atom;
				}
				delete iter_res; // the break skips the delete after the if/else
				break; // Exit loop once selected chain has been screened!
			}
			else
			{
				// This just keeps "iatom" and "ires" properly updated
				for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter chain's residues
				{
					res = ( Residue * ) iter_res->get_fragment();
					iatom += res->num_atoms(); // count atoms
					ires++; // count residues
				}
			}
			delete iter_res;
		}

		frames = (frame *) realloc(frames, sizeof(frame) * ifroi ); // Reallocating to exactly store "ifroi" residue frame types.

		delete iter_ch;
		free_chain_res_iters(chain_res, iter_ch2);
		delete iter_ch2;
		free(mask);
	}
	else
	{
		fprintf(stderr,"Sorry, contactPDB_ADC() without chain-id specification is not implemented yet! Forcing exit!\n");
		exit(2);

		// All interaction frames must be selected
		ifroi = 0;

		iter_res = new pdbIter( pdb ); // screens residue atoms of current chain
		for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues of the "selected chain"
		{
			res = ( Residue * ) iter_res->get_fragment();
			iter_atom = new pdbIter( res ); // screens residue atoms

			imap = mapping[ (int)(iaa[ (int)(seq[iter_res->pos_fragment]) ]) ]; // Mapping index for current residue

			for(int t=0; t<imap[0]; t++) // screen interaction frames for current i-th residue
			{
				// Accumulating the number of contacts per interaction frame type
				xi[ (int)(imap[1 + 4*t]) ]++; // +0 is the mapping index of the corresponding interaction frame type

				// Get the required N,CA,C positions to generate current frame.
				iter_atom->pos_atom = imap[1+4*t+1]; // N's position
				(iter_atom->get_atom())->getPosition(N);
				iter_atom->pos_atom = imap[1+4*t+2]; // CA's position
				(iter_atom->get_atom())->getPosition(CA);
				iter_atom->pos_atom = imap[1+4*t+3]; // C's position
				(iter_atom->get_atom())->getPosition(C);

				makeFrame(&frames[iter_res->pos_fragment],iter_res->pos_fragment,t,N,CA,C); // Warning... all are "intra-chain"

				ifroi++;
			}
			delete iter_atom; // not needed anymore..
		}
		delete iter_res;
	}

	printf("%s> %d contacts found (%.1f/residue at %.0f A cutoff), %.1f%% from %d available.\n",
			prog,ncont,(float)ncont/num_res,cutoff,100*(float)ncont/(num_res*(num_res-1)/2),num_res*(num_res-1)/2);
	printf("%s> Memory used for contacts: %ld bytes (%.1f MB)\n\n", prog, sizeof(contact)*ncont, (float)sizeof(contact)*ncont/powf(2,20));

	// Free memory
	free(frames);
	free_res_atom_iters(res_atoms);
	free(seq);
	if(compute_ss)
		free(ss);

	return ncont; // Return number of contacts

}


// Compute Order_AVE (4D) contacts for given PDB structure and dump contacts directly to disk in binary format.
// Contacts are detected by inter-frame distance: each interacting point of i-th frame is checked against the interaction
// point of j-th frame.
//  pdb         --> Macromolecule
//  f_cont      --> Output contacts file (the contacts library is directly dumped to disk in binary format)
//  cutoff      --> Maximum distance cutoff
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  ninter      --> Number of interactions in mapping
//  xi 			--> Accumulate the residue molar fractions
//  chain       --> Chain selection ('*' all by default)
//  ss          --> Secondary Structure array (=NULL to disable SS)
//  sas         --> Solvent Accessible Surface array (=NULL to disable SAS)
//  use_intra   --> Set false to disable intra-chain contacts (true by default)
//  use_inter   --> Set false to disable inter-chain contacts (true by default)
int contactPDB_OA(Macromolecule *pdb, FILE *f_cont, float cutoff, char *iaa, char **mapping, int /*ninter*/,
		int *xi, char chain, char *ss, float *sas, bool use_intra, bool use_inter)
{
	float cutoff2, dummy;
	int num_res = pdb->get_num_fragments();

	cutoff2 = cutoff*cutoff; // To test distances efficiently

	Residue *res;
	pdbIter *iter_atom;

	//
	// COMPUTING CONTACT DATA
	//
	contact mycontact; // Just one contact required...
	float ta,tb,chi; // inter-frame internal coordinates
	int bond;
	int ncont=0; // contact index for current protein

	// GENERATE A "ROI" MASK (Residues Of Interest), i.e. an array with the neighboring residue indices.
	int ires = 0; // Residue index
	pdbIter *iter_ch, *iter_ch2, *iter_res, *iter_res2, *iter_atom2;
	Residue *res2;
	Chain *ch, *ch2;
	Tcoor N, CA, N2, CA2;
	pdbIter *iter_prev = NULL,*iter_prev2 = NULL; // Previous residues iterators

	// The residues sequence must be specified by unique identifier (as defined in ResIni.h)
	char *seq;
	seq = (char *) malloc( sizeof(char) * num_res );
	iter_res = new pdbIter( pdb );
	for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues
		seq[iter_res->pos_fragment] = (iter_res->get_fragment())->fragid; // Get residue identifier
	delete iter_res;
	ResAtomIters res_atoms = res_atom_iters(pdb, num_res);

	// Maximum number of interaction frames per residue (to allocate memory for the maximum number of FRames of Interest)
	int maxint = 0;
	for(int i=0; i<nintres; i++)
	{
		if(mapping[i][0] > maxint)
			maxint = mapping[i][0];
	}

	char *imap, *jmap; // Pointers to i-th or j-th interactions Mapping
	char mysas; // SAS very short int...

	if( chain != '*' ) // When some chain has been selected
	{
		iter_ch = new pdbIter( pdb ); // iter to screen chains
		iter_ch2 = new pdbIter( pdb ); // iter to screen chains
		pdbIter **chain_res = chain_res_iters(iter_ch2); // residue iterator of each chain, built once
		ires = 0; // Residue index
		int iatom = 0; // Atom index
		for( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() ) // iter chains
		{
			ch = ( Chain * ) iter_ch->get_chain();
			iter_res = new pdbIter( ch ); // screens residues of current chain

			if(chain == ch->getName()[0]) // Only screen residues of the "selected chain"
			{
				for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues of the "selected chain"
				{
					res = ( Residue * ) iter_res->get_fragment();
					iter_atom = new pdbIter( res ); // screens residue atoms

					imap = mapping[ (int)(iaa[ (int)(seq[ires]) ]) ]; // get the mapping index for current residue

					int ires2 = 0; // Residue index
					int iatom2 = 0; // Atom index

					for( iter_ch2->pos_chain = 0; !iter_ch2->gend_chain(); iter_ch2->next_chain() ) // iter all chains again
					{
						ch2 = ( Chain * ) iter_ch2->get_chain();
						iter_res2 = chain_res[iter_ch2->pos_chain]; // screens residue atoms of current chain

						// Non-redundant screening of the same chain
						int begin;
						if (chain == ch2->getName()[0]) // Intra-chain
						{
							if(!use_intra) // If "intra" contacts doesn't have to be used
							{
								continue; // go-to next chain...
							}

							// Intra-chain stuff
							begin = iter_res->pos_fragment + 1; // avoid redundancy (duplicate interactions)
							ires2 = ires + 1; // avoid redundancy (duplicate interactions)
							iatom2 = iatom + iter_atom->num_atom(); // first atom of ires+1 residue
						}
						else // Inter-chain
						{
							if(!use_inter) // If "inter" contacts doesn't have to be used
							{
								continue; // go-to next chain...
							}

							// Inter-chain stuff
							begin = 0; // then, all residues must be screened
						}

						for( iter_res2->pos_fragment = begin; !iter_res2->gend_fragment(); iter_res2->next_fragment() )
						{
							res2 = ( Residue * ) iter_res2->get_fragment();
							bool own_atom2; // a residue missing from the cache gets its own iterator
							iter_atom2 = res_atom_iter(res_atoms, ires2, res2, own_atom2); // screens residue atoms

							// Get previous j-th residue iterator
							if(iter_res2->pos_fragment > 0) // If not first residue, get previous residue
							{
								iter_res2->pos_fragment--; // select previous residue index
								iter_prev2 = new pdbIter( ( Residue * ) iter_res2->get_fragment() );
								iter_res2->pos_fragment++; // restore current residue index
							}

							jmap = mapping[ (int)(iaa[ (int)(seq[ires2]) ]) ]; // get the mapping index for current j-th residue

							// Checking frame interactions between interacting residues
							for(int i=0; i<imap[0]; i++) // Screen interactions array for current i-th residue
							{
								// If atom index belongs to previous residue but there is not previous residue, skip!
								if(iter_res->pos_fragment == 0 && imap[1+4*i+1] < 0)
									continue;

								// Get i-th representative atom coordinates
								iter_atom->pos_atom = imap[1+4*i+2]; // i-th CA's position is +2
								(iter_atom->get_atom())->getPosition(CA);

								for(int j=0; j<jmap[0]; j++) // Screen interactions for current j-th residue
								{
									// If atom index belongs to previous residue but there is not previous residue, skip!
									if(iter_res2->pos_fragment == 0 && jmap[1+4*j+1] < 0)
										continue;

									// Get j-th representative atom coordinates
									iter_atom2->pos_atom = jmap[1+4*j+2]; // j-th CA's position is +2
									(iter_atom2->get_atom())->getPosition(CA2);

									if( (dummy = powf(CA[0]-CA2[0],2)) < cutoff2 )
									{
										if( (dummy += powf(CA[1]-CA2[1],2)) < cutoff2 )
										{
											if( (dummy += powf(CA[2]-CA2[2],2)) < cutoff2 )
											{
												// Accumulating the number of contacts per interaction frame type
												xi[ (int)(imap[1 + 4*i]) ]++; // +0 is the mapping index of the corresponding interaction frame type

												// Get the required N,CA (ir,i) positions for i-th frame
												if(imap[1+4*i+1] >= 0)
												{
													iter_atom->pos_atom = imap[1+4*i+1]; // N's position (>=0 --> in current residue)
													(iter_atom->get_atom())->getPosition(N);
												}
												else
												{
													iter_prev->pos_atom = -imap[1+4*i+1]; // N's position (<0 --> in previous residue)
													(iter_prev->get_atom())->getPosition(N);
												}

												// Accumulating the number of contacts per interaction frame type
												xi[ (int)(jmap[1 + 4*j]) ]++; // +0 is the mapping index of the corresponding interaction frame type

												// Get the required N,CA (jr,j) positions for j-th frame
												if(jmap[1+4*j+1] >= 0)
												{
													iter_atom2->pos_atom = jmap[1+4*j+1]; // N's position (>=0 --> in current residue)
													(iter_atom2->get_atom())->getPosition(N2);
												}
												else
												{
													iter_prev2->pos_atom = -jmap[1+4*j+1]; // N's position (<0 --> in previous residue)
													(iter_prev2->get_atom())->getPosition(N2);
												}


												// Get Order_AVE's Internal Coordinates
												frames2ic_OA(CA,CA2,N,N2,&ta,&tb,&chi);
												//            i,  j, ir, jr

												bond = (int)fabsf(ires - ires2);
												if( bond > bonding_thr)
													bond = 0;

												if(begin == 0) // Inter-chain
													mycontact.intra = false;
												else // Intra-chain
													mycontact.intra = true;

												// Store in RAM the computed data
												if(ss != NULL)
												{
													mycontact.ssA = ss[ires];
													mycontact.ssB = ss[ires2];
												}
												else
												{
													mycontact.ssA = '-';
													mycontact.ssB = '-';
												}
												if(sas != NULL)
												{
													mysas = (char) roundf(sas[ires]);
													mycontact.sasA = mysas; // Solvent Accessible Surface of A (a char: the old "< 256" clamp never applied, see docs/REFACTOR.md)

													mysas = (char) roundf(sas[ires2]);
													mycontact.sasB = mysas; // Solvent Accessible Surface of B (a char: the old "< 256" clamp never applied, see docs/REFACTOR.md)
												}
												else
												{
													mycontact.sasA = 255;     // Solvent Accessible Surface of A
													mycontact.sasB = 255;     // Solvent Accessible Surface of B
												}
												mycontact.seqA = seq[ires];
												mycontact.seqB = seq[ires2];
												mycontact.froitA = i;
												mycontact.froitB = j;
												mycontact.sd = bond;
												mycontact.d = sqrtf(dummy);
												mycontact.thetaA = ta; // Alpha angle
												mycontact.thetaB = tb; // Beta angle
												mycontact.psiA = 0.0; // Not used in Order_AVE
												mycontact.psiB = 0.0; // Not used in Order_AVE
												mycontact.chi = chi; // Gamma angle

												// MON: COMMENT THIS

												fwrite(&mycontact, sizeof(contact), 1, f_cont); // Write each contact into binary file.

												ncont++; // Update contact index (for current PDB)
											}
										}
									}
								}
							}

							iatom2 += iter_atom2->num_atom(); // count atoms
							ires2 ++; // count residues
							if(own_atom2) delete iter_atom2;

							if(iter_res2->pos_fragment > 0) // If not first iteration, delete previous iterator
								delete iter_prev2; // delete previous residue iterator
						}
					}

					iatom += iter_atom->num_atom(); // atom index
					ires++; // count residues
					delete iter_atom;

					if(iter_res->pos_fragment > 0) // Non first residue
						delete iter_prev; // delete previous residue iterator
					iter_prev = new pdbIter( res ); // screens residue atoms
				}
				delete iter_prev; // delete previous residue iterator
				delete iter_res; // the break skips the delete after the if/else
				break; // Exit loop once selected chain has been screened!
			}
			else
			{
				for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter unselected-chain's residues
				{
					res = ( Residue * ) iter_res->get_fragment();
					iatom += res->num_atoms(); // count atoms
					ires++; // count residues
				}
			}
			delete iter_res;
		}

		delete iter_ch;
		free_chain_res_iters(chain_res, iter_ch2);
		delete iter_ch2;
	}
	else // Not implemented
	{
		fprintf(stderr,"Sorry, contactPDB() without chain-id specification is not implemented yet! Forcing exit!\n");
		exit(2);
	}

	printf("%s> %d contacts found (%.1f/residue at %.0f A cutoff), %.1f%% from %d available.\n",
			prog,ncont,(float)ncont/num_res,cutoff,100*(float)ncont/(num_res*(num_res-1)/2),num_res*(num_res-1)/2);
	printf("%s> Memory used for contacts: %ld bytes (%.1f MB)\n\n", prog, sizeof(contact)*ncont, (float)sizeof(contact)*ncont/powf(2,20));

	// Free memory
	free_res_atom_iters(res_atoms);
	free(seq);

	return ncont; // Return number of contacts
}


// Compute contacts for given PDB structure and dump contacts directly to disk in binary format.
//   Contacts are detected by inter-frame distance: each interacting point of i-th frame is checked against the interaction point of j-th frame
//  pdb         --> Macromolecule
//  f_cont      --> Output contacts file (the contacts library is directly dumped to disk in binary format)
//  cutoff      --> Maximum distance cutoff
//  nhelix      --> Number of residues with alpha-helix conformation processed so far
//  nsheet      --> Number of residues with beta-sheet conformation processed so far
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  ninter      --> Number of interactions in mapping
//  xi 			--> Accumulate the residue molar fractions
//  chain       --> Chain selection ('*' all by default)
//  ss          --> Secondary Structure array (=NULL to disable SS)
//  sas         --> Solvent Accessible Surface array (=NULL to disable SAS)
//  use_intra   --> Set false to disable intra-chain contacts (true by default)
//  use_inter   --> Set false to disable inter-chain contacts (true by default)
int contactPDB(Macromolecule *pdb, FILE *f_cont, float cutoff, int */*nhelix*/, int */*nsheet*/, char *iaa, char **mapping, int /*ninter*/,
		int *xi, char chain, char *ss, float *sas, bool use_intra, bool use_inter)
{
	float cutoff2, dummy;
	int num_atoms = pdb->get_num_atoms();
	int num_res = pdb->get_num_fragments();

	cutoff2 = cutoff*cutoff; // To test distances efficiently

//	// Get secondary structure
//

	Residue *res;
	pdbIter *iter_atom;

	//
	// COMPUTING CONTACT DATA
	//
	contact mycontact; // Just one contact required...
	float ta,tb,pa,pb,chi; // inter-frame internal coordinates
	int bond;
	int ncont=0; // contact index for current protein

	// GENERATE A "ROI" MASK (Residues Of Interest), i.e. an array with the neighboring residue indices.
	int *mask; // Auxiliary mask for efficient ROI calculation
	int ires = 0; // Residue index
	pdbIter *iter_ch, *iter_ch2, *iter_res, *iter_res2, *iter_atom2;
	Residue *res2;
	Chain *ch, *ch2;
	Tcoor N, CA, C, CA2;

	// The residues sequence must be specified by unique identifier (as defined in ResIni.h)
	char *seq;
	seq = (char *) malloc( sizeof(char) * num_res );
	iter_res = new pdbIter( pdb );
	for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues
		seq[iter_res->pos_fragment] = (iter_res->get_fragment())->fragid; // Get residue identifier
	delete iter_res;
	ResAtomIters res_atoms = res_atom_iters(pdb, num_res);

	// Maximum number of interaction frames per residue (to allocate memory for the maximum number of FRames of Interest)
	int maxint = 0;
	for(int i=0; i<nintres; i++)
	{
		if(mapping[i][0] > maxint)
			maxint = mapping[i][0];
	}

	int ifroi = 0; // Index for FROIs
	char *imap, *jmap; // Pointers to i-th or j-th interactions Mapping
	int ifa,ifb;
	char mysas; // SAS very short int...

	frame *frames; // Residue frames
	frames = (frame *) malloc(sizeof(frame) * num_res * maxint); // Allocate the maximum memory possible... later it will be reallocated

	if( chain != '*' ) // When some chain has been selected
	{
		mask = (int *) malloc( sizeof(int) * num_atoms );
		for(int i=0; i<num_atoms; i++)
			mask[i] = -1; // Initialize mask

		iter_ch = new pdbIter( pdb ); // iter to screen chains
		iter_ch2 = new pdbIter( pdb ); // iter to screen chains
		pdbIter **chain_res = chain_res_iters(iter_ch2); // residue iterator of each chain, built once
		ires = 0; // Residue index
		int iatom = 0; // Atom index
		for( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() ) // iter chains
		{
			ch = ( Chain * ) iter_ch->get_chain();
			iter_res = new pdbIter( ch ); // screens residues of current chain

			if(chain == ch->getName()[0]) // Only screen residues of the "selected chain"
			{
				for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues of the "selected chain"
				{
					res = ( Residue * ) iter_res->get_fragment();
					iter_atom = new pdbIter( res ); // screens residue atoms

					imap = mapping[ (int)(iaa[ (int)(seq[ires]) ]) ]; // get the mapping index for current residue

					int ires2 = 0; // Residue index
					int iatom2 = 0; // Atom index

					for( iter_ch2->pos_chain = 0; !iter_ch2->gend_chain(); iter_ch2->next_chain() ) // iter all chains again
					{
						ch2 = ( Chain * ) iter_ch2->get_chain();
						iter_res2 = chain_res[iter_ch2->pos_chain]; // screens residue atoms of current chain

						// Non-redundant screening of the same chain
						int begin;
						if (chain == ch2->getName()[0]) // Intra-chain
						{
							if(!use_intra) // If "intra" contacts doesn't have to be used
							{
								iatom2 += iter_res2->num_atom(); // skipping the 2nd chain so "iatom2" must be updated accordingly
								ires2 +=  iter_res2->num_fragment(); // skipping the 2nd chain so "ires2" must be updated accordingly
								continue; // go-to next chain...
							}

							// Intra-chain stuff
							begin = iter_res->pos_fragment + 1; // avoid redundancy (duplicate interactions)
							ires2 = ires + 1; // avoid redundancy (duplicate interactions)
							iatom2 = iatom + iter_atom->num_atom();
						}
						else // Inter-chain
						{
							if(!use_inter) // If "inter" contacts doesn't have to be used
							{
								iatom2 += iter_res2->num_atom(); // skipping the 2nd chain so "iatom2" must be updated accordingly
								ires2 +=  iter_res2->num_fragment(); // skipping the 2nd chain so "ires2" must be updated accordingly
								continue; // go-to next chain...
							}

							// Inter-chain stuff
							begin = 0;
						}

						for( iter_res2->pos_fragment = begin; !iter_res2->gend_fragment(); iter_res2->next_fragment() )
						{
							res2 = ( Residue * ) iter_res2->get_fragment();
							bool own_atom2; // a residue missing from the cache gets its own iterator
							iter_atom2 = res_atom_iter(res_atoms, ires2, res2, own_atom2); // screens residue atoms

							jmap = mapping[ (int)(iaa[ (int)(seq[ires2]) ]) ]; // get the mapping index for current j-th residue

							// Checking frame interactions between interacting residues
							for(int i=0; i<imap[0]; i++) // Screen interactions array for current i-th residue
							{
								// Get i-th representative atom coordinates
								iter_atom->pos_atom = imap[1+4*i+2]; // i-th CA's position is +2
								(iter_atom->get_atom())->getPosition(CA);

								for(int j=0; j<jmap[0]; j++) // Screen interactions for current j-th residue
								{
									// Get j-th representative atom coordinates
									iter_atom2->pos_atom = jmap[1+4*j+2]; // j-th CA's position is +2
									(iter_atom2->get_atom())->getPosition(CA2);

									if( (dummy = powf(CA[0]-CA2[0],2)) < cutoff2 )
									{
										if( (dummy += powf(CA[1]-CA2[1],2)) < cutoff2 )
										{
											if( (dummy += powf(CA[2]-CA2[2],2)) < cutoff2 )
											{
												// i-th interaction frame calculation (if necessary)
												if( (ifa = mask[ iatom+iter_atom->pos_atom ]) < 0) // prevents adding any frame twice
												{
													ifa = mask[ iatom+iter_atom->pos_atom ] = ifroi; // mark as interacting frame using its index

													// Accumulating the number of contacts per interaction frame type
													xi[ (int)(imap[1 + 4*i]) ]++; // +0 is the mapping index of the corresponding interaction frame type

													// Get the required N,CA,C positions to generate current frame.
													iter_atom->pos_atom = imap[1+4*i+1]; // N's position
													(iter_atom->get_atom())->getPosition(N);
													iter_atom->pos_atom = imap[1+4*i+3]; // C's position
													(iter_atom->get_atom())->getPosition(C);
													iter_atom->pos_atom = imap[1+4*i+2]; // CA's position (required later for contact creation!)

													makeFrame(&frames[ifroi],ires,i,N,CA,C);

													ifroi++; // update FROI index
												}

												// j-th interaction frame calculation (if necessary)
												if( (ifb = mask[ iatom2+iter_atom2->pos_atom ]) < 0 ) // prevents adding any frame twice
												{
													ifb = mask[ iatom2+iter_atom2->pos_atom ] = ifroi; // mark as interacting frame using its index

													// Accumulating the number of contacts per interaction frame type
													xi[ (int)(jmap[1 + 4*j]) ]++; // +0 is the mapping index of the corresponding interaction frame type

													// Get the required N,CA,C positions to generate current frame.
													iter_atom2->pos_atom = jmap[1+4*j+1]; // N's position
													(iter_atom2->get_atom())->getPosition(N);
													iter_atom2->pos_atom = jmap[1+4*j+3]; // C's position
													(iter_atom2->get_atom())->getPosition(C);
													iter_atom2->pos_atom = jmap[1+4*j+2]; // CA's position (required later for contact creation!)

													if(begin == 0)
														makeFrame(&frames[ifroi],-ires2,j,N,CA2,C); // Inter-chain (negative ires)
													else
														makeFrame(&frames[ifroi],ires2,j,N,CA2,C);  // Intra-chain (positive ires)

													ifroi++; // update FROI index
												}

												// Create contact

												frames2ic(&frames[ifa],&frames[ifb],&ta,&tb,&pa,&pb,&chi);

												bond = (int) fabsf( ires - ires2 );
												if( bond > bonding_thr)
													bond = 0;

												if(begin == 0) // Inter-chain
												{
													mycontact.intra = false; // Inter
													bond = 0; // Inter-chain alwais is Non-bonding (0= non-bonding)
												}
												else // Intra-chain
													mycontact.intra = true; // Intra

												// Store in RAM the computed data
												if(ss != NULL)
												{
													mycontact.ssA = ss[ires];
													mycontact.ssB = ss[ires2];
												}
												else
												{
													mycontact.ssA = '-';
													mycontact.ssB = '-';
												}

												// Casting float SAS into char (very short int) SAS
												if(sas != NULL)
												{
													mysas = (char) roundf( sas[ires] );
													if(mysas < 100)
														mycontact.sasA = mysas;     // Solvent Accessible Surface of A
													else
														mycontact.sasA = 100; // Set the maximum for a "char"

													mysas = (char) roundf(sas[ires2]);
													if(mysas < 100)
														mycontact.sasB = mysas;     // Solvent Accessible Surface of B
													else
														mycontact.sasB = 100; // Set the maximum for a "char"
												}
												else
												{
													mycontact.sasA = 100;     // Solvent Accessible Surface of A
													mycontact.sasB = 100;     // Solvent Accessible Surface of B
												}

												mycontact.seqA = seq[ires];
												mycontact.seqB = seq[ires2];
												mycontact.froitA = frames[ifa].t;
												mycontact.froitB = frames[ifb].t;
												mycontact.sd = bond;
												mycontact.d = sqrtf(dummy);
												mycontact.thetaA = ta;
												mycontact.thetaB = tb;
												mycontact.psiA = pa;
												mycontact.psiB = pb;
												mycontact.chi = chi;


												fwrite(&mycontact, sizeof(contact), 1, f_cont); // Write each contact into binary file.

												ncont++; // Update contact index (for current PDB)
											}
										}
									}
								}
							}

							iatom2 += iter_atom2->num_atom(); // count atoms
							ires2 ++; // count residues
							if(own_atom2) delete iter_atom2;
						}

					}

					iatom += iter_atom->num_atom(); // atom index
					ires++; // count residues
					delete iter_atom;
				}
				delete iter_res; // the break skips the delete after the if/else
				break; // Exit loop once selected chain has been screened!
			}
			else
			{
				for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter unselected-chain's residues
				{
					res = ( Residue * ) iter_res->get_fragment();
					iatom += res->num_atoms(); // count atoms
					ires++; // count residues
				}
			}
			delete iter_res;
		}
		frames = (frame *) realloc(frames, sizeof(frame) * ifroi ); // Reallocating to exactly store "ifroi" residue frame types.

		delete iter_ch;
		free_chain_res_iters(chain_res, iter_ch2);
		delete iter_ch2;
		free(mask);
	}
	else
	{
		fprintf(stderr,"Sorry, contactPDB() without chain-id specification is not implemented yet! Forcing exit!\n");
		exit(2);

		// All interaction frames must be selected
		ifroi = 0;

		iter_res = new pdbIter( pdb ); // screens residue atoms of current chain
		for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues of the "selected chain"
		{
			res = ( Residue * ) iter_res->get_fragment();
			iter_atom = new pdbIter( res ); // screens residue atoms

			imap = mapping[ (int)(iaa[ (int)(seq[iter_res->pos_fragment]) ]) ];

			for(int t=0; t<imap[0]; t++) // screen interaction frames for current i-th residue
			{
				// Accumulating the number of contacts per interaction frame type
				xi[ (int)(imap[1 + 4*t]) ]++; // +0 is the mapping index of the corresponding interaction frame type

				// Get the required N,CA,C positions to generate current frame.
				iter_atom->pos_atom = imap[1+4*t+1]; // N's position
				(iter_atom->get_atom())->getPosition(N);
				iter_atom->pos_atom = imap[1+4*t+2]; // CA's position
				(iter_atom->get_atom())->getPosition(CA);
				iter_atom->pos_atom = imap[1+4*t+3]; // C's position
				(iter_atom->get_atom())->getPosition(C);

				makeFrame(&frames[iter_res->pos_fragment],iter_res->pos_fragment,t,N,CA,C); // Warning... all are "intra-chain"

				ifroi++;
			}
			delete iter_atom; // not needed anymore..
		}
		delete iter_res;
	}

	printf("%s> %d contacts found (%.1f/residue at %.0f A cutoff), %.1f%% from %d available.\n",
			prog,ncont,(float)ncont/num_res,cutoff,100*(float)ncont/(num_res*(num_res-1)/2),num_res*(num_res-1)/2);
	printf("%s> Memory used for contacts: %ld bytes (%.1f MB)\n\n", prog, sizeof(contact)*ncont, (float)sizeof(contact)*ncont/powf(2,20));

	// Free memory
	free(frames);
	free_res_atom_iters(res_atoms);
	free(seq);

	return ncont; // Return number of contacts
}


// Compute contacts for given PDB structure and dump contacts directly to disk in binary format.
//  pdb         --> Macromolecule
//  f_cont      --> Output contacts file (the contacts library is directly dumped to disk in binary format)
//  cutoff      --> Maximum distance cutoff
//  p_icont     --> Accumulate the total number of contacts processed so far
//  tnum_res    --> Accumulate the total number of residues processed so far
//  thelix      --> Accumulate the total number of residues with alpha-helix conformation processed so far
//  tsheet      --> Accumulate the total number of residues with beta-sheet conformation processed so far
//  iaa         --> Residues mapping into the mapping table
//  mapping     --> Mapping table with the atom indices to define the orthogonal framework and obtain the pairwise distances
//  ninter      --> Number of interactions in mapping
//  xi 			--> Accumulate the residue molar fractions
//  chain       --> Chain selection ('*' all by default)
//  compute_ss  --> Set true to compute Secondary Structure (false by default)
//  compute_sas --> Set true to compute Solvent Accessible Surface (false by default)
int contactPDB_old(Macromolecule *pdb, FILE *f_cont, float cutoff, int *tnum_res, float *thelix, float *tsheet, char *iaa, char **mapping, int /*ninter*/,
		int *xi, char chain, bool compute_ss, bool /*compute_sas*/)
{
	float cutoff2, dummy;
	int num_atoms = pdb->get_num_atoms();
	int num_res = pdb->get_num_fragments();
	*tnum_res += num_res; // Count the total number of residues

	cutoff2 = cutoff*cutoff; // To test distances efficiently


	// Get secondary structure
	char *ss = NULL; // Secondary structure
	if(compute_ss)
	{
		ss = pdb->secondary_structure(true); // (H=helix, E=strand, C=coil)

		if(verb>0)
			printf("%s> SECONDARY STRUCTURE:\n%s\n",prog,ss);
		float helix=0,sheet=0;
		for(int i=0; i<num_res; i++)
			if(ss[i]=='H')
				helix++;
			else if(ss[i]=='E')
				sheet++;
		*thelix += helix;
		*tsheet += sheet;
		helix /= num_res;
		sheet /= num_res;
		printf("%s> Secondary structure: %.1f %% Helix, %.1f %% Sheet, and %.1f %% Rest\n",prog, 100*helix, 100*sheet, 100*(1-helix-sheet));
	}

	Residue *res;
	pdbIter *iter_atom;

//	// COMPUTE SAS (Solvent Accessible Surface)
//
//
//		// Getting the Average or Maximum SAS from residue atoms
//
//

	// GENERATE A "ROI" MASK (Residues Of Interest), i.e. an array with the neighboring residue indices.
	bool *mask; // Auxiliary mask for efficient ROI calculation
	int ires = 0; // Residue index
	pdbIter *iter_ch, *iter_ch2, *iter_res, *iter_res2, *iter_atom2;
	Residue *res2;
	Chain *ch, *ch2;
	Tcoor CA, CA2;

	// The residues sequence must be specified by unique identifier (as defined in ResIni.h)
	char *seq;
	seq = (char *) malloc( sizeof(char) * num_res );
	iter_res = new pdbIter( pdb );
	for( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues
		seq[iter_res->pos_fragment] = (iter_res->get_fragment())->fragid; // Get residue identifier
	delete iter_res;

	// Maximum number of interaction frames per residue (to allocate memory for the maximum number of FRames of Interest)
	int maxint = 0;
	for(int i=0; i<nintres; i++)
	{
		if(mapping[i][0] > maxint)
			maxint = mapping[i][0];
	}

	int *froi; // FRames of Interest
	char *froit; // Residue of Interest Type
	int ifroi = 0; // Index for FROIs
	char *imap, *jmap; // Pointers to i-th or j-th interactions Mapping
	froi = (int *) malloc( sizeof(int) * num_res * maxint ); // allocate the maximum memory possible... later it will be reallocated
	froit = (char *) malloc( sizeof(char) * num_res * maxint ); // allocate the maximum memory possible... later it will be reallocated

	if( chain != '*' ) // When some chain has been selected
	{
		mask = (bool *) malloc( sizeof(bool) * num_atoms );
		for(int i=0; i<num_atoms; i++)
			mask[i] = false; // Initialize mask

		iter_ch = new pdbIter( pdb ); // iter to screen chains
		iter_ch2 = new pdbIter( pdb ); // iter to screen chains
		ires = 0; // Residue index
		int iatom = 0; // Atom index
		for ( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() ) // iter chains
		{
			ch = ( Chain * ) iter_ch->get_chain();
			iter_res = new pdbIter( ch ); // screens residue atoms of current chain

			if (chain == ch->getName()[0]) // Only screen residues of the "selected chain"
			{
				for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter residues of the "selected chain"
				{
					res = ( Residue * ) iter_res->get_fragment();
					iter_atom = new pdbIter( res ); // screens residue atoms

					imap = mapping[ (int)(iaa[ (int)(seq[ires]) ]) ]; // get the mapping index for current residue

					int ires2 = 0; // Residue index
					int iatom2 = 0; // Atom index

					for( iter_ch2->pos_chain = 0; !iter_ch2->gend_chain(); iter_ch2->next_chain() ) // iter all chains again
					{
						ch2 = ( Chain * ) iter_ch2->get_chain();
						iter_res2 = new pdbIter( ch2 ); // screens residue atoms of the same chain

						// Non-redundant screening of the same chain
						int begin;
						if (chain == ch2->getName()[0]) // Intra-chain
						{
							begin = iter_res->pos_fragment + 1; // avoid redundancy (duplicate interactions)
							ires2 = ires + 1; // avoid redundancy (duplicate interactions)
							iatom2 = iatom + iter_atom->num_atom();
						}
						else // Inter-chain
							begin = 0;

						for( iter_res2->pos_fragment = begin; !iter_res2->gend_fragment(); iter_res2->next_fragment() )
						{
							res2 = ( Residue * ) iter_res2->get_fragment();
							iter_atom2 = new pdbIter( res2 ); // screens residue atoms

							jmap = mapping[ (int)(iaa[ (int)(seq[ires2]) ]) ]; // get the mapping index for current residue

							for(int i=0; i<imap[0]; i++) // Screen interactions array for current i-th residue
							{
								iter_atom->pos_atom = imap[1+4*i+2]; // i-th CA's position is +2
								(iter_atom->get_atom())->getPosition(CA);

								for(int j=0; j<jmap[0]; j++) // Screen interactions for current j-th residue
								{
									iter_atom2->pos_atom = jmap[1+4*j+2]; // j-th CA's position is +2
									(iter_atom2->get_atom())->getPosition(CA2);

									if( (dummy = powf(CA[0]-CA2[0],2)) < cutoff2 )
									{
										if( (dummy += powf(CA[1]-CA2[1],2)) < cutoff2 )
										{
											if( (dummy += powf(CA[2]-CA2[2],2)) < cutoff2 )
											{
												// i-th interaction frame
												if( !(mask[ iatom + iter_atom->pos_atom ]) ) // prevents adding any frame twice
												{
													mask[ iatom + iter_atom->pos_atom ] = true; // mark as interacting atom

													// Accumulating the number of contacts per interaction frame type
													xi[ (int)(imap[1 + 4*i]) ]++; // +0 is the mapping index of the corresponding interaction frame type

													froit[ifroi] = i; // store the type of interaction frame
													froi[ifroi] = ires; // Always Intra-chain (>0)

													ifroi++; // update FROI index
												}

												// j-th interaction frame
												if( !(mask[ iatom2 + iter_atom2->pos_atom ]) ) // prevents adding any frame twice
												{
													mask[ iatom2 + iter_atom2->pos_atom ] = true; // mark as interacting atom

													// Accumulating the number of contacts per interaction frame type
													xi[ (int)(jmap[1 + 4*j]) ]++; // +0 is the mapping index of the corresponding interaction frame type

													froit[ifroi] = j; // store the type of interaction frame
													if(begin == 0)
														froi[ifroi] = -ires2; // Inter-chain
													else
														froi[ifroi] = ires2; // Intra-chain

													ifroi++; // update ROI index
												}
											}
										}
									}
								}
							}

							iatom2 += iter_atom2->num_atom(); // count atoms
							ires2 ++; // count residues
							delete iter_atom2;
						}

						delete iter_res2;
					}

					iatom += iter_atom->num_atom(); // atom index
					ires++; // count residues
					delete iter_atom;
				}
				delete iter_res; // the break skips the delete after the if/else
				break; // Exit loop once selected chain has been screened!
			}
			else
			{
				for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() ) // iter chain's residues
				{
					res = ( Residue * ) iter_res->get_fragment();
					iatom += res->num_atoms(); // count atoms
					ires++; // count residues
				}
			}
			delete iter_res;
		}

		froi = (int *) realloc(froi, sizeof(int) * ifroi ); // Reallocating to exactly store "ifroi" residue frames.
		froit = (char *) realloc(froit, sizeof(char) * ifroi ); // Reallocating to exactly store "ifroi" residue frame types.
		delete iter_ch;
		delete iter_ch2;
		free(mask);
	}
	else
	{
		// All interaction frames must be selected
		ifroi = 0;
		for(int i=0; i<num_res; i++) // screen residues
		{
			imap = mapping[ (int)(iaa[ (int)(seq[i]) ]) ];

			for(int t=0; t<imap[0]; t++) // screen interaction frames for current i-th residue
			{
				// Accumulating the number of contacts per interaction frame type
				xi[ (int)(imap[1 + 4*t]) ]++; // +0 is the mapping index of the corresponding interaction frame type

				froi[ifroi] = i; // Always Intra-chain (>0)
				froit[ifroi] = t; // store the type of interaction frame
				ifroi++;
			}
		}
	}

	// Some variables...
	Tcoor N,C,r12,r13;

	//
	// COMPUTING RESIDUE FRAMES
	//
	frame *frames; // Residue frames
	frames = (frame *) malloc(sizeof(frame)*ifroi); // Allocate as many frames as ROIs.
	iter_res = new pdbIter( pdb ); // iter to screen segments

	for( int i=0; i<ifroi; i++ ) // only iter ROIs
	{
		frames[i].i = froi[i]; // Residue index for current frame  (>0 indicates Intra-chain, and <0 Other-chain)

		// Current ROI (>0 indicates Intra-chain, and <0 Inter-chain).
		if(froi[i] > 0)
			ires = froi[i];
		else
			ires = -froi[i]; // A valid index is required!

		// Get the required N,CA,C positions to generate current frame.
		iter_res->pos_fragment = ires;
		res = ( Residue * ) iter_res->get_fragment(); // current ROI residue
		iter_atom = new pdbIter( res ); // screens residue atoms
		iter_atom->pos_atom = mapping[(int)(seq[ires])] [1+4*froit[i]+1]; // N's position
		(iter_atom->get_atom())->getPosition(N);
		iter_atom->pos_atom = mapping[(int)(seq[ires])] [1+4*froit[i]+2]; // CA's position
		(iter_atom->get_atom())->getPosition(CA);
		iter_atom->pos_atom = mapping[(int)(seq[ires])] [1+4*froit[i]+3]; // C's position
		(iter_atom->get_atom())->getPosition(C);
		delete iter_atom; // not needed anymore..

		frames[i].p[0] = CA[0]; // Residue position for current frame
		frames[i].p[1] = CA[1]; // Residue position for current frame
		frames[i].p[2] = CA[2]; // Residue position for current frame

		// Compute residue frames (Eq.1 from GOAP's paper Zhou and Skolnik 2011. A1=N, A=CA, A2=C)
		diff3D(N,CA,r12);
		diff3D(C,CA,r13);
		sum3D(r12, r13, frames[i].vz);
		normalize3D(frames[i].vz); // Vz computed
		cross3D(frames[i].vz,r13,frames[i].vy);
		normalize3D(frames[i].vy); // Vy computed
		cross3D(frames[i].vy,frames[i].vz,frames[i].vx); // Vx computed

		if(debug)
			fprintf(stderr,"%3d  Vx %8.3f %8.3f %8.3f   Vy %8.3f %8.3f %8.3f   Vz %8.3f %8.3f %8.3f   d= %.3f %.3f %.3f\n",ires+1,
					frames[i].vx[0],frames[i].vx[1],frames[i].vx[2],
					frames[i].vy[0],frames[i].vy[1],frames[i].vy[2],
					frames[i].vz[0],frames[i].vz[1],frames[i].vz[2],
					norm3D(frames[i].vx),norm3D(frames[i].vy),norm3D(frames[i].vz) );

	}
	delete iter_res;

	//
	// COMPUTING CONTACT DATA
	//
	contact mycontact; // Just one contact required...
	float dab,ta,tb,pa,pb,chi; // inter-frame internal coordinates
	int bond;
	int ncont=0; // contact index for current protein
	int ia,ib;

	// Screen all inter-residue contacts
	for(int a = 0; a < ifroi; a++)
		for(int b = a+1; b < ifroi; b++) // Non-redundant screening
		{
			if( (dummy = powf(frames[b].p[0]-frames[a].p[0],2)) < cutoff2 )
				if( (dummy += powf(frames[b].p[1]-frames[a].p[1],2)) < cutoff2 )
					if( (dummy += powf(frames[b].p[2]-frames[a].p[2],2)) < cutoff2 )
					{
						dab = sqrtf(dummy);

						if(dab < dist2small) // To detect poor PDBs (ITASSER benchmark set II has some 1.5 A CA-CA distance...not too bad)
						{
							fprintf(stderr,"contactPDB> Sorry, very small inter-CA distance %f in PDB %s between residues %d and %d, frois %d and %d.\nForcing exit!\n",dab,pdb->getName(),froi[a],froi[b],a,b);
							exit(2);
						}

						frames2ic(&frames[a],&frames[b],&ta,&tb,&pa,&pb,&chi);

						ia = froi[a];
						ib = froi[b];

						if(ia > 0 && ib > 0) // If A and B residues belong to the same selected chain
							mycontact.intra = true;
						else
						{
							mycontact.intra = false;
							if(ia<0)
								ia = -ia; // indices must be >0
							if(ib<0)
								ib = -ib; // indices must be >0
						}

						bond = (int)fabsf(ia - ib);
						if( bond > bonding_thr)
							bond = 0;

						// Store in RAM the computed data
						if(compute_ss)
						{
							mycontact.ssA = ss[ia];
							mycontact.ssB = ss[ib];
						}
						else
						{
							mycontact.ssA = 'N';
							mycontact.ssB = 'N';
						}
						mycontact.seqA = seq[ia];
						mycontact.seqB = seq[ib];
						mycontact.froitA = froit[a];
						mycontact.froitB = froit[b];
						mycontact.sd = bond;
						mycontact.d = dab;
						mycontact.thetaA = ta;
						mycontact.thetaB = tb;
						mycontact.psiA = pa;
						mycontact.psiB = pb;
						mycontact.chi = chi;


						fwrite(&mycontact, sizeof(contact), 1, f_cont); // Write each contact into binary file.

						ncont++; // Update contact index (for current PDB)
					}
		}

	printf("%s> %d contacts found (%.1f/residue at %.0f A cutoff), %.1f%% from %d available.\n",
			prog,ncont,(float)ncont/num_res,cutoff,100*(float)ncont/(num_res*(num_res-1)/2),num_res*(num_res-1)/2);
	printf("%s> Memory used for contacts: %ld bytes (%.1f MB)\n\n", prog, sizeof(contact)*ncont, (float)sizeof(contact)*ncont/powf(2,20));

	// Free memory
	free(froi);
	free(froit);
	free(frames);
	free(seq);
	if(compute_ss)
		free(ss);

	return ncont; // Return number of contacts

}










// SPHERICAL PARTITION FUNCTIONS
// --------------------------------------------------------------------------------------------------------------------------------------
// Equal area meshing of the unit sphere. (Automatic memory allocation)
// Beckers and Beckers 2016. "Complete set of Matlab procedures for achieving uniform ray generation". DOI: 10.13140/RG.2.1.3899.8000
//   INPUT: nr (Number of shells)
//          scell (array with the number of cells for each shell)
//          dchi (Increment of Chi angle)
//   OUPUT: Meshes array of structures with: ncells (# of constant areas), ncellsring (# cells per ring), icell (index of first cell per ring)
//                                           theta (Theta Latitudes [rad]), dpsi (Psi increment per ring [rad]).
mesh **meshesSphere(int nr, int *scell, float dchi)
{
	bool debug=false;
	mesh **meshes;

	if( !(meshes = (mesh **) malloc( sizeof(mesh *) * nr) ) )
	{
		fprintf(stderr,"meshesSphere> Memory allocation Error, forcing exit!\n");
		exit(1);
	}

	for(int ir = nr-1; ir >= 0; ir--)
	{
		meshes[ir] = meshSphere(scell[ir]); // Generate mesh for each shell (it allocates memory)
		meshes[ir]->dchi = dchi; // some day it would be different for each shell...
	}

	if(debug)
	{
		for(int ir = nr-1; ir >= 0; ir--)
		{
			printf("%s> Generating spherical maps for %d-th bin\n",prog,ir+1);
			printf("%s>   Cells [#]      = %4d\n",prog,meshes[ir]->ncells);
			printf("%s>   Rings [#]      = %4d\n",prog,meshes[ir]->nring);
			printf("%s>   Theta [rad]    =",prog);
			print_vector(meshes[ir]->theta,meshes[ir]->nring,4,2);
			printf("\n%s>   Cells/Ring [#] =",prog);
			print_vector(meshes[ir]->ncellsring,meshes[ir]->nring,4);
			printf("\n%s>   Index/Ring [#] =",prog);
			print_vector(meshes[ir]->icell,meshes[ir]->nring,4);
			printf("\n%s>   dPsi  [rad]    =",prog);
			print_vector(meshes[ir]->dpsi,meshes[ir]->nring,4,2);
			printf("%s>   dChi [#]       = %8.6f\n",prog,meshes[ir]->dchi);
			printf("\n%s>\n",prog);
		}
	}
	return meshes;
}

// Equal area meshing of the unit sphere. (Automatic memory allocation)
// Beckers and Beckers 2016. "Complete set of Matlab procedures for achieving uniform ray generation". DOI: 10.13140/RG.2.1.3899.8000
//   INPUT: ncells (Number of constant areas cells)
//   OUPUT: Mesh structure with: ncells (Number of constant areas), ncellsring (Number of cells per ring), icell (index of first cell per ring)
//                               theta (Theta Latitudes [rad]), dpsi (Psi increment per ring [rad]).
mesh *meshSphere(int ncells)
{
	bool debug = false;

	mesh *mymesh;
	mymesh = (mesh *) malloc( sizeof(mesh) );

	if(ncells < 8 && ncells > 2)
	{
		fprintf(stderr,"Msg(partShpere): Warning, sphere partition into less than 8 cells not allowed. Forcing the minimum, i.e. 8 cells!\n");
		ncells = 8;
	}

	if(ncells == 4) // Mon added
	{
		mymesh->ncells = 4; // Output cells number
		mymesh->nring = 1; // Output total number of rings (just two half hemispheres)
		mymesh->icell = (int *) malloc( sizeof(int) * 1);
		mymesh->icell[0] = 0;
		mymesh->ncellsring = (int *) malloc( sizeof(int) * 1);
		mymesh->ncellsring[0] = 4;
		mymesh->theta = (float *) malloc( sizeof(float) * 1);
		mymesh->theta[0] = M_PI;
		mymesh->dpsi = (float *) malloc( sizeof(float) * 1);
		mymesh->dpsi[0] = M_PI/2;
		return(mymesh);
	}

	if(ncells == 2) // Mon added
	{
		mymesh->ncells = 2; // Output cells number
		mymesh->nring = 2; // Output total number of rings (just two half hemispheres)
		mymesh->icell = (int *) malloc( sizeof(int) * 2);
		mymesh->icell[0] = 0;
		mymesh->icell[1] = 1;
		mymesh->ncellsring = (int *) malloc( sizeof(int) * 2);
		mymesh->ncellsring[0] = 1;
		mymesh->ncellsring[1] = 1;
		mymesh->theta = (float *) malloc( sizeof(float) * 2);
		mymesh->theta[0] = M_PI/2;
		mymesh->theta[1] = M_PI;
		mymesh->dpsi = (float *) malloc( sizeof(float) * 2);
		mymesh->dpsi[0] = 2*M_PI;
		mymesh->dpsi[1] = 2*M_PI;
		return(mymesh);
	}

	if(ncells == 1) // Mon added
	{
		mymesh->ncells = 1; // Output cells number
		mymesh->nring = 1; // Output total number of rings (just two half hemispheres)
		mymesh->icell = (int *) malloc( sizeof(int) );
		mymesh->icell[0] = 0;
		mymesh->ncellsring = (int *) malloc( sizeof(int) );
		mymesh->ncellsring[0] = 1;
		mymesh->theta = (float *) malloc( sizeof(float) );
		mymesh->theta[0] = M_PI;
		mymesh->dpsi = (float *) malloc( sizeof(float) );
		mymesh->dpsi[0] = 2*M_PI;
		return(mymesh);
	}

	ncells = round(ncells/2)*2;  // Number of cells must be even
	mymesh->ncells = ncells; // Output cells number
	int idep = ncells/2;
	int nim1 = idep;
	float tim1 = M_PI/2;
	float rim1 = sqrtf(2);
	int nan = 0;
	int nring = floor(sqrtf(idep)); // Estimated number of rings
	if(debug)
		fprintf(stderr,"ncells= %d  idep= %d  sqrt(idep)= %f  nim1= %d  tim1= %f  rim1= %f  nring= %d\n",ncells,idep,sqrtf(idep),nim1,tim1,rim1,nring);

	int *n; // Array with the number of cells in each disk i
	n = (int *) malloc( sizeof(int) * nring );

	float ti,ri;
	int ni;
	for(int i=0; i<nring; i++) // Loop on the rings or disks
	{
		n[i] = nim1; // Number of cells in disk i
		ti = tim1-sqrtf(2*M_PI/idep); // Zenithal angle (20)
		ri = 2*sinf(ti/2); // Equivalent projection (16)
		//			ni = round(nim1*(ri/rim1)^2); % Number of cells (1)
		ni = round(nim1*powf(ri/rim1,2)); // Number of cells (1)
		nim1 = ni;
		rim1 = ri;
		tim1 = ti;
		if(nim1 == 2)
			nim1 = 1; // Forcing presence of polar disks
		if(nim1 == 0)
			nim1 = 1;
		if(nim1 == 1)
			if(nan == 0)
				nan = i+1;
	}
	nan++; // In Matlab "i" runs from 1 to "nring", in C from 0 to "nring-1"

	mymesh->nring = nan*2; // Output total number of rings (including polar caps)

	int *S; // Incremental array with the number of cells per ring
	mymesh->icell = S = (int *) malloc( sizeof(int) * nan*2);

	for(int i = 0; i < nan; i++)
		S[nan-1-i] = n[i];
	for(int i = nan; i < nan*2-1; i++)
		S[i] = 2*n[0] - n[i-nan+1];
	S[nan*2-1] = ncells;

	if(debug)
	{
		printf("S= ");
		print_vector(S,nan*2,3);
		printf("\n");
	}

	int Nc = nan*2-1;
	int Nt = S[Nc]; // Total number of cells
	int *R; // Number of cells per ring (including polar caps)
	mymesh->ncellsring = R = (int *) malloc( sizeof(int) * nan*2);
	for(int i = 0; i < nan*2-2; i++)
		R[i+1] = S[i+1] - S[i];
	R[0] = R[nan*2-1] = 1; // polar caps

	if(debug)
	{
		printf("R= ");
		print_vector(R,nan*2,3);
		printf("\n");
	}

	float *t; // Ring boundaries Latitudes (Theta) SPHERE
	mymesh->theta = t = (float *) malloc( sizeof(float) * nan*2);
	for(int i = 0; i < nan*2; i++)
		t[i] = acos(1-(float)2*S[i]/Nt);

	if(debug)
	{
		printf("t= ");
		print_vector(t,nan*2,6,3);
		printf("\n");
	}

	// This is the only required for meshing in Polar coordinates
	float *p; // Psi increment for each ring
	mymesh->dpsi = p = (float *) malloc( sizeof(float) * nan*2);

	for(int i = 0; i < nan*2; i++) // Screen rings (including polar caps) (Theta)
		p[i] = 2*M_PI/R[i]; // Psi increment for current ring (constant within current ring)

	// Transform "S" into "icell" (index of first cell per ring)
	for(int i = nan*2-1; i > 0; i--) // Screen rings (reverse order)
		S[i] = S[i-1];
	S[0]=0;

	if(debug)
	{
		FILE *f;
		f = fopen("mesh.txt","w");
		fprintf(f,"splot \"-\" u 1:2:3 w l\n"); // GNUPLOT:    splot "./mesh.txt" u 1:2:3 w l
		float longi,mxi,myi,mzi,mxi2,myi2,mzi2,slai,slas;
		for(int i = 0; i < Nc-1; i++) // Screen rings but first/last (1 cap each) (Theta)
		{
			slai = sinf(t[i]); // sin(Theta) initial
			slas = sinf(t[i+1]); // sin(Theta) final
			mzi = cosf(t[i]); // cos(Theta) initial
			mzi2 = cosf(t[i+1]); // cos(Theta) final

			for(int j = 1; j <= R[i+1]; j++) // Screen cells in each ring (Psi)
			{
				longi = j*p[i+1];
				mxi = slai*cosf(longi);
				mxi2 = slas*cosf(longi);
				myi = slai*sinf(longi);
				myi2 = slas*sinf(longi);

				if(debug)
					fprintf(f,"%9f %9f %9f\n%9f %9f %9f\n\n\n",mxi,myi,mzi,mxi2,myi2,mzi2); // GNUPLOT:    splot "./mesh.txt" u 1:2:3 w l
			}
		}
		fclose(f);
	}
	free(n);

	return(mymesh);
}
// Beckers and Beckers (2016). Complete set of Matlab procedures for achieving uniform ray generation.
// DOI: 10.13140/RG.2.1.3899.8000
// Report number: 11, Affiliation: Compiègne University of Technology – Sorbonne University
// http://www.heliodon.net/downloads/Beckers_&_Beckers%202016%20Complete%20set%20of%20Matlab%20procedures%20for%20achieving%20uniform%20ray%20generation.pdf
// https://www.researchgate.net/publication/305700225_Complete_set_of_Matlab_procedures_for_achieving_uniform_ray_generation
// *See MATLAB code at the end of this document
//
//  % Generation of equal solid angle mesh on the sphere
//
//	%  Computation of the incremental array with the number of cells per ring (S)
//	function [S] = Bsams(nsph)
//		if nargin == 0; % Input default value
//		end;
//		end
//		nsph = round(nsph/2)*2;  % Number of cells must be even
//
//		% Initializations
//		nring = floor(sqrt(idep)); % Estimated number of rings
//		nan = 0; % initializations
//
//		for i = 1:nring; % Loop on the rings or disks
//			n(i) = nim1; % Number of cells in disk i
//			ti = tim1-sqrt(2*pi/idep); % Zenithal angle (20)
//			ri = 2*sin(ti/2); % equivalent projection (16)
//			ni = round(nim1*(ri/rim1)^2); % Number of cells (1)
//			end % Forcing presence of polar disks
//			end
//				end;
//			end
//		end
//
//			disp(['SA Sphere sequence of ',num2str(size(S,2)),' layers: ',num2str(S)])
//		end
//	end
//
//  % Generate mesh coordinates
//	function Bsa3Ds(S)
//	    % Parameter for the execution and for visualization
//	    cs = 10; % Text Font
//	    npas=1; % Meridional graining
//	    b=(0:10:360)*pi/180; % Parallels graining
//
//	    % Definition of the rings
//	    %Nc = size(S,2); % Number of cells per ring HEMISPHERE
//	    Nc = size(S,2)-1; % Size of the interior points set SPHERE
//	    %Nt = S(Nc); % Total number of cells
//	    Nt = max(S); % Number of cells in the hemisphere
//	    R = S(2:Nc)-S(1:Nc-1); % Number of cells per ring (first/last ring 1 cap)
//
//	    % From disk equal area to 3D
//	    %t = acos(1-S/Nt) % Ring boundaries Latitudes (Theta) HEMISPHERE
//	    t = acos(1-2*S/Nt); % Ring boundaries Latitudes (Theta) SPHERE
//	    %t2 = t*180/pi % Mon: testing
//	    h = cos(t); % From disk equal area to 3D
//
//	    % Drawing the parallels in axnometric projection
//	        hold on;
//	    end
//
//	    % Drawing the meridian segments
//	            longi = j*2*pi/R(i); % Longitude coord. (Psi)
//	            hold on;
//	        end
//	    end;
//	end





// Compute a Number-of-Observations 3D map [int] for A-residue (automatic memory allocation)
// See eq.3 in ICOSA paper: Elhefnawy, Chen, Han, and Li. JMB 2015.
// INPUT: omap   --> Output 3D RTP map [int] (R,Theta+Psi, it is a 2D map)
//        imap   --> Input 6D map for X-Y type interaction [int]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        br     --> Radial bins boundaries [float]
//        nr     --> Number of Radial bins
//        p_ntot --> If not NULL, returns the total number of contacts
// OUTPUT:
void createMapNA(int ***omap, int ****imap, mesh **mesh, float */*br*/, int nr, int *p_ntot)
{
	int ntot = 0; // Total observations
	int **map;

	map = (int **) malloc( sizeof(int *) * nr); // allocate radial dimension (R)

	int nc;

	for(int r=0; r<nr; r++) // screen shells (radial bins)
	{
		nc = (int) roundf( 2*M_PI / mesh[r]->dchi );

		map[r] = (int *) malloc( sizeof(int) * mesh[r]->ncells); // allocate shell for A residue (ThetaA and PsiA dimensions)
		for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
		{
			int n = 0; // Number of observations for current cell of mapA
			// Screen ThetaB, PsiB and Chi dimensions
			for(int b=0; b<mesh[r]->ncells; b++) // screen dimensions ThetaB and PsiB
				for(int c=0; c<nc; c++) // Screen Chis
					n += imap[r][a][b][c]; // Sum observations in ThetaB, PsiB and Chi dimensions

			ntot += n; // count total observations on-the-fly

			map[r][a] = n; // store number of observations
		}
	}

	if(p_ntot != NULL)
		*p_ntot = ntot;

	*omap = map;
}
void createMapNA(float ***omap, int ****imap, mesh **mesh, float */*br*/, int nr, int *p_ntot)
{
	int ntot = 0; // Total observations
	float **map;

	map = (float **) malloc( sizeof(float *) * nr); // allocate radial dimension (R)

	int nc;

	for(int r=0; r<nr; r++) // screen shells (radial bins)
	{
		nc = (int) roundf( 2*M_PI / mesh[r]->dchi );

		map[r] = (float *) malloc( sizeof(float) * mesh[r]->ncells); // allocate shell for A residue (ThetaA and PsiA dimensions)
		for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
		{
			int n = 0; // Number of observations for current cell of mapA
			// Screen ThetaB, PsiB and Chi dimensions
			for(int b=0; b<mesh[r]->ncells; b++) // screen dimensions ThetaB and PsiB
				for(int c=0; c<nc; c++) // Screen Chis
					n += imap[r][a][b][c]; // Sum observations in ThetaB, PsiB and Chi dimensions

			ntot += n; // count total observations on-the-fly

			if(n==0)
				map[r][a] = (float) 0.1; // store number of observations
			else
				map[r][a] = (float) n; // store number of observations
		}
	}

	if(p_ntot != NULL)
		*p_ntot = ntot;

	*omap = map;
}


// Compute ICOSA 3D map (automatic memory allocation)
// See eq.3 in ICOSA paper: Elhefnawy, Chen, Han, and Li. JMB 2015.
// INPUT: imap   --> Input 6D map for X-Y type interaction [int]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        br     --> Radial bins boundaries [float]
//        nr     --> Number of Radial bins
//        nc     --> Number of Chi bins
// OUTPUT: Output 3D RTP map [float] (R,Theta+Psi, it is a 2D map)
//         p_smap --> Size of map [bytes]
float **createMapICOSA(int ****imap, mesh **mesh, float *br, int nr, int nc, int *p_smap)
{
		int nlast = 0; // Last shell observations
		float **map;
		int smap = 0; // size of map

		map = (float **) malloc( sizeof(float *) * nr); // allocate radial dimension (R)
		smap += sizeof(float *) * nr;

		for(int r=0; r<nr; r++) // screen shells (radial bins)
		{
			map[r] = (float *) malloc( sizeof(float) * mesh[r]->ncells); // allocate shell for A residue (ThetaA and PsiA dimensions)
			smap += sizeof(float) * mesh[r]->ncells;

			for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
			{
				int n = 0; // Number of observations for current cell of mapA

				// Screen ThetaB, PsiB and Chi dimensions
				for(int b=0; b<mesh[r]->ncells; b++) // screen dimensions ThetaB and PsiB
					for(int c=0; c<nc; c++) // Screen Chis
						n += imap[r][a][b][c]; // Sum observations in ThetaB, PsiB and Chi dimensions --> N(X,Y,Voxel)

				if(r == nr-1) // Last shell ("cutoff shell")
					nlast += n; // Required for Sigma

				if(n==0)
					map[r][a] = 0.1; // In GOAP this value is "0.1" (this value does not affect final energies very much...)
				else
					map[r][a] = (float) n; // store number of observations
			}
		}

		// Compute Pobs/Pexp:  See eq.4 in ICOSA paper: Elhefnawy, Chen, Han, and Li. JMB 2015.
		//    Pobs = N(X,Y,Voxel) / N(X,Y,All)
		//    Pexp = V(X,Y,Voxel) / V(X,Y,[r_min,r_cutoff])   (Ideal gas stuff...)
		float factor;
		for(int r=0; r<nr; r++) // screen shells (radial bins)
		{
			factor = powf( ( (br[r+1] + br[r])/2 ) / ( (br[nr] + br[nr-1])/2 ), 1.57 ) * (float) nlast ;
			for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
			{
				// compute -Ln(Pobs/Pexp) ,i.e. the Energy term between X and Y residues
				map[r][a] = -logf( map[r][a] / factor ); // test

			}
		}

		*p_smap = smap;
		return map;
}


// Compute Order_AVE 3D map from a Nobs map [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 3D map for X-Y type interaction [float]
//        tmap   --> Input 3D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        normdist-> Normalize energies by distance shell if true (OrderAVE's "hidden" normalization)
//        izero  --> Constant value for the "xy" zeros (residue type specific)
//        tzero  --> Constant value for the "total" zeros (residue type not-specific)
//        sigma  --> Sippl's sigma value for Low-counts correction (>0 enabled)
//        w -------> Experimental weight factor
void createMapOrderAVE(float **imap, float **tmap, mesh **mesh, int nr, bool normdist, float izero, float tzero, float sigma, float w)
{
	// Compute Pobs/Pref:  See eq.7 and 8 in Order_AVE paper.
	//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7]
	//    Pref = N(All,Voxel) / Nall      [eq.8]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref) = -Ln( N(X,Y,Voxel)/N(All,Voxel) * (Nall/Nallxy) )

	// Compute the Total number of contacts for all (Nall) and XY (Nallxy) interactions (Meshing independent)
	float nall = 0.0;
	float nxyall = 0.0;
	for(int r=0; r<nr; r++) // screen shells (radial bins)
		for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
		{
			nall += tmap[r][a];   // Nall
			nxyall += imap[r][a]; // Nallxy
		}

	int nzerosi = 0;
	int nzerost = 0;
	int ncells = 0;

	if(sigma <= 0) // Low-counts correction disabled
	{
		if(nxyall > 0.01) // to avoid NaN
		{
			for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
				for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
				{
					imap[r][a] = -w * logf( ( (imap[r][a]/nxyall + izero) / (tmap[r][a]/nall + izero) ) );
					ncells++;
				}
		}
		else // This avoids some NaN in dummy cases where Nij is close to zero (in practice this is not used...)
		{
			for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
				for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
				{
					imap[r][a] = -w * logf( ( izero / (tmap[r][a]/nall + izero) ) );
					ncells++;
				}
		}

//
//
	}
	else // Low-counts correction enabled
	{
		// Compute Pobs_corrected/Pref:  See eq.7 and 8 in Order_AVE paper and eq.3 and 5 in Robertson and Varani 2007
		//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7 in Order_AVE paper]   -->  f(dij,ti,tj) [eq.3 in Robertson and Varani 2007]
		//    Pobs_corrected = (Pref + s * Nobs(X,Y,Voxel) * Pobs) / (1 + s * Nobs(X,Y,Voxel))    <--- Low-counts correction (s=sigma)
		//    Pref = N(All,Voxel) / Nall      [eq.8 in Order_AVE paper]   -->  f(dij)       [eq.5 in Robertson and Varani 2007]
		// Energy map:
		//    E(X,Y,Voxel) = -Ln(Pobs_corrected / Pref)
		//
		float pobs,pref,pcor;
		float s = 1/(float)sigma;
		for(int r=0; r<nr; r++) // screen shells (radial bins)
		{
			for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
			{
				if(tmap[r][a] <= 0.01)  // 0.01 value prevents some problem related to comparison with 0.0 in floats
				{
					imap[r][a] = tzero;
					nzerost++; // count "all" zeros
					nzerosi++; // count "xy" zeros
				}
				else if(imap[r][a] <= 0.01)
				{
					imap[r][a] = izero;
					nzerosi++; // count "xy" zeros
				}
				else // only if both "tmap" and "imap" are non-zero
				{
					pobs = imap[r][a] / nxyall;
					pref = tmap[r][a] / nall;
					//    Pobs_corrected = (Pref + s * Nobs(X,Y,Voxel) * Pobs) / (1 + s * Nobs(X,Y,Voxel))
					pcor = (pref + s * imap[r][a] * pobs) / (1 + s * imap[r][a]);
					imap[r][a] = -logf( pcor/pref ); // compute -Ln(Pobs_corrected/Pref) ,i.e. the Energy between X and Y residues
				}

				ncells++;
			}
		}
	}

	// OrderAVE's "hidden" stuff... (Some kind of By Distance normalization: Average energy per distance bin becomes zero upon this normalization)
	if(normdist)
	{
		for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
		{
			float aver = 0.0; // Average energy per distance bin
			float nangs = (float) mesh[r]->ncells; // Number of angles for average computation

			for(int a=0; a<mesh[r]->ncells; a++)
				aver += imap[r][a];

			aver /= nangs;

			for(int a=0; a<mesh[r]->ncells; a++)
				imap[r][a] -= aver; // thus, the new average per distance bin becomes zero!
		}
	}

}

// Compute Order_AVE 6D map from a Nobs map [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 6D map for X-Y type interaction [float]
//        tmap   --> Input 6D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        normdist-> Normalize energies by distance shell if true (OrderAVE's "hidden" normalization)
//        normref -> Enable reference state normalization, i.e. considering p_ref=1 in Ln(p_obs/p_ref)
//        izero  --> Constant value for the "xy" zeros (residue type specific)
//        tzero  --> Constant value for the "total" zeros (residue type non-specific) (MON: dead option?)
//        sigma  --> Sippl's sigma value for Low-counts correction (>0 enabled)
//        w -------> Experimental weight factor
void createMapOrderAVE(float ****imap, float ****tmap, mesh **mesh, int nr, bool normdist, bool normref, float izero, float tzero, float sigma, float w)
{
	int nc;
	float nall = 0.0;
	float nxyall = 0.0;
	long mynall = 0;
	long mynxyall = 0;

	// Compute the Total number of contacts for all (Nall) and XY (Nallxy) interactions (Meshing independent)
	for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
	{
		nc = (int) roundf( 2*M_PI / mesh[r]->dchi );

		for(int a=0; a<mesh[r]->ncells; a++)
			for(int b=0; b<mesh[r]->ncells; b++)
				for(int c=0; c<nc; c++)
				{
					mynall += (long) tmap[r][a][b][c];   // Nall
					mynxyall += (long) imap[r][a][b][c]; // Nallxy
				}
	}
	nall = (float) mynall;   // Nall
	nxyall = (float) mynxyall; // Nallxy

	int nzerosi = 0;
	int nzerost = 0;
	int ncells = 0;

	if(sigma <= 0.0) // Low-counts correction disabled
	{
		// Compute Pobs/Pref:  See eq.7 and 8 in Order_AVE paper.
		//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7]
		//    Pref = N(All,Voxel) / Nall      [eq.8]
		// Energy map:
		//    E(X,Y,Voxel) = -Ln(Pobs/Pref) = -Ln( N(X,Y,Voxel)/N(All,Voxel) * (Nall/Nallxy) )
		if(nxyall > 0.01) // to avoid NaN
		{
			if( normref ) // Use reference state normalization, i.e. considering p_ref=1 in Ln(p_obs/p_ref)
			{
				for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
				{
					nc = (int) roundf( 2*M_PI / mesh[r]->dchi );
					for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
						for(int b=0; b<mesh[r]->ncells; b++)  // screen orientation bins for B residue
							for(int c=0; c<nc; c++) // screen chi bins
							{
								imap[r][a][b][c] = -w * logf( ( (imap[r][a][b][c]/nxyall + izero) / (tmap[r][a][b][c]/nall + izero) ) );
								ncells++;
							}
				}
			}
			else // No reference state
			{
				for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
				{
					nc = (int) roundf( 2*M_PI / mesh[r]->dchi );
					for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
						for(int b=0; b<mesh[r]->ncells; b++)  // screen orientation bins for B residue
							for(int c=0; c<nc; c++) // screen chi bins
							{
								imap[r][a][b][c] = -w * logf( ( (imap[r][a][b][c]/nxyall + izero) ) );
								ncells++;
							}
				}
			}
		}
		else // This avoids some NaN in dummy cases where Nij is close to zero (in practice this is not used...)
		{
			if( normref ) // Use reference state normalization, i.e. considering p_ref=1 in Ln(p_obs/p_ref)
			{
				for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
				{
					nc = (int) roundf( 2*M_PI / mesh[r]->dchi );
					for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
						for(int b=0; b<mesh[r]->ncells; b++)  // screen orientation bins for B residue
							for(int c=0; c<nc; c++) // screen chi bins
							{
								imap[r][a][b][c] = -w * logf( izero / (tmap[r][a][b][c]/nall + izero) );
								ncells++;
							}
				}
			}
			else // No reference state
			{
				for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
				{
					nc = (int) roundf( 2*M_PI / mesh[r]->dchi );
					for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
						for(int b=0; b<mesh[r]->ncells; b++)  // screen orientation bins for B residue
							for(int c=0; c<nc; c++) // screen chi bins
							{
								imap[r][a][b][c] = -w * logf( izero );
								ncells++;
							}
				}
			}
		}
	}
	else // Low-counts correction enabled
	{
		// Compute Pobs_corrected/Pref:  See eq.7 and 8 in Order_AVE paper and eq.3 and 5 in Robertson and Varani 2007
		//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7 in Order_AVE paper]   -->  f(dij,ti,tj) [eq.3 in Robertson and Varani 2007]
		//    Pobs_corrected = (Pref + s * Nobs(X,Y,Voxel) * Pobs) / (1 + s * Nobs(X,Y,Voxel))    <--- Low-counts correction (s=sigma)
		//    Pref = N(All,Voxel) / Nall      [eq.8 in Order_AVE paper]   -->  f(dij)       [eq.5 in Robertson and Varani 2007]
		// Energy map:
		//    E(X,Y,Voxel) = -Ln(Pobs_corrected / Pref)
		//
		float pobs,pref,pcor;
		float s = 1/(float)sigma;

		if(nxyall > 0.01) // to avoid NaN
		{
			for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
			{
				nc = (int) roundf( 2*M_PI / mesh[r]->dchi );
				for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
					for(int b=0; b<mesh[r]->ncells; b++)  // screen orientation bins for B residue
						for(int c=0; c<nc; c++) // screen chi bins
						{
							if(tmap[r][a][b][c] <= 0.01)  // 0.01 value prevents some problem related to comparison with 0.0 in floats
							{
								imap[r][a][b][c] = tzero;
								nzerost++; // count "all" zeros
								nzerosi++; // count "xy" zeros
							}
							else if(imap[r][a][b][c] <= 0.01)
							{
								imap[r][a][b][c] = izero;
								nzerosi++; // count "xy" zeros
							}
							else // only if both "tmap" and "imap" are non-zero
							{
								pobs = imap[r][a][b][c] / nxyall;
								pref = tmap[r][a][b][c] / nall;
								//    Pobs_corrected = (Pref + s * Nobs(X,Y,Voxel) * Pobs) / (1 + s * Nobs(X,Y,Voxel))
								pcor = (pref + s * imap[r][a][b][c] * pobs) / (1 + s * imap[r][a][b][c]);
								imap[r][a][b][c] = - w * logf( pcor/pref ); // compute -Ln(Pobs_corrected/Pref) ,i.e. the Energy between X and Y residues
							}

							// Non-Sippl:

							ncells++;
						}
			}
		}
		else // This avoids some NaN in dummy cases where Nij is close to zero (in practice this is not used...)
		{
			fprintf(stderr,"NaN prevention... EXIT\n");
			exit(0);
		}
	}

	// OrderAVE's "hidden" stuff... (Some kind of By Distance normalization: Average energy per distance bin becomes zero upon this normalization)
	if(normdist)
	{
		for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
		{
			nc = (int) roundf( 2*M_PI / mesh[r]->dchi );

			float aver = 0.0; // Average energy per distance bin
			float nangs = (float) mesh[r]->ncells * mesh[r]->ncells * nc; // Number of angles for average computation

			for(int a=0; a<mesh[r]->ncells; a++)
				for(int b=0; b<mesh[r]->ncells; b++)
					for(int c=0; c<nc; c++)
						aver += imap[r][a][b][c];

			aver /= nangs;

			for(int a=0; a<mesh[r]->ncells; a++)
				for(int b=0; b<mesh[r]->ncells; b++)
					for(int c=0; c<nc; c++)
						imap[r][a][b][c] -= aver; // thus, the new average per distance bin becomes zero!
		}
	}

}

// Compute Order_AVE 4D map from a Nobs map [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 6D map for X-Y type interaction [float]
//        tmap   --> Input 6D map for All-type interaction [float]
//        nr     --> Number of radial bins
//        nab    --> Number of alpha or beta bins
//        nc     --> Number of gamma bins
//        izero  --> Constant value for the "xy" zeros (residue type specific)
//        tzero  --> Constant value for the "total" zeros (residue type non-specific)
//        sigma  --> Sippl's sigma value for Low-counts correction (>0 enabled)
//        w -------> Experimental weight factor
void createMapOrderAVE_old(float ****imap, float ****tmap, int nr, int nab, int nc, float izero, float tzero, float sigma, float w)
{
	// Compute Pobs/Pref:  See eq.7 and 8 in Order_AVE paper.
	//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7]
	//    Pref = N(All,Voxel) / Nall      [eq.8]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref) = -Ln( N(X,Y,Voxel)/N(All,Voxel) * (Nall/Nallxy) )

	float nall = 0.0;
	float nxyall = 0.0;

	// Compute the Total number of contacts for all (Nall) and XY (Nallxy) interactions (Meshing independent)
	for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
		for(int a=0; a<nab; a++)
			for(int b=0; b<nab; b++)
				for(int c=0; c<nc; c++)
				{
					nall += tmap[r][a][b][c];   // Nall
					nxyall += imap[r][a][b][c]; // Nallxy
				}

	int nzerosi = 0;
	int nzerost = 0;
	int ncells = 0;

	if(sigma <= 0.0) // Low-counts correction disabled
	{
		float factor = nall/nxyall;

		for(int r=0; r<nr; r++) // screen radial bins
			for(int a=0; a<nab; a++)  // screen alpha bins
				for(int b=0; b<nab; b++)  // screen beta bins
					for(int c=0; c<nc; c++) // screen gamma bins
					{
						if(tmap[r][a][b][c] <= 0.01)  // 0.01 value prevents some problem related to comparison with 0.0 in floats
						{
							imap[r][a][b][c] = tzero;
							nzerost++; // count "all" zeros
							nzerosi++; // count "xy" zeros
						}
						else if(imap[r][a][b][c] <= 0.01)
						{
							imap[r][a][b][c] = izero;
							nzerosi++; // count "xy" zeros
						}
						else // only if both "tmap" and "imap" are non-zero
							imap[r][a][b][c] = - w * logf( (imap[r][a][b][c] / tmap[r][a][b][c]) * factor ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between X and Y residues

						ncells++;
					}
	}
	else // Low-counts correction enabled
	{
		// Compute Pobs_corrected/Pref:  See eq.7 and 8 in Order_AVE paper and eq.3 and 5 in Robertson and Varani 2007
		//    Pobs = N(X,Y,Voxel) / Nallxy    [eq.7 in Order_AVE paper]   -->  f(dij,ti,tj) [eq.3 in Robertson and Varani 2007]
		//    Pobs_corrected = (Pref + s * Nobs(X,Y,Voxel) * Pobs) / (1 + s * Nobs(X,Y,Voxel))    <--- Low-counts correction (s=sigma)
		//    Pref = N(All,Voxel) / Nall      [eq.8 in Order_AVE paper]   -->  f(dij)       [eq.5 in Robertson and Varani 2007]
		// Energy map:
		//    E(X,Y,Voxel) = -Ln(Pobs_corrected / Pref)
		//
		float pobs,pref,pcor;
		float s = 1/(float)sigma;
		for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
		{
			for(int a=0; a<nab; a++)  // screen alpha bins
				for(int b=0; b<nab; b++)  // screen beta bins
					for(int c=0; c<nc; c++) // screen gamma bins
					{
						if(tmap[r][a][b][c] <= 0.01)  // 0.01 value prevents some problem related to comparison with 0.0 in floats
						{
							imap[r][a][b][c] = tzero;
							nzerost++; // count "all" zeros
							nzerosi++; // count "xy" zeros
						}
						else if(imap[r][a][b][c] <= 0.01)
						{
							imap[r][a][b][c] = izero;
							nzerosi++; // count "xy" zeros
						}
						else // only if both "tmap" and "imap" are non-zero
						{
							pobs = imap[r][a][b][c] / nxyall;
							pref = tmap[r][a][b][c] / nall;
							//    Pobs_corrected = (Pref + s * Nobs(X,Y,Voxel) * Pobs) / (1 + s * Nobs(X,Y,Voxel))
							pcor = (pref + s * imap[r][a][b][c] * pobs) / (1 + s * imap[r][a][b][c]);
							imap[r][a][b][c] = - w * logf( pcor/pref ); // compute -Ln(Pobs_corrected/Pref) ,i.e. the Energy between X and Y residues
						}

						ncells++;
					}
		}
	}

	fprintf(stdout,"nzerosi= %8d %5.2f%%   nzerost= %8d %5.2f%%   ncells= %8d ",nzerosi,(float)100*nzerosi/ncells,nzerost,(float)100*nzerost/ncells,ncells);
}

// Compute Order_AVE 4D map from a Nobs map [float] (all maps must be already allocated)
// See eq.7 and eq.8 in Order_AVE paper: Liu et al. Proteins 2014.
// INPUT: imap   --> Input/Output 6D map for X-Y type interaction [float]
//        tmap   --> Input 6D map for All-type interaction [float]
//        nr     --> Number of radial bins
//        nab    --> Number of alpha or beta bins
//        nc     --> Number of gamma bins
//        normdist-> Normalize energies by distance shell if true (OrderAVE's "hidden" normalization)
//        izero  --> Constant value for the "xy" zeros (residue type specific)
//        tzero  --> Constant value for the "total" zeros (residue type non-specific)
//        sigma  --> Sippl's sigma value for Low-counts correction (>0 enabled)
//        w -------> Experimental weight factor
void createMapOrderAVE(float ****imap, float ****tmap, int nr, int nab, int nc, bool normdist, float izero, float /*tzero*/, float sigma, float w)
{
	// THIS IS BAD:
	// Compute Pobs/Pref:  See eq.7 and 8 in Order_AVE paper.
	//    Pobs = N(i,j,Voxel) / Nallxy    [eq.7]
	//    Pref = N(All,Voxel) / Nall      [eq.8]
	// Energy map:
	//    E(i,j,Voxel) = -Ln(Pobs/Pref) = -Ln( N(i,j,Voxel)/N(All,Voxel) * (Nall/Nallij) )
	//
	// THIS IS GOOD:
	//
	// Energy model:
	//    E(i,j,r,angles) = - Ln[ Pobs(r)ij / Pref(r) ] - Ln[ Pobs(angles|r)ij / Pref(angles|r) ]
	//
	// Compute Pobs/Pref:  Using eq.4 in Order_AVE paper (to reduce impact of angular zero-counts)
	//
	//    Pobs(r)ij = N(r)ij / Nij
	//    Pref(r)   = N(r) / N
	//    Pobs(angles|r)ij = N(angles|r)ij / N(r)ij
	//    Pref(angles|r)   = N(angles|r) / N(r)
	//
	//   *Where (for any given frame type):
	//     Nij           --> Number of contacts between frames i and j (from imap)
	//     N             --> Total number of contacts (regardless residue id) (from tmap)
	//     N(r)ij        --> Number of contacts between frames i and j in distance bin "r" (from imap)
	//     N(r)          --> Total number of contacts (regardless residue id) in distance bin "r" (from tmap)
	//     N(angles|r)ij --> Number of contacts between frames i and j in distance bin "r" and angles bins "a,b,g" (from imap)
	//     N(angles|r)   --> Total number of contacts (regardless residue id) in distance bin "r" and angles bins "a,b,g" (from tmap)
	//
	float N = 0.0;    // Total number of contacts (regardless residue id) (from tmap)
	float Nij = 0.0;  // Number of contacts between frames i and j (from imap)
	float *Nr;        // Total number of contacts (regardless residue id) in distance bin "r" (from tmap)
	float *Nrij;      // Number of contacts between frames i and j in distance bin "r" (from imap)
	long myNr = 0; // "Nr" auxiliary variable
	long myNrij = 0; // "Nrij" auxiliary variable
	Nr = (float *) malloc(sizeof(float) * nr);
	Nrij = (float *) malloc(sizeof(float) * nr);

	// Compute the Total number of contacts for all (Nall) and XY (Nallxy) interactions (Meshing independent)
	for(int r=0; r<nr; r++) // screen radial and angular bins
	{
		myNr = 0; // initialize myNr
		myNrij = 0; // initialize myNrij
		for(int a=0; a<nab; a++)
			for(int b=0; b<nab; b++)
				for(int c=0; c<nc; c++)
				{
					myNr += (long) tmap[r][a][b][c];
					myNrij += (long) imap[r][a][b][c];

				}
		N += (float) myNr;   // Nall
		Nr[r] = (float) myNr; // store current Nr
		Nij += (float) myNrij; // Nallxy
		Nrij[r] = (float) myNrij; // store current Nrij
	}


	int ncells = 0;

	if(sigma <= 0.0) // Low-counts correction disabled
	{
		if(Nij > 0.01) // to avoid "nan"
		{
			for(int r=0; r<nr; r++) // screen radial bins
				for(int a=0; a<nab; a++)  // screen alpha bins
					for(int b=0; b<nab; b++)  // screen beta bins
						for(int c=0; c<nc; c++) // screen gamma bins
						{
							// Energy model:
							//    E(i,j,r,angles) = - Ln[ Pobs(r)ij / Pref(r) ] - Ln[ Pobs(angles|r)ij / Pref(angles|r) ]
							//
							//    Pobs(r)ij = N(r)ij / Nij
							//    Pref(r)   = N(r) / N
							//    Pobs(angles|r)ij = N(angles|r)ij / N(r)ij
							//    Pref(angles|r)   = N(angles|r) / N(r)
							//
							//   *Where (for any given frame type):
							//     Nij           --> Number of contacts between frames i and j (from imap)
							//     N             --> Total number of contacts (regardless residue id) (from tmap)
							//     N(r)ij        --> Number of contacts between frames i and j in distance bin "r" (from imap)
							//     N(r)          --> Total number of contacts (regardless residue id) in distance bin "r" (from tmap)
							//     N(angles|r)ij --> Number of contacts between frames i and j in distance bin "r" and angles bins "a,b,g" (from imap)
							//     N(angles|r)   --> Total number of contacts (regardless residue id) in distance bin "r" and angles bins "a,b,g" (from tmap)
							//

							// OrderAVE's stuff from their python code:
							// In /home/mon/prgs/ORDER_AVE/generate_energy_angbin448.py they use izero = 1e-6 !!!
							//    Pobs(r)ij = N(r)ij / Nij
							//    Pref(r)   = N(r) / N
							//    Pobs(angles|r)ij = N(angles|r)ij / N(r)ij
							//    Pref(angles|r)   = N(angles|r) / N(r)
							imap[r][a][b][c] = -w * logf( ( (imap[r][a][b][c]/Nij + izero) / (tmap[r][a][b][c]/N + izero) ) );
							ncells++;
						}
		}
		else // This avoids some NaN in dummy cases where Nij is close to zero (in practice this is not used...)
		{
			for(int r=0; r<nr; r++) // screen radial bins
				for(int a=0; a<nab; a++)  // screen alpha bins
					for(int b=0; b<nab; b++)  // screen beta bins
						for(int c=0; c<nc; c++) // screen gamma bins
							imap[r][a][b][c] = -w * logf( ( izero / (tmap[r][a][b][c]/N + izero) ) );
		}
//
//							// Energy model:
//							//    E(i,j,r,angles) = - Ln[ Pobs(r)ij / Pref(r) ] - Ln[ Pobs(angles|r)ij / Pref(angles|r) ]
//							//
//							//    Pobs(r)ij = N(r)ij / Nij
//							//    Pref(r)   = N(r) / N
//							//    Pobs(angles|r)ij = N(angles|r)ij / N(r)ij
//							//    Pref(angles|r)   = N(angles|r) / N(r)
//							//
//							//   *Where (for any given frame type):
//							//     Nij           --> Number of contacts between frames i and j (from imap)
//							//     N             --> Total number of contacts (regardless residue id) (from tmap)
//							//     N(r)ij        --> Number of contacts between frames i and j in distance bin "r" (from imap)
//							//     N(r)          --> Total number of contacts (regardless residue id) in distance bin "r" (from tmap)
//							//     N(angles|r)ij --> Number of contacts between frames i and j in distance bin "r" and angles bins "a,b,g" (from imap)
//							//     N(angles|r)   --> Total number of contacts (regardless residue id) in distance bin "r" and angles bins "a,b,g" (from tmap)
//							//
//
//							// MON: the good
//
//							//
//
//
//								//    Pobs(r)ij = N(r)ij / Nij
//								//    Pref(r)   = N(r) / N
//								//    Pobs(angles|r)ij = N(angles|r)ij / N(r)ij
//								//    Pref(angles|r)   = N(angles|r) / N(r)
//
	}
	else // Low-counts correction enabled
	{
		fprintf(stderr, "ERROR: createMapOrderAVE 4D, sorry not implemented Sippl option yet...\n");
		exit(2);
	}

	// OrderAVE's "hidden" stuff... (Some kind of By Distance normalization: Average energy per distance bin becomes zero upon this normalization)
	if(normdist)
	{
		float nangs = (float) nab*nab*nc; // Number of angles for average computation
		for(int r=0; r<nr; r++) // screen radial bins
		{
			float aver = 0.0; // Average energy per distance bin

			// Compute the average
			for(int a=0; a<nab; a++)  // screen alpha bins
				for(int b=0; b<nab; b++)  // screen beta bins
					for(int c=0; c<nc; c++) // screen gamma bins
						aver += imap[r][a][b][c];
			aver /= nangs;

			// Normalize energies by distance average energy...
			for(int a=0; a<nab; a++)  // screen alpha bins
				for(int b=0; b<nab; b++)  // screen beta bins
					for(int c=0; c<nc; c++) // screen gamma bins
						imap[r][a][b][c] -= aver; // thus, the new average per distance bin becomes zero!
		}
	}

	free(Nr);
	free(Nrij);

}




// Compute KBP 3D map from a Nobs map [float] (automatic memory allocation)
// See eq.5 in paper: Deng et al. Proteins 2012.
// INPUT: imap   --> Input/Output 3D map for X-Y type interaction [float]
//        tmap   --> Input/Output 3D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        xij    --> Product between the mole fractions of resides "i" and "j" based on the whole dataset
//        izero  --> Potential value for specific X-Y type interactions (default 0.0)
//        tzero  --> Potential value for non-speciffic interactions (default 0.0)
void createMapKBP(float **imap, float **tmap, mesh **mesh, int nr, float xij, float izero, float tzero)
{
	// Compute Pobs/Pref:  See eq.2 and 5 in the paper.
	//    Pobs = N(X,Y,Voxel)                [from eq.2]
	//    Pref = xi * xj * N(All,Voxel)      [eq.5]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref) = -Ln( N(X,Y,Voxel) / [xij*N(All,Voxel)] )

	int nzerosi = 0;
	int nzerost = 0;
	int ncells = 0;

	for(int r=0; r<nr; r++) // screen shells (radial bins)
	{
		for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
		{
			if(tmap[r][a] <= 0.01)  // 0.01 value prevents some problem related to comparison with 0.0 in floats
			{
				tmap[r][a] = tzero;
				nzerost++; // count "all" zeros
				nzerosi++; // count "xy" zeros
			}
			else if(imap[r][a] <= 0.01)
			{
				imap[r][a] = izero;
				nzerosi++; // count "xy" zeros
			}
			else // only if both "tmap" and "imap" are non-zero
				imap[r][a] = -logf( imap[r][a] / (xij * tmap[r][a]) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between X and Y residues

			ncells++;
		}
	}

	fprintf(stdout,"nzerosi= %8d %5.2f%%   nzerost= %8d %5.2f%%   ncells= %8d\n",nzerosi,(float)100*nzerosi/ncells,nzerost,(float)100*nzerost/ncells,ncells);
}


// Compute KBP 3D map from a Nobs map [float] (automatic memory allocation)
// See eq.5 in paper: Deng et al. Proteins 2012.
// INPUT: imap   --> Input/Output 3D map for X-Y type interaction [float]
//        tmap   --> Input/Output 3D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        xij    --> Product between the mole fractions of resides "i" and "j" based on the whole dataset
//        izero  --> Potential value for specific X-Y type interactions (default 0.0)
//        tzero  --> Potential value for non-speciffic interactions (default 0.0)
void createMapKBP(float ****imap, float ****tmap, mesh **mesh, int nr, float xij, float izero, float tzero)
{
	// Compute Pobs/Pref:  See eq.2 and 5 in the paper.
	//    Pobs = N(X,Y,Voxel)                [from eq.2]
	//    Pref = xi * xj * N(All,Voxel)      [eq.5]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref) = -Ln( N(X,Y,Voxel) / [xij*N(All,Voxel)] )

	int nc;
	int nzerosi = 0;
	int nzerost = 0;
	int ncells = 0;

	for(int r=0; r<nr; r++) // screen meshes (shells, radial bins)
	{
		nc = (int) roundf( 2*M_PI / mesh[r]->dchi );
		for(int a=0; a<mesh[r]->ncells; a++)  // screen orientation bins for A residue
			for(int b=0; b<mesh[r]->ncells; b++)  // screen orientation bins for B residue
				for(int c=0; c<nc; c++) // screen chi bins
				{
					if(tmap[r][a][b][c] <= 0.01)  // 0.01 value prevents some problem related to comparison with 0.0 in floats
					{
						tmap[r][a][b][c] = tzero;
						nzerost++; // count "all" zeros
						nzerosi++; // count "xy" zeros
					}
					else if(imap[r][a][b][c] <= 0.01)
					{
						imap[r][a][b][c] = izero;
						nzerosi++; // count "xy" zeros
					}
					else // only if both "tmap" and "imap" are non-zero
						imap[r][a][b][c] = -logf( imap[r][a][b][c] / (xij * tmap[r][a][b][c]) ); // compute -Ln(Pobs/Pref) ,i.e. the Energy between X and Y residues

					ncells++;
				}
	}

	fprintf(stdout,"nzerosi= %8d %5.2f%%   nzerost= %8d %5.2f%%   ncells= %8d\n",nzerosi,(float)100*nzerosi/ncells,nzerost,(float)100*nzerost/ncells,ncells);
}


// Compute DFIRE 3D map from a Nobs map [float] (automatic memory allocation)
// See eq.7 in paper: Deng et al. Proteins 2012.
// INPUT: imap   --> Input/Output 3D map for X-Y type interaction [float]
//        tmap   --> Input/Output 3D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        br     --> Boundary radius array
void createMapDFIRE(float **imap, float **tmap, mesh **mesh, int nr, float *br, float izero, float tzero)
{
	// Compute Pobs/Pref:  See eq.2 and 7 in the paper.
	//    Pobs = N(X,Y,Voxel)               [from eq.2]
	//    Pref = (r/rcut)^1.57 * N(X,Y,Rcut)     [eq.7]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref) = -Ln( N(X,Y,Voxel) /  [(r/rcut)^1.57 * N(X,Y,Rcut)] )


	float nall = 0.0;
	for(int r=0; r<nr; r++) // screen shells (radial bins)
		for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
			nall += tmap[r][a];   // Nall

	int nzerosi = 0;
	int nzerost = 0;
	int ncells = 0;

	float factor;
	for(int r=0; r<nr; r++) // screen shells (radial bins)
	{
		factor = 1 / (powf( ((br[r+1]+br[r])/2) / ((br[nr]+br[nr-1])/2), 1.57)*nall)  ;
		for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
		{
			if(tmap[r][a] <= 0.01)  // 0.01 value prevents some problem related to comparison with 0.0 in floats
			{
				tmap[r][a] = tzero;
				nzerost++; // count "all" zeros
				nzerosi++; // count "xy" zeros
			}
			else if(imap[r][a] <= 0.01)
			{
				imap[r][a] = izero;
				nzerosi++; // count "xy" zeros
			}
			else // only if both "tmap" and "imap" are non-zero
				// compute -Ln(Pobs/Pref) ,i.e. the Energy term between X and Y residues
				imap[r][a] = -logf( imap[r][a] / (factor * imap[nr-1][a]) );

			ncells++;
		}
	}

	fprintf(stdout,"nzerosi= %8d %5.2f%%   nzerost= %8d %5.2f%%   ncells= %8d\n",nzerosi,(float)100*nzerosi/ncells,nzerost,(float)100*nzerost/ncells,ncells);

}

// Compute ICOSA-like 3D map from a Nobs map [float] (automatic memory allocation)
// See eq.7 in paper: Deng et al. Proteins 2012.
// INPUT: imap   --> Input/Output 3D map for X-Y type interaction [float]
//        tmap   --> Input/Output 3D map for All-type interaction [float]
//        mesh   --> Input Meshes structure (array of radial meshes)
//        nr     --> Number of Radial bins
//        br     --> Boundary radius array
void createMapMyICOSA(float **imap, float **/*tmap*/, mesh **mesh, int nr, float *br)
{
	// Compute Pobs/Pref:  See eq.2 and 7 in the paper.
	//    Pobs = N(X,Y,Voxel)               [from eq.2]
	//    Pref = (r/rcut)^1.57 * N(X,Y,Rcut)     [eq.7]
	// Energy map:
	//    E(X,Y,Voxel) = -Ln(Pobs/Pref) = -Ln( N(X,Y,Voxel) /  [(r/rcut)^1.57 * N(X,Y,Rcut)] )



	float vcell; // Cell volume
	float vlast; // Last shell volume between r_cutoff-d and r_cutoff
	vlast = (sphereVol(br[nr]) - sphereVol(br[nr-1])) / mesh[nr-1]->ncells;

	float nlast = 0.0;
	for(int a=0; a<mesh[nr-1]->ncells; a++) // screen orientation bins for A residue
		nlast += imap[nr-1][a];   // Nlast

	float dlast = nlast/vlast;
	for(int r=0; r<nr; r++) // screen shells (radial bins)
	{
		vcell = ( sphereVol(br[r+1])-sphereVol(br[r]) ) / mesh[r]->ncells; // (all cells are equal area, thus equal volume too...)
		for(int a=0; a<mesh[r]->ncells; a++) // screen orientation bins for A residue
		{
			// compute -Ln(Pobs/Pref) ,i.e. the Energy term between X and Y residues
			imap[r][a] = logf( (imap[r][a] / vcell) / dlast );
		}
	}
}







//// KORP 3D energy function
//float korp3D(contact *contacts, int icont, float ******maps, mesh **meshes, char **mapping, float *br, char *iaa, int nb, bool reverse, int nb2, bool symNB)
//
//		if( (contacts[c].sd > nb || contacts[c].sd == 0) &&
// 			((contacts[c].sd < nb2 && contacts[c].sd != 0) || nb2 < 0 ) &&
//			contacts[c].d > br[0]  ) // ICOSA-like
//
//
//
//
//
//
//
//
//
//
//
//
//			//							c,myicosa[i][j][ir][meshes[ir]->icell[ita]+ipa],energy,contacts[c].d,ir,contacts[c].thetaA, ita, contacts[c].psiA, ipa, contacts[c].thetaB, itb, contacts[c].psiB,ipb,ic,
//			//
//

// KORP 3D energy function
float korp3D(contact *contacts, int icont, float *******maps, mesh **meshes, char **mapping, char *smapping, float *fmapping, float *br, char *iaa, int nsmaps, bool use_ji)
{
	int ir,ita,ipa,itb,ipb,ic;
	float energy = 0.0;
	float f;

	int i,j,x,y,s;
	for(long c=0; c<icont; c++) // screen all contacts
	{
//		if( (contacts[c].sd > nb || contacts[c].sd == 0) &&
// 			((contacts[c].sd < nb2 && contacts[c].sd != 0) || nb2 < 0 ) &&
//			contacts[c].d > br[0]  ) // ICOSA-like
		s = smapping[(int)(contacts[c].sd)]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{
			f = fmapping[s]; // Custom weighting factors for Bonding and Non-bonding contacts




			x = contacts[c].froitA;
			y = contacts[c].froitB;


			i = mapping[ (int)(iaa[(int)(contacts[c].seqA)]) ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ (int)(iaa[(int)(contacts[c].seqB)]) ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			contact2bins(&contacts[c],meshes,br,&ir,&ita,&itb,&ipa,&ipb,&ic); // Return the 6D bin indices from one contact


			energy += f * maps[s][x][y][i][j][ir][meshes[ir]->icell[ita]+ipa]; // Take into account i-th (A) residue

			if(use_ji)
				energy += f * maps[s+nsmaps][x][y][i][j][ir][meshes[ir]->icell[itb]+ipb]; // Take into account j-th (B) residue


			//							c,myicosa[i][j][ir][meshes[ir]->icell[ita]+ipa],energy,contacts[c].d,ir,contacts[c].thetaA, ita, contacts[c].psiA, ipa, contacts[c].thetaB, itb, contacts[c].psiB,ipb,ic,
			//
		}
	}

	return energy;
}


//// KORP 6D energy function
//float korp6D(contact *contacts, int icont, float ********maps, mesh **meshes, char **mapping, float *br, char *iaa, int nb, int nb2)
//
//		if( (contacts[c].sd > nb || contacts[c].sd == 0) &&
//			((contacts[c].sd < nb2 && contacts[c].sd != 0) || nb2 < 0 ) &&
//			 contacts[c].d > br[0]  ) // ICOSA-like
//
//
//
//
//
////
//
//


// KORP 4D energy function
float korp4D(contact *contacts, int icont, float *********maps, int nab, int ng, char **mapping, char *smapping, float *fmapping, float *br, char *iaa)
{
	float energy = 0.0;
	int ir,ita,itb,ic,x,y,i,j,s;
	float f;

	for(long c=0; c<icont; c++) // screen all contacts
	{
		s = smapping[(int)(contacts[c].sd)]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{
			f = fmapping[s]; // Custom weighting factors for Bonding and Non-bonding contacts

			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ (int)(iaa[(int)(contacts[c].seqA)]) ] [1+4*x]; // i-th interaction frame map
			j = mapping[ (int)(iaa[(int)(contacts[c].seqB)]) ] [1+4*y]; // j-th interaction frame map

			contact2bins_OA(&contacts[c],br,nab,ng,&ir,&ita,&itb,&ic); // Return the 4D bin indices from one contact

			energy += f * maps[s][x][y][i][j][ir][ita][itb][ic];
		}
	}
	return energy;
}



// KORP 6D energy function
double korp6D(contact *contacts, int icont, float *********maps, mesh **meshes, char **mapping, char *smapping, float *fmapping, float *br, char *iaa)
{
	double energy = 0.0;
	int ir,ita,ipa,itb,ipb,ic,x,y,i,j,s;

	for(long c=0; c<icont; c++) // screen all contacts
	{
		s = smapping[(int)(contacts[c].sd)]; // 0= Non-bonding, >0= Bonding: 1= i+x, 2= i+x+1, 3= i+x+2, etc...
		if( s >= 0 && contacts[c].d > br[0]  ) // ICOSA-like
		{

			x = contacts[c].froitA;
			y = contacts[c].froitB;

			i = mapping[ (int)(iaa[(int)(contacts[c].seqA)]) ] [1+4*contacts[c].froitA]; // i-th interaction frame map
			j = mapping[ (int)(iaa[(int)(contacts[c].seqB)]) ] [1+4*contacts[c].froitB]; // j-th interaction frame map

			contact2bins(&contacts[c],meshes,br,&ir,&ita,&itb,&ipa,&ipb,&ic); // Return the 6D bin indices from one contact


			energy += fmapping[s] * maps[s][x][y][i][j][ir][meshes[ir]->icell[ita]+ipa][meshes[ir]->icell[itb]+ipb][ic];
		}
	}
	return energy;
}




// Check Secondary Structure conditions for some given contact
//  mycontact    --> contact
//  selected_sss --> array of matching secondary structures (in one-letter code, e.g. TBC) (It must be '\0' terminated)
bool check_sss(contact *mycontact, char *selected_sss)
{


//

	for(int i=0; i<(int)strlen(selected_sss); i++)
		if(mycontact->ssA == selected_sss[i] || mycontact->ssB == selected_sss[i])
			return true;

	return false;
}
