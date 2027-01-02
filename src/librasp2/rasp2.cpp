/*
 * rasp2.cpp
 *
 *  Created on: Jun 29, 2018
 *      Author: mon
 */

#include <rasp2.h>

// Interface between SBG's "Macromolecule" (ours) and RASP's "CLD object" (Zhichao Miao)
// Converts the "protein" Macromolecule into a new CLD object, inserting dummy residues in the loop region:
// ("loop_seq") between "start" and "end" residues (PDB indexed)
//  protein  --> Macromolecule
//  mut      --> Sequence string (lowercase-->no-repacking, upercase-->yes-repacking)
//  loop_seq --> (OUTPUT) Uppercase loop sequence (including anchors, they will not be used)
//  start    --> Nt-anchor index according to PDB numeration
//  end      --> Ct-anchor index according to PDB numeration
//  chain    --> Chain-ID of the selected loop
CLD *macromol2rasp(Macromolecule *protein, string &mut, char *loop_seq, int start, int end, char chain)
{
	CLD *mycld = new CLD; // create new CLD instance
	string buf,buf2;
	PDBresidue rtmp;
	FV1 xyz;

	pdbIter *iter,*iter2,*iter3;
	Atom *atom;
	Fragment *res;
	Chain *ch;
	char *chainid;
	Tcoor pos;
	int resid;
	int looplen = end - start - 1;

	fprintf(stderr,"Interface between Macromolecule and RASP's CLD class (new age).\n");

	iter3 = new pdbIter( protein );
	for( iter3->pos_chain = 0; !iter3->gend_chain(); iter3->next_chain() ) // iters chains
	{
		ch = iter3->get_chain();
		chainid = ch->getName();
		iter2 = new pdbIter( ch );

		for( iter2->pos_fragment = 0; !iter2->gend_fragment(); iter2->next_fragment() ) // iters fragments (residues)
		{
			res = iter2->get_fragment();
			iter = new pdbIter( res );
			resid = res->getIdNumber(); // Residue number (PDB numeration)

//			if( !(resid > start && resid < end) ) // If outside moving loop (anchors included)
			if( !(resid > start && resid < end && *chainid == chain) ) // If outside moving loop (anchors included)
			{
				// fprintf(stderr,"pos_fragment= %d  resid= %d  start= %d  end= %d\n",iter2->pos_fragment,resid,start,end);

				// Add current residue

				// rtmp.Rn=buf.substr(17,3); // Mon: Store the residue name
				rtmp.Rn.assign( res->getName(), 3 ); // Rn --> Residue name
				mut.push_back( three21(rtmp.Rn) );

				// rtmp.Ci=buf[21]; // Mon: Store chain ID
				rtmp.Ci = *chainid; // Ci --> Chain ID

				// rtmp.Rsn=atoi(buf.substr(22,4).c_str()); // Mon: Store the residue number (PDB numeration)
				rtmp.Rsn = resid; // Rsn --> Residue number (PDB numeration)

				rtmp.Ins = ' '; // PDB-format: col 27 AChar iCode Code for insertion of residues. WHY THIS MAY BE REQUIRED...???

				xyz.clear();
				rtmp.An.clear();
				rtmp.At.clear();
				rtmp.xyz.clear();

				// Load atoms stuff...
				for( iter->pos_atom = 0; !iter->gend_atom(); iter->next_atom() ) // iters atoms of current fragment
				{
					atom = iter->get_atom();

					buf.clear();
					buf = atom->getName();

					// rtmp.An.push_back(buf.substr(12,4)); // Mon: Store atom name
					//rtmp.An.push_back( atom->getName() ); // An --> Atom names vector
					rtmp.An.push_back( buf ); // An --> Atom names vector

					// rtmp.At.push_back(buf[13]); // Mon: Store atom type (C,N,O,etc...)
					rtmp.At.push_back( buf[1] ); // Mon: Store atom type (C,N,O,etc...)

					atom->getPosition(pos);
					xyz.clear();
					xyz.push_back( pos[0] );
					xyz.push_back( pos[1] );
					xyz.push_back( pos[2] );
					rtmp.xyz.push_back(xyz); // xyz --> 3D atomic coordinates vector
				}

				mycld->Pdb.push_back(rtmp); // Store current residue into the CLD object (now public)
			}

			if(resid == start && *chainid == chain) // if it is the Nt anchor residue
			{
				// Insert dummy residues into loop region
//				for(int i=1; i < strlen(loop_seq)-1; i++) // screen non-anchor residues of the loop
				for(int i=0; i < looplen; i++) // screen non-anchor residues of the loop
				{
					buf.clear();
					one23( loop_seq[i], buf );

					// fprintf(stderr,"1letter= %c  resname= %s\n", loop_seq[i], buf);
					rtmp.Rn.assign( buf ); // Rn --> Residue name
					mut.push_back( loop_seq[i] );

					rtmp.Ci = *chainid; // Ci --> Chain ID

					rtmp.Rsn = ++resid; // Rsn --> Residue number (PDB numeration)

					rtmp.An.clear();
					rtmp.At.clear();

					// N atom
					rtmp.An.push_back( " N  " ); // An --> Atom names vector
					rtmp.At.push_back( 'N' ); // At --> Atom types vector

					// CA atom
					rtmp.An.push_back( " CA " ); // An --> Atom names vector
					rtmp.At.push_back( 'C' ); // At --> Atom types vector

					// C atom
					rtmp.An.push_back( " C  " ); // An --> Atom names vector
					rtmp.At.push_back( 'C' ); // At --> Atom types vector

					// Some dummy coordinates
					xyz.clear();
					xyz.push_back( 0.0 );
					xyz.push_back( 0.0 );
					xyz.push_back( 0.0 );

					rtmp.xyz.clear();
					rtmp.xyz.push_back(xyz); // xyz --> 3D atomic coordinates vector
					rtmp.xyz.push_back(xyz); // xyz --> 3D atomic coordinates vector
					rtmp.xyz.push_back(xyz); // xyz --> 3D atomic coordinates vector

					mycld->Pdb.push_back(rtmp); // Store current residue into the CLD object (now public)
				}
			}
			delete(iter);
		}
		delete(iter2);
	}
	delete(iter3);

	mycld->Nor = mycld->Pdb.size(); // Total number of residues

	return mycld;
}

// Dump PDB data from RASP's CLD object
void dump_rasp(CLD *rasp)
{
	FILE *f = stderr;

	for(int i=0; i < (int)rasp->Pdb.size(); i++ )
	{
		fprintf(f,"%4d %4d %c %3s %2d\n",i,rasp->Pdb[i].Rsn,rasp->Pdb[i].Ci,rasp->Pdb[i].Rn.c_str(),(int)rasp->Pdb[i].An.size());

		for(int j=0; j < (int)rasp->Pdb[i].An.size(); j++)
		{
			fprintf(f,"\t%2d %4s %c %8.3f %8.3f %8.3f\n",j,rasp->Pdb[i].An[j].c_str(),rasp->Pdb[i].At[j],rasp->Pdb[i].xyz[j][0],rasp->Pdb[i].xyz[j][1],rasp->Pdb[i].xyz[j][2]);
//			fprintf(f,"%2d %4s \n",j,rasp->Pdb[i].An[j]);
		}
	}
}

// Update coordinates of atoms ("co") between "start" and "end" residues (RASP indexed).
// RASP start/end indices must be of the first flanking mobile residues, not anchors (since anchors are fully known by definition)
void co2rasp(double **co, CLD *rasp, int start, int end)
{
	int resj = 0; // Index of the first moving residue in loop

	for(int i = start; i <= end; i++) // Screen loop
	{
		// Set "N" atom coordinates
		rasp->Pdb[i].xyz[0][0] = co[resj*3][0];
		rasp->Pdb[i].xyz[0][1] = co[resj*3][1];
		rasp->Pdb[i].xyz[0][2] = co[resj*3][2];
		// Set "CA" atom coordinates
		rasp->Pdb[i].xyz[1][0] = co[resj*3+1][0];
		rasp->Pdb[i].xyz[1][1] = co[resj*3+1][1];
		rasp->Pdb[i].xyz[1][2] = co[resj*3+1][2];
		// Set "C" atom coordinates
		rasp->Pdb[i].xyz[2][0] = co[resj*3+2][0];
		rasp->Pdb[i].xyz[2][1] = co[resj*3+2][1];
		rasp->Pdb[i].xyz[2][2] = co[resj*3+2][2];

		resj++; // next loop residue
	}
}

// Insert the "n"-th NCAC coordinates from a Macromolecule iterator into a RASP (CLD) object from "anchorNt" index position (memory safe)
// "anchorNt" is the N-terminal anchor according to RASP numeration
void loop2rasp(pdbIter *iter_molec, int n, CLD *rasp, int anchorNt)
{
	Tcoor pos;

	// Updating atomic coordinates of the loop within the complete protein (Setting loop coordinates into Main-PDB)
	iter_molec->pos_molecule = n; // current segment is the current loop
	pdbIter *iter_molecule = new pdbIter( (Molecule *) iter_molec->get_molecule() );
	Residue *res_loop;

	// Screen loop residues
	int index = anchorNt+1;
	for( iter_molecule->pos_fragment=0; !iter_molecule->gend_fragment(); iter_molecule->next_fragment() )
	{
		res_loop = (Residue *) iter_molecule->get_fragment();

		// Add some checking here?

		pdbIter *iter_atom_loop = new pdbIter( res_loop );

		iter_atom_loop->pos_atom = 0; // N-atom
		(iter_atom_loop->get_atom())->getPosition(pos); // Get loop atom position
		rasp->Pdb[index].xyz[0][0] = pos[0];
		rasp->Pdb[index].xyz[0][1] = pos[1];
		rasp->Pdb[index].xyz[0][2] = pos[2];

		iter_atom_loop->pos_atom = 1; // CA-atom
		(iter_atom_loop->get_atom())->getPosition(pos); // Get loop atom position
		rasp->Pdb[index].xyz[1][0] = pos[0];
		rasp->Pdb[index].xyz[1][1] = pos[1];
		rasp->Pdb[index].xyz[1][2] = pos[2];

		iter_atom_loop->pos_atom = 2; // C-atom
		(iter_atom_loop->get_atom())->getPosition(pos); // Get loop atom position
		rasp->Pdb[index].xyz[2][0] = pos[0];
		rasp->Pdb[index].xyz[2][1] = pos[1];
		rasp->Pdb[index].xyz[2][2] = pos[2];

		index++;
		delete iter_atom_loop;
	}

	delete iter_molecule;
}

// Mon's routine to append the "index" loop [start,end] from some RASP's "CLD" object into a Multi-PDB file.
void append_mdl(char *file, CLD *rasp, int index, int start, int end)
{
	int ati=1;
	FILE *f = fopen(file,"a"); // file is created if not existed yet

	fprintf(f,"MODEL %d\n",index);

	for(int i = start; i <= end; i++) // Screen loop residues
	{
		for(int j=0; j < (int)rasp->Pdb[i].An.size(); j++) // Screen residue's atoms
		{
			fprintf(f,"ATOM  %5d %-5s%3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2f%6.2f\n",
					ati,
					rasp->Pdb[i].An[j].c_str(),
					rasp->Pdb[i].Rn.c_str(),
					rasp->Pdb[i].Ci,
					rasp->Pdb[i].Rsn,
					rasp->Pdb[i].xyz[j][0],
					rasp->Pdb[i].xyz[j][1],
					rasp->Pdb[i].xyz[j][2],
					1.0,
					0.0 );

			ati++; // atom index
		}
	}

	fprintf(f,"ENDMDL\n");

	fclose(f);
}


// Rebuild Oxygen atom in residues selected for repacking via "Oss" (memory safe)
void rebuildO(CLD *rasp)
{
	int iO = -1; // Index of Oxygen
	FV1 xyz;
	FV1 p(3,1.234); // C-O canonical distance [A]
	p[1]=120; // sp2 hybridation angle [deg]
	p[2]=180; // dihedral angle [deg]

	// Checking all residues
	PDBresidue rtmp;
	for(int i=0; i < rasp->Nor; i++)
	{
		// Next if residue was not selected for repacking
		if(rasp->Oss[i] == 0)
			continue;

		// If 4 or more atoms, backbone may be complete... searching for Oxygen
		if( rasp->Pdb[i].An.size() > 3 )
		{
			iO = -1;
			for(int j=0; j < (int) rasp->Pdb[i].An.size(); j++) // Screen all residue atoms
				if(rasp->Pdb[i].An[j] == " O  ")
				{
					iO = j; // Annotate index according to selected order
					break;
				}

			if(iO < 0) // Sanity check...
			{
				fprintf(stderr, "Error, Oxygen atom not found in repacking selected residue: %d %s! Forcing exit!\n", rasp->Pdb[i].Rsn, rasp->Pdb[i].Rn.c_str());
				exit(0);
			}
			else
			{
				// fprintf(stderr,"Computing and setting Oxygen coordinates for residue %s\n", rasp->Pdb[i].Rn.c_str() );

				// Compute "O" atom coordinates from N, CA, and C coords.
				if(i==rasp->Nor-1) // last residue
					Int2cart(rasp->Pdb[i].xyz[0],rasp->Pdb[i].xyz[1],rasp->Pdb[i].xyz[2],p,xyz);
				else if( Distance(rasp->Pdb[i].xyz[2],rasp->Pdb[i+1].xyz[0]) > BREAKDIST )
					Int2cart(rasp->Pdb[i].xyz[0],rasp->Pdb[i].xyz[1],rasp->Pdb[i].xyz[2],p,xyz);
				else
					Int2cart(rasp->Pdb[i+1].xyz[0],rasp->Pdb[i].xyz[1],rasp->Pdb[i].xyz[2],p,xyz);

				// Set "O" coordinates
				rasp->Pdb[i].xyz[iO][0] = xyz[0];
				rasp->Pdb[i].xyz[iO][1] = xyz[1];
				rasp->Pdb[i].xyz[iO][2] = xyz[2];
			}
		}
		// Only add O atoms for residues with 3 atoms (they should be N, CA, and C.
		else if( rasp->Pdb[i].An.size() == 3 )
		{
			// Check if there is some "O" atom... (sanity check)
			iO = -1;
			for(int j=0; j < (int) rasp->Pdb[i].An.size(); j++) // Screen all residue atoms
				if(rasp->Pdb[i].An[j] == " O  ")
				{
					iO = j; // Annotate index according to selected order
					break;
				}
			if(iO >= 0) // Sanity check...
			{
				fprintf(stderr, "Error, Oxygen found, thus some other minimal backbone atom must be missing in residue %d %s! Forcing exit!\n", rasp->Pdb[i].Rsn, rasp->Pdb[i].Rn.c_str());
				exit(0);
			}

			// Compute "O" atom coordinates from N, CA, and C coords.
			if(i==rasp->Nor-1) // last residue
				Int2cart(rasp->Pdb[i].xyz[0],rasp->Pdb[i].xyz[1],rasp->Pdb[i].xyz[2],p,xyz);
			else if( Distance(rasp->Pdb[i].xyz[2],rasp->Pdb[i+1].xyz[0]) > BREAKDIST )
				Int2cart(rasp->Pdb[i].xyz[0],rasp->Pdb[i].xyz[1],rasp->Pdb[i].xyz[2],p,xyz);
			else
				Int2cart(rasp->Pdb[i+1].xyz[0],rasp->Pdb[i].xyz[1],rasp->Pdb[i].xyz[2],p,xyz);

			// fprintf(stderr,"Adding Oxygen atom to residue %s\n", rasp->Pdb[i].Rn.c_str() );

			// The Oxygen atom goes to the end... (if only 3 atoms, then it goes to the expected 4th position)
			rasp->Pdb[i].An.push_back(" O  ");
			rasp->Pdb[i].At.push_back('O');
			rasp->Pdb[i].xyz.push_back(xyz);
		}
		else
		// If less than 3 atoms, backbone surely incomplete...
		{
			cerr << "ERROR Backbone surely Incomplete!" << rasp->Pdb[i].Rn << rasp->Pdb[i].Rsn << endl;
			exit(0);
		}

	}

}

// Erase Side-Chains of residues selected for repacking via "Oss"
void eraseSC(CLD *rasp)
{

	// Checking all residues
	PDBresidue rtmp;
	for(int i=0; i < rasp->Nor; i++)
	{
		// Next if residue was not selected for repacking
		if(rasp->Oss[i] == 0)
			continue;

		// fprintf(stderr,"Deleting all side-chain atoms (from Pdb) of residue %s\n", rasp->Pdb[i].Rn.c_str() );

		// Only delete sidechains for residues with side-chain (>4 atoms)
		if( rasp->Pdb[i].An.size() > 4 )
		{
			rasp->Pdb[i].An.erase( rasp->Pdb[i].An.begin() + 4, rasp->Pdb[i].An.end() );
			rasp->Pdb[i].At.erase( rasp->Pdb[i].At.begin() + 4, rasp->Pdb[i].At.end() );
			rasp->Pdb[i].xyz.erase( rasp->Pdb[i].xyz.begin() + 4, rasp->Pdb[i].xyz.end() );
		}

	}

}


