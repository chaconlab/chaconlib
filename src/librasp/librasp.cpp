/*
 * rasp.cpp
 *
 *  Created on: Oct 6, 2014
 *      Author: mon
 */

/**********************************************************
Copyright(c)2013, IBMC, CNRS
All rights reserved.
NAME:		rasp.cpp
ABSTRACT:
DATE:		Mon Apr 28 03:23:59 2014
Usage:
VERSION: 	0.01
AUTHOR: 	Miao Zhichao
CONTACT: 	chichaumiau AT gmail DOT com
NOTICE: This is free software and the source code is freely
available. You are free to redistribute or modify under the
conditions that (1) this notice is not removed or modified
in any way and (2) any modified versions of the program are
also available for free.
		** Absolutely no Warranty **
***********************************************************/

#include <rasp.h>

// Zhichao's routine
char three21(std::string aa3)
{
	if(aa3=="ALA")return 'A';
	if(aa3=="CYS")return 'C';
	if(aa3=="ASP")return 'D';
	if(aa3=="GLU")return 'E';
	if(aa3=="PHE")return 'F';
	if(aa3=="GLY")return 'G';
	if(aa3=="HIS")return 'H';
	if(aa3=="ILE")return 'I';
	if(aa3=="LYS")return 'K';
	if(aa3=="LEU")return 'L';
	if(aa3=="MET")return 'M';
	if(aa3=="ASN")return 'N';
	if(aa3=="PRO")return 'P';
	if(aa3=="GLN")return 'Q';
	if(aa3=="ARG")return 'R';
	if(aa3=="SER")return 'S';
	if(aa3=="THR")return 'T';
	if(aa3=="VAL")return 'V';
	if(aa3=="TRP")return 'W';
	if(aa3=="TYR")return 'Y';
	return 'X';
}

// Mon's routine
const char *one23(char id)
{
	if(id=='A') return "ALA";
	if(id=='C') return "CYS";
	if(id=='D') return "ASP";
	if(id=='E') return "GLU";
	if(id=='F') return "PHE";
	if(id=='G') return "GLY";
	if(id=='H') return "HIS";
	if(id=='I') return "ILE";
	if(id=='K') return "LYS";
	if(id=='L') return "LEU";
	if(id=='M') return "MET";
	if(id=='N') return "ASN";
	if(id=='P') return "PRO";
	if(id=='Q') return "GLN";
	if(id=='R') return "ARG";
	if(id=='S') return "SER";
	if(id=='T') return "THR";
	if(id=='V') return "VAL";
	if(id=='W') return "TRP";
	if(id=='Y') return "TYR";
	return "XXX";
}

// Zhichao's routine
void read_pdb(char *f,rmodel &mdl,string &mut)
{
	int i;
	ratom atmp;
	rchain ctmp;
	rresi rtmp;
	rmodel mtmp;

	string buf,stmp1,stmp2="xxx";
	char ctmp1,ctmp2='x';
	vector<float> xyz;
	mut.clear();

	ifstream fin(f);
	if(!fin){cerr<<"\nCan not open: "<<f<<endl;exit(0);}
	while(!fin.eof())
	{
		buf.clear();//
		getline(fin,buf);
		if(buf.empty())break;//
		if(buf.substr(0,4)=="END ")break;
		if(buf.substr(0,4)=="ATOM")
		{
			if(buf[16]>'A')continue;
			stmp1=buf.substr(22,5);
			ctmp1=buf[21];
			if(stmp1!=stmp2)
			{
				if(stmp2!="xxx")
				{
					mut.push_back(three21(rtmp.name));
					ctmp.residues.push_back(rtmp);
					rtmp.atoms.clear();
				}
				if(ctmp1!=ctmp2&&(int)ctmp.residues.size()>0)
				{
					mtmp.chains.push_back(ctmp);
					ctmp.residues.clear();
				}
				stmp2=stmp1;
				ctmp2=ctmp1;
			}
			atmp.name=buf.substr(12,4);
			atmp.chainid=buf[21];
			atmp.rsn=atoi(buf.substr(22,4).c_str());
			atmp.resname=buf.substr(17,3);
			atmp.xyz.clear();
			for(i=30;i<47;i+=8)
				atmp.xyz.push_back(atof(buf.substr(i,8).c_str()));
			rtmp.name=atmp.resname;
			rtmp.atoms.push_back(atmp);
		}
	};
	fin.close();
	if(!stmp2.empty())
	{
		mut.push_back(three21(rtmp.name));
		ctmp.residues.push_back(rtmp);
		rtmp.atoms.clear();
	}
	if((int)ctmp.residues.size()>0)
	{
		mtmp.chains.push_back(ctmp);
		ctmp.residues.clear();
	}
	mdl=mtmp;
}

// Zhichao's routine
void print_mdl(rmodel& mdl)
{
	int i,j,k,ati=1;
	for(i=0;i<(int)mdl.chains.size();i++)
	{
		for(j=0;j<(int)mdl.chains[i].residues.size();j++)
		{
			for(k=0;k<(int)mdl.chains[i].residues[j].atoms.size();k++)
			{
				fprintf(stderr,"ATOM  %5d %-5s%3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2f%6.2f\n",
					ati,
					mdl.chains[i].residues[j].atoms[k].name.c_str(),
					mdl.chains[i].residues[j].atoms[k].resname.c_str(),
					mdl.chains[i].residues[j].atoms[k].chainid,
					mdl.chains[i].residues[j].atoms[k].rsn,
					mdl.chains[i].residues[j].atoms[k].xyz[0],
					mdl.chains[i].residues[j].atoms[k].xyz[1],
					mdl.chains[i].residues[j].atoms[k].xyz[2],
					1.0,
					0.0 );
				ati++; // Mon: atom index
			}
		}
	}
}

// Mon's destructor for "rmodel"
void destroy_rmodel(rmodel &mdl)
{
	for(int c=0; c<(int)mdl.chains.size(); c++) // screen chains
	{
		for(int r=0; r<(int)mdl.chains[c].residues.size(); r++) // screen residues
		{
			for(int a=0; a<(int)mdl.chains[c].residues[r].atoms.size(); a++) // screen atoms
			{
				mdl.chains[c].residues[r].atoms[a].xyz.clear(); // clear atom's data
				mdl.chains[c].residues[r].atoms[a].resname.clear(); // clear atom's resname
				mdl.chains[c].residues[r].atoms[a].name.clear(); // clear atom's name
			}
			mdl.chains[c].residues[r].atoms.clear(); // clear all atoms from current residue
			mdl.chains[c].residues[r].name.clear(); // clear all atoms from current residue
		}
		mdl.chains[c].residues.clear(); // clear all residues from current chain
	}
	mdl.chains.clear(); // clear all chains from current model
}

// Mon's routine
void write_mdl(char *file,rmodel& mdl)
{
	int i,j,k,ati=1;
	FILE *f = fopen(file,"w");
	for(i=0;i<(int)mdl.chains.size();i++)
	{
		for(j=0;j<(int)mdl.chains[i].residues.size();j++)
		{
			for(k=0;k<(int)mdl.chains[i].residues[j].atoms.size();k++)
			{
				fprintf(f,"ATOM  %5d %-5s%3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2f%6.2f\n",
					ati,
					mdl.chains[i].residues[j].atoms[k].name.c_str(),
					mdl.chains[i].residues[j].atoms[k].resname.c_str(),
					mdl.chains[i].residues[j].atoms[k].chainid,
					mdl.chains[i].residues[j].atoms[k].rsn,
					mdl.chains[i].residues[j].atoms[k].xyz[0],
					mdl.chains[i].residues[j].atoms[k].xyz[1],
					mdl.chains[i].residues[j].atoms[k].xyz[2],
					1.0,
					0.0 );
				ati++; // Mon: atom index
			}
		}
	}
	fclose(f);
}

// Mon's routine to append a segment [start,end] of some "rmodel" into a Multi-PDB file
void append_mdl(char *file, rmodel &mdl, int index, int start, int end)
{
	int i,j,k,ati=1,resi;
	FILE *f = fopen(file,"a"); // file is created if not existed yet

	fprintf(f,"MODEL %d\n",index);
	for(i=0;i<(int)mdl.chains.size();i++)
	{
		for(j=0;j<(int)mdl.chains[i].residues.size();j++)
		{
			for(k=0;k<(int)mdl.chains[i].residues[j].atoms.size();k++)
			{
				resi = mdl.chains[i].residues[j].atoms[k].rsn; // residue index (PDB index)
				if(resi >= start && resi <= end)
				{
					fprintf(f,"ATOM  %5d %-5s%3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2f%6.2f\n",
							ati,
							mdl.chains[i].residues[j].atoms[k].name.c_str(),
							mdl.chains[i].residues[j].atoms[k].resname.c_str(),
							mdl.chains[i].residues[j].atoms[k].chainid,
							resi,
							mdl.chains[i].residues[j].atoms[k].xyz[0],
							mdl.chains[i].residues[j].atoms[k].xyz[1],
							mdl.chains[i].residues[j].atoms[k].xyz[2],
							1.0,
							0.0 );
					ati++; // Mon: atom index
				}
			}
		}
	}
	fprintf(f,"ENDMDL\n");

	fclose(f);
}

// Mon's interface between our "Macromolecule" and RASP's "rmodel" (Zhichao Miao)
// Known bugs:
//  1. MSE not allowed (it seems that SE atom can't be considered in RASP), use MET instead (SE-->SD)
void macromolecule2rasp(Macromolecule *protein, rmodel &rasp_model, string &mut)
{
	ratom atmp;
	rchain ctmp;
	rresi rtmp;
	rmodel mtmp;
	pdbIter *iter,*iter2,*iter3;
	Atom *atom;
	Fragment *res;
	Chain *ch;
	char *chainid;
	Tcoor pos;

	fprintf(stderr,"Interface between Macromolecule and RASP's rmodel.\n");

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

			rtmp.name.assign( res->getName(), 3 );
			mut.push_back(three21(rtmp.name));
			rtmp.atoms.clear();
			for( iter->pos_atom = 0; !iter->gend_atom(); iter->next_atom() ) // iters atoms of current fragment
			{
				atom = iter->get_atom();

				atmp.name.assign( atom->getName() );
				atmp.chainid = *chainid;
				atmp.rsn = res->getIdNumber();
				atmp.resname.assign( res->getName() );
				atmp.xyz.clear();
				atom->getPosition(pos);
				atmp.xyz.push_back(pos[0]);
				atmp.xyz.push_back(pos[1]);
				atmp.xyz.push_back(pos[2]);

				rtmp.atoms.push_back(atmp);
			}

			ctmp.residues.push_back(rtmp);
			delete(iter);
		}

		mtmp.chains.push_back(ctmp);
		ctmp.residues.clear();
		delete(iter2);
	}
	rasp_model = mtmp;
	delete(iter3);
}

// Mon's interface between our "Macromolecule" and RASP's "rmodel" (Zhichao Miao)
// This overloaded function inserts the sequence of the loop ("loop_seq") between "start" and "end" residues (PDB indexed)
// Known bugs:
//  1. MSE not allowed (it seems that SE atom can't be considered in RASP), use MET instead (SE-->SD)
void macromolecule2rasp(Macromolecule *protein, rmodel &rasp_model, string &mut, char *loop_seq, int start, int end)
{
	ratom atmp;
	rchain ctmp;
	rresi rtmp;
	rmodel mtmp;
	pdbIter *iter,*iter2,*iter3;
	Atom *atom;
	Fragment *res;
	Chain *ch;
	char *chainid;
	Tcoor pos;
	int resid;
	const char *resname;

	fprintf(stderr,"Interface between Macromolecule and RASP's rmodel.\n");

	iter3 = new pdbIter( protein );
	for( iter3->pos_chain = 0; !iter3->gend_chain(); iter3->next_chain() ) // iters chains
	{
		ch = iter3->get_chain();
		chainid = ch->getName();
		iter2 = new pdbIter( ch );

		for( iter2->pos_fragment = 0; !iter2->gend_fragment(); iter2->next_fragment() ) // iters fragments (residues)
		{
			res = iter2->get_fragment();
			resid = res->getIdNumber();
			iter = new pdbIter( res );

			if( !(resid > start && resid < end) ) // If outside loop (anchors included)
			{
				// fprintf(stderr,"pos_fragment= %d  resid= %d  start= %d  end= %d\n",iter2->pos_fragment,resid,start,end);

				// Add current residue
				rtmp.name.assign( res->getName(), 3 );
				// fprintf(stderr,"getName= %s  name= %s\n",res->getName(),rtmp.name.c_str());
				mut.push_back(three21(rtmp.name));
				rtmp.atoms.clear();
				for( iter->pos_atom = 0; !iter->gend_atom(); iter->next_atom() ) // iters atoms of current fragment
				{
					atom = iter->get_atom();

					atmp.name.assign( atom->getName() );
					atmp.chainid = *chainid;
					atmp.rsn = res->getIdNumber();
					atmp.resname.assign( res->getName() );
					atmp.xyz.clear();
					atom->getPosition(pos);
					atmp.xyz.push_back(pos[0]);
					atmp.xyz.push_back(pos[1]);
					atmp.xyz.push_back(pos[2]);

					rtmp.atoms.push_back(atmp);
				}
				ctmp.residues.push_back(rtmp);
			}

			if(resid == start) // if it is the Nt anchor residue
			{
				// Insert dummy residues into loop region
				for(int i=1; i < (int)strlen(loop_seq)-1; i++) // screen non-anchor residues of the loop
				{
					resname = one23( loop_seq[i] );
					// fprintf(stderr,"1letter= %c  resname= %s\n", loop_seq[i], resname);
					rtmp.name.assign( resname );
					mut.push_back(loop_seq[i]);
					rtmp.atoms.clear();
					atmp.rsn++; // increase residue index
					atmp.chainid = *chainid;
					atmp.resname.assign( resname );

					// N atom
					atmp.name.assign( " N  " );
					rtmp.atoms.push_back(atmp);

					// CA atom
					atmp.name.assign( " CA " );
					rtmp.atoms.push_back(atmp);

					// C atom
					atmp.name.assign( " C  " );
					rtmp.atoms.push_back(atmp);

					ctmp.residues.push_back(rtmp);
				}
			}
			delete(iter);
		}

		mtmp.chains.push_back(ctmp);
		ctmp.residues.clear();
		delete(iter2);
	}
	rasp_model = mtmp;
	delete(iter3);
}


// Update coordinates of atoms ("co") between "start" and "end" residues (RASP indexed).
void co2rasp(double **co, rmodel &mdl, int start, int end)
{
	int i,j,k,resi=0,resj=0;
	for(i = 0; i < (int) mdl.chains.size(); i++)
	{
		for(j = 0;j < (int) mdl.chains[i].residues.size(); j++) // screen residues
		{
			if(resi >= start && resi <= end)
			{
				for(k = 0; k < (int) mdl.chains[i].residues[j].atoms.size(); k++) // screen residue's atoms
				{

					// if(mdl.chains[i].residues[j].atoms[k].name == "N")

					if(strstr(mdl.chains[i].residues[j].atoms[k].name.c_str(), "N ") != NULL)
					{
						// N atom
						mdl.chains[i].residues[j].atoms[k].xyz[0] = co[resj*3][0];
						mdl.chains[i].residues[j].atoms[k].xyz[1] = co[resj*3][1];
						mdl.chains[i].residues[j].atoms[k].xyz[2] = co[resj*3][2];
					}
					if(strstr(mdl.chains[i].residues[j].atoms[k].name.c_str(), "CA") != NULL)
					{
						// CA atom
						mdl.chains[i].residues[j].atoms[k].xyz[0] = co[resj*3+1][0];
						mdl.chains[i].residues[j].atoms[k].xyz[1] = co[resj*3+1][1];
						mdl.chains[i].residues[j].atoms[k].xyz[2] = co[resj*3+1][2];
					}
					if(strstr(mdl.chains[i].residues[j].atoms[k].name.c_str(), "C ") != NULL)
					{
						// C atom
						mdl.chains[i].residues[j].atoms[k].xyz[0] = co[resj*3+2][0];
						mdl.chains[i].residues[j].atoms[k].xyz[1] = co[resj*3+2][1];
						mdl.chains[i].residues[j].atoms[k].xyz[2] = co[resj*3+2][2];
					}
				}
				resj++; // "co" residue index
			}
			resi++; // RASP residue index
		}
	}
}


//int main(int argc,char** argv)
//{
//	rmodel mdlin,mdlout;
//	string mut;
//	read_pdb(argv[1],mdlin,mut);
//	fprintf(stdout,"Input sequence: %s\n",mut.c_str());
//	for(int i=0;i<200;i++)
//	{
//		mut[i]=mut[i]+32;
//	}
//	fprintf(stdout,"Selected loop: %s\n",mut.c_str());
//	rasp(mdlin,mdlout,mut);
//	print_mdl(mdlout);
//	return 0;
//}



