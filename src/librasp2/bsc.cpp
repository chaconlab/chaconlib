/*
 * bsc.cpp
 *
 *  Created on: Jul 2, 2018
 *      Author: mon
 */


/**********************************************************
				Copyright(c)2010, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME:		bsc.h
				ABSTRACT:	BUILD SIDE-CHAIN ACCORDING TO BBDEP ROTAMER LIBRARY
				VERSION:	1.16
				AUTHOR:	Miao Zhichao
				DATE:		2010.05.20 Thr
				CONTACT:	chichaumiau@hotmail.com

				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
 ** Absolutely no Warranty **
 ***********************************************************/

#include "bsc.h"
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <unistd.h> // readlink


void BSC::GetSub()
{
	GetSeq();
	Oss.assign(Nor,1); // Mon: Set all residues as "repackeable"
	PhiPsi();
}

void BSC::GetSub(char* Subfile)
{
	GetSeq();
	Oss.assign(Nor,1); // Mon: Set all residues as "repackeable"
	string stmp=seq; // Mon: Copy the sequence read from PDB into "stmp"
	string buf,tmp;
	ifstream infile;
	infile.open(Subfile);
	if(!infile)
	{
		cerr<<"\nCan not open: "<<Subfile<<endl;
		exit(0);
	}
	while(!infile.eof())
	{
		buf.clear();
		getline(infile,buf);
		if(buf.empty())
			break;
		if(buf[0]=='>')
			continue;
		tmp.append(buf);
	};
	infile.close();

	seq.clear();
	int i;
	char aa;
	for(i=0;i<(int)tmp.size();i++)
	{
		aa=tmp[i];
		if((aa>='a'&&aa<'z')||(aa>='A'&&aa<'Z'))
			seq.push_back(aa);
	}
	if((int)seq.size()!=Nor)
	{
		cerr<<"ERROR in substitution file!"<<endl;
		exit(0);
	}
	for(i=0;i<Nor;i++)
	{
		if(seq[i]>='a') // Mon: if lower-case???
		{
			seq[i]-=32; // Mon: then, set upper-case (to compare with PDB's)
			if(stmp[i]==seq[i]) // Mon: compare with PDB's sequence
				Oss[i]=0; // Mon: set lower-case residues as "non-repackeable"
		}
		if(stmp[i]!=seq[i])
			one23(seq[i],Pdb[i].Rn);
	}

	PhiPsi();
}

// Set repackeable residues from string (Mon made, memory safe)
void BSC::GetSub(string tmp)
{
	GetSeq(); // Populates the sequence, i.e. the "seq" string (this sequence is all-upper-case)
	Oss.assign(Nor,1); // Set all residues as "repackeable" (1)
	string stmp = seq; // Copy the sequence read from PDB into "stmp" (this sequence is all-upper-case)
	ifstream infile;
	seq.clear(); // Delete "seq" string ??????
	int i;
	char aa;

	for(i=0;i<(int)tmp.size();i++)
	{
		aa=tmp[i];
		if( (aa>='a' && aa<'z') || (aa>='A' && aa<'Z') )
			seq.push_back(aa);
	}

	if( (int)seq.size() != Nor ) // Sanity check
	{
		cerr<<"ERROR in substitution string!"<<endl;
		exit(0);
	}

	for(i=0;i<Nor;i++)
	{
		if(seq[i] >= 'a') // if lower-case???
		{
			seq[i]-=32; // then, set back to upper-case (to compare with PDB's)
			if(stmp[i] == seq[i]) // compare with PDB's sequence
				Oss[i]=0; // set lower-case residues as "non-repackeable"
		}

		if(stmp[i]!=seq[i])
			one23(seq[i],Pdb[i].Rn);
	}

//	PhiPsi();
}

static std::vector<std::string> rasp_data_candidates()
{
	std::vector<std::string> dirs;
	const char *env = getenv("RASP_DATA");
	if(env != NULL && env[0] != '\0')
		dirs.push_back(env);
	char exe[4096];
	ssize_t n = readlink("/proc/self/exe", exe, sizeof(exe)-1);
	if(n > 0)
	{
		exe[n] = '\0';
		std::string dir(exe);
		dir = dir.substr(0, dir.find_last_of('/'));
		dirs.push_back(dir);
		dirs.push_back(dir + "/../src/rasp");
	}
	return dirs;
}

std::string rasp_data_dir()
{
	static std::string found; // looked up once
	if(!found.empty())
		return found;
	std::vector<std::string> dirs = rasp_data_candidates();
	for(size_t i = 0; i < dirs.size(); i++)
		if(std::ifstream((dirs[i] + "/RASP.ini").c_str()))
			return found = dirs[i];
	std::cerr << "\nCan not find RASP.ini (and bbdep11.bin). Looked in:" << std::endl;
	for(size_t i = 0; i < dirs.size(); i++)
		std::cerr << "  " << dirs[i] << std::endl;
	std::cerr << "Put both files next to the executable, or set RASP_DATA to their directory." << std::endl;
	exit(1);
}

// Get parameters from RASP.ini file
void BSC::GetPar()
{
	int i;
	string configfile = rasp_data_dir();
	configfile.append("/RASP.ini");
	string buf;

	ifstream infile;
	infile.open(configfile.c_str());
	if(!infile)
	{
		cerr<<"\nCan not open: RASP.ini!"<<endl;
		exit(0);
	}

	for(i=0;i<6;i++)
		getline(infile,buf);

	getline(infile,buf);
	DTOP=atof(buf.substr(7,buf.size()-7).c_str());

	getline(infile,buf);
	COMBCUT=atof(buf.substr(7,buf.size()-7).c_str());

	getline(infile,buf);
	BICNUM=atoi(buf.substr(7,buf.size()-7).c_str());

	getline(infile,buf);
	DCUT=atof(buf.substr(7,buf.size()-7).c_str());

	getline(infile,buf);
	ECUT=atof(buf.substr(7,buf.size()-7).c_str());

	string aatype="RNDCQEHILKMFPSTWYV";
	for(i=0;i<18;i++)
	{
		getline(infile,buf);
		Klib[aatype[i]]=atof(buf.substr(1,buf.size()-1).c_str());
	}
	infile.close();

	EPRMIN=3.0;
	DHBCUT=3.2;
	tt1.assign(5,111.5);tt1[1]=120.0;tt1[2]=37;tt1[3]=47;tt1[4]=1.8;
	tt2.assign(5,123.0);tt2[1]=125.0;tt2[2]=20;tt2[3]=20;tt2[4]=1.8;
}

// Load Dunbrack's data directly from file (bbdep11.bin) depending of current Phi and Psi... (memory safe)
void BSC::GetLib()
{
//	map<char,int> Chin;//NUMBER OF CHI FOR THE RESIDUE
//	Chin['R']=4;Chin['N']=2;Chin['D']=2;Chin['C']=1;Chin['Q']=3;Chin['E']=3;Chin['H']=2;Chin['I']=2;
//	Chin['L']=2;Chin['K']=4;Chin['M']=3;Chin['F']=2;Chin['P']=2;Chin['S']=1;Chin['T']=1;Chin['W']=2;
//	Chin['Y']=2;Chin['V']=1;
//
//	map<char,int> Rotn;//ROTAMER NUMBER OF A RESIDUE
//	Rotn['R']=72;Rotn['N']=36;Rotn['D']=18;Rotn['C']=3;Rotn['Q']=108;Rotn['E']=54;Rotn['H']=36;
//	Rotn['I']=9;Rotn['L']=9;Rotn['K']=71;Rotn['M']=26;Rotn['F']=18;Rotn['P']=2;Rotn['S']=3;
//	Rotn['T']=3;Rotn['W']=36;Rotn['Y']=18;Rotn['V']=3;
//
//	map<char,int> Rotl;//SKIPED LINE IN READING ROTAMER LIBRARY
//	Rotl['R']=0;Rotl['N']=72;Rotl['D']=108;Rotl['C']=126;Rotl['Q']=129;Rotl['E']=237;Rotl['H']=291;
//	Rotl['I']=327;Rotl['L']=336;Rotl['K']=345;Rotl['M']=416;Rotl['F']=442;Rotl['P']=460;Rotl['S']=462;
//	Rotl['T']=465;Rotl['W']=468;Rotl['Y']=504;Rotl['V']=522;

	int i,j,k;
	int phin,psin,Xn;
	float p,mp,ap;
	string buf;
	FV1 ftmp,stmp;
	FV2 ctmp;
	fstream infile;
	string rotlib=rasp_data_dir();
	rotlib.append("/bbdep11.bin");
#ifdef BINLIB
	short sht;
	infile.open(rotlib.c_str(),ios::in|ios::binary);
#else
	infile.open(rotlib.c_str());
#endif

	if(!infile)
	{
		cerr<<"\nCan not open: "<<rotlib<<endl;
		exit(0);
	}

	// This must be deleted (check)
	chi.clear();
	Rot.clear();
	sp.clear();
	mxp.clear();

	for(i=0;i<Nor;i++)
	{
		mp=0.0;
		if(Oss[i]==0 || seq[i]=='A') // If residue is non-repackable
			goto CT;

		p=(phi[i]<0?phi[i]+360:phi[i]); // Phi angle
		phin = (int) floor((p+5.0)/10.0); // Bin of the Phi angle
		if(phin==36)
			phin=0;

		p=(psi[i]<0?psi[i]+360:psi[i]); // Psi angle
		psin = (int) floor((p+5.0)/10.0); // Bin of the Psi angle
		if(psin==36)
			psin=0;

		Xn=Chin[seq[i]]; // Number of Chis

		// Place the reading pointer at the begining of the residue for given dihedral angles
#ifdef BINLIB
		infile.seekg((1296*Rotl[seq[i]]+(36*phin+psin)*Rotn[seq[i]])*12,ios::beg); // Odd? This retrieves Dunbrack's rotamer data directly from file!
#else
		infile.seekg((1296*Rotl[seq[i]]+(36*phin+psin)*Rotn[seq[i]])*99,ios::beg);
#endif

		ap=0.0; // Reset maximum probability accumulator
		for(j=0; j<Rotn[seq[i]]; j++) // Screen rotamers
		{

#ifdef BINLIB
			// Reading probability for current rotamer
			infile.read((char*)&p,4); // Odd? A char* for reading a float...???
#else
			getline(infile,buf);
			p=atof(buf.substr(4,8).c_str());
#endif
			if(p==0.)
				break;
			if(p>mp) // Store the maximum probability... why?
				mp=p;
			stmp.push_back(p);

#ifdef BINLIB
			// Reading Chis for current rotamer
			for(k=0; k<Xn; k++) // Screen all Chis for current rotamer
			{
				infile.read((char*)&sht,2); // Read the k-th chi angle for the j-th rotamer
				ftmp.push_back(((float)sht)/10.);
			}
			infile.seekg((4-Xn)*2,ios::cur); // required...
#else
			for(k=0;k<Xn;k++)
			{
				tmp=atof(buf.substr(42+k*7,7).c_str());
				ftmp.push_back(tmp);
			}
#endif

			ctmp.push_back(ftmp); // Store all the Chi angles for current rotamer
			ftmp.clear();

			ap += p; // Accumulating probability
			if(ap>DTOP)
				break; // break if maximum probability is exceeded
		}

		CT:
		chi.push_back(ctmp); // Store all the Chi angles for all rotamers available for current residue
		ctmp.clear();
		Rot.push_back(stmp.size());
		sp.push_back(stmp);
		stmp.clear();
		mxp.push_back(mp);
	}
	infile.close();

//	Rotn.clear();
//	Rotl.clear();
//	Chin.clear();
}

void BSC::GetTop()
{
	Top ttmp;
	IV1 itmp;
	FV1 ftmp;
	ttmp.Cn=0;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(-122.5); // Internal coordinates of CB atom
	ttmp.Dat.push_back(ftmp);ftmp.clear(); // "Dat" contains the internal coordinates of every Side-Chain atom
	SCtop['A']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=4;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(111.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NE ");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.461);ftmp.push_back(112);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ ");
	itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.33);ftmp.push_back(124.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NH1");
	itmp.push_back(6);itmp.push_back(7);itmp.push_back(8);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.326);ftmp.push_back(120);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NH2");
	itmp.push_back(9);itmp.push_back(7);itmp.push_back(8);itmp.push_back(10);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.326);ftmp.push_back(120);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['R']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.231);ftmp.push_back(120.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" ND2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.328);ftmp.push_back(116.5);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['N']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.25);ftmp.push_back(118.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.25);ftmp.push_back(118.5);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['D']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=1;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" SG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.807);ftmp.push_back(114);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['C']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=3;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.231);ftmp.push_back(120.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NE2");
	itmp.push_back(7);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.328);ftmp.push_back(116.5);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['Q']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=3;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.25);ftmp.push_back(118.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OE2");
	itmp.push_back(7);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.25);ftmp.push_back(118.5);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['E']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.5);ftmp.push_back(113.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" ND1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.378);ftmp.push_back(122.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.354);ftmp.push_back(131);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.32);ftmp.push_back(109.2);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NE2");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.374);ftmp.push_back(107.2);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['H']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.546);ftmp.push_back(111.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG1");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.3);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG2");
	itmp.push_back(5);itmp.push_back(1);itmp.push_back(4);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(-122.6);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(114);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['I']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(116.3);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(122.6);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['L']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=4;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(111.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE ");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(111.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NZ ");
	itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.489);ftmp.push_back(112);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['K']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=3;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" SD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.807);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE ");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.789);ftmp.push_back(100.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['M']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.5);ftmp.push_back(113.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.391);ftmp.push_back(120.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.391);ftmp.push_back(120.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.393);ftmp.push_back(120.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE2");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.393);ftmp.push_back(120.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ ");
	itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);itmp.push_back(10);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.39);ftmp.push_back(120);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['F']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(103.2);ftmp.push_back(-120);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.495);ftmp.push_back(104.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.507);ftmp.push_back(105.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['P']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=1;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.417);ftmp.push_back(110.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['S']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=1;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.542);ftmp.push_back(111.5);ftmp.push_back(-122);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OG1");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.433);ftmp.push_back(109.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG2");
	itmp.push_back(5);itmp.push_back(1);itmp.push_back(4);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(-120);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['T']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.5);ftmp.push_back(113.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.365);ftmp.push_back(126.9);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.433);ftmp.push_back(126.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.375);ftmp.push_back(110.2);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE2");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.413);ftmp.push_back(107.2);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE3");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(10);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.4);ftmp.push_back(133.9);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ2");
	itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);itmp.push_back(11);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.399);ftmp.push_back(122.4);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ3");
	itmp.push_back(5);itmp.push_back(7);itmp.push_back(10);itmp.push_back(12);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.392);ftmp.push_back(118.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CH2");
	itmp.push_back(7);itmp.push_back(9);itmp.push_back(11);itmp.push_back(13);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.372);ftmp.push_back(117.5);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['W']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.511);ftmp.push_back(113.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.394);ftmp.push_back(120.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.394);ftmp.push_back(120.8);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.392);ftmp.push_back(121.1);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE2");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.392);ftmp.push_back(121.1);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ ");
	itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);itmp.push_back(10);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.385);ftmp.push_back(119.5);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OH ");
	itmp.push_back(6);itmp.push_back(8);itmp.push_back(10);itmp.push_back(11);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.376);ftmp.push_back(119.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['Y']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=1;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.546);ftmp.push_back(111.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG1");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG2");
	itmp.push_back(5);itmp.push_back(1);itmp.push_back(4);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(122.6);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['V']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();

	// Mon: Put this into another place???
	//NUMBER OF CHI FOR THE RESIDUE
	Chin['R']=4;Chin['N']=2;Chin['D']=2;Chin['C']=1;Chin['Q']=3;Chin['E']=3;Chin['H']=2;Chin['I']=2;
	Chin['L']=2;Chin['K']=4;Chin['M']=3;Chin['F']=2;Chin['P']=2;Chin['S']=1;Chin['T']=1;Chin['W']=2;
	Chin['Y']=2;Chin['V']=1;
	//ROTAMER NUMBER OF A RESIDUE
	Rotn['R']=72;Rotn['N']=36;Rotn['D']=18;Rotn['C']=3;Rotn['Q']=108;Rotn['E']=54;Rotn['H']=36;
	Rotn['I']=9;Rotn['L']=9;Rotn['K']=71;Rotn['M']=26;Rotn['F']=18;Rotn['P']=2;Rotn['S']=3;
	Rotn['T']=3;Rotn['W']=36;Rotn['Y']=18;Rotn['V']=3;
	//SKIPED LINE IN READING ROTAMER LIBRARY
	Rotl['R']=0;Rotl['N']=72;Rotl['D']=108;Rotl['C']=126;Rotl['Q']=129;Rotl['E']=237;Rotl['H']=291;
	Rotl['I']=327;Rotl['L']=336;Rotl['K']=345;Rotl['M']=416;Rotl['F']=442;Rotl['P']=460;Rotl['S']=462;
	Rotl['T']=465;Rotl['W']=468;Rotl['Y']=504;Rotl['V']=522;

}

//////PRIVATE//////


int BSC::BackBone(int site)
{
	if(Oss[site] == 0) // If non-repacking
		bcbn[site] = Pdb[site]; // Only copy the complete residue for non-repacking residues
	else if(seq[site] == 'G')
		return 0;
	else // Repacking residues (Oss=1)
	{
		// Setting Atom name (An) and Atom type (At) for all side-chain atoms
		SV1 atmp = SCtop[seq[site]].An; // vector of side-chain atoms from current residue topology
		for(int i=0; i < (int)atmp.size(); i++)
		{
			// WARNING: here, the N, CA, C and O atoms must be already present in "bcbn"
			bcbn[site].An.push_back(atmp[i]); // Copy Side-Chain atom name into the backbone structure
			bcbn[site].At.push_back(atmp[i][1]); // Atom type is directly copied from atom name
		}

		// But only generating the CB coordinates
		FV1 p,xyz;
		p = SCtop[seq[site]].Dat[0]; // CB internal coordinates
		Int2cart(bcbn[site].xyz[2],bcbn[site].xyz[0],bcbn[site].xyz[1],p,xyz); // Generate CB Cartesian coordinates
		bcbn[site].xyz.push_back(xyz);
	}
	return 0;
}

void BSC::SideChain(int site,int rot,FV2& rxyz)
{
	rxyz.clear();
	FV2 ftmp2 = bcbn[site].xyz;
	int i,chipos=0;
	IV1 Inx;
	FV1 p,xyz,dihe=chi[site][rot];

	for(i=1; i < (int) SCtop[seq[site]].An.size(); i++) // Screen side-chain atoms after the CB
	{
		Inx = SCtop[seq[site]].Inx[i];
		p = SCtop[seq[site]].Dat[i];
		if(p[2]>180.5)
		{
			p[2] = dihe[chipos];
			chipos++;
		}

		Int2cart(ftmp2[Inx[0]],ftmp2[Inx[1]],ftmp2[Inx[2]],p,xyz);
		ftmp2.push_back(xyz); // Store current side-chain atom coordinates into "bcbn"
		rxyz.push_back(xyz);
		xyz.clear();
	}
}

//// Check (and eventually add) missing Oxygen atoms, populate backbone "bcbn", and compute Phi/Psi dihedral angles
//void BSC::PhiPsi()
//{
//	map<char,int> Atm;
//	Atm['C']=Atm['S']=6;
//	Atm['P']=Atm['T']=Atm['V']=7;
//	Atm['M']=Atm['N']=Atm['D']=Atm['I']=Atm['L']=8;
//	Atm['Q']=Atm['E']=Atm['K']=9;
//	Atm['H']=10;
//	Atm['R']=Atm['F']=11;
//	Atm['Y']=12;
//	Atm['W']=14;
//	Atm['A']=5;
//
//	int i,j,k,l;
//	int Inx[4] = {0}; // Array with the indices of the 4 backbone atoms
//
//	SV1 stmp(4," N  "); // Vector with the ordered 4 backbone heavy atoms: N,CA,C,O
//	stmp[1]=" CA ";
//	stmp[2]=" C  ";
//	stmp[3]=" O  ";
//
//	phi.assign(Nor,-60.0);
//	psi.assign(Nor,60.0);
//
//	bcbn.clear(); // Clear all Backbone ("bcbn" must be always empty at this point)
//
//	// Checking all residues
//	PDBresidue rtmp;
//	for(i=0; i<Nor; i++)
//	{
//		// If less than 3 atoms, backbone surely incomplete...
//		if( Pdb[i].An.size() < 3 )
//		{
//			cerr<<"ERROR Backbone Incomplete! "<<Pdb[i].Rn<<Pdb[i].Rsn<<endl;
//			exit(0);
//		}
//
//		// If 3 or more atoms, backbone may be complete... searching all 4 backbone heavy atoms: N,CA,C,O
//		l=0; // Number of backbone heavy atoms found so far
//		for(j=0; j<(int)Pdb[i].An.size(); j++) // Screen all residue atoms
//		{
//			for(k=0; k<4; k++)
//				if(Pdb[i].An[j]==stmp[k])
//				{
//					Inx[k]=j; // Annotate index according to selected order
//					l++; // Count found backbone atoms
//				}
//
//			if(l==4) // When all 4 are found, job is done!
//				break;
//		}
//
//		if(l<4)
//		{
//			if(l==3)
//			{
//				l=0;
//				for(j=0;j<(int)Pdb[i].An.size();j++)
//				{
//					for(k=0;k<3;k++)
//						if(Pdb[i].An[j]==stmp[k])
//						{
//							Inx[k]=j;
//							l++;
//						}
//					if(l==3)
//						goto ADDO;
//				}
//			}
//			cout<<"ERROR Backbone Incomplete! "<<Pdb[i].Rn<<Pdb[i].Rsn<<endl;
//			exit(0);
//
//			ADDO: // Mon: this may be easily removed...
//
//			Inx[3] = Pdb[i].An.size(); // The Oxygen atom goes to the end... (if only 3 atoms, then it goes to the expected 4th position)
//			FV1 p(3,1.234),xyz; // C-O canonical distance [A]
//			p[1]=120; // sp2 hybridation angle [deg]
//			p[2]=180; // dihedral angle [deg]
//
//			// Mon: this is strange... the same recipe to place the O atom into the N,CA,C backbone should be valid for all kinds...
//			if(i==Nor-1) // last residue
//				Int2cart(Pdb[i].xyz[Inx[0]],Pdb[i].xyz[Inx[1]],Pdb[i].xyz[Inx[2]],p,xyz);
//			else if( Distance(Pdb[i].xyz[2],Pdb[i+1].xyz[0]) > BREAKDIST )
//				Int2cart(Pdb[i].xyz[Inx[0]],Pdb[i].xyz[Inx[1]],Pdb[i].xyz[Inx[2]],p,xyz);
//			else
//				Int2cart(Pdb[i+1].xyz[0],Pdb[i].xyz[Inx[1]],Pdb[i].xyz[Inx[2]],p,xyz);
//
//			Pdb[i].xyz.push_back(xyz);
//		}
//
//		rtmp.Ci=Pdb[i].Ci;
//		rtmp.Ins=Pdb[i].Ins;
//		rtmp.Rn=Pdb[i].Rn;
//		rtmp.Rsn=Pdb[i].Rsn;
//		rtmp.An=stmp;
//		rtmp.At="NCCO";
//
//		for(j=0;j<4;j++)
//			rtmp.xyz.push_back(Pdb[i].xyz[Inx[j]]); // Set atom coordinates in order: N, CA, C, O
//
//		bcbn.push_back(rtmp); // Store N, CA, C and O backbone...
//
//		rtmp.An.clear();
//		rtmp.At.clear();
//		rtmp.xyz.clear();
//
//		// Some checking
//		if(Oss[i]==0)
//		{
//			if(Atm[seq[i]] > (int)Pdb[i].An.size())
//			{
//				cout<<"ResidueIncomplete, CanNotBe STATIC: "<<Pdb[i].Rn<<Pdb[i].Rsn<<endl;
//				Oss[i]=1;
//			}
//		}
//
//		for(j=0;j<3;j++)
//			if(Distance(bcbn[i].xyz[j],bcbn[i].xyz[j+1]) > BREAKDIST)
//			{
//				cout<<"ResidueNotContinuous: "<<Pdb[i].Rn<<bcbn[i].Rsn<<endl;
//			}
//
//		if(i==0)
//			continue;
//
//		if(Distance(bcbn[i-1].xyz[2],bcbn[i].xyz[0]) > BREAKDIST) // Check C(i)--N(i+1) distance
//		{
//			cout<<"ChainNotContinuous! ";
//			cout<<seq[i-1]<<bcbn[i-1].Rsn<<' '<<seq[i]<<bcbn[i].Rsn<<endl;
//			continue;
//		}
//
//		psi[i-1] = Dihedral(bcbn[i-1].xyz[0],bcbn[i-1].xyz[1],bcbn[i-1].xyz[2],bcbn[i].xyz[0]); // Psi of previous residue
//		phi[i] =   Dihedral(bcbn[i-1].xyz[2],bcbn[i].xyz[0],bcbn[i].xyz[1],bcbn[i].xyz[2]); // Phi of current residue
//	}
//
//	Atm.clear();
//}

// Populate 4-atoms (N,CA,C,O) backbone "bcbn" (without any checking)
void BSC::Pdb2bcbn()
{
	int i,j,k,l;
	int Inx[4] = {0}; // Array with the indices of the 4 backbone atoms

	SV1 stmp(4," N  "); // Vector with the ordered 4 backbone heavy atoms: N,CA,C,O
	stmp[1]=" CA ";
	stmp[2]=" C  ";
	stmp[3]=" O  ";

	bcbn.clear(); // Clear all Backbone ("bcbn" must be always empty at this point)

	// Generating 4-atoms (N,CA,C,O) residues (in "bcbn") for  all residues
	PDBresidue rtmp;
	for(i=0; i<Nor; i++)
	{
		l=0; // Number of backbone heavy atoms found so far
		for(j=0; j<(int)Pdb[i].An.size(); j++) // Screen all residue atoms
		{
			for(k=0; k<4; k++)
				if(Pdb[i].An[j]==stmp[k])
				{
					Inx[k]=j; // Annotate index according to selected order
					l++; // Count found backbone atoms
				}

			if(l==4) // When all 4 are found, job is done!
				break;
		}

		rtmp.Ci=Pdb[i].Ci;
		rtmp.Ins=Pdb[i].Ins;
		rtmp.Rn=Pdb[i].Rn;
		rtmp.Rsn=Pdb[i].Rsn;
		rtmp.An=stmp;
		rtmp.At="NCCO";

		for(j=0;j<4;j++)
			rtmp.xyz.push_back(Pdb[i].xyz[Inx[j]]); // Set atom coordinates in order: N, CA, C, O

		bcbn.push_back(rtmp); // Store N, CA, C and O backbone...

		rtmp.An.clear();
		rtmp.At.clear();
		rtmp.xyz.clear();
	}

	// stmp.clear();
}

// Compute all Phi/Psi dihedral angles from "bcbn"
void BSC::PhiPsi()
{
	// Initialize and allocate memory
	phi.assign(Nor,-60.0);
	psi.assign(Nor,60.0);

	// Checking all residues
	for(int i=1; i<Nor; i++)
	{
		psi[i-1] = Dihedral(bcbn[i-1].xyz[0],bcbn[i-1].xyz[1],bcbn[i-1].xyz[2],bcbn[i].xyz[0]); // Psi of previous residue
		phi[i] =   Dihedral(bcbn[i-1].xyz[2],bcbn[i].xyz[0],bcbn[i].xyz[1],bcbn[i].xyz[2]); // Phi of current residue
	}
}

// Add all Side-Chain atoms to "bcbn" for non-repacking residues, and copy all info for the repacking ones but just the CB atom coordinates
// Generate all Side-chain atoms after CB for every rotamer and store them into "bcbn"
void BSC::Build()
{
//	GetPar();
//	GetLib();
//	GetTop();

	int i,j;
	for(i=0; i<Nor; i++) // Screen all residues
		BackBone(i); // Add all Side-Chain atoms to "bcbn" for non-repacking residues, and copy all info for the repacking ones but just the CB atom coordinates

	FV2 rxyz;
	FV3 rtmp;
	for(i=0; i<Nor; i++) // Screen all residues (again?)
	{
		if(Rot[i] != 0) // Mon: if residues have any rotamer
			for(j=0; j<Rot[i]; j++) // Mon: screen rotamers for current residue
			{
				SideChain(i,j,rxyz); // Generate all Side-chain atoms after CB for every rotamer and store them into "bcbn"
				rtmp.push_back(rxyz); // Side-chain atoms (after CB) for every rotamer
			}
		sdcn.push_back(rtmp); // Store all side-chain atoms after CB into "sdcn"
		rtmp.clear();
	}

	// Mon: WHY CLEAR Oss here ???????
	// Mon: GetSub(string) regenerates Oss...
//	Oss.clear();//SCtop.clear();
}

//////DESTRUCTOR//////
BSC::~BSC()
{
	bcbn.clear();
	sdcn.clear();
	phi.clear();
	psi.clear();
	chi.clear();
	sp.clear();
	mxp.clear();
	Rot.clear();
	Oss.clear();
	SCtop.clear();
	Klib.clear();
	tt1.clear();
	tt2.clear();
}
