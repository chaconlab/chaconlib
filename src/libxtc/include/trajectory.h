/*************************************************************************
 * Trajectory of a Macromolecule, saved frame by frame either as a       *
 * Multi-PDB or as an .xtc (the --xtc option of the programs).           *
 *                                                                       *
 * Multi-PDB: Macromolecule::writeMPDB / writeMloop, as always.          *
 * .xtc: the coordinates go straight to <name>.xtc; the first frame is   *
 * also written to <name>_top.pdb, for the atom names. Every frame is on *
 * disk when write() returns, so a run can be followed or interrupted.   *
 *                                                                       *
 * Only a header: libxtc itself does not depend on libpdb.               *
 *************************************************************************/
#ifndef CHACON_TRAJECTORY_H
#define CHACON_TRAJECTORY_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <vector>
#include <libpdb/include/Macromolecule.h>
#include <libpdb/include/pdbIter.h>
#include <libxtc/include/xtc.h>

namespace xtc
{

class MolTrajectory
{
public:
	MolTrajectory() : as_xtc(false), created(false), failed(false), warned(false) {}

	// Sets the output, without touching the disk. pdb: name of the Multi-PDB; with
	// use_xtc, movie.pdb (or movie.xtc) gives movie.xtc and movie_top.pdb.
	// inputs: files of the user that must not be overwritten by the .xtc pair.
	void set(const char *program, const std::string &pdb, bool use_xtc,
	         const std::vector<std::string> &inputs = std::vector<std::string>())
	{
		prog = program;
		as_xtc = use_xtc;
		file = use_xtc ? xtc_name(pdb) : pdb;
		if(use_xtc)
			for(size_t i=0; i<inputs.size(); i++)
				if(same_file(inputs[i], file) || same_file(inputs[i], top_name(file)))
				{
					fprintf(stderr, "%s> Error: %s or %s would overwrite the input file %s\n", prog.c_str(),
							file.c_str(), top_name(file).c_str(), inputs[i].c_str());
					exit(1);
				}
	}

	// Creates the output, empty: the frames of a previous run are deleted. Exits if it can not
	void create()
	{
		if(as_xtc)
		{
			created = true;
			if(!writer.open(file))
			{
				fail();
				exit(1);
			}
			return;
		}
		FILE *f = fopen(file.c_str(), "w");
		if(f == NULL)
		{
			fprintf(stderr, "%s> Error: unable to write %s\n", prog.c_str(), file.c_str());
			exit(1);
		}
		fclose(f);
	}

	// Instead of mol->writeMPDB(file, n)
	bool write(Macromolecule *mol, int n)
	{
		if(!as_xtc)
			return mol->writeMPDB(name(), n);
		return add(n, mol, false, 0, 0, 'A');
	}

	// Instead of mol->writeMloop(file, n, ifr, ilr, chain)
	bool write_loop(Macromolecule *mol, int n, int ifr, int ilr, char chain)
	{
		if(!as_xtc)
			return mol->writeMloop(name(), n, ifr, ilr, chain);
		return add(n, mol, true, ifr, ilr, chain);
	}

	// Name of the file that holds the trajectory
	char *name() { return &file[0]; }

	// Closes an .xtc and tells where it is. Nothing to do for a Multi-PDB.
	// Returns false if the trajectory could not be saved (the reason was printed)
	bool close()
	{
		if(!as_xtc || !created)
			return true;
		if(!writer.close())
			fail();
		if(!failed)
			printf("%s> Trajectory in .xtc format: %s (%d frames), with the atom names in %s. Keep both\n",
					prog.c_str(), file.c_str(), writer.frames(), top_name(file).c_str());
		return !failed;
	}

private:
	std::string prog, file;
	bool as_xtc, created, failed, warned;
	Writer writer;
	std::vector<double> x;
	std::vector<float> fields, first_fields; // occupancies and B-factors

	bool fail()
	{
		if(!failed)
		{
			fflush(stdout);
			fprintf(stderr, "%s> Error: trajectory not saved: %s\n", prog.c_str(), writer.error().c_str());
		}
		failed = true;
		return false;
	}

	void atom(Atom *a)
	{
		Tcoor pos;
		a->getPosition(pos);
		x.insert(x.end(), pos, pos+3);
		fields.push_back(a->getPdbocc());
		fields.push_back(a->getPdbfact());
	}

	// The atoms in the order of writeMPDB()
	void all_atoms(Macromolecule *mol)
	{
		mol->initAll();
		do
		{
			Molecule *p = (Molecule *) mol->getCurrent();
			if(p->getClass() == pdb_smol)
			{
				do
					atom((Atom *) p->getCurrent());
				while(p->next());
				continue;
			}
			do
			{
				Chain *chain = (Chain *) p->getCurrent();
				do
				{
					Segment *seg = (Segment *) chain->getCurrent();
					do
					{
						Fragment *res = (Fragment *) seg->getCurrent();
						do
							atom((Atom *) res->getCurrent());
						while(res->next());
					} while(seg->next());
				} while(chain->next());
			} while(p->next());
		} while(mol->next());
	}

	// The atoms in the order of writeMloop()
	void loop_atoms(Macromolecule *mol, int ifr, int ilr)
	{
		pdbIter iter(mol, true, true, true, true);
		for(iter.pos_fragment = ifr; iter.pos_fragment <= ilr; iter.next_fragment())
		{
			pdbIter atoms(iter.get_fragment());
			for(atoms.pos_atom = 0; !atoms.gend_atom(); atoms.next_atom())
				atom(atoms.get_atom());
		}
	}

	bool add(int n, Macromolecule *mol, bool loop, int ifr, int ilr, char chain)
	{
		if(!created)
			create();
		if(failed)
			return false;
		x.clear();
		fields.clear();
		if(loop)
			loop_atoms(mol, ifr, ilr);
		else
			all_atoms(mol);
		if(writer.frames() == 0)
		{
			std::string top = top_name(file);
			remove(top.c_str()); // the PDB writers append
			bool ok = loop ? mol->writeMloop(&top[0], n, ifr, ilr, chain) : mol->writeMPDB(&top[0], n);
			if(!ok || !writer.check_topology(x))
				return fail();
			first_fields = fields;
		}
		else if(!loop && !warned && fields != first_fields && fields.size() == first_fields.size())
		{
			warned = true;
			fprintf(stderr, "%s> Warning: occupancies or B-factors change along the trajectory; an .xtc only keeps those of the first frame\n", prog.c_str());
		}
		return writer.add(n, x) || fail();
	}
};

} // namespace xtc

#endif
