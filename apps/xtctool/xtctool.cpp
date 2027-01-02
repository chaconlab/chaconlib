// xtctool: archives multi-model PDB files as GROMACS .xtc trajectories, and back
#include <stdio.h>
#include <sys/stat.h>
#include <string>

#include <cli/CmdLine.h>
#include <libxtc/include/xtc.h>

using xtc::is_xtc;
using xtc::same_file;

static double megabytes(const std::string &name)
{
	struct stat s;
	return stat(name.c_str(), &s) == 0 ? s.st_size/1e6 : 0.0;
}

// xtctool: packs a multi-model PDB into .xtc + topology PDB, or unpacks them back, depending on the
// input extension; reports the size gain and the largest coordinate error.
int main(int argc, char **argv)
{
	std::string in, out, top;
	float precision;
	bool force;
	try
	{
		chacon::CmdLine cmd("xtctool", "Archives a multi-model PDB as a GROMACS .xtc trajectory (xtctool movie.pdb movie.xtc) "
				"and restores it (xtctool movie.xtc movie.pdb). An .xtc holds only coordinates: the rest is kept once in a "
				"topology PDB, <name>_top.pdb, which is needed to restore the file. Keep both.", "1.00");
		TCLAP::UnlabeledValueArg<std::string> In("input", "Multi-model PDB, or .xtc trajectory", true, "", "input");
		cmd.add(In);
		TCLAP::UnlabeledValueArg<std::string> Out("output", ".xtc trajectory, or multi-model PDB", true, "", "output");
		cmd.add(Out);
		TCLAP::ValueArg<std::string> Top("t", "top", "Topology PDB, written or read (default: the name of the .xtc, ended in _top.pdb). "
				"To convert the .xtc of another program, any PDB with the same atoms in the same order", false, "", "string");
		cmd.add(Top);
		TCLAP::ValueArg<float> Prec("p", "precision", "Coordinate precision of the .xtc, in 1/nm. The default, 10000, is the 0.001 A of a PDB: "
				"nothing is lost. 1000 (0.01 A) is the usual one in GROMACS and gives smaller files", false, xtc::PDB_PRECISION, "float");
		cmd.add(Prec);
		TCLAP::SwitchArg Force("", "force", "Accept models that differ in more than the coordinates (B-factors, atom numbers...): "
				"those of the first model are kept and the others are LOST", false);
		cmd.add(Force);
		cmd.parse(argc, argv);
		in = In.getValue();
		out = Out.getValue();
		top = Top.getValue();
		precision = Prec.getValue();
		force = Force.getValue();
	}
	catch(TCLAP::ArgException &e)
	{
		fprintf(stderr, "xtctool> Error: %s for argument %s\n", e.error().c_str(), e.argId().c_str());
		return 1;
	}

	if(is_xtc(in) == is_xtc(out))
	{
		fprintf(stderr, "xtctool> Error: one of the two files, and only one, must end in .xtc\n");
		return 1;
	}
	const std::string &traj = is_xtc(in) ? in : out;
	if(top.empty())
		top = xtc::top_name(traj);
	if(same_file(top, in) || same_file(top, out) || same_file(in, out))
	{
		fprintf(stderr, "xtctool> Error: the input, the output and the topology (%s) must be different files\n", top.c_str());
		return 1;
	}

	xtc::Info info;
	std::string error;
	bool ok = is_xtc(in) ? xtc::unpack(in, top, out, info, error) : xtc::pack(in, out, top, precision, force, info, error);
	if(!ok)
	{
		fprintf(stderr, "xtctool> Error: %s\n", error.c_str());
		return 1;
	}
	printf("xtctool> %d models of %d atoms\n", info.frames, info.atoms);
	if(is_xtc(in))
	{
		printf("xtctool> Multi-model PDB: %s\n", out.c_str());
		return 0;
	}
	double before = megabytes(in), after = megabytes(out) + megabytes(top);
	printf("xtctool> Trajectory: %s\nxtctool> Topology:   %s\n", out.c_str(), top.c_str());
	printf("xtctool> %.2f MB -> %.2f MB (%.1f times smaller)\n", before, after, after > 0 ? before/after : 0.0);
	if(info.text_changes == 0)
		printf("xtctool> Checked: the original PDB can be restored byte by byte\n");
	else if(info.text_changes == info.zero_signs)
		printf("xtctool> Checked: the original PDB can be restored, except that \"-0.000\" becomes \"0.000\" in %ld lines\n",
				info.zero_signs);
	else
		printf("xtctool> Checked: %ld lines will not be restored identically; largest coordinate error %.4f A\n",
				info.text_changes, info.max_error);
	return 0;
}
