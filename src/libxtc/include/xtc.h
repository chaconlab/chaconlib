/*************************************************************************
 *                     LIBRARY: libxtc                                   *
 *************************************************************************
 * Multi-model PDB files <-> GROMACS .xtc trajectories.                  *
 *                                                                       *
 * An .xtc file holds only coordinates, so the rest (names, chains,      *
 * occupancies, B-factors, TER, header...) is kept once, in a "topology" *
 * PDB: the multi-PDB itself up to its first model, plus whatever comes  *
 * after the last one. VMD, PyMOL, MDAnalysis and mdtraj read the pair.   *
 * The MODEL numbers are kept as the step numbers of the trajectory.     *
 *************************************************************************/
#ifndef CHACON_XTC_H
#define CHACON_XTC_H

#include <string>

namespace xtc
{

// The coordinates are rounded to 1/precision nm. 10000 is 0.001 A, the
// resolution of a PDB file: nothing is lost. GROMACS itself uses 1000 (0.01 A).
const float PDB_PRECISION = 10000;

struct Info
{
	int atoms, frames;
	double max_error;   // pack: largest coordinate error, in A, read back from the .xtc
	long text_changes;  // pack: lines unpack() would write differently (see pack)
	long zero_signs;    // pack: those of them where only a "-0.000" becomes "0.000"
};

// Writes the .xtc and the topology of a multi-model PDB. Every model must have the
// same lines except for the coordinates; if not it is an error, or with force=true
// the rest is taken from the first model. The .xtc is read back and compared with
// the PDB before the two files get their final names, so on error (false, with a
// message) nothing is left and existing files are not touched.
// info.text_changes: 0 when unpack() gives the same file, byte by byte. Otherwise the
// lines that change: "-0.000", other number formats, lower precision, or force.
bool pack(const std::string &pdb, const std::string &xtc, const std::string &top,
          float precision, bool force, Info &info, std::string &error);

// Writes the multi-model PDB of an .xtc. The topology is that of pack(), or any PDB
// with the same atoms in the same order (an .xtc of another program); if it has no
// MODEL line the models are numbered from 1.
bool unpack(const std::string &xtc, const std::string &top, const std::string &pdb,
            Info &info, std::string &error);

} // namespace xtc

#endif
