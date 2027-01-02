/*************************************************************************
 *                     LIBRARY: libstructio                              *
 *************************************************************************
 * Structure-file input for libpdb that needs gemmi (third_party/gemmi):  *
 * mmCIF files and gzip-compressed files. libpdb includes only this       *
 * header, which has no gemmi types and needs no C++ standard beyond      *
 * C++98, so libpdb keeps the flags of each program that builds it.       *
 *************************************************************************/
#ifndef CHACON_STRUCTIO_H
#define CHACON_STRUCTIO_H

#include <string>
#include <vector>

namespace structio
{

// One record of the stream libpdb's PDB reader consumes, in file order.
enum RecordKind
{
	RECORD_ATOM,  // ATOM or HETATM (see hetatm)
	RECORD_TER,   // end of the polymer part of a chain, where a PDB file has TER
	RECORD_MODEL  // start of a model, emitted only when the file has more than one
};

// The fields of an ATOM/HETATM line, laid out as the PDB format has them.
struct Record
{
	int kind;            // RecordKind
	bool hetatm;         // HETATM (group_PDB) rather than ATOM
	int serial;          // atom serial number, as the PDB file of the entry has it:
	                     // counted from 1 in each model, one number taken by each TER
	                     // (_atom_site.id has no such gaps, so it is not used)
	char atom_name[5];   // columns 13-16: PDB-aligned, space-padded to 4
	char alt_loc;        // column 17, ' ' when none
	char res_name[4];    // columns 18-20: right-justified to 3
	char chain;          // column 22
	int res_no;          // columns 23-26
	char insert_code;    // column 27, ' ' when none
	double x, y, z;      // coordinates as written in the file
	double occ, tfac;    // occupancy and B-factor
};

// Reads the atoms of the first data block of an mmCIF file (gzip-compressed
// when the name ends in .gz) into records, in the order of _atom_site. Author
// fields are used (auth_atom_id, auth_comp_id, auth_asym_id, auth_seq_id), as a
// PDB file has them, falling back to the label_ ones. TER records follow the
// last polymer residue of each chain, where the PDB writer of gemmi and the
// wwPDB put them. Values a PDB line cannot hold are reported: a residue name
// longer than 3 characters or an atom name longer than 4 are cut, with one
// message each in warnings; a chain ID longer than one character is an error,
// because cutting it could merge two chains.
// Returns false, with a message in error, when the file cannot be read.
bool read_mmcif(const char *path, std::vector<Record> &records,
                std::vector<std::string> &warnings, std::string &error);

// Reads a whole file into text, uncompressing it when the name ends in .gz.
// Returns false, with a message in error, when it cannot.
bool read_text(const char *path, std::string &text, std::string &error);

} // namespace structio

#endif
