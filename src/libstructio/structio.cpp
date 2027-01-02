/*************************************************************************
 *                     LIBRARY: libstructio                              *
 *************************************************************************
 * mmCIF and gzip input for libpdb, on top of gemmi. See structio.h.      *
 *************************************************************************/
#include "structio.h"

#include <gemmi/cifdoc.hpp>
#include <gemmi/gz.hpp>
#include <gemmi/numb.hpp>
#include <gemmi/read_cif.hpp>

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>

namespace structio
{

namespace
{

// The element symbol, upper case, from type_symbol; without one, the first
// letter of the atom name, as a PDB reader would guess it.
std::string element_of(const std::string &type_symbol, const std::string &name)
{
	std::string el;
	for (size_t i = 0; i < type_symbol.size(); i++)
		if (std::isalpha((unsigned char) type_symbol[i]))
			el += (char) std::toupper((unsigned char) type_symbol[i]);
	if (el.empty())
		for (size_t i = 0; i < name.size(); i++)
			if (std::isalpha((unsigned char) name[i]))
			{
				el += (char) std::toupper((unsigned char) name[i]);
				break;
			}
	return el;
}

// Columns 13-16 of a PDB line: the same rule as gemmi::Atom::padded_name(),
// used by gemmi's PDB writer and by the wwPDB. A name shorter than 4 whose
// element has one letter, and which starts with that letter (or is a
// hydrogen starting with H), begins in column 14.
void pdb_atom_name(const std::string &name, const std::string &el, char out[5])
{
	std::string s;
	char first = name.empty() ? ' ' : (char) std::toupper((unsigned char) name[0]);
	bool hydrogen = (el == "H" || el == "D");
	if (el.size() == 1 && (el[0] == first || (hydrogen && first == 'H')) && name.size() < 4)
		s += ' ';
	s += name;
	s.resize(4, ' ');
	std::memcpy(out, s.data(), 4);
	out[4] = '\0';
}

// Columns 18-20: right-justified in 3 ("%3.3s").
void pdb_res_name(const std::string &name, char out[4])
{
	std::string s = name.substr(0, 3);
	s.insert(0, 3 - s.size(), ' ');
	std::memcpy(out, s.data(), 3);
	out[3] = '\0';
}

char one_char(const std::string &value)
{
	return gemmi::cif::is_null(value) ? ' ' : gemmi::cif::as_string(value)[0];
}

// Parses an mmCIF integer value; false for '.', '?' or text that is not an integer.
bool int_value(const std::string &value, int &out)
{
	if (gemmi::cif::is_null(value))
		return false;
	std::string s = gemmi::cif::as_string(value);
	char *end = NULL;
	long v = std::strtol(s.c_str(), &end, 10);
	if (end == s.c_str() || *end != '\0')
		return false;
	out = (int) v;
	return true;
}

} // anonymous namespace

bool read_text(const char *path, std::string &text, std::string &error)
{
	try
	{
		gemmi::MaybeGzipped input(path);
		if (input.is_compressed())
		{
			gemmi::CharArray buf = input.uncompress_into_buffer();
			text.assign(buf.data(), buf.size());
			return true;
		}
		FILE *f = std::fopen(path, "rb");
		if (f == NULL)
		{
			error = std::string("cannot open ") + path;
			return false;
		}
		text.clear();
		char chunk[65536];
		size_t n;
		while ((n = std::fread(chunk, 1, sizeof chunk, f)) > 0)
			text.append(chunk, n);
		std::fclose(f);
		return true;
	}
	catch (std::exception &e)
	{
		error = e.what();
		return false;
	}
}

// Reads the atom_site loop of an mmCIF file (plain or gzip) into PDB-like records, with MODEL
// records when there are several models and TER after the polymer part of each chain; warnings
// collect names too long for the PDB columns.
bool read_mmcif(const char *path, std::vector<Record> &records,
                std::vector<std::string> &warnings, std::string &error)
{
	records.clear();
	warnings.clear();
	try
	{
		gemmi::cif::Document doc = gemmi::read_cif_gz(path);
		if (doc.blocks.empty())
		{
			error = std::string(path) + ": no data block";
			return false;
		}
		gemmi::cif::Block &block = doc.blocks[0];

		// Entity types, for the TER records: "polymer", "non-polymer", "water", ...
		std::map<std::string, std::string> entity_type;
		gemmi::cif::Table ent = block.find("_entity.", {"id", "type"});
		for (size_t i = 0; i < ent.length(); i++)
			entity_type[ent[i].str(0)] = ent[i].str(1);

		// gemmi's find() needs a required tag first: the coordinates come first.
		enum { kX, kY, kZ, kGroup, kId, kAuthAtom, kLabelAtom, kAlt, kAuthComp,
		       kLabelComp, kAuthAsym, kLabelAsym, kAuthSeq, kLabelSeq, kIns,
		       kOcc, kB, kElement, kModel, kEntity };
		gemmi::cif::Table tab = block.find("_atom_site.", {
			"Cartn_x", "Cartn_y", "Cartn_z",
			"?group_PDB", "?id", "?auth_atom_id", "?label_atom_id", "?label_alt_id",
			"?auth_comp_id", "?label_comp_id", "?auth_asym_id", "?label_asym_id",
			"?auth_seq_id", "?label_seq_id", "?pdbx_PDB_ins_code",
			"?occupancy", "?B_iso_or_equiv",
			"?type_symbol", "?pdbx_PDB_model_num", "?label_entity_id"});
		if (!tab.ok())
		{
			error = std::string(path) + ": no _atom_site coordinates (is it an mmCIF file?)";
			return false;
		}
		const size_t n = tab.length();

		// More than one model: MODEL records, as in a PDB file of the same entry.
		std::set<std::string> models;
		if (tab.has_column(kModel))
			for (size_t i = 0; i < n; i++)
				models.insert(tab[i][kModel]);
		const bool multi_model = models.size() > 1;

		std::set<std::string> long_res, long_atom;
		int serial = 0; // as a PDB file numbers atoms: from 1 per model, one number per TER
		std::string prev_model;
		bool prev_polymer = false, have_prev = false;
		std::string prev_chain;
		for (size_t i = 0; i < n; i++)
		{
			gemmi::cif::Table::Row row = tab[i];
			std::string model = row.has(kModel) ? row[kModel] : std::string("1");
			// Chain: auth_asym_id as written; an empty or null one is the blank
			// chain of a PDB file (column 22 empty). label_asym_id only when the
			// file has no auth_asym_id column.
			std::string chain = row.has(kAuthAsym) ? (row.has2(kAuthAsym) ? row.str(kAuthAsym) : std::string())
			                  : row.has2(kLabelAsym) ? row.str(kLabelAsym) : std::string();
			if (chain.empty())
				chain = " ";
			std::string ent_id = row.has2(kEntity) ? row.str(kEntity) : std::string();
			bool het = row.has(kGroup) && gemmi::cif::as_string(row[kGroup]) == "HETATM";
			bool polymer;
			std::map<std::string, std::string>::const_iterator et = entity_type.find(ent_id);
			if (et != entity_type.end())
				polymer = (et->second == "polymer");
			else
				polymer = !het; // no _entity: ATOM records are the polymer

			// TER after the polymer part of the previous chain.
			if (have_prev && prev_polymer &&
			    (model != prev_model || chain != prev_chain || !polymer))
			{
				Record t = Record();
				t.kind = RECORD_TER;
				records.push_back(t);
				serial++;
			}
			if (!have_prev || model != prev_model)
				serial = 0;
			if (multi_model && (!have_prev || model != prev_model))
			{
				Record m = Record();
				m.kind = RECORD_MODEL;
				records.push_back(m);
			}

			if (chain.size() != 1)
			{
				error = std::string(path) + ": chain ID '" + chain + "' has " +
				        (chain.empty() ? "no characters" : "more than one character") +
				        "; libpdb supports one-character chain IDs only";
				return false;
			}

			Record r = Record();
			r.kind = RECORD_ATOM;
			r.hetatm = het;
			r.serial = ++serial;

			std::string name = row.has2(kAuthAtom) ? row.str(kAuthAtom)
			                 : row.has2(kLabelAtom) ? row.str(kLabelAtom) : std::string();
			if (name.size() > 4 && long_atom.insert(name).second)
				warnings.push_back("atom name '" + name + "' cut to 4 characters");
			std::string el = element_of(row.has2(kElement) ? row.str(kElement) : std::string(), name);
			pdb_atom_name(name.substr(0, 4), el, r.atom_name);

			r.alt_loc = row.has(kAlt) ? one_char(row[kAlt]) : ' ';
			std::string res = row.has2(kAuthComp) ? row.str(kAuthComp)
			                : row.has2(kLabelComp) ? row.str(kLabelComp) : std::string();
			if (res.size() > 3 && long_res.insert(res).second)
				warnings.push_back("residue name '" + res + "' cut to 3 characters");
			pdb_res_name(res, r.res_name);
			r.chain = chain[0];

			bool seq_ok = (row.has2(kAuthSeq) && int_value(row[kAuthSeq], r.res_no)) ||
			              (row.has2(kLabelSeq) && int_value(row[kLabelSeq], r.res_no));
			if (!seq_ok)
			{
				error = std::string(path) + ": atom " + (row.has(kId) ? row[kId] : std::string("?")) +
				        " has no integer residue number";
				return false;
			}
			r.insert_code = row.has(kIns) ? one_char(row[kIns]) : ' ';

			// Coordinates, occupancy and B are parsed to double, as libpdb's PDB
			// reader does with atof(); libpdb then stores them as float.
			r.x = gemmi::cif::as_number(row[kX]);
			r.y = gemmi::cif::as_number(row[kY]);
			r.z = gemmi::cif::as_number(row[kZ]);
			r.occ = row.has2(kOcc) ? gemmi::cif::as_number(row[kOcc]) : 0.0;
			r.tfac = row.has2(kB) ? gemmi::cif::as_number(row[kB]) : 0.0;
			records.push_back(r);

			prev_model = model;
			prev_chain = chain;
			prev_polymer = polymer;
			have_prev = true;
		}
		if (have_prev && prev_polymer)
		{
			Record t = Record();
			t.kind = RECORD_TER;
			records.push_back(t);
		}
		return true;
	}
	catch (std::exception &e)
	{
		error = e.what();
		return false;
	}
}

} // namespace structio
