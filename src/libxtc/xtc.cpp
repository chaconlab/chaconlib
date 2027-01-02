// Multi-model PDB files <-> GROMACS .xtc trajectories. See include/xtc.h
#include <libxtc/include/xtc.h>
#include <xdrfile.h>
extern "C" int xdrfile_flush(XDRFILE *f); // xdrfile_slack.c

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <vector>

namespace
{

typedef std::vector<std::string> Lines;

const int XTC_MAGIC = 1995;
const int XTC_MAGIC_LARGE = 2023; // GROMACS 2023, more than 298 million atoms

bool starts(const std::string &s, const char *with) { return s.compare(0, strlen(with), with) == 0; }
bool is_atom(const std::string &s) { return starts(s, "ATOM  ") || starts(s, "HETATM"); }
bool is_model(const std::string &s) { return starts(s, "MODEL") && (s.size() == 5 || s[5] == ' '); }
bool is_blank(const std::string &s) { return s.find_first_not_of(" \r") == std::string::npos; }
std::string str(long n) { char b[32]; snprintf(b, sizeof(b), "%ld", n); return b; }

// Text file read by lines
class Reader
{
public:
	long number;  // of the last line read, from 1
	bool no_eol;  // the last line of the file has no end of line
	Reader(const std::string &name) : number(0), no_eol(false), f(fopen(name.c_str(), "rb")), buf(NULL), cap(0) {}
	~Reader() { if(f) fclose(f); free(buf); }
	bool is_open() const { return f != NULL; }
	bool get(std::string &line)
	{
		ssize_t n = getline(&buf, &cap, f);
		if(n < 0)
			return false;
		no_eol = (buf[n-1] != '\n');
		line.assign(buf, no_eol ? n : n-1);
		number++;
		return true;
	}
private:
	Reader(const Reader &);
	FILE *f;
	char *buf;
	size_t cap;
};

// One model at a time of a PDB file
struct Models
{
	Reader in;
	Lines head;       // lines before the first model
	Lines body;       // the model, MODEL and ENDMDL included
	Lines tail;       // lines after the model
	long first_line;  // line number of body[0]
	bool has_models;  // the file has MODEL lines

	Models(const std::string &name) : in(name), first_line(1), has_models(false), pending(false) {}

	// Returns 1: model read, 0: no more, -1: error
	int next(std::string &error)
	{
		std::string line;
		body.clear();
		if(!pending)
		{
			if(has_models || in.number > 0)
				return 0;
			// Start of the file, up to the first MODEL or to the end if there is none
			bool ended = false;
			while(in.get(line))
			{
				if(is_model(line))
				{
					for(size_t i=0; i<head.size(); i++)
						if(is_atom(head[i]))
							return fail(error, "atoms before the first MODEL");
					has_models = pending = true;
					model_line = line;
					break;
				}
				if(is_atom(line) && ended)
					return fail(error, "several structures without MODEL lines");
				if(starts(line, "END"))
					ended = true;
				head.push_back(line);
			}
			if(!has_models)
			{
				body.swap(head);
				return body.empty() ? 0 : 1;
			}
		}
		first_line = in.number;
		body.push_back(model_line);
		pending = false;
		tail.clear();
		bool closed = false;
		while(in.get(line))
		{
			if(is_model(line))
			{
				if(!closed)
					return fail(error, "MODEL without ENDMDL before it");
				pending = true;
				model_line = line;
				break;
			}
			if(closed && is_atom(line))
				return fail(error, "atoms between ENDMDL and MODEL");
			if(closed)
				tail.push_back(line);
			else
				body.push_back(line);
			if(starts(line, "ENDMDL"))
				closed = true;
		}
		if(!closed)
			return fail(error, "the last model has no ENDMDL, the file looks truncated");
		return 1;
	}

private:
	bool pending;
	std::string model_line;
	int fail(std::string &error, const char *what)
	{
		error = std::string(what) + " (line " + str(in.number) + ")";
		return -1;
	}
};

// Position of the number of a MODEL line. Returns false if it has none
bool model_number(const std::string &line, size_t &pos, size_t &len, int &n)
{
	pos = line.find_first_not_of(' ', 5);
	if(pos == std::string::npos)
		return false;
	size_t sign = (line[pos] == '-') ? 1 : 0; // imove numbers them from negative to positive
	len = sign + strspn(line.c_str()+pos+sign, "0123456789");
	if(len == sign || len > 9)
		return false;
	n = atoi(line.substr(pos, len).c_str());
	return true;
}

// Returns the MODEL line with its serial replaced by n, right-justified so that it ends at the same
// column (the line is returned unchanged if it has no number).
std::string set_model_number(const std::string &line, int n)
{
	size_t pos, len;
	int old;
	if(!model_number(line, pos, len, old))
		return line;
	// Right-justified at the same column
	std::string num = str(n), out = line;
	size_t end = pos + len;
	size_t start = (end >= 6 + num.size()) ? end - num.size() : 6;
	out.replace(5, end-5, std::string(start-5, ' ') + num);
	return out;
}

// Reads x, y and z [A] from the fixed PDB columns 31-54 of an ATOM/HETATM line; false if a field is
// missing, not a number or out of range.
bool get_coords(const std::string &line, double *x)
{
	if(line.size() < 54)
		return false;
	for(int m=0; m<3; m++)
	{
		char field[9], *end;
		memcpy(field, line.c_str()+30+8*m, 8);
		field[8] = '\0';
		x[m] = strtod(field, &end);
		if(end == field || end[strspn(end, " ")] != '\0' || !(fabs(x[m]) < 1e5))
			return false;
	}
	return true;
}

// Puts coordinates [nm] in an atom line. Returns false if they do not fit
bool set_coords(std::string &line, const float *x)
{
	char field[64];
	for(int m=0; m<3; m++)
	{
		double a = floor(fabs((double) x[m])*10000.0 + 0.5)/1000.0;
		if(x[m] < 0 && a > 0)
			a = -a;
		if(!(fabs(a) < 1e5) || snprintf(field, sizeof(field), "%8.3f", a) != 8)
			return false;
		line.replace(30+8*m, 8, field);
	}
	return true;
}

// Big-endian integer of an .xtc
bool read_int(FILE *f, int &n)
{
	unsigned char b[4];
	if(fread(b, 1, 4, f) != 4)
		return false;
	n = (int)((unsigned) b[0] << 24 | (unsigned) b[1] << 16 | (unsigned) b[2] << 8 | b[3]);
	return true;
}

// Checks the structure of an .xtc, without the coordinates: xdrfile trusts the sizes
// it reads, and a damaged file would make it read or write out of its arrays.
bool check_xtc(const std::string &name, int atoms, std::string &error)
{
	FILE *f = fopen(name.c_str(), "rb");
	if(f == NULL)
	{
		error = "unable to open " + name;
		return false;
	}
	fseeko(f, 0, SEEK_END);
	off_t size = ftello(f), pos = 0;
	int frame = 0;
	const char *what = (size == 0) ? "it is empty" : NULL;
	while(what == NULL && pos < size)
	{
		int magic, n, n2, v[9]; // v: precision, minimum (3), maximum (3), index of the small size, bytes
		frame++;
		fseeko(f, pos, SEEK_SET);
		if(!read_int(f, magic) || !read_int(f, n))
			what = "truncated";
		else if(magic == XTC_MAGIC_LARGE)
			what = "the variant of GROMACS 2023 for very large systems is not supported";
		else if(magic != XTC_MAGIC)
			what = "not an .xtc file, or a damaged one";
		else if(n != atoms)
		{
			error = name + " has " + str(n) + " atoms and the PDB " + str(atoms);
			fclose(f);
			return false;
		}
		else if(fseeko(f, pos + 52, SEEK_SET) != 0 || !read_int(f, n2))
			what = "truncated";
		else if(n2 != n)
			what = "damaged";
		else if(n <= 9)
			pos += 56 + 12*n;
		else
		{
			for(int i=0; i<9 && what == NULL; i++)
				if(!read_int(f, v[i]))
					what = "truncated";
			if(what != NULL)
				break;
			for(int i=1; i<4; i++)
				if((long long) v[i+3] - v[i] < 0 || (long long) v[i+3] - v[i] >= 2147483647LL)
					what = "damaged";
			if(v[7] < 9 || v[7] > 72 || v[8] <= 0 || v[8] > 14.0*n)
				what = "damaged";
			pos += 92 + ((off_t) v[8] + 3)/4*4;
		}
		if(what == NULL && pos > size)
			what = "truncated";
	}
	fclose(f);
	if(what != NULL)
		error = name + (frame > 0 ? ", frame " + str(frame) : std::string()) + ": " + what;
	return what == NULL;
}

struct Trajectory
{
	XDRFILE *f;
	Trajectory(const std::string &name, const char *mode) : f(xdrfile_open(name.c_str(), mode)) {}
	~Trajectory() { close(); }
	bool close()
	{
		bool ok = (f == NULL || xdrfile_close(f) == 0);
		f = NULL;
		return ok;
	}
	bool write(int step, std::vector<float> &x, float precision)
	{
		int magic = XTC_MAGIC, atoms = x.size()/3;
		float time = step, box[9] = {0,0,0,0,0,0,0,0,0};
		return xdrfile_write_int(&magic,1,f) == 1 && xdrfile_write_int(&atoms,1,f) == 1 &&
				xdrfile_write_int(&step,1,f) == 1 && xdrfile_write_float(&time,1,f) == 1 &&
				xdrfile_write_float(box,9,f) == 9 &&
				xdrfile_compress_coord_float(&x[0],atoms,precision,f) == atoms;
	}
	// Returns 1: frame read, 0: end of the file, -1: error. Every frame must have x.size()/3 atoms
	int read(int &step, std::vector<float> &x, std::string &error)
	{
		int magic, atoms, expected = x.size()/3;
		float time, box[9], precision;
		if(xdrfile_read_int(&magic,1,f) != 1)
			return 0;
		if(magic != XTC_MAGIC)
			error = "not an .xtc file, or a damaged one";
		else if(xdrfile_read_int(&atoms,1,f) != 1 || xdrfile_read_int(&step,1,f) != 1 ||
				xdrfile_read_float(&time,1,f) != 1 || xdrfile_read_float(box,9,f) != 9)
			error = "the .xtc file is truncated";
		else if(atoms != expected)
			error = "the .xtc file has " + str(atoms) + " atoms and the PDB " + str(expected);
		else
		{
			buffer.resize(x.size() + 64); // a damaged frame can write past its last atom
			if(xdrfile_decompress_coord_float(&buffer[0],&atoms,&precision,f) == expected)
			{
				x.assign(buffer.begin(), buffer.begin() + x.size());
				return 1;
			}
			error = "the .xtc file is truncated or damaged";
		}
		return -1;
	}
private:
	std::vector<float> buffer;
	Trajectory(const Trajectory &);
};

// File written under a provisional name, and deleted unless commit() is called
struct Output
{
	std::string name, part;
	Output(const std::string &n) : name(n), part(n + ".part") {}
	~Output() { if(!part.empty()) remove(part.c_str()); }
	bool commit()
	{
		if(rename(part.c_str(), name.c_str()) != 0)
			return false;
		part.clear();
		return true;
	}
private:
	Output(const Output &);
};

// Writes the lines to f, each followed by a newline.
void write_lines(FILE *f, const Lines &lines)
{
	for(size_t i=0; i<lines.size(); i++)
	{
		fwrite(lines[i].data(), 1, lines[i].size(), f);
		fputc('\n', f);
	}
}

bool close_file(FILE *f)
{
	bool ok = !ferror(f);
	return fclose(f) == 0 && ok;
}

// The lines of a model with other coordinates and number
bool fill_model(const Lines &model, const std::vector<float> &x, int number, Lines &out, std::string &error)
{
	size_t atom = 0;
	out = model;
	for(size_t i=0; i<out.size(); i++)
		if(is_atom(out[i]))
		{
			if(!set_coords(out[i], &x[3*atom]))
			{
				error = "the coordinates of atom " + str(atom+1) + " do not fit in a PDB file";
				return false;
			}
			atom++;
		}
		else if(is_model(out[i]))
			out[i] = set_model_number(out[i], number);
	return true;
}

// Whether two lines are the same except for the coordinates or the model number
bool same_line(const std::string &a, const std::string &b)
{
	if(is_atom(a) && is_atom(b))
		return a.size() == b.size() && a.size() >= 54 &&
				a.compare(0, 30, b, 0, 30) == 0 && a.compare(54, std::string::npos, b, 54, std::string::npos) == 0;
	if(is_model(a) && is_model(b))
	{
		// The column of the number may change: unpack() puts it where the first model has it
		size_t pa, la, pb, lb;
		int n;
		if(model_number(a, pa, la, n) && model_number(b, pb, lb, n))
			return a.compare(pa+la, std::string::npos, b, pb+lb, std::string::npos) == 0;
	}
	return a == b;
}

// Whether b is a, with "-0.000" written as " 0.000"
bool same_but_zero_sign(std::string a, const std::string &b)
{
	if(!is_atom(a) || a.size() < 54)
		return false;
	for(int m=0; m<3; m++)
		if(a.compare(30+8*m, 8, "  -0.000") == 0)
			a[32+8*m] = ' ';
	return a == b;
}

// Collects the coordinates of every atom line of the current model, converted to nm (the XTC unit);
// false, with a message, at the first line that has none.
bool model_coords(const Models &m, std::vector<float> &x, std::string &error)
{
	x.clear();
	for(size_t i=0; i<m.body.size(); i++)
		if(is_atom(m.body[i]))
		{
			double a[3];
			if(!get_coords(m.body[i], a))
			{
				error = "no valid coordinates in line " + str(m.first_line + i);
				return false;
			}
			for(int k=0; k<3; k++)
				x.push_back((float)(a[k]/10.0)); // nm
		}
	return true;
}

// The step of a model: its number, or its position if it has none
int model_step(const Models &m, int position)
{
	size_t pos, len;
	int n;
	return (m.has_models && model_number(m.body[0], pos, len, n)) ? n : position;
}

} // namespace

namespace xtc
{

// Compresses a multi-model PDB into an XTC trajectory plus a topology PDB (the first model and the
// non-coordinate lines), checking that every model has the same atoms and that the PDB can be
// rebuilt from both files; info reports atoms, frames and the largest rounding error.
bool pack(const std::string &pdb, const std::string &xtc, const std::string &top,
          float precision, bool force, Info &info, std::string &error)
{
	Output out_xtc(xtc), out_top(top);
	Lines model, head, tail;
	std::vector<float> x;
	info.atoms = info.frames = 0;
	info.max_error = 0.0;
	info.text_changes = info.zero_signs = 0;
	if(!(precision > 0))
	{
		error = "the precision must be positive";
		return false;
	}

	{
		Models in(pdb);
		if(!in.in.is_open())
		{
			error = "unable to open " + pdb;
			return false;
		}
		Trajectory traj(out_xtc.part, "w");
		if(traj.f == NULL)
		{
			error = "unable to write " + out_xtc.part;
			return false;
		}
		int status;
		while((status = in.next(error)) == 1)
		{
			std::string where = pdb + ", model " + str(info.frames+1) + ": ";
			if(!model_coords(in, x, error))
			{
				error = where + error;
				return false;
			}
			if(info.frames == 0)
			{
				model = in.body;
				head = in.head;
				info.atoms = x.size()/3;
				if(info.atoms == 0)
				{
					error = where + "no atoms";
					return false;
				}
			}
			else
			{
				if(x.size() != 3*(size_t)info.atoms)
				{
					error = where + str(x.size()/3) + " atoms, and the first model has " + str(info.atoms);
					return false;
				}
				for(size_t i=0; !force && i<in.body.size(); i++)
					if(i >= model.size() || !same_line(in.body[i], model[i]))
					{
						error = where + "line " + str(in.first_line+i) + " differs from the first model in more than the coordinates:\n  " +
								in.body[i] + "\n  " + (i < model.size() ? model[i] : "");
						return false;
					}
				if(!force && in.body.size() != model.size())
				{
					error = where + "it has fewer lines than the first model";
					return false;
				}
			}
			if(!tail.empty() && !force)
				for(size_t i=0; i<tail.size(); i++)
					if(!is_blank(tail[i]))
					{
						error = where + "there are other lines before it, after the previous ENDMDL:\n  " + tail[i];
						return false;
					}
			tail = in.tail;
			if(!traj.write(model_step(in, info.frames+1), x, precision))
			{
				error = where + "unable to write it in " + out_xtc.part + " (disk full, or coordinates too large for this precision)";
				return false;
			}
			info.frames++;
		}
		if(status < 0)
		{
			error = pdb + ": " + error;
			return false;
		}
		if(info.frames == 0)
		{
			error = pdb + " is empty";
			return false;
		}
		if(!traj.close())
		{
			error = "unable to write " + out_xtc.part;
			return false;
		}
	}

	FILE *f = fopen(out_top.part.c_str(), "wb");
	if(f == NULL)
	{
		error = "unable to write " + out_top.part;
		return false;
	}
	write_lines(f, head);
	write_lines(f, model);
	write_lines(f, tail);
	if(!close_file(f))
	{
		error = "unable to write " + out_top.part;
		return false;
	}

	// Reads the .xtc and compares it with the PDB
	{
		Models in(pdb);
		Trajectory traj(out_xtc.part, "r");
		std::vector<float> y(3*(size_t)info.atoms);
		Lines lines;
		int step, frames = 0;
		while(traj.f != NULL && in.next(error) == 1)
		{
			if(!model_coords(in, x, error) || x.size() != y.size() || traj.read(step, y, error) != 1)
				break;
			if(!fill_model(model, y, step, lines, error))
				break;
			size_t n = in.body.size() > lines.size() ? in.body.size() : lines.size();
			for(size_t i=0; i<n; i++)
				if(i >= in.body.size() || i >= lines.size() || in.body[i] != lines[i])
				{
					info.text_changes++;
					if(i < in.body.size() && i < lines.size() && same_but_zero_sign(in.body[i], lines[i]))
						info.zero_signs++;
				}
			size_t atom = 0;
			for(size_t i=0; i<in.body.size(); i++)
				if(is_atom(in.body[i]))
				{
					double a[3];
					get_coords(in.body[i], a);
					for(int k=0; k<3; k++)
					{
						// As unpack() writes it, with three decimals
						double err = fabs(a[k] - floor(y[3*atom+k]*10000.0 + 0.5)/1000.0);
						if(err > info.max_error)
							info.max_error = err;
					}
					atom++;
				}
			frames++;
			if(frames < info.frames) // blank lines between models are not kept
				info.text_changes += in.tail.size();
		}
		if(in.in.no_eol)
			info.text_changes++;
		// Half a unit of the .xtc, and another half of the last decimal of the PDB
		double allowed = 5.0/precision + 0.0005 + 1e-6;
		if(precision == PDB_PRECISION)
			allowed = 1e-6;
		if(frames != info.frames || traj.read(step, y, error) != 0 || info.max_error > allowed)
		{
			char b[200];
			snprintf(b, sizeof(b), "the .xtc does not reproduce %s: %d of %d models read back, largest error %g A. ",
					"the PDB", frames, info.frames, info.max_error);
			error = b + error;
			if(info.max_error > allowed)
				error += "The single precision of the format loses the third decimal beyond 4000 A; a lower precision (1000) works";
			return false;
		}
	}

	if(!out_top.commit() || !out_xtc.commit())
	{
		error = "unable to write " + top + " and " + xtc;
		return false;
	}
	return true;
}

// Rebuilds the multi-model PDB from an XTC trajectory and the topology written by pack(): the
// topology gives every line, and each frame its coordinates.
bool unpack(const std::string &xtc, const std::string &top, const std::string &pdb,
            Info &info, std::string &error)
{
	info.atoms = info.frames = 0;
	info.max_error = 0.0;
	info.text_changes = info.zero_signs = 0;

	Models in(top);
	if(!in.in.is_open())
	{
		error = "unable to open " + top;
		return false;
	}
	std::vector<float> x;
	int status = in.next(error);
	if(status != 1 || !model_coords(in, x, error))
	{
		error = top + ": " + (status == 0 ? "empty file" : error);
		return false;
	}
	info.atoms = x.size()/3;
	if(info.atoms == 0)
	{
		error = top + ": no atoms";
		return false;
	}

	// A PDB without MODEL lines: only its atoms and TERs are repeated
	Lines model = in.body, head = in.head, tail = in.tail, lines;
	if(!in.has_models)
	{
		model.assign(1, "MODEL        1");
		for(size_t i=0; i<in.body.size(); i++)
			if(is_atom(in.body[i]) || starts(in.body[i], "TER"))
				model.push_back(in.body[i]);
		model.push_back("ENDMDL");
	}

	if(!check_xtc(xtc, info.atoms, error))
		return false;
	Trajectory traj(xtc, "r");
	if(traj.f == NULL)
	{
		error = "unable to open " + xtc;
		return false;
	}
	Output out(pdb);
	FILE *f = fopen(out.part.c_str(), "wb");
	if(f == NULL)
	{
		error = "unable to write " + out.part;
		return false;
	}
	write_lines(f, head);
	int step;
	while((status = traj.read(step, x, error)) == 1)
	{
		info.frames++;
		if(!fill_model(model, x, in.has_models ? step : info.frames, lines, error))
		{
			status = -1;
			break;
		}
		write_lines(f, lines);
	}
	write_lines(f, tail);
	bool written = close_file(f);
	if(status < 0)
	{
		error = xtc + ", frame " + str(info.frames+1) + ": " + error;
		return false;
	}
	if(info.frames == 0)
	{
		error = xtc + " has no frames";
		return false;
	}
	if(!written || !out.commit())
	{
		error = "unable to write " + pdb;
		return false;
	}
	return true;
}

static bool ends(const std::string &s, const char *end)
{
	size_t n = strlen(end);
	return s.size() > n && s.compare(s.size()-n, n, end) == 0;
}

bool is_xtc(const std::string &name)
{
	return ends(name, ".xtc");
}

std::string xtc_name(const std::string &name)
{
	if(is_xtc(name))
		return name;
	return (ends(name, ".pdb") ? name.substr(0, name.size()-4) : name) + ".xtc";
}

std::string top_name(const std::string &xtc)
{
	return (is_xtc(xtc) ? xtc.substr(0, xtc.size()-4) : xtc) + "_top.pdb";
}

bool same_file(const std::string &a, const std::string &b)
{
	struct stat s, t;
	return a == b || (stat(a.c_str(), &s) == 0 && stat(b.c_str(), &t) == 0 && s.st_dev == t.st_dev && s.st_ino == t.st_ino);
}

Writer::Writer() : file(NULL), size(0), count(0), warned(false) {}

Writer::~Writer()
{
	close();
}

bool Writer::fail(const std::string &why)
{
	if(message.empty())
		message = why;
	return false;
}

// Starts a new XTC file for writing, closing any open one and resetting the frame counters; false,
// with message set, if it cannot be created.
bool Writer::open(const std::string &xtc)
{
	close();
	name = xtc;
	message.clear();
	size = 0;
	count = 0;
	warned = false;
	file = new Trajectory(xtc, "w");
	if(((Trajectory *) file)->f == NULL)
	{
		close();
		return fail("unable to write " + xtc);
	}
	return true;
}

bool Writer::check_topology(const std::vector<double> &x)
{
	const std::string top = top_name(name);
	std::string why;
	std::vector<float> y;
	Models in(top);
	if(!in.in.is_open() || in.next(why) != 1 || !model_coords(in, y, why))
		return fail("unable to write " + top);
	bool same = (x.size() == y.size());
	for(size_t i=0; i<x.size() && same; i++)
		same = fabs(x[i] - 10.0*y[i]) < 0.002 + 1e-6*fabs(x[i]);
	return same || fail("the atoms of " + top + " are not those of the trajectory");
}

bool Writer::add(int step, const std::vector<double> &x)
{
	if(file == NULL || !message.empty())
		return fail("the file is not open");
	if(x.empty())
		return fail("no atoms");
	if(count == 0)
		size = x.size();
	else if(x.size() != size)
		return fail("frame " + str(count+1) + " has " + str(x.size()/3) + " atoms and the first one " + str(size/3));
	nm.resize(size);
	for(size_t i=0; i<size; i++)
	{
		double k = rint(x[i]*1000.0); // as "%.3f" in a PDB
		if(!(fabs(k) < 1e8))
			return fail("coordinate out of range in frame " + str(count+1));
		if(fabs(k) > 4e6 && !warned)
		{
			warned = true;
			fprintf(stderr, "%s: Warning: beyond 4000 A the single precision of the .xtc loses the third decimal\n", name.c_str());
		}
		nm[i] = (float)(k/10000.0);
	}
	Trajectory *t = (Trajectory *) file;
	if(!t->write(step, nm, PDB_PRECISION) || xdrfile_flush(t->f) != 0)
		return fail("unable to write frame " + str(count+1) + " in " + name);
	count++;
	return true;
}

bool Writer::close()
{
	if(file != NULL)
	{
		if(!((Trajectory *) file)->close())
			fail("unable to write " + name);
		delete (Trajectory *) file;
		file = NULL;
	}
	return message.empty();
}

} // namespace xtc
