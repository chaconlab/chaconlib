// Reads that stop the program when the file is shorter than expected.
//
// A short fread() or a failed fscanf() used to be ignored: the program went on with
// uninitialised or stale values. These helpers read exactly what the format says or exit
// with a message that names what was being read. With a complete file they behave
// exactly like the plain calls. Header only, C++98.
#ifndef CHACON_CHECKED_IO_H_
#define CHACON_CHECKED_IO_H_

#include <stdio.h>
#include <stdlib.h>

namespace chacon {

// fread() of exactly n items of the given size.
inline void read_exact(void *ptr, size_t size, size_t n, FILE *f, const char *what)
{
	size_t got = fread(ptr, size, n, f);
	if (got != n)
	{
		fprintf(stderr, "Error: %s: the file is truncated or unreadable (read %lu of %lu items of %lu bytes)\n",
		        what, (unsigned long)got, (unsigned long)n, (unsigned long)size);
		exit(1);
	}
}

// Checks the return value of an fscanf() that must fill `want` fields.
inline void scan_exact(int got, int want, const char *what)
{
	if (got != want)
	{
		fprintf(stderr, "Error: %s: expected %d value%s, the file has %s\n",
		        what, want, want == 1 ? "" : "s", got < 0 ? "ended" : "something else");
		exit(1);
	}
}

// fgets() of a line that must be there.
inline void gets_exact(char *line, int size, FILE *f, const char *what)
{
	if (!fgets(line, size, f))
	{
		fprintf(stderr, "Error: %s: the file ended early\n", what);
		exit(1);
	}
}

} // namespace chacon

#endif // CHACON_CHECKED_IO_H_
