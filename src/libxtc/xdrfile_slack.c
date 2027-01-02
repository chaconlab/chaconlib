/* third_party/xdrfile/src/xdrfile.c, with some slack in the buffers it allocates.
 * In a damaged file the last run of atoms can go up to ten atoms past the end of the
 * frame, and xdrfile writes them without checking.
 * Also xdrfile_flush(), which the library lacks. */
#include <stdlib.h>

static void *slack_malloc(size_t n)
{
	return calloc(n + 1024, 1);
}

#define malloc slack_malloc
#include "../../third_party/xdrfile/src/xdrfile.c"

int xdrfile_flush(XDRFILE *f);
int xdrfile_flush(XDRFILE *f)
{
	return fflush(f->fp);
}
