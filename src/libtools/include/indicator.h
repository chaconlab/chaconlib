/*
 * indicator.h
 *
 * Text progress bar, shared by adpem and the KORP programs. (libenergy has a
 * three-argument variant that writes to stdout and ends in "Finished!".)
 */

#ifndef LIBTOOLS_INDICATOR_H_
#define LIBTOOLS_INDICATOR_H_

#include <stdio.h>
#include <math.h>

/*======================================================================
 *INDICATOR shows at the terminal screen the progression of a number
 *of cycles
 *----------------------------------------------------------------------
 *	INPUT:  - f --> FILE handler for output (fprintf)
 *          - char *pointer TEXT with text which will be in front of bar
 * 			- int INDEX which is the current integer index and will be
 * 		      converted to a percentage from the 100% bar
 *			- int SIZE_LOOP indicating the integer value that corresponds
 *            with a 100% bar
 *          - size_bar --> Size of the bar in characters (40 by default)
 *----------------------------------------------------------------------
 *  OUTPUT: - explicitly VOID
 * 			- output to terminal screen upon execution
 *----------------------------------------------------------------------
 *  REMARK: - in the computational cycles nothing should be calculated
 *            since otherwise the bar representation is interrupted
 *          - uses C++ strings
 *          - SIZE_BAR could be made variable and hence is possible source
 *            of BUGs
 *=====================================================================*/
inline void indicator(FILE *f, const char *text, long index, long size_loop, int size_bar = 40)
{
	int bar;
	float ratio;
	ratio = (float) index/ (float) size_loop;
	bar = (int) floor( ratio * (float) size_bar );

	fprintf(f,"\r%s [",text);

	for(int i=0; i<bar; i++)
		fprintf(f,"=");
	fprintf(f,">");

	for(int i=bar+1; i<size_bar; i++)
		fprintf(f,"-");

	if(bar == size_bar)
		fprintf(f,"] %3.0f%% Finish!\n",ratio*100);
	else
		fprintf(f,"] %3.0f%%",ratio*100);
	fflush(f);
}

inline void indicator(FILE *f, const char *text, int index, int size_loop, int size_bar = 40)
{
	indicator(f, text, (long) index, (long) size_loop, size_bar);
}

#endif
