/*
 * solutions.cpp
 *
 * Lists of fitting solutions of adpem.
 */

#include <string.h>

#include "libadp/include/adp_solutions.h"

void sort_solutions(float *corr[], int size)
{
	float swap_c[10];
	for ( int i = 0; i < size - 1; i++ )
		for ( int j = i + 1; j < size; j++ )
			if ( corr[0] [j] > corr[0] [i] )
				for ( int p = 0; p < 10; p++ )
				{
					swap_c[p] = corr[p] [i];
					corr[p] [i] = corr[p] [j];
					corr[p] [j] = swap_c[p];
				}
}

// Inserts the new solutions in (10 values each) into out, kept in decreasing order of the first
// value (the score), together with their map name and centre mov; the list holds at most
// max_sizeout-1 entries. Returns the new size.
int select_best_solutions(float *in[],int sizein,char *name ,float *out[],char *names[],Tcoor *centers,Tcoor mov,
		int sizeout, int max_sizeout)
{
	int i, j,k,l;
	bool stop_loop2=false;
	// First time
	if(sizeout==0)
	{

		for(k=0;k<sizein;k++)
		{
			for(l=0;l<10;l++) out[l][k]=in[l][k];

			strcpy(names[k],name);
			centers[k][0]=mov[0];
			centers[k][1]=mov[1];
			centers[k][2]=mov[2];
			sizeout++;
		}

	} else


		// include all the new points
		for(i=0;i<sizein;i++)
		{
			stop_loop2=false;

			// si es menor que el ultimo y hay sitio
			if ((in[0][i]<=out[0][sizeout-1]) && (sizeout<max_sizeout-1)) {
				for(l=0;l<10;l++) out[l][sizeout]=in[l][i];
				strcpy(names[sizeout],name);
				centers[sizeout][0]=mov[0];
				centers[sizeout][1]=mov[1];
				centers[sizeout][2]=mov[2];
				sizeout++;
			}

			else
				for(j=0;j<sizeout && !stop_loop2;j++)
				{
					// si es mayor o igual lo que entra
					if(in[0][i]>=out[0][j])
					{
						if(out[0][j]!=0) {
							for(k=sizeout;k>j;k--)
							{
								for(l=0;l<10;l++) out[l][k]=out[l][k-1];
								strcpy(names[k],names[k-1]);
								centers[k][0]=centers[k-1][0];
								centers[k][1]=centers[k-1][1];
								centers[k][2]=centers[k-1][2];
							}
						}
						for(l=0;l<10;l++) out[l][j]=in[l][i];
						strcpy(names[j],name);
						centers[j][0]=mov[0];
						centers[j][1]=mov[1];
						centers[j][2]=mov[2];
						if (sizeout<max_sizeout-1) sizeout++;
						stop_loop2=true;
					}

				}

		}



	return sizeout;


}
