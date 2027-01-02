// Jose Ramon Lopez-Blanco.
// Pablo Chacon's Structural Bioinformatics Group
// (url: sbg.cib.csic.es)
// (CIB-CSIC)

// ######################################################################################
//
// NMAC related library
// (Deformability)
//
// ######################################################################################

#include <nma.h>
#include <libnma_def.h>

#define TINY 1.0e-20
#define TOL 1.0e-04
#define ROTATE(a,i,j,k,l) g=a[i][j];h=a[k][l];a[i][j]=g-s*(h+g*tau);\
     a[k][l]=h+s*(g-h*tau);


#define ptr_check(p) { \
    if ((p) == NULL) { \
        fprintf(stderr, "Memory allocation failure. Exiting.\n"); \
        exit(1); \
    } \
}



  /* computes eigenvalues and eigenvectors of a real symmetric matrix a */
  /* taken from Numerical Recipes */



/* ================================================================== */
double lnorm( double a11, double a12, double a13, double a22, double a23, double a33 )
{
  /* computes the lambda-norm (i.e., the maximum of the absolute values of
  the eigenvalues) of a 3x3 symmetric matrix a, whose upper triangular part is given as input */

  double mev, temp;
  int nrot;


  double a[4][4], v[4][4], b[4], z[4], d[4];

  a[1] [1] = a11; a[1] [2] = a12; a[1] [3] = a13;
  a[2] [1] = a[1] [2]; a[2] [2] = a22; a[2] [3] = a23;
  a[3] [1] = a[1] [3]; a[3] [2] = a[2] [3]; a[3] [3] = a33;


  /* computes eigenvalues and eigenvectors of a real symmetric matrix a */
  /* taken from Numerical Recipes */

int j, iq, ip, i,n;
double tresh, theta, tau, t, sm, s, h, g, c;


n=3;

for ( ip = 1; ip <= n; ip++ )
{
for ( iq = 1; iq <= n; iq++ ) v[ip] [iq] = 0.0;
v[ip] [ip] = 1.0;
}
for ( ip = 1; ip <= n; ip++ )
{
b[ip] = d[ip] = a[ip] [ip];
z[ip] = 0.0;
}
nrot = 0;
for ( i = 1; i <= 50; i++ )
{
sm = 0.0;
for ( ip = 1; ip <= n - 1; ip++ )
{
 for ( iq = ip + 1; iq <= n; iq++ )
   sm += fabs( a[ip] [iq] );
}
if ( sm == 0.0 )
{
 i=500;
 break;
}
if ( i < 4 )
 tresh = 0.2 * sm / ( n * n );
else
 tresh = 0.0;
for ( ip = 1; ip <= n - 1; ip++ )
{
 for ( iq = ip + 1; iq <= n; iq++ )
 {
   g = 100.0 * fabs( a[ip] [iq] );
   if ( i > 4 && ( float )( fabs( d[ip] ) + g ) == ( float )fabs( d[ip] )
        && ( float )( fabs( d[iq] ) + g ) == ( float )fabs( d[iq] ) )
          a[ip] [iq] = 0.0;
   else if ( fabs( a[ip] [iq] ) > tresh )
   {
     h = d[iq] - d[ip];
     if ( ( float )( fabs( h ) + g ) == ( float )fabs( h ) )
       t = ( a[ip] [iq] ) / h;
     else
     {
       theta = 0.5 * h / ( a[ip] [iq] );
       t = 1.0 / ( fabs( theta ) + sqrt( 1.0 + theta * theta ) );
       if ( theta < 0.0 ) t = -t;
     }
     c = 1.0 / sqrt( 1 + t * t );
     s = t * c;
     tau = s / ( 1.0 + c );
     h = t * a[ip] [iq];
     z[ip] -= h;
     z[iq] += h;
     d[ip] -= h;
     d[iq] += h;
     a[ip] [iq] = 0.0;
     for ( j = 1; j <= ip - 1; j++ )
     {
       ROTATE( a, j, ip, j, iq )
     }
     for ( j = ip + 1; j <= iq - 1; j++ )
     {
       ROTATE( a, ip, j, j, iq )
     }
     for ( j = iq + 1; j <= n; j++ )
     {
       ROTATE( a, ip, j, iq, j )
     }
     for ( j = 1; j <= n; j++ )
     {
       ROTATE( v, j, ip, j, iq )
     }
     ++nrot;
   }
 }
}
for ( ip = 1; ip <= n; ip++ )
{
 b[ip] += z[ip];
 d[ip] = b[ip];
 z[ip] = 0.0;
}
}



  mev = fabs( d[1] );
  if ( ( temp = fabs( d[2] ) ) > mev ) mev = temp;
  if ( ( temp = fabs( d[3] ) ) > mev ) mev = temp;


  return mev;
}




/* ============================================================= */
void lubksb( double * * a, int n, int * indx, double b[] )
{
  /* performs the backsubstitution using the output from ludcmp */
  /* taken from Numerical recipes */

  int i, ii = 0, ip, j;
  double sum;

  for ( i = 1; i <= n; i++ )
  {
    ip = indx[i];
    sum = b[ip];
    b[ip] = b[i];
    if ( ii )
      for ( j = ii; j <= i - 1; j++ ) sum -= a[i] [j] * b[j];
    else if ( sum ) ii = i;
    b[i] = sum;
  }
  for ( i = n; i >= 1; i-- )
  {
    sum = b[i];
    for ( j = i + 1; j <= n; j++ ) sum -= a[i] [j] * b[j];
    b[i] = sum / a[i] [i];
  }
}
/*=================================================================*/
void ludcmp(double **a, int n, int *indx, double *d, double *vv)
{
/* performs the LU decomposition of matrix a */
/* taken from Numerical Recipes */
/* warning ALWAYS DOUBLE */

        int i,imax,j,k;
        double big,dum,temp;
        long double sum, dummy;

        *d=1.0;
        for (i=1;i<=n;i++) {
                big=0.0;
                for (j=1;j<=n;j++)
                        if ((temp=fabs( a[i][j])) > big) big=temp;
                if (big == 0.0) fprintf(stderr,"Singular matrix in routine ludcmp\n");
                vv[i]=1.0/big;
        }
        for (j=1;j<=n;j++) {
                for (i=1;i<j;i++) {
                        sum=a[i][j];
                        for (k=1;k<i;k++) sum = sum -  a[i][k]*a[k][j];
                        a[i][j]=(double) sum;
                }
                big=0.0;
                imax=j; // kept if every row of the column is NaN
                for (i=j;i<=n;i++) {
                        sum=a[i][j];
                        for (k=1;k<j;k++)
                                sum = sum - a[i][k]*a[k][j];
                        a[i][j]=double(sum);
                        if ( (dum=vv[i]*fabsl(sum)) >= big) {
                                big=dum;
                                imax=i;
                        }
                }
                if (j != imax) {
                        for (k=1;k<=n;k++) {
                                dum= a[imax][k];
                                a[imax][k]= a[j][k];
                                a[j][k]=dum;
                        }
                        *d = -(*d);
                        vv[imax]=vv[j];
                }
                indx[j]=imax;
                if (a[j][j] == 0.0 ) a[j][j]=TINY;
                if (j != n) {
                        dummy=1.0/(a[j][j]);
                        for (i=j+1;i<=n;i++) a[i][j] = (double) dummy*a[i][j];
                }
        }

}



/* ======================================================================= */
void hardy( int num_points, double * dist_matrix, double ** a, double ** b, int * indx, double *vv, double dc )
{
	//  computes the matrix for the hardy hyperbolic multiquadric interpolant
	//  corresponding to the set of points in pdb_model, and performs its LU
	//  decomposition. Returns the original matrix in b, the factorized matrix in a and the permutations in indx.
	//  These have to be used as input to grad_hmq.

	// dc is a (squared) 'characteristic distance' that specifies the shape of the hyperboloids. dc = [10-20] works fine!
	// Previously recommended value: 0.1*diam(pdb_model)^2, was system size dependent!!!

	double d, dist;
	int i, j;

//	/* compute diameter of pdb_model */

	for ( i = 0; i < num_points+1; i++ )
		indx[i]=0;


	for(i=0;i<num_points+1;i++)
		for(j=0;j<num_points+1;j++)
			b[i][j]=a[i][j]=0;

	/* compute matrix, copying it to b because a will be destroyed by ludcmp */
	for(i=0;i<num_points;i++)
	{
		for(j=0;j<num_points;j++)
		{
			if(j==i)
				dist=0.0;
			else if(i<j)
				dist=dist_matrix[num_points*i+j-1-i*(i+3)/2];
			else
				dist=dist_matrix[num_points*j+i-1-j*(j+3)/2];
			b[i+1][j+1]=a[i+1][j+1]=sqrt(dist*dist+dc);
		}
	}

	/* do the LU decomposition of a */
	ludcmp( a, num_points, indx, & d , vv);
}


/* ======================================================================= */
void grad_hmq( float *pdb_model, int num_points, double * * a, double * * b, int * indx, double * f, double * f1,
     double * f2, double * f3 , double * ft)
     {
       /* computes the gradient of a function given by its values
       on an arbitrary (scattered) set of points in R^3, by computing the Hardy
       hyperbolic multiquadric that interpolates the given function values.
       Unlike grad_hess_poly, this function evaluates the derivatives at all points of the set. */
       /* a, b and indx are the output of hardy, which has to be called once before
       making calls to the present function with various f */
       /* f is the input array of function values; f1,f2,f3 are the first partial derivatives (output). */

       double  c1;
       double fx, fy, fz;
       int i, j;


       /* move f to ft (shifted by 1) (lubksb overwrites ft) */
       for ( j = 0; j < num_points; j++ )
       {
         ft[j + 1] = f[j];
       }

       /* do the backsubstitution using ft */
       lubksb( a, num_points, indx, ft );

       /* now ft contains the c's of the Hardy multiquadric */

       /* compute the partials */
       for ( j = 0; j < num_points; j++ )
       {
         fx = fy = fz = 0.0;
         for ( i = 0; i < num_points; i++ )
         {
           c1 = ft[i + 1] / b[i + 1] [j + 1];
           fx += c1 * ( pdb_model[j*3    ] - pdb_model[i*3    ] );
           fy += c1 * ( pdb_model[j*3 + 1] - pdb_model[i*3 + 1] );
           fz += c1 * ( pdb_model[j*3 + 2] - pdb_model[i*3 + 2] );
         }
         f1[j] = fx; f2[j] = fy; f3[j] = fz;
       }

}


/* ================================================================== */

void compute_def (int num_atoms, float *pdb_model, double *dist_matrix,
                  myfloat *eigval, myfloat *eigvect, int neigval, int nf1,
                  double **defp, double  **mobp) {
int i,j,size;
// FILE *out;
double scale_factor;
char file_name[16];

size=num_atoms*3;

/* compute and factorize the interpolant matrix */
/* amat is the factorized matrix and bmat is the original matrix */

double **amat, **bmat, *work;
int *indx;
double *u1, *u2, *u3;
double *u11, *u12, *u13, *u21, *u22, *u23, *u31, *u32, *u33;
double tr3;
double current_mob, maximum_mob, current_def, maximum_def;


work = ( double *) malloc( sizeof( double ) * (num_atoms+1) );  ptr_check(work);
indx = ( int *) malloc( sizeof( int ) * (num_atoms+1) );  ptr_check(indx);

amat = ( double  ** ) malloc( sizeof( double* ) * (num_atoms+1) );  ptr_check(amat);
for ( i = 0; i < num_atoms+1; i++ ) {
       amat[i] = ( double * ) malloc( sizeof( double ) * (num_atoms+1) );
       ptr_check(amat[i]);
}
bmat = ( double  ** ) malloc( sizeof( double* ) * (num_atoms+1) ); ptr_check(amat);
for ( i = 0; i < num_atoms+1; i++ ) {
          bmat[i] = ( double * ) malloc( sizeof( double ) * (num_atoms+1) );
          ptr_check(bmat[i]);
}
for(i=0;i<num_atoms;i++)
  for(j=0;j<num_atoms;j++)
     amat[i][j]=bmat[i][j]=0;


u1 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u1);
u2 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u2);
u3 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u3);

u11 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u11);
u12 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u12);
u13 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u13);
u21 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u21);
u22 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u22);
u23 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u23);
u31 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u31);
u32 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u32);
u33 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u32);




/* initialize deformability and mobility arrays */
double *deform, *mob;
deform = (double *) malloc(num_atoms * sizeof(double));
mob = (double *) malloc(num_atoms * sizeof(double));

  for(i=0;i<num_atoms;i++){
    deform[i]=0.0;
    mob[i]=0.0;
  }


hardy(num_atoms, dist_matrix, amat, bmat, indx, work);

scale_factor = sqrt(eigval[nf1]);


printf("nmac>\nnmac>                           Computing deformability    \nnmac>\n" );
printf("nmac>\nnmac>          MODE    EIGENVALUE      MAX_MOB          MAX_DEF\nnmac>\n");

/* compute deform and mob */
for(i=nf1; i<neigval; i++){
  for(j=0;j<num_atoms;j++){
    u1[j]=eigvect[i*size+3*j+0];
    u2[j]=eigvect[i*size+3*j+1];
    u3[j]=eigvect[i*size+3*j+2];
  }
  sprintf(file_name,"mod%d",i+1);



  grad_hmq(pdb_model, num_atoms, amat, bmat, indx, u1,
                u11, u12, u13, work);
  grad_hmq(pdb_model, num_atoms, amat, bmat, indx, u2,
                u21, u22, u23, work);
  grad_hmq(pdb_model, num_atoms, amat, bmat, indx, u3,
                u31, u32, u33, work);

  maximum_mob=0.0;
  maximum_def=0.0;
  for(j=0;j<num_atoms;j++){
    tr3 = (u11[j]+u22[j]+u33[j])/3.0;     /* div(u)/3 */
    current_def = lnorm(u11[j]-tr3,0.5*(u12[j]+u21[j]),
                        0.5*(u13[j]+u31[j]),u22[j]-tr3,
                        0.5*(u23[j]+u32[j]),u33[j]-tr3)/eigval[i];
    current_def *= scale_factor;  /* to make deform indep. of scaling of mass and contacts */
    deform[j] += pow(current_def,2);
    current_mob = (u1[j]*u1[j]+u2[j]*u2[j]+u3[j]*u3[j])/eigval[i];
    mob[j] += current_mob;
    current_mob = sqrt(current_mob);
          if (current_mob > maximum_mob)
      maximum_mob = current_mob;
          if (current_def > maximum_def)
      maximum_def = current_def;
  }

   if (i<27) printf("nmat>   Mode %4d %15.3E %15.3E %15.3E\n",
               i+1, eigval[i], maximum_mob, maximum_def);

}



for(j=0;j<num_atoms;j++){
  deform[j]=sqrt(deform[j]);
  mob[j] = sqrt(mob[j]);
}


*mobp   = mob;
*defp = deform;

free(u1);free(u2);free(u3);
free(u11);free(u21);free(u31);
free(u12);free(u22);free(u32);
free(u13);free(u23);free(u33);

}

// Mon modified (25/3/2010) (just changed "myfloat" by "floating")
void compute_def(int num_atoms, float *pdb_model, double *dist_matrix,
                  floating *eigval, floating *eigvect, int neigval, int nf1,
                  double **defp, double  **mobp, double dc)
{
	int i,j,size;
	// FILE *out;
	double scale_factor;

	size=num_atoms*3;

	/* compute and factorize the interpolant matrix */
	/* amat is the factorized matrix and bmat is the original matrix */

	double **amat, **bmat, *work;
	int *indx;
	double *u1, *u2, *u3;
	double *u11, *u12, *u13, *u21, *u22, *u23, *u31, *u32, *u33;
	double tr3;
	double current_mob, maximum_mob, current_def, maximum_def;


	work = ( double *) malloc( sizeof( double ) * (num_atoms+1) );  ptr_check(work);
	indx = ( int *) malloc( sizeof( int ) * (num_atoms+1) );  ptr_check(indx);

	amat = ( double  ** ) malloc( sizeof( double* ) * (num_atoms+1) );  ptr_check(amat);
	for ( i = 0; i < num_atoms+1; i++ ) {
		amat[i] = ( double * ) malloc( sizeof( double ) * (num_atoms+1) );
		ptr_check(amat[i]);
	}
	bmat = ( double  ** ) malloc( sizeof( double* ) * (num_atoms+1) ); ptr_check(amat);
	for ( i = 0; i < num_atoms+1; i++ ) {
		bmat[i] = ( double * ) malloc( sizeof( double ) * (num_atoms+1) );
		ptr_check(bmat[i]);
	}
	for(i=0;i<num_atoms;i++)
		for(j=0;j<num_atoms;j++)
			amat[i][j]=bmat[i][j]=0;

	u1 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u1);
	u2 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u2);
	u3 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u3);

	u11 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u11);
	u12 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u12);
	u13 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u13);
	u21 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u21);
	u22 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u22);
	u23 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u23);
	u31 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u31);
	u32 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u32);
	u33 = (double *) malloc(num_atoms * sizeof(double)); ptr_check(u32);

	/* initialize deformability and mobility arrays */
	double *deform, *mob;
	deform = (double *) malloc(num_atoms * sizeof(double));
	mob = (double *) malloc(num_atoms * sizeof(double));

	for(i=0;i<num_atoms;i++)
	{
		deform[i]=0.0;
		mob[i]=0.0;
	}

	hardy(num_atoms, dist_matrix, amat, bmat, indx, work, dc);

	scale_factor = sqrt(eigval[nf1]);

	printf("nmac>\nnmac>                           Computing deformability    \nnmac>\n" );
	printf("nmac>\nnmac>          MODE    EIGENVALUE      MAX_MOB          MAX_DEF\nnmac>\n");

	/* compute deform and mob */
	for(i=nf1; i<neigval; i++)
	{
		for(j=0;j<num_atoms;j++)
		{
			u1[j]=eigvect[i*size+3*j+0];
			u2[j]=eigvect[i*size+3*j+1];
			u3[j]=eigvect[i*size+3*j+2];
		}



		grad_hmq(pdb_model, num_atoms, amat, bmat, indx, u1,
				u11, u12, u13, work);
		grad_hmq(pdb_model, num_atoms, amat, bmat, indx, u2,
				u21, u22, u23, work);
		grad_hmq(pdb_model, num_atoms, amat, bmat, indx, u3,
				u31, u32, u33, work);

		maximum_mob=0.0;
		maximum_def=0.0;
		for(j=0;j<num_atoms;j++)
		{
			tr3 = (u11[j]+u22[j]+u33[j])/3.0;     /* div(u)/3 */
			current_def = lnorm(u11[j]-tr3, 0.5*(u12[j]+u21[j]), 0.5*(u13[j]+u31[j]),
								u22[j]-tr3,	0.5*(u23[j]+u32[j]), u33[j]-tr3);
			current_def *= sqrt(scale_factor);  /* to make deform indep. of scaling of mass and contacts */
			deform[j] += pow(current_def,2) / eigval[i];
			current_mob = (u1[j]*u1[j]+u2[j]*u2[j]+u3[j]*u3[j]) / eigval[i];
			mob[j] += current_mob;
			current_mob = sqrt(current_mob);
			if (current_mob > maximum_mob)
				maximum_mob = current_mob;
			if (current_def > maximum_def)
				maximum_def = current_def;
		}

		if (i<20) printf("nmat>   Mode %4d %15.3E %15.3E %15.3E\n",	i+1, eigval[i], maximum_mob, maximum_def);
	}

	for(j=0;j<num_atoms;j++)
	{
		deform[j]=sqrt(deform[j]);
		mob[j] = sqrt(mob[j]);
	}


	*mobp   = mob;
	*defp = deform;

	free(u1);free(u2);free(u3);
	free(u11);free(u21);free(u31);
	free(u12);free(u22);free(u32);
	free(u13);free(u23);free(u33);

}

void save_ascii_defmob (int num_atoms, double *deform, double *mob,  double *bf, char *list, char *file)
{

FILE *mf;
double maxd, mind, maxb, minb,maxm, minm;
int j;
char file_name[12];
char amino[4];
amino[3]='\0';

// compute max min
maxd=-1000; mind=1000;
maxm=-1000; minm=1000;
maxb=-1000; minb=1000;
for(j=0;j<num_atoms;j++) {
  if (maxd<deform[j])  maxd=deform[j];
  if (mind>deform[j])  mind=deform[j];
  if (maxm<mob[j])     maxm=mob[j];
  if (minm>mob[j])     minm=mob[j];
  if (maxb<bf[j])     maxb=bf[j];
  if (minb>bf[j])     minb=bf[j];
}



/* output */


// Modified by Mon (26/3/2010)
if(file==NULL)
{
	sprintf(file_name,"defmob.tab");
	mf = fopen(file_name, "w");
}
else
	mf = fopen(file, "w");

fprintf(mf,"#>T t   \n");
fprintf(mf,"#>---r---s----d-----------dn----------m-----------mn----------bf----------bfn-------\n");

for(j=0;j<num_atoms;j++)
{
	if(list!=NULL)
	{
		amino[0]=list[j*3];
		amino[1]=list[(j*3)+1];
		amino[2]=list[(j*3)+2];
	}
	else
		amino[0] = amino[1] = amino[2] = ' ';
	if (maxb<0.0000001)
	{


		fprintf(mf,"%6d %s %10.5E %10.5E %10.5E %10.5E %10.5E %10.5E\n",
				j+1,amino, deform[j], deform[j]/maxd, mob[j], mob[j]/maxm, bf[j], bf[j] );
		//              (mob[j]-minm)/(maxm-minm),


	} else
		fprintf(mf,"%6d %s %10.5E %10.5E %10.5E %10.5E %10.5E %10.5E\n",
				j+1, amino, deform[j], deform[j]/maxd, mob[j], mob[j]/maxm, bf[j], bf[j]/maxb );
	//              (mob[j]-minm)/(maxm-minm),
}
fclose(mf);



//  pdb_model[j].tempFactor=


}

// Just for back-compatibility with "nmac"
void save_ascii_defmob (int num_atoms, double *deform, double *mob,  double *bf) {

FILE *mf;
double maxd, mind, maxb, minb,maxm, minm;
int j;
char file_name[12];

// compute max min
maxd=-1000; mind=1000;
maxm=-1000; minm=1000;
maxb=-1000; minb=1000;
for(j=0;j<num_atoms;j++) {
  if (maxd<deform[j])  maxd=deform[j];
  if (mind>deform[j])  mind=deform[j];
  if (maxm<mob[j])     maxm=mob[j];
  if (minm>mob[j])     minm=mob[j];
  if (maxb<bf[j])     maxb=bf[j];
  if (minb>bf[j])     minb=bf[j];
}



/* output */
sprintf(file_name,"defmob.tab");
mf = fopen(file_name, "w");
fprintf(mf,"#>T t   \n");
fprintf(mf,"#>---r---d-----------dn----------m-----------mn----------bf----------bfn-------\n");

for(j=0;j<num_atoms;j++) {

  if (maxb<0.0000001) {

    fprintf(mf,"%6d  %10.5E %10.5E %10.5E %10.5E %10.5E %10.5E\n",
              j+1, deform[j], deform[j]/maxd, mob[j], mob[j]/maxm, bf[j], bf[j] );
//              (mob[j]-minm)/(maxm-minm),


  } else
  fprintf(mf,"%6d  %10.5E %10.5E %10.5E %10.5E %10.5E %10.5E\n",
              j+1, deform[j], deform[j]/maxd, mob[j], mob[j]/maxm, bf[j], bf[j]/maxb );
//              (mob[j]-minm)/(maxm-minm),
}
fclose(mf);



//  pdb_model[j].tempFactor=


}


// Normalises a deformability profile to 0-100: values above the smoothed maximum become 100, the
// rest are scaled linearly from the minimum.
void norm_defmob (int num_atoms, double *deform)
{

double maxd, mind;
int j,posmax;

// compute max min
maxd=-1000; mind=1000; posmax=0;
for(j=0;j<num_atoms;j++) {
  if (maxd<deform[j])  {maxd=deform[j]; posmax=j;};
  if (mind>deform[j])  mind=deform[j];
}

if (posmax==0) maxd=(deform[0]+deform[1])/2.0;
else if (posmax==num_atoms-1) maxd=(deform[posmax]+deform[posmax-1])/2.0;
	else if (deform[posmax-1]>deform[posmax+1]) maxd=(deform[posmax]+deform[posmax-1])/2.0;
		else maxd=(deform[posmax]+deform[posmax+1])/2.0;

for(j=0;j<num_atoms;j++) {
if (deform[j]>=maxd) deform[j]=100;
else deform[j]= 100*(deform[j]-mind)/(maxd-mind);
}
}

// ---------------------------------------------------------------------------------------
// Deformability (order 1) and flexibility (order 2) from the covariance of internal angles
// ---------------------------------------------------------------------------------------

extern "C"
{
	// Rectangular full packed storage: memory of a packed matrix, speed of a full one
	void dtpttf_(const char *transr, const char *uplo, const int *n, const double *ap, double *arf, int *info);
	void dtfttp_(const char *transr, const char *uplo, const int *n, const double *arf, double *ap, int *info);
	void dpftrf_(const char *transr, const char *uplo, const int *n, double *a, int *info);
	void dpftri_(const char *transr, const char *uplo, const int *n, double *a, int *info);
}

int invert_packed(double *a, int n)
{
	int info;
	double *rfp = (double *) malloc( sizeof(double) * ((size_t) n*(n+1)/2) );
	ptr_check(rfp);
	dtpttf_("N","U",&n,a,rfp,&info);
	if(info == 0)
		dpftrf_("N","U",&n,rfp,&info); // Cholesky
	if(info == 0)
		dpftri_("N","U",&n,rfp,&info); // inverse
	if(info == 0)
		dtfttp_("N","U",&n,rfp,a,&info);
	free(rfp);
	return info;
}

void stiffen_rigid_body(double *hess, const float *coord, const double *mass, int num_atoms)
{
	int size = 3*num_atoms;
	double com[3] = {0,0,0}, stiff = 0.0;
	double *rb = (double *) calloc( 6*(size_t)size, sizeof(double) );
	ptr_check(rb);

	for(int a=0; a<num_atoms; a++)
		for(int m=0; m<3; m++)
			com[m] += coord[3*a+m]/num_atoms;

	// Three translations and three rotations, mass-weighted as the Hessian
	for(int a=0; a<num_atoms; a++)
	{
		double w = (mass != NULL) ? sqrt(mass[a]) : 1.0;
		for(int m=0; m<3; m++)
		{
			int m1 = (m+1)%3, m2 = (m+2)%3;
			rb[m*size + 3*a+m] = w;
			rb[(3+m)*size + 3*a+m1] = -w*(coord[3*a+m2]-com[m2]);
			rb[(3+m)*size + 3*a+m2] =  w*(coord[3*a+m1]-com[m1]);
		}
	}

	// Gram-Schmidt (twice, for accuracy)
	for(int k=0; k<6; k++)
	{
		double *v = rb + k*(size_t)size, norm = 0.0;
		for(int pass=0; pass<2; pass++)
			for(int l=0; l<k; l++)
			{
				double dot = 0.0, *u = rb + l*(size_t)size;
				for(int i=0; i<size; i++) dot += u[i]*v[i];
				for(int i=0; i<size; i++) v[i] -= dot*u[i];
			}
		for(int i=0; i<size; i++) norm += v[i]*v[i];
		norm = sqrt(norm);
		for(int i=0; i<size; i++) v[i] /= norm;
	}

	for(int i=0; i<size; i++)
		stiff += hess[i + (size_t)i*(i+1)/2]/size; // of the order of the other eigenvalues

	for(int j=0; j<size; j++)
		for(int i=0; i<=j; i++)
		{
			double sum = 0.0;
			for(int k=0; k<6; k++)
				sum += rb[k*(size_t)size+i] * rb[k*(size_t)size+j];
			hess[i + (size_t)j*(j+1)/2] += stiff*sum;
		}
	free(rb);
}

double var_packed(const linform *f, const double *covar, const double *mass)
{
	double var = 0.0;
	for(int k=0; k<f->n; k++)
		for(int l=0; l<f->n; l++)
		{
			size_t i = f->i[k], j = f->i[l];
			double c = covar[ i<=j ? i + j*(j+1)/2 : j + i*(i+1)/2 ];
			if(mass != NULL)
				c /= sqrt(mass[i/3]*mass[j/3]);
			var += f->c[k] * f->c[l] * c;
		}
	return var;
}

double var_modes(const linform *f, const double *eigval, const double *eigvec, int size, int first, int last)
{
	double var = 0.0;
	for(int n=first; n<last; n++)
	{
		const double *v = eigvec + (size_t)n*size;
		double d = 0.0;
		for(int k=0; k<f->n; k++)
			d += f->c[k] * v[f->i[k]];
		var += d*d/eigval[n];
	}
	return var;
}

linform diff_linform(const linform *a, const linform *b)
{
	linform d;
	d.n = 0;
	if(a->n == 0 || b->n == 0)
		return d; // one of the angles does not exist
	d = *a;
	for(int k=0; k<b->n; k++)
	{
		int l = 0;
		while(l < d.n && d.i[l] != b->i[k])
			l++;
		if(l == d.n)
		{
			if(d.n == 15)
			{
				fprintf(stderr,"Msg(diff_linform): Too many terms. Forcing exit!\n");
				exit(1);
			}
			d.i[l] = b->i[k];
			d.c[l] = 0.0;
			d.n++;
		}
		d.c[l] -= b->c[k];
	}
	return d;
}

// Fills a form with the derivatives g of an angle w.r.t. its atoms
static linform atoms_linform(const int *at, int nat, double g[][3])
{
	linform f;
	f.n = 3*nat;
	for(int a=0; a<nat; a++)
		for(int m=0; m<3; m++)
		{
			f.i[3*a+m] = 3*at[a]+m;
			f.c[3*a+m] = g[a][m];
		}
	return f;
}

static double dot3(const double *a, const double *b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }

linform bend_linform(const float *coord, const int *at)
{
	double u[3], v[3], g[3][3];
	for(int m=0; m<3; m++)
	{
		u[m] = (double) coord[3*at[0]+m] - coord[3*at[1]+m];
		v[m] = (double) coord[3*at[2]+m] - coord[3*at[1]+m];
	}
	double lu = sqrt(dot3(u,u)), lv = sqrt(dot3(v,v));
	double cosa = dot3(u,v)/(lu*lv);
	double sina = sqrt( fmax(1.0-cosa*cosa, 1e-12) );
	for(int m=0; m<3; m++)
	{
		g[0][m] = (cosa*u[m]/lu - v[m]/lv) / (lu*sina);
		g[2][m] = (cosa*v[m]/lv - u[m]/lu) / (lv*sina);
		g[1][m] = -g[0][m] - g[2][m];
	}
	return atoms_linform(at,3,g);
}

// Blondel and Karplus, J. Comput. Chem. 1996, 17, 1132
linform dihedral_linform(const float *coord, const int *at)
{
	double b1[3], b2[3], b3[3], n1[3], n2[3], g[4][3];
	for(int m=0; m<3; m++)
	{
		b1[m] = (double) coord[3*at[1]+m] - coord[3*at[0]+m];
		b2[m] = (double) coord[3*at[2]+m] - coord[3*at[1]+m];
		b3[m] = (double) coord[3*at[3]+m] - coord[3*at[2]+m];
	}
	for(int m=0; m<3; m++)
	{
		int m1 = (m+1)%3, m2 = (m+2)%3;
		n1[m] = b1[m1]*b2[m2] - b1[m2]*b2[m1];
		n2[m] = b2[m1]*b3[m2] - b2[m2]*b3[m1];
	}
	double sq1 = fmax(dot3(n1,n1),1e-12), sq2 = fmax(dot3(n2,n2),1e-12);
	double l2 = sqrt(dot3(b2,b2));
	double c1 = dot3(b1,b2)/(l2*l2), c2 = dot3(b3,b2)/(l2*l2);
	for(int m=0; m<3; m++)
	{
		g[0][m] = -l2*n1[m]/sq1;
		g[3][m] =  l2*n2[m]/sq2;
		g[1][m] = -(1.0+c1)*g[0][m] + c2*g[3][m];
		g[2][m] = -(1.0+c2)*g[3][m] + c1*g[0][m];
	}
	return atoms_linform(at,4,g);
}

// The order and the conditions are those of seg_props()
int list_ics(Macromolecule *mol, tri *props, bool *fixed, int model, int type, bool *addrot, icinfo **p_ics)
{
	int total = 0, n = 0, j = 0, res_index = 0, atoms = 0, atoms_old;
	bool may_have_rot = false;
	pdbIter *iter_seg = new pdbIter( mol, true, true, true, true );
	total = 6*iter_seg->num_segment() + 6*mol->get_num_fragments();
	icinfo *ics = (icinfo *) malloc( sizeof(icinfo) * total );
	ptr_check(ics);

	for( iter_seg->pos_segment = 0; !iter_seg->gend_segment(); iter_seg->next_segment() )
	{
		Segment *seg = iter_seg->get_segment();
		pdbIter *iter_frag = new pdbIter( seg );
		int num_res = iter_frag->num_fragment();
		TMOL fragtype = seg->getMolType();
		char kinds[16];

		atoms_old = atoms;
		atoms = seg->num_atoms();
		if(atoms_old > 1)
			may_have_rot = true;

		kinds[0] = '\0';
		if(iter_seg->pos_segment != 0)
			strcpy(kinds, (atoms != 1 && (atoms_old != 1 || may_have_rot)) ? "tttrrr" : "ttt");
		if(addrot != NULL && addrot[iter_seg->pos_segment]) // rotations added due to fixing, always mobile
			strcat(kinds,"RRR");

		for( iter_frag->pos_fragment = 0; ; iter_frag->next_fragment() )
		{
			bool last = iter_frag->gend_fragment();
			if(!last)
			{
				Residue *res = (Residue *) iter_frag->get_fragment();
				int pos = iter_frag->pos_fragment;
				int resn = (fragtype != tmol_smol) ? resnum_from_resname( res->getName() ) : 666;
				bool ends = (model == 0 || model == 3); // no dihedrals at the ends
				if( fragtype == tmol_protein )
				{
					if( !(pos == 0 || resn == PRO || (pos == num_res-1 && ends)) )
						strcat(kinds,"f");
					if( type == 2 && !ends && ( props[res_index].nan == 3 ||
							(props[res_index].nan == 2 && (pos == 0 || (pos == num_res-1 && model == 1))) ) )
						strcat(kinds,"x");
					if( !(pos == num_res-1 || (pos == 0 && ends)) || model == 2 )
						strcat(kinds,"p");
				}
				else if( resn == GUA || resn == ADE || resn == CYT || resn == URA ||
						resn == DGUA || resn == DADE || resn == DCYT || resn == DTHY )
				{
					strcat(kinds,"abg");
					if(type == 2)
						strcat(kinds,"x");
					if(pos != num_res-1)
						strcat(kinds,"ez");
				}
			}
			for(const char *k = kinds; *k != '\0'; k++)
				if( *k == 'R' || fixed == NULL || fixed[j++] ) // true = mobile
				{
					ics[n].res = res_index;
					ics[n].seg = iter_seg->pos_segment;
					ics[n].kind = (*k == 'R') ? 'r' : *k;
					n++;
				}
			kinds[0] = '\0';
			if(last)
				break;
			res_index++;
		}
		delete iter_frag;
	}
	iter_seg->clean_virtual();
	delete iter_seg;

	*p_ics = ics;
	return n;
}
