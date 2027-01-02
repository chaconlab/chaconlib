#ifdef HAVE_CONFIG_H
  #include <config.h>
#endif

#include "frodockcluster.h"

/***********CLUSTERING********************/
typedef float Triple[3];

typedef struct tcluster {
  int num;
  Triple pos;
  Triple rot;
  float dist_avg;
  float dist_dev;
  float corr;
  float corr_avg;
  float deviation;
  float rmsd;
  float irmsd;
  float fnat;
  float fnnat;
  Macromolecule *pdb;
  int *elements; //NEW
} cluster;

void swap( float *buffer, int pos1, int pos2, int num_elem )
{
  int k;
  float temp;
  for(k=0;k<num_elem;k++)
	     {
	      temp = buffer[(pos1*num_elem)+k];

        buffer[(pos1*num_elem)+k] = buffer[(pos2*num_elem)+k];

        buffer[(pos2*num_elem)+k] = temp;

	     }
}

// Ordering the partition walks toward. dec=false is the ascending order the old
// particion spelled with "<=" and ">"; dec=true is the descending order the old
// particion2 spelled with ">=" and "<". Those two functions were the same
// statements written out twice with the comparisons flipped, so the flip is what
// got parameterised here and nothing else.
static bool already_ordered( float a, float b, bool dec )
{
  return dec ? a >= b : a <= b;
}

static bool out_of_order( float a, float b, bool dec )
{
  return dec ? a < b : a > b;
}

// Partition the record array `buffer` (records of num_elem floats each) on field
// `pos`, between the record indexes izquierda and derecha inclusive, swapping
// whole records. Reads and swaps buffer in place; returns the final index of the
// pivot record.
int particion( float *buffer, int pos,int izquierda, int derecha, int num_elem, bool dec )
{
  int posicion = izquierda;
  while ( true )
  {
    while ( already_ordered( buffer[ (posicion*num_elem)+pos ], buffer[ (derecha*num_elem)+pos ], dec ) && posicion != derecha )
      --derecha;
    if ( posicion == derecha )
      return posicion;

    if ( out_of_order( buffer[ (posicion*num_elem)+pos ], buffer[ (derecha*num_elem)+pos ], dec ))
    {
     swap( buffer, posicion , derecha, num_elem);
      posicion = derecha;
    }

    while ( already_ordered( buffer[ (izquierda*num_elem)+pos ], buffer[ (posicion*num_elem)+pos ], dec ) && izquierda != posicion )
      ++izquierda;

    if ( posicion == izquierda )
      return posicion;

    if ( out_of_order( buffer[ (izquierda*num_elem)+pos ], buffer[ (posicion*num_elem)+pos ], dec ) )
    {
        swap( buffer, posicion ,  izquierda, num_elem );
      posicion = izquierda;
    }
  }
}


void quicksort( float * buffer, int pos,int first, int last ,bool dec, int num_elem)
{
  int posicionActual;
  if ( first >= last )
    return;

  posicionActual = particion( buffer,pos, first, last, num_elem, dec );

  quicksort( buffer, pos,first, posicionActual - 1 ,dec,  num_elem);
  quicksort( buffer, pos,posicionActual + 1, last,dec, num_elem );
}

// Column of the correlation score inside a peak record. The buffer is
// npeaksTotal records of num_elem floats: three Euler angles, three
// translations, then this one. The peaks are ordered on it before clustering.
static const int CORRELATION_COLUMN=6;

// How many leading peaks the clustering passes look at: all of them when
// in_num==-1 (no --n given), otherwise the first in_num, never past the buffer.
// The original spelled this same bound out twice, as the condition of both the
// max-correlation scan and the clustering pass.
static int peaks_to_scan( int npeaksTotal, int in_num )
{
  if (in_num==-1)
    return npeaksTotal;
  return in_num<npeaksTotal ? in_num : npeaksTotal;
}

// Highest correlation among the scanned peaks. It starts from 0 like the
// original scan did, so a buffer of only negative correlations still reports 0.
static float max_correlation( float *buffer, int npeaksTotal, int in_num, int num_elem )
{
  float max_corr=0;
  for ( int i = 0; i < peaks_to_scan(npeaksTotal,in_num); i++)
  {
    if(max_corr<buffer[i*num_elem+CORRELATION_COLUMN])
    {
      max_corr=buffer[i*num_elem+CORRELATION_COLUMN];
    }
  }
  return max_corr;
}

// Per-cluster squared distance cut-offs, one per cluster slot. Every slot gets
// in_limit squared; past rampi the cut-off climbs linearly from in_limit to
// rampd, so clusters formed later accept more distant peaks. The arithmetic is
// kept exactly as it was; calcule_cluster frees the array.
static float *build_ramp_limit( int in_numc, int rampi, float rampd, float in_limit )
{
  float *ramp_limit=(float*)malloc(sizeof(float)*in_numc);

  for ( int i = 0; i < in_numc; i++) {
    ramp_limit[i]=in_limit*in_limit;
    if (i>rampi) {
      ramp_limit[i]= (in_limit+(rampd-in_limit)/(in_numc-rampi)*((i+1)-rampi))*
                     (in_limit+(rampd-in_limit)/(in_numc-rampi)*((i+1)-rampi));
    }

  }
  return ramp_limit;
}

// Order the peak records by descending correlation unless the caller already
// knows they are (is_sort).
static void sort_by_correlation( float *buffer, int npeaksTotal, int num_elem, bool is_sort )
{
  if(!is_sort)
  {
    printf("Sort process...\n");
    quicksort(buffer,CORRELATION_COLUMN,0,npeaksTotal-1,true, num_elem);
  }
}

// Copy every peak record flagged in ind_buffer to dest, in buffer order, and
// return how many were copied. Both output buffers of calcule_cluster used to be
// built by this same loop written out twice.
static int gather_peaks( float *buffer, bool *ind_buffer, int npeaksTotal, int num_elem, float *dest )
{
  int k=0;
  for (int i=0; i<npeaksTotal; i++)
  {
    if(ind_buffer[i] )
    {
      for(int j=0;j<num_elem;j++)
      {
        dest[k*num_elem+j]=buffer[i*num_elem+j];
      }
      k++;
    }
  }
  return k;
}

// Clusters docking solutions in score order: a solution joins the first cluster whose
// representative is within the (ramped) RMSD limit and whose score is close enough; otherwise it
// starts a new cluster. output_buffer gets one row per cluster representative and output_buffer2
// the per-cluster extra data. Returns the number of clusters.
int calcule_cluster(float *buffer, int npeaksTotal,
		  	  	float **output_buffer, float **output_buffer2,
		  	  	const ClusterOptions &options )
{
	int i,j;
	  cluster *clusters;


	  bool *ind_buffer;
	  int *in_cluster;
	  float *distance_cluster;
	  int num_clusters=0,sizecluster=100;
	  float distance,lastdistance;
	  Triple s_rot1,s_trans1, euler;
	  Tcoor original_center, invert_original_center;
	  float max_corr, limit, *ramp_limit, corr_i;



		clusters=(cluster*)malloc(sizecluster*sizeof(cluster));


		ind_buffer=(bool*)malloc(sizeof(bool)*npeaksTotal);
		memset(ind_buffer,0,npeaksTotal*sizeof(bool));

		in_cluster=(int*)malloc(sizeof(int)*npeaksTotal);
		distance_cluster=(float*)malloc(sizeof(float)*npeaksTotal);
		for(i=0;i<npeaksTotal;i++)
		{
				in_cluster[i]=-1;
				distance_cluster[i]=-1.0;
		}

		Macromolecule *pdb=new Macromolecule();
		pdb->readPDB(options.pdb);
		pdb->deleteHYDS();
		pdb->geoCenter( original_center );
		invert_original_center[0] = original_center[0] * ( -1.0 );
		invert_original_center[1] = original_center[1] * ( -1.0 );
		invert_original_center[2] = original_center[2] * ( -1.0 );
		pdb->moveAll( invert_original_center );

		Conditions *conds= new Conditions();
		Condition *cond= new Condition(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1);
		cond->add(" CA ");
		conds->add(cond);


		Macromolecule *pdb_ca=pdb->select_cpy(conds);


		Macromolecule *pdb_ca_ref=new Macromolecule(pdb_ca);
		Macromolecule *pdb_ca2=new Macromolecule(pdb_ca);


	//SORT
		sort_by_correlation(buffer, npeaksTotal, options.num_elem, options.is_sort);
		//END SORT

		//Claculo de limite
		max_corr=max_correlation(buffer, npeaksTotal, options.in_num, options.num_elem);

	  limit=max_corr*options.in_limit2;

	  // ramp new idea....
		ramp_limit=build_ramp_limit(options.in_numc, options.rampi, options.rampd, options.in_limit);

		printf("Maximum correlation: %f \nClustering process...\n",max_corr);

		//PRIMERA PASADA

	  for ( i = 0; i < peaks_to_scan(npeaksTotal,options.in_num) ; i++)
	  {
			for(j=0;j<3;j++)
			{
				s_rot1[j]=buffer[i*options.num_elem+j];
				s_trans1[j]=buffer[i*options.num_elem+j+3];
			}
			corr_i=buffer[i*options.num_elem+CORRELATION_COLUMN];

	  	euler[0]=s_rot1[0]*(3.1415297/180.0);
			euler[1]=s_rot1[1]*(3.1415297/180.0);
	 		euler[2]=s_rot1[2]*(3.1415297/180.0);
	  	M4Rot *m4rot =new M4Rot(euler, 0,s_trans1);
			pdb_ca->applyAtoms(m4rot,pdb_ca_ref);
			delete m4rot;

	  	lastdistance=100000000000.0;
	  	for(j=0;j<num_clusters;j++)
	  	{

	  		distance=(s_trans1[0]-clusters[j].pos[0])*(s_trans1[0]-clusters[j].pos[0])+(s_trans1[1]-clusters[j].pos[1])*(s_trans1[1]-clusters[j].pos[1])+(s_trans1[2]-clusters[j].pos[2])*(s_trans1[2]-clusters[j].pos[2]);
	  		if(distance < ramp_limit[j] && corr_i>(clusters[j].corr-limit))
	  		{
	  			    euler[0]=clusters[j].rot[0]*(3.1415297/180.0);
					euler[1]=clusters[j].rot[1]*(3.1415297/180.0);
	 				euler[2]=clusters[j].rot[2]*(3.1415297/180.0);
	  			    M4Rot *m4rot =new M4Rot(euler, 0, clusters[j].pos);
					pdb_ca2->applyAtoms(m4rot,pdb_ca_ref);
					delete m4rot;

	  			distance=pdb_ca->rmsd(pdb_ca2);

	  			if(distance<sqrt(ramp_limit[j]))
	  			{
	  				if(lastdistance>distance)
	  				{
	  						if(in_cluster[i]!=-1)
	  							clusters[in_cluster[i]].num--;
	  						lastdistance=distance;
	  						clusters[j].num++;
	  						in_cluster[i]=j;
								distance_cluster[i]=distance;
	  				}
	  			}
	  		}
	  	}


	  	if(in_cluster[i]==-1 && (num_clusters<options.in_numc || options.in_numc==-1) )
	  	{
	  		if((num_clusters+1)%100==0)
	  		{
	  			sizecluster+=100;
	  			clusters=(cluster*)realloc(clusters,sizecluster*sizeof(cluster));
	  		}

	  		in_cluster[i]=num_clusters;
	  		distance_cluster[i]=0;
	  		clusters[num_clusters].num=1;


	  		for(j=0;j<3;j++)
	  		{
	  			clusters[num_clusters].rot[j]=s_rot1[j];
	  			clusters[num_clusters].pos[j]=s_trans1[j];
	  		}

				clusters[num_clusters].corr=buffer[i*options.num_elem+CORRELATION_COLUMN];

				if(options.in_eval)
				{
	  			clusters[num_clusters].rmsd=buffer[i*11+7];
	  			clusters[num_clusters].irmsd=buffer[i*11+8];
	  			clusters[num_clusters].fnat=buffer[i*11+9];
	  			clusters[num_clusters].fnnat=buffer[i*11+10];
				}

	  		ind_buffer[i]=true;
	  		num_clusters++;
	  	}
		fprintf(stderr,"Processing %d %d\r",i,num_clusters);
		if ((!options.output2)&& (num_clusters==options.in_numc) ) break;
	  }

	  *output_buffer=(float*)malloc(sizeof(float)*options.num_elem*num_clusters);
	  gather_peaks(buffer, ind_buffer, npeaksTotal, options.num_elem, *output_buffer);

	  if(options.output2)
	  {
		  *output_buffer2=(float*)malloc(sizeof(float)*options.num_elem*num_clusters);
		  // The second output reports the cluster size where the correlation
		  // was. Each rewrite touches only the row the gather then reads, and
		  // gather_peaks reads no other row, so doing all the rewrites first
		  // gives the same buffer contents as doing them row by row inside it.
		  for (i=0; i<npeaksTotal; i++)
		  {
			  if(ind_buffer[i] )
				 buffer[i*options.num_elem+CORRELATION_COLUMN]=clusters[in_cluster[i]].num;
		  }
		  gather_peaks(buffer, ind_buffer, npeaksTotal, options.num_elem, *output_buffer2);
	  }

	  free(ramp_limit);
	  free(clusters);
	  free(ind_buffer);
	  free(in_cluster);
	  free(distance_cluster);
	  delete pdb;
	  delete conds;
	  delete pdb_ca;
	  delete pdb_ca_ref;
	  delete pdb_ca2;
	  return num_clusters;
}

/***********END CLUSTERING***************/

