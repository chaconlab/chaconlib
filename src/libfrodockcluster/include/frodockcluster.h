#ifndef _FRODOCKCLUSTER_hpp
#define _FRODOCKCLIUSTER_hpp

#include <libpdb/include/Macromolecule.h>

// Everything calcule_cluster needs beyond the peak buffer and its two output
// slots. The member initialisers are the defaults the old signature carried on
// its trailing arguments, so a caller that only sets what it cares about gets
// the same behaviour as before.
struct ClusterOptions
{
  // pdb, rampi and rampd had no default in the old signature, so the
  // constructor makes the caller supply them instead of leaving them
  // uninitialised.
  ClusterOptions(char *in_pdb, int in_rampi, float in_rampd)
    : pdb(in_pdb), rampi(in_rampi), rampd(in_rampd) {}

  char *pdb;              // reference structure; its CA atoms define the distance
  int rampi;              // cluster index from which the distance cut-off starts to ramp
  float rampd;            // cut-off the ramp climbs to, in angstroms
  int in_num=-1;          // cluster only the first in_num peaks, -1 for all of them
  int in_numc=-1;         // stop at this many clusters, -1 for no limit
  float in_limit=5.0;     // cluster distance, in angstroms
  float in_limit2=1.0;    // fraction of the maximum correlation a peak needs
  bool output2=false;     // also fill output_buffer2, with cluster sizes
  int num_elem=7;         // floats per peak record
  bool is_sort=false;     // the buffer is already ordered by correlation
  bool in_eval=false;     // the buffer carries the rmsd/irmsd/fnat/fnnat columns
};

int calcule_cluster(float *buffer, int npeaksTotal,
  	  	  	float **output_buffer, float **output_buffer2,
  	  	  	const ClusterOptions &options);



#endif
