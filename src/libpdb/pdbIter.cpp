#include <string.h>
#include "Macromolecule.h"
#include "pdbIter.h"
#include <stdio.h>


pdbIter::pdbIter()
{
  special_iter=false;
  end_macro=0,
  end_chain=0,
  end_molecule=0,
  end_segment=0,
  end_fragment=0,
  end_atom=0;

  pos_macro=-1,
  pos_chain=-1,
  pos_molecule=-1,
  pos_segment=-1,
  pos_fragment=-1,
  pos_atom=-1;

  L_macro=(Macromolecule**)malloc(0),
  L_chain=(Chain**)malloc(0),
  L_molecule=(Molecule**)malloc(0),
  L_segment=(Segment**)malloc(0),
  L_fragment=(Fragment**)malloc(0),
  L_atom=(Atom**)malloc(0);

}

pdbIter::pdbIter(pdbIter *i2)
{
  special_iter=false; // the lists (and any virtual segment) still belong to i2

  L_macro=i2->L_macro;
  L_molecule=i2->L_molecule;
  L_chain=i2->L_chain;
  L_segment=i2->L_segment;
  L_fragment=i2->L_fragment;
  L_atom=i2->L_atom;

  end_macro=i2->end_macro,
  end_chain=i2->end_chain,
  end_molecule=i2->end_molecule,
  end_segment=i2->end_segment,
  end_fragment=i2->end_fragment,
  end_atom=i2->end_atom;

  if(i2->pos_macro>-1)
    pos_macro=0;
  if(i2->pos_molecule>-1)
    pos_molecule=0;
  if(i2->pos_chain>-1)
    pos_chain=0;
  if(i2->pos_segment>-1)
    pos_segment=0;
  if(i2->pos_fragment>-1)
    pos_fragment=0;
  if(i2->pos_atom>-1)
    pos_atom=0;
}

pdbIter::pdbIter(PDB_Container *c, bool include_smol,bool include_nacid, bool include_protein,bool in_special_iter)
{
   int i;
   int cont=0;

  end_macro=0,
  end_chain=0,
  end_molecule=0,
  end_segment=0,
  end_fragment=0,
  end_atom=0;

  pos_macro=-1,
  pos_chain=-1,
  pos_molecule=-1,
  pos_segment=-1,
  pos_fragment=-1,
  pos_atom=-1;
  special_iter=in_special_iter;

  L_macro=(Macromolecule**)malloc(0),
  L_chain=(Chain**)malloc(0),
  L_molecule=(Molecule**)malloc(0),
  L_segment=(Segment**)malloc(0),
  L_fragment=(Fragment**)malloc(0),
  L_atom=(Atom**)malloc(0);

  TElement pdb_class= c->getClass();
  TMOL moltype;
  Segment *virtual_segment;
  int end=c->getLimit();

  if(end<=0)
    return;

  c->initAll();
  pdbIter *son;

  do
  {
	  moltype= ((PDB_Contained*)(c->getCurrent()))->getMolType();
	  if( (moltype==tmol_protein && include_protein) ||  (moltype==tmol_nacid && include_nacid) || (moltype==tmol_smol && include_smol) )
		  cont++;
  } while(c->next()!=false);

  switch(pdb_class)
  {
    case pdb_world:
      end_macro=cont;
      L_macro=(Macromolecule**)realloc(L_macro,sizeof(Macromolecule*)*cont);
      pos_macro=0;
      break;

    case pdb_macro:
      end_molecule=cont;
      L_molecule=(Molecule**)realloc(L_molecule,sizeof(Molecule*)*cont);
      pos_molecule=0;
      break;

    case pdb_protein:
    case pdb_nacid:
      end_chain=cont;
      L_chain=(Chain**)realloc(L_chain,sizeof(Chain*)*cont);
      pos_chain=0;
      break;

    case pdb_chain:
      end_segment=cont;
      L_segment=(Segment**)realloc(L_segment,sizeof(Segment*)*cont);
      pos_segment=0;
      break;

    case pdb_segment:
       	if(c->getName()[0] != 'V')
    	{
    		end_fragment=cont;
    		L_fragment=(Fragment**)realloc(L_fragment,sizeof(Fragment*)*cont);
    	}
    	pos_fragment=0;
      break;

    case pdb_smol:
    	if(special_iter)
    	{
        	L_segment=(Segment**)realloc(L_segment,sizeof(Segment*)*(end_segment+1));
        	virtual_segment=new Segment((char *)"V");
    		virtual_segment->add(c);
    		L_segment[end_segment]=virtual_segment;
    		end_segment++;
    	}
    	if(!(L_fragment=(Fragment**)realloc(L_fragment,sizeof(Fragment*)*(end_fragment+1))))
    		fprintf(stderr,"L_fragment NOT allocated by realloc (end_fragment) %d)\n",end_fragment);
    	L_fragment[end_fragment]=(Fragment*)c;
    	end_fragment++;
    	// fall through - a segment also lists its atoms
    case pdb_residue:
    case pdb_nucleotide:
      end_atom=cont;
      L_atom=(Atom**)realloc(L_atom,sizeof(Atom*)*cont);
      pos_atom=0;
      break;
	default:
	  break;
  }

  c->initAll();
  i=0;
  do{
	  moltype= ((PDB_Contained*)(c->getCurrent()))->getMolType();
	 if( (moltype==tmol_protein && include_protein) ||  (moltype==tmol_nacid && include_nacid) || (moltype==tmol_smol && include_smol) )
	 {
			switch(pdb_class)
			{
			case pdb_world:
			  L_macro[i++]=(Macromolecule*)c->getCurrent();
			  break;

			case pdb_macro:
			  L_molecule[i++]=(Molecule*)c->getCurrent();
			  break;

			case pdb_protein:
			case pdb_nacid:
			  L_chain[i++]=(Chain*)c->getCurrent();
			  break;

			case pdb_chain:
				L_segment[i++]=(Segment*)c->getCurrent();
				break;

			case pdb_segment:
				if(c->getName()[0] != 'V') // Pablo fixed bug: L_fragment should only be assigned if it is a "non-virtual" segment
										   // Segment name is always "Segment" unless it be a Virtual_segment ('V')
					L_fragment[i++]=(Fragment*)c->getCurrent();
				break;

			case pdb_smol:
			case pdb_residue:
			case pdb_nucleotide:
				L_atom[i++]=(Atom*)c->getCurrent();
				break;
			default:
			  break;
			}
			if(pdb_class!=pdb_residue && pdb_class!=pdb_nucleotide && pdb_class!=pdb_smol)
			{
				son= new pdbIter((PDB_Container*)c->getCurrent(),include_smol,include_nacid, include_protein,in_special_iter);
				add(son);
				son->special_iter=false; // its virtual segments are now in this iterator's list
				delete son;
			}
	 }

  }while(c->next()!=false);
  c->initAll();
}

void pdbIter::clean_virtual()
{
	int i;
	if(special_iter)
		for(i=0; i< end_segment;i++)
		{
			Segment *s=L_segment[i];
			if(s->getName()[0] == 'V')
			{
				s->removeAll();
				delete s;
			}
		}
	special_iter=false; // done: the destructor must not delete them again
}

pdbIter::~pdbIter()
{
  clean_virtual(); // the virtual segments made for small molecules (special_iter only)


  free(L_macro);
  free(L_chain);
  free(L_molecule);
  free(L_segment);
  free(L_fragment);
  free(L_atom);
}

// Appends other's lists to this iterator's, in order. Used by the constructor to merge each
// child's lists, so it runs once per container level for every atom: the lists are copied
// with memcpy (it walked them with get_X()/next_X() calls before). Like the old loops, it
// leaves other's positions at the end of each non-empty list.
template <class T>
static void append_list(T **&dst, int &dst_end, T **src, int src_end, int &src_pos)
{
	if(src_end <= 0)
		return;
	dst = (T **) realloc(dst, sizeof(T *) * (dst_end + src_end));
	memcpy(dst + dst_end, src, sizeof(T *) * src_end);
	dst_end += src_end;
	src_pos = src_end;
}

void pdbIter::add(pdbIter *other)
{
	append_list(L_macro, end_macro, other->L_macro, other->end_macro, other->pos_macro);
	append_list(L_molecule, end_molecule, other->L_molecule, other->end_molecule, other->pos_molecule);
	append_list(L_chain, end_chain, other->L_chain, other->end_chain, other->pos_chain);
	append_list(L_segment, end_segment, other->L_segment, other->end_segment, other->pos_segment);
	append_list(L_fragment, end_fragment, other->L_fragment, other->end_fragment, other->pos_fragment);
	append_list(L_atom, end_atom, other->L_atom, other->end_atom, other->pos_atom);
}

bool pdbIter::operator ++ (int)
{
  return next_atom();

};

bool pdbIter::operator -- (int)
{
   return back_atom();
};

int pdbIter::num_macro()
{
 return end_macro;
}

int pdbIter::num_chain()
{
 return end_chain;
}

int pdbIter::num_molecule()
{
 return end_molecule;
}

int pdbIter::num_segment()
{
 return end_segment;
}



Macromolecule* pdbIter::get_macro()
{
 if(pos_macro>=0 && pos_macro<end_macro)
   return ((Macromolecule*)L_macro[pos_macro]);
 else
  return NULL;
}

Chain* pdbIter::get_chain()
{
 if(pos_chain>=0 && pos_chain<end_chain)
   return ((Chain*)L_chain[pos_chain]);
 else
   return NULL;
}

Molecule* pdbIter::get_molecule()
{
 if(pos_molecule>=0 && pos_molecule<end_molecule)
   return ((Molecule*)L_molecule[pos_molecule]);
 else
    return NULL;
}

Segment* pdbIter::get_segment()
{
 if(pos_segment>=0 && pos_segment<end_segment)
   return ((Segment*)L_segment[pos_segment]);
 else
    return NULL;
}



bool pdbIter::next_macro()
{
 if(pos_macro<end_macro)
 {
   pos_macro++;
   return true;
 }
 return false;
}

bool pdbIter::next_chain()
{
 if(pos_chain<end_chain)
 {
   pos_chain++;
   return true;
 }
 return false;
}

bool pdbIter::next_molecule()
{
 if(pos_molecule<end_molecule)
 {
   pos_molecule++;
   return true;
 }
 return false;
}

bool pdbIter::next_segment()
{
 if(pos_segment<end_segment)
 {
   pos_segment++;
   return true;
 }
 return false;
}



bool pdbIter::gend_macro()
{
 if(pos_macro<end_macro)
   return false;

 return true;
}

bool pdbIter::gend_chain()
{
 if(pos_chain<end_chain)
   return false;

 return true;
}

bool pdbIter::gend_molecule()
{
 if(pos_molecule<end_molecule)
   return false;

 return true;
}

bool pdbIter::gend_segment()
{
 if(pos_segment<end_segment)
   return false;

 return true;
}





bool pdbIter::ginit_macro()
{
 if(pos_macro<0)
   return true;

 return false;
}
bool pdbIter::ginit_chain()
{
 if(pos_chain<0)
   return true;

 return false;
}
bool pdbIter::ginit_molecule()
{
 if(pos_molecule<0)
 return true;

return false;
}
bool pdbIter::ginit_segment()
{
 if(pos_segment<0)
   return true;

 return false;
}
bool pdbIter::ginit_fragment()
{
 if(pos_fragment<0)
   return true;

 return false;
}
bool pdbIter::ginit_atom()
{
 if(pos_atom<0)
   return true;

 return false;
}

bool pdbIter::back_macro()
{
 if(pos_macro>=0)
 {
   pos_macro--;
   return true;
 }
 return false;
}

bool pdbIter::back_chain()
{
 if(pos_chain>=0)
 {
   pos_chain--;
   return true;
 }
 return false;
}

bool pdbIter::back_molecule()
{
 if(pos_molecule>=0)
 {
   pos_molecule--;
   return true;
 }
 return false;
}

bool pdbIter::back_segment()
{
 if(pos_segment>=0)
 {
   pos_segment--;
   return true;
 }
 return false;
}

bool pdbIter::back_fragment()
{
 if(pos_fragment>=0)
 {
   pos_fragment--;
   return true;
 }
 return false;
}

bool pdbIter::back_atom()
{
 if(pos_atom>=0)
 {
   pos_atom--;
   return true;
 }
 return false;
}




