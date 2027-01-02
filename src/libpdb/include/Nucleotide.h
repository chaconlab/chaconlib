/*
 * Nucleotide.h
 *
 *  Created on: Feb 5, 2010
 *      Author: nacho
 */

#ifndef NUCLEOTIDE_H_
#define NUCLEOTIDE_H_

 #include "Fragment.h"





/**
 *An aminoacid inside a protein. Stores a set of atoms
 *For more information about functionability see classes Contained and Container
 */
class Nucleotide : public Fragment
{
public:

	///Constructor
	///@param name: name of the object created
	Nucleotide( const Tname name, int in_nid=0, int in_npos=0, char i_letter=' ' ) ;

	///Copy Constructor
	///@param old: Reference object to make the copy
	///@param with_elements: If true , it copies the array of elements in the buffer of the new object, otherwise the buffer is empty
	Nucleotide( Nucleotide * old ,bool with_elements=true);



  //Possibly neccessary

  ///Returns the class of the object.
  TElement getClass();

  /// Returns the Molecule type that contains the object
  TMOL getMolType();

};

#endif /* NUCLEOTIDE_H_ */
