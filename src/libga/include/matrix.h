/*
 * matrix.h
 *
 *  Created on: November 18, 2011
 *      Author: Pieter Chys
 */

#ifndef MATRIX_H_
#define MATRIX_H_



class Matrix {
	public:
		Matrix(int i,int j);
		~Matrix();												//	virtual normally in front

		void copy(int x,int y,double **input, int diff_x, int diff_y);
		void dihedral(int i,int j);

		double **el;
		int 	size_x;
		int     size_y;





	private:


};



#endif /* MATRIX_H_ */
