/***************************************************************************
                          Condition.cpp  -  description
                             -------------------
    begin                : Fri Aug 6 2004
    copyright            : (C) 2004 by Jose Ignacio Garzon
    email                :
 ***************************************************************************/

/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/
#include <stdio.h>

#include <stdlib.h>
#include <string.h>

#include "Condition.h"



Condition::Condition(int lP,int hP,int lS,int hS,int lCh,int hCh,int lR,int hR,int lA,int hA)
{
  lowP=lP;
  highP=hP;
  lowS=lS;
  highS=hS;
  lowCh=lCh;
  highCh=hCh;
  lowR=lR;
  highR=hR;
  lowA=lA;
  highA=hA;
  atoms=(char**)malloc(sizeof(char*)*0);
  limit=0;
}

Condition::~Condition()
{
  for(int i=0;i<limit;i++)
    free(atoms[i]);
  free(atoms);
}

// True when pos falls inside the [low, high] interval, where -1 means that end
// is open and therefore matches anything.
//
// The five isValidP/isValidS/isValidCh/isValidR/isValidA members below were this
// same test written out once per interval, differing only in which pair of
// members they read, so the pair is passed in and the test lives here once. It
// is a free function rather than a member because it needs nothing but its three
// arguments; the members keep their signatures because Conditions calls them by
// name.
static bool in_interval(int low, int high, int pos)
{
  if(low==-1)
  {
    if(high==-1)
      return true;
    else
      if(high>=pos)
        return true;
      else
        return false;
  }
  else
  {
    if(high==-1)
      if(low<=pos)
        return true;
      else
        return false;
    else
      if(high>=pos && low<=pos)
        return true;
      else
        return false;
  }
}

bool Condition::isValidP(int pos)
{
  return in_interval(lowP, highP, pos);
}

bool Condition::isValidS(int pos)
{
  return in_interval(lowS, highS, pos);
}

bool Condition::isValidCh(int pos)
{
  return in_interval(lowCh, highCh, pos);
}

bool Condition::isValidR(int pos)
{
  return in_interval(lowR, highR, pos);
}


bool Condition::isValidA(int pos)
{
  return in_interval(lowA, highA, pos);
}

void Condition::add(const char *cad)
{
  atoms=(char**)realloc(atoms,sizeof(char*)*limit + sizeof(char*));
  atoms[limit]=(char*)malloc(sizeof(char)*6);
  strcpy(atoms[limit],cad);
  limit++;
}

bool Condition::fitCondition(int posP,int posS,int posCh, int posR, int posA, char *cad)
{
  bool out=false;
  if( isValidP(posP) && isValidS(posS) && isValidCh(posCh) && isValidR(posR) && isValidA(posA))
  {
	 if(limit<=0)
		 return true;

    for(int i=0;i<limit && out==false ;i++)
    {
      if(strcmp(cad,atoms[i])==0)
      {
          out=true;
      }
    }
  }

  return out;
}


Conditions::Conditions()
{
  list=(Condition**)malloc(sizeof(Condition*)*0);
  limit=0;
}
Conditions::~Conditions()
{
  for(int i=0;i<limit;i++)
  	delete list[i]; // Condition objects are created with new (runs ~Condition)
  free(list);
}
void Conditions::clear()
{
  free(list);
  list=NULL;
  limit=0;
}
void Conditions::add(Condition *c)
{
 list=(Condition**)realloc(list,sizeof(Condition*)*limit + sizeof(Condition*));
 list[limit]=c;
  limit++;
}

Condition * Conditions::getCondition(int i)
{
  return list[i];
}
