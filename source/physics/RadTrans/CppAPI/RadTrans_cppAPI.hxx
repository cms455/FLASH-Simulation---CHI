#ifndef RADTRANS_CPPAPI_H
#define RADTRANS_CPPAPI_H

#include "Flash.h"
#ifndef MGDR_NONREP_MAXLOCS
#define MGDR_NONREP_MAXLOCS 1
#endif

extern "C"
{
   void rt_mgdEFromT(int &blockID, int axis[3], double &trad, double *tradActual=NULL);
   void rt_mgdUFromT(double &trad, double urad[MGDR_NONREP_MAXLOCS]);
   void rt_mgdSetBC(int &ig, int *bcTypes=NULL, double *bcValues=NULL, int *f=NULL, int *bcType=NULL, double *bcValue=NULL);
}

#else
#endif
