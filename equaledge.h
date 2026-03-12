/* ===============================================*/
/*         header file for C calling fortran      */
/*             subroutines or funtions            */
/* ===============================================*/

//  pmlf_f2c.h -- 

#ifndef _EQUALEDGE_H_
#define _EQUALEDGE_H_

//#define FORTRAN(x) x##_

void equaledge(long mxnodes, long mxeles, long mxedges, long mxtran,long mxequal,
    long *equalflag,long i,long *ke,long (*l)[4],long iqfo[],long ip[],long (*iedge)[4],
    long *equaltmp,long mtl,long *numedgetri);

#endif
