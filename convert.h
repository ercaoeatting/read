/* ===============================================*/
/*         header file for C calling fortran      */
/*             subroutines or funtions            */
/* ===============================================*/

//  pmlf_f2c.h -- 

#ifndef _CONVERT_H_
#define _CONVERT_H_

//#define FORTRAN(x) x##_

void edgkey(float *rt1, float *rt2, float *rkey);
void convert(long mxnodes,long mxeles, long *mxedges, long mxtran,
    long mxequal,float (*nodcrd)[3],long (*l)[4],float *rp,long *iqof,long *iqfo,
    long *ip,long *equalflag,long (*iedge)[4], long *nbrd);

//void equaledge(long mxnodes, long mxeles, long mxedges, long mxtran,long mxequal,
//    long *equalflag,long i,long *ke,long (*l)[4],long iqfo[],long ip[],long (*iedge)[4],
//    long *equaltmp,long mtl,long *numedgetri);

void edgenode(long mxnodes, long mxeles, long mxedges, long mxtran,
    long (*l)[4],long *iqfo,long *itmp,long *ied,long *kd1,long *kd2,long *iflagd);

#endif
