//
//cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
//.....This code is to transform information in file of....................c
//.......................'***.xyz' & '***.ipat' longo.......................c
//............information stored in files of '***.mommax' and '***.edge'...c
//...........................for RWG-based MoM.............................c  
//................The computaional complexity is NlogN.....................c
//................Hpsort in Numerical Recipe is uesed......................c
//.....................Written by Xin-Qing Sheng...........................c
//...........................May 14, 1999..................................c
//............Rewised to C plus plus version by Xiao-Min Pan...............c
//..........................April 3, 2005..................................c
//====================================================================
//
//
//====================================================================
//#include "tesscvt.h"
//#include "Mem.h"
//#include "f2c.h"
#include "convert.h"
#include "adjustnorm.h"
#include "io.h"
#include "geominfo.h"
#include "timer.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

const long M = 7;
const long NSTACK = 50;

void QuickSortFloatInt(long n, float *arr, long *brr) {

  long i,ir,j,k,l=0,istack[50],jstack=0;
  float a, tmpa;
  long b,tmpb;

  ir = n-1;
  
  for (;;) {
    if (ir-l < M) {
      for (j=l+1;j<=ir;j++) {
	a=arr[j];
	b=brr[j];
	for (i=j-1;i>=0;i--) {
	  if (arr[i] <= a) break;
	  arr[i+1]=arr[i];
	  brr[i+1]=brr[i];
	}
	arr[i+1]=a;
	brr[i+1]=b;
      }
      if (!jstack) {
	//free_ivector(istack,1,NSTACK);
	return;
      }
      ir=istack[jstack];
      l=istack[jstack-1];
      jstack -= 2;
    } else {
      k=(l+ir) >> 1;

      SWAP(arr[k],arr[l+1],tmpa);
      SWAP(brr[k],brr[l+1],tmpb);

      if (arr[l+1] > arr[ir]) {
	SWAP(arr[l+1],arr[ir],tmpa);
	SWAP(brr[l+1],brr[ir],tmpb);
      }
      if (arr[l] > arr[ir]) {
	SWAP(arr[l],arr[ir],tmpa);
	SWAP(brr[l],brr[ir],tmpb);
      }
      if (arr[l+1] > arr[l]) {
	SWAP(arr[l+1],arr[l],tmpa);
	SWAP(brr[l+1],brr[l],tmpb);
      }
      i=l+1;
      j=ir;
      a=arr[l];
      b=brr[l];
      for (;;) {
	do i++; while (arr[i] < a);
	do j--; while (arr[j] > a);
	if (j < i) break;
	SWAP(arr[i],arr[j],tmpa);
	SWAP(brr[i],brr[j],tmpb);
      }
      arr[l]=arr[j];
      arr[j]=a;
      brr[l]=brr[j];
      brr[j]=b;
      jstack += 2;
      if (jstack > NSTACK) {
	printf("NSTACK too small in sort2\n");
	exit(0);
      }
      if (ir-i+1 >= j-l) {
	istack[jstack]=ir;
	istack[jstack-1]=i;
	ir=j-1;
      } else {
	istack[jstack]=j-1;
	istack[jstack-1]=l;
	l=i;
      }
    }
  }
}


long FltLocate(float *xx, long n, float x){
  
  long ju,jm,jl;
  long ascnd;
  
  jl=0;
  ju=n;
  ascnd=(xx[n-1] > xx[0]);
  if((ascnd && ((xx[0] > x) || (xx[n-1]<x ))) ||
   ((!ascnd) &&((xx[0] < x) || (xx[n-1]>x )))) return -1;//(*j)=-1;
  else{
    while (ju-jl > 1) {
      jm=(ju+jl) >> 1;
      if(x>=xx[jm] == ascnd) jl=jm;
      else ju=jm;
    }
    return jl;
  } 

}

long SameEdg(long *piEdg1, long *piEdg2){
  long nod1max,nod1min,nod2max,nod2min;
  if (piEdg1[0] > piEdg1[1]) {
    nod1max = piEdg1[0];
    nod1min = piEdg1[1];
  } else{
    nod1min = piEdg1[0];
    nod1max = piEdg1[1];
  }
  if (piEdg2[0] > piEdg2[1]) {
    nod2max = piEdg2[0];
    nod2min = piEdg2[1];
  } else{
    nod2min = piEdg2[0];
    nod2max = piEdg2[1];
  }
  if( (nod1max) == nod2max && (nod1min == nod2min)) return(0);
  else return (-1);

}

long EdgCurSrc(InfoEdgPth *oldpth, float *pfEdgTag, long *piEdgIdx, long (*ppiEdgPth)[4], 
     long (*ppiEdgCurSrc)[3]){

  long i,j, k, p,q, i2;
  float *pfCurSrc, m,n, fKey;
  
  pfCurSrc = NULL;
  
  CEMS_MALLOC1D(pfCurSrc, (oldpth->nsrc), float, i);

  for(i=0;i<(oldpth->nedg);i++){
    m = (float)ppiEdgPth[i][0];
    n = (float)ppiEdgPth[i][1];
    //FORTRAN(edgkey)(&m, &n, (pfEdgTag+i));
    edgkey(&m, &n, (pfEdgTag+i));
  }
  for(i=0;i<(oldpth->nedg);i++) piEdgIdx[i]=i;

  QuickSortFloatInt((oldpth->nedg), pfEdgTag, piEdgIdx);

  for(i=0;i<(oldpth->nsrc);i++){
    m = (float)ppiEdgCurSrc[i][0];
    n = (float)ppiEdgCurSrc[i][1];
    //FORTRAN(edgkey)(&m, &n, (pfCurSrc+i));
    edgkey(&m, &n, (pfCurSrc+i));
  }

  for(i=0;i<(oldpth->nsrc);i++){
    fKey = pfCurSrc[i];
    j = FltLocate(pfEdgTag, (oldpth->nedg), fKey);
    if(j<0) printf(" EdgCurSrc: Wrong When LocateEdg %ld\n", i);
    else{
      k = piEdgIdx[j];
      if( SameEdg(ppiEdgPth[k], ppiEdgCurSrc[i] ) ==0){
        i2 = i<<1;
	oldpth->edgsrc[i2] = k;
	oldpth->edgsrc[i2+1] = ppiEdgCurSrc[i][2];
      }	else{// printf(" EdgCurSrc: Wrong When Find Edg %d\n", i);
        p=j;
        q=j;
        while( (pfEdgTag[j] - pfEdgTag[p])< 1.0e-6 ) p--;
        while( (pfEdgTag[q] - pfEdgTag[j])< 1.0e-6 ) q++;
	for(j=p; j<q; j++){
	  k = piEdgIdx[j];
	  if( SameEdg(ppiEdgPth[k],ppiEdgCurSrc[i]) ==0) {
	    i2 = i<<1;
	    oldpth->edgsrc[i2] = k;
	    oldpth->edgsrc[i2+1] = ppiEdgCurSrc[i][2];
	    j = q+5;
	  }	/* if() */
	}	/* for(j=m;j<n) */
	if (j != (q+5)) printf(" EdgCurSrc: Wrong When Find Edg %ld\n", i);
      }		/* m!=n */
    }		/* if( m != n) */
  }

  CEMS_FREE1D(pfCurSrc);
  return(0);
}

long CdbPth(char *pchOut, InfoEdgPth *oldpth, float *ppfNodCrd,
    PATCH *psPthNod, long *piEdgCurSrc, double *dOrgAvgLen, long iInChkFlg, double *dMem){

  long i, j,iMaxNod, iMaxEdg, iMaxTrn, iMaxPth, iMaxEql, iChkFlg,
  *piEdgIdx,           // unsorted index of edges
  *piSrtIdx,           // sorted index of edges
  *pip,                //
  *piEqlFlg;

  float *pfSrtTag;  // sorted tags for pfEdgTag, to find which edges have same nodes

  piEdgIdx	= NULL;
  piSrtIdx	= NULL;
  pip		= NULL;
  piEqlFlg	= NULL;
  pfSrtTag	= NULL;

  iMaxNod = oldpth->nnod;
  iMaxPth = oldpth->npth;
  //==================================================================
  //allocate memory
  //==================================================================
  iMaxEql = 1024;
  piEqlFlg = (long*) malloc(iMaxEql*sizeof(long));
  iMaxTrn=3*iMaxPth;
  iMaxEdg=iMaxTrn;
  piEdgIdx = (long*) malloc(iMaxTrn*sizeof(long));
  piSrtIdx = (long*) malloc(iMaxTrn*sizeof(long));
  pip = (long*) malloc(iMaxTrn*sizeof(long));
  pfSrtTag = (float*) malloc(iMaxTrn*sizeof(float));
  i = (iMaxTrn<<2) *sizeof(long);
  //(oldpth->edgnodpth) = (long*) malloc(i);
  i = iMaxTrn;
  CEMS_MALLOC1D((oldpth->edgnodpth), i, PATCH, j)
    (*dMem) += j;

  //=================================================================
  //Call fortran function to convert geom information
  //=================================================================

  convert(iMaxNod, iMaxPth, &iMaxEdg, iMaxTrn, iMaxEql,
      (float (*)[3])ppfNodCrd, (long (*)[4])(&(psPthNod[0].N1)), pfSrtTag,
      piEdgIdx, piSrtIdx, pip, piEqlFlg, (long(*)[4])(oldpth->edgnodpth), &(oldpth->nbrd));
  oldpth -> nedg = iMaxEdg;

  CvtIdxCFort(-1, iMaxEdg,iMaxPth, oldpth->edgnodpth, psPthNod);

  i = iMaxPth;	// the forth elements is the type of media
  CEMS_MALLOC1D( (oldpth -> pthedg),i, PATCH, j) ;
  PthNod2PthEdg(iMaxEdg, iMaxPth, oldpth->edgnodpth, psPthNod, oldpth->pthedg);

  //================================================================= 
  // Check Normal directions of Areas
  //================================================================= 
  if( iInChkFlg == 0) iChkFlg = 0;
  else
  {

  iChkFlg = AdjustNorm(pchOut, iMaxNod, iMaxPth, iMaxEdg, oldpth->nbrd,
      (long (*)[4])&(psPthNod[0].N1),
      (long (*)[4])&(oldpth->pthedg[0].N1), (long (*)[4])&(oldpth->edgnodpth[0].N1),
      (float(*)[3])ppfNodCrd );

  iChkFlg = CheckNorm(pchOut, iMaxPth, iMaxEdg, (long (*)[4])&(psPthNod[0].N1),
      (long (*)[4])&(oldpth->edgnodpth[0].N1));
  }
  
  if(oldpth->nsrc >0){
    EdgCurSrc(oldpth, pfSrtTag, piEdgIdx, (long(*)[4])(oldpth->edgnodpth), 
	(long(*)[3])piEdgCurSrc);
  }

  CEMS_FREE1D(piEdgIdx);
  CEMS_FREE1D(piSrtIdx);
  CEMS_FREE1D(pip);
  CEMS_FREE1D(pfSrtTag);
  CEMS_FREE1D(piEqlFlg);
  if( iChkFlg != 0 ) return(iChkFlg);

  CEMS_MALLOC1D( (oldpth -> edglen),iMaxEdg, float, j) ;

  PthEdgLen(iMaxEdg, iMaxPth, oldpth->edgnodpth,
      (float (*)[3])ppfNodCrd, psPthNod, oldpth->edglen);

  ShapeOfPatch(pchOut, oldpth);

  (*dOrgAvgLen) = AvgEdgLen(oldpth->nedg, oldpth->edglen);

  return(0);

}
