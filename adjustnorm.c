//
//
//
#include "geominfo.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

void ErrorOut(FILE *fp, long* iPth,long* iEdg){
  long i,j;

  i = (*iPth) +1;
  j = (*iEdg) +1;
  fprintf(fp,"%10ld, %10ld\n",i,j);
}

// check normal direction of all patches comformal
long CheckNorm(char *pchFilNam, long iMaxPth, long iMaxEdg, long (*ppiPthNod)[4],
    long (*ppiEdgPth)[4]){

  long i,j,iFlg, iTmpFlg1;
  long piEdg[2],piNod[3];
  FILE *fp;
  char pcTmp[256];

  strcpy(pcTmp, pchFilNam);
  strcat(pcTmp, "-norm.log\0");
  if((fp=fopen(pcTmp,"w"))==NULL){
    printf("Cannot open the file %s !\n", pcTmp);
    exit(0);
  }
  strcpy(pcTmp," Indexes Patch With Wrong Normal directions (Patch First, Edge Second)!\n");
  fprintf(fp,pcTmp);

  iFlg = 0;
  for(i=0; i< iMaxEdg; i++){
    j = ppiEdgPth[i][2] ;
    if(j >= iMaxPth) {
      printf(" Wrong Pth Number %ld \n",j);
      return(1);
    }
    if(j>=0){	// for boundary edges
      piNod[0] = ppiPthNod[j][0];
      piNod[1] = ppiPthNod[j][1];
      piNod[2] = ppiPthNod[j][2];
      if(((piNod[0] == ppiEdgPth[i][0])&&(piNod[1] == ppiEdgPth[i][1]))||
	 ((piNod[1] == ppiEdgPth[i][0])&&(piNod[2] == ppiEdgPth[i][1]))||
	 ((piNod[2] == ppiEdgPth[i][0])&&(piNod[0] == ppiEdgPth[i][1])) )
	iTmpFlg1 = 1;
      else{
	ErrorOut(fp, &j, &i);
	iFlg ++;
	//swap(ppiPthNod[j], &(ppiPthNod[j][1]) );
      }
    }
    j = ppiEdgPth[i][3] ;
    if(j >= iMaxPth) {
      printf(" Wrong Pth Number %ld \n",j);
      return(1);
    }
    if(j>=0){	// for boundary edges
      piNod[0] = ppiPthNod[j][0];
      piNod[1] = ppiPthNod[j][1];
      piNod[2] = ppiPthNod[j][2];
      if(((piNod[0] == ppiEdgPth[i][1])&&(piNod[1] == ppiEdgPth[i][0]))||
	 ((piNod[1] == ppiEdgPth[i][1])&&(piNod[2] == ppiEdgPth[i][0]))||
	 ((piNod[2] == ppiEdgPth[i][1])&&(piNod[0] == ppiEdgPth[i][0])) )
	iTmpFlg1 = 1;
      else{
	ErrorOut(fp, &j, &i);
	iFlg ++;
	//swap(ppiPthNod[j], &(ppiPthNod[j][1]) );
      }
    }
  }

  if(iFlg == 0 ) {
    strcpy(pcTmp,
	" ================ No Error For Normal directions ==============\n");
    fprintf(fp,pcTmp);
    fclose(fp);
    printf(pcTmp);
  }
  else {
    fclose(fp);
    strcpy(pcTmp,
	" \n=========== Errors For Normal directions Founded!! ===========\n");
    printf(pcTmp);
  }

  return(iFlg);

}


long XMulCrd(float *pfR1, float *pfR2, float *pfR12){
  
  pfR12[0] =pfR1[1]*pfR2[2] - pfR1[2]*pfR2[1];
  pfR12[1] =pfR1[2]*pfR2[0] - pfR1[0]*pfR2[2];
  pfR12[2] =pfR1[0]*pfR2[1] - pfR1[1]*pfR2[0];
  return(0);
  
}

long CrdAdd(long iJob, float *pA1, float *pA2){
  if((iJob) == -1){
    pA2[0] = pA2[0] - pA1[0];
    pA2[1] = pA2[1] - pA1[1];
    pA2[2] = pA2[2] - pA1[2];
  } else if((iJob) == 1){
    pA2[0] = pA2[0] + pA1[0];
    pA2[1] = pA2[1] + pA1[1];
    pA2[2] = pA2[2] + pA1[2];
  } else{
    printf("Wrong Input JOB %ld\n",iJob);
  }
  return(0);

}

long CrdDotF(float *pA1, float *pA2, float *fR){

  *fR =(pA1[0]*pA2[0]+pA1[1]*pA2[1]+pA1[2]*pA2[2]);

  return(0);

}

// find a reference patch with outward normal direction
long ReferencePatch(long iMaxPth, long iXyz, 
    long (*ppiPthNod)[4], long **ppiNewPthNod, float (*ppfNodCrd)[3], float **ppfPthCtr, long (*ppiPthEdg)[4])
{

  long i, j, k, m, iCpyLen, iPthNrm;
  float fXmax, fMax;

  iCpyLen = 3 *sizeof(float);
  // find the patch whose center has maximum z coordinate
  fMax = ppfPthCtr[0][iXyz];
  j = 0;
  for(i = 1; i < iMaxPth; i++)
  {
    if(ppfPthCtr[i][iXyz] > fMax )
    {
      fMax = ppfPthCtr[i][iXyz];
      j = i;
    }
  }
  iPthNrm = j;
  i = j;
  // calculate normal direction of the j-th patch
  j = ppiPthNod[i][0] ;	// iN1
  k = ppiPthNod[i][1] ;	// iN2
  m = ppiPthNod[i][2] ;	// iN3
    

  memcpy(ppfPthCtr[0], ppfNodCrd[k], iCpyLen);	// iN2
  CrdAdd(-1,ppfNodCrd[j], ppfPthCtr[0]);	// iN2 - iN1
    
  memcpy(ppfPthCtr[1], ppfNodCrd[m], iCpyLen);	// iN3
  CrdAdd(-1,ppfNodCrd[k], ppfPthCtr[1]);	// iN3 - iN2

  XMulCrd(ppfPthCtr[0], ppfPthCtr[1], ppfPthCtr[2]);
  CrdDotF(ppfPthCtr[2], ppfPthCtr[2], &fMax); 

  fMax = sqrt (fMax);

  for(i = 0; i< 3; i++) ppfPthCtr[2][i] /= fMax;

  // iXyz component of normal direction should great or equal to zero
  if( ppfPthCtr[2][iXyz] <= 1.0e-3 )
  {
    if( ppfPthCtr[2][iXyz] < -1.0e-3 )
    {
      printf(" Normal direction should be corrected\n");
      memcpy(ppiNewPthNod[iPthNrm], ppiPthNod[iPthNrm], 4*sizeof(long) );	// iN2
      swap(ppiNewPthNod[iPthNrm], &(ppiNewPthNod[iPthNrm][1]) );
      swap(&(ppiPthEdg[iPthNrm][1]), &(ppiPthEdg[iPthNrm][2]) );
    }
    else 	// treating floating operations error
    {
      iPthNrm = -1;
    }
  }
  else
  {
    memcpy(ppiNewPthNod[iPthNrm], ppiPthNod[iPthNrm], 4*sizeof(long) );	// iN2
  }

  return iPthNrm;

}


// find the edge to start a recursion
long EdgeRecur(long piPthEdg[4])
{
  long i;

  for(i=0; i< 3; i++)
  {
    if(piPthEdg[i] < 0) break;
  }

  return i;

}

// find the patch to enter a recursion
long PthRecur(long iMaxPth, long (*ppiPthEdg)[4] )
{
  long i, j, k;

  for(i=0; i< iMaxPth; i++)
  {
    j = 0;
    for(k=0; k< 3; k++) if(ppiPthEdg[i][k] < 0) j ++;
    if(j>0 && j < 3) break;
  }

  return i;

}

// find local index of a node/edge in a patch 
long LocateNodofPatch(long m, long piPthNod[3])
{

  long i;
  for(i=0; i< 3; i++) if ( m == piPthNod[i] ) break;
  if(i == 3) return -1;
  else return i;

}

// Set the outward normal direction of a patch according the reference edge
long SetOnePatch(long piNod[2], long piPthNod[3], long piPthEdg[3])
{
  long i, j, k;

  i = LocateNodofPatch(piNod[1], piPthNod);
  if (i < 0)
  {
    printf("Wrong when LocateNodofPatch in SetOnePatch\n"); 
    printf("In SetOnePatch, n1=%10ld, n2=%10ld, patch, n1=%10ld, n2=%10ld, n3=%10ld\n",
	piNod[0], piNod[1], piPthNod[0], piPthNod[1], piPthNod[2]); 
    return -1;
  }
  j = i -1;
  if(j < 0) j += 3;

  k = i -2;
  if(k < 0) k += 3;

  if( piNod[0] == piPthNod[j] )
  {
     piPthNod[i] = piNod[0];
     piPthNod[j] = piNod[1];
     swap((piPthEdg+i), (piPthEdg+k));
  }

  return 0;

}

// Update normal directions of all patches recursively
// piInNod	: edge with correct direction
long RecursiveUpdatePatch(long *iRecurCnt, long iInEdg, long iInPth, long piInNod[2],
    long (*ppiPthNod)[4], long **ppiNewPthNod, long (*ppiPthEdg)[4], long (*ppiEdgPth)[4])
{
  long i, j, k, m, n, iEdg;

  long piEdgNod[2];
  long lt2;
  
  if(*iRecurCnt > 150) return 0;
  *iRecurCnt += 1;

  if(ppiNewPthNod[iInPth][0] < 0) printf("Wrong in RecursiveUpdatePatch\n");

  // transform the global index of the iInEdg-th to the local one
  k = iInEdg + 1;
  iEdg = LocateNodofPatch(k, ppiPthEdg[iInPth]);
  if(iEdg < 0) printf("Wrong When LocateNodofPatch\n");

  // the first reference edge
  k = iEdg - 1;
  if(k<0) k +=3;
  if( ppiPthEdg[iInPth][k] < 0)
  {

    ppiPthEdg[iInPth][k] = - ppiPthEdg[iInPth][k];
    piEdgNod[0] = ppiNewPthNod[iInPth][k];
    piEdgNod[1] = ppiNewPthNod[iInPth][(k+1)%3];
    //if(piEdgNod[1] == piInNod[0]) swap(piEdgNod, (piEdgNod+1));

    k = ppiPthEdg[iInPth][k] - 1;
    lt2 = ppiEdgPth[k][2];
    lt2 += ppiEdgPth[k][3];
    m = lt2 - iInPth;
    if( m >=0)
    {
      if(ppiNewPthNod[m][0] == -1) 
      {
	memcpy(ppiNewPthNod[m], ppiPthNod[m], 4*sizeof(long));
	if( SetOnePatch(piEdgNod, ppiNewPthNod[m], ppiPthEdg[m] ) == -1)
	{
	  printf("Wrong in SetOnePatch - Recursive, patch=%10ld\n", m);
	  printf(" n1=%10ld, n2=%10ld, Patch: n1=%10ld, n2=%10ld, n3=%10ld\n", 
	      piEdgNod[0], piEdgNod[1], ppiNewPthNod[m][0], ppiNewPthNod[m][1], ppiNewPthNod[m][2]);
	}
      }
      n = -k - 1;
      j = LocateNodofPatch(n, ppiPthEdg[m]);
      if(j < 0 || j > 2)
      {
	n = k + 1;
	j = LocateNodofPatch(n, ppiPthEdg[m]);
	if(j < 0 || j > 2)
	  printf("Wrong in LocateEdgofPatch: %10ld\n", k);
      }
	else
	  ppiPthEdg[m][j] = -ppiPthEdg[m][j];

      j = EdgeRecur( ppiPthEdg[m] );
      if(j < 3 )
      {
	RecursiveUpdatePatch(iRecurCnt, k,m, piEdgNod, ppiPthNod, ppiNewPthNod, ppiPthEdg, ppiEdgPth);
      }	// if piPthFlg[m] < 3
    }	// if (m >=0
  }	// if ppiPthEdg[iInPth][k] < 0

  // for the other reference edge
  k = iEdg + 1;
  if(k>=3) k -=3;

  if( ppiPthEdg[iInPth][k] < 0)
  {

    ppiPthEdg[iInPth][k] = - ppiPthEdg[iInPth][k];
    piEdgNod[0] = ppiNewPthNod[iInPth][k];
    piEdgNod[1] = ppiNewPthNod[iInPth][(k+1)%3];
    //if(piEdgNod[0] == piInNod[1]) swap(piEdgNod, (piEdgNod+1));

    k = ppiPthEdg[iInPth][k] - 1;
    lt2 = ppiEdgPth[k][2];
    lt2 += ppiEdgPth[k][3];
    m = lt2 - iInPth; 
    if( m >=0)
    {
      if(ppiNewPthNod[m][0] == -1)
      {
	memcpy(ppiNewPthNod[m], ppiPthNod[m], 4*sizeof(long));
	if( SetOnePatch(piEdgNod, ppiNewPthNod[m], ppiPthEdg[m] ) == -1)
	{
	  printf("Wrong in SetOnePatch - Recursive, patch=%10ld\n", m);
	  printf(" n1=%10ld, n2=%10ld, Patch: n1=%10ld, n2=%10ld, n3=%10ld\n", 
	      piEdgNod[0], piEdgNod[1], ppiNewPthNod[m][0], ppiNewPthNod[m][1], ppiNewPthNod[m][2]);
	}
      }
	n = -k - 1;
	j = LocateNodofPatch(n, ppiPthEdg[m]);
	if(j < 0 || j > 2)
	{
	  n = k + 1;
	  j = LocateNodofPatch(n, ppiPthEdg[m]);
	  if(j < 0 || j > 2)
	    printf("Wrong in LocateEdgofPatch: %10ld\n", k);
	}
	else
	  ppiPthEdg[m][j] = -ppiPthEdg[m][j];

      j = EdgeRecur( ppiPthEdg[m] );
      if(j < 3 )
      {
	RecursiveUpdatePatch(iRecurCnt, k, m, piEdgNod, ppiPthNod, ppiNewPthNod, ppiPthEdg, ppiEdgPth);
      }	// if (piPthFlg[m] < 3)
    }	// if (m >=0
  }	// if (piPthFlg[iInPth]< 3)
  return 0;

}

// Set normal directions of all patches
long SetNormal(long iMaxPth, long iMaxEdg, long iBrd, long (*ppiPthNod)[4], long iPthNrm,
    long **ppiNewPthNod, long (*ppiPthEdg)[4], long (*ppiEdgPth)[4])
{
  long i, j, k, m, n, piEdg[3], piNod[3], iFlg, piEdgNod[2];
  long iRecurCnt, iCnt;
  long lt2, lt3;

  iRecurCnt	= 0;

  // the ppiPthEdg[iPthNrm] has been updated, the ppiPthNod should be updated accordingly.
  memcpy(ppiPthNod[iPthNrm], ppiNewPthNod[iPthNrm], 4*sizeof(long));

  // check ppiPthEdg && ppiPthNod
  for(i=0; i< iMaxPth; i++) {
    for(k = 0 ; k< 3; k++) {
      j = k ;
      piEdgNod[0] = ppiPthNod[i][j];
      j = (k+1)%3;
      piEdgNod[1] = ppiPthNod[i][j];
      lt2 = piEdgNod[0];
      lt2 += piEdgNod[1];

      m = ppiPthEdg[i][k];
      lt3 = ppiEdgPth[m][0];
      lt3 += ppiEdgPth[m][1];

      if( lt2 != lt3 ){
	printf("PthEdg Information Wrong, pth=%10ld,edg=%2ld!\n", i, k);
	fflush(NULL);
      }
    }
  } 

  // use ppiPthEdg as indicator to record which edges have been visited
  // negative -- means not visited
  // positive -- means being visited
  // "-1" convert 0-based indexes to 1-based indexes
  for(i=0; i< iMaxPth; i++){
    for(k = 0 ; k< 3; k++)  ppiPthEdg[i][k] = - ppiPthEdg[i][k] - 1;
  }

  //---------------------------------------------------
  // Update ppiNewPthNod, correct corresponding normal directions
  //---------------------------------------------------

  iCnt = 0;
  while ( iPthNrm != iMaxPth) {
    iCnt += 1;

    iRecurCnt	= 0;
    // find which edge to update
    i = EdgeRecur( ppiPthEdg[iPthNrm] );
    if( i < 3){

      j = i ;
      piEdgNod[0] = ppiNewPthNod[iPthNrm][j];
      j = (i+1)%3;
      piEdgNod[1] = ppiNewPthNod[iPthNrm][j];

      ppiPthEdg[iPthNrm][i] = - ppiPthEdg[iPthNrm][i];
      k = ppiPthEdg[iPthNrm][i] - 1;
      lt2 = ppiEdgPth[k][2];
      lt2 += ppiEdgPth[k][3];
      m = lt2 - iPthNrm;

      if( m >= 0 ){
	if(ppiNewPthNod[m][0] == -1){
	  memcpy(ppiNewPthNod[m], ppiPthNod[m], 4*sizeof(long));
	  if( SetOnePatch(piEdgNod, ppiNewPthNod[m], ppiPthEdg[m] ) == -1) {
	    printf("Wrong in SetOnePatch - Recursive, patch=%10ld, iCnt=%10ld\n", m, iCnt);
	    printf(" n1=%10ld, n2=%10ld, Patch: n1=%10ld, n2=%10ld, n3=%10ld\n", 
		piEdgNod[0], piEdgNod[1], ppiNewPthNod[m][0], ppiNewPthNod[m][1], ppiNewPthNod[m][2]);
	    fflush(NULL);
	  }
	}

	// find the local index of the n-th edge in the m-th patch
	n = -k - 1; 
	j = LocateNodofPatch(n, ppiPthEdg[m]);
	if(j < 0 || j> 2){
	  n = k + 1;
	  j = LocateNodofPatch(n, ppiPthEdg[m]);
	  if(j < 0 || j > 2){
	    printf("Wrong in LocateEdgofPatch: %10ld\n", k);
	    fflush(NULL);
	  }
	}else{
	  ppiPthEdg[m][j] = -ppiPthEdg[m][j];
	}

	// find new patch to update
	j = EdgeRecur( ppiPthEdg[m] );
	if(j < 3 ){
	  RecursiveUpdatePatch(&iRecurCnt, k, m, piEdgNod, ppiPthNod, ppiNewPthNod, ppiPthEdg, ppiEdgPth);
	}
      }		// if (m >0)
    }		// if (piPthFlg [iPthNrm] < 3)

    iPthNrm = PthRecur(iMaxPth, ppiPthEdg);
    if(iPthNrm < 0 || iPthNrm > iMaxPth){
      printf("Wrong in PthRecur, function SetNormal, iPthNrm=%10ld \n", iPthNrm);
      fflush(NULL);
    }
  }

  for(i=0; i< iMaxPth; i++){
    for(k = 0 ; k< 3; k++)  ppiPthEdg[i][k] =  ppiPthEdg[i][k] - 1;
  }

  lt2 = 4 * sizeof(long);
  lt2 *= iMaxPth;
  memcpy(&(ppiPthNod[0][0]), &(ppiNewPthNod[0][0]), lt2 );

  // Update ppiEdgPth
  for(i=0; i< iMaxEdg; i++) {
    // first patch
    j = ppiEdgPth[i][2];
    if ( j >= 0) {
      piNod[0] = ppiPthNod[j][0];
      piNod[1] = ppiPthNod[j][1];
      piNod[2] = ppiPthNod[j][2];
      if( ((piNod[0] == ppiEdgPth[i][0])&&(piNod[1] == ppiEdgPth[i][1]))||
	  ((piNod[1] == ppiEdgPth[i][0])&&(piNod[2] == ppiEdgPth[i][1]))||
	  ((piNod[2] == ppiEdgPth[i][0])&&(piNod[0] == ppiEdgPth[i][1])) ) {
	iFlg = 1;
      } else {
	swap( ppiEdgPth[i], &(ppiEdgPth[i][1]));
      }
    } else {
      // second patch
      j = ppiEdgPth[i][3];
      if( j< 0 ) printf("Wrong when Update normal direction of ppiEdgPth\n");

      piNod[0] = ppiPthNod[j][0];
      piNod[1] = ppiPthNod[j][1];
      piNod[2] = ppiPthNod[j][2];
      if( ((piNod[0] == ppiEdgPth[i][1])&&(piNod[1] == ppiEdgPth[i][0]))||
	  ((piNod[1] == ppiEdgPth[i][1])&&(piNod[2] == ppiEdgPth[i][0]))||
	  ((piNod[2] == ppiEdgPth[i][1])&&(piNod[0] == ppiEdgPth[i][0])) ) {
	iFlg = 1;
      } else {
	swap( ppiEdgPth[i], &(ppiEdgPth[i][1]));
      }	// else

    }	// else

  }	// for (i

  // Update ppiPthEdg
  PthNod2PthEdg(iMaxEdg, iMaxPth, (PATCH*)&(ppiEdgPth[0][0]),(PATCH*)&(ppiPthNod[0][0]), (PATCH*)&(ppiPthEdg[0][0]) );


  return 0;

}

// Adjust the outward normal direction
long AdjustNorm(char *pchFilNam, long iMaxNod, long iMaxPth, long iMaxEdg, long iBrd, 
    long (*ppiPthNod)[4],
    long (*ppiPthEdg)[4], long (*ppiEdgPth)[4], float (*ppfNodCrd)[3]){

  long i, j, k, m, iPthNrm, piFlg[3], **ppiNewPthNod;
  float **ppfPthCtr;

  ppfPthCtr	= NULL;
  ppiNewPthNod	= NULL;

  i = iMaxPth;
  j = 3;
  CEMS_MALLOC2D( ppfPthCtr, i, j, float, k, m);
  i = iMaxPth;
  j = 4;
  CEMS_MALLOC2D( ppiNewPthNod, i, j, long, k, m);

  for(i=0; i< iMaxPth; i++){
    for(j=0; j< 4; j ++) ppiNewPthNod[i][j] = -1;
  }

  // calculate center of each patch
  for(i = 0; i < iMaxPth; i++) {
    for(m=0; m<3; m++) ppfPthCtr[i][m] = 0.0;
    for(j = 0; j < 3; j++) {
      k = ppiPthNod[i][j] ;
      for(m=0; m<3; m++) ppfPthCtr[i][m] += ppfNodCrd[k][m];
    } 

    for(m=0; m<3; m++) ppfPthCtr[i][m] /= 3.0;

  }

  // Find a patch with outward normal direction
  piFlg[2] = ReferencePatch(iMaxPth, 2, ppiPthNod, ppiNewPthNod, ppfNodCrd, ppfPthCtr, ppiPthEdg);
  
  if( piFlg[2] >= 0){
     iPthNrm = piFlg[2];
  } else {
    piFlg[1] = ReferencePatch(iMaxPth, 1, ppiPthNod, ppiNewPthNod, ppfNodCrd, ppfPthCtr, ppiPthEdg);
    
    if( piFlg[1] >= 0) {
      iPthNrm = piFlg[1];
    } else {
      piFlg[0] = ReferencePatch(iMaxPth, 0, ppiPthNod, ppiNewPthNod, ppfNodCrd, ppfPthCtr, ppiPthEdg);
    
      if( piFlg[0] >= 0) {
	iPthNrm = piFlg[0];
      } else {
	printf(" \nNormal direction is not handled correctly\n");
	CEMS_FREE2D(ppfPthCtr);
	fflush(NULL);
	return -1;
      }
      
    }
    
  }

  // Set outward normal directions  
  i = SetNormal(iMaxPth, iMaxEdg, iBrd, ppiPthNod, iPthNrm, ppiNewPthNod, ppiPthEdg, ppiEdgPth);

  CEMS_FREE2D(ppfPthCtr);
  CEMS_FREE2D(ppiNewPthNod);

  return 0;

}

