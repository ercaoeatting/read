/* Function to Get Information of Patches
 *
 */ 
#include "geominfo.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

//extern const double d2M;
const double d2M = 9.54e-7;

ArrFlt *ArrFltCreate( ){
  ArrFlt *flt = (ArrFlt*) malloc (sizeof(ArrFlt));
  flt -> lev	= 0;
  flt -> used	= 0;
  flt -> pos	= NULL;
  flt -> arr	= NULL;

  return(flt);

}

void ArrFltDestroy( ArrFlt **flt){
  long i, lev;
  
  (*flt) -> used = 0;
  lev = (*flt) -> lev;
  if((*flt) -> pos != NULL){
    free( (*flt) -> pos );
    (*flt) -> pos = NULL;
  }
  for(i=0;i<lev;i++) {
    if((*flt) -> arr[i] != NULL){
      free( (*flt) -> arr[i] );
      (*flt) -> arr[i] = NULL;
    }
  }
  free((*flt)->arr);
  (*flt) -> arr = NULL;
  free((*flt));
  (*flt) = NULL;
  
}

// Create struct InfoEdgPth
InfoEdgPth *InfoEdgPthCreate(){
  InfoEdgPth *pth = (InfoEdgPth*) malloc (sizeof(InfoEdgPth));
  pth -> nnod	= 0;
  pth -> npth	= 0;
  pth -> nedg	= 0;
  pth -> nbrd	= 0;
  pth -> nsrc	= 0;
  pth -> edgsrc	= NULL;
  pth -> edglen = NULL;
  pth -> pthedg = NULL;
  pth -> edgnodpth = NULL;
  return (pth);

}

void InfoEdgPthDestroy(InfoEdgPth **pth){
  CEMS_FREE1D( ((*pth) -> edglen)) ;
  CEMS_FREE1D( ((*pth) -> pthedg)) ;
  CEMS_FREE1D( ((*pth) -> edgnodpth ));
  CEMS_FREE1D( ((*pth) -> edgsrc ));
  CEMS_FREE1D((*pth));

}

float norm2(long iLen, float *pfIn){
  long i;
  float norm,fTmp;
  norm = 0.0;
  for(i=0;i<iLen;i++) norm += (pfIn[i]* pfIn[i]);
  
  fTmp = sqrt(norm);
  return(fTmp);
}

void FortranToC(long iMaxEdg, PATCH *psEdgPth){

  long i;
  for(i=0;i<iMaxEdg;i++){
    psEdgPth[i].N1 -=1;
    psEdgPth[i].N2 -=1;
    psEdgPth[i].N3 -=1;
    psEdgPth[i].N4 -=1;
  }

}

void CvtIdxCFort(long iFlg, long iMaxEdg, long iMaxPth,// long iMaxNod,
    PATCH *psEdgPth,
    PATCH *psPthNod ){

  long i;
  for(i=0;i<iMaxEdg;i++){
    psEdgPth[i].N1 +=iFlg;
    psEdgPth[i].N2 +=iFlg;
    psEdgPth[i].N3 +=iFlg;
    psEdgPth[i].N4 +=iFlg;
  }
  for(i=0;i<iMaxPth;i++){
    psPthNod[i].N1 +=iFlg;
    psPthNod[i].N2 +=iFlg;
    psPthNod[i].N3 +=iFlg;
  }

}

// Reoder Edges in each Patch according to the normal direction stored in ppiEdgPth
void ReoderPthEdg(long npth, PATCH *psEdgPth, PATCH *psPthNod, PATCH *psPth3Edg)
{

  long i,j,k,n1,n2,edg[2], ii, pthedg[3];
  long *piPth3Edg;

  for(i=0;i<npth;i++){
    n1 = psPthNod[i].N1;
    n2 = psPthNod[i].N2;
    ii = 0;
    piPth3Edg = (long*)( &(psPth3Edg[i].N1) );

    for(j = 0; j<3; j++){
      k = piPth3Edg[j];
      if( (n1 == psEdgPth[k].N1) || n1 == psEdgPth[k].N2) {
	edg[ii] = k;
	ii++;
      }
    }		// for(j=0;j<3
    pthedg[1] = piPth3Edg[0] + piPth3Edg[1] + piPth3Edg[2] 
      - edg[0] -edg[1];

    if((n1+n2) == (psEdgPth[edg[0]].N1 + psEdgPth[edg[0]].N2)){
      pthedg[0] = edg[0];
      pthedg[2] = edg[1];
    }else{
      pthedg[0] = edg[1];
      pthedg[2] = edg[0];
    }		// if((n1+n2) == 
    k=0;
    for(j=0;j<3;j++) k += piPth3Edg[j];
    if( k != (pthedg[0]+pthedg[1]+pthedg[2]) )
      printf("Wrong When Reorder PthEdg\n\n");
    piPth3Edg[0] = pthedg[0];
    piPth3Edg[1] = pthedg[1];
    piPth3Edg[2] = pthedg[2];

  }		// for(i=0;i<npth

}

long PthEdgLen(long iTotEdg, long iTotPth,
    PATCH *psEdgPth, float (*ppfNodCrd)[3],
    PATCH *psPthNod, float *pfLen){

  long i,j, k, nf,ns, *piFlg, *piPth3Edg;
  float dltcrd[3], fMax, fMin;
  double dTmp;

  piFlg = NULL;
  piPth3Edg = NULL;

  //CvtIdxCFort(-1, iTotEdg,iTotPth, psEdgPth, psPthNod);
  
  fMax = -1.0e10;
  fMin = 1.0e10;
  for(i=0;i<iTotEdg;i++){
    nf = psEdgPth[i].N1;
    ns = psEdgPth[i].N2;
    for(j=0;j<3;j++) dltcrd[j] = ppfNodCrd[nf][j] - ppfNodCrd[ns][j];
    pfLen[i] = norm2(3, dltcrd);
    if(fMax < pfLen[i]) fMax = pfLen[i];
    if(fMin > pfLen[i]) {
      fMin = pfLen[i];
      k = psEdgPth[i].N3;
    }
  }

  dTmp =0.0;
  for(i=0;i<iTotEdg;i++) dTmp += pfLen[i];
  dTmp /= ((float)iTotEdg) ;
  printf(" Information For Orgin Input Mesh:\n");
  printf(" Average  = %10.4f,\n Longest  = %10.4f,\n Shortest = %10.4f(%10ld),\n L/S      = %8.2f\n",
      dTmp, fMax, fMin, (k+1), fMax/fMin);
  return 0;

}

// Generate psPth3Edg by psPthNod
long PthNod2PthEdg(long iTotEdg, long iTotPth,
    PATCH *psEdgPth, PATCH *psPthNod, PATCH *psPth3Edg)
{

  long i,j, k, nf,ns, *piFlg, *piPth3Edg;
  
  CEMS_MALLOC1D(piFlg,iTotPth, long, j);
  j=0;
  for(i=0;i<iTotEdg;i++){
    nf = psEdgPth[i].N3;
    ns = psEdgPth[i].N4;
    
    if(nf>=0){
      j= piFlg[nf];
      piPth3Edg = (long*) &(psPth3Edg[nf].N1);
      piPth3Edg[j]=i;
      piFlg[nf]++;
    }
    if(ns>=0){
      j= piFlg[ns];
      piPth3Edg = (long*) &(psPth3Edg[ns].N1);
      piPth3Edg[j]=i;
      piFlg[ns]++;
    }

  }
  
  for(i=0;i<iTotPth;i++){
    if(piFlg[i] !=3) {
      printf("\nWrong When Find Pth3Edg!\n\n");
      return -1;
    }
    psPth3Edg[i].N4 = psPthNod[i].N4;
  }

  piPth3Edg = NULL;
  CEMS_FREE1D(piFlg);
  ReoderPthEdg(iTotPth, psEdgPth, psPthNod, psPth3Edg);
  
  return 0;

}


void ShapeOfPatch(char *pchOut, InfoEdgPth *pth){

  const long BADFLG = 10;
  char pcFilNam[256];
  long i,j, k, iedg,nbad, *piFlg;
  float fMax, fMin;
  FILE *fp;
  long *pipthedg;
  
  pipthedg = NULL;

  strcpy(pcFilNam, pchOut);

  CEMS_MALLOC1D(piFlg, (pth->npth), long , i);

  nbad = 0;
  for(i=0; i<pth->npth; i++){
    pipthedg = (long*) &(pth->pthedg[i].N1);
    fMax = -1.0;
    fMin = 1.0e10;
    for(j=0;j<3;j++){
      iedg = pipthedg[j];
      if(fMax < pth->edglen[iedg]) fMax = pth->edglen[iedg];
      if(fMin > pth->edglen[iedg]) fMin = pth->edglen[iedg];
    }
    k = (long)(fMax/fMin) +1;
    if (k > BADFLG) { piFlg[i] = k; nbad +=1;}
  }

  if(nbad >0){
    strcat(pcFilNam, ".badpth\0");
    printf(" %10ld Patches With Bad Shape,See %s\n", nbad, pcFilNam);
    
    if( (fp = fopen(pcFilNam, "w") ) == NULL){
      printf("Cannot open the file badpth.txt !\n");
      exit(0);
    }
    fprintf(fp, " Index of Patch With Bad Shape, Total = %10ld, Bad = %10ld!\n", 
	pth->npth, nbad);
    fprintf(fp, "    Patch Index   L/S\n");
    for(i=0; i<pth->npth; i++){
      if(piFlg[i] > 0) fprintf(fp, " %12ld  %8ld\n", i+1, piFlg[i]);
    }
    fclose(fp);
  }else{
    printf(" No Patch With Bad Shape\n");
  } 
  CEMS_FREE1D(piFlg);
}

double AvgEdgLen(long iTot, float *pfLen){
  long i;
  double dLen;
  dLen = 0.0;
  for(i = 0; i<iTot; i++) dLen += pfLen[i];
  dLen = dLen/((float)iTot);

  return(dLen);

}

long locate(long *xx, long n, long x){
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

float *LocateNod(long n,
    ArrFlt *nodcrd){
  float *crd;
  long i,j,k;
  j = nodcrd->lev +1;
  i = locate(nodcrd->pos, j, n );
  if(i<0) printf("Wrong When Locate NodCrd!\n\n");
  j = (n - nodcrd->pos[i]);
  k =j;
  k += (j<<1);
  crd = (nodcrd->arr[i]) + k;

  return(crd);
}

void CtrTwoNod(float *crd1, float *crd2, float newcrd[3]){
  long i;
  for(i=0;i<3;i++) newcrd[i] = (crd1[i] +crd2[i])*0.5;
}

// For sphere, This function is right, but not work very well, 2009,4,11
void CtrTwoNodForSphere(float *crd1, float *crd2, float newcrd[3]){
  long i, iz;
  float fR2, fTmp;

  // find which elements to be calculated by spherical equation, denoted by iz
  for(i=0;i<3;i++) newcrd[i] = (crd1[i] + crd2[i])*0.5;

  fTmp = fabs(newcrd[0]);
  fTmp = MAX(fTmp, fabs(newcrd[1]));
  fTmp = MAX(fTmp, fabs(newcrd[2]));
  if( fTmp == fabs(newcrd[0])) iz = 0;
  else if (fTmp == fabs(newcrd[1])) iz = 1;
  else iz = 2;

  fR2 = crd1[0]*crd1[0] + crd1[1]*crd1[1] + crd1[2]*crd1[2];

  fTmp	= fR2 - newcrd[2]*newcrd[2] - newcrd[1]*newcrd[1] - newcrd[0]*newcrd[0] 
    + newcrd[iz]*newcrd[iz];

  if( (crd1[iz] + crd2[iz]) >0 ) fTmp = sqrt(fTmp);
  else if( crd1[iz] + crd2[iz] == 0) fTmp = 0.0;
  else fTmp = -sqrt(fTmp);
  newcrd[iz] = fTmp;

}

void AddNewNod(PATCH *edgnodpth,
    ArrFlt *nodcrd){

  long nf,ns;
  float *crd1, *crd2, newcrd[3];
  
  crd1 = NULL;
  crd2 = NULL;
  nf = edgnodpth->N1;
  ns = edgnodpth->N2;
  crd1 = LocateNod(nf, nodcrd);
  crd2 = LocateNod(ns, nodcrd);
  CtrTwoNod(crd1,crd2,newcrd);
 // CtrTwoNodForSphere(crd1,crd2,newcrd);
  crd2 = LocateNod(nodcrd->used, nodcrd);
  for(nf=0;nf<3;nf++) crd2[nf] = newcrd[nf];
  crd1 = NULL;
  crd2 = NULL;
  nodcrd->used +=1;

}

void NewEdgFromOldEdg(long *nedg,
    PATCH *oldedgnodpth,
    PATCH *newedgnodpth,
    long *edgflg){

  if(edgflg[0]>=0){	// newnod 
    newedgnodpth[0].N1 = oldedgnodpth[0].N1;
    newedgnodpth[0].N2 = edgflg[0];
    newedgnodpth[1].N1 = edgflg[0];
    newedgnodpth[1].N2 = oldedgnodpth[0].N2;
    edgflg[1] = (*nedg);
    edgflg[2] = (*nedg) +1;
    (*nedg) +=2;
  }else{		// 
    newedgnodpth[0].N1 = oldedgnodpth[0].N1;
    newedgnodpth[0].N2 = oldedgnodpth[0].N2;
    edgflg[1] = (*nedg);
    (*nedg) +=1;
  }

}
/*
void GetPthNod(
    long *pthedg,
    long (*edgnodpth)[4],
    long *pthnod){
  long i,j;
  j=0;
  i = pthedg[0];
  j += edgnodpth[i][0];
  j += edgnodpth[i][1];
  
  i = pthedg[1];
  j += edgnodpth[i][0];
  j += edgnodpth[i][1];
   
  i = pthedg[2];
  j -= edgnodpth[i][0];
  j -= edgnodpth[i][1];

  pthnod[1]=j;
  i = pthedg[0];
  pthnod[0]= edgnodpth[i][0] + edgnodpth[i][1] - pthnod[1];
  i = pthedg[1];
  pthnod[2]= edgnodpth[i][0] + edgnodpth[i][1] - pthnod[1];
  
}
*/
long GetNorm(long iedg, long oldpthtag, InfoEdgPth *oldpth){

  if( oldpth->edgnodpth[iedg].N3 == oldpthtag ) return(0);
  else return(1);
    
}

void swap(long *a,long *b){
  long i;
  i = *b;
  *b = *a;
  *a = i;
}

void GetEdgNod(long iedg,
    long edgnorm,
    InfoEdgPth *newpth,
    long *nf,
    long *ns){

    *nf= newpth->edgnodpth[iedg].N1;
    *ns= newpth->edgnodpth[iedg].N2;
    if(edgnorm ==1) swap(nf,ns);

}

void GetPthNod(long oldpthtag, PATCH *pthedg, InfoEdgPth *oldpth, long *nod){

  long edg, edgnorm, n;

  edg = pthedg->N1;
  edgnorm= GetNorm(edg, oldpthtag, oldpth);
  GetEdgNod(edg, edgnorm, oldpth, nod, (nod+1));
  
  edg = pthedg->N2;
  edgnorm= GetNorm(edg, oldpthtag, oldpth);
  GetEdgNod(edg, edgnorm, oldpth, &n, (nod+2));
  if(n != nod[1]) printf("Wrong When GetPthNod, pth=%10ld, edg1=%10ld, edg2=%10ld, edg3=%10ld\n",
      oldpthtag, pthedg->N1, pthedg->N2, pthedg->N3);

}

/*
void AddNewPthByTwoHalfOldEdg(
    long edg1,
    long edg3,
    long edg1norm,
    long edg3norm,
    long ns1,
    long nf3,
    InfoEdgPth *newpth){

  long k;

  k = edg1norm + 2+ (edg1<<2);
  newpth->edgnodpth[k] = newpth->npth;
  k = edg3norm + 2 +(edg3<<2);
  newpth->edgnodpth[k] = newpth->npth;
  k = (newpth->nedg)<<2;

}
*/

void AddNewPthByTwoHalfOldEdg(
    long edg1,
    long edg3,
    long edg1norm,
    long edg3norm,
    long ns1,
    long nf3,
    InfoEdgPth *newpth, 
    long iMedia){

//  long k;

  long *pitmp;

  pitmp = NULL;
  pitmp =(long*) &(newpth -> edgnodpth[edg1]);
  pitmp[edg1norm + 2] = newpth->npth;
  //k = edg1norm + 2+ (edg1<<2);
  //newpth->edgnodpth[k] = newpth->npth;
  pitmp =(long*) &(newpth -> edgnodpth[edg3]);
  pitmp[edg3norm + 2] = newpth->npth;
  //k = edg3norm + 2 +(edg3<<2);
  newpth -> edgnodpth[newpth->nedg].N1 = ns1;
  newpth -> edgnodpth[newpth->nedg].N2 = nf3;
  newpth -> edgnodpth[newpth->nedg].N3 = newpth->npth;
  //k = (newpth->nedg)<<2;
  //newpth->edgnodpth[k] = ns1;
  //newpth->edgnodpth[k+1] = nf3;
  //newpth->edgnodpth[k+2] = newpth->npth;

  newpth->pthedg[newpth->npth].N1 = edg1;
  newpth->pthedg[newpth->npth].N2 = newpth->nedg;
  newpth->pthedg[newpth->npth].N3 = edg3;
  newpth->pthedg[newpth->npth].N4 = iMedia;
  
  newpth->npth +=1;

}

void OneNewPth(
    long oldpthtag,
    InfoEdgPth *oldpth,
    InfoEdgPth *newpth,
    long *edgoldtag,
    long (*edgflg)[3], 
    long iMedia){
  
  long i,j,k,n, edgnorm, 
  *pipthedg, *piedgnodpth;
  
//  printf("OneNewPth\n");
  pipthedg = NULL;
  piedgnodpth = NULL;

  pipthedg = (long*) &(newpth->pthedg[newpth->npth].N1) ;
  //n = newpth->npth <<2 ;
  for(i=0;i<3;i++){
    j = edgoldtag[i];
    edgnorm = GetNorm(j,oldpthtag, oldpth);
    piedgnodpth = (long*) &(newpth->edgnodpth[edgflg[j][1]].N3);
    piedgnodpth[edgnorm] = newpth->npth;
    //k = 2 + edgnorm + (edgflg[j][1] <<2);
    //newpth->edgnodpth[k] = newpth->npth;
    pipthedg[i] = edgflg[j][1];
    //newpth->pthedg[n+i] = edgflg[j][1];
  }
  //newpth -> pthedg[n+3] = iMedia;
  pipthedg[3] = iMedia;

  newpth->npth +=1;

}

void TwoNewPth(long oldpthtag,
    InfoEdgPth *oldpth,
    InfoEdgPth *newpth,
    long *edgoldtag,
    long (*edgflg)[3], 
    long iMedia){

  long i,j,inxt,edg1,edg2, edg3,k, nf1,ns1, nf3,ns3,//centralpth[3],
    edg1norm,edg2norm, edg3norm ;
  long *piedgnodpth;

  piedgnodpth = NULL;

  // Find Index of the Longest Edge In Old Patch
  edg1 = edgoldtag[0];
  k = 0;
  for(i=1;i<3;i++){
    edg3 = edgoldtag[i];
    if( oldpth->edglen[edg1] < oldpth->edglen[edg3]) {
      edg1 = edg3;
      k = i;
    }
  }
  i = edgoldtag[k];	// the longest edge
  inxt = (k + 1)%3;
  j = edgoldtag[inxt];
  inxt = 3 - k - inxt;
  k = edgoldtag[inxt];
  
  edg1norm = GetNorm(i, oldpthtag, oldpth);
  edg2norm = GetNorm(j, oldpthtag, oldpth);
  edg3norm = GetNorm(k, oldpthtag, oldpth);

  edg1 = edgflg[i][1+edg1norm];
  GetEdgNod(edg1, edg1norm, newpth, &nf1, &ns1);
  edg3 = edgflg[k][1];
  GetEdgNod(edg3, edg3norm, newpth, &nf3, &ns3);
  if(nf1 != ns3) printf("Wrong When Add TwoNewPth!\n\n");
  AddNewPthByTwoHalfOldEdg(edg1, edg3, edg1norm, edg3norm,
     ns1, nf3, newpth, iMedia);

  inxt =  (newpth->npth) ;
  newpth->pthedg[inxt].N1 = (newpth->nedg);
  edg1norm = GetNorm(i,oldpthtag, oldpth);
  newpth->pthedg[inxt].N2 = edgflg[i][2-edg1norm];
  newpth->pthedg[inxt].N3 = edgflg[j][1];
  newpth->pthedg[inxt].N4 = iMedia;
    
  inxt = newpth->nedg ;
  newpth->edgnodpth[inxt].N4 = newpth->npth;
  edg1 = edgflg[i][2-edg1norm];
  piedgnodpth = (long*) &(newpth->edgnodpth[edg1].N1);
  piedgnodpth[2 + edg1norm] = newpth->npth;
  //inxt = 2+edg1norm+ (edg1<<2);
  //newpth->edgnodpth[inxt] = newpth->npth;
  edg2 = edgflg[j][1];
  piedgnodpth = (long*) &(newpth->edgnodpth[edg2].N1);
  piedgnodpth[2 + edg2norm] = newpth->npth;
  //inxt = 2+edg2norm+ (edg2<<2);
  //newpth->edgnodpth[inxt] = newpth->npth;
  newpth->npth +=1;
  newpth->nedg +=1;

  piedgnodpth = NULL;

//  printf("TwoNewPth\n");
}

void ThreeNewPth(
    long oldpthtag,
    InfoEdgPth *oldpth,
    InfoEdgPth *newpth,
    long *edgoldtag,
    long (*edgflg)[3], 
    long iMedia){

  long i,j,inxt,edg1,edg2, edg3,k, nf1,ns1, nf3,ns3,//centralpth[3],
    edg1norm,edg2norm, edg3norm;

  long *piedgnodpth;

  piedgnodpth = NULL;
  // Find Index of the Longest Edge In Old Patch
  edg1 = edgoldtag[0];
  k = 0;
  for(i=1;i<3;i++){
    edg3 = edgoldtag[i];
    if( oldpth->edglen[edg1] < oldpth->edglen[edg3]) {
      edg1 = edg3;
      k = i;
    }
  }
  i = edgoldtag[k];
  inxt = (k + 1)%3;
  j = edgoldtag[inxt];
  inxt = 3 - k - inxt;
  k = edgoldtag[inxt];
  
  edg1norm = GetNorm(i,oldpthtag, oldpth);
  edg2norm = GetNorm(j,oldpthtag, oldpth);
  edg3norm = GetNorm(k,oldpthtag, oldpth);

  if(edgflg[k][0]>0){
    edg1 = edgflg[i][1+edg1norm];
    GetEdgNod(edg1, edg1norm, newpth, &nf1, &ns1);
    edg3 = edgflg[k][2-edg3norm];
    GetEdgNod(edg3, edg3norm, newpth, &nf3, &ns3);
    if(nf1 != ns3) printf("Wrong When Add ThreeNewPth!\n\n");
    AddNewPthByTwoHalfOldEdg(edg1, edg3, edg1norm, edg3norm,
       ns1, nf3, newpth, iMedia);

    edg1 = newpth->nedg;
    edg1norm = 1;
    GetEdgNod(edg1, edg1norm, newpth, &nf1, &ns1);
    edg3 = edgflg[k][1+edg3norm];
    GetEdgNod(edg3, edg3norm, newpth, &nf3, &ns3);
    if(nf1 != ns3) printf("Wrong When Add ThreeNewPth!\n\n");
    newpth->nedg +=1;
    AddNewPthByTwoHalfOldEdg(edg1, edg3, edg1norm, edg3norm,
       ns1, nf3, newpth, iMedia);

    inxt =newpth->npth;
    newpth->pthedg[inxt].N1 = newpth->nedg;
    edg1norm = GetNorm(i,oldpthtag, oldpth);
    newpth->pthedg[inxt].N2 = edgflg[i][2-edg1norm];
    newpth->pthedg[inxt].N3 = edgflg[j][1];
    newpth->pthedg[inxt].N4 = iMedia;
    
    inxt = newpth->nedg;
    newpth->edgnodpth[inxt].N4 = (newpth->npth);
    edg1 = edgflg[i][2-edg1norm];
  piedgnodpth = (long*) &(newpth->edgnodpth[edg1].N1);
  piedgnodpth[2 + edg1norm] = newpth->npth;
  //  inxt = 2+edg1norm+ (edg1 <<2);
  //  newpth->edgnodpth[inxt] = (newpth->npth);
    edg2 = edgflg[j][1];
  piedgnodpth = (long*) &(newpth->edgnodpth[edg2].N1);
  piedgnodpth[2 + edg2norm] = newpth->npth;
  //  inxt = 2+edg2norm+ (edg2 <<2);
  //  newpth->edgnodpth[inxt] = (newpth->npth);
    newpth->nedg +=1;
    newpth->npth +=1;
    
//  printf("1 ThreeNewPth\n");
  }else{
//  printf("2 ThreeNewPth\n");
    edg1 = edgflg[i][1+edg1norm];
    GetEdgNod(edg1, edg1norm, newpth, &nf1, &ns1);
    edg3 = edgflg[k][1];
    GetEdgNod(edg3, edg3norm, newpth, &nf3, &ns3);
    if(nf1 != ns3) printf("Wrong When Add ThreeNewPth!\n\n");
    AddNewPthByTwoHalfOldEdg(edg1, edg3, edg1norm, edg3norm,
       ns1, nf3, newpth, iMedia);

    edg1 = newpth->nedg;
    edg1norm = 1;
    GetEdgNod(edg1, edg1norm, newpth, &nf1, &ns1);
    edg3 = edgflg[j][2-edg2norm];
    GetEdgNod(edg3, edg2norm, newpth, &nf3, &ns3);
    if(nf1 != ns3) printf("Wrong When Add ThreeNewPth!\n\n");
    newpth->nedg +=1;
    AddNewPthByTwoHalfOldEdg(edg1, edg3, edg1norm, edg2norm,
       ns1, nf3, newpth, iMedia);

    inxt = (newpth->npth);
    newpth->pthedg[inxt].N1 = newpth->nedg;
    edg1norm = GetNorm(i,oldpthtag, oldpth);
    newpth->pthedg[inxt].N2 = edgflg[i][2-edg1norm];
    edg2norm = GetNorm(j,oldpthtag, oldpth);
    newpth->pthedg[inxt].N3 = edgflg[j][1+edg2norm];
    newpth->pthedg[inxt].N4 = iMedia;
    
    inxt = newpth->nedg;
    newpth->edgnodpth[inxt].N4 = (newpth->npth);
    edg1 = edgflg[i][2-edg1norm];
  piedgnodpth = (long*) &(newpth->edgnodpth[edg1].N1);
  piedgnodpth[2 + edg1norm] = newpth->npth;
  //  inxt = 2 + edg1norm + (edg1 <<2);
  //  newpth->edgnodpth[inxt] = (newpth->npth);
    edg2 = edgflg[j][1+edg2norm];
  piedgnodpth = (long*) &(newpth->edgnodpth[edg2].N1);
  piedgnodpth[2 + edg2norm] = newpth->npth;
  //  inxt = 2 + edg2norm + (edg2 <<2);
  //  newpth->edgnodpth[inxt] = (newpth->npth);
    newpth->nedg +=1;
    newpth->npth +=1;
  }

  piedgnodpth = NULL;
}

void FourNewPth(
    long oldpthtag,
    InfoEdgPth *oldpth,
    InfoEdgPth *newpth,
    long *edgoldtag,
    long (*edgflg)[3], 
    long iMedia){
  long i,j,inxt,edg1,edg3,k, nf1,ns1, nf3,ns3,centralpth[3],
  edg1norm,edg3norm;

  long *pipthedg, *piedgnodpth;

  pipthedg = NULL;
  piedgnodpth = NULL;

  for(i=0;i<3;i++) centralpth[i]= -1;
  for(i=0;i<3;i++){
    j = edgoldtag[i];
    edg1norm = GetNorm(j,oldpthtag, oldpth);
    edg1 = (edgflg[j][1+edg1norm]);
    GetEdgNod(edg1,edg1norm, newpth, &nf1, &ns1);
    
    inxt = (i+2)%3;
    j = edgoldtag[inxt];
    edg3norm = GetNorm(j,oldpthtag, oldpth);
    edg3 = (edgflg[j][2-edg3norm]);
    GetEdgNod(edg3,edg3norm, newpth, &nf3, &ns3);

    if(ns3 != nf1) printf("Wrong When Add FourNewPth!\n\n");
    else{
      AddNewPthByTwoHalfOldEdg(edg1, edg3, edg1norm, edg3norm,
        ns1, nf3, newpth, iMedia);
      centralpth[i] = (newpth->nedg);
      newpth->nedg +=1;
    }
  }	// for(i=0;i<3;
  // The Forth Patch
  pipthedg = (long*) &(newpth->pthedg[newpth->npth].N1);
  for(i=0;i<3;i++) pipthedg[i] = centralpth[i];
  pipthedg[3] = iMedia;
  //k = newpth->npth <<2;
  //for(i=0;i<3;i++) newpth->pthedg[k+i] = centralpth[i];
  //newpth->pthedg[ k + 3] = iMedia;

  for(i=0;i<3;i++){
    //j = newpth->pthedg[k+i];
    //nf1 = (j<<2);
    //newpth->edgnodpth[nf1+3]= newpth->npth;
    j = pipthedg[i];
    newpth->edgnodpth[j].N4 = newpth->npth;
  }
  (newpth->npth) +=1;

//  printf("FourNewPth\n");
}

long AssembleNewPth(
    long oldpthtag,
    InfoEdgPth *oldpth,
    InfoEdgPth *newpth,
    long *edgoldtag,
    long (*edgflg)[3]){

  long numnew,i, iMedia;

  iMedia = oldpth->pthedg[oldpthtag].N4; 
  numnew =0;
  for(i=0;i<3;i++){
    if( edgflg[edgoldtag[i]][0] >=0) numnew ++;
  }

  if(numnew ==0){
    OneNewPth(oldpthtag, oldpth, newpth, edgoldtag, edgflg, iMedia);
    return(1);
  } 
  if(numnew ==1){
    TwoNewPth(oldpthtag, oldpth, newpth, edgoldtag, edgflg, iMedia);
    return(2);
  }
  if(numnew ==2){
    ThreeNewPth(oldpthtag, oldpth, newpth, edgoldtag,edgflg, iMedia);
    return(3);
  }
  if(numnew ==3){
    FourNewPth(oldpthtag, oldpth, newpth, edgoldtag, edgflg, iMedia);
    return(4);
  }
  else return (0);

}

void RecursiveMesh(
    float fNedLen,
    InfoEdgPth *oldpth,
    InfoEdgPth *newpth,
    ArrFlt *nodcrd,
    long (*edgflg)[3],
    long *pthflg){

  long i,j,k, *edgoldtag;

  for(k=0; k<oldpth->npth; k++){
  //  if(newpth->npth > 304) printf("new pth >304\n");
    edgoldtag = &(oldpth->pthedg[k].N1);
    for(i =0; i<3; i++){
      j = edgoldtag[i];
      //if(j ==184010) printf("edg==%d\n", j);
      if( (oldpth->edglen[j] > fNedLen) && (edgflg[j][1] <0 )){
	edgflg[j][0] = nodcrd->used;
	AddNewNod( (oldpth->edgnodpth + j), nodcrd );
      }
      if(edgflg[j][1]<0)
        NewEdgFromOldEdg(&(newpth->nedg), (oldpth->edgnodpth + j), 
	  (newpth->edgnodpth + newpth->nedg), edgflg[j] );
    }

    pthflg[k] = AssembleNewPth(k, oldpth, newpth, edgoldtag, edgflg);
  }


  newpth->nbrd = 2* oldpth->nbrd;

}

double EdgLen(
    long iTotEdg,
    PATCH *psEdgPth,
    ArrFlt *nodcrd,
    float *pfLen){

  long i,j, k, nf,ns,*piFlg;
  float *crd1,*crd2,dltcrd[3], fMax, fMin;
  double dTmp;
  
  k = 0;
  fMax = -1.0e10;
  fMin = 1.0e10;
  dTmp =0.0;
  for(i=0;i<iTotEdg;i++){
    nf = psEdgPth[i].N1;
    ns = psEdgPth[i].N2;
    crd1 = LocateNod( nf, nodcrd);
    crd2 = LocateNod( ns, nodcrd);
    for(j=0;j<3;j++) dltcrd[j] = crd1[j] - crd2[j];
    pfLen[i] =norm2(3, dltcrd);
    if(fMax<pfLen[i]) fMax = pfLen[i];
    if(fMin>pfLen[i]) { fMin = pfLen[i]; k = i; }
    dTmp += pfLen[i];
  }
  dTmp /= ((float)iTotEdg);

  printf(" Longest Edg = %10.3f, Shortest Edg(k) = %10.5f(%10ld), L/S = %6.2f\n", fMax, fMin,k, fMax/fMin);
  return(dTmp);

}

long UpdateEdgSrc(InfoEdgPth *oldpth, InfoEdgPth **newpth, long (*edgflg)[3]){

  long i, j, k, i2;

  j=0;
  for(i=0;i<oldpth->nsrc;i++){
    i2 = i<<1;
    k = oldpth->edgsrc[i2];
   if(edgflg[k][2]>0) j +=2;
   else j +=1;
  }

  (*newpth)->nsrc=j;
  i = j<<1;
  CEMS_MALLOC1D(((*newpth)->edgsrc), i, long, k);

  j=0;
  for(i=0;i<oldpth->nsrc;i++){
    i2 = i<<1;
    k = oldpth->edgsrc[i2];
    ((*newpth)->edgsrc)[j++] = edgflg[k][1];
    ((*newpth)->edgsrc)[j++] = oldpth->edgsrc[i2+1];
    if(edgflg[k][2]>0){
      ((*newpth)->edgsrc)[j++] = edgflg[k][2];
      ((*newpth)->edgsrc)[j++] = oldpth->edgsrc[i2+1];
    }
  }

  return(0);

}

double Mesh(float fNedLen,
    InfoEdgPth *oldpth,
    InfoEdgPth **newpth,
    ArrFlt *nodcrd){
  
  long i,j,m, *edgflg,*pthflg, nedg;
  double avglen;

  nedg = 0;
  avglen = 0.0;
  i = 3* (oldpth->nedg);
  CEMS_MALLOC1D(edgflg, i, long, j);
  for(j=0;j < i; j++) edgflg[j] = -1;
  CEMS_MALLOC1D(pthflg, (oldpth->npth), long, j);
  for(j=0;j < oldpth->npth; j++) pthflg[j] = -1;

  RecursiveMesh(fNedLen, oldpth, (*newpth), nodcrd, (long (*)[3])edgflg,
    pthflg);

  avglen = EdgLen((*newpth)->nedg, (*newpth)->edgnodpth, nodcrd, (*newpth)->edglen);
  
  UpdateEdgSrc(oldpth, newpth, ((long(*)[3])edgflg));
  
  (*newpth)->nnod = nodcrd->used;

  CEMS_FREE1D(edgflg);
  CEMS_FREE1D(pthflg);
  return(avglen);

}

long FineMesh(long iLev,
    InfoEdgPth **oldpth,
    InfoEdgPth **newpth,
    ArrFlt *nodcrd,
    double *dnewAvgLen,
    float fNedLen, 
    double *dMem){

  long lev,nodfine, iLevUsed, pthfine, edgfine,brdfine, inodsub ;
  
  long i, j; 
  float fTmpNedLen;
  double dMemOld;
  
  dMemOld = *dMem;

  inodsub =0;
  fTmpNedLen = 1.5*fNedLen;
  nodcrd->lev = 2;
  lev = iLev;
  iLevUsed = 1;
  while((lev-->1) &&(*dnewAvgLen > 1.5*fNedLen)){
    // Allocate Memory for newpth
    iLevUsed +=1;
    printf("OldPth:lev=%2ld, Pth=%10ld, nbrd=%10ld\n", lev, (*oldpth)->npth, (*oldpth)->nbrd );
    pthfine = ((*oldpth)->npth) << 2;
    brdfine = ((*oldpth)->nbrd) << 1;
    edgfine = 1 + ( (pthfine *3 + brdfine)>>1 );
    nodfine =  (*oldpth)->nedg - inodsub;
    i = nodfine*3;
    CEMS_MALLOC1D((nodcrd->arr[nodcrd->lev-1]), i, float, j);
    *dMem += j;
    nodcrd ->pos[nodcrd->lev] = nodcrd->pos[nodcrd->lev -1] + nodfine;

    CEMS_MALLOC1D(((*newpth)->edglen), edgfine, float, j);
    *dMem += j;

    i = pthfine;	// the forth element is the type of media
    CEMS_MALLOC1D(((*newpth)->pthedg), i, PATCH, j);
    *dMem += j;
    for(j=0;j<i;j++){
      (*newpth) ->pthedg[j].N1 = -1;
      (*newpth) ->pthedg[j].N2 = -1;
      (*newpth) ->pthedg[j].N3 = -1;
      (*newpth) ->pthedg[j].N4 = -1;
    }
    i = edgfine ;
    CEMS_MALLOC1D(((*newpth)->edgnodpth), i, PATCH, j);
    *dMem += j;
    printf("Memory Used is about %10.3e/M at Level %4ld\n", (*dMem)*d2M, iLevUsed );
    for(j=0;j<i;j++){
      (*newpth) ->edgnodpth[j].N1 = -1;
      (*newpth) ->edgnodpth[j].N2 = -1;
      (*newpth) ->edgnodpth[j].N3 = -1;
      (*newpth) ->edgnodpth[j].N4 = -1;
    }

    (*dnewAvgLen) = Mesh(fTmpNedLen, *oldpth, newpth, nodcrd);

    inodsub = nodcrd->pos[nodcrd->lev] - nodcrd->used;
    nodcrd->lev +=1;
    InfoEdgPthDestroy(oldpth);
    *oldpth = *newpth;
    *newpth = InfoEdgPthCreate();
    *dMem -= dMemOld;

  }

  return(iLevUsed);
}


long TessCvt(InfoEdgPth **oldpth, InfoEdgPth **newpth, ArrFlt *nodcrd, 
    float **ppfNodCrd, double *dOrgAvgLen, float fNedLen, float fLambda, long *iTesLev, long *iLev, double *dMem){

  long i;

  // Estimate the Value of iTesLev
  i =(long)(*dOrgAvgLen/fNedLen) +1 ;
  *iTesLev = 2;
  i = (i>>1);
  while( i> 0) { (*iTesLev) +=1; i = (i>>1) ;}
  printf(" NeedLen=%6.3f(wl), OrgLen=%6.3f(wl),  Lev=%4ld\n",fNedLen/fLambda, 
      (*dOrgAvgLen)/fLambda, *iTesLev);
  
  // Allocate Memory For nodcrd->arr According to iTesLev
  nodcrd->arr = (float**) malloc((*iTesLev)*sizeof(long*));
  i = (*iTesLev) +1;
  nodcrd->pos = (long*) malloc((i*sizeof(long)));
  nodcrd->pos[0]= 0;
  nodcrd->pos[1]= (*oldpth)->nnod;//iMaxNod;
  nodcrd->used	= (*oldpth)->nnod;//iMaxNod;
  for(i=0;i< (*iTesLev); i++) nodcrd->arr[i]=NULL;
  nodcrd->arr[0] = (*ppfNodCrd);
  *ppfNodCrd = NULL;
  
  *iLev =1;
  if((*iTesLev)>1){
    *iLev = FineMesh((*iTesLev),oldpth, newpth, nodcrd, dOrgAvgLen, fNedLen, dMem);
    printf("\n NeedLen=%6.3f(wl), TessLen=%6.3f(wl), LevUsed=%4ld\n\n",
	fNedLen/fLambda, (*dOrgAvgLen)/fLambda, *iLev);
  }
 
 return(0); 

}

long DelOpenBd(InfoEdgPth *edgpth){

  long i, j, k, m, n, p;
  long *bdindex;
  PATCH *tmp;

  bdindex = NULL;
  tmp	= NULL;
  m = 0;
  k = 2;
  for(i=0; i < edgpth->nedg; i++){
    if( (edgpth->edgnodpth[i].N3 < 0) || 
	(edgpth->edgnodpth[i].N4 < 0) ) m ++; 
  }


  if(m > 0){

    CEMS_MALLOC1D(bdindex, m,long, j);
    n = edgpth->nedg ;
    CEMS_MALLOC1D(tmp, n,PATCH, j);
    p = sizeof(long) * 4;
    k = 0;
    n = 0;
    m = 0;
    for(i=0; i < edgpth->nedg; i++){
      if( (edgpth->edgnodpth[i].N3 < 0) || 
	  (edgpth->edgnodpth[i].N4 < 0) ){
	bdindex[m] = i;
	m ++;
      }else{
        tmp[n] = edgpth->edgnodpth[i];
        //memcpy((tmp+n), (edgpth->edgnodpth + k), p);
	n += 1;
      }
      k += 4;
    }

    CEMS_FREE1D( (edgpth->edgnodpth) );
    edgpth->edgnodpth = tmp;

    //update srcedge
    p = bdindex[0];
    k = bdindex[m-1];
    for(i=0; i<edgpth->nsrc; i++){
      if(edgpth->edgsrc[i] > p){
	if(edgpth->edgsrc[i] > k){	// source can not be added on boundary
	  edgpth->edgsrc[i] -= m;
	}else{
	  n = locate(bdindex, m, (edgpth->edgsrc[i]));
	  edgpth->edgsrc[i] -= n;
	}
      }

    }

    //
    CEMS_FREE1D(bdindex);
  }

    edgpth -> nedg -= m;

  return 0;

}
