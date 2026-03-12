#include "io.h"
#include "cdbpth.h"
#include "edgcursrc.h"
#include "timer.h"
#include <stdio.h>
#include <stdlib.h>

int main(long argc, char **argv){

  char pchFilNam[256], pchOutFil[256], pchTmp[64];
  FILE *fp;

  double pdTim[10], dTim;
  long i,*piEdgCurSrc, iLev, iTesLev,i2, iChkFlg,iReadFlg,writeFlg,iFineFlg,iChk;
  float freq, fNedLen, *ppfNodCrd, fLambda, scaleF, pfDltXyz[3]; // coordinate of each node
  double dOrgAvgLen, dMem;

  PATCH *psPthNod, *psEdgPth;

  ArrFlt *nodcrd;
  InfoEdgPth *oldpth, *newpth;

  nodcrd	= NULL;
  oldpth	= NULL;
  newpth	= NULL;
  
  piEdgCurSrc	= NULL;
  psPthNod	= NULL;
  ppfNodCrd	= NULL;

  dMem 		= 0.0;

  strcpy(pchTmp," =============== ");
  iLev = 0;
  iTesLev = 0;
  freq = 0.0;
  dOrgAvgLen = 0.0;
  for(i=0;i<10;i++) pdTim[i] = 0.0;
  pdTim[0] = TimeUsed();

  nodcrd = ArrFltCreate(); 
  oldpth = InfoEdgPthCreate(); 
  newpth = InfoEdgPthCreate();
 
  iReadFlg = InOutInfo(argc, argv, &freq, &fNedLen, pchFilNam, pchOutFil, &scaleF, pfDltXyz,&writeFlg, &iChk, &iFineFlg);
  if(iReadFlg < 0 || iReadFlg > 7){
    printf("%sSomething Wrong on Your Program Input%s\n", pchTmp, pchTmp);
    printf(" Please Make Sure Existence of Your Input Files !!\n");
    printf("%s        Program Ended Abnormly       %s\n\n", pchTmp, pchTmp);
    exit(0);
  }
//  writeFlg = 1;
	if(writeFlg==0) printf(" %-2ld: Output mode is Binary.\n",writeFlg);
	else if (writeFlg==1) printf(" %-2ld: Output mode is ASCII.\n",writeFlg);
	else printf(" %-2ld: Wrong for Select Output mode.\n",writeFlg);

//  iFineFlg = 0;
	if(iFineFlg==0) printf(" %-2ld: Turn off FineMesh.\n",iFineFlg);
	else if (iFineFlg==1) printf(" %-2ld: Turn on FineMesh.\n",iFineFlg);
	else printf(" %-2ld: Wrong for Select Turn on FineMesh.\n",writeFlg);

  fLambda = 0.3/freq;
  // Get ppfNodCrd and ppiPthNod From Input File *.cdb 
  //  Also Read Current Source File
  if(iReadFlg == 0){
    printf(" %s.cdb file found.\n",pchFilNam);
    ReadCDB(pchFilNam, oldpth, &ppfNodCrd, &psPthNod,
	&piEdgCurSrc, &dMem);
  }else if(iReadFlg == 1) {
    printf(" %s.facet file found.\n",pchFilNam);
    ReadFacet(pchFilNam, oldpth, &ppfNodCrd, &psPthNod,
	&piEdgCurSrc, &dMem);
  }else if(iReadFlg == 2) {
    printf(" %s.xyz %s.ipat file found.\n",pchFilNam,pchFilNam);
    ReadASCII(pchFilNam, oldpth, &ppfNodCrd, &psPthNod,
	&piEdgCurSrc, &dMem);
  }else if(iReadFlg == 3) {
    printf(" %s.msh file found.\n",pchFilNam);
    Readmsh(pchFilNam, oldpth, &ppfNodCrd, &psPthNod,
        &piEdgCurSrc, &dMem);
  }else if(iReadFlg == 4) {
    printf(" %s.fem file found.\n",pchFilNam);
    ReadFEM(pchFilNam, oldpth, &ppfNodCrd, &psPthNod,
        &piEdgCurSrc, &dMem);
  }else if(iReadFlg == 5) {
    printf(" %s.dat file found.\n",pchFilNam);
    ReadCatia(pchFilNam, oldpth, &ppfNodCrd, &psPthNod,
        &piEdgCurSrc, &dMem);
  }else if(iReadFlg == 6) {
    printf(" %s.rdat file found.\n",pchFilNam);
    Readrdat(pchFilNam, oldpth, &ppfNodCrd, &psPthNod,
        &piEdgCurSrc, &dMem);
  } else{
    printf(" Can't Find Input File\n");
    exit(0);
  }
  for(i=0; i<3; i++) pfDltXyz[i] *= 0.001;
/*use the scale factor*/
  for(i=0;i<oldpth->nnod;i++){
    ppfNodCrd[i*3]=ppfNodCrd[i*3]*scaleF + pfDltXyz[0];
    ppfNodCrd[i*3+1]=ppfNodCrd[i*3+1]*scaleF + pfDltXyz[1];
    ppfNodCrd[i*3+2]=ppfNodCrd[i*3+2]*scaleF + pfDltXyz[2];
  }
  i=oldpth->nnod-1;
  printf("cord %f %f %f %d\n", ppfNodCrd[i*3],  ppfNodCrd[i*3+1], ppfNodCrd[i*3+2], i);


  i=oldpth->npth-1;
  printf("ipat N1, N2, N3 %ld %ld %ld\n", psPthNod[i].N1,  psPthNod[i].N2,  psPthNod[i].N3,  psPthNod[i].N4);
    //printf("ccccccccccccccccccc%f",scaleF);
// WriteTri(pchFilNam, scaleF, oldpth, ppfNodCrd, psPthNod, piEdgCurSrc, &dMem);
  
  /* Convert Origin Patch */
  if(oldpth->nsrc >0){
    i2  = (oldpth->nsrc)<<1;
    CEMS_MALLOC1D((oldpth->edgsrc), i2, long, i);
  }

  if(iChk==0) printf(" %-2ld: Don't check Normal directions.\n",iChk);
	else if(iChk==1) printf(" %-2ld: Check Normal directions.\n",iChk);
	else printf(" Wrong for Select Check Normal directions.\n");

  iChkFlg = CdbPth(pchOutFil, oldpth, ppfNodCrd, psPthNod, piEdgCurSrc,
		   &dOrgAvgLen, iChk, &dMem);
  CEMS_FREE1D(piEdgCurSrc);
  
  pdTim[1] = TimeUsed();
  dTim = pdTim[1] - pdTim[0];
  printf(" ========Time Used For  Orgin Convert Is %10.2fs\n",dTim);

  if(iChkFlg == 0 )
  {
    /* Get finer mesh according to original mesh */

    if(iFineFlg == 1) 
    {
    TessCvt(&oldpth, &newpth, nodcrd, &ppfNodCrd, &dOrgAvgLen, fNedLen,
    	    fLambda, &iTesLev, &iLev, &dMem);
    pdTim[2] = TimeUsed();
    dTim = pdTim[2] - pdTim[1];
    printf(" ========Time Used For Get Finer Mesh Is %10.2fs\n",dTim);
   
    /* Write Geometry to Binary files */
    nodcrd->lev = iLev;
    WriteTessGeom(writeFlg,pchOutFil, oldpth, nodcrd);
    pdTim[3] = TimeUsed();
    dTim = pdTim[3] - pdTim[2];
    printf(" ========Time Used For Write Out Finer Mesh Is %10.2fs\n\n",dTim);
    nodcrd->lev = iTesLev;
    ArrFltDestroy(&nodcrd);
   }
    else
    {
    /* Output original mesh directly*/
    WriteTessGeom_Orig(writeFlg,pchOutFil, oldpth, ppfNodCrd);
    pdTim[2] = TimeUsed();
    dTim = pdTim[2] - pdTim[1];
    printf(" ========Time Used For Write Out Orignal Mesh Is%16.2fs\n\n",dTim);
    }
  }
  else
  {
    printf(" \n Program Interrupted Because of Normal Direction Error \n");
  }
  /*================================================================ */
  
  CEMS_FREE1D(ppfNodCrd);
  CEMS_FREE1D(psPthNod);
  InfoEdgPthDestroy(&oldpth);
  InfoEdgPthDestroy(&newpth);
  return(0);
}
