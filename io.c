#include "geominfo.h"
#include "num2char.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>

#define FILE_MODE (S_IRUSR | S_IWUSR | S_IRGRP | S_IROTH)
#define DIR_MODE (FILE_MODE | S_IXUSR | S_IXGRP | S_IXOTH)
#define _GNU_SOURCE

void Message(void) {

  printf("\n USAGE: convert.x [-T] TargetName [-I InDir] [-O OutDir]\n");
  printf("  The Program Will Geometry Information Needed by MLFMA,\n");
  printf("  And Write Them To OutDir/TargetName.*\n");
  printf("    [-T] TargetName: Is The Name of Target\n");
  printf("    -I InDir:        Is The Directory of Input Information\n");
  printf("    -O OutDir:       Is The Directory of Output Information\n");
  printf(" ===When -I is omit, Default In Directory is {HOME}/geom\n");
  printf(" ===When -O is omit, Default Out Directory is InDir/TargetName\n\n");
}

long FormatFlg(char *pchIn) {

  char pchFilNam[256];
  FILE *fp;
  long iFlg;

  iFlg = -1000;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".cdb");
  if ((fp = fopen(pchFilNam, "r")) != NULL) {
    iFlg = 0;
    fclose(fp);
  }

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".facet");
  if ((fp = fopen(pchFilNam, "r")) != NULL) {
    iFlg = 1;
    fclose(fp);
  }

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".xyz");
  if ((fp = fopen(pchFilNam, "r")) != NULL) {
    iFlg = 2;
    fclose(fp);
  }

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".msh");
  if ((fp = fopen(pchFilNam, "r")) != NULL) {
    iFlg = 3;
    fclose(fp);
  }

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".fem");
  if ((fp = fopen(pchFilNam, "r")) != NULL) {
    iFlg = 4;
    fclose(fp);
  }

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".dat");
  if ((fp = fopen(pchFilNam, "r")) != NULL) {
    iFlg = 5;
    fclose(fp);
  }

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".rdat");
  if ((fp = fopen(pchFilNam, "r")) != NULL) {
    iFlg = 6;
    fclose(fp);
  }

  return (iFlg);
}

//=================================================================
// read .xyz .ipat file, fill ppfNodCrd & psPthNod
//=================================================================
long ReadNodCrd(char *pchIn, float **ppfNodCrd) {

  char pchFilNam[256], pchTmp[256];
  FILE *fp;
  int i, j, iMaxNod;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".xyz");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf(" Cannot open the file %s !\n", pchFilNam);
    return -1;
  }

  fgets(pchTmp, 256, fp);
  sscanf(pchTmp, "%d", &iMaxNod);
  printf(" MaxNod=%d\n", iMaxNod);
  i = sizeof(float) * 3 * iMaxNod;
  (*ppfNodCrd) = (float *)malloc(i);
  j = 0;
  for (i = 0; i < iMaxNod; i++) {
    fgets(pchTmp, 256, fp);
    sscanf(pchTmp, "%f%f%f", &((*ppfNodCrd)[j++]), &((*ppfNodCrd)[j++]),
           &((*ppfNodCrd)[j++]));
    // fscanf(fp, "%f", &((*ppfNodCrd)[j++]));
    // fscanf(fp, "%f", &((*ppfNodCrd)[j++]));
    // fscanf(fp, "%f", &((*ppfNodCrd)[j++]));
  }
  fclose(fp);

  return (iMaxNod);
}
/*
long ReadPatch(char *pchIn,long **ppiPthNod){

  char pchFilNam[256], pchTmp[256];
  FILE *fp;
  long i,j,iMaxPth;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".ipat");
  if((fp=fopen(pchFilNam,"r"))==NULL){
    printf("Cannot open the file %s !\n", pchFilNam);
    return -1;
  }

  fgets(pchTmp, 256, fp);
  sscanf(pchTmp,"%d",&iMaxPth);
  //fscanf(fp,"%d",&iMaxPth);
  printf(" Total patches=%d\n", iMaxPth);
  i = sizeof(long)*4*iMaxPth;
  *ppiPthNod = (long*) malloc(i);
  j=0;
  for(i=0; i<iMaxPth; i++){
    fgets(pchTmp, 256, fp);
    sscanf(pchTmp, "%d%d%d%d", &((*ppiPthNod)[j++]),
        &((*ppiPthNod)[j++]), &((*ppiPthNod)[j++]), ((*ppiPthNod) + j++));

  }
  fclose(fp);
  return(iMaxPth);

}
*/
long ReadASCII(char *pchIn, InfoEdgPth *oldpth, float **ppfNodCrd,
               PATCH **psPthNod, long **piEdgCurSrc, double *dMem) {

  char pchFilNam[256], pchTmp[256];
  FILE *fp;
  int i, j, k;
  int l1, l2, l3, l4;
  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".xyz");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf(" Cannot open the file %s !\n", pchFilNam);
    return -1;
  }

  fgets(pchTmp, 256, fp);
  sscanf(pchTmp, "%d", &l1);
  oldpth->nnod = l1;
  printf(" MaxNod=%ld\n", oldpth->nnod);
  k = 3 * oldpth->nnod;
  CEMS_MALLOC1D((*ppfNodCrd), k, float, j);
  (*dMem) += j;
  printf(" Memory for ppfNodCrd is =%10.3fM\n", j * 1.0e-6);
  fflush(NULL);
  //(*ppfNodCrd) = (float*) malloc(i);
  j = 0;
  for (i = 0; i < oldpth->nnod; i++) {
    fgets(pchTmp, 256, fp);
    sscanf(pchTmp, "%f%f%f", &((*ppfNodCrd)[3 * i]), &((*ppfNodCrd)[3 * i + 1]),
           &((*ppfNodCrd)[3 * i + 2]));
  }
  fclose(fp);

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".ipat");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf(" Cannot open the file %s !\n", pchFilNam);
    return (-1);
  }

  fgets(pchTmp, 256, fp);
  sscanf(pchTmp, "%d", &l2);
  oldpth->npth = l2;
  printf(" MaxPth=%ld\n", oldpth->npth);
  k = oldpth->npth;
  i = k;
  CEMS_MALLOC1D((*psPthNod), i, PATCH, j);
  (*dMem) += j;
  fflush(NULL);
  j = 0;
  for (i = 0; i < oldpth->npth; i++) {
    fgets(pchTmp, 256, fp);
    k = sscanf(pchTmp, "%d%d%d%d", &l1, &l2, &l3, &l4);
    ((*psPthNod + i)->N1) = l1;
    ((*psPthNod + i)->N2) = l2;
    ((*psPthNod + i)->N3) = l3;
    ((*psPthNod + i)->N4) = l4;
    if (k == 3)
      (*psPthNod)[i].N4 = 5;
    else if (k != 4)
      printf(" Wrong when read file %s\n", pchFilNam);
  }
  fclose(fp);
  // test in 2011, 10, 15
  /*
    for(i=0; i<oldpth->npth; i++){
       (*psPthNod + i)->N1 += 1;
       (*psPthNod + i)->N2 += 1;
       (*psPthNod + i)->N3 += 1;
    }
    */
  return (0);
}

long WriteTri(char *pchIn, float scaleF, InfoEdgPth *oldpth, float *ppfNodCrd,
              PATCH *psPthNod, long *piEdgCurSrc, double *dMem) {

  char pchFilNam[256], pchTmp[256];
  FILE *fp;
  long i, j, k;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".tri");
  if ((fp = fopen(pchFilNam, "w")) == NULL) {
    printf(" Cannot open the file %s !\n", pchFilNam);
    return -1;
  }

  fprintf(fp, "%10.4e\n", scaleF);
  fprintf(fp, "%11ld\n", oldpth->nnod);
  for (j = 0; j < oldpth->nnod; j++) {
    fprintf(fp, "%12.5e %12.5e %12.5e\n", ppfNodCrd[3 * j + 0],
            ppfNodCrd[3 * j + 1], ppfNodCrd[3 * j + 2]);
  }

  fprintf(fp, "%11ld\n", oldpth->npth);
  for (j = 0; j < oldpth->npth; j++) {
    fprintf(fp, "%11ld%11ld%11ld\n", psPthNod[j].N1 - 1, psPthNod[j].N2 - 1,
            psPthNod[j].N3 - 1);
  }

  fclose(fp);
  return 0;
}

long WriteEdgPth(long writeFlg, char *pchIn, long iMaxEdg, long *ppiEdgPth) {

  char pchFilNam[256];
  FILE *fp;
  long i, j;

  strcpy(pchFilNam, pchIn);
  if (writeFlg == 0) {
    strcat(pchFilNam, ".bedge");
    if ((fp = fopen(pchFilNam, "wb")) == NULL) {
      printf(" Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    if (fwrite(&iMaxEdg, sizeof(long), 1, fp) != 1) {
      printf(" file(%s) write error!\n", pchFilNam);
      return -1;
    }
    i = 4 * iMaxEdg;
    if (fwrite(ppiEdgPth, sizeof(long), i, fp) != i) {
      printf(" file(%s) write error!\n", pchFilNam);
      return -1;
    }
  } else {
    strcat(pchFilNam, ".edge");
    if ((fp = fopen(pchFilNam, "w")) == NULL) {
      printf(" Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    fprintf(fp, "%11ld\n", iMaxEdg);

    for (j = 0; j < iMaxEdg; j++) {
      fprintf(fp, "%11ld%11ld%11ld%11ld\n", ppiEdgPth[4 * j],
              ppiEdgPth[4 * j + 1], ppiEdgPth[4 * j + 2], ppiEdgPth[4 * j + 3]);
    }
  }
  fclose(fp);
  printf(" EdgPth: %s\n", pchFilNam);

  return (0);
}

long WriteEdgCtr(long writeFlg, char *pchIn, long iMaxEdg, float *pfEdgCtr) {

  char pchFilNam[256];
  FILE *fp;
  long i, j;

  strcpy(pchFilNam, pchIn);
  if (writeFlg == 0) {
    strcat(pchFilNam, ".bedgctr");
    if ((fp = fopen(pchFilNam, "wb")) == NULL) {
      printf(" Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    if (fwrite(&iMaxEdg, sizeof(long), 1, fp) != 1) {
      printf(" file(%s) write error!\n", pchFilNam);
      return -1;
    }
    i = 3 * iMaxEdg;
    if (fwrite(pfEdgCtr, sizeof(float), i, fp) != i) {
      printf(" file(%s) write error!\n", pchFilNam);
      return -1;
    }
  } else {
    strcat(pchFilNam, ".edgctr");
    if ((fp = fopen(pchFilNam, "w")) == NULL) {
      printf(" Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    fprintf(fp, "%11ld\n", iMaxEdg);

    i = 3 * iMaxEdg;

    for (j = 0; j < iMaxEdg; j++) {
      fprintf(fp, "%14.6e%14.6e%14.6e\n", pfEdgCtr[j * 3], pfEdgCtr[j * 3 + 1],
              pfEdgCtr[j * 3 + 2]);
    }
  }
  fclose(fp);
  printf(" EdgCtr: %s\n", pchFilNam);
  return 0;
}

long WriteMomMax(char *pchIn, long iMaxNod, long iMaxPth, long iMaxEdg,
                 long iMaxSrc) {

  char pchFilNam[256];
  FILE *fp;
  long i;

  i = 1;
  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".mommax");
  if ((fp = fopen(pchFilNam, "w")) == NULL) {
    printf(" Cannot open the file %s !\n", pchFilNam);
    return -1;
  }
  fprintf(fp, "%10ld %10ld %10ld %10ld\n", iMaxNod, iMaxPth, iMaxEdg, i);
  fclose(fp);
  printf(" Total Nodes   = %10ld\n", iMaxNod);
  printf(" Total Patches = %10ld\n", iMaxPth);
  printf(" Total Edges   = %10ld\n", iMaxEdg);
  //  printf(" Total SrcEdg  = %10d\n\n",iMaxSrc);
  printf(" =======Write Geometry Information To Files=====\n");
  printf(" Mommax: %s\n", pchFilNam);
  return 0;
}

long WriteEdgSrc(long writeFlg, char *pchIn, long iMaxSrc, long *piEdgSrc,
                 float (*pfEdgCtr)[3]) {

  char pchFilNam[256];
  FILE *fp;
  long i, j, i2;

  i = 0;
  strcpy(pchFilNam, pchIn);
  if (writeFlg == 0) {
    strcat(pchFilNam, ".bedgsrc");
    if ((fp = fopen(pchFilNam, "wb")) == NULL) {
      printf("Cannot open the file %s !\n", pchFilNam);
      return (-1);
    }
    if (fwrite(&iMaxSrc, sizeof(long), 1, fp) != 1) {
      printf("file(%s) write error!\n", pchFilNam);
      return (-1);
    }
    i = iMaxSrc << 1;
    if (fwrite(piEdgSrc, sizeof(long), i, fp) != i) {
      printf("file(%s) write error!\n", pchFilNam);
      return (-1);
    }
    for (i = 0; i < iMaxSrc; i++) {
      i2 = i << 1;
      j = piEdgSrc[i2];
      if (fwrite(pfEdgCtr[j], sizeof(float), 3, fp) != 3) {
        printf("file(%s) write error!\n", pchFilNam);
        return (-1);
      }
    }
  } else {
    strcat(pchFilNam, ".edgsrc");
    if ((fp = fopen(pchFilNam, "w")) == NULL) {
      printf("Cannot open the file %s !\n", pchFilNam);
      return (-1);
    }
    fprintf(fp, "%11ld\n", iMaxSrc);

    i = iMaxSrc << 1;
    fprintf(fp, "%11ld", *piEdgSrc);

    printf("EdgSrc, %4ld\n", iMaxSrc);
    for (i = 0; i < iMaxSrc; i++) {
      i2 = i << 1;
      j = piEdgSrc[i2];
      fprintf(fp, "%14.6e%14.6e%14.6e", *pfEdgCtr[j], *pfEdgCtr[j + 1],
              *pfEdgCtr[j + 2]);

      printf("%10ld, %2ld\n", piEdgSrc[i2], piEdgSrc[i2 + 1]);
    }
  }

  fclose(fp);

  printf(" EdgSrc: %s\n", pchFilNam);
  return (0);
}

void PthEdgToPthNod(InfoEdgPth *oldpth) {

  long i, nod[3];

  for (i = 0; i < oldpth->npth; i++) {
    GetPthNod(i, (oldpth->pthedg + i), oldpth, nod);
    oldpth->pthedg[i].N1 = nod[0];
    oldpth->pthedg[i].N2 = nod[1];
    oldpth->pthedg[i].N3 = nod[2];
  }
}

long WritePthNod(long writeFlg, char *pchIn, long iMaxPth, long *ppiPthNod) {

  char pchFilNam[256];
  FILE *fp;
  long i, k, nod[3], j;

  strcpy(pchFilNam, pchIn);
  if (writeFlg == 0) {
    strcat(pchFilNam, ".bipat");
    if ((fp = fopen(pchFilNam, "wb")) == NULL) {
      printf("Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    if (fwrite(&(iMaxPth), sizeof(long), 1, fp) != 1) {
      printf("file(%s) write error!\n", pchFilNam);
      return -1;
    }
    i = 3 * (iMaxPth);
    if (fwrite(ppiPthNod, sizeof(long), i, fp) != i) {
      printf("file(%s) write error!\n", pchFilNam);
      return -1;
    }
    k = 0;
    printf("++++++++++++++++++++++*********%11ld%11ld%11ld\n", ppiPthNod[k + 0],
           ppiPthNod[k + 1], ppiPthNod[k + 2]);

  } else {
    strcat(pchFilNam, ".ipat");
    if ((fp = fopen(pchFilNam, "w")) == NULL) {
      printf("Cannot open the file %s !\n", pchFilNam);
      return -1;
    }

    fprintf(fp, "%11ld\n", iMaxPth);
    k = 0;
    for (j = 0; j < iMaxPth; j++) {
      k = 3 * j;
      //     fprintf(fp,"%11d%11d%11d%11d\n",ppiPthNod[k+0] + 1,
      //     ppiPthNod[k+1]+1,
      //	  ppiPthNod[k+2]+1, ppiPthNod[k+3]);
      //      fprintf(fp,"%11d%11d%11d%4d\n",ppiPthNod[k+0] + 1,
      //      ppiPthNod[k+1]+1,
      //	  ppiPthNod[k+2]+1, ppiPthNod[k+3]);
      fprintf(fp, "%11ld%11ld%11ld\n", ppiPthNod[k + 0], ppiPthNod[k + 1],
              ppiPthNod[k + 2]);
    }
  }

  fclose(fp);

  printf(" PthNod: %s\n", pchFilNam);
  return 0;
}

long WriteNodCrd(long writeFlg, char *pchIn, ArrFlt *nodcrd) {

  char pchFilNam[256];
  FILE *fp;
  long i, k, j;
  strcpy(pchFilNam, pchIn);
  if (writeFlg == 0) {
    strcat(pchFilNam, ".bxyz");
    if ((fp = fopen(pchFilNam, "wb")) == NULL) {
      printf("Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    if (fwrite(&(nodcrd->used), sizeof(long), 1, fp) != 1) {
      printf("file(%s.bxyz) write error 1!\n", pchFilNam);
      return -1;
    }
    for (i = 0; i < nodcrd->lev; i++) {
      if (nodcrd->arr[i] != NULL) {
        if (nodcrd->used > nodcrd->pos[i + 1]) {
          k = 3 * (nodcrd->pos[i + 1] - nodcrd->pos[i]);
          if (fwrite((nodcrd->arr[i]), sizeof(float), k, fp) != k) {
            printf("file(%s.bxyz) write error 2!\n", pchFilNam);
            return -1;
          }
        } else {
          k = 3 * (nodcrd->used - nodcrd->pos[i]);
          if (fwrite((nodcrd->arr[i]), sizeof(float), k, fp) != k) {
            printf("file(%s) write error! 3\n", pchFilNam);
            return -1;
          }
        }
      }
    }
  } else {
    strcat(pchFilNam, ".xyz");
    if ((fp = fopen(pchFilNam, "w")) == NULL) {
      printf("Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    fprintf(fp, "%11ld\n", (nodcrd->used));
    for (i = 0; i < nodcrd->lev; i++) {
      if (nodcrd->arr[i] != NULL) {
        if (nodcrd->used > nodcrd->pos[i + 1]) {
          k = (nodcrd->pos[i + 1] - nodcrd->pos[i]);
          for (j = 0; j < k; j++) {
            fprintf(fp, "%14.6e %14.6e %14.6e\n", (nodcrd->arr[i][3 * j]),
                    (nodcrd->arr[i][3 * j + 1]), (nodcrd->arr[i][3 * j + 2]));
          }
        } else {
          k = (nodcrd->used - nodcrd->pos[i]);
          for (j = 0; j < k; j++) {
            fprintf(fp, "%14.6e %14.6e %14.6e\n", (nodcrd->arr[i][3 * j]),
                    (nodcrd->arr[i][3 * j + 1]), (nodcrd->arr[i][3 * j + 2]));
          }
        } // if (nodcrd->used
      } // if (nodcrd->arr[i]
    }
  }
  fclose(fp);
  printf(" NodCtr: %s\n", pchFilNam);

  return 0;
}
long WriteNodCrd_Orig(long writeFlg, char *pchIn, long iMaxNod,
                      float *ppfNodCrd) {

  char pchFilNam[256];
  FILE *fp;
  long i, k, j;
  strcpy(pchFilNam, pchIn);
  if (writeFlg == 0) {
    strcat(pchFilNam, ".bxyz");
    if ((fp = fopen(pchFilNam, "wb")) == NULL) {
      printf("Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    if (fwrite(&iMaxNod, sizeof(long), 1, fp) != 1) {
      printf("file(%s.bxyz) write error 1!\n", pchFilNam);
      return -1;
    }

    k = 3 * iMaxNod;

    k = 3 * (iMaxNod);
    if (fwrite(ppfNodCrd, sizeof(float), k, fp) != k) {
      printf("file(%s.bxyz) write error 2!\n", pchFilNam);
      return -1;
    }
  } else {
    strcat(pchFilNam, ".xyz");
    if ((fp = fopen(pchFilNam, "w")) == NULL) {
      printf("Cannot open the file %s !\n", pchFilNam);
      return -1;
    }
    fprintf(fp, "%11ld\n", (iMaxNod));
    for (j = 0; j < iMaxNod; j++) {
      fprintf(fp, "%14.6e %14.6e %14.6e\n", ppfNodCrd[3 * j],
              ppfNodCrd[3 * j + 1], ppfNodCrd[3 * j + 2]);
    }
  }
  fclose(fp);
  printf(" NodCtr: %s\n", pchFilNam);

  return 0;
}

long EdgCtr_Orig(InfoEdgPth *oldpth, float *ppfNodCrd, float (*ppfEdgCtr)[3]) {

  long i, k, m, n1, n2;
  float *crd1, *crd2;

  for (i = 0; i < (oldpth->nedg); i++) {
    n1 = oldpth->edgnodpth[i].N1 - 1;
    n2 = oldpth->edgnodpth[i].N2 - 1;
    crd1 = &(ppfNodCrd[n1 * 3]);
    crd2 = &(ppfNodCrd[n2 * 3]);
    for (k = 0; k < 3; k++)
      ppfEdgCtr[i][k] = 0.5 * (crd1[k] + crd2[k]);
  }
  return (1);
}

long EdgCtr(InfoEdgPth *oldpth, ArrFlt *nodcrd, float (*ppfEdgCtr)[3]) {

  long i, k, m, n1, n2;
  float *crd1, *crd2;

  for (i = 0; i < (oldpth->nedg); i++) {
    n1 = oldpth->edgnodpth[i].N1 - 1;
    n2 = oldpth->edgnodpth[i].N2 - 1;
    crd1 = LocateNod(n1, nodcrd);
    crd2 = LocateNod(n2, nodcrd);
    for (k = 0; k < 3; k++)
      ppfEdgCtr[i][k] = 0.5 * (crd1[k] + crd2[k]);
  }
  return (1);
}

void RecursiveChar(float freq, long *k, char *pchTmp) {

  long i, j, iFlg;
  char pchNum[4];
  float fTmp;

  iFlg = 0;
  i = (long)freq;

  if (i >= 1) {
    if (*k >= 1) {
      fTmp = (freq - i);
      if (fTmp > 0.5) {
        i += 1;
        iFlg = 1;
      }
    }

    Num2Char(i, pchNum, &j);
    strcat(pchTmp, pchNum);
    if (*k == 0)
      strcat(pchTmp, "G\0");
    else if (*k == 1)
      strcat(pchTmp, "M\0");
    //    else if(*k==2) strcat(pchTmp, "K\0");
    if (iFlg == 0) {
      fTmp = (freq - i) * 1000;
      (*k) += 1;
      RecursiveChar(fTmp, k, pchTmp);
    } else
      return;

  } else if ((*k < 2)) {
    fTmp = freq * 1000;
    (*k) += 1;
    RecursiveChar(fTmp, k, pchTmp);
  } else {
    return;
  }
}

void Freq2Char(float freq, char *pchFreq) {

  long i, j;

  strcpy(pchFreq, "-\0");

  j = 0;
  RecursiveChar(freq, &j, pchFreq);
}

void WriteTessGeom(long writeFlg, char *pchIn, InfoEdgPth *oldpth,
                   ArrFlt *nodcrd) {

  long *PthNod;
  long i;

  CEMS_MALLOC1D(PthNod, 3 * oldpth->npth, long, i);

  // printf("%f,%f,%f\n",
  PthEdgToPthNod(oldpth);

  for (i = 0; i < oldpth->npth; i++) {
    PthNod[i * 3 + 0] = oldpth->pthedg[i].N1 + 1;
    PthNod[i * 3 + 1] = oldpth->pthedg[i].N2 + 1;
    PthNod[i * 3 + 2] = oldpth->pthedg[i].N3 + 1;
  }

  DelOpenBd(oldpth);

  WriteMomMax(pchIn, oldpth->nnod, oldpth->npth, oldpth->nedg, oldpth->nsrc);

  WriteNodCrd(writeFlg, pchIn, nodcrd);

  WritePthNod(writeFlg, pchIn, oldpth->npth, PthNod);

  for (i = 0; i < oldpth->nedg; i++) {
    oldpth->edgnodpth[i].N1 = oldpth->edgnodpth[i].N1 + 1;
    oldpth->edgnodpth[i].N2 = oldpth->edgnodpth[i].N2 + 1;
    oldpth->edgnodpth[i].N3 = oldpth->edgnodpth[i].N3 + 1;
    oldpth->edgnodpth[i].N4 = oldpth->edgnodpth[i].N4 + 1;
  }
  WriteEdgPth(writeFlg, pchIn, oldpth->nedg,
              (long *)&(oldpth->edgnodpth[0].N1));

  EdgCtr(oldpth, nodcrd, (float (*)[3])(oldpth->edgnodpth));
  WriteEdgCtr(writeFlg, pchIn, oldpth->nedg, (float *)(oldpth->edgnodpth));

  //  if(oldpth->nsrc >0)
  //    WriteEdgSrc(writeFlg,pchIn, oldpth->nsrc, oldpth->edgsrc,
  //    (float(*)[3])(oldpth->edgnodpth));
}
void WriteTessGeom_Orig(long writeFlg, char *pchIn, InfoEdgPth *oldpth,
                        float *ppfNodCrd) {
  long iMaxNod;

  long *PthNod;
  long i;

  CEMS_MALLOC1D(PthNod, 3 * oldpth->npth, long, i);

  iMaxNod = oldpth->nnod;
  // printf("%f,%f,%f\n",
  PthEdgToPthNod(oldpth);

  for (i = 0; i < oldpth->npth; i++) {
    PthNod[i * 3 + 0] = oldpth->pthedg[i].N1 + 1;
    PthNod[i * 3 + 1] = oldpth->pthedg[i].N2 + 1;
    PthNod[i * 3 + 2] = oldpth->pthedg[i].N3 + 1;
  }

  DelOpenBd(oldpth);

  WriteMomMax(pchIn, oldpth->nnod, oldpth->npth, oldpth->nedg, oldpth->nsrc);

  WriteNodCrd_Orig(writeFlg, pchIn, iMaxNod, ppfNodCrd);

  WritePthNod(writeFlg, pchIn, oldpth->npth, PthNod);

  for (i = 0; i < oldpth->nedg; i++) {
    oldpth->edgnodpth[i].N1 = oldpth->edgnodpth[i].N1 + 1;
    oldpth->edgnodpth[i].N2 = oldpth->edgnodpth[i].N2 + 1;
    oldpth->edgnodpth[i].N3 = oldpth->edgnodpth[i].N3 + 1;
    oldpth->edgnodpth[i].N4 = oldpth->edgnodpth[i].N4 + 1;
  }

  WriteEdgPth(writeFlg, pchIn, oldpth->nedg,
              (long *)&(oldpth->edgnodpth[0].N1));

  EdgCtr_Orig(oldpth, ppfNodCrd, (float (*)[3])(oldpth->edgnodpth));
  WriteEdgCtr(writeFlg, pchIn, oldpth->nedg, (float *)(oldpth->edgnodpth));

  //  if(oldpth->nsrc >0)
  //    WriteEdgSrc(writeFlg,pchIn, oldpth->nsrc, oldpth->edgsrc,
  //    (float(*)[3])(oldpth->edgnodpth));
}

// Find Out Input and Output Directory

long InOutInfo(long iArgc, char **ppchhArgv, float *freq, float *fNedLen,
               char *pchInFil, char *pchOutFil, float *scaleF, float *pfDltXyz,
               long *writeFlg, long *iChkFlg, long *iFineFlg) {

  char pchArgs[32], pchInDir[256], pchOutDir[256], *pchTmp, pchInTgt[256],
      pchFreq[64];
  long i, j, iInFlg, iOutFlg, iSegNum, iReadFlg;
  struct stat fsStat1, fsStat2;

  pchTmp = NULL;
  iInFlg = 0;
  iOutFlg = 0;

  iReadFlg = -100;
  if (iArgc < 2) {
    Message();
    return -1;
  }
  //=================================================================
  // PrePare For Reading Data From File TargetName.facet
  //=================================================================
  strcpy(pchInTgt, ppchhArgv[1]);

  strcpy(pchInDir, pchInTgt);
  strcpy(pchInFil, pchInDir);

  iReadFlg = FormatFlg(pchInFil);
  if (iReadFlg < 0) {
    printf(" None of Input File %s.cdb(.facet,.ipat,fem,dat) Being Found !!\n",
           pchInFil);
    return -1;
  }
  //=================================================================
  // Make New Directory For Writing Data To File TargetName.bipat/bxyz/bedge
  //=================================================================
  ReadGeomInp(pchInFil, freq, &iSegNum, scaleF, writeFlg, iChkFlg, iFineFlg);
  pfDltXyz[0] = 0;
  pfDltXyz[1] = 0;
  pfDltXyz[2] = 0;
  strcpy(pchFreq, " ====================== ");
  printf("%sMesh Program Is Running%s\n", pchFreq, pchFreq);
  printf(" Freqence(GHZ), Segments(>=6), Scale Factor:");
  printf("%10.6f,%3ld,%7.3f\n", *freq, iSegNum, *scaleF);
  if (iSegNum < 6) {
    printf(" Input Number Is Too Small(%4ld),Default Value of 6 Is Used!\n",
           iSegNum);
    iSegNum = 6;
  } else if (iSegNum > 15) {
    printf(" Input Number Is Too Large(%4ld),Default Value of 15 Is Used!\n",
           iSegNum);
    iSegNum = 15;
  }
  if (scaleF <= 0) {
    printf(" Scale Factor can not be negtive(%f),Default value of 1 is Used!\n",
           *scaleF);
    *scaleF = 1.0;
  }
  *fNedLen = ((0.3) / (*freq)) / ((float)iSegNum);
  printf(" Input Frequece Is:%10.3e(GHz), Wavelength is:%10.3e(m)\n", *freq,
         0.3 / (*freq));
  printf(" The Average Length of Segments Preferred Is:%6.3f(wl),%10.3e(m)\n",
         (1.0 / iSegNum), *fNedLen);
  strcpy(pchFreq, "\0");
  Freq2Char((*freq), pchFreq);
  //  printf("in %s\n",pchInTgt);
  strcpy(pchOutDir, pchInTgt);
  //  printf("out %s\n",pchOutFil);
  //  printf("out2 %s\n",pchOutDir);
  strcpy(pchOutFil, pchOutDir);
  //  strcat(pchOutFil, pchFreq);
  pchTmp = NULL;
  return (iReadFlg);
}

int ReadGeomInp(char *pchIn, float *freq, long *iSeg, float *scaleF,
                long *writeFlg, long *iCheckFlg, long *iFineFlg) {

  char pchFilNam[256], pchTmp[256];
  FILE *fp;
  long i, j, k;

  fp = NULL;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".geom_inp");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf(" No File Named %s !\n", pchFilNam);
    return (-1);
  }

  fgets(pchTmp, 256, fp);
  //  printf(" %s\n", pchTmp);
  sscanf(pchTmp, "%f", freq);

  //  printf("freq=====%f\n",*freq);

  fgets(pchTmp, 256, fp);
  //  printf(" %s\n", pchTmp);
  sscanf(pchTmp, "%ld", iSeg);

  fgets(pchTmp, 256, fp);
  //  printf(" %s\n", pchTmp);
  sscanf(pchTmp, "%f", scaleF);

  fgets(pchTmp, 256, fp);
  //  printf(" %s\n", pchTmp);
  sscanf(pchTmp, "%ld", writeFlg);

  fgets(pchTmp, 256, fp);
  //  printf(" %s\n", pchTmp);
  sscanf(pchTmp, "%ld", iFineFlg);

  fgets(pchTmp, 256, fp);
  //  printf(" %s\n", pchTmp);
  sscanf(pchTmp, "%ld", iCheckFlg);

  //  printf(" Edg With Plus Source =%d\n", *nEdgSrc);

  fclose(fp);

  return (0);
}

long ReadSrc(char *pchIn, long *nEdgSrc, long **ppiEdgSrc) {

  char pchFilNam[256], pchTmp[256];
  FILE *fp;
  long i, j, k;

  fp = NULL;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".src");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    //    printf(" No File Named %s !\n", pchFilNam);
    return (-1);
  }

  fgets(pchTmp, 256, fp);
  sscanf(pchTmp, "%ld", nEdgSrc);
  printf(" Edg With Plus Source =%ld\n", *nEdgSrc);

  i = (*nEdgSrc) << 1;
  i += (*nEdgSrc);
  CEMS_MALLOC1D((*ppiEdgSrc), i, long, j);

  j = 0;
  for (i = 0; i < (*nEdgSrc); i++) {
    fgets(pchTmp, 256, fp);
    sscanf(pchTmp, "%ld%ld%ld", (*ppiEdgSrc + j), (*ppiEdgSrc + j + 1),
           (*ppiEdgSrc + j + 2));
    j += 3;
  }

  fclose(fp);

  return (0);
}

long ReadFacet(char *pchIn, InfoEdgPth *oldpth, float **ppfNodCrd,
               PATCH **psPthNod, long **piEdgCurSrc, double *dMem) {
  char pchFilNam[256], pchTmp[256];
  FILE *fp;
  long i, j, k;
  int l1, l2, l3, l4;
  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".facet");
  if ((fp = fopen(pchFilNam, "r")) == NULL)
    return (-1);
  printf(" Open the file %s!\n", pchFilNam);

  for (i = 0; i < 4; i++)
    fgets(pchFilNam, 256, fp);
  fgets(pchTmp, 256, fp);
  sscanf(pchTmp, "%d", &l1);
  (oldpth->nnod) = l1;

  printf(" MaxNod: %ld\n", oldpth->nnod);
  k = 3 * oldpth->nnod;
  CEMS_MALLOC1D((*ppfNodCrd), k, float, j);
  (*dMem) += j;
  //  printf("sign 2\n");
  for (i = 0; i < oldpth->nnod; i++) {
    fgets(pchTmp, 256, fp);
    sscanf(pchTmp, "%f%f%f", &((*ppfNodCrd)[3 * i]), &((*ppfNodCrd)[3 * i + 1]),
           &((*ppfNodCrd)[3 * i + 2]));
    for (j = 0; j < 3; j++)
      if (fabsf((*ppfNodCrd)[i + j]) < 1.e-7)
        (*ppfNodCrd)[i + j] = 0.0;
  }

  for (i = 0; i < 2; i++)
    fgets(pchFilNam, 256, fp);
  fgets(pchTmp, 256, fp);
  sscanf(pchTmp, "%d", &l1);
  (oldpth->npth) = l1;
  printf(" MaxPth=%ld\n", oldpth->npth);
  k = oldpth->npth;
  CEMS_MALLOC1D((*psPthNod), k, PATCH, j);
  (*dMem) += j;
  //  printf(" Memory for psPthNod is =%10.3fM\n",j*1.0e-6);
  fflush(NULL);
  for (i = 0; i < (oldpth->npth); i++) {
    fgets(pchTmp, 256, fp);
    k = sscanf(pchTmp, "%d%d%d%d", &l1, &l2, &l3, &l4);
    ((*psPthNod + i)->N1) = l1;
    ((*psPthNod + i)->N2) = l2;
    ((*psPthNod + i)->N3) = l3;
    ((*psPthNod + i)->N4) = l4;
    if (k == 3)
      (*psPthNod)[i].N4 = 5;
    else if (k != 4)
      printf("Wrong when read file %s\n", pchFilNam);
  }
  fclose(fp);
  return (0);
}

/*
long ReadXyzPth(char *pchIn,InfoEdgPth *oldpth,
    float **ppfNodCrd, PATCH **psPthNod, long **piEdgCurSrc, double *dMem){

  char pchFilNam[256], *pchLine, *pchFrtNum, *pchNxtNum;
  FILE *fp;
  long i256,i,j,k,m;
  //  ssize_t read;

  pchLine	= NULL;
  pchFrtNum	= NULL;
  pchNxtNum	= NULL;
  fp		= NULL;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".cdb");
  if((fp=fopen(pchFilNam,"r"))==NULL){
    printf("Cannot open the file %s !\n", pchFilNam);
    return(-1);
  }

  i256 = 256;
  CEMS_MALLOC1D(pchLine, i256, char, j);
  for(i=0;i<6;i++){
    if( fgets(pchLine,i256, fp) == NULL) return(-2);
    //printf("Read = %zu\n",m);
  }
  pchFrtNum = strchr(pchLine, 32);
  oldpth->nnod = (long)(strtol(pchFrtNum,&pchNxtNum, 10));
  printf("MaxNod=%d\n",oldpth->nnod);

  if( fgets(pchLine,i256, fp) == NULL) return(-2);
  pchFrtNum = strchr(pchLine, 32);
  oldpth->npth = (long)(strtol(pchFrtNum,&pchNxtNum, 10));
  printf("MaxPth=%d\n", oldpth->npth);

  for(i=0;i<3;i++){
    if( fgets(pchLine,i256, fp) == NULL ) return(-2);
  }

  i = 3*(oldpth->nnod);
  CEMS_MALLOC1D((*ppfNodCrd), i, float,j);
  (*dMem) += j;
  i = oldpth->npth;
  CEMS_MALLOC1D((*psPthNod), i, PATCH,j);
  (*dMem) += j;

  // Read NodCrd
  k = 0;
  j = 0;
  pchFrtNum = pchLine;
  for(i=0; i<(oldpth->nnod); i++){
    if(  fgets(pchLine,i256, fp) == NULL) return(-2);
    pchFrtNum = pchLine +24;
    k =0;
    while(strcmp(pchFrtNum,"\r\n") !=0 && k<3){
      (*ppfNodCrd)[j+k] = (float)strtod(pchFrtNum,&pchNxtNum);
      pchFrtNum = pchNxtNum;
      k++;
    }	// NodCrd
    j += 3;
  }	// for(i<oldpth->nnod)

  // Read PthNod
  for(i=0;i<3;i++) fgets(pchLine,i256, fp);
  j =0;
  for(i=0; i<oldpth->npth; i++){
    fgets(pchLine, i256, fp);
    sscanf(pchLine,"%d%d%d%d%d%d%d%d%d%d%d%d%d%d",
        &m, &((*psPthNod + i)-> N4), &m, &m, &m, &m, &m, &m, &m, &m, &m,
        &((*psPthNod + i)->N1), &((*psPthNod + i)->N2), &((*psPthNod +i)->N3) );
  }

  fclose(fp);
  ReadSrc(pchIn, &(oldpth->nsrc), piEdgCurSrc);

  pchFrtNum     = NULL;
  pchNxtNum     = NULL;
  CEMS_FREE1D(pchLine);
  return(0);

}
*/

long ReadCDB(char *pchIn, InfoEdgPth *oldpth, float **ppfNodCrd,
             PATCH **psPthNod, long **piEdgCurSrc, double *dMem) {

  char pchFilNam[256], *pchLine, *pchFrtNum, *pchNxtNum;
  FILE *fp;
  long i256, i, j, k;
  int l1, l2, l3, l4, m;
  //  ssize_t read;

  pchLine = NULL;
  pchFrtNum = NULL;
  pchNxtNum = NULL;
  fp = NULL;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".cdb");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf("Cannot open the file %s !\n", pchFilNam);
    return (-1);
  }

  i256 = 256;
  CEMS_MALLOC1D(pchLine, i256, char, j);
  while (1) {
    // for(i=0;i<6;i++){
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
    if (strstr(pchLine, "NODE") != NULL)
      break;
    // printf("Read = %zu\n",m);
  }
  pchFrtNum = strchr(pchLine, 32);
  oldpth->nnod = (long)(strtol(pchFrtNum, &pchNxtNum, 10));
  printf(" MaxNod=%ld\n", oldpth->nnod);

  if (fgets(pchLine, i256, fp) == NULL)
    return (-2);
  pchFrtNum = strchr(pchLine, 32);
  oldpth->npth = (long)(strtol(pchFrtNum, &pchNxtNum, 10));
  printf(" MaxPth=%ld\n", oldpth->npth);

  while (1) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
    if (strstr(pchLine, "NBLOCK") != NULL)
      break;
  }
  if (fgets(pchLine, i256, fp) == NULL)
    return (-2);

  i = 3 * (oldpth->nnod);
  CEMS_MALLOC1D((*ppfNodCrd), i, float, j);
  (*dMem) += j;
  i = oldpth->npth;
  CEMS_MALLOC1D((*psPthNod), i, PATCH, j);
  (*dMem) += j;

  // Read NodCrd
  k = 0;
  j = 0;
  pchFrtNum = pchLine;
  for (i = 0; i < (oldpth->nnod); i++) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
    pchFrtNum = pchLine + 24;
    k = 0;
    while (strcmp(pchFrtNum, "\r\n") != 0 && k < 3) {
      (*ppfNodCrd)[j + k] = (float)strtod(pchFrtNum, &pchNxtNum);
      pchFrtNum = pchNxtNum;
      k++;
    } // NodCrd
    j += 3;
  } // for(i<oldpth->nnod)

  while (1) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
    if (strstr(pchLine, "EBLOCK") != NULL)
      break;
  }
  if (fgets(pchLine, i256, fp) == NULL)
    return (-2);
  // Read PthNod
  // for(i=0;i<3;i++) fgets(pchLine,i256, fp);
  j = 0;
  for (i = 0; i < oldpth->npth; i++) {
    fgets(pchLine, i256, fp);
    sscanf(pchLine, "%d%d%d%d%d%d%d%d%d%d%d%d%d%d", &m, &l4, &m, &m, &m, &m, &m,
           &m, &m, &m, &m, &(l1), &l2, &l3);
    ((*psPthNod + i)->N4) = l4;
    ((*psPthNod + i)->N3) = l3;
    ((*psPthNod + i)->N2) = l2;
    ((*psPthNod + i)->N1) = l1;
  }

  fclose(fp);
  ReadSrc(pchIn, &(oldpth->nsrc), piEdgCurSrc);

  pchFrtNum = NULL;
  pchNxtNum = NULL;
  CEMS_FREE1D(pchLine);
  return (0);
}

long Readmsh(char *pchIn, InfoEdgPth *oldpth, float **ppfNodCrd,
             PATCH **psPthNod, long **piEdgCurSrc, double *dMem) {

  char pchFilNam[256], *pchLine, *pchFrtNum, *pchNxtNum;
  FILE *fp;
  long i256, i, j, k, m;
  int nodenum, patchnum, node1, node2, node3, nodenum1, patchnum1;
  float nodex, nodey, nodez;
  //  ssize_t read;

  pchLine = NULL;
  pchFrtNum = NULL;
  pchNxtNum = NULL;
  fp = NULL;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".msh");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf("Cannot open the file %s !\n", pchFilNam);
    return (-1);
  }

  i256 = 256;
  CEMS_MALLOC1D(pchLine, i256, char, j);
  for (i = 0; i < 2; i++) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
  }

  nodenum = 0;
  do {
    nodenum = nodenum + 1;
    fgets(pchLine, i256, fp);
  } while (pchLine[0] != 101);

  oldpth->nnod = nodenum - 1;

  for (i = 0; i < 2; i++) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
  }
  patchnum = 0;
  do {
    patchnum = patchnum + 1;
    fgets(pchLine, i256, fp);
  } while (pchLine[0] != 101);

  oldpth->npth = patchnum - 1;

  i = 3 * (oldpth->nnod);
  CEMS_MALLOC1D((*ppfNodCrd), i, float, j);
  (*dMem) += j;
  i = oldpth->npth;
  CEMS_MALLOC1D((*psPthNod), i, PATCH, j);
  (*dMem) += j;
  rewind(fp);

  // Read NodCrd
  j = 0;
  for (i = 0; i < 2; i++) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
  }

  for (i = 0; i < nodenum - 1; i++) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
    sscanf(pchLine, "%d%f%f%f", &nodenum1, &nodex, &nodey, &nodez);
    (*ppfNodCrd)[j + 0] = nodex;
    (*ppfNodCrd)[j + 1] = nodey;
    (*ppfNodCrd)[j + 2] = nodez;
    j = j + 3;
  }

  j = 0;
  for (i = 0; i < 3; i++) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
  }

  // Read PthNod
  for (i = 0; i < patchnum - 1; i++) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
    sscanf(pchLine, "%d%d%d%d", &patchnum1, &node1, &node2, &node3);
    (*psPthNod)[i].N1 = node1;
    (*psPthNod)[i].N2 = node2;
    (*psPthNod)[i].N3 = node3;
    (*psPthNod)[i].N4 = 5;
  }

  fclose(fp);

  pchFrtNum = NULL;
  pchNxtNum = NULL;
  CEMS_FREE1D(pchLine);
  return (0);
}

// Read fem file from Hypermesh
long ReadFEM(char *pchIn, InfoEdgPth *oldpth, float **ppfNodCrd,
             PATCH **psPthNod, long **piEdgCurSrc, double *dMem) {

  char pchFilNam[256], pchTmp[256], *pchLine, *pchFrtNum, *pchNxtNum;
  FILE *fp;
  long i256, i, j, k, n, iFlg, iNodStr, iPthStr;

  char pchFrtNum1[256], pchFrtNum2[256], pchFrtNum3[256], s[256];
  char cmp1[5] = {0, 0, 0, 0, 0}, cmp2[7] = {0, 0, 0, 0, 0, 0, 0};
  int l1, l2, l3, l4, m;
  pchLine = NULL;
  pchFrtNum = NULL;
  pchNxtNum = NULL;
  fp = NULL;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".fem");
  i256 = 256;
  CEMS_MALLOC1D(pchLine, i256, char, j);
  iFlg = 0;

  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf(" Cannot open the file %s !\n", pchFilNam);
    return (-1);
  }

  iNodStr = 0; // number of lines before nodcrd
  if (fgets(pchLine, i256, fp) == NULL)
    return (-2);
  while ((i = strncmp("GRID", pchLine, 4)) != 0) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
    iNodStr++;
  }

  j = 1;

  while (iFlg != 1) {
    fgets(pchLine, i256, fp);
    if (strncmp("GRID", pchLine, 4) == 0) {
      j++;
    } else
      iFlg = 1;
  }

  oldpth->nnod = j;
  printf(" MaxNod=%ld\n", oldpth->nnod);

  iPthStr = 1; // number of lines before ipat
  if (fgets(pchLine, i256, fp) == NULL)
    return (-2);
  while ((i = strncmp("CTRIA3", pchLine, 6)) != 0) {
    if (fgets(pchLine, i256, fp) == NULL)
      return (-2);
    iPthStr++;
  }

  j = 1;
  while (iFlg != 2) {
    fgets(pchLine, i256, fp);
    if (strncmp("CTRIA3", pchLine, 6) == 0)
      j++;
    else
      iFlg = 2;
  }

  oldpth->npth = j;
  printf(" MaxPth=%ld\n", oldpth->npth);

  i = 3 * (oldpth->nnod);
  CEMS_MALLOC1D((*ppfNodCrd), (i + 1), float, j);
  (*dMem) += j;
  i = (oldpth->npth);
  CEMS_MALLOC1D((*psPthNod), (i + 1), PATCH, j);
  (*dMem) += j;

  fclose(fp);

  // READ NodCrd
  for (m = 0; m < 8; m++) {
    pchFrtNum1[m] = 0;
    pchFrtNum2[m] = 0;
    pchFrtNum3[m] = 0;
  }

  fp = fopen(pchFilNam, "r");
  for (i = 0; i < iNodStr; i++) {
    fgets(pchLine, i256, fp); //==NULL) return(-2);
  }
  j = 0;
  for (i = 0; i < oldpth->nnod; i++) {
    fgets(pchLine, i256, fp); //== NULL) return(-2);

    pchFrtNum = pchLine + 24;

    pchFrtNum = pchLine + 24;
    strcpy(pchFrtNum1, pchFrtNum);
    strcpy(pchFrtNum1 + 8, "\0");
    pchFrtNum = pchLine + 32;
    strcpy(pchFrtNum2, pchFrtNum);
    pchFrtNum = pchLine + 40;
    strcpy(pchFrtNum1 + 8, "\0");
    strcpy(pchFrtNum3, pchFrtNum);
    strcpy(pchFrtNum1 + 8, "\0");

    (*ppfNodCrd)[j] = (float)strtod(pchFrtNum1, &pchNxtNum);
    // printf("%f\n",(*ppfNodCrd)[j+1]);
    (*ppfNodCrd)[j + 1] = (float)strtod(pchFrtNum2, &pchNxtNum);

    (*ppfNodCrd)[j + 2] = (float)strtod(pchFrtNum3, &pchNxtNum);

    pchFrtNum = pchNxtNum;

    for (m = 0; m < 8; m++) {
      pchFrtNum1[m] = 0;
      pchFrtNum2[m] = 0;
      pchFrtNum3[m] = 0;
    }

    // NodCrd
    j += 3;
    // for(i<oldpth->nnod)
  }

  // Read PthNod
  for (i = 0; i < iPthStr; i++)
    fgets(pchLine, i256, fp);
  for (i = 0; i < oldpth->npth; i++) {
    fgets(pchLine, i256, fp);
    sscanf(pchLine, "%s%d%d%d%d%d", s, &m, &l4, &l1, &l2, &l3);
    (*psPthNod + i)->N4 = l4;
    (*psPthNod + i)->N3 = l3;
    (*psPthNod + i)->N2 = l2;
    (*psPthNod + i)->N1 = l1;
  }
  fclose(fp);
  ReadSrc(pchIn, &(oldpth->nsrc), piEdgCurSrc);

  pchFrtNum = NULL;
  pchNxtNum = NULL;
  CEMS_FREE1D(pchLine);

  return (0);
}

long FindMaxCatia(char *pchIn, long *iMaxNod, long *iMaxPth) {

  char pchFilNam[256], *pchLine, *pchFrtNum, *pchNxtNum;
  FILE *fp;
  long i256, i, j, k, m;

  pchLine = NULL;
  pchFrtNum = NULL;
  pchNxtNum = NULL;
  fp = NULL;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".dat");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf(" Cannot open the file %s !\n", pchFilNam);
    return (-1);
  }

  i256 = 256;
  CEMS_MALLOC1D(pchLine, i256, char, j);
  while (1) {
    if (fgets(pchLine, i256, fp) == NULL) {
      fclose(fp);
      return (-2);
    }
    if (strstr(pchLine, "NODES") != NULL)
      break;
  }

  if (fgets(pchLine, i256, fp) == NULL) {
    fclose(fp);
    return (-2);
  }
  i = 0;
  while (1) {
    if (fgets(pchLine, i256, fp) == NULL) {
      fclose(fp);
      return (-2);
    }
    if (strstr(pchLine, "GRID*") == NULL)
      break;
    if (fgets(pchLine, i256, fp) == NULL) {
      fclose(fp);
      return (-2);
    }
    i++;
  }
  *iMaxNod = i;
  i = 0;
  while (1) {
    if (fgets(pchLine, i256, fp) == NULL)
      break;
    if (strstr(pchLine, "CTRIA3") != NULL)
      i++;
  }

  *iMaxPth = i;

  pchFrtNum = NULL;
  pchNxtNum = NULL;
  CEMS_FREE1D(pchLine);

  fclose(fp);
  return 0;
}
// read file generated by Catia
long ReadCatia(char *pchIn, InfoEdgPth *oldpth, float **ppfNodCrd,
               PATCH **psPthNod, long **piEdgCurSrc, double *dMem) {

  char pchFilNam[256], runname[256], *pchLine, *pchFrtNum, *pchNxtNum;
  FILE *fp;
  long i256, i, j, k;
  int l1, l2, l3, l4, m;
  int clength;
  long *PthNod;
  pchLine = NULL;
  pchFrtNum = NULL;
  pchNxtNum = NULL;
  fp = NULL;

  FindMaxCatia(pchIn, &i, &j);

  oldpth->nnod = i;
  printf(" MaxNod=%ld\n", oldpth->nnod);
  oldpth->npth = j;
  printf(" MaxPth=%ld\n", oldpth->npth);

  i = 3 * (oldpth->nnod);
  CEMS_MALLOC1D((*ppfNodCrd), i, float, j);
  (*dMem) += j;
  i = oldpth->npth;
  CEMS_MALLOC1D(PthNod, i * 3, long, j);

  CEMS_MALLOC1D((*psPthNod), i, PATCH, j);
  (*dMem) += j;

  strcpy(pchFilNam, pchIn);
  strcat(pchFilNam, ".dat");
  if ((fp = fopen(pchFilNam, "r")) == NULL) {
    printf(" Cannot open the file %s !\n", pchFilNam);
    return (-1);
  }

  i256 = 256;
  CEMS_MALLOC1D(pchLine, i256, char, j);

  // Read NodCrd
  k = 0;
  j = 0;
  i = 0;

  strcpy((runname), pchFilNam);
  strcat(runname, " ");
  clength = 0;
  clength = strlen(runname);

  int nnod, npatch;
  nnod = oldpth->nnod;
  npatch = oldpth->npth;
  readcatia_(&nnod, &npatch, *ppfNodCrd, PthNod, &clength, runname);

  for (i = 0; i < npatch; i++) {
    (*psPthNod)[i].N1 = PthNod[3 * i + 0];
    (*psPthNod)[i].N2 = PthNod[3 * i + 1];
    (*psPthNod)[i].N3 = PthNod[3 * i + 2];
    (*psPthNod)[i].N4 = 0;
  }
  fclose(fp);
  CEMS_FREE1D(PthNod);
  pchFrtNum = NULL;
  pchNxtNum = NULL;
  CEMS_FREE1D(pchLine);
  return (0);
}


#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* ltrim(char* s) {
    while (*s && (*s==' ' || *s=='\t' || *s=='\r' || *s=='\n')) ++s;
    return s;
}
static void rstrip(char* s) {
    size_t n = strlen(s);
    while (n>0 && (s[n-1]==' ' || s[n-1]=='\t' || s[n-1]=='\r' || s[n-1]=='\n')) {
        s[--n] = '\0';
    }
}
static int is_blank_or_comment(const char* p) {
    if (*p=='\0') return 1;
    if (*p=='$')  return 1;
    return 0;
}

static void CountRdat(FILE* fp, int* maxnode, int* maxpatch) {
    char line[2048];
    int nnode = 0, npth = 0;
    rewind(fp);
    while (fgets(line, sizeof(line), fp)) {
        char* p = ltrim(line);
        if (is_blank_or_comment(p)) continue;
        if (strncmp(p, "GRID*", 5) == 0)  nnode++;
        if (strncmp(p, "CTRIA3", 6) == 0) npth++;
    }
    rewind(fp);
    *maxnode = nnode;
    *maxpatch = npth;
}

// 读下一条“有效行”（跳过空行/注释）。返回 1 成功，0 EOF。
static int next_data_line(FILE* fp, char* buf, size_t bufsz) {
    while (fgets(buf, bufsz, fp)) {
        rstrip(buf);
        char* p = ltrim(buf);
        if (is_blank_or_comment(p)) continue;
        // 把左trim后的内容搬到开头，方便 sscanf
        if (p != buf) memmove(buf, p, strlen(p)+1);
        return 1;
    }
    return 0;
}

long Readrdat(char *pchIn, InfoEdgPth *oldpth,
              float **ppfNodCrd, PATCH **psPthNod,
              long **piEdgCurSrc, double *dMem)
{
    char pchFilNam[256];
    FILE* fp = NULL;
    long i, j;

    (void)piEdgCurSrc;

    strcpy(pchFilNam, pchIn);
    strcat(pchFilNam, ".rdat");

    fp = fopen(pchFilNam, "r");
    if (!fp) {
        printf(" Cannot open the file %s !\n", pchFilNam);
        return -1;
    }

    int maxnode=0, maxpatch=0;
    CountRdat(fp, &maxnode, &maxpatch);

    if (maxnode <= 0 || maxpatch <= 0) {
        printf(" ERROR: invalid counts from %s: maxnode=%d maxpatch=%d\n",
               pchFilNam, maxnode, maxpatch);
        fclose(fp);
        return -2;
    }

    oldpth->nnod = maxnode;
    oldpth->npth = maxpatch;
    printf(" MaxNod=%ld\n", oldpth->nnod);
    printf(" MaxPth=%ld\n", oldpth->npth);
    fflush(NULL);

    // allocate
    i = 3 * oldpth->nnod;
    CEMS_MALLOC1D((*ppfNodCrd), i, float, j);
    (*dMem) += j;

    long* PthNod = NULL;
    i = 3 * oldpth->npth;
    CEMS_MALLOC1D(PthNod, i, long, j);

    i = oldpth->npth;
    CEMS_MALLOC1D((*psPthNod), i, PATCH, j);
    (*dMem) += j;

    // ------------------------------------------------------------
    // Pass-2: parse data
    // ------------------------------------------------------------
    char line[2048];
    int node_idx = 0;
    int tri_idx  = 0;

    // 找到第一个 GRID*
    while (next_data_line(fp, line, sizeof(line))) {
        if (strncmp(line, "GRID*", 5) == 0) break;
    }
    if (strncmp(line, "GRID*", 5) != 0) {
        printf(" ERROR: no GRID* found in %s\n", pchFilNam);
        fclose(fp);
        CEMS_FREE1D(PthNod);
        return -3;
    }

    // 读节点：支持两种形式
    // A) GRID* id ... x y ... id2   (id2 在同一行)
    // B) GRID* id ... x y           (id2 可能下一行单独出现，也可能根本没有)
    // 然后必有一行 "* id z"
    while (1) {
        if (strncmp(line, "GRID*", 5) != 0) break;

        long id = 0, id2 = 0;
        double x = 0.0, y = 0.0, z = 0.0;

        // 先把本行中的数都尽量读出来：可能是 "GRID* id x y" 或 "GRID* id x y id2"
        // 这里用 sscanf 的“从后往前”并不方便，所以先做两个模式尝试：
        int nread = 0;
        // 模式1：GRID* id x y id2
        nread = sscanf(line, "GRID* %ld %lf %lf %ld", &id, &x, &y, &id2);
        if (nread < 3) {
            // 模式2：GRID* id (junk) x y (id2)
            // 你的文件里 junk 很多空白字段，可能还有一个整数
            long junk = 0;
            nread = sscanf(line, "GRID* %ld %ld %lf %lf %ld", &id, &junk, &x, &y, &id2);
        }
        if (nread < 4) id2 = id;  // 如果没读到 id2，就先用 id 顶上

        // 有些文件会在下一行单独给一个 "id2"，我们看一眼下一条数据行：
        long peek_int = 0;
        long star_id  = 0;
        double star_z = 0.0;

        // 读取下一条有效行
        if (!next_data_line(fp, line, sizeof(line))) {
            printf(" ERROR: unexpected EOF after GRID* id=%ld\n", id);
            break;
        }

        // 如果这一行不是 "*" 开头，而是单独一个整数，就把它当作 id2，再读下一行
        if (line[0] != '*') {
            if (sscanf(line, "%ld", &peek_int) == 1) {
                id2 = peek_int;
                if (!next_data_line(fp, line, sizeof(line))) {
                    printf(" ERROR: unexpected EOF after id2 line (id=%ld)\n", id);
                    break;
                }
            }
        }

        // 现在 line 应该是 "* id z"
        if (line[0] != '*' || sscanf(line, "* %ld %lf", &star_id, &star_z) != 2) {
            printf(" ERROR: expected '* id z' after GRID*, got:\n");
            printf(" %s\n", line);
            break;
        }
        z = star_z;

        // 存节点（按出现顺序）
        node_idx++;
        if (node_idx > maxnode) {
            printf(" ERROR: GRID* count exceeds maxnode (%d)\n", maxnode);
            break;
        }
        (*ppfNodCrd)[(node_idx-1)*3 + 0] = (float)x;
        (*ppfNodCrd)[(node_idx-1)*3 + 1] = (float)y;
        (*ppfNodCrd)[(node_idx-1)*3 + 2] = (float)z;

        // 继续读下一条有效行（可能是下一个 GRID*，也可能已进入 CTRIA3）
        if (!next_data_line(fp, line, sizeof(line))) {
            line[0] = '\0';
            break;
        }
        if (strncmp(line, "GRID*", 5) != 0) break;
    }

    // 现在 line 可能已经是 CTRIA3 或其它；继续扫描 triangles
    do {
        if (strncmp(line, "CTRIA3", 6) == 0) {
            long eid=0, pid=0, n1=0, n2=0, n3=0;
            if (sscanf(line, "CTRIA3 %ld %ld %ld %ld %ld", &eid, &pid, &n1, &n2, &n3) == 5) {
                tri_idx++;
                if (tri_idx > maxpatch) {
                    printf(" ERROR: CTRIA3 count exceeds maxpatch (%d)\n", maxpatch);
                    break;
                }
                PthNod[(tri_idx-1)*3 + 0] = n1;
                PthNod[(tri_idx-1)*3 + 1] = n2;
                PthNod[(tri_idx-1)*3 + 2] = n3;
            } else {
                printf(" ERROR: failed to parse CTRIA3 line:\n %s\n", line);
                break;
            }
        }
    } while (next_data_line(fp, line, sizeof(line)));

    if (node_idx != maxnode) {
        printf(" ERROR: node count mismatch: parsed=%d expected=%d\n", node_idx, maxnode);
        fclose(fp);
        CEMS_FREE1D(PthNod);
        return -4;
    }
    if (tri_idx != maxpatch) {
        printf(" ERROR: patch count mismatch: parsed=%d expected=%d\n", tri_idx, maxpatch);
        fclose(fp);
        CEMS_FREE1D(PthNod);
        return -5;
    }

    // fill PATCH
    for (i = 0; i < oldpth->npth; i++) {
        (*psPthNod)[i].N1 = PthNod[3*i + 0];
        (*psPthNod)[i].N2 = PthNod[3*i + 1];
        (*psPthNod)[i].N3 = PthNod[3*i + 2];
        (*psPthNod)[i].N4 = 0;
    }

    fclose(fp);
    CEMS_FREE1D(PthNod);
    return 0;
}

