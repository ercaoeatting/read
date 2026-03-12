/*
 *
 *
 */

#ifndef _GEOMINFO_H_
#define _GEOMINFO_H_

#include <memory.h>
#include <assert.h>

#ifndef MAX
#define MAX(a,b) ((a)>(b)?(a):(b))
#endif
#ifndef MIN
#define MIN(a,b) ((a)<(b)?(a):(b))
#endif

#define CHECKERR(ierr) assert(!(ierr))
#define CHECKTURE(iture) assert((iture))
#define FALSE 0
#define INITMEM(m, base) {\
  long I_; for(I_=0;I_<m;I_++) (base)[I_]=0;\
}

#define CEMS_MALLOC1D(base, nmem, type,m) {\
  (m) = (nmem) * sizeof(type);\
  (base) = (type*)malloc( (m) ); \
  assert((base) != NULL); \
  INITMEM((m),(char*)(base));\
  (m) = (nmem)* sizeof(type);;\
}

#define CEMS_MALLOC2D(base, row, col, type,i, m) {\
  CHECKERR(((row>0)&&(col>0)) == FALSE); \
  (base) = (type **) malloc( (row)* sizeof(type *)); \
  i = (row)*(col);\
  CEMS_MALLOC1D((base)[0], i, type,m);\
  for(i=1; i<row; i++) (base)[i] = (base)[i-1] + col;\
}

#define CEMS_FREE1D(base) { \
  if((base) != NULL) free((base)); (base) = NULL; \
}

#define CEMS_FREE2D(base) {\
  if((base) != NULL) { \
    CEMS_FREE1D((base)[0]); CEMS_FREE1D((base));\
  }\
}

#define SWAP(v1,v2,tmp) {\
  tmp = (v1); (v1)=(v2); (v2)=tmp;\
}


typedef struct {
  long lev;
  long used;
  long *pos;
  float **arr;
} ArrFlt;
/*
typedef struct {
  long used;
  long *pos;
  long **arr;
} ArrInt;

typedef struct{
  long lev;
  ArrFlt *nodcrd;
  ArrFlt *edglen;
  ArrInt *edgnodpth;
  ArrInt *pthedg;
} PthInfo;
*/
// used for pthedg , pthnod, and edgpth
// for pthnod: N1, N2 and N3 denote three nodes of one trangular patch, N4 is the type of media
// for pthedg: N1, N2 and N3 denote three edges of one trangular patch, N4 is the type of media
// for edgpth: N1 and N2 denote two nodes of one edge, 
//             N3 and N4 denote two patches of one edge
typedef struct{
  long N1, N2, N3, N4;
}PATCH;

typedef struct{
  long nnod,npth,nedg,nbrd,nsrc;
  long *edgsrc;
  float *edglen;
  PATCH *pthedg;
  PATCH *edgnodpth;
} InfoEdgPth;
	
/* Function */
//PthInfo *PthInfoCreate();
//void PthInfoDestroy(PthInfo **pth);
ArrFlt *ArrFltCreate();
void ArrFltDestroy(ArrFlt **arr);
InfoEdgPth *InfoEdgPthCreate();
void InfoEdgPthDestroy(InfoEdgPth **pth);

void CvtIdxCFort(long iFlg, long iMaxEdg, long iMaxPth, PATCH *psEdgPth, PATCH *psPthNod );

long PthEdgLen(long iTotEdg, long iTotPth, PATCH *psedgnodpth,
    float (*ppfNodCrd)[3], PATCH *psPthNod, float *pfLen);
long PthNod2PthEdg(long iTotEdg, long iTotPth,
    PATCH *psEdgPth, PATCH *psPthNod, PATCH *psPth3Edg) ;
void ReoderPthEdg(long npth, PATCH *psEdgPth, PATCH *psPthNod, PATCH *psPth3Edg);

double AvgEdgLen(long iTot, float *pfLen);

float *LocateNod(long i, ArrFlt *nodcrd);

long FineMesh(long iLev, InfoEdgPth **oldpth, InfoEdgPth **newpth, ArrFlt *nodcrd, double *dnewAvgLen,
    float fNedLen, double *dMem);

void GetPthNod(long oldpthtag, PATCH *pthedg, InfoEdgPth *oldpth, long *nod);

void ShapeOfPatch(char *pchOut, InfoEdgPth *pth);

long TessCvt(InfoEdgPth **oldpth, InfoEdgPth **newpth, ArrFlt *nodcrd, 
    float **ppfNodCrd, double *dOrgAvgLen, float fNedLen, float fLambda, long *iTesLev, long *iLev, double *dMem);

long DelOpenBd(InfoEdgPth *edgpth);

void swap(long *a,long *b);

#endif /* _GEOMINFO_H_ */
