/*
 *
 *
 */

#ifndef _IO_H_
#define _IO_H_

#include "geominfo.h"

//long ReadSrc(char *pchIn, long *nEdgSrc, long **ppiEdgSrc);
long FormatFlg(char *pchIn);
long ReadCDB(char *pchIn,InfoEdgPth *pth, float **ppfNodCrd,
    PATCH **psPthNod, long **piEdgCurSrc, double *dMem);

long ReadCatia(char *pchIn,InfoEdgPth *oldpth,
    float **ppfNodCrd, PATCH **psPthNod, long **piEdgCurSrc, double *dMem);

long Readmsh(char *pchIn,InfoEdgPth *oldpth,
    float **ppfNodCrd, PATCH **psPthNod, long **piEdgCurSrc, double *dMem);

long ReadFEM(char *pchIn,InfoEdgPth *oldpth,
    float **ppfNodCrd, PATCH **psPthNod, long **piEdgCurSrc, double *dMem);

long ReadFacet(char *pchIn,InfoEdgPth *oldpth,
    float **ppfNodCrd, PATCH **psPthNod, long **piEdgCurSrc, double *dMem);
long ReadNodCrd(char *pchIn, float **ppfNodCrd);

long ReadPatch(char *pchIn, PATCH **psPthNod);
long ReadASCII(char *pchIn, InfoEdgPth *pth, float **ppfNodCrd, PATCH **psPthNod,
    long **piEdgCurSrc, double *dMem);

void WriteTessGeom(long writeFlg, char *pchIn, InfoEdgPth *oldpth, ArrFlt *nodcrd);

//long InOutInfo(long iargc,char **iArgv,float *freq, float *fNedLen, char *pcInFil, char *pcOutFil, float *scaleF, float *pfDltXyz);
long InOutInfo(long iArgc,char **ppchhArgv, float *freq, float *fNedLen, char *pchInFil, char *pchOutFil,float *scaleF, float *pfDltXyz,long *writeFlg,long *iChkFlg, long *iFineFlg);


long InOutInfoSim(long iargc,char **iArgv,float *freq, float *fNedLen, char *pcInFil, char *pcOutFil, float *scaleF);

long WriteTri(char *pchIn, float scaleF, InfoEdgPth *oldpth, float *ppfNodCrd, PATCH *psPthNod,
    long *piEdgCurSrc, double *dMem);

long ReadGeomInp(char *pchIn, float *freq, long *iSeg, float *scaleF, long *writeFlg,
long *iCheckFlg, long *iFineFlg);

#endif // _IO_H_
