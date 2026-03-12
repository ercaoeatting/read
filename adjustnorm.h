#ifndef _ADJUSTNORM_H_
#define _ADJUSTNORM_H_

long CheckNorm(char *pchFilNam, long iMaxPth, long iMaxEdg, long (*ppiPthNod)[4],
    long (*ppiEdgPth)[4]);

long AdjustNorm(char *pchFilNam, long iMaxNod, long iMaxPth, long iMaxEdg, long iBrd, 
    long (*ppiPthNod)[4],
    long (*ppiPthEdg)[4], long (*ppiEdgPth)[4], float (*ppfNodCrd)[3]);

#endif
