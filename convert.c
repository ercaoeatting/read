/*cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc*/
/*c.....This code is to transform information in file of '***.facet' into..c*/
/*c............information stored in files of '***.face' and '***.edge'....c*/
/*c...........................for RWG-based MoM............................c*/  
/*c................The computaional complexity is NlogN....................c*/
/*c................Hpsort in Numerical Recipe is uesed....................c*/
/*c.....................Written by Xin-Qing Sheng..........................c*/
/*c...........................May 14, 1999...............................c*/
/*cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc*/
//#include "f2c.h"
#include "io.h"
#include "geominfo.h"
#include "timer.h"
#include "equaledge.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

void edgkey(float rt1, float rt2, float *rkey);
void edgestatus(long mxnodes, long mxeles, long mxedges, long mxtran,
      float nodcrd[][3],long iedge[][4],long ke,float *edge_ave, float *lenmax, float *lenmin);

void edgenod(long i,long *j,long *k);

void com(long *i,long *j,long *iflag);

void hpsort(long n,float ra[],long iqof[],long iqfo[]);

void edgenode(long mxnodes, long mxeles, long mxedges, long mxtran,
    long (*pthnod)[4],long *iqfo,long *itmp,long *ied,long *kd1,long *kd2,long *iflagd)
{
  long kd ;
  kd=iqfo[*itmp]-((iqfo[*itmp]-1)/3)*3-1;
  *ied=(iqfo[*itmp]-1)/3+1-1;  
  edgenod(kd,kd1,kd2);
  *kd1=pthnod[*ied][*kd1];
  *kd2=pthnod[*ied][*kd2];
  com(kd1,kd2,iflagd);  

}   


void convert( long mxnodes,long mxeles, long *mxedges, long mxtran,
    long mxequal,float (*nodcrd)[3],long (*pthnod)[4],float *rp,long *iqof,long *iqfo,
    long ip[],long *equalflag,long (*iedge)[4], long *nbrd)
{
  long unequalmax,unequaltmp,equalmax;
  float edge_ave,lenmax, lenmin, rt1,rts,rt2,rtmp4;
  long mn,i,kl,mtl,kk,j,iflag1,iflag2,ktmp,k1,k2;
  long ke,edgeflag,i1,itmp,ied,kd1,kd2,iflagd,l1,l2,ie1,ie2;
  long numedgetri,equaltmp,test;
  long kuneq1,kuneq2,iflaguneq,iequltmp;
  long kt;
  /*.......Label edges*/
  kl=mxeles;
  mtl=3*kl;

  for(i=0;i<kl;i++)
  {  
    ktmp=3*i;
    for(j=0;j<3;j++)      
    {
      edgenod(j,&k1,&k2);
      kk=ktmp+j;
      //      printf("ffff %ld %ld %ld\n",k1,k2,mtl);
      rt1=pthnod[i][k1];
      rt2=pthnod[i][k2];
      //      printf("jjjjj %f %f %ld\n",rt1,rt2,kk);
      edgkey(rt1, rt2, (rp + kk) );  
      //      printf("after %f %f %ld\n",rt1,rt2,kk);     
    }
  }


  hpsort(mtl,rp,iqof,iqfo);
  ke=1;
  ip[0]=1;
  edgeflag=0;
  unequalmax=1;
  unequaltmp=1;
  numedgetri=0;
  equalmax=0;
  equaltmp=0;
  for(i=1;i<mtl;i++)
  {
    i1=i-1;
    /*  for(kt=0;kt<mtl;kt++)
	printf("rp=== %f %ld %ld\n",rp[kt],kt,i);
	scanf("%ld",&kt);*/
    if (fabsf(rp[i] -rp[i1])>1.0e-8) 
    {
      if (equaltmp>0)
      {

	if (equalmax<equaltmp) equalmax=equaltmp;

	equaledge(mxnodes, mxeles, *mxedges, mxtran,mxequal,
	    equalflag,i,&ke,pthnod,iqfo,ip,iedge,
	    &equaltmp,mtl,&numedgetri);
	equaltmp =0;
      }
      else
      {
	unequaltmp = unequaltmp+1;
	if ( unequalmax<unequaltmp) 
	  unequalmax= unequaltmp;
	numedgetri=numedgetri+1;
	itmp=i-1;
	edgenode(mxnodes, mxeles, *mxedges, mxtran,
	    pthnod,iqfo,&itmp,&ied,&kd1,&kd2, &iflagd);
	//void edgenode(long mxnodes, long mxeles, long mxedges, long mxtran,
	//    long (*pthnod)[4],long *iqfo,long *itmp,long *ied,long *kd1,long *kd2,long *iflagd)

	iedge[ip[itmp]-1][0]=kd1;
	iedge[ip[itmp]-1][1]=kd2;
	/*     printf("itmp=== %ld %ld %ld\n",itmp,ip[itmp],i);*/
	if (iflagd==1)
	{ 
	  iedge[ip[itmp]-1][2]=ied+1;
	  iedge[ip[itmp]-1][3]=0;
	}
	else
	{
	  iedge[ip[itmp]-1][2]=0;
	  iedge[ip[itmp]-1][3]=ied+1;
	}
	if (i<=mtl-1)
	{
	  ke=ke+1;
	  ip[i]=ke;
	}
      }

    }
    else
    {
      unequaltmp=0;
      equaltmp = equaltmp +1;
      if(equaltmp>equalmax) 
      {
	equalmax =equaltmp ;
      }
    }
  }
  if (equaltmp>0)
  {
    i=mtl;
    equaledge(mxnodes, mxeles, *mxedges, mxtran,mxequal,
	equalflag,i,&ke,pthnod,iqfo,ip,iedge,
	&equaltmp,mtl,&numedgetri);
  }
  else{
    numedgetri= numedgetri+1;
    itmp=mtl-1;
    edgenode(mxnodes, mxeles, *mxedges, mxtran,
	pthnod,iqfo,&itmp,&ied,&kd1,&kd2,&iflagd);		

    iedge[ip[itmp]-1][0]=kd1;
    iedge[ip[itmp]-1][1]=kd2;
    if (iflagd==1){
      iedge[ip[itmp]-1][2]=ied+1;
      iedge[ip[itmp]-1][3]=0;}
    else{
      iedge[ip[itmp]-1][2]=0;
      iedge[ip[itmp]-1][3]=ied+1;
    }
  }



  edgestatus(mxnodes, mxeles, *mxedges, mxtran,
      nodcrd,iedge,ke,&edge_ave, &lenmax, &lenmin);

  if (3*kl==2*ke){
    printf(" It is a closed surface %ld\n",ke);}
  else { 
    if (((3*kl+numedgetri)/2)==ke){
      printf(" It is an unclosed surface, and the program\n");
      printf(" deals with geometry information correctly !\n");
    }
  }

  *nbrd = numedgetri;
  printf(" number of trianles on unclose edges is:%ld \n",numedgetri);

  *mxedges=ke;
  printf(" number of edges on unclose edges is:%ld\n",ke);


}

void edgestatus(long mxnodes, long mxeles, long mxedges, long mxtran,
    float nodcrd[][3],long iedge[][4],long ke,float *edge_ave, float *lenmax, float *lenmin)
{
  long n1,n2,i;
  float xx,yy,zz,total,edge;
  total=0;
  *lenmin = 1.0e5;
  *lenmax = -1.0e5;
  for (i=0;i<ke;i++)
  { 
    n1=iedge[i][0];
    n2=iedge[i][1];
    xx=nodcrd[n1-1][0]-nodcrd[n2-1][0];
    yy=nodcrd[n1-1][1]-nodcrd[n2-1][1];
    zz=nodcrd[n1-1][2]-nodcrd[n2-1][2];

    edge=sqrt(xx*xx+yy*yy+zz*zz);

    total=total+edge;
    if(*lenmin>edge) 
      *lenmin = edge;
    if(*lenmax<edge) 
      *lenmax = edge;

  }

  *edge_ave=total/ke;
}


void edgenod(long i,long *j,long *k)
{
  if (i == 0)
  {
    *j = 0;//1;
    *k = 1;//2;
  }
  if (i == 1)
  {
    *j = 1;//2;
    *k = 2;//3;i
  }
  if(i == 2)
  {
    *j = 2;//3;
    *k = 0;//1;
  }
}

void nodedge(long i,long j,long *k)
{
  if ((i==1)&&(j==0)) *k=0;

  if ((i==2)&&(j==1)) *k=1;

  if ((i==2)&&(j==0)) *k=2;

}

void com(long *i,long *j,long *iflag)
{ 
  long k;

  if (*i<*j) 
  {
    k = *i;
    *i = *j;
    *j = k;
    *iflag = -1;
  }
  else{
    *iflag=1;
  }
}

void hpsort(long n,float ra[],long iqof[],long iqfo[])
{
  long i,ir,j,l,it1,it2;
  float rra;
  for(i=0;i<n;i++)
  { iqof[i]=i+1;
    iqfo[i]=i+1;}

    if(n<2)
      return;
    l=(n>>1)+1;
    ir=n;
    for(;;){
      if(l>1){
	rra=ra[--l-1];
      }
      else{
	rra=ra[ir-1];
	ra[ir-1]=ra[0];
	it1=iqfo[0];
	it2=iqfo[ir-1];
	iqfo[0]=it2;
	iqfo[ir-1]=it1;
	iqof[it2-1]=1;
	iqof[it1-1]=ir; 
	/*            printf("1iqfo and iqof %ld %ld %ld %ld\n",iqfo[ir-1],iqof[it1-1],ir-1,it1-1);
		      getchar();*/
	if (--ir==1){
	  ra[0]=rra;
	  break;
	}
      }
      i=l;
      j=l+l;
      it1=iqfo[i-1];
      while (j<=ir){
	if(j<ir&&ra[j-1]<ra[j]) j++;
	if(rra<ra[j-1]){
	  ra[i-1]=ra[j-1];
	  it2=iqfo[j-1];
	  iqof[it2-1]=i;
	  iqfo[i-1]=it2;
	  /*            printf("2iqfo and iqof %ld %ld %ld %ld\n",iqfo[i-1],iqof[it2-1],i-1,it2-1);
			getchar();*/

	  i=j;
	  j<<=1;
	}
	else 
	  break;
      }
      ra[i-1]=rra;
      iqfo[i-1]=it1;
      iqof[it1-1]=i;
      /*            printf("3iqfo and iqof %ld %ld %ld %ld\n",iqfo[i-1],iqof[it1-1],i-1,it1-1);
		    getchar();*/


    }

}



void edgkey(float rt1,float rt2, float *rkey)
{
  float rts;
  if (rt1>rt2)
  {   
    rts=rt1;
    rt1=rt2;
    rt2=rts;
  }
  *rkey = rt2 + sqrt(rt1) * log(rt1+500);
}
