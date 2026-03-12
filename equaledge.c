/*cccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccc    subroutine to deal with 
cccc    
cccccccccccccccccccccccccccccccccccccccccccccccccccccccc*/
#include "convert.h"
#include "io.h"
#include "geominfo.h"
#include "timer.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

void equaledge(long mxnodes,long mxeles,long mxedges,long mxtran,
    long equalmax,long *equalflag,long begin,long *ke,long (*pthnod)[4],
    long iqfo[],long ip[],long (*iedge)[4],long *equaltmp,
    long mtl,long *numedgetri)	{

  long  kfir1,kfir2,iefir,iflagfir;
  long  ksec1,ksec2,iesec,iflagsec;
  long  itmp, iflag1,iflag2;	
  long  i,kk,j,m,n,pairflag,pairwrite,pairwritet;

  if (*equaltmp >= equalmax)
  {
    printf("the current number ofequal edge tabs is equaltmp %ld\n",*equaltmp);
    printf("equalmax is great than which can be dealed with ! %ld\n",equalmax);
    return;
  }
  else
  {
    for(i=0; i<(*equaltmp+1); i++) equalflag[i]=1;
  }


  pairwrite=0;
  pairwritet=0;
  j=begin-*equaltmp-1;
  kk=begin-1;	
  iflag1=0;	   
  itmp =j+1;		
  for(i=j;i<=kk-1;i++)
  {
    if (equalflag[iflag1]==0 ) 
      goto o1;

    edgenode(mxnodes, mxeles, mxedges, mxtran,
	pthnod,iqfo,&i,&iefir,&kfir1,&kfir2,&iflagfir);

    iedge[ip[itmp-1]-1][0]=kfir1;
    iedge[ip[itmp-1]-1][1]=kfir2;
    pairflag=0;   
    iflag2=iflag1+1;
    for(m=i+1;m<=kk;m++) 
    {	  
      if (equalflag[iflag2] == 0)
	goto o2;

      edgenode(mxnodes, mxeles, mxedges, mxtran,
	  pthnod,iqfo,&m,&iesec,&ksec1,&ksec2,&iflagsec);

      if ((kfir1 == ksec1) && (kfir2 == ksec2))
      {
	pairwrite= pairwrite+1;
	equalflag[iflag1]=0;
	equalflag[iflag2]=0;
	ip[itmp]=ip[itmp-1];
	itmp=itmp+1;
	if (iflagfir == 1) 
	{
	  iedge[ip[itmp-1]-1][2]=iefir+1;
	  iedge[ip[itmp-1]-1][3]=iesec+1;
	}
	else
	{
	  iedge[ip[itmp-1]-1][2]=iesec+1;
	  iedge[ip[itmp-1]-1][3]=iefir+1;
	}
	pairflag =1;	
	goto o0;
      }   	
o2:	      iflag2=iflag2+1;
    }
    if (pairflag == 0) 
    {
      pairwrite=pairwrite+1;
      equalflag[iflag1]=0;
      numedgetri=numedgetri+1;
      if (iflagfir == 1) 
      {
	iedge[ip[itmp-1]-1][2]=iefir+1;
	iedge[ip[itmp-1]-1][3]=0;
      }
      else
      {
	iedge[ip[itmp-1]-1][2]=0;
	iedge[ip[itmp-1]-1][3]=iefir+1;
      }
    }


o0:	   if ((pairwrite > pairwritet) && (itmp <= mtl-1))
	   {
	     *ke=*ke+1;
	     ip[itmp]=(*ke);
	     itmp=itmp+1;
	     pairwritet=pairwrite;
	   }
o1:	iflag1=iflag1+1;
  }


  if (equalflag[*equaltmp] == 1) 
  {

    edgenode(mxnodes, mxeles, mxedges, mxtran,
	pthnod,iqfo,&kk,&iesec,&ksec1,&ksec2,&iflagsec);

    iedge[ip[i]-1][0]=ksec1;
    iedge[ip[i]-1][1]=ksec2;
    *numedgetri=*numedgetri+1;
    if (iflagsec == 1) 
    {
      iedge[ip[i]-1][2]=iesec+1;
      iedge[ip[i]-1][3]=0;
    }
    else
    {
      iedge[ip[i]-1][2]=0;
      iedge[ip[i]-1][3]=iesec+1;
    }
    if( (kk+1) <= mtl) 
    {
      *ke=*ke+1;
      ip[kk+1]=*ke;
    }
  }
}
