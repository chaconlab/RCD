				/**********************************************************
				Copyright(c)2010, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME: 	cld.h
				ABSTRACT: 	OPTIMIZE CLASH IN THE STRUCTURE
				VERSION: 	1.42
				AUTHOR: 	Miao Zhichao
				DATE:		2010.09.06 Mon
				CONTACT: 	chichaumiau@hotmail.com	
				
				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
						** Absolutely no Warranty **				
				***********************************************************/
#ifndef CLDH
#define CLDH

#include "sch.h"

class CLD:public SCH
{
public:	
	
	int AlevClash();	//ALLEVIATE CLASH
	~CLD();			//DESTRUCTOR	
private:		
	int FindClash();	//JUSTIFY IF ANY CLASH EXIST
	void InitRot(int site,FV2 &dtmp,FV1 &etmp);
	IV1 CshPair;		//CLASH MAP
	void BuildStruc(int site);
	void Buildsd(int site,FV3 &rtmp,FV2 &dtmp,FV1 &etmp);
	void Eself(int site,FV3 &rtmp,FV1 &ens,FV1 &etmp);
	void Solu(int site,int k,FV3 &rtmp);
	void FindSolution(int &k,FV1 &ens);
	void Epair(int site1,int site2,FV3 &rtmp1,FV3 &rtmp2,FV2 &epair);
	void FindSolution(int &a,int &b,FV1 &ens1,FV1 &ens2,FV2 &epair);
	int circ;
};

void CLD::Eself(int site,FV3 &rtmp,FV1 &ens,FV1 &etmp)
{
	int i,ip,j,n,m=rtmp.size(),k,l;
	float eij,aij,dist;
	//ens.assign(m,0);
	ens=etmp;
	for(i=0;i<(int)ContPair[site].size();i++)
	{
		ip=ContPair[site][i];
		n=(ip==CshPair[site]&&CshPair[ip]!=-1)?5:Pdb[ip].An.size();
		for(j=0;j<n;j++)
		{
			for(k=5;k<(int)Pdb[site].An.size();k++)
			{
				aij=vtype(typ[site][k],typ[ip][j],rad[site][k]+rad[ip][j]);
				eij=sqrt(wdp[site][k]*wdp[ip][j]);
				for(l=0;l<m;l++)
				{
					dist=Distance(rtmp[l][k-5],Pdb[ip].xyz[j]);
					ens[l]+=VdWEnergy(dist/aij,eij);
				}				
			}
		}
	}
	float Emin=1000;
	for(i=0;i<m;i++)
	{
		if(ens[i]<Emin)
		Emin=ens[i];
	}
	Emin+=ECUT;
	for(i=0;i<m;i++)
	{
		if(ens[i]>Emin)
		{		
			ens.erase(ens.begin()+i);
			rtmp.erase(rtmp.begin()+i);
			m--;
			i--;
		}
	}
}
void CLD::Buildsd(int site,FV3 &rtmp,FV2 &dtmp,FV1 &etmp)
{
	rtmp.clear();
	int i,j;
	FV2 rxyz,ftmp,ftmp2;
	IV1 Inx;
	FV1 p,xyz,dihe;
	
	InitRot(site,dtmp,etmp);
	
	for(i=0;i<5;i++)
	ftmp.push_back(Pdb[site].xyz[i]);

	int chipos;
	
	for(i=0;i<(int)dtmp.size();i++)
	{
		dihe=dtmp[i];
		ftmp2=ftmp;
		chipos=0;
		for(j=1;j<(int)SCtop[seq[site]].An.size();j++)
		{
			Inx=SCtop[seq[site]].Inx[j];
			p=SCtop[seq[site]].Dat[j];
			if(p[2]>180.5)
			{
				p[2]=dihe[chipos];
				if(p[2]>180)p[2]-=360;
				if(p[2]<-180)p[2]+=360;
				chipos++;
			}
			Int2cart(ftmp2[Inx[0]],ftmp2[Inx[1]],ftmp2[Inx[2]],p,xyz);
			ftmp2.push_back(xyz);rxyz.push_back(xyz);xyz.clear();
		}
		rtmp.push_back(rxyz);rxyz.clear();
	}
}
void CLD::Solu(int site,int k,FV3 &rtmp)
{
	for(int i=5;i<(int)Pdb[site].An.size();i++)
	{
		Pdb[site].xyz[i]=rtmp[k][i-5];
	}
}
void CLD::FindSolution(int &k,FV1 &ens)
{
	float mx=10000;
	for(int i=0;i<(int)ens.size();i++)
	{
		if(ens[i]<mx)
		{
			mx=ens[i];
			k=i;
		}
	}
}
void CLD::Epair(int site1,int site2,FV3 &rtmp1,FV3 &rtmp2,FV2 &epair)
{
	int i,j,k,l;
	float dist,aij,eij;
	int rot1=rtmp1.size(),rot2=rtmp2.size();
	FV1 ftmp(rot2,0.0);
	epair.assign(rot1,ftmp);
	for(i=5;i<(int)Pdb[site1].An.size();i++)
	{
		for(j=5;j<(int)Pdb[site2].An.size();j++)
		{
			aij=vtype(typ[site1][i],typ[site2][j],rad[site1][i]+rad[site2][j]);
			eij=sqrt(wdp[site1][i]*wdp[site2][j]);
			for(k=0;k<rot1;k++)
			{
				for(l=0;l<rot2;l++)
				{
					dist=Distance(rtmp1[k][i-5],rtmp2[l][j-5]);
					epair[k][l]+=VdWEnergy(dist/aij,eij);
				}
			}
		}
	}	
}
void CLD::FindSolution(int &a,int &b,FV1 &ens1,FV1 &ens2,FV2 &epair)
{
	int i,j;
	int rot1=ens1.size(),rot2=ens2.size();
	float Emin=1000,etmp;
	for(i=0;i<rot1;i++)
	{
		for(j=0;j<rot2;j++)
		{
			etmp=ens1[i]+ens2[j]+epair[i][j];
			if(etmp<Emin)
			{
				Emin=etmp;
				a=i;b=j;
			}
		}
	}
}
void CLD::BuildStruc(int site)
{
	FV3 rtmp1;
	FV2 dtmp1;
	FV1 etmp1;
	FV1 ens1;
	int k=0,l=0;
	Buildsd(site,rtmp1,dtmp1,etmp1);Eself(site,rtmp1,ens1,etmp1);
	int j=CshPair[site];
	if(CshPair[j]==-1)
	{
		FindSolution(k,ens1);
		Solu(site,k,rtmp1);
		CshPair[site]=-1;
	}
	else
	{
		FV3 rtmp2;
		FV2 dtmp2;
		FV1 etmp2;
		FV1 ens2;
		Buildsd(j,rtmp2,dtmp2,etmp2);Eself(j,rtmp2,ens2,etmp2);
		FV2 epair;
		Epair(site,j,rtmp1,rtmp2,epair);
		FindSolution(k,l,ens1,ens2,epair);
		Solu(site,k,rtmp1);Solu(j,l,rtmp2);
		CshPair[site]=-1;CshPair[j]=-1;
	}
}
int CLD::AlevClash()
{
	int cc=FindClash();
	if(cc<1)return 0;	
	int i;
	if(cc<3)circ=0;
	else circ=1;	
	for(i=0;i<Nor;i++)
	{
		if(CshPair[i]<0)continue;
		BuildStruc(i);
	}
	return 1;
}
int CLD::FindClash()
{
	int clsh=0;
	IV1 itmp;
	CshPair.assign(Nor,-1);
	ContPair.assign(Nor,itmp);
	int i,j,k,l;
	int cb1,cb2;
	float dist,dtmp;
	float aij;
	bool flag1,flag2;
	for(i=0;i<Nor-1;i++)
	{
		cb1=seq[i]=='G'?1:4;
		dtmp=Cbds[seq[i]]+2.58;
		for(j=i+1;j<Nor;j++)
		{
			cb2=seq[j]=='G'?1:4;
			if(seq[j]=='P'&&j==i+1)continue;
			dist=Distance(Pdb[i].xyz[cb1],Pdb[j].xyz[cb2]);
			if(dist>Cbds[seq[j]]+dtmp)continue;
			ContPair[i].push_back(j);
			ContPair[j].push_back(i);
			flag1=false;flag2=false;
			for(k=0;k<(int)Pdb[i].An.size();k++)
			for(l=0;l<(int)Pdb[j].An.size();l++)
			{
				dist=Distance(Pdb[i].xyz[k],Pdb[j].xyz[l]);
				if(dist>2.58)continue;
				aij=0.6*vtype(typ[i][k],typ[j][l],rad[i][k]+rad[j][l]);
				if(dist<aij)
				{
					if(k>4)flag1=true;
					if(l>4)flag2=true;
					clsh++;
					goto CT;
				}
			}
CT:			if(flag1)CshPair[i]=j;
			if(flag2)CshPair[j]=i;
		}
	}
	for(i=0;i<Nor;i++)
	if(seq[i]=='G'||seq[i]=='A'||seq[i]=='P')
	CshPair[i]=-1;

	return clsh;
}
void CLD::InitRot(int site,FV2 &dtmp,FV1 &etmp)
{
	dtmp.assign(1,chi[site][id[site]]);
	etmp.assign(1,0);
	int i,j,n=dtmp[0].size();
	float a1=0.5,a2=0.4;
	FV1 tmp;
		if(n==1)
		{
			for(i=-2;i<3;i++)
			{
				if(i==0)continue;
				tmp=dtmp[0];
				tmp[0]+=10.0*i;
				dtmp.push_back(tmp);
				etmp.push_back(abs(i)*a1);
			}
		}
		else if(n==2)
		{
			for(i=-12;i<12;i++)
			for(j=-12;j<12;j++)
			{
				if(i==0&&j==0)continue;
				tmp=dtmp[0];
				tmp[0]+=15.0*i;
				tmp[1]+=15.0*j;
				dtmp.push_back(tmp);
				etmp.push_back(abs(i)*a1+abs(j)*a2);
			}
		}
		else if(n==3)
		{
			for(i=-12;i<12;i++)
			for(j=-12;j<12;j++)
			{
				tmp=dtmp[0];
				tmp[1]+=15.0*i;
				tmp[2]+=15.0*j;
				dtmp.push_back(tmp);
				etmp.push_back(abs(j)*a2);
			}
		}
		else if(n==4)
		{
			for(i=-6;i<6;i++)
			for(j=-6;j<6;j++)
			{
				tmp=dtmp[0];
				tmp[2]+=30.0*i;
				tmp[3]+=30.0*j;
				dtmp.push_back(tmp);
				etmp.push_back(0);
			}
		}
}
CLD::~CLD()
{
	CshPair.clear();
}
#endif
