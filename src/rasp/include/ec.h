				/**********************************************************
				Copyright(c)2010, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME: 	pec.h
				ABSTRACT: 	PAIR-WISE ENERGY CALCUATION
				VERSION: 	1.25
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
#ifndef PECH
#define PECH

#include "bsc.h"

#define HBOND

struct FRMresidue
{
	char At;
	FV1 xyz;
	FV1 vdw;
};

class SEC:public BSC
{
public:	
	void SelfEnergy();	//SELF ENERGY CALCUATE
	void FRMin(char* FRMfile);//READ IN FRAME FILE
	~SEC();			//DESTRUCTOR	
protected:		
	IV1 id;			//THE PICKED ROTAMERS
	FV2 EnS;			//SELF ENERGY TABLE
	IV2 ContPair;		//CONTACT MAP
	FV2 rad,wdp;		//vdW PARAMETER
	IV2 typ;			//vdW TYPE
	float vtype(int a,int b,float aij);	//TYPE OF vdW INTERACTION
	float VdWEnergy(float ddash,float eij);//vdW ENERGY CALCUATE
	
	int ptype(char a,char b);	//POLAR TYPE
	float Epolar(int site1,int site2,int rot1,int rot2,int tp,float dist);//POLAR ENERGY
	float Ehb(FV1 &bxyz,FV1 &dxyz,FV1 &oxyz,FV1 &cxyz,FV1& tt);//HYDROGEN BONDING ENERGY
	map<char,float> Cbds;
private:	
	void GetVdw();			//INITIALIZE vdW PARAMETERS
	void CntMapRes();			//CONTACT MAP OF ALL RESIDUES
	void EnergySB(int site,FV1 &ener);	//CALCULATE Esb, SIDE-CHAIN WITH BACKBONE
	void EnergyFX(int site,FV1 &ener);	//CALCULATE Efixed, SIDE-CHAIN WITH FIXED SIDE-CHAIN
	float LibEnergy(int site,int rot);	//PROBABILITY TERM
	vector<FRMresidue> Frm;	//Frame for ligand
	int EnergyFR();
};

int SEC::EnergyFR()
{
	if(Frm.size()<1)return 0;
	int i,j,k,l;
	for(i=0;i<Nor;i++)
	{
		if(Rot[i]<2)continue;
		for(j=0;j<Rot[i];j++)
		for(k=5;k<(int)bcbn[i].At.size();k++)
		for(l=0;l<(int)Frm.size();l++)
		{
			// BUG kept: this was "(rad[i][k],Frm[i].vdw[0])", a comma expression that drops rad[i][k]
			// (the same as chaconlib src/librasp2/ec.cpp, docs/REFACTOR.md there)
			EnS[i][j]+=VdWEnergy(Distance(Frm[l].xyz,sdcn[i][j][k-5])
			/Frm[i].vdw[0],sqrt(wdp[i][k]*Frm[i].vdw[1]));
		}
	}
	Frm.clear();
	return 1;
}
void SEC::FRMin(char* FRMfile)
{
	map<char,FV1> Vmap;
	FV1 tmp(2,2.00);tmp[1]=0.1811;Vmap['C']=tmp;
	tmp[0]=1.75;tmp[1]=0.2384;Vmap['N']=tmp;
	tmp[0]=1.55;tmp[1]=0.1591;Vmap['O']=tmp;
	tmp[0]=1.90;tmp[1]=0.16;Vmap['S']=tmp;	
	tmp[0]=1.80;tmp[1]=0.16;Vmap['P']=tmp;
	tmp[0]=0.60;tmp[1]=0.05;Vmap['H']=tmp;
	
	int i;
	FRMresidue rtmp;
	string buf;
	ifstream infile;
	infile.open(FRMfile);
	if(!infile){cerr<<"\nCan not open: "<<FRMfile<<endl;exit(0);}
	while(!infile.eof())
	{
		buf.clear();//
		getline(infile,buf);
		if(buf.empty())break;//
		if(buf.substr(0,4)=="END ")break;
		if(buf.substr(0,4)=="ATOM"||buf.substr(0,4)=="HETA")
		{
			rtmp.At=buf[13];
			rtmp.vdw=Vmap[rtmp.At];
			for(i=30;i<47;i+=8)
			rtmp.xyz.push_back(atof(buf.substr(i,8).c_str()));
			Frm.push_back(rtmp);rtmp.xyz.clear();			
		}
	};
	infile.close();
	Vmap.clear();
}

void SEC::GetVdw()
{
	FV1 ftmp(2,2.00);
	FV2 vdwdat(18,ftmp);
	vdwdat[0][1]=0.0486;vdwdat[1][1]=0.1400;vdwdat[2][1]=0.0486;vdwdat[3][1]=0.1142;vdwdat[4][1]=0.1811;
	vdwdat[5][1]=0.0800;vdwdat[6][1]=0.1200;vdwdat[7][1]=0.1142;
	vdwdat[2][0]=2.15;
	vdwdat[3][0]=2.10;
	vdwdat[4][0]=1.95;
	vdwdat[5][0]=1.80;
	vdwdat[6][0]=1.90;
	vdwdat[7][0]=1.90;	
	vdwdat[8][0]=1.70;
	vdwdat[8][1]=0.2384;
	vdwdat[9]=vdwdat[10]=vdwdat[11]=vdwdat[8];
	vdwdat[8][0]=1.75;vdwdat[11][0]=1.60;	
	vdwdat[12][0]=1.65;vdwdat[12][1]=0.1591;vdwdat[13]=vdwdat[14]=vdwdat[15]=vdwdat[12];
	vdwdat[14][1]=0.2100;vdwdat[13][0]=1.60;vdwdat[14][0]=1.55;
	vdwdat[16][0]=1.90;vdwdat[16][1]=0.1600;vdwdat[17]=vdwdat[16];
	vdwdat[16][0]=1.85;vdwdat[17][0]=1.80;
	map<char,IV1> Vtop;
	IV1 inx(4,9);
	inx[1]=1;
	inx[2]=2;
	inx[3]=13;
	Vtop['G']=inx;inx.push_back(5);
	Vtop['A']=inx;inx[4]=8;inx.push_back(17);
	Vtop['C']=inx;inx[4]=4;inx[5]=16;
	Vtop['S']=inx;inx[5]=4;inx.push_back(4);inx[0]=12;
	Vtop['P']=inx;inx[0]=9;inx[4]=3;inx[5]=16;inx[6]=5;
	Vtop['T']=inx;inx[5]=5;
	Vtop['V']=inx;inx[4]=4;inx[5]=4;inx[6]=18;inx.push_back(5);
	Vtop['M']=inx;inx[5]=7;inx[6]=14;inx[7]=10;
	Vtop['N']=inx;inx[6]=15;inx[7]=15;
	Vtop['D']=inx;inx[5]=3;inx[6]=5;inx[7]=5;
	Vtop['L']=inx;inx[4]=3;inx[5]=4;
	Vtop['I']=inx;inx[4]=4;inx[6]=7;inx[7]=14;inx.push_back(10);
	Vtop['Q']=inx;inx[7]=15;inx[8]=15;
	Vtop['E']=inx;inx[6]=4;inx[7]=4;inx[8]=10;
	Vtop['K']=inx;inx[5]=6;inx[6]=10;inx[7]=6;inx[8]=6;inx.push_back(10);
	Vtop['H']=inx;inx[5]=4;inx[6]=4;inx[7]=10;inx[8]=7;inx[9]=10;inx.push_back(10);
	Vtop['R']=inx;inx[5]=6;inx[6]=6;inx[7]=6;inx[8]=6;inx[9]=6;inx[10]=6;
	Vtop['F']=inx;inx.push_back(16);
	Vtop['Y']=inx;inx[8]=10;inx[11]=6;inx.push_back(6);inx.push_back(6);
	Vtop['W']=inx;
	FV1 rtmp,wtmp;	
	IV1 itmp;
	int i,j;
	for(i=0;i<Nor;i++)
	{
		itmp=Vtop[seq[i]];
		for(j=0;j<(int)itmp.size();j++)
		{
			rtmp.push_back(vdwdat[itmp[j]-1][0]);
			wtmp.push_back(vdwdat[itmp[j]-1][1]);
		}
		rad.push_back(rtmp);
		wdp.push_back(wtmp);
		typ.push_back(itmp);
		rtmp.clear();
		wtmp.clear();
	}
}

void SEC::CntMapRes()
{
	id.assign(Nor,-1);

	Cbds['A']=Cbds['G']=Cbds['N']=Cbds['D']=Cbds['C']=Cbds['H']=Cbds['I']=Cbds['L']=Cbds['P']=3.8;
	Cbds['S']=Cbds['T']=Cbds['V']=3.8;Cbds['Q']=Cbds['E']=4.1;Cbds['M']=Cbds['F']=4.5;
	Cbds['R']=6.3;Cbds['K']=5.4;Cbds['W']=5.6;Cbds['Y']=5.9;
	int i,j;	
	IV1 itmp;
	ContPair.assign(Nor,itmp);
	int cb;
	float tmp;
	for(i=0;i<Nor;i++)
	{
		if(Rot[i]<2)
		{
			if(Rot[i]==1)
				id[i]=0;
			continue;
		}
		tmp=Cbds[seq[i]]+DCUT; // Mon: this is some kind of C++'s hash-table...
		for(j=0;j<Nor;j++)
		{
			if(j==i)
				continue;
			cb=(seq[j]=='G'||seq[j]=='A')?1:4;
			if(Distance(bcbn[i].xyz[4],bcbn[j].xyz[cb])<tmp+Cbds[seq[j]])
				itmp.push_back(j);
		}
		ContPair[i]=itmp; // Mon: Store the list of contacts for each residue
		itmp.clear();
	}
	//Cbds.clear();
}

float SEC::VdWEnergy(float ddash,float eij)
{
	if(ddash>2.5)
		return 0.;
	else if(ddash>(1.0/1.12))
	{
		ddash*=ddash*ddash*ddash*ddash*ddash;
		ddash=1.0/ddash;				
		return 0.99*eij*(ddash-2.0)*ddash;
	}
	else if(ddash>(1.0/1.33))
	{
		ddash*=ddash*ddash*ddash*ddash*ddash;
		ddash=1.0/ddash;
		return 1.63*eij*(ddash-2.0)*ddash;
	}
	else
		return 1.61*eij*(49.69-(40.06*ddash));
}

void SEC::EnergySB(int site,FV1 &ener)
{
	int i,ip,j,k,l,n;
	float aij,eij,dist;
	ener.assign(Rot[site],0.);
	for(i=0;i<(int)ContPair[site].size();i++)
	{
		ip=ContPair[site][i];
		n=seq[ip]=='G'?4:5;
		for(j=0;j<n;j++)
		for(k=5;k<(int)bcbn[site].At.size();k++)
		{
			aij=vtype(typ[site][k],typ[ip][j],rad[site][k]+rad[ip][j]);
			eij=sqrt(wdp[site][k]*wdp[ip][j]);
			for(l=0;l<Rot[site];l++)
			{
				dist = Distance(bcbn[ip].xyz[j],sdcn[site][l][k-5]);
#ifdef DISTCUT
				if(dist>DCUT)
					continue;
#endif
				ener[l] += VdWEnergy(dist/aij,eij);
			}
		}
	}
}

void SEC::EnergyFX(int site,FV1 &ener)
{
	int i,ip,j,k,l;
	float aij,eij,dist;
	FV1 nearest;
#ifdef HBOND
	int tp=0;
	bool flag;
#endif
	for(i=0;i<(int)ContPair[site].size();i++)
	{
		ip=ContPair[site][i];
		if(id[ip]==-1)continue;
#ifdef HBOND		
		tp=ptype(seq[site],seq[ip]);
		if(tp>0)nearest.assign(Rot[site],100);
#endif
		for(j=5;j<(int)bcbn[ip].At.size();j++)
		for(k=5;k<(int)bcbn[site].At.size();k++)
		{
			aij=vtype(typ[site][k],typ[ip][j],rad[site][k]+rad[ip][j]);
			eij=sqrt(wdp[site][k]*wdp[ip][j]);
			for(l=0;l<Rot[site];l++)
			{
				dist=Distance(sdcn[ip][0][j-5],sdcn[site][l][k-5]);
#ifdef HBOND
				if(tp>0)
				{
					if(dist<nearest[l])nearest[l]=dist;
				}
#endif
#ifdef DISTCUT
				if(dist>DCUT)continue;
#endif
				ener[l]+=VdWEnergy(dist/aij,eij);
			}
		}
#ifdef HBOND
		if(tp>0)
		{
			if(seq[ip]=='D'||seq[ip]=='E'||seq[ip]=='N'||seq[ip]=='Q')
			{
				if(seq[site]=='D'||seq[site]=='E')flag=false;
				else flag=true;
			}
			else flag=false;
			for(j=0;j<Rot[site];j++)
			{
				if(nearest[j]>DHBCUT)continue;
				if(flag)ener[j]+=Epolar(site,ip,j,0,tp,nearest[j]);
				else ener[j]+=Epolar(ip,site,0,j,tp,nearest[j]);
			}
		}
#endif
	}
}
float SEC::Epolar(int site1,int site2,int rot1,int rot2,int tp,float dist)
{
	if(tp==1)
	{
		if(dist>2.7)return 0;
		float a1,a2,a3,a4;
		a1=Distance(sdcn[site1][rot1][0],sdcn[site2][rot2][0]);
		a2=Angle(bcbn[site1].xyz[4],sdcn[site1][rot1][0],sdcn[site2][rot2][0]);
		a3=Angle(sdcn[site1][rot1][0],sdcn[site2][rot2][0],bcbn[site2].xyz[4]);
		a4=abs(Dihedral(bcbn[site1].xyz[4],sdcn[site1][rot1][0],sdcn[site2][rot2][0],bcbn[site2].xyz[4]));
		return (abs(a1-2.06)/0.1+(abs(a2-105.)+abs(a3-105.))/10.+abs(a4-90.)/14.-19.)*0.6;
	}
	else if(tp==2)
	{
		return Ehb(bcbn[site1].xyz[4],sdcn[site1][rot1][0],sdcn[site2][rot2][1],sdcn[site2][rot2][0],tt1)+
		Ehb(bcbn[site1].xyz[4],sdcn[site1][rot1][0],sdcn[site2][rot2][2],sdcn[site2][rot2][0],tt1);
	}
	else if(tp==3)
	{
		return Ehb(bcbn[site1].xyz[4],sdcn[site1][rot1][0],sdcn[site2][rot2][2],sdcn[site2][rot2][1],tt1)+
		Ehb(bcbn[site1].xyz[4],sdcn[site1][rot1][0],sdcn[site2][rot2][3],sdcn[site2][rot2][1],tt1);
	}
	else if(tp==4)
	{
		return Ehb(sdcn[site1][rot1][5],sdcn[site1][rot1][6],sdcn[site2][rot2][1],sdcn[site2][rot2][0],tt1)+
		Ehb(sdcn[site1][rot1][5],sdcn[site1][rot1][6],sdcn[site2][rot2][2],sdcn[site2][rot2][0],tt1);
	}
	else if(tp==5)
	{
		return Ehb(sdcn[site1][rot1][5],sdcn[site1][rot1][6],sdcn[site2][rot2][2],sdcn[site2][rot2][1],tt1)+
		Ehb(sdcn[site1][rot1][5],sdcn[site1][rot1][6],sdcn[site2][rot2][3],sdcn[site2][rot2][1],tt1);
	}
	else if(tp==6)
	{
		return Ehb(bcbn[site1].xyz[4],sdcn[site1][rot1][0],sdcn[site2][rot2][1],sdcn[site2][rot2][0],tt1);
	}
	else if(tp==7)
	{
		return Ehb(bcbn[site1].xyz[4],sdcn[site1][rot1][0],sdcn[site2][rot2][2],sdcn[site2][rot2][1],tt1);
	}
	else if(tp==8)
	{
		return Ehb(sdcn[site1][rot1][5],sdcn[site1][rot1][6],sdcn[site2][rot2][1],sdcn[site2][rot2][0],tt1);
	}
	else if(tp==9)
	{
		return Ehb(sdcn[site1][rot1][5],sdcn[site1][rot1][6],sdcn[site2][rot2][2],sdcn[site2][rot2][1],tt1);
	}
	else if(tp==10)
	{
		return Ehb(sdcn[site1][rot1][0],sdcn[site1][rot1][2],sdcn[site2][rot2][1],sdcn[site2][rot2][0],tt2)+
		Ehb(sdcn[site1][rot1][0],sdcn[site1][rot1][2],sdcn[site2][rot2][2],sdcn[site2][rot2][0],tt2);
	}
	else if(tp==11)
	{
		return Ehb(sdcn[site1][rot1][0],sdcn[site1][rot1][2],sdcn[site2][rot2][2],sdcn[site2][rot2][1],tt2)+
		Ehb(sdcn[site1][rot1][0],sdcn[site1][rot1][2],sdcn[site2][rot2][3],sdcn[site2][rot2][1],tt2);
	}
	else if(tp==12)
	{
		return Ehb(sdcn[site1][rot1][1],sdcn[site1][rot1][3],sdcn[site2][rot2][1],sdcn[site2][rot2][0],tt2)+
		Ehb(sdcn[site1][rot1][1],sdcn[site1][rot1][3],sdcn[site2][rot2][2],sdcn[site2][rot2][0],tt2);
	}
	else if(tp==13)
	{
		return Ehb(sdcn[site1][rot1][1],sdcn[site1][rot1][3],sdcn[site2][rot2][2],sdcn[site2][rot2][1],tt2)+
		Ehb(sdcn[site1][rot1][1],sdcn[site1][rot1][3],sdcn[site2][rot2][3],sdcn[site2][rot2][1],tt2);
	}
	return 0;
}
float SEC::Ehb(FV1 &bxyz,FV1 &dxyz,FV1 &oxyz,FV1 &cxyz,FV1& tt)
{
	if(Distance(dxyz,oxyz)>DHBCUT)return 0.0;
	float a1,a2;
	a1=cos((Angle(bxyz,dxyz,oxyz)-tt[0])*deg2rad);
	a2=cos((Angle(cxyz,oxyz,dxyz)-tt[1])*deg2rad);
	float a,b;
	a=cos(deg2rad*tt[2]);
	b=cos(deg2rad*tt[3]);
	if(a1<a||a2<b)return 0;
	return -sqrt((a1-a)*(a2-b)/((1-a)*(1-b)))*tt[4];
}
int SEC::ptype(char a,char b)
{
	if(a=='C'&&b=='C')return 1;
	else if(a=='S'||a=='T')
	{
		if(b=='D')return 2;
		else if(b=='E')return 3;
		else if(b=='N')return 6;
		else if(b=='Q')return 7;
	}
	else if(a=='Y')
	{
		if(b=='D')return 4;
		else if(b=='E')return 5;
		else if(b=='N')return 8;
		else if(b=='Q')return 9;
	}
	else if(a=='D')
	{
		if(b=='S'||b=='T')return 2;
		else if(b=='Y')return 4;
		else if(b=='N')return 10;
		else if(b=='Q')return 12;
	}
	else if(a=='E')
	{
		if(b=='S'||b=='T')return 3;
		else if(b=='Y')return 5;
		else if(b=='N')return 11;
		else if(b=='Q')return 13;
	}
	else if(a=='N')
	{
		if(b=='S'||b=='T')return 6;
		else if(b=='Y')return 8;
		else if(b=='D')return 10;
		else if(b=='E')return 11;
	}
	else if(a=='Q')
	{
		if(b=='S'||b=='T')return 7;
		else if(b=='Y')return 9;
		else if(b=='D')return 12;
		else if(b=='E')return 13;
	}
	return 0;
}
float SEC::vtype(int a,int b,float aij)
{
	int i1=a,i2=b;
	if(i1>i2)swap(i1,i2);
	if(i1>8&&i1<13)
	{
		if(i2==15||i2==16)return 2.9;
		else if(i1<12)
		{
			if(i2==11||i2==12)return 3.1;
			else if(i2==13||i2==14)return 2.9;
		}
	}
	else if(i1==13)
	{
		if(i2==15||i2==16)return 2.8;
	}
	else if(i1==15||i1==16)
	{
		if(i2==16)return 2.8;
	}
	else if(i1==17)
	{
		if(i2==17)return 2.0;
	}
	else if(i1==8)
	{
		if(i2==17)return 3.0;
	}
	return aij;
}

float SEC::LibEnergy(int site,int rot)
{
	return -Klib[seq[site]]*log(sp[site][rot]/mxp[site]);
}

void SEC::SelfEnergy()
{
	GetVdw();
	CntMapRes(); // Mon: Initialize all contacts between residues... WARNING: This must be refreshed upon loop coordinates update!

	int i,j;
	FV1 ftmp;
	EnS.assign(Nor,ftmp);
	for(i=0;i<Nor;i++)
	{
		if(Rot[i]<2) // Mon: skip if only one rotamer...
			continue;
		EnergySB(i,EnS[i]);
	}

	EnergyFR();

	int fix=0;
	float Emin=MAXR;
	for(i=0;i<Nor;i++)
	{
		if(Rot[i]<2)
			continue;
		Emin=1000.;
		for(j=0;j<Rot[i];j++)
			if(EnS[i][j]<Emin)
				Emin=EnS[i][j];
		Emin+=ECUT;
		for(j=0;j<Rot[i];j++)
			if(EnS[i][j]>Emin)
			{
				Rot[i]--;
				EnS[i].erase(EnS[i].begin()+j);
				sp[i].erase(sp[i].begin()+j);
				chi[i].erase(chi[i].begin()+j);
				sdcn[i].erase(sdcn[i].begin()+j);
				j--;
			}
		if(Rot[i]==1)
		{
			id[i]=0;
			fix++;
		}		
	}
	//cout<<"REMARK NoOfFixedResidues "<<fix<<endl;

	for(i=0;i<Nor;i++)
	{
		if(Rot[i]<2)
			continue;
		for(j=0;j<Rot[i];j++)
			EnS[i][j]+=LibEnergy(i,j);
		EnergyFX(i,EnS[i]);
	}
}

SEC::~SEC()
{
	id.clear();
	EnS.clear();
	ContPair.clear();
	rad.clear();wdp.clear();typ.clear();
	Frm.clear();
}

class PEC:public SEC
{
public:
	void PairEnergy();	//ALL PAIR-WISE ENERGY CALCUATE
	~PEC();			//DESTRUCTOR
protected:		
	float** **EnP;		//PAIR-WISE ENERGY TABLE
private:
	bool EnergyPR(int site1,int site2,float **&tab);//PAIR-WISE ENERGY
};

void Transpose(float **&tab,int i,int j);//TRANSPOSE A MATRIX

bool PEC::EnergyPR(int site1,int site2,float **&tab)
{
	int i,j,k,l;
	tab= new float* [Rot[site1]];
	for(i=0;i<Rot[site1];i++)
	{
		tab[i]=new float [Rot[site2]];
		for(j=0;j<Rot[site2];j++)
		tab[i][j]=0;
	}
#ifdef HBOND
	int tp;
	tp=ptype(seq[site1],seq[site2]);
	FV2 nearest;
	if(tp>0)
	{
		FV1 tmp(Rot[site2],10000.);
		nearest.assign(Rot[site1],tmp);
	}
#endif	
	float aij,eij,dist;
	for(i=5;i<(int)bcbn[site1].At.size();i++)
	for(j=5;j<(int)bcbn[site2].At.size();j++)
	{
		aij=vtype(typ[site1][i],typ[site2][j],rad[site1][i]+rad[site2][j]);
		eij=sqrt(wdp[site1][i]*wdp[site2][j]);
		for(k=0;k<Rot[site1];k++)
		for(l=0;l<Rot[site2];l++)
		{
			dist=Distance(sdcn[site1][k][i-5],sdcn[site2][l][j-5]);
#ifdef HBOND
			if(tp>0)
			{
				if(dist<nearest[k][l])nearest[k][l]=dist;
			}
#endif
#ifdef DISTCUT
			if(dist>DCUT)continue;
#endif
			tab[k][l]+=VdWEnergy(dist/aij,eij);
		}
	}
#ifdef HBOND
	bool flag;
	if(tp>0)
	{
		if(seq[site2]=='D'||seq[site2]=='E'||seq[site2]=='N'||seq[site2]=='Q')
		{
				if(seq[site1]=='D'||seq[site1]=='E')flag=false;
				else flag=true;
		}
		else flag=false;
		for(i=0;i<Rot[site1];i++)
		{
			for(j=0;j<Rot[site2];j++)
			{
				if(nearest[i][j]>DHBCUT)continue;
				if(flag)tab[i][j]+=Epolar(site1,site2,i,j,tp,nearest[i][j]);
				else tab[i][j]+=Epolar(site2,site1,j,i,tp,nearest[i][j]);
			}
		}
	}
#endif	
	for(i=0;i<Rot[site1];i++)
	for(j=0;j<Rot[site2];j++)
	if(tab[i][j]!=0)
	return false;
	
	return true;
}

void PEC::PairEnergy()
{
	int i,j;
	EnP= new float***[Nor];
	for(i=0;i<Nor;i++)
	{
		EnP[i]= new float** [Nor];
		for(j=0;j<Nor;j++)
			EnP[i][j]=NULL;
	}
	float **tab;
	int ip;
	for(i=0;i<Nor-1;i++)
	{
		if(Rot[i]<2)
			continue;
		for(j=0;j<(int)ContPair[i].size();j++)
		{
			ip=ContPair[i][j];
			if(Rot[ip]<2)
				continue;
			if(ip<i)
				continue;
			if(EnergyPR(i,ip,tab))
			{
				ContPair[i].erase(ContPair[i].begin()+j);
				continue;
			}
			EnP[i][ip]=tab;
			Transpose(tab,Rot[i],Rot[ip]);
			EnP[ip][i]=tab;
		}
	}
}

void Transpose(float **&tab,int i,int j)
{
	int k,l;
	float** tmp;
	tmp=new float* [j];
	for(k=0;k<j;k++)
	{
		tmp[k]=new float [i];
		for(l=0;l<i;l++)
		tmp[k][l]=tab[l][k];
	}
	tab=tmp;
}
PEC::~PEC()
{
	
}
#endif
