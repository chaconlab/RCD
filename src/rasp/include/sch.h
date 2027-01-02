				/**********************************************************
				Copyright(c)2009, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME: 	sch.h
				ABSTRACT: 	SEARCH ALGORITHM
				VERSION: 	1.30
				AUTHOR: 	Miao Zhichao
				DATE:		2010.07.29 Thr
				CONTACT: 	chichaumiau@hotmail.com
				
				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
						** Absolutely no Warranty **
				***********************************************************/
#ifndef SCHH
#define SCHH

#include <set>
#include <stack>
#include <cstring>
#include <ctime>
#include <algorithm>
#include "ec.h"

#define HEATBATH

const float EDEEMIN=0.;	//MINIMUM ENERGY DIFFERENCE IN DEE

struct Bcon
{	
	IV1 Rsnv;		//RESIDUE SEQ NUMBERS OF A BICONN
	map<int,IV1> path;//THE SOLVATIONS OF THE BICONN
};
template <class Elem>		//INCREASE ORDER
class RankInc{
	public:
	RankInc(int &a,Elem b):Int(a),Ele(b){}
	int Int;
	Elem Ele;
	bool operator < (const RankInc &m)const {
		return Ele<m.Ele;
	}
};
template <class Elem>		//INCREASE ORDER ACCORDING TO THE SIZE
class RankSizeInc{
	public:
	RankSizeInc(int &a,Elem b):Int(a),Ele(b){}
	int Int;
	Elem Ele;
	bool operator < (const RankSizeInc &m)const {
		return Ele.size()<m.Ele.size();
	}
};
class SCH:public PEC
{
public:

	void Search();				//USE DEE TO  ELIMINATE FALSE ROTAMERS
	void ChiOut(char* Chifile);		//OUTPUT THE FINAL SELECTED CHI ANGLES
	bool DEEsearch(IV1& pos);		//GET THE RESULT AFTER DEE
	void Forest();				//DIVIDE FOREST INTO TREES
	~SCH();					//DESTRUCTOR
	
private:
	
	int SimpleGoldstein(IV1& pos);	//SIMPLE GOLDSTEIN DEE
	
	void TreeSearch();				//SEARCH A TREE
	void SortBiconn(IV1& Site,IV2& Rotamer);	//SORT A BI-CONNECTED COMPONENT
	void LeafSearch(IV1& Site,map<int,IV1>& pathtmp);//SEARCH A LEAF
	void RootSearch(IV1& Site);			//SEARCH THE ROOT
	float Bound(int depth,IV1& Site,IV2& Rotamer);//CALCULATE BOUNDING ENERGY
	int BnB(int depth,float& Emin,float& Eref,IV1& path,IV1& ptmp,IV1& Site,IV2& Rotamer,FV1& Ebd);
	//BRANCH-BOUND ALGORITHM TO FIND THE GMEC
	void ART(int u,int v,IV1& gp,IV2& Ctab);	//DFS TO FIND BI-CONNECTED COMPONENT
	void Backtrack(int site,int rot);		//ITERATE TO GET THE GMEC
	void Pick(int site,int rot);			//PICK ROTAMERS ACCORDING TO "id"	
	void MCpath(int depth,float& Emin,IV1& path,IV1& Site,IV2& Rotamer);//HEAT-BATH SEARCH
	IV1 rest;			//UNFIXED RESIDUES
	IV1 DFN;			//DFN
	IV1 Ell;			//L
	IV1 Occ;			//Occourence
	int Num;			//Num
	stack<int> Edg;		//EdgeStack
	set<int> Node;		//NodeSet
	vector<set<int> > Bicon;	//ALL THE BICONN
	vector<Bcon> Bcnr;		//ALL THE BICONN RESULTS
};
bool MC(float &bfac);
bool HeatBath(float &bfac);
bool HeatBathMC(float &bfac);

bool MC(float &bfac)//bfac=(Enew-Eold)/KT
{
	if(bfac>0)
	{
		if(exp(-bfac)<(float)rand()/100000001)
		return false;
	}	
	return true;
}
bool HeatBath(float &bfac)//bfac=(Enew-Eold)/KT :IF bfac>7 DELETE Enew
{
	bfac=exp(-bfac);	
	if(1.0/(1.0+1.0/bfac/bfac)<(float)rand()/100000001) return false;
	else return true;
}
bool HeatBathMC(float &bfac)
{
	if(bfac<0)return true;
	bfac=exp(-bfac);	
	if(1.0/(1.0+1.0/bfac/bfac)<(float)rand()/100000001) return false;
	else return true;
}
void SCH::Search()
{
	IV1 pos;
	int i;
	for(i=0;i<Nor;i++)if(Rot[i]>1)pos.push_back(i);
   	
   	if(DEEsearch(pos)) Forest();
   	
   	for(i=0;i<Nor;i++)
   	if(Rot[i]==1)
   	Pick(i,id[i]);
   	
   	Pdb=bcbn;bcbn.clear();//sdcn.clear();
}
void SCH::ChiOut(char *Chifile)
{
	char *suffix=(char*)".dihed";
	int i,j,rot;
	strcat(Chifile,suffix);
	ofstream ofile;
	ofile.open(Chifile);
	if(!ofile){cerr<<"\nCan not open: "<<Chifile<<endl;exit(0);}
	ofile<<"DIHEDRAL ANGLES\n";
	ofile<<"--------------------------------------------------------------------\n";
	ofile<<"Res|C|   No|        Phi|     Psi|    Chi1|    Chi2|    Chi3|    Chi4|\n";
	ofile<<"--------------------------------------------------------------------\n";
	for(i=0;i<Nor;i++)
	{
		ofile<<Pdb[i].Rn<<' '<<Pdb[i].Ci<<setw(6)<<Pdb[i].Rsn<<"     ";
		ofile<<setiosflags(ios::fixed)<<setprecision(2);
		ofile<<setw(7)<<phi[i]<<"  "<<setw(7)<<psi[i];
		if(Rot[i]==0) ofile<<"        -        -        -        -\n";
		else
		{
			rot=id[i];
			ofile<<setiosflags(ios::fixed)<<setprecision(2);
			for(j=0;j<(int)chi[i][rot].size();j++)
			ofile<<"  "<<setw(7)<<chi[i][rot][j];
			for(j=4;j>(int)chi[i][rot].size();j--)
			ofile<<"     0.00";
			ofile<<endl;
		}
	}
	ofile.close();
}
//////PRIVATE//////
bool SCH::DEEsearch(IV1& pos)
{
	int i=1,j=1;
	while(i!=0)
      	{
         	i=SimpleGoldstein(pos);
         	//cout<<"REMARK Elimi [ "<<j<<" ] EliminateRotamorNo.: "<<i<<endl;
         	j++;
      	};
	int ip,jp;
	int n,rot=0;
	IV1 fx;
	for(i=0;i<(int)pos.size();i++)
	{
		ip=pos[i];n=0;
		for(j=0;j<Rot[ip];j++)
		if(EnS[ip][j]<999.)
		{rot=j;n++;}
		if(n==1)
		{
			Rot[ip]=1;
			id[ip]=rot;
			fx.push_back(ip);
		}
		else if(n>1) rest.push_back(ip);
	}
	int nr=rest.size();//cout<<"REMARK RemainUnfixedResidue: "<<nr<<endl;
	if(nr==0)return false;
	int k;
	for(i=0;i<nr;i++)
	for(j=0;j<(int)fx.size();j++)
	{
		ip=rest[i];
		jp=fx[j];
		if(EnP[ip][jp]==NULL)continue;
		rot=id[jp];
		for(k=0;k<Rot[ip];k++)
		if(EnS[ip][k]<999.)
		EnS[ip][k]+=EnP[ip][jp][k][rot];
	}
	return true;
}

void SCH::Forest()
{
	int nr=rest.size();
	IV1 gp(nr,0);
	IV2 Ctab(nr,gp);
	int i,j,k,l,ip,jp;
	for(i=0;i<nr-1;i++)
	for(j=i+1;j<nr;j++)
	{
		ip=rest[i];
		jp=rest[j];
		if(EnP[ip][jp]==NULL)continue;
		for(k=0;k<Rot[ip];k++)
		{
			if(EnS[ip][k]>999.)continue;
			for(l=0;l<Rot[jp];l++)
			{
				if(EnS[jp][l]>999.)continue;

				//if(abs(EnP[ip][jp][k][l])>EPRMIN)
				if(EnP[ip][jp][k][l]>3||EnP[ip][jp][k][l]<-2)
				//if(EnP[ip][jp][k][l]>EPRMIN)
				{
					Ctab[i][j]=1;
					Ctab[j][i]=1;
					goto CT;
				}
			}
		}
		EnP[ip][jp]=NULL;
CT:		continue;
	}
	gp.assign(nr,1);
	int site,rot;
	float Emin;
	for(i=0;i<nr;i++)
	{
		if(gp[i]==0)continue;
		DFN.assign(nr,0);
		Ell=Occ=DFN;
		Num=1;
		ART(i,i,gp,Ctab);
		Occ[i]--;Num--;
		//cout<<"REMARK NoOfResInCluster: "<<Num<<endl;
		if(Num==1)
		{
			site=rest[i],rot=0;
			Emin=1000.;
			for(j=0;j<Rot[site];j++)
			{
				if(EnS[site][j]>999.)continue;
				if(EnS[site][j]<Emin)
				{
					Emin=EnS[site][j];
					rot=j;
				}
			}
			id[site]=rot;Rot[site]=1;
		}
		else TreeSearch();
		Bicon.clear();
	}
}
void SCH::TreeSearch()
{
	int i,link,art=0;
	IV1 Site;
	Bcon Bctmp;
	set<int>::iterator j;
	map<int,IV1> pathtmp;
	while(1)
	{
		for(i=0;i<(int)Bicon.size();i++)
		{
			link=0;
			for(j=Bicon[i].begin();j!=Bicon[i].end();j++)
			if(Occ[*j]>0)
			{
				link++;
				art=*j;
			}
			if(link==1)
			{
				Site.push_back(rest[art]);
				for(j=Bicon[i].begin();j!=Bicon[i].end();j++)
				if(Occ[*j]==0)
				Site.push_back(rest[*j]);
				//cout<<"REMARK NoOfResInBiconn: "<<Site.size()<<endl;
				LeafSearch(Site,pathtmp);
				Bctmp.Rsnv=Site;
				Bctmp.path=pathtmp;pathtmp.clear();
				Bcnr.push_back(Bctmp);Site.clear();
				Occ[art]--;
				Bicon.erase(Bicon.begin()+i);i--;
			}
		}
		if(Bicon.size()==1)break;
	};
	for(j=Bicon[0].begin();j!=Bicon[0].end();j++)
	Site.push_back(rest[*j]);
	RootSearch(Site);

	Bcnr.clear();
}
void SCH::LeafSearch(IV1& Site,map<int,IV1>& pathtmp)
{
	int site=0;
	RankInc<float> rot(site,0.);	//A ROTAMER
	vector<RankInc<float> > rots;	//ROTAMERS
	IV1 srot;				//SORTED ROTAMERS
	RankSizeInc<IV1> res(site,srot);	//A RESIDUE
	vector<RankSizeInc<IV1> > reces;	//RESIDUES
	int i,j;
	for(i=1;i<(int)Site.size();i++)
	{
		site=Site[i];
		for(j=0;j<Rot[site];j++)
		if(EnS[site][j]<999.)
		{
			rot.Int=j;
			rot.Ele=EnS[site][j];
			rots.push_back(rot);
		}
		stable_sort(rots.begin(),rots.end(),less<RankInc<float> >());
		for(j=0;j<(int)rots.size();j++)
			srot.push_back(rots[j].Int);
		rots.clear();
		res.Int=site;res.Ele=srot;srot.clear();
		reces.push_back(res);
	}
	stable_sort(reces.begin(),reces.end(),less<RankSizeInc<IV1> >());
	site=Site[0];
	for(i=0;i<Rot[site];i++)
	if(EnS[site][i]<999.)
	{
		rot.Int=i;
		rot.Ele=EnS[site][i];
		rots.push_back(rot);
	}
	stable_sort(rots.begin(),rots.end(),less<RankInc<float> >());
	for(i=0;i<(int)rots.size();i++)
		srot.push_back(rots[i].Int);
	rots.clear();
	Site.assign(1,site);
	IV2 Rotamer(1,srot);
	for(i=0;i<(int)reces.size();i++)
	{
		Site.push_back(reces[i].Int);
		Rotamer.push_back(reces[i].Ele);
	}
		
	float Emin;
	IV1 path,ptmp;
#ifdef HEATBATH
	float comb=0;
	if((int)Site.size()>BICNUM)
	{
		comb=log10((float)srot.size());srot.clear();
		for(i=0;i<(int)reces.size();i++)
		comb+=log10((float)reces[i].Ele.size());
	}
	if(comb>COMBCUT)
	{
		//cout<<"REMARK CombInBiconn: "<<comb<<endl;
		for(i=0;i<(int)Rotamer[0].size();i++)
		{
			j=Rotamer[0][i];path.assign(1,j);
			Emin=EnS[site][j];
			MCpath(1,Emin,path,Site,Rotamer);
			pathtmp[j]=path;ptmp.clear();
			EnS[site][j]=Emin;
		}
	}
	else
	{
#endif
		FV1 Ebd;
		for(i=0;i<(int)Site.size();i++)
		Ebd.push_back(Bound(i,Site,Rotamer));
		for(i=0;i<(int)Rotamer[0].size();i++)
		{
			Emin=MAXR;
			j=Rotamer[0][i];ptmp.push_back(j);
			BnB(1,Emin,EnS[site][j],path,ptmp,Site,Rotamer,Ebd);
			pathtmp[j]=path;ptmp.clear();
			EnS[site][j]=Emin;
		}
#ifdef HEATBATH
	}
#endif
}
void SCH::RootSearch(IV1& Site)
{
	int site=0;
	RankInc<float> rot(site,0.);
	vector<RankInc<float> > rots;
	IV1 srot;
	RankSizeInc<IV1> res(site,srot);
	vector<RankSizeInc<IV1> > reces;
	int i,j;
	for(i=0;i<(int)Site.size();i++)
	{
		site=Site[i];
		for(j=0;j<Rot[site];j++)
		{
			if(EnS[site][j]>999.)continue;
			rot.Int=j;
			rot.Ele=EnS[site][j];
			rots.push_back(rot);
		}
		stable_sort(rots.begin(),rots.end(),less<RankInc<float> >());
		for(j=0;j<(int)rots.size();j++)
			srot.push_back(rots[j].Int);
		rots.clear();
		res.Int=site;res.Ele=srot;srot.clear();
		reces.push_back(res);
	}
	stable_sort(reces.begin(),reces.end(),less<RankSizeInc<IV1> >());
	Site.clear();
	IV2 Rotamer;
	for(i=0;i<(int)reces.size();i++)
	{
		Site.push_back(reces[i].Int);
		Rotamer.push_back(reces[i].Ele);
	}
	
	IV1 path,ptmp;
	float Emin;
#ifdef HEATBATH
	float comb=0;
	if((int)Site.size()>BICNUM)
	{
		for(i=0;i<(int)reces.size();i++)
		comb+=log10((float)reces[i].Ele.size());
	}	
	//cout<<"REMARK CombInBiconn: "<<comb<<endl;
	if(comb>COMBCUT)
	{
		//cout<<"REMARK CombInBiconn: "<<comb<<endl;
		Emin=0;
		MCpath(0,Emin,path,Site,Rotamer);
		for(i=0;i<(int)Site.size();i++)
		Backtrack(Site[i],path[i]);
	}
	else
	{
#endif
		FV1 Ebd;
		for(i=0;i<(int)Site.size();i++)
		Ebd.push_back(Bound(i,Site,Rotamer));
		Emin=MAXR;float Eref=0.;
		BnB(0,Emin,Eref,path,ptmp,Site,Rotamer,Ebd);
		for(i=0;i<(int)Site.size();i++)
		Backtrack(Site[i],path[i]);
#ifdef HEATBATH
	}
#endif
}
float SCH::Bound(int depth,IV1& Site,IV2& Rotamer)
{
	float Energy=0,ftmp,Min;
	int j,k,l,m;
	for(j=depth+1;j<(int)Site.size();j++)
	{
		Energy+=EnS[Site[j]][Rotamer[j][0]];		
		for(k=0;k<j;k++)
		{
			if(EnP[Site[j]][Site[k]]==NULL)continue;
			Min=MAXR;
			for(l=0;l<(int)Rotamer[j].size();l++)
			for(m=0;m<(int)Rotamer[k].size();m++)
			{
				ftmp=EnP[Site[j]][Site[k]][Rotamer[j][l]][Rotamer[k][m]];
				if(ftmp<Min)Min=ftmp;
			}
			Energy+=Min;
		}
	}
	return Energy;
}
void SCH::MCpath(int depth,float& Emin,IV1& path,IV1& Site,IV2& Rotamer)
{
	int i,ip,j,k,kp,l;
	for(i=depth;i<(int)Site.size();i++)
	{
		ip=Rotamer[i][0];
		path.push_back(ip);
		Emin+=EnS[Site[i]][ip];
		for(j=0;j<i;j++)
		{
			if(EnP[Site[i]][Site[j]]==NULL)continue;
			Emin+=EnP[Site[i]][Site[j]][ip][path[j]];
		}
	}
	float T;
	float Eold,Enew,bfac;
	IV1 itmp,tmp;
	float Temp=0.007;
	for(i=0,T=Temp*100;i<97;i++,T-=Temp)
	{
		for(j=depth;j<(int)Site.size();j++)
		itmp.push_back(j);
		for(j=itmp.size();j>0;j--)
		{
			ip=rand()%j;
			tmp.push_back(itmp[ip]);
			itmp.erase(itmp.begin()+ip);						
		}
		for(j=0;j<(int)tmp.size();j++)
		{
			ip=tmp[j];
			Eold=EnS[Site[ip]][path[ip]];
			for(k=0;k<(int)Site.size();k++)
			{
				if(k==ip)continue;
				if(EnP[Site[ip]][Site[k]]==NULL)continue;
				Eold+=EnP[Site[ip]][Site[k]][path[ip]][path[k]];
			}
			for(k=0;k<(int)Rotamer[ip].size();k++)
			{
				kp=Rotamer[ip][k];
				if(kp==path[ip])continue;
				Enew=EnS[Site[ip]][kp];
				for(l=0;l<(int)Site.size();l++)
				{
					if(l==ip)continue;
					if(EnP[Site[ip]][Site[l]]==NULL)continue;
					Enew+=EnP[Site[ip]][Site[l]][path[ip]][kp];
				}
				bfac=(Enew-Eold)/T;
				if(bfac>7)
				{
					Rotamer[ip].erase(Rotamer[ip].begin()+k);
					k--;
					continue;
				}
				if(HeatBath(bfac))
				{
					path[ip]=kp;
					Emin+=Enew-Eold;
				}
			}			
		}
	}
	for(i=0;i<3;i++)
	{
		for(j=depth;j<(int)Site.size();j++)
		itmp.push_back(j);
		for(j=itmp.size();j>0;j--)
		{
			ip=rand()%j;
			tmp.push_back(itmp[ip]);
			itmp.erase(itmp.begin()+ip);						
		}
		for(j=0;j<(int)tmp.size();j++)
		{
			ip=tmp[j];
			Eold=EnS[Site[ip]][path[ip]];
			for(k=0;k<(int)Site.size();k++)
			{
				if(k==ip)continue;
				if(EnP[Site[ip]][Site[k]]==NULL)continue;
				Eold+=EnP[Site[ip]][Site[k]][path[ip]][path[k]];
			}
			for(k=0;k<(int)Rotamer[ip].size();k++)
			{
				kp=Rotamer[ip][k];
				if(kp==path[ip])continue;
				Enew=EnS[Site[ip]][kp];
				for(l=0;l<(int)Site.size();l++)
				{
					if(l==ip)continue;
					if(EnP[Site[ip]][Site[l]]==NULL)continue;
					Enew+=EnP[Site[ip]][Site[l]][path[ip]][kp];
				}				
				if(Enew<Eold)
				{
					path[ip]=kp;
					Emin+=Enew-Eold;
				}
			}			
		}
	}
}
int SCH::BnB(int depth,float& Emin,float& Eref,IV1& path,IV1& ptmp,IV1& Site,IV2& Rotamer,FV1& Ebd)
{
	if(depth<(int)Site.size())
	{
		if(Eref+Ebd[depth]>Emin)return 0;
		int i,j,k;
		float Ereftmp;
		int site=Site[depth];
		for(i=0;i<(int)Rotamer[depth].size();i++)
		{
			j=Rotamer[depth][i];
			Ereftmp=Eref+EnS[site][j];
			for(k=0;k<depth;k++) 
			{
				if(EnP[Site[k]][site]==NULL)continue;
				Ereftmp+=EnP[Site[k]][site][ptmp[k]][j];
			}
			if(Ereftmp>Emin)continue;
			ptmp.push_back(j);
			BnB(depth+1,Emin,Ereftmp,path,ptmp,Site,Rotamer,Ebd);
			ptmp.pop_back();
		}
	}
	else
	{
		if(Eref<Emin)
		{
			Emin=Eref;
			path=ptmp;
		}
	}
	return 0;
}
int SCH::SimpleGoldstein(IV1& pos)
{
	int i,j,s,r,t;
	int ip,jp;
	float ex,ey,em;
	int elx=0;

	for(i=0;i<(int)pos.size();i++)
	{
		ip=pos[i];
		for(s=0;s<Rot[ip];s++)
		{
			if(EnS[ip][s]>999.)continue;
			for(r=0;r<Rot[ip];r++)
			{
				if(r==s)continue;
				else if(EnS[ip][r]>999.)continue;
				ex=EnS[ip][s]-EnS[ip][r];
				for(j=0;j<(int)pos.size();j++)
				{
					jp=pos[j];
					if(EnP[ip][jp]==NULL)continue;
					ey=MAXR;
					for(t=0;t<Rot[jp];t++)
					{
						if(EnS[jp][t]>999.)continue;
						em=EnP[ip][jp][s][t]-EnP[ip][jp][r][t];
						if(em<ey) ey=em;
					}
					ex+=ey;
				}
				if(ex>EDEEMIN)
				{
					EnS[ip][s]=1000.;elx++;
					break;
				}
			}
		}
	}
	return elx;
}
void SCH::ART(int u,int v,IV1& gp,IV2& Ctab)
{
	DFN[u]=Ell[u]=Num;
	Num++;
	IV1 Ctbl=Ctab[u];
	int x,y;
	int w;
	for(w=0;w<(int)Ctbl.size();w++)
	{
		if(Ctbl[w]==0)continue;
		gp[w]=0;
		if(w!=v&&DFN[w]<DFN[u])
		{
			Edg.push(u);
			Edg.push(w);
		}
		if(DFN[w]==0)
		{
			ART(w,u,gp,Ctab);
			if(Ell[w]>=DFN[u])
			{
				while(!Edg.empty())
				{
					x=Edg.top();Edg.pop();
					y=Edg.top();Edg.pop();
					Node.insert(x);
					Node.insert(y);
					if((x==u&&y==w)||(x==w&&y==u))
					{
						Bicon.push_back(Node);
						Occ[u]++;
						Node.clear();
						break;
					}
				}
			}
			if(Ell[w]<Ell[u]) Ell[u]=Ell[w];
		}
		else
		{
			if(w!=v)
			{
				if(DFN[w]<Ell[u]) Ell[u]=DFN[w];
			}
		}
	}
}
void SCH::Backtrack(int site,int rot)
{
	id[site]=rot;
	Rot[site]=1;
	for(int i=0;i<(int)Bcnr.size();i++)
	if(Bcnr[i].Rsnv[0]==site)
	for(int j=1;j<(int)Bcnr[i].Rsnv.size();j++)
	Backtrack(Bcnr[i].Rsnv[j],Bcnr[i].path[rot][j]);
}
void SCH::Pick(int site,int rot)
{
	for(int i=5;i<(int)bcbn[site].At.size();i++)
	bcbn[site].xyz.push_back(sdcn[site][rot][i-5]);
}

SCH::~SCH()
{
	rest.clear();
	DFN.clear();
	Ell.clear();
	Occ.clear();
	Node.clear();
	Bcnr.clear();
	Bicon.clear();
}
#endif
