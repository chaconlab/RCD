				/**********************************************************
				Copyright(c)2010, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME:		bsc.h
				ABSTRACT:	BUILD SIDE-CHAIN ACCORDING TO BBDEP ROTAMER LIBRARY
				VERSION:	1.16
				AUTHOR:	Miao Zhichao
				DATE:		2010.05.20 Thr
				CONTACT:	chichaumiau@hotmail.com
				
				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
						** Absolutely no Warranty **
				***********************************************************/
#ifndef BSCH
#define BSCH

#define BINLIB

#include <map>
#include "pdbio.h"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
#include <unistd.h>

// Directory of RASP.ini and of the binary rotamer library bbdep11.bin. The first of
// these that holds RASP.ini is used:
//   1. $RASP_DATA;
//   2. the directory of the executable;
//   3. ../src/rasp from the executable (the repository layout: bin/rasp_gcc);
//   4. RASP_DATA_PATH, only if CMake was given -DRCD_RASP_DATA=<dir>.
// (It used to be a path compiled in, which broke when the binary moved.)
static std::vector<std::string> rasp_data_candidates()
{
	std::vector<std::string> dirs;
	const char *env = getenv("RASP_DATA");
	if(env != NULL && env[0] != '\0')
		dirs.push_back(env);
	char exe[4096];
	ssize_t n = readlink("/proc/self/exe", exe, sizeof(exe)-1);
	if(n > 0)
	{
		exe[n] = '\0';
		std::string dir(exe);
		dir = dir.substr(0, dir.find_last_of('/'));
		dirs.push_back(dir);
		dirs.push_back(dir + "/../src/rasp");
	}
#ifdef RASP_DATA_PATH
	dirs.push_back(RASP_DATA_PATH);
#endif
	return dirs;
}

static std::string rasp_data_dir()
{
	std::vector<std::string> dirs = rasp_data_candidates();
	for(size_t i = 0; i < dirs.size(); i++)
		if(std::ifstream((dirs[i] + "/RASP.ini").c_str()))
			return dirs[i];
	std::cerr << "\nCan not find RASP.ini (and bbdep11.bin). Looked in:" << std::endl;
	for(size_t i = 0; i < dirs.size(); i++)
		std::cerr << "  " << dirs[i] << std::endl;
	std::cerr << "Put both files next to the executable, or set RASP_DATA to their directory." << std::endl;
	exit(1);
}

const string data_path=rasp_data_dir();

struct Top
{
	int Cn;	//CHI NUMBER
	SV1 An;	//ATOM NAME
	IV2 Inx;	//FORMER 3 ATOM INDECES
	FV2 Dat;	//LENGTH, ANGLE & DIHEDRAL(DATA)
};

class BSC:public PDBIO
{
public:
	void GetSub();			//DEFAULT SEQUENCE
	void GetSub(char* Subfile);	//GET THE SUBSTITUTION FILE
	void GetPar();			//GET ALL PARAMETERS
	void GetLib();			//GET ROTAMER LIBRARY
	void Build();			//BUILD ALL THE SIDE-CHAINS
	~BSC();				//DESTRUCTOR
protected:
	IV1 Oss;				//THE ORIGINAL SUBSTITUTE STATE: 0:1
	IV1 Rot;				//ROTAMER NUMBER OF EVERY RESIDUE
	FV1 phi,psi;			//PHI/PSI
	FV3 chi;				//CHI DIHEDRAL
	FV2 sp;				//ROTAMER ROBABILITY
	FV1 mxp;				//MAX ROTAMER PROBABILITY WITHIN A BIN
	PV1 bcbn;				//bACKBONE(INCLUDING CB)
	FV4 sdcn;				//ALL POSSIBLE SIDE-CHAIN COORDINATES
	//READ IN PARAMETERS
	float DCUT;				//DISTANCE THRESHOLD
	float ECUT;				//COLLISION ENERGY THRESHOLD
	float EPRMIN;			//MINIMUM ENERGY TO FORM AN EDGE IN THE GRAPH
	float COMBCUT;			//COMBINATORIAL THRESHOLD
	int BICNUM;				//NUMBER OF RESIDUE IN A BI-CONNECTED COMPONENT
	map<char,float> Klib;		//WEIGHT OF Elib
	float DHBCUT;
	FV1 tt1,tt2;
	map<char,Top> SCtop;		//SIDE-CHAIN TOPOLOGY
private:
	
	void PhiPsi();			//CALCULATE PHI,PSI
	void GetTop();			//GET THE TOPOLOGY FILE: SCtop
	int BackBone(int site);		//BUILD BACKBONE
	void SideChain(int site,int rot,FV2& rxyz);//BUILD SIDE-CHAIN
	//READ IN PARAMETERS
	float DTOP;				//MAX PROBABILITY ACCUMULATION
};

void BSC::GetSub()
{
	GetSeq();
	Oss.assign(Nor,1); // Mon: Set all residues as "repackeable"
	PhiPsi();
}

void BSC::GetSub(char* Subfile)
{	
	GetSeq();
	Oss.assign(Nor,1); // Mon: Set all residues as "repackeable"
	string stmp=seq; // Mon: Copy the sequence read from PDB into "stmp"
	string buf,tmp;
	ifstream infile;
	infile.open(Subfile);
	if(!infile)
	{
		cerr<<"\nCan not open: "<<Subfile<<endl;
		exit(0);
	}
	while(!infile.eof())
	{
		buf.clear();
		getline(infile,buf);
		if(buf.empty())
			break;
		if(buf[0]=='>')
			continue;
		tmp.append(buf);
	};
	infile.close();

	seq.clear();
	int i;
	char aa;
	for(i=0;i<(int)tmp.size();i++)
	{
		aa=tmp[i];
		if((aa>='a'&&aa<'z')||(aa>='A'&&aa<'Z'))
			seq.push_back(aa);
	}
	if((int)seq.size()!=Nor)
	{
		cerr<<"ERROR in substitution file!"<<endl;
		exit(0);
	}
	for(i=0;i<Nor;i++)
	{
		if(seq[i]>='a') // Mon: if lower-case???
		{
			seq[i]-=32; // Mon: then, set upper-case (to compare with PDB's)
			if(stmp[i]==seq[i]) // Mon: compare with PDB's sequence
				Oss[i]=0; // Mon: set lower-case residues as "non-repackeable"
		}
		if(stmp[i]!=seq[i])
			one23(seq[i],Pdb[i].Rn);
	}
	PhiPsi();
}

void BSC::GetPar()
{
	int i;
	string configfile=data_path;
	configfile.append("/RASP.ini");
	string buf;
	ifstream infile;
	infile.open(configfile.c_str());
	if(!infile){cerr<<"\nCan not open: RASP.ini!"<<endl;exit(0);}
	for(i=0;i<6;i++)getline(infile,buf);
	getline(infile,buf);DTOP=atof(buf.substr(7,buf.size()-7).c_str());
	getline(infile,buf);COMBCUT=atof(buf.substr(7,buf.size()-7).c_str());
	getline(infile,buf);BICNUM=atoi(buf.substr(7,buf.size()-7).c_str());
	getline(infile,buf);DCUT=atof(buf.substr(7,buf.size()-7).c_str());
	getline(infile,buf);ECUT=atof(buf.substr(7,buf.size()-7).c_str());
	string aatype="RNDCQEHILKMFPSTWYV";
	for(i=0;i<18;i++)
	{
		getline(infile,buf);
		Klib[aatype[i]]=atof(buf.substr(1,buf.size()-1).c_str());
	}
	infile.close();

	EPRMIN=3.0;
	DHBCUT=3.2;
	tt1.assign(5,111.5);tt1[1]=120.0;tt1[2]=37;tt1[3]=47;tt1[4]=1.8;
	tt2.assign(5,123.0);tt2[1]=125.0;tt2[2]=20;tt2[3]=20;tt2[4]=1.8;
}
void BSC::GetLib()
{
	map<char,int> Chin;//NUMBER OF CHI FOR THE RESIDUE
	map<char,int> Rotn;//ROTAMRE NUMBER OF A RESIDUE
	map<char,int> Rotl;//SKIPED LINE IN READING ROTAMER LIBRARY
	Chin['R']=4;Chin['N']=2;Chin['D']=2;Chin['C']=1;Chin['Q']=3;Chin['E']=3;Chin['H']=2;Chin['I']=2;
	Chin['L']=2;Chin['K']=4;Chin['M']=3;Chin['F']=2;Chin['P']=2;Chin['S']=1;Chin['T']=1;Chin['W']=2;
	Chin['Y']=2;Chin['V']=1;
	Rotn['R']=72;Rotn['N']=36;Rotn['D']=18;Rotn['C']=3;Rotn['Q']=108;Rotn['E']=54;Rotn['H']=36;
	Rotn['I']=9;Rotn['L']=9;Rotn['K']=71;Rotn['M']=26;Rotn['F']=18;Rotn['P']=2;Rotn['S']=3;
	Rotn['T']=3;Rotn['W']=36;Rotn['Y']=18;Rotn['V']=3;
	Rotl['R']=0;Rotl['N']=72;Rotl['D']=108;Rotl['C']=126;Rotl['Q']=129;Rotl['E']=237;Rotl['H']=291;
	Rotl['I']=327;Rotl['L']=336;Rotl['K']=345;Rotl['M']=416;Rotl['F']=442;Rotl['P']=460;Rotl['S']=462;
	Rotl['T']=465;Rotl['W']=468;Rotl['Y']=504;Rotl['V']=522;
	
	int i,j,k;
	int phin,psin,Xn;
	float p,mp,ap;
	string buf;
	FV1 ftmp,stmp;
	FV2 ctmp;
	fstream infile;
	string rotlib=data_path;
	rotlib.append("/bbdep11.bin");
#ifdef BINLIB
	short sht;
	infile.open(rotlib.c_str(),ios::in|ios::binary);
#else
	infile.open(rotlib.c_str());
#endif
	if(!infile){cerr<<"\nCan not open: "<<rotlib<<endl;exit(0);}
	for(i=0;i<Nor;i++)
	{
		mp=0.;
		if(Oss[i]==0||seq[i]=='A')goto CT;
		p=(phi[i]<0?phi[i]+360:phi[i]);phin=(int)floor((p+5.)/10.);if(phin==36)phin=0;
		p=(psi[i]<0?psi[i]+360:psi[i]);psin=(int)floor((p+5.)/10.);if(psin==36)psin=0;
		Xn=Chin[seq[i]];
#ifdef BINLIB
		infile.seekg((1296*Rotl[seq[i]]+(36*phin+psin)*Rotn[seq[i]])*12,ios::beg);
#else
		infile.seekg((1296*Rotl[seq[i]]+(36*phin+psin)*Rotn[seq[i]])*99,ios::beg);
#endif
		ap=0.;
		for(j=0;j<Rotn[seq[i]];j++)
		{
#ifdef BINLIB			
			infile.read((char*)&p,4);
#else			
			getline(infile,buf);p=atof(buf.substr(4,8).c_str());			
#endif
			if(p==0.)break;
			if(p>mp)mp=p;			
			stmp.push_back(p);
#ifdef BINLIB
			for(k=0;k<Xn;k++)
			{infile.read((char*)&sht,2);ftmp.push_back(((float)sht)/10.);}
			infile.seekg((4-Xn)*2,ios::cur);
#else
			for(k=0;k<Xn;k++)
			{
				tmp=atof(buf.substr(42+k*7,7).c_str());
				ftmp.push_back(tmp);
			}
#endif
			ctmp.push_back(ftmp);ftmp.clear();
			ap+=p;if(ap>DTOP)break;
		}
CT:		chi.push_back(ctmp);ctmp.clear();
		Rot.push_back(stmp.size());
		sp.push_back(stmp);stmp.clear();
		mxp.push_back(mp);
	}
	infile.close();
	Rotn.clear();Rotl.clear();Chin.clear();
}

void BSC::Build()
{
	GetPar();
	GetLib();
	GetTop();
	int i,j;
	for(i=0;i<Nor;i++)
		BackBone(i);

	FV2 rxyz;
	FV3 rtmp;
	for(i=0;i<Nor;i++) // Mon: screen residues
	{
		if(Rot[i]!=0) // Mon: if residues have any rotamer
			for(j=0;j<Rot[i];j++) // Mon: screen rotamers for current residue
			{
				SideChain(i,j,rxyz);
				rtmp.push_back(rxyz);
			}
		sdcn.push_back(rtmp);
		rtmp.clear();
	}	
	Oss.clear();//SCtop.clear();
}
//////PRIVATE//////
int BSC::BackBone(int site)
{
	if(Oss[site]==0)bcbn[site]=Pdb[site];
	else if(seq[site]=='G')return 0;
	else
	{
		int i;
		SV1 atmp=SCtop[seq[site]].An;
		for(i=0;i<(int)atmp.size();i++)
		{
			bcbn[site].An.push_back(atmp[i]);
			bcbn[site].At.push_back(atmp[i][1]);
		}
		FV1 p,xyz;p=SCtop[seq[site]].Dat[0];
		Int2cart(bcbn[site].xyz[2],bcbn[site].xyz[0],bcbn[site].xyz[1],p,xyz);
		bcbn[site].xyz.push_back(xyz);
	}
	return 0;
}
void BSC::SideChain(int site,int rot,FV2& rxyz)
{
	rxyz.clear();
	FV2 ftmp2=bcbn[site].xyz;
	int i,chipos=0;
	IV1 Inx;
	FV1 p,xyz,dihe=chi[site][rot];
	for(i=1;i<(int)SCtop[seq[site]].An.size();i++)
	{
		Inx=SCtop[seq[site]].Inx[i];
		p=SCtop[seq[site]].Dat[i];
		if(p[2]>180.5)
		{
			p[2]=dihe[chipos];chipos++;
		}
		Int2cart(ftmp2[Inx[0]],ftmp2[Inx[1]],ftmp2[Inx[2]],p,xyz);
		ftmp2.push_back(xyz);rxyz.push_back(xyz);xyz.clear();
	}
}
void BSC::PhiPsi()
{
	map<char,int> Atm;
	Atm['C']=Atm['S']=6;Atm['P']=Atm['T']=Atm['V']=7;Atm['M']=Atm['N']=Atm['D']=Atm['I']=Atm['L']=8;
	Atm['Q']=Atm['E']=Atm['K']=9;Atm['H']=10;Atm['R']=Atm['F']=11;Atm['Y']=12;Atm['W']=14;Atm['A']=5;
	int i,j,k,l,Inx[4]={0};
	SV1 stmp(4," N  ");stmp[1]=" CA ";stmp[2]=" C  ";stmp[3]=" O  ";
	phi.assign(Nor,-60.);psi.assign(Nor,60.);
	PDBresidue rtmp;
	for(i=0;i<Nor;i++)
	{
		if(Pdb[i].An.size()<3)
		{cerr<<"ERROR Backbone Incomplete! "<<Pdb[i].Rn<<Pdb[i].Rsn<<endl;exit(0);}
		l=0;
		for(j=0;j<(int)Pdb[i].An.size();j++)
		{
			for(k=0;k<4;k++)
			if(Pdb[i].An[j]==stmp[k])
			{Inx[k]=j;l++;}
			if(l==4)break;
		}
		if(l<4)
		{
			if(l==3)
			{
				l=0;
				for(j=0;j<(int)Pdb[i].An.size();j++)
				{
					for(k=0;k<3;k++)
					if(Pdb[i].An[j]==stmp[k])
					{Inx[k]=j;l++;}
					if(l==3)goto ADDO;
				}
			}
			cout<<"ERROR Backbone Incomplete! "<<Pdb[i].Rn<<Pdb[i].Rsn<<endl;exit(0);
ADDO:			Inx[3]=Pdb[i].An.size();
			FV1 p(3,1.234),xyz;p[1]=120;p[2]=180;
			if(i==Nor-1)
			Int2cart(Pdb[i].xyz[Inx[0]],Pdb[i].xyz[Inx[1]],Pdb[i].xyz[Inx[2]],p,xyz);
			else if(Distance(Pdb[i].xyz[2],Pdb[i+1].xyz[0])>BREAKDIST)
			Int2cart(Pdb[i].xyz[Inx[0]],Pdb[i].xyz[Inx[1]],Pdb[i].xyz[Inx[2]],p,xyz);
			else Int2cart(Pdb[i+1].xyz[0],Pdb[i].xyz[Inx[1]],Pdb[i].xyz[Inx[2]],p,xyz);
			Pdb[i].xyz.push_back(xyz);
		}
		rtmp.Ci=Pdb[i].Ci;rtmp.Ins=Pdb[i].Ins;rtmp.Rn=Pdb[i].Rn;rtmp.Rsn=Pdb[i].Rsn;
		rtmp.An=stmp;rtmp.At="NCCO";
		for(j=0;j<4;j++)
		rtmp.xyz.push_back(Pdb[i].xyz[Inx[j]]);
		bcbn.push_back(rtmp);rtmp.An.clear();rtmp.At.clear();rtmp.xyz.clear();
		if(Oss[i]==0)
		{
			if(Atm[seq[i]]>(int)Pdb[i].An.size())
			{cout<<"ResidueIncomplete, CanNotBe STATIC: "<<Pdb[i].Rn<<Pdb[i].Rsn<<endl;Oss[i]=1;}
		}
		for(j=0;j<3;j++)
		if(Distance(bcbn[i].xyz[j],bcbn[i].xyz[j+1])>BREAKDIST)
		{cout<<"ResidueNotContinuous: "<<Pdb[i].Rn<<bcbn[i].Rsn<<endl;}
		if(i==0)continue;
		if(Distance(bcbn[i-1].xyz[2],bcbn[i].xyz[0])>BREAKDIST)
		{
			cout<<"ChainNotContinuous! ";
			cout<<seq[i-1]<<bcbn[i-1].Rsn<<' '<<seq[i]<<bcbn[i].Rsn<<endl;
			continue;
		}
		psi[i-1]=Dihedral(bcbn[i-1].xyz[0],bcbn[i-1].xyz[1],bcbn[i-1].xyz[2],bcbn[i].xyz[0]);
		phi[i]=Dihedral(bcbn[i-1].xyz[2],bcbn[i].xyz[0],bcbn[i].xyz[1],bcbn[i].xyz[2]);
	}
	Atm.clear();
}
void BSC::GetTop()
{
	Top ttmp;
	IV1 itmp;
	FV1 ftmp;
	ttmp.Cn=0;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['A']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=4;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(111.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NE ");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.461);ftmp.push_back(112);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ ");
	itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.33);ftmp.push_back(124.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NH1");
	itmp.push_back(6);itmp.push_back(7);itmp.push_back(8);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.326);ftmp.push_back(120);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NH2");
	itmp.push_back(9);itmp.push_back(7);itmp.push_back(8);itmp.push_back(10);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.326);ftmp.push_back(120);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['R']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.231);ftmp.push_back(120.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" ND2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.328);ftmp.push_back(116.5);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['N']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.25);ftmp.push_back(118.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.25);ftmp.push_back(118.5);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['D']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=1;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" SG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.807);ftmp.push_back(114);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['C']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=3;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.231);ftmp.push_back(120.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NE2");
	itmp.push_back(7);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.328);ftmp.push_back(116.5);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['Q']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=3;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.25);ftmp.push_back(118.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OE2");
	itmp.push_back(7);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.25);ftmp.push_back(118.5);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['E']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.5);ftmp.push_back(113.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" ND1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.378);ftmp.push_back(122.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.354);ftmp.push_back(131);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.32);ftmp.push_back(109.2);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NE2");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.374);ftmp.push_back(107.2);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['H']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.546);ftmp.push_back(111.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG1");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.3);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG2");
	itmp.push_back(5);itmp.push_back(1);itmp.push_back(4);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(-122.6);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.516);ftmp.push_back(114);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['I']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(116.3);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(122.6);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['L']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=4;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(111.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE ");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(111.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NZ ");
	itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.489);ftmp.push_back(112);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['K']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=3;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.52);ftmp.push_back(114.1);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" SD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.807);ftmp.push_back(112.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE ");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.789);ftmp.push_back(100.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['M']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.5);ftmp.push_back(113.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.391);ftmp.push_back(120.7);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.391);ftmp.push_back(120.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.393);ftmp.push_back(120.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE2");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.393);ftmp.push_back(120.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ ");
	itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);itmp.push_back(10);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.39);ftmp.push_back(120);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['F']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(103.2);ftmp.push_back(-120);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.495);ftmp.push_back(104.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD ");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.507);ftmp.push_back(105.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['P']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=1;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.417);ftmp.push_back(110.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['S']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=1;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.542);ftmp.push_back(111.5);ftmp.push_back(-122);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OG1");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.433);ftmp.push_back(109.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG2");
	itmp.push_back(5);itmp.push_back(1);itmp.push_back(4);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(-120);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['T']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.5);ftmp.push_back(113.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.365);ftmp.push_back(126.9);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.433);ftmp.push_back(126.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" NE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.375);ftmp.push_back(110.2);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE2");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.413);ftmp.push_back(107.2);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE3");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(10);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.4);ftmp.push_back(133.9);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ2");
	itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);itmp.push_back(11);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.399);ftmp.push_back(122.4);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ3");
	itmp.push_back(5);itmp.push_back(7);itmp.push_back(10);itmp.push_back(12);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.392);ftmp.push_back(118.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CH2");
	itmp.push_back(7);itmp.push_back(9);itmp.push_back(11);itmp.push_back(13);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.372);ftmp.push_back(117.5);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['W']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=2;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.53);ftmp.push_back(110.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG ");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.511);ftmp.push_back(113.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD1");
	itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.394);ftmp.push_back(120.8);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CD2");
	itmp.push_back(6);itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.394);ftmp.push_back(120.8);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE1");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.392);ftmp.push_back(121.1);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CE2");
	itmp.push_back(4);itmp.push_back(5);itmp.push_back(7);itmp.push_back(9);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.392);ftmp.push_back(121.1);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CZ ");
	itmp.push_back(5);itmp.push_back(6);itmp.push_back(8);itmp.push_back(10);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.385);ftmp.push_back(119.5);ftmp.push_back(0);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" OH ");
	itmp.push_back(6);itmp.push_back(8);itmp.push_back(10);itmp.push_back(11);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.376);ftmp.push_back(119.7);ftmp.push_back(180);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['Y']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
	ttmp.Cn=1;
	ttmp.An.push_back(" CB ");
	itmp.push_back(2);itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.546);ftmp.push_back(111.5);ftmp.push_back(-122.5);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG1");
	itmp.push_back(0);itmp.push_back(1);itmp.push_back(4);itmp.push_back(5);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(181);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	ttmp.An.push_back(" CG2");
	itmp.push_back(5);itmp.push_back(1);itmp.push_back(4);itmp.push_back(6);
	ttmp.Inx.push_back(itmp);itmp.clear();
	ftmp.push_back(1.521);ftmp.push_back(110.5);ftmp.push_back(122.6);
	ttmp.Dat.push_back(ftmp);ftmp.clear();
	SCtop['V']=ttmp;
	ttmp.An.clear();ttmp.Inx.clear();ttmp.Dat.clear();
}
//////DESTRUCTOR//////
BSC::~BSC()
{
	bcbn.clear();sdcn.clear();
	phi.clear();psi.clear();
	chi.clear();sp.clear();mxp.clear();Rot.clear();
	Oss.clear();
	SCtop.clear();
	Klib.clear();
	tt1.clear();tt2.clear();
}
#endif
